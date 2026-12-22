"""Screen GNSS sites for GNSS-IR soil moisture: signal, antenna, antenna height, sampling interval.

Run from the repository root after ``pixi install``::

    pixi run python scripts/screen_gnss_sites.py \
        --config metadata/gnss_ir/eastern_washington_stations.json \
        --days-file metadata/gnss_ir/eastern_washington_days.txt \
        --cache-dir data/gnss_ir --output-dir metadata/gnss_ir

Prerequisites: an EarthScope token in ``EARTHSCOPE_TOKEN`` or
``~/.earthscope/config`` (``EARTHSCOPE_TOKEN=...``) for NOTA files; internet
access to EarthScope, NOAA NODD (``noaa-cors-pds``), SOPAC (broadcast orbits;
RINEX 2 for stations whose config ``networks`` include ``SOPAC``)
and IGS (``rcvr_ant.tab``). Screened days are the UTC dates in ``--days-file``
(one ``YYYY-MM-DD`` per line, ``#`` comments), or without it every 14th UTC day
from ``--start`` (2026-06-17) through ``--end`` (2026-11-12). Raw RINEX, gnssrefl SNR/results and logs stay
under ``--cache-dir``; existing raw files are verified and only missing ones are
downloaded. The output is ``<config stem without _stations>_screening.json``.
Ground surface, vegetation and frozen-ground screening are not done here.
"""

import argparse
from collections import defaultdict
from contextlib import redirect_stderr, redirect_stdout
from datetime import date, datetime, timezone
import hashlib
from importlib.metadata import version
import json
import math
from pathlib import Path
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from gnss import archives, reflectometry, screening  # noqa: E402
from gnss.catalogs import WINDOW_START  # noqa: E402
from gnss.rinex import decompress, l2_flag_counts, parse_header, read_header_text  # noqa: E402
from ingest.downloads import copy_response, publish_file, utc_days  # noqa: E402

RCVR_ANT_URL = "https://files.igs.org/pub/station/general/rcvr_ant.tab"
SIGNALS = (reflectometry.L2C_FREQUENCY, reflectometry.L1_FREQUENCY)   # gnssir frequencies: L2C, L1 fallback
WINDOW_END = date(2026, 11, 12)
STEP_DAYS = 14


def to_json(value):
    """Convert numpy scalars/containers to JSON-safe values, with NaN as null."""
    if isinstance(value, dict):
        return {str(k): to_json(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [to_json(v) for v in value]
    if isinstance(value, np.generic):
        value = value.item()
    if isinstance(value, float) and math.isnan(value):
        return None
    return value


def read_days(path: Path) -> list[date]:
    """Sorted unique UTC dates from a text file: one ISO date per line, '#' starts a comment."""
    lines = (line.split("#", 1)[0].strip() for line in path.read_text().splitlines())
    return sorted({date.fromisoformat(line) for line in lines if line})


def antenna_table(cache_dir: Path) -> tuple[dict[str, str], str]:
    """Verify or download IGS rcvr_ant.tab; return the parsed table and its sha256."""
    path = cache_dir / "reference" / "rcvr_ant.tab"

    def validate(candidate: Path) -> None:
        if len(screening.parse_antenna_table(candidate.read_text(errors="replace"))) < 100:
            raise ValueError(f"{candidate}: not an IGS rcvr_ant.tab")

    publish_file(path, lambda handle: copy_response(RCVR_ANT_URL, handle), validate)
    return screening.parse_antenna_table(path.read_text(errors="replace")), hashlib.sha256(path.read_bytes()).hexdigest()


def screen_station(station: dict, days: list[date], products: dict, table: dict, dirs: dict) -> dict:
    """Run gnssrefl on every sampled day for one station, judge each day, then apply the site checks."""
    from gnssrefl.gps import l2c_l5_list

    site, refl_code = station["id"], dirs["REFL_CODE"]
    per_day, evaluated, arcs_by_day, signal_by_day = {}, [], {}, {}
    configured = False
    for day in days:
        entry = products.get((site, day))
        if entry is None:
            per_day[day.isoformat()] = {"source": None}
            continue
        product, raw = entry
        header = parse_header(read_header_text(raw))
        record = {"source": product.source, "file": product.filename, "receiver": header.receiver_type,
                  "antenna": header.antenna_type, "radome": header.radome, "header_interval_s": header.interval_s,
                  "l2_snr_status": header.l2_snr_status}
        per_day[day.isoformat()] = record
        l2c_count = interval = max_rh = tracking = None
        counts = {}
        snr_file = reflectometry.make_snr(raw, site, day, product.rinex_version, refl_code)
        if snr_file is None:
            record["snr"] = "translation failed"
        else:
            snr = reflectometry.read_snr(snr_file)
            interval = screening.epoch_interval_s(snr)
            max_rh = screening.max_resolvable_rh_m(snr, interval)
            l2c_sats = [int(s) for s in l2c_l5_list(day.year, day.timetuple().tm_yday)[0]]
            l2c_count = screening.l2c_satellites_with_data(snr, l2c_sats)
            if product.rinex_version == 2 and header.l2_snr_status == "l2c_unverified":
                tracking = screening.l2_tracking(l2_flag_counts(decompress(raw).decode("ascii", errors="replace"),
                                                                set(l2c_sats)))
            record.update(snr_interval_s=interval, max_resolvable_rh_l2_m=max_rh, l2c_satellites_with_data=l2c_count,
                          l2_tracking=tracking)
            if not configured:
                configured = reflectometry.configure_from_header(site, header, screening.GNSSIR_SETTINGS, SIGNALS)
            if configured:
                arcs = reflectometry.run_gnssir(site, day, refl_code, SIGNALS)
                arcs["day"] = day.isoformat()
                arcs_by_day[day.isoformat()] = arcs
                good = screening.passing_arcs(arcs)
                counts = {int(f): int((good["freq"] == f).sum()) for f in SIGNALS}
                record.update(arcs_tried={screening.SIGNAL_NAMES[f]: int((arcs["freq"] == f).sum()) for f in SIGNALS},
                              arcs_accepted={screening.SIGNAL_NAMES[f]: counts[f] for f in SIGNALS})
            else:
                record["gnssir"] = "no APPROX POSITION XYZ"
        verdict = screening.evaluate_day(header, l2c_count, interval, max_rh, counts, tracking)
        evaluated.append(verdict)
        signal_by_day[day.isoformat()] = verdict["signal_used"]
        record.update(signal_used=screening.SIGNAL_NAMES.get(verdict["signal_used"]), signal_reason=verdict["signal_reason"],
                      sampling_ok=verdict["sampling_ok"], sampling_reason=verdict["sampling_reason"],
                      day_passes=verdict["passes"])

    passing_days = [d for d, r in per_day.items() if r.get("day_passes")]
    kept = [arcs_by_day[d][arcs_by_day[d]["freq"] == signal_by_day[d]] for d in passing_days if d in arcs_by_day]
    arcs = pd.concat(kept, ignore_index=True) if kept else pd.DataFrame(
        columns=reflectometry.RESULT_COLUMNS + ["passed_gnssir_qc", "day"])
    checks = {
        "signal": screening.check_signal(evaluated),
        "sampling_interval": screening.check_sampling(evaluated),
        "passing_days": screening.check_days(evaluated),
        "antenna": screening.check_antenna([d["header"] for d in evaluated], table),
        "antenna_height": screening.check_antenna_height(arcs),
    }
    return {"id": site, "networks": station["networks"], "overall": screening.overall(checks),
            "flags": screening.flags(checks), "passing_days_utc": passing_days, "checks": checks, "days": per_day}


def main() -> None:
    """Parse arguments, fetch observations, run gnssrefl and write the screening JSON."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--config", type=Path, default=Path("metadata/gnss_ir/washington_stations.json"))
    parser.add_argument("--cache-dir", type=Path, default=Path("data/gnss_ir"))
    parser.add_argument("--output-dir", type=Path, default=Path("metadata/gnss_ir"))
    parser.add_argument("--start", type=date.fromisoformat, default=WINDOW_START)
    parser.add_argument("--end", type=date.fromisoformat, default=WINDOW_END)
    parser.add_argument("--step-days", type=int, default=STEP_DAYS)
    parser.add_argument("--days-file", type=Path,
                        help="text file of UTC dates (YYYY-MM-DD per line, # comments); replaces --step-days sampling")
    parser.add_argument("--sites", nargs="*", help="optional subset of station IDs")
    parser.add_argument("--workers", type=int, default=6, help="parallel downloads")
    args = parser.parse_args()

    config = json.loads(args.config.read_text())
    stations = [s for s in config["stations"] if not args.sites or s["id"] in args.sites]
    if args.days_file:
        days = read_days(args.days_file)
        day_rule = f"UTC dates listed in {args.days_file}"
    else:
        days = utc_days(args.start, args.end, args.step_days)
        day_rule = f"every {args.step_days} days from {args.start} through {args.end}"
    cache_dir = args.cache_dir.resolve()
    table, table_sha = antenna_table(cache_dir)
    print(f"{len(stations)} stations x {len(days)} days", flush=True)
    products = archives.fetch_products(stations, days, cache_dir, args.workers)

    log_path = cache_dir / "logs" / f"gnssrefl_{datetime.now(timezone.utc):%Y%m%dT%H%M%SZ}.log"
    log_path.parent.mkdir(parents=True, exist_ok=True)
    results = []
    with reflectometry.gnssrefl_environment(cache_dir / "gnssrefl") as dirs, open(log_path, "w") as log:
        for i, station in enumerate(stations, 1):
            with redirect_stdout(log), redirect_stderr(log):
                try:
                    result = screen_station(station, days, products, table, dirs)
                except Exception as error:  # keep screening other sites; record the failure
                    result = {"id": station["id"], "networks": station["networks"], "overall": "error",
                              "error": f"{type(error).__name__}: {error}"}
            results.append(result)
            print(f"[{i}/{len(stations)}] {station['id']}: {result['overall']}", flush=True)

    counts = defaultdict(int)
    for result in results:
        counts[result["overall"]] += 1
        for name, check in result.get("checks", {}).items():
            counts[f"{name}_{check['status']}"] += 1
    output = {
        "description": "GNSS-IR suitability screening (signal, antenna, antenna height, sampling interval). Signal and "
                       "sampling are judged per day; a site passes when >= 1 day passes both, and antenna height "
                       "uses only passing days' arcs; "
                       "'flags' lists accepted deviations (alternate antenna, RH tolerance, unverified L2C). "
                       "gnssir arc QC and gnssrefl's per-track and per-day minimums are applied later by gnssrefl; "
                       "per-day arc counts are diagnostics only. Ground surface, vegetation and frozen ground "
                       "not screened.",
        "station_config": str(args.config),
        "sampled_days_rule": day_rule,
        "sampled_days_utc": [d.isoformat() for d in days],
        "thresholds": {
            "gnssir_settings_for_reflector_height": screening.GNSSIR_SETTINGS, "frequency": "GPS L2C (gnssrefl code 20), L1 C/A fallback (code 1)",
            "antenna_height_rh_range_m": screening.RH_RANGE_M, "antenna_height_tolerance_m": screening.RH_TOLERANCE_M,
            "max_interval_s": screening.MAX_INTERVAL_S, "min_nyquist_rh_m": screening.MIN_RESOLVABLE_RH_M,
            "nyquist_rule": "per-arc N*lambda_L2/(4*delta sin e) within e1-e2 (gnssrefl nyquist_simple), worst arc of "
                            "each day; arcs split at gaps > 2 intervals, direction changes and elevation steps > "
                            f"{screening.MAX_ELEVATION_RATE_DEG_S} deg/s",
            "antenna_rule": "IGS rcvr_ant.tab description contains 'choke'; other antennas pass flagged",
            "signal_rule": f"per day: >= {screening.MIN_PASSING_ARCS_PER_DAY} gnssir-accepted L2C arcs (L2 SNR declared, "
                           "non-zero on >= 1 L2C satellite), else the same number of accepted L1 C/A arcs (L1 fallback, "
                           "flagged); RINEX 2 L2 anti-spoofing LLI flags (gnssrefl check_rinex_file heuristic, all "
                           "epochs, judged only when non-L2C satellites carry them) are flagged, not failed",
            "site_rule": "pass when >= 1 day passes signal and sampling; antenna height from those days' arcs on each "
                         "day's signal; partial days, L1 fallback, RH tolerance and alternate antennas flagged",
        },
        "units": {"rh_m": "metres from antenna phase centre to reflecting surface (refraction-corrected, no PCO/PCV)",
                  "interval_s": "seconds", "fraction": "share of sampled days with data"},
        "product_priority": ["earthscope_rinex3", "earthscope_reflectometry", "ncn_rinex2", "earthscope_rinex2",
                             "sopac_rinex2"],
        "software": {"gnssrefl": version("gnssrefl"), "hatanaka": version("hatanaka"),
                     "orbits": "GPS broadcast navigation (SOPAC) via gnssrefl orb='nav'"},
        "sources": [{"name": "IGS rcvr_ant.tab", "url": RCVR_ANT_URL, "sha256": table_sha,
                     "access_date": datetime.now(timezone.utc).date().isoformat()}],
        "counts": dict(sorted(counts.items())),
        "stations": results,
    }
    args.output_dir.mkdir(parents=True, exist_ok=True)
    out = args.output_dir / f"{args.config.stem.removesuffix('_stations')}_screening.json"
    out.write_text(json.dumps(to_json(output), indent=2) + "\n")
    print(f"Wrote {out}; gnssrefl log {log_path}")


if __name__ == "__main__":
    main()
