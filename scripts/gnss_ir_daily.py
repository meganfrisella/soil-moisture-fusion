"""Run the GNSS-IR soil-moisture pipeline for the sites in a station config over a UTC date range.

Run from the repository root after ``pixi install``::

    pixi run python scripts/gnss_ir_daily.py \
        --config metadata/gnss_ir/conus_ismn_probe_1000m_stations.json \
        --screening metadata/gnss_ir/conus_ismn_probe_1000m_screening.json \
        --start 2025-09-01 --end 2025-10-31 \
        --cache-dir data/gnss_ir --output-dir outputs/gnss_ir/probe_pairs_2025_sep_oct

Prerequisites: an EarthScope login (``scripts/earthscope_login.py``) or token
(``gnss.archives.earthscope_token``) for EarthScope RINEX; internet access to EarthScope,
NOAA NODD and SOPAC (broadcast orbits). Raw RINEX, gnssrefl files and logs stay
under ``--cache-dir``; existing files are verified and only missing ones are
downloaded.

For every site (all config sites, or ``--sites``) and every UTC day from
``--start`` to ``--end``: RINEX download (``gnss.archives`` priority) → gnssrefl
SNR → gnssir → vwc_input → phase → vwc (``gnss.soil_moisture``), with gnssrefl
defaults except:

* leveling: unless ``--level-doys`` is given, the window is the requested days
  themselves (one calendar year), so the mean of the driest 15 % of those days
  is *assumed* to equal ``--tmin`` (0.05 m³/m³). This sets absolute values and
  bias only; day-to-day variation is unaffected.
* tracks per day: ``--minvalperbin`` (gnssrefl default 10). gnssrefl refuses
  that default at sites with fewer than 15 usable tracks; such sites are rerun
  once with ``--fallback-minvalperbin`` (8) and the value used is recorded.
* vegetation correction: ``--vegetation-model`` 1 (gnssrefl's default, the simple
  amplitude model) or 2 (gnssrefl's advanced model, Chew et al. 2016).

``--snr-translator gnsstools`` makes SNR files with EarthScope gnsstools
(``gnss.gnsstools``; run ``pixi run install-gnsstools`` once; Earthdata
credentials for CDDIS navigation files) instead of gnssrefl ``rinex2snr``;
``--gnssrefl-dir`` keeps a run's gnssrefl files apart from other experiments.

``--screening`` (optional) only annotates each site with its screening outcome;
failing sites are still processed. Outputs in ``--output-dir``:
``gnss_vwc_daily.csv`` (site, UTC date, VWC m³/m³ for ~0–5 cm over the
~1000 m² reflection footprint, its standard error from the scatter of the
passes gnssrefl averaged that day and their count (``gnss.soil_moisture.daily_se``;
pass-to-pass scatter only, not leveling or vegetation error), minvalperbin used) and ``gnss_vwc_summary.json``
(per-site RINEX sources, day counts, settings, errors, provenance) and
``passes/<site>_passes.csv`` (gnssrefl per-pass phase: UTC date and hour,
unwrapped L2C phase in degrees, track and epoch IDs).
"""

import argparse
from contextlib import redirect_stderr, redirect_stdout
from dataclasses import replace
from datetime import date, datetime, timezone
from importlib.metadata import version
import io
import json
from pathlib import Path
import re
import sys

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from gnss import diagnostics, reflectometry, soil_moisture  # noqa: E402
from ingest.downloads import utc_days  # noqa: E402

FALLBACK_MINVALPERBIN = 8
GNSSTOOLS_RELEASE = "v0.135.0"   # pinned in pixi.toml task install-gnsstools


def too_few_tracks(log_text: str) -> bool:
    """True when gnssrefl's vwc stopped because the site has too few tracks for minvalperbin."""
    return bool(re.search(r"The code thinks you are using\s+\d+\s+satellite tracks", log_text))


def run_site(site: str, networks: list[str], days: list[date], cache_dir: Path, refl_code: Path,
             settings: soil_moisture.VwcSettings, fallback: int, workers: int, log,
             translator: str = "gnssrefl", passes_dir: Path | None = None) -> tuple[pd.DataFrame, dict]:
    """Prepare SNR and phase once, then level; retry with the fallback track minimum if gnssrefl asks.

    With ``passes_dir``, the successful run's per-pass phase (gnssrefl ``raw.phase``) is saved there as CSV.
    """
    with redirect_stdout(log), redirect_stderr(log):
        note = soil_moisture.prepare_snr(site, networks, days, cache_dir, refl_code, workers, translator)
        used = soil_moisture.prepare_phase(site, days, refl_code, settings)
    note["days_with_phase_inputs"] = len(used)
    raw_phase = Path(refl_code) / "Files" / reflectometry.station_id(site) / "raw.phase"
    for minval in dict.fromkeys([settings.minvalperbin, fallback]):
        raw_phase.unlink(missing_ok=True)   # gnssrefl appends every attempt; keep only this one's passes
        buffer = io.StringIO()
        try:
            with redirect_stdout(buffer), redirect_stderr(buffer):
                vwc = soil_moisture.level_vwc(site, used, refl_code, replace(settings, minvalperbin=minval))
        except RuntimeError as error:
            log.write(buffer.getvalue())
            lines = [line.strip() for line in buffer.getvalue().splitlines() if line.strip()]
            note["error"] = f"{error}; gnssrefl: {lines[-2] if len(lines) > 1 else ''}".strip()
            if too_few_tracks(buffer.getvalue()):
                continue
            return pd.DataFrame(), note
        log.write(buffer.getvalue())
        note.pop("error", None)
        note.update(minvalperbin=minval, days_with_vwc=int(len(vwc)))
        spread = soil_moisture.daily_se(soil_moisture.read_passes(soil_moisture.output_paths(site, refl_code)["passes"]))
        vwc = vwc.join(spread[["vwc_se_m3_m3", "n_passes"]], on="date")
        if passes_dir is not None and raw_phase.exists():
            passes_dir.mkdir(parents=True, exist_ok=True)
            diagnostics.read_raw_phase(raw_phase).to_csv(passes_dir / f"{site}_passes.csv", index=False)
        return vwc.assign(site=site, minvalperbin=minval), note
    return pd.DataFrame(), note


def main() -> None:
    """Run every site and write daily VWC with a per-site summary."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--config", type=Path, required=True, help="station config JSON (id, networks)")
    parser.add_argument("--screening", type=Path, help="screening JSON, used only to annotate outcomes")
    parser.add_argument("--sites", nargs="+", help="subset of config site IDs")
    parser.add_argument("--start", type=date.fromisoformat, required=True)
    parser.add_argument("--end", type=date.fromisoformat, required=True)
    parser.add_argument("--tmin", type=float, default=soil_moisture.GNSSREFL_DEFAULTS.tmin)
    parser.add_argument("--level-doys", type=int, nargs=2, metavar=("FIRST", "LAST"),
                        help="leveling day-of-year window (default: the requested window)")
    parser.add_argument("--minvalperbin", type=int, default=soil_moisture.GNSSREFL_DEFAULTS.minvalperbin)
    parser.add_argument("--fallback-minvalperbin", type=int, default=FALLBACK_MINVALPERBIN)
    parser.add_argument("--vegetation-model", type=int, choices=[1, 2],
                        default=soil_moisture.GNSSREFL_DEFAULTS.vegetation_model,
                        help="gnssrefl vegetation correction: 1 simple amplitude model, 2 advanced (Chew et al. 2016)")
    parser.add_argument("--cache-dir", type=Path, default=Path("data/gnss_ir"))
    parser.add_argument("--gnssrefl-dir", type=Path, help="gnssrefl working tree (default <cache-dir>/gnssrefl)")
    parser.add_argument("--snr-translator", choices=["gnssrefl", "gnsstools"], default="gnssrefl",
                        help="RINEX to SNR: gnssrefl rinex2snr or EarthScope gnsstools (gnss.gnsstools)")
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=8, help="parallel downloads")
    args = parser.parse_args()
    if args.start > args.end:
        parser.error("--start must not be after --end")
    if args.level_doys is None and args.start.year != args.end.year:
        parser.error("give --level-doys when the window spans calendar years")

    days = utc_days(args.start, args.end)
    # gnssrefl keeps leveling days strictly inside level_doys, so the default window is padded by a day.
    level = tuple(args.level_doys) if args.level_doys else (days[0].timetuple().tm_yday - 1,
                                                            days[-1].timetuple().tm_yday + 1)
    settings = replace(soil_moisture.GNSSREFL_DEFAULTS, tmin=args.tmin, minvalperbin=args.minvalperbin,
                       level_doys=level, vegetation_model=args.vegetation_model)
    stations = [s for s in json.loads(args.config.read_text())["stations"] if not args.sites or s["id"] in args.sites]
    outcomes = ({s["id"]: s["overall"] for s in json.loads(args.screening.read_text())["stations"]}
                if args.screening else {})

    cache_dir = args.cache_dir.resolve()
    # gnssrefl runs in its scratch directory, so every output path is made absolute first.
    args.output_dir = args.output_dir.resolve()
    log_path = cache_dir / "logs" / f"gnss_ir_daily_{datetime.now(timezone.utc):%Y%m%dT%H%M%SZ}.log"
    log_path.parent.mkdir(parents=True, exist_ok=True)
    frames, notes = [], {}
    work_dir = (args.gnssrefl_dir or cache_dir / "gnssrefl").resolve()
    with reflectometry.gnssrefl_environment(work_dir) as dirs, open(log_path, "w") as log:
        for station in stations:
            site = station["id"]
            print(f"{site}: {len(days)} days", flush=True)
            try:
                vwc, note = run_site(site, station["networks"], days, cache_dir, dirs["REFL_CODE"], settings,
                                     args.fallback_minvalperbin, args.workers, log, args.snr_translator,
                                     args.output_dir / "passes")
            except Exception as error:  # keep processing other sites; record why this one failed
                vwc, note = pd.DataFrame(), {"error": f"{type(error).__name__}: {error}"}
            note["screening"] = outcomes.get(site, "not screened")
            notes[site] = note
            frames.append(vwc)
            print(f"{site}: " + (f"{note['days_with_vwc']} days with VWC (minvalperbin {note['minvalperbin']})"
                                 if "days_with_vwc" in note else f"no VWC ({note.get('error')})"), flush=True)

    args.output_dir.mkdir(parents=True, exist_ok=True)
    columns = ["site", "date", "vwc_m3_m3", "vwc_se_m3_m3", "n_passes", "minvalperbin"]
    daily = pd.concat([f for f in frames if len(f)], ignore_index=True)[columns] if any(len(f) for f in frames) \
        else pd.DataFrame(columns=columns)
    daily.to_csv(args.output_dir / "gnss_vwc_daily.csv", index=False)
    summary = {
        "description": "Daily GNSS-IR volumetric soil moisture from gnssrefl (L2C) for each site and UTC day.",
        "station_config": str(args.config), "screening": str(args.screening) if args.screening else None,
        "window_utc": {"start": args.start.isoformat(), "end": args.end.isoformat()},
        "units": "VWC m³/m³, ~0–5 cm over the ~1000 m² reflection footprint, one value per UTC day",
        "vwc_se": "vwc_se_m3_m3: SD (n − 1) of the day's n_passes averaged passes (gnssrefl's daily filter: phase "
                  "> -10°, normalized amplitude > 0.65) / √n × 0.0148 m³/m³ per degree; pass-to-pass scatter "
                  "only, excluding leveling, vegetation-correction and phase-to-VWC slope errors",
        "leveling": f"mean of the driest 15% of days in DOY {level[0]}-{level[1]} (exclusive) set to tmin "
                    f"{args.tmin} m³/m³ (assumed; affects absolute values and bias only)",
        "vwc_settings": soil_moisture.settings_record(settings),
        "fallback_minvalperbin": args.fallback_minvalperbin,
        "snr_translator": args.snr_translator, "gnssrefl_dir": str(work_dir),
        "software": {"gnssrefl": version("gnssrefl"), "hatanaka": version("hatanaka")}
                    | ({"gnsstools": GNSSTOOLS_RELEASE} if args.snr_translator == "gnsstools" else {}),
        "gnssrefl_log": str(log_path),
        "sites": notes,
    }
    (args.output_dir / "gnss_vwc_summary.json").write_text(json.dumps(summary, indent=2, default=str) + "\n")
    print(f"Wrote {args.output_dir}; gnssrefl log {log_path}")


if __name__ == "__main__":
    main()
