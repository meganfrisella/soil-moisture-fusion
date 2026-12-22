"""Validate the gnssrefl soil-moisture chain against PBO H2O at P038 and P360 (2016–2017).

Run from the repository root after ``pixi install``::

    pixi run python scripts/validate_gnss_pbo_h2o.py \
        --cache-dir data/gnss_ir --output-dir outputs/gnss_ir/pbo_h2o_validation

Prerequisites: an EarthScope token in ``EARTHSCOPE_TOKEN`` or
``~/.earthscope/config`` (``EARTHSCOPE_TOKEN=...``) for the reflectometry RINEX
and PBO H2O files; internet access to EarthScope and SOPAC (broadcast orbits).
Raw RINEX, PBO H2O CSVs, gnssrefl files and logs stay under ``--cache-dir``;
existing files are verified and only missing ones are downloaded.

Sites and years come from ``gnss.validation`` (``SITES``: P038 Portales NM and
P360 Island Park ID, the only PBO H2O sites with L2C files in EarthScope's
reflectometry archive for 2016–2017). Each site is processed with gnssrefl
defaults on the UTC days PBO H2O published soil moisture and compared at the
default and PBO H2O-matched dry floors.

Outputs in ``--output-dir``: ``pbo_h2o_validation_daily.csv`` (site, UTC date,
PBO H2O and GNSS VWC in m³/m³) and ``pbo_h2o_validation.json`` (per-site and
pooled metrics, RINEX sources, settings, provenance).
"""

import argparse
from contextlib import redirect_stderr, redirect_stdout
from datetime import datetime, timezone
from importlib.metadata import version
import json
from pathlib import Path
import sys

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from gnss import archives, pbo_h2o, reflectometry, soil_moisture, validation  # noqa: E402


def main() -> None:
    """Run every site, then write daily pairs and metrics."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--sites", nargs="+", default=list(validation.SITES))
    parser.add_argument("--years", type=int, nargs=2, default=validation.YEARS, metavar=("FIRST", "LAST"))
    parser.add_argument("--cache-dir", type=Path, default=Path("data/gnss_ir"))
    parser.add_argument("--output-dir", type=Path, default=Path("outputs/gnss_ir/pbo_h2o_validation"))
    parser.add_argument("--workers", type=int, default=8, help="parallel downloads")
    args = parser.parse_args()

    cache_dir = args.cache_dir.resolve()
    years = tuple(args.years)
    token = archives.earthscope_token()
    log_path = cache_dir / "logs" / f"pbo_h2o_validation_{datetime.now(timezone.utc):%Y%m%dT%H%M%SZ}.log"
    log_path.parent.mkdir(parents=True, exist_ok=True)
    frames, records = [], []
    with reflectometry.gnssrefl_environment(cache_dir / "gnssrefl") as dirs, open(log_path, "w") as log:
        for site in args.sites:
            print(f"{site}: {years[0]}-{years[1]}", flush=True)
            try:
                with redirect_stdout(log), redirect_stderr(log):
                    daily, record = validation.validate_site(site, cache_dir, dirs["REFL_CODE"], args.workers,
                                                             token, years)
            except Exception as error:  # keep validating other sites; record why this one failed
                records.append({"site": site, "error": f"{type(error).__name__}: {error}"})
                print(f"{site}: failed ({records[-1]['error']})", flush=True)
                continue
            record["description"] = validation.SITES.get(site)
            frames.append(daily)
            records.append(record)
            m = record["metrics"]
            print(f"{site}: {record['days_with_pbo_h2o']} PBO H2O days, RINEX {record['rinex_sources']}, "
                  f"{m['gnssrefl_default']['n_days']} paired; default bias {m['gnssrefl_default'].get('bias')}, "
                  f"matched ubRMSE {m['matched_to_pbo_h2o'].get('ubrmse')}, r {m['matched_to_pbo_h2o'].get('r')}",
                  flush=True)

    args.output_dir.mkdir(parents=True, exist_ok=True)
    daily = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()
    daily.to_csv(args.output_dir / "pbo_h2o_validation_daily.csv", index=False)
    pooled = {mode: validation.compare(daily[f"gnss_vwc_{key}"], daily["pbo_h2o_vwc"]) if len(daily) else {}
              for mode, key in (("gnssrefl_default", "default"), ("matched_to_pbo_h2o", "matched"))}
    output = {
        "description": "gnssrefl daily GNSS-IR soil moisture re-derived at PBO H2O sites and compared with the "
                       "published PBO H2O record for the same antennas and UTC days (processing consistency, "
                       "not independent accuracy).",
        "years": list(years),
        "units": {"vwc": "m³/m³, ~top 5 cm, ~1000 m² reflection footprint", "metrics": "GNSS minus PBO H2O; m³/m³ "
                  "except r and slope (GNSS on PBO H2O)"},
        "dry_floor_modes": {"gnssrefl_default": "tmin 0.05 m³/m³",
                            "matched_to_pbo_h2o": "tmin set so the mean of the lowest 15% of GNSS values in the "
                                                  "leveling window (both years pooled) equals that of PBO H2O on "
                                                  "the same days"},
        "vwc_settings": soil_moisture.settings_record(soil_moisture.GNSSREFL_DEFAULTS),
        "software": {"gnssrefl": version("gnssrefl"), "hatanaka": version("hatanaka")},
        "sources": [{"name": "PBO H2O per-site soil moisture CSV (release 2.5)", "url": pbo_h2o.product_url("<site>"),
                     "access_date": datetime.now(timezone.utc).date().isoformat()},
                    {"name": "EarthScope reflectometry (L2C) RINEX 2.11", "url": archives.EARTHSCOPE_REFLECTOMETRY}],
        "pooled_metrics": pooled,
        "sites": records,
        "log": str(log_path),
    }
    (args.output_dir / "pbo_h2o_validation.json").write_text(json.dumps(output, indent=2) + "\n")
    print(f"Wrote {args.output_dir}; gnssrefl log {log_path}")


if __name__ == "__main__":
    main()
