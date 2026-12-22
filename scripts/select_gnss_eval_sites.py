"""Characterise operating CONUS GNSS stations and shortlist GNSS-IR evaluation candidates by class.

Every operating CONUS NOAA CORS (NCN) / NOTA station is described by:

* land cover: Annual NLCD 2025 (Collection 1 v2, 30 m, CONUS Albers) in a 5 × 5
  pixel (150 m) window centred on the antenna: most common class, its share of
  the window, and the developed share (classes 22–24);
* topsoil texture: SOLUS100 v1 sand and clay at 5 cm depth (%, 100 m, EPSG:5070),
  pixel containing the antenna;
* climate: TerraClimate 1991–2020 normals (``climate.terraclimate``), annual
  precipitation and reference ET (mm/yr), aridity index P/PET, and the number
  of April–October months with mean SWE > 10 mm.

Candidates must have ≤ 20 % developed pixels, a most-common class covering
≥ 50 % of the window and no snow months in April–October. Each class in
``CLASSES`` keeps its ``PER_CLASS`` best candidates, ranked by developed share
(ascending), most-common-class share (descending), then membership in both
networks. ``ANCHORS`` are added as-is: sites already screened and compared with
co-located probes. Candidates still need GNSS-IR screening
(``scripts/screen_gnss_sites.py``); this script does not check L2C, antenna,
antenna height or sampling.

Run from the repository root (needs the cached GNSS catalog snapshot, NLCD and
SOLUS100 rasters; TerraClimate files are downloaded if missing)::

    pixi run python scripts/select_gnss_eval_sites.py \
        --catalog-dir data/gnss_station_catalogs/2026-11-12 --output-dir metadata/gnss_ir

Outputs: ``conus_gnss_site_context.csv`` (all stations),
``conus_eval_candidates_stations.json`` (screening config) and
``conus_eval_2025_days.txt`` (UTC screening days, every 21st day of Apr–Oct 2025).
"""

import argparse
from datetime import date
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from pyproj import Transformer
import rasterio
from rasterio.windows import Window

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from climate import terraclimate  # noqa: E402
from gnss.catalogs import load_conus_operating  # noqa: E402
from ingest.downloads import utc_days  # noqa: E402

NLCD_PATH = Path("data/nlcd/annual_c1v2_2025/Annual_NLCD_LndCov_2025_CU_C1V2.tif")
SOLUS_DIR = Path("data/solus100/v100_2024_1")
NLCD_HALF_WINDOW = 2            # 5 × 5 pixels of 30 m
DEVELOPED = (22, 23, 24)
MAX_DEVELOPED = 0.2
MIN_MODE_SHARE = 0.5
SNOW_SWE_MM = 10.0
WINDOW_MONTHS = slice(3, 10)    # April–October
PER_CLASS = 3
SCREEN_START, SCREEN_END, SCREEN_STEP = date(2025, 4, 1), date(2025, 10, 31), 21
NLCD_NAMES = {11: "open water", 21: "developed, open space", 22: "developed, low", 23: "developed, medium",
              24: "developed, high", 31: "barren", 41: "deciduous forest", 42: "evergreen forest",
              43: "mixed forest", 52: "shrub/scrub", 71: "grassland/herbaceous", 81: "pasture/hay",
              82: "cultivated crops", 90: "woody wetlands", 95: "herbaceous wetlands"}
CLASSES = {
    "desert_shrubland": ("Hot desert shrubland, sandy (Southwest)",
                         lambda d: (d.aridity_index < 0.2) & (d.nlcd_mode == 52) & (d.sand_pct >= 60)),
    "shortgrass_steppe": ("Semi-arid shortgrass steppe (High Plains)",
                          lambda d: d.aridity_index.between(0.2, 0.35, inclusive="left") & (d.nlcd_mode == 71)
                          & d.lon.between(-110, -100)),
    "mixed_grass_prairie": ("Subhumid mixed-grass prairie (Great Plains)",
                            lambda d: d.aridity_index.between(0.35, 0.65, inclusive="left") & (d.nlcd_mode == 71)
                            & d.lon.between(-105, -95)),
    "corn_belt_cropland": ("Humid cropland (Corn Belt)",
                           lambda d: (d.nlcd_mode == 82) & (d.aridity_index >= 0.65) & (d.lon > -100)),
    "southeast_pasture": ("Humid subtropical pasture/grass (Southeast)",
                          lambda d: d.nlcd_mode.isin([71, 81]) & (d.aridity_index >= 0.65) & (d.lon > -95)
                          & (d.lat < 37)),
    "northeast_pasture": ("Humid continental pasture/grass (Mid-Atlantic, Upper Midwest)",
                          lambda d: d.nlcd_mode.isin([71, 81]) & (d.aridity_index >= 0.65) & (d.lon > -95)
                          & (d.lat >= 37)),
}
ANCHORS = {"COPR": ("mediterranean_shrub_grass", "Mediterranean coastal shrub/grass (California)"),
           "KSU1": ("tallgrass_prairie", "Tallgrass prairie, silty clay loam (Kansas)")}


def raster_windows(path, lon, lat, half):
    """Square pixel windows (2·half+1) around WGS84 points; returns arrays and the raster nodata value."""
    with rasterio.open(path) as raster:
        x, y = Transformer.from_crs(4326, raster.crs, always_xy=True).transform(np.asarray(lon), np.asarray(lat))
        fill = raster.nodata if raster.nodata is not None else 0
        windows = []
        for xi, yi in zip(x, y):
            row, col = raster.index(xi, yi)
            windows.append(raster.read(1, window=Window(col - half, row - half, 2 * half + 1, 2 * half + 1),
                                       boundless=True, fill_value=fill))
        return windows, raster.nodata


def land_cover(windows):
    """Most common NLCD class (ignoring fill 0 and 250), its share and the developed share per window."""
    rows = []
    for window in windows:
        valid = window[(window > 0) & (window != 250)]
        if not valid.size:
            rows.append((np.nan, np.nan, np.nan))
            continue
        classes, counts = np.unique(valid, return_counts=True)
        rows.append((int(classes[counts.argmax()]), counts.max() / window.size,
                     np.isin(window, DEVELOPED).mean()))
    return pd.DataFrame(rows, columns=["nlcd_mode", "nlcd_mode_share", "developed_share"])


def point_values(path, lon, lat):
    """Pixel value containing each point (NaN on nodata)."""
    windows, nodata = raster_windows(path, lon, lat, 0)
    values = np.array([float(w[0, 0]) for w in windows])
    if nodata is not None:
        values[values == nodata] = np.nan
    return values


def characterise(sites, climate_dir, nlcd_path, solus_dir):
    """One row per station with land cover, soil texture and climate."""
    frame = pd.DataFrame(sites)
    frame["networks"] = frame["networks"].map(";".join)
    lon, lat = frame["lon"].to_numpy(), frame["lat"].to_numpy()
    windows, _ = raster_windows(nlcd_path, lon, lat, NLCD_HALF_WINDOW)
    frame = pd.concat([frame, land_cover(windows)], axis=1)
    frame["nlcd_mode_name"] = frame["nlcd_mode"].map(NLCD_NAMES)
    frame["sand_pct"] = point_values(Path(solus_dir) / "sandtotal_5_cm_p.tif", lon, lat)
    frame["clay_pct"] = point_values(Path(solus_dir) / "claytotal_5_cm_p.tif", lon, lat)
    climate = terraclimate.site_climate(climate_dir, lat, lon)
    frame["ppt_mm_yr"] = climate["ppt_mm_yr"].round(1)
    frame["pet_mm_yr"] = climate["pet_mm_yr"].round(1)
    frame["aridity_index"] = climate["aridity_index"].round(3)
    frame["snow_months_apr_oct"] = (climate["swe_monthly_mm"][:, WINDOW_MONTHS] > SNOW_SWE_MM).sum(axis=1)
    return frame


def shortlist(frame, per_class=PER_CLASS):
    """Eligible stations assigned to classes (first matching class wins) plus anchors; ``per_class`` per class."""
    eligible = frame[(frame.developed_share <= MAX_DEVELOPED) & (frame.nlcd_mode_share >= MIN_MODE_SHARE)
                     & (frame.snow_months_apr_oct == 0) & ~frame.id.isin(ANCHORS)].copy()
    eligible["n_networks"] = eligible["networks"].str.count(";") + 1
    picks, taken = [], set()
    for key, (label, rule) in CLASSES.items():
        pool = eligible[rule(eligible) & ~eligible.id.isin(taken)]
        pool = pool.sort_values(["developed_share", "nlcd_mode_share", "n_networks", "id"],
                                ascending=[True, False, False, True]).head(per_class)
        taken.update(pool.id)
        picks.append(pool.assign(eval_class=key, eval_class_label=label, rank_in_class=range(1, len(pool) + 1)))
    anchors = frame[frame.id.isin(ANCHORS)].copy()
    anchors["eval_class"] = anchors.id.map(lambda i: ANCHORS[i][0])
    anchors["eval_class_label"] = anchors.id.map(lambda i: ANCHORS[i][1])
    anchors["rank_in_class"] = 1
    return pd.concat(picks + [anchors], ignore_index=True).drop(columns="n_networks", errors="ignore")


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--catalog-dir", type=Path, default=Path("data/gnss_station_catalogs/2026-11-12"))
    parser.add_argument("--climate-dir", type=Path, default=Path("data/terraclimate/climatology_1991_2020"))
    parser.add_argument("--nlcd", type=Path, default=NLCD_PATH)
    parser.add_argument("--solus-dir", type=Path, default=SOLUS_DIR)
    parser.add_argument("--per-class", type=int, default=PER_CLASS)
    parser.add_argument("--output-dir", type=Path, default=Path("metadata/gnss_ir"))
    args = parser.parse_args()

    print(terraclimate.fetch(args.climate_dir))
    sites, as_of = load_conus_operating(args.catalog_dir)
    frame = characterise(sites, args.climate_dir, args.nlcd, args.solus_dir)
    picks = shortlist(frame, args.per_class)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    frame.to_csv(args.output_dir / "conus_gnss_site_context.csv", index=False)

    columns = ["id", "networks", "lat", "lon", "eval_class", "eval_class_label", "rank_in_class", "nlcd_mode",
               "nlcd_mode_name", "nlcd_mode_share", "developed_share", "sand_pct", "clay_pct", "ppt_mm_yr",
               "pet_mm_yr", "aridity_index"]
    stations = [{"id": r.id, "networks": r.networks.split(";"), "latitude_deg": r.lat, "longitude_deg": r.lon,
                 **{c: (v.item() if hasattr(v, "item") else v) for c, v in r._asdict().items()
                    if c in columns[4:]}} for r in picks[columns].itertuples(index=False)]
    config = {
        "description": "GNSS-IR evaluation candidates, PER_CLASS per land-cover/climate/soil class plus anchors; "
                       "built by scripts/select_gnss_eval_sites.py. Not yet screened for GNSS-IR.",
        "catalog_snapshot": as_of.isoformat(),
        "rules": {"max_developed_share": MAX_DEVELOPED, "min_mode_share": MIN_MODE_SHARE,
                  "nlcd_window_m": 30 * (2 * NLCD_HALF_WINDOW + 1), "snow": f"no Apr-Oct month with SWE > {SNOW_SWE_MM} mm",
                  "classes": {k: v[0] for k, v in CLASSES.items()},
                  "anchors": {k: v[1] for k, v in ANCHORS.items()}},
        "sources": {"land_cover": "Annual NLCD 2025 Collection 1 v2 land cover (30 m)",
                    "soil": "SOLUS100 v1 sandtotal/claytotal at 5 cm (100 m)",
                    "climate": "TerraClimate 1991-2020 climatology (ppt, pet, swe; 1/24 degree)"},
        "units": {"latitude_deg/longitude_deg": "WGS84 degrees, east-positive longitude",
                  "sand_pct/clay_pct": "% by mass", "ppt_mm_yr/pet_mm_yr": "mm per year (1991-2020 mean)",
                  "aridity_index": "annual P / annual PET (dimensionless)",
                  "nlcd_mode_share/developed_share": "fraction of the 150 m window"},
        "stations": stations,
    }
    (args.output_dir / "conus_eval_candidates_stations.json").write_text(json.dumps(config, indent=2) + "\n")
    days = utc_days(SCREEN_START, SCREEN_END, SCREEN_STEP)
    (args.output_dir / "conus_eval_2025_days.txt").write_text(
        f"# Every {SCREEN_STEP}th UTC day, {SCREEN_START} through {SCREEN_END}\n"
        + "".join(f"{d.isoformat()}\n" for d in days))
    print(picks[["eval_class", "id", "networks", "lat", "lon", "nlcd_mode_name", "developed_share", "sand_pct",
                 "clay_pct", "ppt_mm_yr", "aridity_index"]].round(2).to_string(index=False))


if __name__ == "__main__":
    main()
