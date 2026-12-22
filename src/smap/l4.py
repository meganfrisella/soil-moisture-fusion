"""SMAP L4 surface soil moisture (SPL4SMGP v008) and its ensemble spread (SPL4SMAU v008) at points, via gaia-cli.

Product: 3-hourly model–data assimilation output (NASA GEOS Catchment model
with SMAP brightness temperatures assimilated) on the EASE-Grid 2.0 Global 9 km
grid (EPSG:6933, 1624 × 3856 cells). ``sm_surface`` is volumetric m³/m³ for the
0–5 cm layer; ``snow_mass`` is kg m⁻² (= mm SWE). Each granule is a 3-hour time
average labelled by its centre time in the file name (``..._20250701T013000_...``
= 00:00–03:00 UTC). DOI 10.5067/T5RUATAQREF8.

Uncertainty: the analysis-update product (``AU``, SPL4SMAU, DOI 10.5067/LWJ6TF5SZRG3)
gives, at each 3-hourly analysis time (00, 03, ..., 21 UTC, in the file name),
``sm_surface_analysis_ensstd``: the standard deviation (m³/m³, 0–5 cm) of the
assimilation ensemble's surface soil moisture after the update. It is the
system's own error estimate, not a validated error, and ensemble spread tends to
understate the true error. ``daily`` averages it per UTC day like the values; as
errors within a day are strongly correlated, that mean is used as the daily
value's uncertainty, not reduced by √8.

Reads: each granule stores each variable as one whole-globe chunk (about 4.4 MB
for ``sm_surface`` and 0.5 MB for ``snow_mass``, compressed), so one read of a
granule serves every site. ``fetch_points`` finds the granules with CMR
(``gaia_cli.earthdata.cmr_search``, newest processing of each kept) and reads the
two arrays with ``gaia_cli.dmrpp.open_arrays`` (the file's ``.dmrpp`` fetched with
an Earthdata token, the files signed in batches of 200 just before they are
read (``gaia_cli.earthdata.sign``; signed URLs last an hour), its chunks as
HTTP byte ranges; no HDF5 library). gaia-cli's ``smap-l4`` dataset stages the same
product as gridded stores. The values at each site's containing 9 km cell
(``smap.ease2.containing_cell``) are cached per granule in
``<cache_dir>/SPL4SMGP_008/points/<granule>.csv`` (EASE row, column, values); a
granule is read again only when a requested cell is missing from its cache, and
the new read keeps the cells already cached.
Needs ``EARTHDATA_TOKEN`` or Earthdata credentials (``nisar.catalog.earthdata_token``).
"""

from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from datetime import datetime
import os
from pathlib import Path
import re

import numpy as np
import pandas as pd

from smap import ease2

FILL = -9999.0
GROUP = "Geophysical_Data"
# Every array in the group (from a v008 granule's DMR++), so the parser skips the others
ARRAYS = {GROUP: (
    "baseflow_flux", "depth_to_water_table_from_surface", "free_surface_water_on_peat_flux", "heat_flux_ground",
    "heat_flux_latent", "heat_flux_sensible", "height_lowatmmodlay", "land_evapotranspiration_flux",
    "land_fraction_saturated", "land_fraction_snow_covered", "land_fraction_unsaturated", "land_fraction_wilting",
    "leaf_area_index", "mwrtm_vegopacity", "net_downward_longwave_flux", "net_downward_shortwave_flux",
    "overland_runoff_flux", "precipitation_total_surface_flux", "radiation_longwave_absorbed_flux",
    "radiation_shortwave_downward_flux", "sm_profile", "sm_profile_pctl", "sm_profile_wetness", "sm_rootzone",
    "sm_rootzone_pctl", "sm_rootzone_wetness", "sm_surface", "sm_surface_wetness", "snow_depth", "snow_mass",
    "snow_melt_flux", "snowfall_surface_flux", "soil_temp_layer1", "soil_temp_layer2", "soil_temp_layer3",
    "soil_temp_layer4", "soil_temp_layer5", "soil_temp_layer6", "soil_water_infiltration_flux",
    "specific_humidity_lowatmmodlay", "surface_pressure", "surface_temp", "temp_lowatmmodlay",
    "vegetation_greenness_fraction", "windspeed_lowatmmodlay")}


@dataclass(frozen=True)
class Product:
    """One SMAP L4 file type: its CMR collection, the group read and its arrays (name -> output column)."""

    short_name: str
    version: str
    collection_id: str
    group: str
    variables: dict
    arrays: dict


GPH = Product("SPL4SMGP", "008", "C3480440870-NSIDC_CPRD", GROUP,
              {"sm_surface": "sm_m3m3", "snow_mass": "snow_mass_kg_m2"}, ARRAYS)
AU = Product("SPL4SMAU", "008", "C3480440639-NSIDC_CPRD", "Analysis_Data",
             {"sm_surface_analysis_ensstd": "sm_ensstd_m3m3"},
             {"Analysis_Data": (
                 "sm_surface_analysis_ensstd", "surface_temp_analysis_ensstd", "sm_rootzone_analysis_ensstd",
                 "sm_surface_analysis", "sm_profile_analysis_ensstd", "sm_rootzone_analysis", "sm_profile_analysis",
                 "soil_temp_layer1_analysis", "soil_temp_layer1_analysis_ensstd", "surface_temp_analysis")})
CENTER_TIME = re.compile(r"_(\d{8}T\d{6})_")
BATCH = 200  # granules signed together, then read (well within the signed URLs' hour); progress per batch


def center_time(name: str) -> pd.Timestamp:
    """UTC time in a granule's file name: an SPL4SMGP mean's centre, an SPL4SMAU analysis time."""
    match = CENTER_TIME.search(name)
    if not match:
        raise ValueError(f"no granule centre time in {name}")
    return pd.Timestamp(datetime.strptime(match[1], "%Y%m%dT%H%M%S")).tz_localize("UTC")


def cells_window(grid: dict[str, np.ndarray], cells: list[tuple[int, int]],
                 window: tuple[slice, slice], variables: dict = GPH.variables) -> pd.DataFrame:
    """Values at ``cells`` (EASE row, column) from arrays read over ``window``; fill values become NaN."""
    rows, cols = window
    out = pd.DataFrame(cells, columns=["row", "column"])
    for name, column in variables.items():
        values = grid[name][[r - rows.start for r, _ in cells], [c - cols.start for _, c in cells]].astype(float)
        out[column] = np.where(values == FILL, np.nan, values)
    return out


def read_granule(url: str, cells: list[tuple[int, int]], product: Product = GPH,
                 signed: str | None = None) -> pd.DataFrame:
    """Values at ``cells`` in one granule, its arrays read once over the window the cells span.

    ``signed`` is the file's signed URL when already got; otherwise it is signed when first read.
    """
    from gaia_cli import dmrpp

    paths = [f"/{product.group}/{name}" for name in product.variables]
    arrays = dmrpp.open_arrays(url, paths, product.arrays, signed)
    rows = slice(min(r for r, _ in cells), max(r for r, _ in cells) + 1)
    cols = slice(min(c for _, c in cells), max(c for _, c in cells) + 1)
    grid = dict(zip(product.variables, dmrpp.read(arrays, paths, rows, cols)))
    return cells_window(grid, cells, (rows, cols), product.variables)


def cached_cells(path: Path, cells: set[tuple[int, int]]) -> pd.DataFrame | None:
    """A granule's cached values when they include every requested cell."""
    if not path.exists():
        return None
    table = pd.read_csv(path)
    return table if cells <= set(zip(table["row"], table["column"])) else None


def granules(start: datetime, stop: datetime, product: Product = GPH):
    """CMR items (newest processing per file time) for UTC [start, stop]; the files are global."""
    import geopandas as gpd
    from gaia_cli import earthdata
    from shapely.geometry import box

    world = gpd.GeoDataFrame(geometry=[box(-180, -85, 180, 85)], crs=4326)
    records = earthdata.cmr_search(product.collection_id, world, start.isoformat(), stop.isoformat())
    items = earthdata.newest([earthdata.cmr_item(r, ".h5") for r in records], key=lambda it: center_time(it.id))
    # CMR also returns granules whose 3-hour range only touches the window
    lo, hi = pd.Timestamp(start).tz_localize("UTC"), pd.Timestamp(stop).tz_localize("UTC")
    items = [it for it in items if lo <= center_time(it.id) <= hi]
    for item in items:
        if not item.assets["data"].href.endswith(".h5"):
            raise ValueError(f"{item.id}: expected an .h5 data URL, got {item.assets['data'].href}")
    return sorted(items, key=lambda it: center_time(it.id))


def fetch_points(cache_dir: Path, sites: dict[str, tuple[float, float]], start: datetime, stop: datetime,
                 workers: int = 16, product: Product = GPH) -> pd.DataFrame:
    """3-hourly values at each site's (lat, lon) containing cell, UTC [start, stop], read or reused per granule.

    Returns a long table: site, time_utc and the product's columns (SPL4SMGP: sm_m3m3, snow_mass_kg_m2;
    SPL4SMAU: sm_ensstd_m3m3), cached in ``<cache_dir>/<short name>_<version>/points``.
    """
    from gaia_cli import earthdata
    from nisar.catalog import earthdata_token

    cell_of = {sid: tuple(int(v) for v in ease2.containing_cell(lat, lon)) for sid, (lat, lon) in sites.items()}
    cells = sorted(set(cell_of.values()))
    folder = Path(cache_dir) / f"{product.short_name}_{product.version}" / "points"
    folder.mkdir(parents=True, exist_ok=True)
    items = granules(start, stop, product)
    todo = [it for it in items if cached_cells(folder / f"{it.id}.csv", set(cells)) is None]
    if todo:
        os.environ.setdefault(earthdata.TOKEN, earthdata_token())

    url = {it.id: it.assets["data"].href for it in todo}   # signing replaces the href; the .dmrpp sits by this

    def read_one(item):
        # Keep the cells cached by earlier reads, so other site sets stay cache hits
        path = folder / f"{item.id}.csv"
        earlier = set(zip(*pd.read_csv(path)[["row", "column"]].to_numpy().T)) if path.exists() else set()
        table = read_granule(url[item.id], sorted(set(cells) | {tuple(map(int, c)) for c in earlier}),
                             product, signed=item.assets["data"].href)
        partial = folder / f"{item.id}.csv.part"
        table.to_csv(partial, index=False)
        partial.rename(folder / f"{item.id}.csv")

    for k in range(0, len(todo), BATCH):
        batch = todo[k:k + BATCH]
        earthdata.sign(batch, ["data"])
        with ThreadPoolExecutor(workers) as pool:
            list(pool.map(read_one, batch))
        print(f"{product.short_name}: read {min(k + BATCH, len(todo))}/{len(todo)} granules", flush=True)

    frames = []
    for item in items:
        table = pd.read_csv(folder / f"{item.id}.csv").set_index(["row", "column"])
        for sid, cell in cell_of.items():
            frames.append({"site": sid, "time_utc": center_time(item.id), **table.loc[cell].to_dict()})
    return pd.DataFrame(frames, columns=["site", "time_utc", *product.variables.values()])


def daily(series: pd.DataFrame, min_values: int = 6) -> pd.DataFrame:
    """UTC-day means of the 3-hourly values (days with ≥ ``min_values`` of 8 present in the first column)."""
    columns = [c for c in series.columns if c not in ("site", "time_utc")]
    present = series.dropna(subset=columns[:1])
    grouped = present.groupby(present["time_utc"].dt.date)
    out = grouped[columns].mean()
    return out[grouped.size() >= min_values].rename_axis("date")
