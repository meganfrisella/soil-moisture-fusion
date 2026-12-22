"""TerraClimate 1991–2020 monthly climatology: caching and point sampling.

Source: TerraClimate v1.1 climatology (Abatzoglou et al. 2018, Scientific Data,
doi:10.1038/sdata.2017.191), served without login by the University of Idaho
THREDDS file server. One global netCDF-4 file per variable, 12 calendar months,
1/24° (~4 km) WGS84 latitude/longitude grid of cell centres:

* ``ppt``: mean monthly precipitation, mm/month;
* ``pet``: mean monthly reference evapotranspiration (Penman–Monteith), mm/month;
* ``swe``: mean end-of-month snow water equivalent, mm.

Values are 1991–2020 means; they describe a site's typical climate, not any
particular year. Point values are the containing grid cell (nearest centre);
no interpolation.
"""

from pathlib import Path

import h5py
import numpy as np

from ingest.downloads import copy_response, publish_file

BASE_URL = "http://thredds.northwestknowledge.net:8080/thredds/fileServer/TERRACLIMATE_ALL/climatology"
PERIOD = "19912020"
VARIABLES = ("ppt", "pet", "swe")
HDF5_SIGNATURE = b"\x89HDF\r\n\x1a\n"


def file_name(variable, period=PERIOD):
    """Archive file name for one climatology variable."""
    return f"TerraClimate_{period}_{variable}.nc"


def _validate(variable):
    def validate(path):
        with open(path, "rb") as handle:
            if handle.read(len(HDF5_SIGNATURE)) != HDF5_SIGNATURE:
                raise ValueError(f"{path} is not netCDF-4/HDF5")
        with h5py.File(path, "r") as data:
            if data[variable].shape[0] != 12:
                raise ValueError(f"{path}: expected 12 months of {variable}")
    return validate


def fetch(cache_dir, variables=VARIABLES, opener=None):
    """Verify or download the climatology files; returns {file name: status}."""
    cache_dir = Path(cache_dir)
    status = {}
    for variable in variables:
        target = cache_dir / file_name(variable)
        url = f"{BASE_URL}/{file_name(variable)}"
        status[target.name] = publish_file(
            target, lambda out, url=url: copy_response(url, out, opener=opener), _validate(variable))
    return status


def _decode(dataset, raw):
    """Apply netCDF packing attributes and fill values."""
    values = raw.astype("float64")
    fill = dataset.attrs.get("_FillValue")
    if fill is not None:
        values[raw == np.asarray(fill).item()] = np.nan
    scale = dataset.attrs.get("scale_factor")
    offset = dataset.attrs.get("add_offset")
    if scale is not None:
        values *= np.asarray(scale).item()
    if offset is not None:
        values += np.asarray(offset).item()
    return values


def nearest_index(axis, values):
    """Index of the nearest cell centre on a regularly spaced 1-D axis (ascending or descending)."""
    axis = np.asarray(axis, dtype="float64")
    step = axis[1] - axis[0]
    index = np.rint((np.asarray(values, dtype="float64") - axis[0]) / step).astype(int)
    return np.clip(index, 0, len(axis) - 1)


def monthly_at(path, variable, lat, lon):
    """(n points, 12) monthly climatology at WGS84 points (degrees, east-positive longitude)."""
    with h5py.File(path, "r") as data:
        rows = nearest_index(data["lat"][:], lat)
        cols = nearest_index(data["lon"][:], lon)
        dataset = data[variable]
        out = np.empty((len(rows), 12))
        # Read one bounding block (all points), then index it; avoids per-point HDF5 reads.
        r0, r1, c0, c1 = rows.min(), rows.max() + 1, cols.min(), cols.max() + 1
        block = _decode(dataset, dataset[:, r0:r1, c0:c1])
        out[:] = block[:, rows - r0, cols - c0].T
    return out


def site_climate(cache_dir, lat, lon):
    """Annual precipitation and PET (mm/yr), aridity index P/PET, and monthly SWE (mm) at points."""
    cache_dir = Path(cache_dir)
    ppt = monthly_at(cache_dir / file_name("ppt"), "ppt", lat, lon)
    pet = monthly_at(cache_dir / file_name("pet"), "pet", lat, lon)
    swe = monthly_at(cache_dir / file_name("swe"), "swe", lat, lon)
    annual_ppt, annual_pet = ppt.sum(axis=1), pet.sum(axis=1)
    with np.errstate(divide="ignore", invalid="ignore"):
        aridity = np.where(annual_pet > 0, annual_ppt / annual_pet, np.nan)
    return {"ppt_mm_yr": annual_ppt, "pet_mm_yr": annual_pet, "aridity_index": aridity, "swe_monthly_mm": swe}
