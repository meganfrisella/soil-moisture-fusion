"""PBO H2O daily GNSS-IR soil moisture product (University of Colorado, release 2.5).

Source: the PBO H2O Data Portal per-site CSV files archived by EarthScope at
``https://data.earthscope.org/archive/gnss/products/ucb_h2o/by_site/<letter>/<site>_v1.csv``
(EarthScope bearer token required). Files are cached under
``<cache>/pbo_h2o/<site>_v1.csv``; an existing file is verified before reuse and
only missing files are downloaded.

Each row is one UTC day stamped 12:00 UTC. ``volumetric_soil_moisture`` and its
``vol_soil_moisture_sigma`` are m³/m³ (cm³ cm⁻³) for roughly the top 5 cm over
the ~1000 m² GPS-IR reflection footprint, retrieved from GPS L2C SNR phase with
the "veg-simple" vegetation correction and leveled so the lowest phase values
equal STATSGO residual soil moisture (Small et al. 2016, IEEE JSTARS,
doi:10.1109/JSTARS.2015.2504527; Chew, Small & Larson 2016, GPS Solutions,
doi:10.1007/s10291-015-0462-4). Records end in 2017. Header coordinates are
WGS84 latitude and east longitude (0–360°) in degrees.
"""

from datetime import date
from pathlib import Path
import urllib.request

import pandas as pd

from ingest.downloads import copy_response, publish_file

ARCHIVE = "https://data.earthscope.org/archive/gnss/products/ucb_h2o/by_site"
SOIL_MOISTURE_COLUMN = "volumetric_soil_moisture"
SIGMA_COLUMN = "vol_soil_moisture_sigma"


def product_url(site: str) -> str:
    """Archive URL of a site's PBO H2O CSV."""
    sta = site.lower()
    return f"{ARCHIVE}/{sta[0]}/{sta}_v1.csv"


def _columns(text: str) -> list[str]:
    """Column names from the '# Date, ...' header line, without units."""
    for line in text.splitlines():
        if line.startswith("# Date"):
            return [name.strip().split("(")[0].strip() for name in line.lstrip("#").split(",")]
    raise ValueError("PBO H2O file has no '# Date' column header")


def read(path: Path) -> pd.DataFrame:
    """Daily rows with soil moisture: ``date`` (UTC), ``vwc_m3_m3`` and ``sigma_m3_m3``."""
    text = Path(path).read_text()
    names = _columns(text)
    vwc, sigma = names.index(SOIL_MOISTURE_COLUMN), names.index(SIGMA_COLUMN)
    rows = []
    for line in text.splitlines():
        if line.startswith("#") or not line.strip():
            continue
        fields = line.split(",")
        if len(fields) > vwc and fields[vwc].strip():
            rows.append((date.fromisoformat(fields[0][:10]), float(fields[vwc]),
                         float(fields[sigma]) if len(fields) > sigma and fields[sigma].strip() else float("nan")))
    return pd.DataFrame(rows, columns=["date", "vwc_m3_m3", "sigma_m3_m3"])


def header_latlon(path: Path) -> tuple[float, float]:
    """WGS84 latitude and longitude (degrees east, −180..180) from the ``(Lat Lon Ht(m))`` header line."""
    for line in Path(path).read_text().splitlines():
        if "(Lat Lon Ht" in line:
            lat, lon = (float(v) for v in line.lstrip("#").split()[:2])
            return lat, (lon + 180) % 360 - 180
    raise ValueError(f"{path}: no (Lat Lon Ht(m)) header line")


def _validate(path: Path) -> None:
    """Reject downloads that are not a PBO H2O CSV with a soil-moisture column."""
    if SOIL_MOISTURE_COLUMN not in _columns(Path(path).read_text(errors="replace")):
        raise ValueError(f"{path}: no {SOIL_MOISTURE_COLUMN} column")


def fetch(site: str, cache_dir: Path, token: str | None) -> Path:
    """Verify the cached site CSV or download it (token needed only to download); return its path."""
    target = Path(cache_dir) / "pbo_h2o" / f"{site.lower()}_v1.csv"

    def write(handle):
        if not token:
            raise RuntimeError("EarthScope token required (EARTHSCOPE_TOKEN or ~/.earthscope/config)")
        request = urllib.request.Request(product_url(site), headers={"Authorization": f"Bearer {token}"})
        copy_response(request, handle)

    publish_file(target, write, _validate)
    return target
