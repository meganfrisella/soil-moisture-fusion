"""SMAP Enhanced L3 radiometer soil moisture (SPL3SMP_E v006) at points, via Harmony box subsets.

Product: daily global composite on the EASE-Grid 2.0 Global 9 km grid
(EPSG:6933), from the descending 6 am (``AM``) and ascending 6 pm (``PM``)
local-time passes; soil moisture (DCA algorithm) is volumetric m³/m³ for
roughly the top 5 cm averaged over the radiometer footprint (~33 km 3 dB,
posted at 9 km). DOI 10.5067/M20OXIZHY3RJ.

``fetch_site`` requests a small box (± ``BOX_HALF_DEG``) around a site for
the AM/PM soil moisture, quality flag and acquisition time through
``ingest.harmony``. ``site_series`` reads the 9 km cell containing the site
(``smap.ease2.containing_cell``), one row per pass with a retrieval: UTC
acquisition time (``tb_time_seconds`` since 2000-01-01 11:58:55.816 UTC), UTC
date, pass, soil moisture and whether ``retrieval_qual_flag`` bit 0 marks it
recommended (``smap.l2e.recommended``).
"""

from datetime import datetime, timedelta, timezone
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

from ingest import harmony
from smap import ease2
from smap.l2e import FILL, FLAG_FILL, recommended

SHORT_NAME = "SPL3SMP_E"
VERSION = "006"
COLLECTION_ID = "C2938664763-NSIDC_CPRD"
BOX_HALF_DEG = 0.1
TB_EPOCH = datetime(2000, 1, 1, 11, 58, 55, 816000, tzinfo=timezone.utc)
PASSES = {"AM": ("Soil_Moisture_Retrieval_Data_AM", ""), "PM": ("Soil_Moisture_Retrieval_Data_PM", "_pm")}
FIELDS = ("soil_moisture", "retrieval_qual_flag", "tb_time_seconds")
VARIABLES = [f"{group}/{field}{suffix}" for group, suffix in PASSES.values() for field in FIELDS]


def fetch_site(cache_dir: Path, site: str, lat: float, lon: float, start: datetime, stop: datetime) -> list[Path]:
    """Harmony box subsets (one file per daily granule) around a site, UTC [start, stop]."""
    request = harmony.describe(COLLECTION_ID, VARIABLES, start, stop,
                               bbox=(lon - BOX_HALF_DEG, lat - BOX_HALF_DEG, lon + BOX_HALF_DEG, lat + BOX_HALF_DEG))
    return harmony.fetch(cache_dir, f"{SHORT_NAME}_{VERSION}/{site}_{start:%Y%m%d}_{stop:%Y%m%d}", request)


def read_granule(path: Path, lat: float, lon: float) -> list[dict]:
    """AM/PM rows for the 9 km cell containing (lat, lon) in one subset file; passes without a retrieval are skipped."""
    row, column = ease2.containing_cell(lat, lon)
    y_center, x_center = ease2.cell_centers(row, column)
    out = []
    with h5py.File(path, "r") as data:
        i = ease2.index_of_center(data["y_global"][:], y_center)
        j = ease2.index_of_center(data["x_global"][:], x_center)
        for name, (group, suffix) in PASSES.items():
            moisture = float(data[f"{group}/soil_moisture{suffix}"][i, j])
            flag = int(data[f"{group}/retrieval_qual_flag{suffix}"][i, j])
            seconds = float(data[f"{group}/tb_time_seconds{suffix}"][i, j])
            if moisture == FILL or seconds == FILL:
                continue
            time_utc = TB_EPOCH + timedelta(seconds=seconds)
            out.append({"time_utc": pd.Timestamp(time_utc), "date": time_utc.date(), "pass": name,
                        "sm_m3m3": moisture, "retrieval_qual_flag": flag,
                        "recommended": bool(recommended(np.array([moisture]),
                                                        np.array([-1 if flag == FLAG_FILL else flag]))[0])})
    return out


def site_series(paths: list[Path], lat: float, lon: float) -> pd.DataFrame:
    """All AM/PM retrievals at the site's containing cell, sorted by UTC time."""
    rows = [r for path in paths for r in read_granule(path, lat, lon)]
    columns = ["time_utc", "date", "pass", "sm_m3m3", "retrieval_qual_flag", "recommended"]
    return pd.DataFrame(rows, columns=columns).sort_values("time_utc").drop_duplicates(["time_utc", "pass"]) \
        .reset_index(drop=True)
