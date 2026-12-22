"""NLDAS-2 Noah hourly soil moisture, rain and snow at points, via Harmony Giovanni time series.

Product: NLDAS Noah Land Surface Model L4 Hourly 0.125° V2.0
(``NLDAS_NOAH0125_H``, DOI 10.5067/T4OW83T8EXDO; Xia et al. 2012), driven by
NLDAS-2 forcing (gauge-based CPC precipitation, temporally disaggregated).
Values are for the 0.125° grid cell nearest the point, as reported by NASA
Giovanni's point time-series service (``giovanni-time-series-adapter`` in
Harmony; one CSV per variable). Timestamps are the UTC start of each hourly
record as Giovanni labels them.

Variables and the conversions applied:

* ``SoilM_0_10cm``: soil water in the 0–10 cm layer, kg m⁻²; divided by 100
  (1000 kg m⁻³ × 0.1 m) to give volumetric m³/m³ over 0–10 cm;
* ``Rainf``: liquid precipitation, kg m⁻² per hour (= mm/h) or kg m⁻² s⁻¹
  (× 3600) depending on the unit Giovanni reports;
* ``SWE``: snow water equivalent, kg m⁻² (= mm).
"""

from datetime import datetime
import io
from pathlib import Path

import pandas as pd

from ingest import harmony

SHORT_NAME = "NLDAS_NOAH0125_H"
VERSION = "2.0"
COLLECTION_ID = "C2069246977-GES_DISC"
GIOVANNI_PREFIX = "NLDAS_NOAH0125_H_2_0_"
VARIABLES = ("SoilM_0_10cm", "Rainf", "SWE")
SOIL_LAYER_KG_M2_PER_M3M3 = 100.0      # 1000 kg m⁻³ water × 0.10 m layer
MIN_HOURS = 20


def fetch_site(cache_dir: Path, site: str, lat: float, lon: float, start: datetime, stop: datetime,
               variable: str) -> Path:
    """One Giovanni CSV of hourly ``variable`` at the cell nearest (lat, lon), UTC [start, stop]."""
    request = harmony.describe(COLLECTION_ID, [GIOVANNI_PREFIX + variable], start, stop, point=(lon, lat),
                               output_format="text/csv")
    label = f"{SHORT_NAME}_{VERSION}/{site}_{variable}_{start:%Y%m%d}_{stop:%Y%m%d}"
    return harmony.fetch(cache_dir, label, request, rename=f"{variable}.csv")[0]


def read_csv(path: Path) -> tuple[dict, pd.DataFrame]:
    """Giovanni time-series CSV: header metadata (key → value) and hourly values (NaN for ``undef``)."""
    text = Path(path).read_text()
    head, _, body = text.partition("\n\n")
    meta = dict(line.split(",", 1) for line in head.splitlines() if "," in line)
    frame = pd.read_csv(io.StringIO(body))
    frame.columns = ["time_utc", "value"]
    frame["time_utc"] = pd.to_datetime(frame["time_utc"], utc=True)
    undef = float(meta.get("undef", "-9999"))
    frame.loc[frame["value"] == undef, "value"] = float("nan")
    return meta, frame


def to_physical(variable: str, meta: dict, frame: pd.DataFrame) -> pd.Series:
    """Hourly series in m³/m³ (soil), mm per hour (rain) or mm (SWE), indexed by UTC time."""
    unit = meta.get("unit", "").strip()
    values = frame.set_index("time_utc")["value"]
    if variable == "SoilM_0_10cm":
        if unit != "kg m-2":
            raise ValueError(f"unexpected SoilM_0_10cm unit {unit!r}")
        return values / SOIL_LAYER_KG_M2_PER_M3M3
    if variable == "Rainf":
        if unit in ("kg m-2", "kg/m^2", "mm"):
            return values
        if unit in ("kg m-2 s-1", "kg/m^2/s"):
            return values * 3600.0
        raise ValueError(f"unexpected Rainf unit {unit!r}")
    if variable == "SWE":
        if unit not in ("kg m-2", "kg/m^2"):
            raise ValueError(f"unexpected SWE unit {unit!r}")
        return values
    raise ValueError(f"unsupported variable {variable}")


def daily(hourly: dict[str, pd.Series], min_hours: int = MIN_HOURS) -> pd.DataFrame:
    """UTC-day soil moisture mean (m³/m³), rain total (mm) and SWE mean (mm), days with ≥ ``min_hours`` hours."""
    out = {}
    for variable, column, how in (("SoilM_0_10cm", "sm_0_10cm_m3m3", "mean"), ("Rainf", "rain_mm", "sum"),
                                  ("SWE", "swe_mm", "mean")):
        series = hourly[variable].dropna()
        grouped = series.groupby(series.index.date)
        values = grouped.mean() if how == "mean" else grouped.sum()
        out[column] = values[grouped.count() >= min_hours]
    return pd.DataFrame(out).rename_axis("date")
