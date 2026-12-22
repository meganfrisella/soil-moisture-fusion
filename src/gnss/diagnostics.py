"""Per-pass GNSS-IR phase diagnostics: noise floor, morning/afternoon halves and rain response.

Inputs are gnssrefl's ``Files/<station>/raw.phase`` rows written by ``vwc``: one
row per satellite pass (arc) with the UTC day and hour, unwrapped L2C phase
(degrees) at the track's a-priori reflector height, and the track/epoch IDs.

* Per-pass anomaly: each track's (track, epoch) mean over the analysis window is
  removed and the sign flipped (gnssrefl's VWC falls as unwrapped phase rises),
  then scaled by gnssrefl's bare-soil slope 0.0148 m³/m³ per degree. Units are
  m³/m³-equivalent, with no vegetation correction and no leveling, so only
  changes are meaningful.
* Daily statistics: the mean anomaly of a UTC day's passes, and its standard
  error (across-pass SD / √n). The SE measures pass-to-pass scatter only; errors
  common to all passes (vegetation, dew, leveling) are not in it.
* Halves: passes split by local solar time (UTC hour + longitude/15) into
  morning (03–10 h) and afternoon (12–19 h), each requiring ≥ 3 passes.
* Rain days: ≥ ``RAIN_MM`` mm on the UTC day or the day before.
"""

from datetime import date, timedelta
from pathlib import Path

import numpy as np
import pandas as pd

VWC_PER_DEGREE = 0.0148          # gnssrefl phase-to-VWC slope, m³/m³ per degree (Small et al. 2016)
MORNING, AFTERNOON = (3, 10), (12, 19)   # local solar hours, [start, end)
MIN_HALF_PASSES = 3
RAIN_MM = 1.0
JUMP_M3M3 = 0.03


def read_raw_phase(path: Path) -> pd.DataFrame:
    """Per-pass rows of gnssrefl's raw.phase: UTC date and hour, unwrapped phase (degrees), track and epoch."""
    data = np.loadtxt(path, comments="%", ndmin=2)
    year, doy = data[:, 0].astype(int), data[:, 1].astype(int)
    return pd.DataFrame({"date": [date(y, 1, 1) + timedelta(days=int(d) - 1) for y, d in zip(year, doy)],
                         "hour_utc": data[:, 2], "phase": data[:, 17],
                         "track": data[:, 18].astype(int), "epoch": data[:, 19].astype(int)})


def pass_anomalies(arcs: pd.DataFrame, lon: float) -> pd.DataFrame:
    """Per-pass phase anomaly (m³/m³ equivalent) about each track's window mean, with local solar hour."""
    arcs = arcs.copy()
    track_mean = arcs.groupby(["track", "epoch"])["phase"].transform("mean")
    arcs["anomaly"] = -(arcs["phase"] - track_mean) * VWC_PER_DEGREE
    arcs["solar_hour"] = (arcs["hour_utc"] + lon / 15) % 24
    return arcs


def day_stats(arcs: pd.DataFrame) -> pd.DataFrame:
    """Daily mean pass anomaly, its standard error (SD/√n) and pass count, indexed by UTC date."""
    groups = arcs.groupby("date")["anomaly"]
    return pd.DataFrame({"anomaly": groups.mean(), "se": groups.std(ddof=1) / np.sqrt(groups.count()),
                         "n_passes": groups.count()})


def half_day(arcs: pd.DataFrame, hours: tuple[int, int], min_passes: int = MIN_HALF_PASSES) -> pd.Series:
    """Daily mean anomaly of passes in a local-solar-hour window; NaN with fewer than ``min_passes``."""
    half = arcs[(arcs["solar_hour"] >= hours[0]) & (arcs["solar_hour"] < hours[1])]
    groups = half.groupby("date")["anomaly"]
    return groups.mean().where(groups.count() >= min_passes)


def rain_days(precip_mm: pd.Series, threshold: float = RAIN_MM) -> pd.Series:
    """True where the day or the day before had ≥ ``threshold`` mm (input indexed by consecutive UTC days)."""
    wet = precip_mm >= threshold
    return wet | wet.shift(1, fill_value=False)


def change_stats(series: pd.Series, rain: pd.Series, jump: float = JUMP_M3M3) -> dict:
    """Day-to-day changes on rain vs other days: count, mean change (m³/m³) and share of rises > ``jump``."""
    change = series.diff()
    rain = rain.reindex(change.index).fillna(False).astype(bool)
    out = {}
    for label, mask in (("rain_days", rain), ("other_days", ~rain)):
        values = change[mask].dropna()
        out[label] = {"n": int(len(values)),
                      "mean_change": round(float(values.mean()), 4) if len(values) else None,
                      "share_rises_gt_jump": round(float((values > jump).mean()), 3) if len(values) else None}
    return out


def share_within_noise(series: pd.Series, se: pd.Series, k: float = 2.0) -> float | None:
    """Share of day-to-day changes smaller than k × the two days' combined standard error."""
    change = series.diff()
    noise = k * np.sqrt(se ** 2 + se.shift(1) ** 2)
    ok = change.notna() & noise.notna()
    return round(float((change[ok].abs() < noise[ok]).mean()), 3) if ok.any() else None


