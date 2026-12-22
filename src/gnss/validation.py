"""Validate this repository's gnssrefl soil-moisture chain against PBO H2O at the same antennas.

PBO H2O (``gnss.pbo_h2o``) published daily GPS-IR soil moisture for Plate
Boundary Observatory sites through 2017, computed from the same receivers'
L2C SNR data with the University of Colorado processing that gnssrefl's ``vwc``
descends from. Re-deriving those days with ``gnss.soil_moisture`` therefore
tests whether our gnssrefl configuration reproduces the published record; it
is a processing-consistency check, not an independent accuracy assessment
(PBO H2O itself was field-validated by Small et al. 2016, IEEE JSTARS,
doi:10.1109/JSTARS.2015.2504527: RMSE 0.038 m³/m³ at sparsely vegetated sites).

Sites and days: ``SITES`` are the only PBO H2O sites whose L2C SNR survives in
the EarthScope reflectometry ("special") archive for ``YEARS`` (2016–2017);
standard PBO RINEX 2 files from their Trimble NetRS receivers carry
semi-codeless L2 P(Y) SNR, which fails gnssrefl's L2C amplitude QC. Each site
is processed on exactly the UTC days on which PBO H2O published soil moisture
in those years (PBO H2O already removed snow-affected days), so both series
come from the same antenna and day set.

The chain is: EarthScope RINEX (``gnss.archives`` priority, which picks the
reflectometry archive for these site-days) → gnssrefl SNR → gnssir →
vwc_input → phase → vwc, with gnssrefl defaults (one leveling node per year
inside ``level_doys``). Leveling (the dry floor) is an offset, so it is
evaluated twice:

* ``gnssrefl_default``: ``tmin`` = 0.05 m³/m³ (gnssrefl's default);
* ``matched_to_pbo_h2o``: ``tmin`` shifted so the mean of the lowest 15 % of
  our values inside ``level_doys`` (pooled over both years) equals the same
  statistic of PBO H2O on the same days. This removes the dry-floor
  difference, leaving phase, vegetation-correction and track-selection
  differences.

PBO H2O used the median of the lowest 10 % of phase tied to STATSGO residual
moisture, so matching on the lowest 15 % (gnssrefl's own node statistic) is an
approximation. Values are m³/m³ for roughly the top 5 cm over the ~1000 m²
reflection footprint; rows pair the same UTC day. Metrics use GNSS minus
PBO H2O: bias, RMSE, unbiased RMSE (RMSE of anomalies about each series'
mean), Pearson r and the ordinary least-squares slope of GNSS on PBO H2O.

Call ``validate_site`` inside ``gnss.reflectometry.gnssrefl_environment``.
"""

from dataclasses import replace
from datetime import date
from pathlib import Path

import numpy as np
import pandas as pd

from gnss import pbo_h2o, soil_moisture

LEVEL_FRACTION = 0.15      # gnssrefl vwc: share of lowest leveling-window values averaged into the node
NETWORKS = ["NOTA"]        # PBO sites are NOTA; EarthScope holds their reflectometry and standard RINEX
YEARS = (2016, 2017)
SITES = {
    "P038": "Portales, NM: semi-arid grassland; Small et al. 2016 field-validation site; gnssrefl use case",
    "P360": "Island Park, ID: 1858 m montane meadow with seasonal snow",
}


def reference_days(reference: pd.DataFrame, years: tuple[int, int] = YEARS) -> list[date]:
    """Sorted UTC days in ``years`` (inclusive) on which the reference published soil moisture."""
    days = reference.loc[reference["vwc_m3_m3"].notna(), "date"]
    return sorted(d for d in days if years[0] <= d.year <= years[1])


def lowest_mean(values: pd.Series, fraction: float = LEVEL_FRACTION) -> float:
    """Mean of the lowest ``fraction`` of finite values, as gnssrefl's ``low_pct`` (all values if that rounds to 0)."""
    ordered = np.sort(values.dropna().to_numpy(dtype=float))
    if not len(ordered):
        raise ValueError("no values to level")
    count = int(np.round(len(ordered) * fraction))
    return float(ordered[: count or len(ordered)].mean())


def _in_window(frame: pd.DataFrame, level_doys: tuple[int, int]) -> pd.DataFrame:
    doy = pd.to_datetime(frame["date"]).dt.dayofyear
    return frame[(doy >= level_doys[0]) & (doy <= level_doys[1])]


def matched_tmin(gnss: pd.DataFrame, reference: pd.DataFrame, tmin: float, level_doys: tuple[int, int]) -> float:
    """``tmin`` that makes our leveling-window dry statistic equal the reference's on common days."""
    both = _in_window(gnss.merge(reference, on="date", suffixes=("_gnss", "_ref")), level_doys)
    if both.empty:
        raise ValueError("no common days inside the leveling window")
    return tmin + lowest_mean(both["vwc_m3_m3_ref"]) - lowest_mean(both["vwc_m3_m3_gnss"])


def compare(gnss: pd.Series, reference: pd.Series) -> dict:
    """Paired statistics (m³/m³) of GNSS minus reference over rows where both are finite."""
    ok = gnss.notna() & reference.notna()
    g, r = gnss[ok].to_numpy(dtype=float), reference[ok].to_numpy(dtype=float)
    out = {"n_days": int(ok.sum())}
    if out["n_days"] < 3:
        return out
    diff = g - r
    anomaly = (g - g.mean()) - (r - r.mean())
    out.update(bias=float(diff.mean()), rmse=float(np.sqrt(np.mean(diff ** 2))),
               ubrmse=float(np.sqrt(np.mean(anomaly ** 2))), r=float(np.corrcoef(g, r)[0, 1]),
               slope=float(np.polyfit(r, g, 1)[0]), mean_gnss=float(g.mean()), mean_reference=float(r.mean()))
    return {k: round(v, 4) if isinstance(v, float) else v for k, v in out.items()}


def validate_site(site: str, cache_dir: Path, refl_code: Path, workers: int, token: str | None,
                  years: tuple[int, int] = YEARS,
                  settings: soil_moisture.VwcSettings = soil_moisture.GNSSREFL_DEFAULTS) -> tuple[pd.DataFrame, dict]:
    """Daily PBO H2O vs gnssrefl VWC (default and matched dry floor) on PBO H2O's days in ``years``."""
    reference = pbo_h2o.read(pbo_h2o.fetch(site, cache_dir, token))
    days = reference_days(reference, years)
    if not days:
        raise ValueError(f"{site}: no PBO H2O soil moisture in {years[0]}-{years[1]}")
    reference = reference[reference["date"].isin(days)].reset_index(drop=True)
    record = {"site": site, "years": list(years), "days_with_pbo_h2o": len(days),
              **soil_moisture.prepare_snr(site, NETWORKS, days, cache_dir, refl_code, workers)}
    used = soil_moisture.prepare_phase(site, days, refl_code, settings)
    default = soil_moisture.level_vwc(site, used, refl_code, settings)
    tmin = matched_tmin(default, reference[["date", "vwc_m3_m3"]], settings.tmin, settings.level_doys)
    matched = soil_moisture.level_vwc(site, used, refl_code, replace(settings, tmin=tmin))
    daily = (pd.DataFrame({"date": days})
             .merge(reference.rename(columns={"vwc_m3_m3": "pbo_h2o_vwc", "sigma_m3_m3": "pbo_h2o_sigma"}),
                    on="date", how="left")
             .merge(default.rename(columns={"vwc_m3_m3": "gnss_vwc_default"}), on="date", how="left")
             .merge(matched.rename(columns={"vwc_m3_m3": "gnss_vwc_matched"}), on="date", how="left"))
    daily.insert(0, "site", site)
    record.update(days_with_gnss_vwc=int(daily["gnss_vwc_default"].notna().sum()),
                  tmin={"gnssrefl_default": settings.tmin, "matched_to_pbo_h2o": round(tmin, 4)},
                  metrics={"gnssrefl_default": compare(daily["gnss_vwc_default"], daily["pbo_h2o_vwc"]),
                           "matched_to_pbo_h2o": compare(daily["gnss_vwc_matched"], daily["pbo_h2o_vwc"])})
    return daily, record
