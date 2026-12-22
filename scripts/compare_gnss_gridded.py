"""Compare daily GNSS-IR soil moisture with NLDAS-2 Noah, SMAP L3, SMAP L4 and NISAR SME2 at GNSS sites.

Run from the repository root after ``scripts/gnss_ir_daily.py`` has written
``gnss_vwc_daily.csv`` and ``passes/<site>_passes.csv`` for the sites::

    pixi run python scripts/compare_gnss_gridded.py \
        --sites-config metadata/gnss_ir/conus_eval_sites.json \
        --gnss-dir outputs/gnss_ir/conus_eval_2025/gnss_ir \
        --start 2025-04-01 --end 2025-10-31 \
        --cache-dir data/gridded_points --output-dir outputs/gnss_ir/conus_eval_2025

Prerequisites: Earthdata credentials (``EARTHDATA_USER``/``EARTHDATA_PASS`` or
``~/.earthdata/config``) with the NSIDC and GES DISC applications approved.
NLDAS-2 and SMAP L3 are fetched through NASA Harmony (``ingest.harmony``) as
point time series (NLDAS) or small box subsets (SMAP L3); SMAP L4 is read from
NSIDC through each granule's DMR++ index with gaia-cli, once per granule for all
sites (``smap.l4``; SPL4SMGP values and SPL4SMAU ensemble spread); NISAR SME2 is
read from ASF through HTTP byte ranges of each granule, only the cells holding the
sites (``nisar.points``). Both need an Earthdata token, fetched with the
credentials when ``EARTHDATA_TOKEN`` is unset. Everything is cached under
``--cache-dir`` and cached data are reused without contacting NASA.
``--products`` limits the products fetched and compared (e.g. ``--products
nldas l3`` while SMAP L4 jobs are still running; omitted products are left blank).
``--fetch-only`` downloads products without needing GNSS-IR outputs;
``--plot-only`` redraws from ``daily.csv`` and ``diagnostics.json``. Sites with no
GNSS-IR days, with neither product values at their cells (e.g. coastal cells
masked as water) nor a probe, or named in ``--exclude-sites`` are left out of the
figures and listed under ``dropped_sites``.

With ``--probes`` only the GNSS sites paired with a probe (``insitu.probe_pairs.PAIRS``)
are compared: each probe's ~5 cm UTC-day mean (m³/m³, from at least 18 hourly
values; USCRN and NRCS AWDB, cached under ``--probe-cache-dir``) is added as one
more series and compared with GNSS-IR, each panel title names the GNSS station's
NLCD 2025 land cover (majority in a 150 m window, from ``--site-context``) and its
probe, and the morning/afternoon halves are shifted to the probe's mean and drawn
against the probe alone (``rain_diurnal_products.png`` then shows no products).
Products are always taken at the GNSS station's coordinates (``--sites-config``),
not the probe's, where their cells differ. For example::

    pixi run python scripts/compare_gnss_gridded.py \
        --sites-config metadata/gnss_ir/conus_ismn_probe_1000m_stations.json \
        --gnss-dir outputs/gnss_ir/probe_pairs_2026_jun_nov/gnss_ir --probes \
        --start 2026-06-01 --end 2026-11-20 \
        --output-dir outputs/gnss_ir/probe_pairs_2026_jun_nov/products

Per site and UTC day (``daily.csv``; m³/m³ unless noted):

* GNSS-IR: gnssrefl daily VWC (~0–5 cm, ~1000 m² footprint; leveled so the
  driest 15 % of window days equal 0.05 m³/m³, an assumption that sets absolute
  values only) and, when ``gnss_vwc_daily.csv`` has it, its standard error
  ``gnss_se`` from the scatter of the passes gnssrefl averaged that day
  (``gnss.soil_moisture.daily_se``; pass-to-pass scatter only); per-pass phase anomaly mean,
  standard error and count; morning (03–10 h local solar) and afternoon
  (12–19 h) means (``gnss.diagnostics``);
* NLDAS-2 Noah 0–10 cm soil moisture (daily mean of hourly values at the
  nearest 0.125° cell), rain (mm/day, UTC-day total) and SWE (mm, daily mean)
  (``nldas.noah``);
* SMAP L4 0–5 cm ``sm_surface`` (daily mean of eight 3-hour values) and snow
  mass at the containing 9 km cell, and ``l4_sd``, the daily mean of SPL4SMAU's
  3-hourly ensemble standard deviation of surface soil moisture (``smap.l4``);
* NISAR SME2 0–5 cm soil moisture at the 200 m cell containing the site, the mean
  of that UTC day's acquisitions (``nisar_n``; quality flag not applied;
  ``nisar.points``): ``nisar``, the product's average of its algorithm retrievals
  (recommended ones only, when any are), with its reported uncertainty
  (``nisar_unc``), and each algorithm's own retrieval, ``nisar_pmi``,
  ``nisar_tsr`` and ``nisar_dsg``, and its reported uncertainty, ``nisar_pmi_unc``,
  ``nisar_tsr_unc`` and ``nisar_dsg_unc`` (blank on days it did not run);
* SMAP L3 AM (6 am) and PM (6 pm local) retrievals at the containing 9 km cell
  and their quality flag (``l3_am_recommended``, ``l3_pm_recommended``, kept for
  reference only); ``l3_daily`` averages all of that day's retrievals, whatever
  the flag (``smap.l3e``).

Statistics (``diagnostics.json``) use ``gnss.validation.compare`` (bias, RMSE,
ubRMSE, Pearson r, slope; m³/m³) on days where both series exist: GNSS-IR daily
values against NLDAS, SMAP L4 and SMAP L3 daily values (all retrievals); with a
probe, GNSS-IR, each product and each NISAR algorithm against the probe (``probe_vs``), and the same on
the 15- and 30-day moving means (``probe_vs_smoothed``; overlapping windows, so
``n_days`` overstates the independent samples about window-fold); rain response (rain day = NLDAS ≥ 1 mm that day or
the day before; share of day-to-day rises > 0.03 m³/m³) for GNSS-IR and each
product; GNSS-IR noise (median daily SE, share of changes within 2 SE); and
morning/afternoon daily values against each product. Snow days (NLDAS SWE
> 1 mm) are excluded from all statistics and shaded in the figures.

Figures draw every series as a daily line, joined across gaps of up to
``MAX_GAP_DAYS`` missing days and broken across longer ones (SMAP L3 is the
daily mean of that day's AM and PM retrievals), except NISAR, drawn as its TSR
algorithm's retrieval (the averaged product is compared, not drawn), whose
acquisitions are days apart: a line joined across any gap: ``rain_products.png`` (GNSS-IR with the
products and NLDAS rain), ``rain_products_uncertainty.png`` (the same with ± 1σ
uncertainty: GNSS-IR's daily standard error and SMAP L4's ensemble SD shaded,
TSR's reported uncertainty shaded between acquisitions; SMAP L3's file field is never filled,
NLDAS-2 and the probes report none), ``rain_products_15d.png`` and ``rain_products_30d.png`` (low-frequency trends: each
series' centred 15- or 30-day moving mean over snow-free days, ``smoothed``; no
bands) and ``rain_diurnal_products.png`` (GNSS-IR
morning and afternoon values, each shifted by one per-site constant so the
all-pass anomaly has the reference product's mean over common days: SMAP L4
when compared, otherwise NLDAS-2, with the products).
"""

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import date, datetime
import json
import math
from pathlib import Path
import sys
import textwrap

import matplotlib
matplotlib.use("Agg")
import matplotlib.dates as mdates  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from gnss import diagnostics  # noqa: E402
from gnss.validation import compare  # noqa: E402
from ingest.downloads import utc_days  # noqa: E402
from insitu import probe_pairs  # noqa: E402
from maps.station_catalogs import Catalog  # noqa: E402
from nisar import points as nisar_points  # noqa: E402
from nldas import noah  # noqa: E402
from smap import l3e, l4  # noqa: E402

SNOW_SWE_MM = 1.0
MAX_GAP_DAYS = 3
# Okabe-Ito hues for the chromatic series; the probe (solid) and SMAP L3 (dashed) are neutral. NISAR's purple
# sits 7.6 ΔE from SMAP L4's green under deuteranopia, so NISAR is always drawn as ringed dots, never a line.
COLORS = {"gnss": "#D55E00", "nldas": "#0072B2", "l4": "#009E73", "l3": "#5A6478", "probe": "#1F2328",
          "nisar": "#CC79A7", "morning": "#CC79A7", "afternoon": "#D55E00", "rain": "#8C8C8C", "snow": "#E6E4DF"}
BAND_ALPHA = 0.22
STYLES = {"l3": "--"}
# Type sizes (pt) for slide use: figure title, panel titles, axes, legend, footnote
FONTS = {"title": 28, "panel": 21, "tick": 17, "axis": 18, "legend": 19, "note": 16, "strip": 17}
PRODUCTS = ("nldas", "l3", "l4", "nisar")
PRODUCT_COLUMNS = {"nldas": "nldas", "l3": "l3_daily", "l4": "l4", "nisar": "nisar"}
NAMES = {"nldas": "NLDAS-2", "l3": "SMAP L3", "l4": "SMAP L4", "nisar": "NISAR", "probe": "5 cm probe"}
COMPARED = {"probe": "probe", **PRODUCT_COLUMNS}
# NISAR algorithm retrievals and their uncertainties: daily.csv column -> nisar.points column
NISAR_ALGORITHMS = {f"nisar_{a.lower()}": f"sm_{a.lower()}_m3m3" for a in ("PMI", "TSR", "DSG")}
NISAR_UNCERTAINTY = {f"{k}_unc": v.replace("sm_", "sm_uncertainty_", 1) for k, v in NISAR_ALGORITHMS.items()}
# Series compared with the probe, probe as reference
PROBE_COMPARED = {"gnss": "gnss", **PRODUCT_COLUMNS, **{k: k for k in NISAR_ALGORITHMS}}
# daily.csv columns filled from SMAP L4, NISAR and SMAP L3; blank when a product is not fetched or compared
PRODUCT_DAILY_COLUMNS = ("l4", "l4_snow_kg_m2", "l4_sd", "nisar", "nisar_unc", "nisar_n", *NISAR_ALGORITHMS,
                         *NISAR_UNCERTAINTY, "l3_am", "l3_am_recommended", "l3_pm", "l3_pm_recommended", "l3_daily")
# NISAR as drawn in the figures: the TSR algorithm's retrieval and its reported uncertainty
NISAR_SHOWN, NISAR_SHOWN_UNC = "nisar_tsr", "nisar_tsr_unc"
# Low-frequency comparison: centred moving means over these windows (days) of the compared series
SMOOTH_DAYS = (15, 30)
SMOOTHED = ("gnss", "probe", *PRODUCT_COLUMNS.values(), *NISAR_ALGORITHMS)
NISAR_MIN_DAYS = 2   # NISAR acquisition days needed in a window (daily series need half the window)


def fetch_site_products(site: dict, start: date, end: date, cache_dir: Path, products=PRODUCTS) -> dict:
    """Fetch (or reuse) the requested gridded products for one site; returns paths per product.

    NLDAS is always fetched: its rain and SWE define rain and snow days. SMAP L4 is read for all
    sites at once (``fetch_l4``).
    """
    lat, lon, sid = site["latitude_deg"], site["longitude_deg"], site["id"]
    t0, t1 = datetime(start.year, start.month, start.day), datetime(end.year, end.month, end.day, 23, 59, 59)
    out = {variable: noah.fetch_site(cache_dir, sid, lat, lon, t0, t1, variable) for variable in noah.VARIABLES}
    if "l3" in products:
        out["l3"] = l3e.fetch_site(cache_dir, sid, lat, lon, t0, t1)
    return out


def fetch_all(sites: list[dict], start: date, end: date, cache_dir: Path, workers: int, products=PRODUCTS) -> dict:
    """Run every site's Harmony requests concurrently (Harmony queues server-side work per job)."""
    results = {}
    with ThreadPoolExecutor(max_workers=workers) as pool:
        futures = {pool.submit(fetch_site_products, s, start, end, cache_dir, products): s["id"] for s in sites}
        for future in as_completed(futures):
            sid = futures[future]
            try:
                results[sid] = future.result()
                print(f"{sid}: products ready", flush=True)
            except Exception as error:  # report and continue with the other sites
                results[sid] = {"error": f"{type(error).__name__}: {error}"}
                print(f"{sid}: product fetch failed: {error}", flush=True)
    return results


def where(sites: list[dict]) -> dict[str, tuple[float, float]]:
    return {s["id"]: (s["latitude_deg"], s["longitude_deg"]) for s in sites}


def fetch_l4(sites: list[dict], start: date, end: date, cache_dir: Path, workers: int, product=l4.GPH) -> pd.DataFrame:
    """SMAP L4 3-hourly values (SPL4SMGP) or ensemble spread (SPL4SMAU) at every site's cell, UTC days [start, end]."""
    t0, t1 = datetime(start.year, start.month, start.day), datetime(end.year, end.month, end.day, 23, 59, 59)
    return l4.fetch_points(cache_dir, where(sites), t0, t1, workers=workers, product=product)


def fetch_probes(sites: list[dict], start: date, end: date, cache_dir: Path) -> dict[str, pd.Series]:
    """Each paired probe's ~5 cm UTC-day mean (m³/m³), by GNSS site."""
    catalog = Catalog(cache_dir)
    out = {}
    for site in sites:
        hourly, _, _ = probe_pairs.hourly(catalog, site["id"], start, end)
        out[site["id"]] = probe_pairs.probe_daily(hourly, probe_pairs.STANDARD_DEPTHS_CM.index(5))
    return out


def site_daily(site: dict, paths: dict, gnss_daily: pd.DataFrame, passes_dir: Path, days: list[date],
               probe: pd.Series | None = None) -> pd.DataFrame:
    """One row per UTC day with GNSS-IR, per-pass statistics, the probe and the products (blank when absent).

    ``probe`` is the paired probe's ~5 cm daily mean indexed by date.
    """
    lat, lon, sid = site["latitude_deg"], site["longitude_deg"], site["id"]
    frame = pd.DataFrame(index=pd.Index(days, name="date"))
    gnss = gnss_daily[gnss_daily["site"] == sid].set_index("date")
    frame["gnss"] = gnss["vwc_m3_m3"].reindex(frame.index)
    frame["gnss_se"] = gnss["vwc_se_m3_m3"].reindex(frame.index) if "vwc_se_m3_m3" in gnss else np.nan
    passes_file = passes_dir / f"{sid}_passes.csv"
    if passes_file.exists():
        arcs = pd.read_csv(passes_file, parse_dates=["date"])
        arcs["date"] = arcs["date"].dt.date
        arcs = diagnostics.pass_anomalies(arcs[arcs["date"].isin(days)], lon)
        stats = diagnostics.day_stats(arcs)
        frame[["pass_anomaly", "pass_se", "n_passes"]] = stats.reindex(frame.index)
        frame["morning"] = diagnostics.half_day(arcs, diagnostics.MORNING).reindex(frame.index)
        frame["afternoon"] = diagnostics.half_day(arcs, diagnostics.AFTERNOON).reindex(frame.index)
    frame["probe"] = probe.reindex(frame.index) if probe is not None else np.nan
    hourly = {}
    for variable in noah.VARIABLES:
        meta, values = noah.read_csv(paths[variable])
        hourly[variable] = noah.to_physical(variable, meta, values)
    frame = frame.join(noah.daily(hourly).rename(columns={"sm_0_10cm_m3m3": "nldas"}))
    if "l4" in paths:
        frame = frame.join(l4.daily(paths["l4"]).rename(columns={"sm_m3m3": "l4", "snow_mass_kg_m2": "l4_snow_kg_m2"}))
    if "l4_spread" in paths:
        frame = frame.join(l4.daily(paths["l4_spread"]).rename(columns={"sm_ensstd_m3m3": "l4_sd"}))
    if "nisar" in paths:
        frame = frame.join(nisar_points.daily(paths["nisar"]).rename(
            columns={"sm_m3m3": "nisar", "sm_uncertainty_m3m3": "nisar_unc", "n_acquisitions": "nisar_n",
                     **{v: k for k, v in {**NISAR_ALGORITHMS, **NISAR_UNCERTAINTY}.items()}}))
    if "l3" in paths:
        l3 = l3e.site_series(paths["l3"], lat, lon)
        for name in ("AM", "PM"):
            part = l3[l3["pass"] == name].drop_duplicates("date").set_index("date")
            frame[f"l3_{name.lower()}"] = part["sm_m3m3"].reindex(frame.index)
            frame[f"l3_{name.lower()}_recommended"] = part["recommended"].reindex(frame.index)
        frame["l3_daily"] = l3.groupby("date")["sm_m3m3"].mean().reindex(frame.index)
    frame = with_columns(frame, PRODUCT_DAILY_COLUMNS)
    frame["snow"] = frame["swe_mm"] > SNOW_SWE_MM
    return frame


def with_columns(frame: pd.DataFrame, columns) -> pd.DataFrame:
    """``frame`` with each of ``columns`` it lacks added as a blank (NaN) column."""
    return frame.reindex(columns=[*frame.columns, *(c for c in columns if c not in frame)])


def smoothed(frame: pd.DataFrame, days: int) -> pd.DataFrame:
    """``frame`` with each compared series replaced by its centred ``days``-day moving mean over snow-free days.

    Snow days are left out of every window and blank in the result. A window needs half its days with
    values for a daily series, and ``NISAR_MIN_DAYS`` acquisition days for NISAR and its algorithms.
    ``frame`` has one row per calendar day, so a window of rows is a window of days.
    """
    clear = ~frame["snow"].fillna(False).astype(bool)
    out = frame.copy()
    for column in SMOOTHED:
        need = NISAR_MIN_DAYS if column.startswith("nisar") else math.ceil(days / 2)
        mean = frame[column].where(clear).rolling(days, center=True, min_periods=need).mean()
        out[column] = mean.where(clear)
    return out


def site_report(frame: pd.DataFrame) -> dict:
    """Statistics for one site on snow-free days (see module docstring)."""
    clear = frame[~frame["snow"].fillna(False).astype(bool)]
    rain = diagnostics.rain_days(clear["rain_mm"].fillna(0.0))
    vs = {name: compare(clear["gnss"], clear[column]) for name, column in COMPARED.items()}
    report = {"days": len(frame), "snow_days": int(frame["snow"].sum()), "gnss_days": int(frame["gnss"].notna().sum()),
              "l3_days": int(frame["l3_daily"].notna().sum()),
              "rain_total_mm": round(float(frame["rain_mm"].sum()), 1), "rain_days": int(rain.sum()),
              "gnss_vs": vs,
              # Each series against the probe (probe as reference), where a probe exists
              "probe_vs": ({name: compare(clear[column], clear["probe"])
                            for name, column in PROBE_COMPARED.items()}
                           if clear["probe"].notna().any() else {}),
              # The same on the centred moving means (smoothed); days overlap, so n_days counts overlapping windows
              "probe_vs_smoothed": ({f"{w}d": {name: compare(smooth[column], smooth["probe"])
                                               for name, column in PROBE_COMPARED.items()}
                                     for w, smooth in ((w, smoothed(frame, w)) for w in SMOOTH_DAYS)}
                                    if clear["probe"].notna().any() else {}),
              "rain_response": {name: diagnostics.change_stats(clear[name], rain)
                                for name in ("gnss", "probe", "nldas", "l4")},
              "noise": {"median_daily_se": None, "share_changes_within_2se": None}}
    if "pass_se" in clear:
        report["noise"] = {"median_daily_se": round(float(clear["pass_se"].median()), 4),
                           "median_passes_per_day": float(clear["n_passes"].median()),
                           "share_changes_within_2se": diagnostics.share_within_noise(clear["gnss"], clear["pass_se"])}
        halves = {}
        for half in ("morning", "afternoon"):
            halves[half] = {f"vs_{name}": compare(clear[half], clear[column]).get("r")
                            for name, column in COMPARED.items()}
            halves[half]["days"] = int(clear[half].notna().sum())
        report["halves_r"] = halves
    return report


def style(ax):
    ax.grid(axis="y", color="#e3e3e3", lw=0.8)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)


def date_axis(ax, start, end):
    ax.set_xlim(pd.Timestamp(start), pd.Timestamp(end) + pd.Timedelta(days=1))
    ax.xaxis.set_major_locator(mdates.MonthLocator())
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%b"))


def shade_snow(ax, frame):
    for day in frame.index[frame["snow"].fillna(False).astype(bool)]:
        ax.axvspan(pd.Timestamp(day), pd.Timestamp(day) + pd.Timedelta(days=1), color=COLORS["snow"], lw=0, zorder=0)


def reference_product(frame) -> str:
    """Series the morning/afternoon halves are shifted to: the probe, else SMAP L4, else NLDAS-2."""
    return next(name for name in ("probe", "l4", "nldas") if frame[name].notna().any() or name == "nldas")


def bridge_short_gaps(series: pd.Series, max_gap: int = MAX_GAP_DAYS) -> pd.Series:
    """Daily series with runs of at most ``max_gap`` missing days linearly filled, for drawing only."""
    present = series.notna()
    gap_length = (~present).groupby(present.cumsum()).transform("sum")
    filled = series.interpolate(limit_area="inside")
    return filled.where(present | (gap_length <= max_gap))


def daily_line(ax, x, series, color, lw=1.5, zorder=2, ls="-"):
    ax.plot(x, bridge_short_gaps(series).to_numpy(), color=color, lw=lw, zorder=zorder, ls=ls)


def daily_band(ax, x, series, half_width, color, zorder=1):
    """Shade series ± half_width, bridged across the same short gaps as the series' line."""
    ax.fill_between(x, bridge_short_gaps(series - half_width).to_numpy(),
                    bridge_short_gaps(series + half_width).to_numpy(), color=color, alpha=BAND_ALPHA, lw=0,
                    zorder=zorder)


def nisar_line(ax, x, frame, bands: bool):
    """NISAR's TSR retrieval on acquisition days (at midday), joined across any gap; with ``bands`` its ± 1σ
    reported uncertainty shaded, joined across the acquisitions that report one."""
    t = x + pd.Timedelta(hours=12)
    value, unc = frame[NISAR_SHOWN].to_numpy(), frame[NISAR_SHOWN_UNC].to_numpy()
    present = np.isfinite(value)
    if bands:
        banded = present & np.isfinite(unc)
        ax.fill_between(t[banded], (value - unc)[banded], (value + unc)[banded], color=COLORS["nisar"],
                        alpha=BAND_ALPHA, lw=0, zorder=1)
    ax.plot(t[present], value[present], color=COLORS["nisar"], lw=1.5, zorder=5)


def draw_products(ax, frame, x, products=PRODUCTS, bands: bool = False, smooth: bool = False):
    """Product lines (NISAR's TSR retrieval) and the probe; with ``bands``, SMAP L4's ± 1 ensemble SD and NISAR's
    reported uncertainty shaded."""
    for product, column in PRODUCT_COLUMNS.items():
        if product in products and product != "nisar" and frame[column].notna().any():
            if bands and product == "l4" and frame["l4_sd"].notna().any():
                daily_band(ax, x, frame["l4"], frame["l4_sd"], COLORS["l4"])
            daily_line(ax, x, frame[column], COLORS[product], ls=STYLES.get(product, "-"))
    if frame["probe"].notna().any():
        daily_line(ax, x, frame["probe"], COLORS["probe"], lw=1.8, zorder=3)
    if "nisar" in products and frame[NISAR_SHOWN].notna().any():
        if smooth:   # the moving mean is near-daily: drawn like the other series
            daily_line(ax, x, frame[NISAR_SHOWN], COLORS["nisar"])
        else:
            nisar_line(ax, x, frame, bands)


def site_title(site: dict) -> str:
    """Panel heading: site and its class (or its land cover and probe), then climate, soil and land cover where known.

    A probe site's NLCD class is shortened to its first word (e.g. "shrub" for shrub/scrub).
    Lines wrap at 56 characters; statistics stay in diagnostics.json.
    """
    label = site.get("eval_class_label") or (f"probe: {site['probe_name']}" if site.get("probe_name") else "")
    if site.get("probe_name") and site.get("nlcd_mode_name") and "aridity_index" not in site:
        label = f"{site['nlcd_mode_name'].split('/')[0]} · {label}"
    lines = [f"{site['id']} · {label}" + (" · screening exception" if site.get("exception") else "")]
    if "aridity_index" in site:
        lines.append(f"AI {site['aridity_index']:.2f} · sand {site['sand_pct']:.0f}% clay {site['clay_pct']:.0f}% · "
                     f"{site['nlcd_mode_name']}")
    return "\n".join(textwrap.fill(line, 56) for line in lines)


def figure_title(kind: str, has_probe: bool, products, listed: str, reference: str, bands: bool = False,
                 smooth: int | None = None) -> str:
    """Figure heading, without the time window."""
    if kind == "rain":
        return (f"{f'{smooth}-day moving mean of' if smooth else 'Daily'} GNSS-IR soil moisture vs {'the 5 cm probe, ' if has_probe else ''}{listed}, with NLDAS-2 rain"
                + (" (± 1σ uncertainty)" if bands else ""))
    if not products:
        return f"GNSS-IR morning vs afternoon passes vs the {NAMES[reference]}"
    return f"GNSS-IR morning vs afternoon passes (bias removed to {NAMES[reference]}) vs {listed}"


def figure(sites, frames, start, end, kind, path, products=PRODUCTS, bands: bool = False, smooth: int | None = None):
    """Two-column figure: per site a soil-moisture panel and a rain strip; ``bands`` adds ± 1σ uncertainty,
    ``smooth`` draws each series' centred moving mean over that many days (``smoothed``) instead."""
    if smooth:
        frames = {sid: smoothed(frame, smooth) for sid, frame in frames.items()}
    if kind == "diurnal":
        products = tuple(p for p in products if p != "nisar")   # its purple is the morning halves' colour
    products = tuple(p for p in products
                     if p != "nisar" or any(frames[s["id"]][NISAR_SHOWN].notna().any() for s in sites))
    shown = [NAMES[p] for p in PRODUCTS if p in products]
    listed = ", ".join(shown[:-1]) + " and " + shown[-1] if len(shown) > 1 else (shown[0] if shown else "")
    has_probe = any(frames[s["id"]]["probe"].notna().any() for s in sites)
    if kind == "diurnal" and has_probe:
        products = ()  # the halves are judged against the probe alone
    reference = "probe" if has_probe else ("l4" if "l4" in products else "nldas")
    titles = {s["id"]: site_title(s) for s in sites}
    handles = []
    if "nldas" in products:
        handles.append(Line2D([], [], color=COLORS["nldas"], lw=1.6, label="NLDAS-2 Noah 0–10 cm (0.125°)"))
    if "l4" in products:
        handles.append(Line2D([], [], color=COLORS["l4"], lw=1.6, label="SMAP L4 0–5 cm (9 km)"))
    if "l4" in products and bands and any(frames[s["id"]]["l4_sd"].notna().any() for s in sites):
        handles.append(Patch(color=COLORS["l4"], alpha=BAND_ALPHA, lw=0, label="SMAP L4 ± 1 ensemble SD (SPL4SMAU)"))
    if "l3" in products:
        handles.append(Line2D([], [], color=COLORS["l3"], lw=1.6, ls=STYLES["l3"],
                              label="SMAP L3 0–5 cm (9 km, AM/PM mean, all retrievals)"))
    if "nisar" in products:
        handles.append(Line2D([], [], lw=1.6, color=COLORS["nisar"], label="NISAR SME2 0–5 cm (200 m), TSR retrieval"))
    if "nisar" in products and bands and any(frames[s["id"]][NISAR_SHOWN_UNC].notna().any() for s in sites):
        handles.append(Patch(color=COLORS["nisar"], alpha=BAND_ALPHA, lw=0,
                             label="NISAR TSR ± 1σ reported uncertainty"))
    if has_probe:
        handles.append(Line2D([], [], color=COLORS["probe"], lw=1.8, label="In-situ probe ~5 cm"))
    if kind == "rain":
        handles[:0] = [Line2D([], [], color=COLORS["gnss"], lw=1.8, label="GNSS-IR (~0–5 cm, ~1000 m²)")]
        if bands and any(frames[s["id"]]["gnss_se"].notna().any() for s in sites):
            handles.insert(1, Patch(color=COLORS["gnss"], alpha=BAND_ALPHA, lw=0, label="GNSS-IR ± 1 standard error"))
        note = ("GNSS-IR leveled so the driest 15% of window days = 0.05 m³/m³ (assumed; sets absolute level only). "
                + ("Uncertainty, ± 1σ: GNSS-IR, standard error of the daily mean from the scatter of the passes "
                   "gnssrefl averaged (SD/√n × 0.0148 m³/m³ per degree; not leveling, vegetation or slope error); "
                   "SMAP L4, daily mean of SPL4SMAU's ensemble SD (the system's own estimate); NISAR, TSR's own "
                   "reported uncertainty, shaded between acquisitions that report it. SMAP L3's error field is never filled; NLDAS-2 and the probes report none. "
                   if bands else "")
                + (f"Each series is its centred {smooth}-day moving mean of daily values over snow-free days, drawn "
                   f"where at least {math.ceil(smooth / 2)} of the {smooth} days have values (NISAR: at least "
                   f"{NISAR_MIN_DAYS} acquisition days); rain is daily. Products" if smooth else "Daily values; products")
                + " at the GNSS station's cells"
                + ("; NISAR at its 200 m cell: the TSR algorithm's retrieval (algorithmCandidates/TSR; none where "
                   "TSR did not run), quality flag not applied"
                   + ("" if smooth else ", acquisition days joined across gaps")
                   if "nisar" in products else "")
                + f". Lines join gaps of up to {MAX_GAP_DAYS} missing days.")
    else:
        handles[:0] = [Line2D([], [], color=COLORS["morning"], lw=1.4, label="GNSS-IR morning passes (03–10 h solar)"),
                       Line2D([], [], color=COLORS["afternoon"], lw=1.4,
                              label="GNSS-IR afternoon passes (12–19 h solar)")]
        note = ("GNSS-IR halves: mean per-pass phase anomaly (track window mean removed) × 0.0148 m³/m³ per degree, "
                "no vegetation correction, ≥ 3 passes per half; both halves shifted by one per-site constant so the "
                f"all-pass anomaly has {NAMES[reference]}'s mean over common snow-free days. "
                f"Lines join gaps of up to {MAX_GAP_DAYS} missing days.")
    handles += [Patch(color=COLORS["rain"], label="NLDAS-2 rain, mm/day (lower strip)"),
                Patch(color=COLORS["snow"], label=f"Snow: NLDAS-2 SWE > {SNOW_SWE_MM:g} mm")]
    rows = math.ceil(len(sites) / 2)
    # Rows sit just far enough apart for the date labels and the next row's title lines (inches)
    title_in = max(t.count("\n") + 1 for t in titles.values()) * FONTS["panel"] * 1.25 / 72
    panel_in, gap_in = 4.8, 0.6 + title_in
    suptitle = textwrap.fill(f"{figure_title(kind, has_probe, products, listed, reference, bands, smooth)}, "
                             f"{start} – {end} UTC", 95)
    note = textwrap.fill(note, 150)
    # Below the last row: its date labels, then the legend, then the footnote (inches)
    note_in = (note.count("\n") + 1) * FONTS["note"] * 1.35 / 72
    legend_in = math.ceil(len(handles) / 2) * FONTS["legend"] * 1.75 / 72
    top_in = 0.35 + (suptitle.count("\n") + 1) * FONTS["title"] * 1.3 / 72 + title_in
    bottom_in = 0.8 + legend_in + 0.2 + note_in + 0.15
    height = rows * panel_in + (rows - 1) * gap_in + top_in + bottom_in
    plt.rcParams.update({"xtick.labelsize": FONTS["tick"], "ytick.labelsize": FONTS["tick"],
                         "axes.labelsize": FONTS["axis"]})
    # One soil-moisture scale for every panel: 0–0.5 m³/m³, raised to the next 0.1 if anything drawn is higher
    drawn = ["gnss", "probe"] + [NISAR_SHOWN if p == "nisar" else PRODUCT_COLUMNS[p] for p in products]
    peak = max(float(frames[s["id"]][drawn].max().max()) for s in sites)
    if bands:
        pairs = (("gnss", "gnss_se"), ("l4", "l4_sd"), (NISAR_SHOWN, NISAR_SHOWN_UNC))
        peak = max([peak] + [float((frames[s["id"]][v] + frames[s["id"]][e]).max()) for s in sites for v, e in pairs])
    y_top = max(0.5, math.ceil(round(peak * 10, 6)) / 10) if np.isfinite(peak) else 0.5
    fig = plt.figure(figsize=(20, height))
    outer = fig.add_gridspec(rows, 2, hspace=gap_in / panel_in, wspace=0.14, top=1 - top_in / height,
                             bottom=bottom_in / height)
    for k, site in enumerate(sites):
        sid, frame = site["id"], frames[site["id"]]
        r, c = divmod(k, 2)
        inner = outer[r, c].subgridspec(2, 1, height_ratios=[3.2, 1.0], hspace=0.08)
        ax = fig.add_subplot(inner[0])
        rain_ax = fig.add_subplot(inner[1], sharex=ax)
        x = pd.to_datetime(pd.Index(frame.index))
        shade_snow(ax, frame)
        draw_products(ax, frame, x, products, bands, bool(smooth))
        if kind == "rain":
            if bands and frame["gnss_se"].notna().any():
                daily_band(ax, x, frame["gnss"], frame["gnss_se"], COLORS["gnss"])
            daily_line(ax, x, frame["gnss"], COLORS["gnss"], lw=1.8, zorder=4)
        else:
            ref = reference_product(frame)
            common = frame["pass_anomaly"].notna() & frame[ref].notna() & ~frame["snow"].fillna(False).astype(bool)
            shift = (frame.loc[common, ref].mean() - frame.loc[common, "pass_anomaly"].mean()) if common.any() else 0.0
            for half in ("morning", "afternoon"):
                daily_line(ax, x, frame[half] + shift, COLORS[half], lw=1.4, zorder=5)
        ax.set_title(titles[sid], loc="left", fontsize=FONTS["panel"])
        ax.set_ylim(0, y_top)
        ax.set_ylabel("m³/m³")
        rain_ax.bar(x, frame["rain_mm"], width=0.9, color=COLORS["rain"], align="edge")
        if not frame["nldas"].notna().any():
            rain_ax.set_ylim(0, 1)
            rain_ax.set_yticks([])
            rain_ax.text(0.5, 0.5, "No NLDAS-2 values at the GNSS station's cell", transform=rain_ax.transAxes,
                         ha="center", va="center", fontsize=FONTS["strip"], color="#4D4D4D")
        rain_ax.set_ylabel("mm/day")
        for axis in (ax, rain_ax):
            style(axis)
            date_axis(axis, start, end)
        ax.tick_params(labelbottom=False)
    fig.suptitle(suptitle, x=0.01, y=1 - 0.2 / height, ha="left", va="top", fontsize=FONTS["title"])
    fig.legend(handles=handles, loc="lower left", ncol=2, fontsize=FONTS["legend"], frameon=False,
               bbox_to_anchor=(0.01, (0.15 + note_in + 0.2) / height), borderaxespad=0)
    fig.text(0.01, 0.15 / height, note, ha="left", va="bottom", fontsize=FONTS["note"], color="#4D4D4D")
    fig.savefig(path, dpi=110)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--sites-config", type=Path, default=Path("metadata/gnss_ir/conus_eval_sites.json"))
    parser.add_argument("--gnss-dir", type=Path, default=Path("outputs/gnss_ir/conus_eval_2025/gnss_ir"))
    parser.add_argument("--start", type=date.fromisoformat, default=date(2025, 4, 1))
    parser.add_argument("--end", type=date.fromisoformat, default=date(2025, 10, 31))
    parser.add_argument("--cache-dir", type=Path, default=Path("data/gridded_points"))
    parser.add_argument("--output-dir", type=Path, default=Path("outputs/gnss_ir/conus_eval_2025"))
    parser.add_argument("--workers", type=int, default=6, help="sites fetched concurrently")
    parser.add_argument("--products", nargs="+", choices=PRODUCTS, default=list(PRODUCTS),
                        help="products to fetch and compare (NLDAS rain and SWE are always fetched)")
    parser.add_argument("--probes", action="store_true",
                        help="compare only the sites paired with a probe (insitu.probe_pairs.PAIRS), with the probes")
    parser.add_argument("--probe-cache-dir", type=Path, default=Path("data/insitu/probe_pairs"),
                        help="cache of USCRN and NRCS AWDB responses")
    parser.add_argument("--exclude-sites", nargs="+", default=[], help="site IDs left out of the comparison")
    parser.add_argument("--fetch-only", action="store_true", help="download products and stop")
    parser.add_argument("--plot-only", action="store_true", help="redraw from daily.csv and diagnostics.json")
    parser.add_argument("--site-context", type=Path, default=Path("metadata/gnss_ir/conus_gnss_site_context.csv"),
                        help="per-station NLCD 2025 land cover (scripts/select_gnss_eval_sites.py), for probe-site titles")
    args = parser.parse_args()

    sites = json.loads(args.sites_config.read_text())["stations"]
    if args.probes:
        cover = (pd.read_csv(args.site_context).set_index("id")["nlcd_mode_name"].to_dict()
                 if args.site_context.exists() else {})
        sites = [dict(s, probe_name=probe_pairs.label(*probe_pairs.PAIRS[s["id"]]), nlcd_mode_name=cover.get(s["id"]))
                 for s in sites if s["id"] in probe_pairs.PAIRS]
    excluded = {sid: "excluded with --exclude-sites" for sid in args.exclude_sites}
    sites = [s for s in sites if s["id"] not in excluded]
    args.output_dir.mkdir(parents=True, exist_ok=True)
    if args.plot_only:
        daily = pd.read_csv(args.output_dir / "daily.csv", parse_dates=["date"])
        daily["date"] = daily["date"].dt.date
        # Older runs lack later columns (gnss_se, SMAP L4 spread, NISAR)
        daily = with_columns(daily, ("gnss_se", *PRODUCT_DAILY_COLUMNS))
        frames = {sid: part.drop(columns="site").set_index("date") for sid, part in daily.groupby("site")}
        record = json.loads((args.output_dir / "diagnostics.json").read_text())
        products = record.get("products_compared", list(PRODUCTS))
    else:
        products = args.products
        paths = fetch_all(sites, args.start, args.end, args.cache_dir, args.workers, products)
        tables = {}
        if "l4" in products:
            tables["l4"] = fetch_l4(sites, args.start, args.end, args.cache_dir, 16)
            tables["l4_spread"] = fetch_l4(sites, args.start, args.end, args.cache_dir, 16, l4.AU)
        if "nisar" in products:
            tables["nisar"] = nisar_points.fetch_points(args.cache_dir, where(sites), args.start, args.end)
        for key, table in tables.items():
            for sid, part in table.groupby("site"):
                if "error" not in paths[sid]:
                    paths[sid][key] = part
        probes = fetch_probes(sites, args.start, args.end, args.probe_cache_dir) if args.probes else {}
        if args.fetch_only:
            return
        gnss_daily = pd.read_csv(args.gnss_dir / "gnss_vwc_daily.csv", parse_dates=["date"])
        gnss_daily["date"] = gnss_daily["date"].dt.date
        days = utc_days(args.start, args.end)
        gnss_notes = json.loads((args.gnss_dir / "gnss_vwc_summary.json").read_text()).get("sites", {})
        frames, reports, dropped = {}, {}, dict(excluded)
        for site in sites:
            sid = site["id"]
            if "error" in paths[sid]:
                dropped[sid] = f"product fetch: {paths[sid]['error']}"
                continue
            if not (gnss_daily["site"] == sid).any():
                dropped[sid] = f"no GNSS-IR days: {gnss_notes.get(sid, {}).get('error', 'see gnss_vwc_summary.json')}"
                continue
            frame = site_daily(site, paths[sid], gnss_daily, args.gnss_dir / "passes", days, probes.get(sid))
            if not frame[["probe", "nldas", "l3_daily", "l4", "nisar"]].notna().any().any():
                dropped[sid] = "no probe and no product values at the site's cells (e.g. cells masked as water)"
                continue
            frames[sid], reports[sid] = frame, site_report(frame)
        pd.concat([f.assign(site=sid) for sid, f in frames.items()]).reset_index().to_csv(
            args.output_dir / "daily.csv", index=False)
        record = {
            "window_utc": [args.start.isoformat(), args.end.isoformat()],
            "units": "soil moisture and differences m³/m³; rain mm/day; SWE mm",
            "products": {"nldas": f"{noah.SHORT_NAME} v{noah.VERSION} (Harmony Giovanni point series)",
                         "l3": f"{l3e.SHORT_NAME} v{l3e.VERSION} (Harmony HOSS box subsets)",
                         "l4": f"{l4.GPH.short_name} v{l4.GPH.version} (DMR++ reads via gaia-cli)",
                         "l4_uncertainty": f"{l4.AU.short_name} v{l4.AU.version} sm_surface_analysis_ensstd, "
                                           "daily mean (DMR++ reads via gaia-cli)",
                         "nisar": "NISAR L3 SME2 PROVISIONAL soilMoisture and soilMoistureUncertainty at the 200 m "
                                  "cell containing the site (HDF5 byte-range reads from ASF)"},
            "products_compared": products,
            "probes": {s["id"]: s["probe_name"] for s in sites} if args.probes else None,
            "dropped_sites": dropped,
            "gnss_summary": str(args.gnss_dir / "gnss_vwc_summary.json"),
            "snow_rule": f"NLDAS-2 SWE daily mean > {SNOW_SWE_MM} mm",
            "rain_rule": f"NLDAS-2 rain >= {diagnostics.RAIN_MM} mm on the UTC day or the day before",
            "sites": reports,
        }
        (args.output_dir / "diagnostics.json").write_text(json.dumps(record, indent=2, default=str) + "\n")
    plotted = [s for s in sites if s["id"] in frames]
    figure(plotted, frames, args.start, args.end, "rain", args.output_dir / "rain_products.png", products)
    figure(plotted, frames, args.start, args.end, "rain", args.output_dir / "rain_products_uncertainty.png", products,
           bands=True)
    for window in SMOOTH_DAYS:
        figure(plotted, frames, args.start, args.end, "rain", args.output_dir / f"rain_products_{window}d.png",
               products, smooth=window)
    if all("pass_anomaly" in frames[s["id"]] for s in plotted):
        figure(plotted, frames, args.start, args.end, "diurnal", args.output_dir / "rain_diurnal_products.png",
               products)
    print(f"Wrote {args.output_dir}")


if __name__ == "__main__":
    main()
