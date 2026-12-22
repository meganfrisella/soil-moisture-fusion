"""Poster figure: GNSS-IR, NISAR SME2 and SMAP soil moisture at one Eastern Washington station.

Run from the repository root after ``pixi install``, once the inputs below exist::

    pixi run python scripts/plot_poster_gnss_nisar_smap.py \
        --output-dir outputs/poster_gnss_nisar_smap

Prepare the inputs (``EARTHDATA_TOKEN`` exported, e.g. from ``nisar.catalog.earthdata_token()``;
``R`` = this repository's ``data/poster_gnss_nisar_smap``, ``A`` = ``$R/aoi/p449_map_16km.geojson``)::

    pixi run python scripts/gnss_ir_daily.py --config metadata/gnss_ir/eastern_washington_stations.json \\
        --screening metadata/gnss_ir/eastern_washington_screening.json --sites P449 \\
        --start 2026-06-19 --end 2026-10-19 --level-doys 180 273 --cache-dir data/gnss_ir \\
        --output-dir data/poster_gnss_nisar_smap/gnss_ir
    pixi run gaia stage nisar-sme2 -i $A -s 2026-06-19 -e 2026-10-19 -o $R/nisar_p449_map
    pixi run gaia stage smap -i $A -s 2026-06-19 -e 2026-10-19 -o $R/smap_p449_map -v soil_moisture -v retrieval_qual_flag
    pixi run gaia stage stage4 -i $A -s 2026-06-19 -e 2026-10-19 -o $R/stage4_p449_map

P449 was chosen among the Eastern Washington screen's passing sites for having the
most NISAR SME2 days with recommended retrievals at its cell (26, four tracks;
2 km AOIs ``aoi/<site>_2km.geojson`` staged the same way) and a complete daily
GNSS-IR record (123/123 days).

Inputs (default paths under ``data/poster_gnss_nisar_smap``), all for UTC days
2026-06-19..2026-10-19, the span of NISAR SME2 acquisitions over the station:

* GNSS-IR daily VWC from ``scripts/gnss_ir_daily.py`` (``gnss_ir/gnss_vwc_daily.csv``;
  gnssrefl defaults, leveled with DOY 180–273, tmin 0.05 m³/m³), ~0–5 cm over the
  station's reflection zone, with ``vwc_se_m3_m3``: the standard error of each day's
  mean from pass-to-pass phase scatter (excludes leveling, vegetation-correction and
  slope errors). Drawn as the daily series with a ±1 SE band.
* NISAR SME2 staged with gaia-cli (``gaia stage nisar-sme2``, from ``external/gaia-cli``) over the map AOI:
  the combined ``soilMoisture`` (mean of the recommended DSG/PMI/TSR retrievals, else of
  all of them) and ``soilMoistureUncertainty`` (±1 error bars on each frame's point), 200 m EASE-Grid 2.0
  (EPSG:6933), one value per frame; every available retrieval is used, whatever its
  ``retrievalQualityFlag`` (bit 0, not recommended, is not applied).
* SMAP SPL3SMP_E staged with ``gaia stage smap``: the UTC day's mean of the recommended
  AM ``soil_moisture`` and PM ``soil_moisture_pm`` (``retrieval_qual_flag`` bit 0
  clear), 9 km EASE-Grid 2.0, drawn as a line through the days that have one. No band: the product's ``soil_moisture_error`` and
  ``soil_moisture_error_pm`` are fill values throughout this box and window ("Calculation
  method is TBD" in the files).
* Stage IV daily precipitation staged with ``gaia stage stage4`` (mm per 24 h ending
  12 UTC, its polar-stereographic ~4.8 km cell nearest the station); bars span each
  accumulation period.

Left: the SMAP 9 km cell that contains the station (the map AOI ``aoi/p449_map_16km.geojson``
is a 16 km EPSG:6933 square centred on it), filled with every NISAR SME2 200 m retrieval
on ``--map-date`` (default: the NISAR frame with the most retrievals in the box), and the
GNSS station as a point. White cells have no retrieval.
Right: the three time series and rain; r values pair same-UTC-day values (GNSS-IR daily
vs the day's NISAR frames and the day's SMAP mean). Values are absolute (no bias removal).
Output: ``<site>_gnss_nisar_smap.png`` (300 dpi, 6 × 3.8 in, the poster slot).
"""

import argparse
import json
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.dates as mdates  # noqa: E402
import matplotlib.patheffects as pe  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from pyproj import Transformer  # noqa: E402
import xarray as xr  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from smap.ease2 import CELL_M  # noqa: E402

DATA = Path("data/poster_gnss_nisar_smap")
GNSS, NISAR, SMAP, INK, INK2, GRID = "#D55E00", "#0072B2", "#009E73", "#1f1f1f", "#5d5d5d", "#e3e3e3"
SM_CMAP = LinearSegmentedColormap.from_list("sm", ["#cde2fb", "#86b6ef", "#3987e5", "#1c5cab", "#0d366b"])
TO_EASE2 = Transformer.from_crs(4326, 6933, always_xy=True)
HALO = [pe.withStroke(linewidth=2.2, foreground="white")]


def group(store: Path, name: str) -> xr.Dataset:
    """The data group of a gaia-cli store whose variables include ``name``."""
    tree = xr.open_datatree(store, engine="zarr")
    (node,) = [n for n in tree.subtree if name in n.data_vars]
    return node.to_dataset()


def recommended(flag: xr.DataArray) -> xr.DataArray:
    """Quality flag present with bit 0 (retrieval not recommended) clear."""
    f = flag.fillna(-1).astype(int)
    return (f >= 0) & ((f & 1) == 0)


def smap_daily(smap: xr.Dataset) -> xr.DataArray:
    """Per UTC day, the mean of the recommended AM and PM retrievals (m³/m³)."""
    am = smap.soil_moisture.where(recommended(smap.retrieval_qual_flag))
    pm = smap.soil_moisture_pm.where(recommended(smap.retrieval_qual_flag_pm))
    return xr.concat([am, pm], "pass").mean("pass")


def extent(da: xr.DataArray, x0: float, y0: float) -> tuple:
    """imshow extent in km relative to (x0, y0) for a regular x/y grid of cell centres."""
    xs, ys = (da.x.values - x0) / 1000, (da.y.values - y0) / 1000
    dx, dy = abs(xs[1] - xs[0]), abs(ys[1] - ys[0])
    return xs.min() - dx / 2, xs.max() + dx / 2, ys.min() - dy / 2, ys.max() + dy / 2


def load(args, x: float, y: float, lon: float, lat: float):
    gnss = pd.read_csv(args.gnss_csv, parse_dates=["date"])
    gnss = gnss[gnss["site"] == args.site].set_index("date").sort_index()

    nisar = group(args.nisar_store, "soilMoisture")
    cell = nisar.sel(x=x, y=y, method="nearest")
    # Every available retrieval: the not-recommended flag is not applied.
    nisar_ts = pd.DataFrame({"sm": cell.soilMoisture.values, "unc": cell.soilMoistureUncertainty.values},
                            index=pd.to_datetime(nisar.time.values)).dropna(subset=["sm"]).sort_index()

    smap = group(args.smap_store, "soil_moisture")
    daily = smap_daily(smap)
    sc = daily.sel(x=x, y=y, method="nearest")
    smap_ts = pd.Series(sc.values, index=pd.to_datetime(smap.time.values).normalize() + pd.Timedelta(hours=12)).dropna()

    rain = group(args.rain_store, args.rain_var)
    rx, ry = Transformer.from_crs(4326, rain.spatial_ref.attrs["crs_wkt"], always_xy=True).transform(lon, lat)
    near = rain.sel(x=rx, y=ry, method="nearest")
    # One total per 24 h period; keep its start so bars span the accumulation (12 UTC to 12 UTC).
    rain_ts = pd.Series(near[args.rain_var].values,
                        index=pd.to_datetime(rain.time_bounds.values[:, 0])).sort_index()
    return gnss, nisar, nisar_ts, smap, daily, (float(sc.x), float(sc.y)), smap_ts, rain_ts


def pair_r(a: pd.Series, b: pd.Series) -> tuple[float, int]:
    """Pearson r of same-UTC-day values (daily means of each series)."""
    da = a.groupby(a.index.normalize()).mean()
    db = b.groupby(b.index.normalize()).mean()
    both = pd.concat([da, db], axis=1, join="inner").dropna()
    return (float(both.corr().iloc[0, 1]) if len(both) >= 3 else float("nan")), len(both)


def style(ax) -> None:
    ax.grid(axis="y", color=GRID, lw=0.6)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--site", default="P449")
    parser.add_argument("--config", type=Path, default=Path("metadata/gnss_ir/eastern_washington_stations.json"))
    parser.add_argument("--screening", type=Path, default=Path("metadata/gnss_ir/eastern_washington_screening.json"))
    parser.add_argument("--gnss-csv", type=Path, default=DATA / "gnss_ir/gnss_vwc_daily.csv")
    parser.add_argument("--nisar-store", type=Path, default=DATA / "nisar_p449_map/nisar_p449_map.zarr")
    parser.add_argument("--smap-store", type=Path, default=DATA / "smap_p449_map/smap_p449_map.zarr")
    parser.add_argument("--rain-store", type=Path, default=DATA / "stage4_p449_map/stage4_p449_map.zarr")
    parser.add_argument("--rain-var", default="apcp")
    parser.add_argument("--map-date", help="UTC date of both maps (default: NISAR frame with most valid cells)")
    parser.add_argument("--output-dir", type=Path, default=Path("outputs/poster_gnss_nisar_smap"))
    args = parser.parse_args()

    station = next(s for s in json.loads(args.config.read_text())["stations"] if s["id"] == args.site)
    lon, lat = station["longitude_deg"], station["latitude_deg"]
    x, y = TO_EASE2.transform(lon, lat)
    screening = json.loads(args.screening.read_text())
    screen = next(s for s in screening["stations"] if s["id"] == args.site)
    rh = screen["checks"]["antenna_height"]["value"]["median_rh_m"]
    e1 = screening["thresholds"]["gnssir_settings_for_reflector_height"]["e1"]
    reach = rh / np.tan(np.radians(e1))

    gnss, nisar, nisar_ts, smap, smap_field, (sx, sy), smap_ts, rain_ts = load(args, x, y, lon, lat)

    # Map date: the NISAR frame with the most retrievals in the box.
    valid = nisar.soilMoisture.notnull().sum(("x", "y"))
    k = int(np.argmax(valid.values)) if args.map_date is None else int(np.flatnonzero(
        pd.to_datetime(nisar.time.values).normalize() == pd.Timestamp(args.map_date))[0])
    frame = nisar.isel(time=k)
    nisar_map = frame.soilMoisture
    map_day = pd.Timestamp(nisar.time.values[k])

    plt.rcParams.update({"font.size": 9.5, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
                         "ytick.color": INK2, "xtick.labelsize": 9, "ytick.labelsize": 9, "font.family": "DejaVu Sans"})
    # Fixed layout in inches so the two columns share their top and bottom edges.
    W, H = 6.0, 3.8
    fig = plt.figure(figsize=(W, H), dpi=300)

    def axes(left, bottom, width, height, **kw):
        return fig.add_axes((left / W, bottom / H, width / W, height / H), **kw)

    top, rain_bottom, rain_height = 3.27, 0.40, 0.72     # shared edges: plot tops (two-line titles above)
    map_size = 1.4
    right = 0.08 + map_size + 0.56                       # room for the y label and tick labels
    ax_ts = axes(right, rain_bottom + rain_height + 0.12, W - 0.05 - right, top - (rain_bottom + rain_height + 0.12))
    ax_rain = axes(right, rain_bottom, W - 0.05 - right, rain_height, sharex=ax_ts)
    ax_map = axes(0.08, top - map_size, map_size, map_size)
    ax_cb = axes(0.14, top - map_size - 0.2, map_size - 0.12, 0.09)   # right below the map
    vmax = 0.3

    # One SMAP 9 km cell (the station's), filled with every NISAR SME2 200 m retrieval.
    h = CELL_M / 2000
    x0, x1, y0, y1 = (sx - x) / 1000 - h, (sx - x) / 1000 + h, (sy - y) / 1000 - h, (sy - y) / 1000 + h
    im = ax_map.imshow(nisar_map.values, extent=extent(nisar_map, x, y), cmap=SM_CMAP, vmin=0, vmax=vmax,
                       interpolation="nearest", origin="upper")
    im.set_clip_path(Rectangle((x0, y0), 2 * h, 2 * h, transform=ax_map.transData))
    ax_map.add_patch(Rectangle((x0, y0), 2 * h, 2 * h, fill=False, ec=SMAP, lw=2.4))
    ax_map.plot(0, 0, marker="o", ms=7, color=GNSS, mec="white", mew=1.1, zorder=5)
    ax_map.annotate(f"{args.site} GNSS site", (0, 0), xytext=(0, 7), textcoords="offset points", ha="center", color=GNSS,
                    fontsize=8, fontweight="bold", path_effects=HALO)
    pad = 0.15
    ax_map.set_xlim(x0 - pad, x1 + pad); ax_map.set_ylim(y0 - pad, y1 + pad)
    ax_map.set_aspect("equal")
    ax_map.set_xticks([]); ax_map.set_yticks([])
    for side in ax_map.spines.values():
        side.set_visible(False)
    ax_map.plot([x0 + 0.4, x0 + 2.4], [y0 + 0.5, y0 + 0.5], color=INK, lw=2.2)
    ax_map.text(x0 + 1.4, y0 + 1.05, "2 km", ha="center", fontsize=7, path_effects=HALO)
    ax_map.set_title(f"NISAR 200 m soil moisture\nin {args.site}'s SMAP 9 km cell", fontsize=9, loc="left",
                     color=INK, linespacing=1.15)
    ax_map.text(x1 - 0.25, y0 + 0.45, f"{map_day:%d %b %Y}", ha="right", fontsize=7, path_effects=HALO)
    cb = fig.colorbar(im, cax=ax_cb, orientation="horizontal", ticks=[0, 0.1, 0.2, 0.3])
    cb.set_label("Soil moisture (m³/m³)", fontsize=8)
    cb.ax.tick_params(labelsize=8)

    # Time series: GNSS-IR and SMAP lines, NISAR points; ±1 uncertainty where the product gives one.
    g = gnss["vwc_m3_m3"]
    se = gnss["vwc_se_m3_m3"]
    tg = g.index + pd.Timedelta(hours=12)
    band = ax_ts.fill_between(tg, g - se, g + se, color=GNSS, alpha=0.25, lw=0)
    (gline,) = ax_ts.plot(tg, g, color=GNSS, lw=1.3)
    (sline,) = ax_ts.plot(smap_ts.index, smap_ts.values, color=SMAP, lw=1.4)
    nisar_err = ax_ts.errorbar(nisar_ts.index, nisar_ts["sm"], yerr=nisar_ts["unc"], fmt="o", ms=4, color=NISAR,
                               mec="white", mew=0.5, ecolor=NISAR, elinewidth=1, capsize=1.8, zorder=4)
    ax_ts.set_ylim(0, 0.35)              # headroom for the legend above the data
    ax_ts.set_yticks([0, 0.1, 0.2, 0.3])
    ax_ts.set_ylabel("Soil moisture (m³/m³)")
    style(ax_ts)
    ax_ts.tick_params(labelbottom=False)
    ax_ts.legend([(band, gline), sline, nisar_err],
                 ["GNSS-IR daily ±1 SE", "SMAP 9 km (no reported error)", "NISAR 200 m ±1σ"],
                 loc="upper left", frameon=False, fontsize=8.5, handlelength=1.8, borderaxespad=0.1,
                 labelspacing=0.3)
    r_gn, n_gn = pair_r(g.rename(lambda d: d + pd.Timedelta(hours=12)), nisar_ts["sm"])
    r_gs, n_gs = pair_r(g.rename(lambda d: d + pd.Timedelta(hours=12)), smap_ts)
    r_ns, n_ns = pair_r(nisar_ts["sm"], smap_ts)
    ax_ts.text(1.0, 1.0, f"r GNSS–NISAR {r_gn:.2f}\nGNSS–SMAP {r_gs:.2f}\nNISAR–SMAP {r_ns:.2f}",
               transform=ax_ts.transAxes, ha="right", va="top", fontsize=8.5, color=INK, linespacing=1.15)
    ax_ts.set_title(f"GNSS-IR, NISAR and SMAP soil moisture at {args.site}\n(GNSS site), eastern Washington, Jun–Oct 2026",
                    fontsize=9.5, loc="left", color=INK, linespacing=1.15)

    ax_rain.bar(rain_ts.index, rain_ts.values, width=0.9, align="edge", color=INK2)
    ax_rain.set_ylabel("Rain\n(mm/d)", fontsize=9)
    style(ax_rain)
    ax_rain.set_xlim(pd.Timestamp("2026-06-19"), pd.Timestamp("2026-10-20"))
    ax_rain.xaxis.set_major_locator(mdates.MonthLocator())
    ax_rain.xaxis.set_major_formatter(mdates.DateFormatter("%b"))
    ax_rain.tick_params(axis="x", labelsize=9.5)

    args.output_dir.mkdir(parents=True, exist_ok=True)
    out = args.output_dir / f"{args.site.lower()}_gnss_nisar_smap.png"
    fig.savefig(out, dpi=300, facecolor="white")   # fixed canvas: exactly W × H inches
    print(json.dumps({"map_date": str(map_day), "reach_m": round(reach, 1), "rh_m": rh,
                      "gnss_days": int(g.notna().sum()), "median_gnss_se": round(float(se.median()), 4),
                      "nisar_frames": int(len(nisar_ts)), "median_nisar_unc": round(float(nisar_ts["unc"].median()), 4),
                      "smap_days": int(len(smap_ts)),
                      "r": {"gnss_nisar": [round(r_gn, 2), n_gn], "gnss_smap": [round(r_gs, 2), n_gs],
                            "nisar_smap": [round(r_ns, 2), n_ns]}}, indent=1))
    print(f"Wrote {out}")


if __name__ == "__main__":
    main()
