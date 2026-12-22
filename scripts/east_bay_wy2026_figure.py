"""Water year 2026 soil moisture at one East Bay GNSS site: GNSS-IR, SMAP L4 and NISAR SME2.

The companion to ``east_bay_saturation_figure.py`` (Thomas et al. 2019 Fig. 6a, WY2017) for 2025-10-01 to
2026-09-30 (PST, UTC−8). No BALT1 record is published for WY2026, so the figure is centred on a GNSS
site (``--site``, default P223): the nearest to BALT1 (4.9 km; inside the Lake Chabot (LC) catchment)
of the current sites passing the GNSS-IR screen on L2C (``gnss_ir/east_bay_landslides_screening.json``:
79 of 79 NISAR-date days, median 47 accepted L2C arcs a day, no flags).

- Top panel, volumetric water content (m³/m³):
  - SMAP L4 (SPL4SMGP v008) ``sm_rootzone`` (0–100 cm) and ``sm_surface`` (0–5 cm) at the 9 km cell
    containing the site.
  - GNSS-IR daily VWC (~0–5 cm; gnssrefl L2C with its defaults: the driest 15 % of DOY 180–273 days of
    each year are leveled to 0.05 m³/m³). Processing covers UTC days
    2025-06-29 to 2026-09-30, so 2025 has a leveling window. Absolute values carry the 0.05 m³/m³ assumption.
  - NISAR SME2 ``soilMoisture`` (the product's average of its recommended algorithms) at the nearest
    200 m cell to the site whose acquisitions are mostly recommended (more than half of those with a value
    have retrievalQualityFlag bit 0 clear; ``nisar_cell.py``, searched within ±5 km), only its recommended
    acquisitions, as a line. At P223 itself every WY2026
    acquisition is "not recommended": its cell is tree cover beside Lake Chabot (surfaceQualityFlag bits 0,
    static water, and 8, undocumented, set on all tree-cover cells), so DSG is excluded, and PMI/TSR carry
    the HV backscatter anomaly flagged across the East Bay.

- Bottom panel: daily rain (mm) at GHCN-Daily gauge ``--rain-station`` (default US1CAAL0043, CoCoRaHS
  "Castro Valley 1.7 WNW", 1.0 km from P223). Each value is drawn over the 24 hours ending 07:00 PST on its
  date (CoCoRaHS morning readings; the observation time is local and nominal). Multiday totals (MDPR over
  DAPR days) are left out.

SMAP 3-hour means are stamped at their centre; GNSS-IR days at 12:00 UTC; NISAR at the granule's
zero-Doppler start time; all converted to PST.

Run from the repository root after ``pixi install``:

    pixi run python scripts/east_bay_wy2026_figure.py

Prerequisites: Earthdata Login (``EARTHDATA_TOKEN`` or the credentials ``nisar.catalog.earthdata_token``
reads) for SMAP and NISAR through gaia-cli; an EarthScope token (``EARTHSCOPE_TOKEN`` or
``~/.earthscope/config``) for EarthScope RINEX; internet access to NOAA NODD, SOPAC and IGS.

Options: ``--output-dir`` (default ``outputs/east_bay_landslides``), ``--site``,
``--station-config`` (site coordinates and RINEX archives; default ``gnss_ir/east_bay_landslides_stations.json``),
``--smap-cache-dir`` (monthly gaia-cli SMAP L4 netCDF for the site; default
``data/east_bay_landslides/smap_l4/<site>``), ``--nisar-cache-dir`` (per-granule SME2 windows around the site; default
``data/gridded_points``), ``--gnss-cache-dir`` (RINEX,
gnssrefl tree and logs; default ``data/gnss_ir``), ``--rain-station`` and ``--ghcnd-cache-dir`` (daily GHCN-D CSVs;
default ``data/ghcnd/daily``), ``--workers``. Existing files are verified and reused;
only missing ones are downloaded or computed.

Writes to ``--output-dir``:
  - ``wy2026_<site>_soil_moisture.png``: the figure.
  - ``wy2026_<site>_series.csv``: time_pst, source (smap_l4_rootzone | smap_l4_surface | gnss_ir |
    nisar_sme2 | rain), value, uncertainty, units
    (rain: time_pst = end of the 24 h, value in mm).
  - ``wy2026_<site>_summary.json``: sources, cells, counts, correlations and cache statuses.

Each legend entry gives the series' Pearson r with SMAP L4 root zone over WY2026, on daily means matched by
UTC day (GNSS-IR's one value per day; NISAR's recommended acquisitions averaged per day).
"""

import argparse
from datetime import date, datetime, timezone
import json
from pathlib import Path
import sys

import geopandas as gpd
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from shapely.geometry import Point

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'src'))
from east_bay.figures import INK, MUTED, style, time_axis  # noqa: E402
from east_bay import soil_saturation as sat  # noqa: E402
from east_bay import nisar_cell  # noqa: E402
from ingest.downloads import utc_days  # noqa: E402
from insitu import ghcnd  # noqa: E402
from east_bay.nisar_grid import POSTING_M  # noqa: E402

WATER_YEAR = (pd.Timestamp('2025-10-01'), pd.Timestamp('2026-10-01'))   # PST, end exclusive
GNSS_DAYS = (date(2025, 6, 29), date(2026, 9, 30))                     # UTC; DOY 180 of 2025 onward
SMAP_VARIABLES = ('sm_rootzone', 'sm_surface')
NOT_RECOMMENDED = 1   # retrievalQualityFlag bit 0
RAIN_READING = pd.Timedelta(hours=7)   # nominal CoCoRaHS morning observation, local standard time


def rain_periods(daily, start, end):
    """GHCN-D daily PRCP rows -> rain bars: start, end (naive PST) and rain_mm, for dates in [start, end].

    Multiday totals (MDPR over DAPR days) are left out.
    """
    rows = daily[daily['prcp_mm'].notna()]
    stop = pd.to_datetime(rows['date']) + RAIN_READING
    out = pd.DataFrame(dict(start=stop - pd.Timedelta(days=1), end=stop, rain_mm=rows['prcp_mm']))
    return out[(out['end'] > start) & (out['end'] <= end + RAIN_READING)].reset_index(drop=True)


def recommended(nisar):
    """NISAR rows with a product value whose retrievalQualityFlag does not mark it "not recommended"."""
    flag = nisar['retrieval_quality_flag'].fillna(NOT_RECOMMENDED).astype(int)
    return nisar[nisar['sm_m3m3'].notna() & ((flag & NOT_RECOMMENDED) == 0)]


def utc_daily_mean(series):
    """Mean of a PST-indexed series on each UTC day (index: UTC midnight, naive)."""
    shifted = series.copy()
    shifted.index = (shifted.index + sat.PST_OFFSET).normalize()
    return shifted.groupby(level=0).mean()


def daily_r(a, b):
    """Pearson r (None for fewer than 3 pairs) and n between two daily series on their common UTC days."""
    joined = pd.concat([a, b], axis=1, join='inner').dropna()
    return (round(float(joined.corr().iloc[0, 1]), 2) if len(joined) > 2 else None), len(joined)


SERIES_COLORS = {'smap': '#00b894', 'P223': '#257de0'}   # categorical slots 3 and 1 (validated)
RAIN_COLOR = '#5b6b7a'   # neutral slate: rain has its own panel and axis


def rain_panel(ax, rain, label):
    """Rain bars (mm/day), one per ``rain`` row spanning start..end (naive PST)."""
    rate = rain['rain_mm'] / ((rain['end'] - rain['start']) / pd.Timedelta(days=1))
    ax.bar(rain['start'], rate, width=rain['end'] - rain['start'], align='edge', zorder=3, color=RAIN_COLOR, lw=0,
           label=label)
    ax.set_ylabel('Rain (mm/day)', color=INK, fontsize=9.5)
    ax.set_ylim(bottom=0)
    ax.legend(loc='upper right', fontsize=8, frameon=True, framealpha=0.95, edgecolor='#cccccc')


NISAR_COLOR = '#f47230'   # categorical slot 2 (validated with GNSS slot 1 and SMAP slot 3)


def site_moisture_figure(site, rootzone, surface, gnss, nisar, rain, start, end, labels, title, note, path):
    """Two panels on one PST axis at one GNSS site: volumetric water content (m³/m³) and rain (mm/day).

    VWC panel: SMAP L4 root zone (``rootzone``) and surface (``surface``) series, GNSS-IR daily (``gnss``:
    time_pst, vwc_m3_m3) and NISAR (``nisar``: time_pst, sm_m3m3), as lines without uncertainty. ``rain`` has start, end (naive PST) and rain_mm.
    ``labels`` maps 'rootzone', 'surface', 'gnss', 'nisar' and 'rain' to legend labels; ``note`` is the footnote.
    """
    fig, (vwc_ax, rain_ax) = plt.subplots(2, 1, figsize=(11, 7.4), sharex=True,
                                          gridspec_kw=dict(height_ratios=[1.6, 0.6], hspace=0.12))
    for ax in (vwc_ax, rain_ax):
        style(ax)

    vwc_ax.plot(rootzone.index, rootzone.values, color=SERIES_COLORS['smap'], lw=1.6, zorder=3,
                label=labels['rootzone'])
    vwc_ax.plot(surface.index, surface.values, color=SERIES_COLORS['smap'], lw=0.9, ls=(0, (3, 1.5)), zorder=3,
                label=labels['surface'])
    rows = gnss[(gnss['time_pst'] >= start) & (gnss['time_pst'] < end)].sort_values('time_pst')
    segment = (rows['time_pst'].diff() > pd.Timedelta(days=3)).cumsum()
    for k, (_, part) in enumerate(rows.groupby(segment)):
        vwc_ax.plot(part['time_pst'], part['vwc_m3_m3'], color=SERIES_COLORS['P223'], lw=1.3, zorder=4,
                    label=labels['gnss'] if k == 0 else None)
    shown = nisar[(nisar['time_pst'] >= start) & (nisar['time_pst'] < end)]
    shown = shown.sort_values('time_pst')
    vwc_ax.plot(shown['time_pst'], shown['sm_m3m3'], color=NISAR_COLOR, lw=1.3, zorder=5, label=labels['nisar'])
    vwc_ax.set_ylabel('Volumetric water content (m³/m³)', color=INK, fontsize=9.5)
    # Headroom above the data holds the legend
    vwc_ax.set_ylim(0, max(0.45, float(np.nanmax(rows['vwc_m3_m3'].tolist() + [0]))) + 0.18)
    vwc_ax.legend(loc='upper right', fontsize=8, frameon=True, framealpha=0.95, edgecolor='#cccccc')

    rain_panel(rain_ax, rain, labels['rain'])
    time_axis(rain_ax, start, end)
    fig.suptitle(title, fontsize=12, color=INK, y=0.975)
    fig.text(0.01, 0.012, note, fontsize=7.2, color=MUTED, va='bottom', linespacing=1.4)
    fig.subplots_adjust(left=0.08, right=0.965, top=0.93, bottom=0.18)
    fig.savefig(path, dpi=200, facecolor='white')
    plt.close(fig)


def main(argv=None):
    """Fetch the three products at the site, write the series, summary and figure."""
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--output-dir', type=Path, default=ROOT / 'outputs/east_bay_landslides')
    parser.add_argument('--site', default='P223')
    parser.add_argument('--station-config', type=Path, default=ROOT / 'metadata/gnss_ir/east_bay_landslides_stations.json')
    parser.add_argument('--smap-cache-dir', type=Path, help='default data/east_bay_landslides/smap_l4/<site>')
    parser.add_argument('--nisar-cache-dir', type=Path, default=ROOT / 'data/gridded_points')
    parser.add_argument('--gnss-cache-dir', type=Path, default=ROOT / 'data/gnss_ir')
    parser.add_argument('--rain-station', default='US1CAAL0043')
    parser.add_argument('--ghcnd-cache-dir', type=Path, default=ROOT / 'data/ghcnd/daily')
    parser.add_argument('--workers', type=int, default=6)
    args = parser.parse_args(argv)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    station = {s['id']: s for s in json.loads(args.station_config.read_text())['stations']}.get(args.site)
    if station is None:
        raise SystemExit(f'{args.site} is not in {args.station_config}')
    lat, lon = station['latitude_deg'], station['longitude_deg']

    # SMAP L4: a ~50 m area around the site selects its containing 9 km cell (gaia-cli keeps touched cells)
    aoi = gpd.GeoDataFrame(geometry=[Point(lon, lat)], crs=4326).to_crs(6933).buffer(50).to_crs(4326).to_frame()
    smap_dir = args.smap_cache_dir or ROOT / 'data/east_bay_landslides/smap_l4' / args.site
    first, last = WATER_YEAR[0] + sat.PST_OFFSET, WATER_YEAR[1] + sat.PST_OFFSET
    smap_data, smap_status = sat.stage_smap(aoi, first.normalize(), last.normalize(), smap_dir,
                                            variables=SMAP_VARIABLES)
    smap = sat.point_series(smap_data, lat, lon)
    smap = smap[(smap.index >= WATER_YEAR[0]) & (smap.index < WATER_YEAR[1])]
    rootzone, surface = smap['sm_rootzone'], smap['sm_surface']

    stack, site_cell = nisar_cell.fetch_windows(args.nisar_cache_dir, lat, lon, first.date(), last.date())
    in_wy = ((stack['time_utc'] - np.timedelta64(8, 'h') >= np.datetime64(WATER_YEAR[0]))
             & (stack['time_utc'] - np.timedelta64(8, 'h') < np.datetime64(WATER_YEAR[1])))
    stack = {key: values[in_wy] for key, values in stack.items()}
    valued, recommended_n = nisar_cell.recommended_counts(stack)
    half = valued.shape[0] // 2
    chosen = nisar_cell.nearest_mostly_recommended(stack, POSTING_M)
    if chosen is None:
        raise SystemExit(f'No 200 m cell within ±{half} cells of {args.site} has mostly recommended SME2 retrievals')
    nisar_all = nisar_cell.cell_series(stack, chosen['window_row'], chosen['window_col'])
    nisar_all['time_pst'] = nisar_all['time_utc'] - sat.PST_OFFSET
    nisar_ok = recommended(nisar_all)

    cache = args.gnss_cache_dir.resolve()
    log_path = cache / 'logs' / f'east_bay_wy2026_{datetime.now(timezone.utc):%Y%m%dT%H%M%SZ}.log'
    log_path.parent.mkdir(parents=True, exist_ok=True)
    with open(log_path, 'w') as log:
        gnss, notes = sat.gnss_vwc({args.site: station['networks']}, utc_days(*GNSS_DAYS), cache,
                                    args.workers, log, 'l2c')
    gnss['time_pst'] = pd.to_datetime(gnss['date']) + pd.Timedelta(hours=12) - sat.PST_OFFSET

    rain_path, rain_status = ghcnd.fetch_daily(args.ghcnd_cache_dir, args.rain_station)
    rain_daily = ghcnd.read_daily_precipitation(rain_path)
    rain = rain_periods(rain_daily, WATER_YEAR[0], WATER_YEAR[1])
    rain_dates = pd.to_datetime(rain_daily['date'])
    multiday_omitted = int((rain_daily['prcp_mm'].isna() & rain_daily['mdpr_mm'].notna()
                            & (rain_dates > WATER_YEAR[0]) & (rain_dates <= WATER_YEAR[1])).sum())
    rain_header = pd.read_csv(rain_path, nrows=1)
    rain_name = str(rain_header['NAME'].iloc[0]).split(',')[0]
    rain_km = sat.distance_km((lat, lon), (float(rain_header['LATITUDE'].iloc[0]),
                                           float(rain_header['LONGITUDE'].iloc[0])))

    series = pd.concat([
        pd.DataFrame(dict(time_pst=rootzone.index, source='smap_l4_rootzone', value=rootzone.values,
                          uncertainty=float('nan'), units='m3/m3, 0-100 cm')),
        pd.DataFrame(dict(time_pst=surface.index, source='smap_l4_surface', value=surface.values,
                          uncertainty=float('nan'), units='m3/m3, 0-5 cm')),
        pd.DataFrame(dict(time_pst=gnss['time_pst'], source='gnss_ir', value=gnss['vwc_m3_m3'],
                          uncertainty=gnss['vwc_se_m3_m3'], units='m3/m3, ~0-5 cm')),
        pd.DataFrame(dict(time_pst=rain['end'], source='rain', value=rain['rain_mm'], uncertainty=float('nan'),
                          units='mm per 24 h')),
        pd.DataFrame(dict(time_pst=nisar_ok['time_pst'], source='nisar_sme2', value=nisar_ok['sm_m3m3'],
                          uncertainty=nisar_ok['sm_uncertainty_m3m3'], units='m3/m3, ~0-5 cm'))])
    series = series[(series['time_pst'] >= WATER_YEAR[0]) & (series['time_pst'] < WATER_YEAR[1])]
    stem = f'wy2026_{args.site}'
    series.round({'value': 4, 'uncertainty': 4}).to_csv(args.output_dir / f'{stem}_series.csv', index=False)

    # Daily (UTC day) agreement: GNSS-IR with SMAP L4 surface and NISAR (reliability check), and every
    # series with SMAP L4 root zone (shown in the legend)
    gnss_daily = gnss.set_index(pd.to_datetime(gnss['date']))['vwc_m3_m3']
    surface_daily, rootzone_daily = (utc_daily_mean(surface), utc_daily_mean(rootzone))
    nisar_daily = nisar_ok.groupby(nisar_ok['time_utc'].dt.normalize())[
        'sm_m3m3'].mean()
    wy = (gnss_daily.index >= WATER_YEAR[0]) & (gnss_daily.index < WATER_YEAR[1])
    r_smap, n_smap = daily_r(gnss_daily[wy], surface_daily)
    r_nisar, n_nisar = daily_r(gnss_daily[wy], nisar_daily)
    vs_rootzone = {name: daily_r(daily, rootzone_daily) for name, daily in
                   dict(smap_l4_surface=surface_daily, gnss_ir=gnss_daily[wy], nisar_sme2_recommended=nisar_daily).items()}
    summary = dict(
        site=dict(id=args.site, latitude_deg=lat, longitude_deg=lon, networks=station['networks'],
                  distance_to_balt1_km=round(sat.distance_km((lat, lon), sat.BALT1_LATLON), 2)),
        time_reference='PST (UTC-8); GNSS-IR values are UTC days stamped 12:00 UTC',
        water_year_pst=[t.isoformat() for t in WATER_YEAR],
        smap=dict(product='SPL4SMGP v008', variables=list(SMAP_VARIABLES), via='gaia_cli.datasets.smap_l4',
                  steps=len(smap), cache=smap_status,
                  cells_staged_epsg6933=dict(x=[float(v) for v in smap_data['x']], y=[float(v) for v in smap_data['y']])),
        nisar=dict(product='NISAR L3 SME2 PROVISIONAL', field='soilMoisture', uncertainty='soilMoistureUncertainty',
                   site_cell_ease_row_col=list(site_cell),
                   site_cell=dict(acquisitions_with_value=int(valued[half, half]),
                                  recommended=int(recommended_n[half, half])),
                   selection_rule='nearest 200 m cell (within ±5 km) where more than half of the WY2026 acquisitions '
                                  'with a value are recommended (retrievalQualityFlag bit 0 clear)',
                   chosen_cell=chosen, plotted=len(nisar_ok), cache=str(args.nisar_cache_dir)),
        gnss_ir=dict(days_utc=[str(d) for d in GNSS_DAYS], notes=notes, log=str(log_path),
                     days_in_water_year=int(wy.sum())),
        rain=dict(station=args.rain_station, name=rain_name, distance_km=round(rain_km, 2), source='GHCN-Daily (NCEI)',
                  periods=len(rain), multiday_reports_omitted=multiday_omitted,
                  total_mm=round(float(rain['rain_mm'].sum()), 1), cache=rain_status),
        daily_correlation_utc_days=dict(gnss_vs_smap_surface=dict(r=r_smap, n=n_smap),
                                        gnss_vs_nisar_recommended=dict(r=r_nisar, n=n_nisar),
                                        vs_smap_l4_rootzone={k: dict(r=r, n=n) for k, (r, n) in vs_rootzone.items()}))
    (args.output_dir / f'{stem}_summary.json').write_text(json.dumps(summary, indent=2, default=str) + '\n')

    note = ('SMAP: SPL4SMGP v008 via gaia-cli at the 9 km EASE-Grid 2.0 cell containing the site, 3-hour means stamped at '
            'their centre. r: Pearson r with SMAP L4 root zone on daily means (UTC days), WY2026.\n'
            'GNSS-IR: gnssrefl L2C phase, one value per UTC day at 12:00 UTC; gnssrefl default leveling '
            '(driest 15 % of DOY 180–273 days = 0.05 m³/m³).\n'
            'NISAR: SME2 soilMoisture at the nearest 200 m cell with mostly recommended retrievals '
            f'({args.site}\'s own cell: {int(recommended_n[half, half])} of {int(valued[half, half])} recommended); '
            'recommended acquisitions only.\n'
            f'Rain: GHCN-D {args.rain_station} ({rain_name}, {rain_km:.1f} km from {args.site}), 24 h ending ~07:00 local '
            f'on each date; {multiday_omitted} multiday totals omitted.\n{args.site} is {summary["site"]["distance_to_balt1_km"]:g} km from USGS BALT1, whose WY2026 '
            'record is not yet published.')
    def with_r(label, key):
        r, n = vs_rootzone[key]
        return f'{label}; r = {r:.2f} (n = {n})'

    labels = dict(rootzone='SMAP L4 root zone, 0–100 cm (9 km cell)',
                  surface=with_r('SMAP L4 surface, 0–5 cm (9 km cell)', 'smap_l4_surface'),
                  gnss=with_r(f'GNSS-IR {args.site}, L2C daily', 'gnss_ir'),
                  nisar=with_r(f'NISAR SME2, recommended ({chosen["distance_m"]:.0f} m away, {chosen["land_cover"]})',
                               'nisar_sme2_recommended'),
                  rain=f'{rain_name} (GHCN-D {args.rain_station}), daily')
    site_moisture_figure(
        args.site, rootzone, surface, gnss, nisar_ok, rain, WATER_YEAR[0], WATER_YEAR[1], labels,
        f'Soil moisture at GNSS site {args.site} (East Bay Hills), water year 2026', note,
        args.output_dir / f'{stem}_soil_moisture.png')
    print(f'SMAP {len(smap)} steps; NISAR {len(nisar_ok)}/{len(nisar_all)} recommended; GNSS-IR {int(wy.sum())} days; '
          f'daily r vs SMAP surface {r_smap} (n={n_smap}), vs NISAR {r_nisar} (n={n_nisar}); '
          f'vs SMAP root zone {vs_rootzone}; wrote {args.output_dir}')


if __name__ == '__main__':
    main()
