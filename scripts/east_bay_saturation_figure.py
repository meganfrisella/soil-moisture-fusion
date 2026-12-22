"""Reproduce Thomas et al. (2019) Fig. 6a for water year 2017, and write daily GNSS and rain series.

The figure is Fig. 6a: ground (USGS BALT1) and satellite (SMAP L4 root zone, area-weighted over the
San Leandro (SL) catchment) soil saturation (%), 3-hourly, PST, 2016-10-01 to 2017-09-30. Only
2016-11-01 to 2017-03-31 of the BALT1 record is published (doi:10.5066/F7M0449D); the rest is
marked as such.

Not plotted, written as CSV: daily GNSS-IR volumetric soil moisture (m³/m³, ~0–5 cm) from ``--gnss-source``:

- ``pbo_h2o`` (default, site P226): the published, field-validated PBO H2O product, used as is (its
  producers' STATSGO leveling, no saturation conversion). P226 (south San Jose, 52 km from BALT1) is the
  nearest GNSS site with a PBO H2O record in WY2017; it has no values from 2016-12-30 to 2017-05-16.
- ``gnssrefl`` (default site ZOA2): this repository's gnssrefl chain on ``--signal``. ZOA2 (FAA WAAS,
  Oakland, 24.8 km) is the nearest site whose WY2017 RINEX passes the GNSS-IR screen on L2C
  (``gnss_ir/east_bay_landslides_wy2017_screening.json``), but its series is anti-correlated with BALT1;
  closer sites record only semi-codeless P(Y) L2 (``--sites P223 P225 --signal l1``) or no SNR.

and daily rain (mm, PST calendar days) from BALT1's on-site tipping-bucket gauge (same release,
``BALT1-nov2016-mar2017-rainfall.csv``), published for 2016-11-01 to 2017-03-31 only. See
``soil_saturation.py`` for units, time stamps, porosities and weighting.

Run from the repository root after ``pixi install``:

    pixi run python scripts/east_bay_saturation_figure.py

Prerequisites: Earthdata Login (``EARTHDATA_TOKEN`` or the credentials ``nisar.catalog.earthdata_token``
reads) for SMAP through gaia-cli; an EarthScope token (``EARTHSCOPE_TOKEN`` or ``~/.earthscope/config``)
for PBO H2O and EarthScope RINEX; internet access to ScienceBase, NOAA NODD, SOPAC and IGS. For
``gnssrefl``, GNSS archives per site come from ``--station-config`` (``east_bay_gnss_ir_config.py
--study-period`` output: GNSS sites whose record spans WY2017).

Options: ``--output-dir`` (default ``outputs/east_bay_landslides``), ``--sciencebase-dir``
(MD5-verified catchments and BALT1 file; default ``data/east_bay_landslides/sciencebase``),
``--smap-cache-dir`` (monthly gaia-cli SMAP L4 netCDF; default ``data/east_bay_landslides/smap_l4``),
``--gnss-cache-dir`` (PBO H2O CSVs, RINEX, gnssrefl tree and logs; default ``data/gnss_ir``), ``--sites``,
``--workers`` (parallel RINEX downloads). Existing files are verified and reused; only missing ones are
downloaded or computed. GNSS-IR processing covers 2016-06-28 to 2017-09-30 (UTC days) so that both
years have a gnssrefl leveling window; the first run takes a few hours.

Writes to ``--output-dir``:
  - ``thomas_fig6a_wy2017.png``: the figure.
  - ``balt1_rain_daily_wy2017.csv``: date_pst, rain_mm (BALT1 gauge, PST calendar days), n_values (of 144).
  - ``soil_saturation_3hr.csv``: time_pst (3-hour interval centre, PST), source (ground | smap_l4),
    saturation_pct.
  - ``gnss_vwc_daily.csv``: site, date (UTC day), vwc_m3_m3, vwc_se_m3_m3 (PBO H2O sigma, or gnssrefl
    pass-scatter standard error), n_passes (gnssrefl only).
  - ``saturation_summary.json``: sources, porosities, SMAP cell weights, landslide windows, per-site
    GNSS-IR notes and cache statuses.
"""

import argparse
from datetime import datetime, timezone
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'src'))
from east_bay import catchments as catchment_data  # noqa: E402
from east_bay.figures import INK, MUTED, style, time_axis  # noqa: E402
from east_bay import soil_saturation as sat  # noqa: E402
from gnss import archives  # noqa: E402
from ingest.downloads import utc_days  # noqa: E402

import pandas as pd  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402


FIG6A_COLORS = {'ground': 'black', 'smap': '#808080'}    # Thomas et al. (2019) Fig. 6a: ground black, satellite grey
FIG6A_ASPECT = 2070 / 619   # Fig. 6a panel (a) plot area, width / height


def saturation_figure(ground, smap, seasons, ground_span, path):
    """Thomas et al. (2019) Fig. 6a: ground and satellite soil saturation (%) on one PST time axis.

    ``ground`` and ``smap`` are % series indexed by naive PST time. ``ground_span`` is the published BALT1
    record's (start, end), PST. Line colors follow Thomas Fig. 6a.
    """
    start, end = seasons['before'][0], seasons['after'][1]
    # Plot area width:height of Thomas Fig. 6a's panel (a) (2070 x 619 px in the published figure, ~3.34)
    width, left, right, top_in, bottom_in = 11, 0.08, 0.965, 0.55, 0.9
    axes_h = width * (right - left) / FIG6A_ASPECT
    height = axes_h + top_in + bottom_in
    fig, top = plt.subplots(figsize=(width, height))
    style(top)

    top.plot(smap.index, smap.values, color=FIG6A_COLORS['smap'], lw=1.4, zorder=3,
             label='Satellite: SMAP L4 root zone, 0–100 cm')
    top.plot(ground.index, ground.values, color=FIG6A_COLORS['ground'], lw=1.4, zorder=4,
             label='Ground: USGS BALT1, 0.25–1.40 m')
    top.set_ylim(20, 100)
    top.set_ylabel('Soil saturation (%)', color=INK, fontsize=9.5)
    gaps = [(start, ground_span[0]), (ground_span[1], end)]
    for s, e in gaps:
        top.axvspan(s, e, ymin=0, ymax=0.06, color='#ececec', lw=0, zorder=1)
    top.text(gaps[1][0] + (gaps[1][1] - gaps[1][0]) / 2, 22, 'BALT1 not published after 2017-03-31',
             ha='center', va='bottom', fontsize=8, color=MUTED, zorder=2)
    top.text(gaps[0][0] + (gaps[0][1] - gaps[0][0]) / 2, 22, 'not\npublished',
             ha='center', va='bottom', fontsize=7, color=MUTED, linespacing=0.95, zorder=2)
    # Below the spring recession, clear of both lines and the unpublished-record bar
    top.legend(loc='lower left', bbox_to_anchor=(0.5, 0.075), fontsize=8.5, frameon=True, framealpha=0.95,
               edgecolor='#cccccc')
    time_axis(top, start, end)
    fig.suptitle('Soil moisture, San Leandro (SL) catchment, water year 2017 '
                 '(after Thomas et al., 2019, Fig. 6a)', fontsize=12, color=INK, y=0.975)
    fig.text(0.01, 0.012,
             'Ground: BALT1 array means / porosity (upslope 0.43, downslope 0.34), 3-hour PST means '
             '(doi:10.5066/F7M0449D). Satellite: SPL4SMGP v008 sm_rootzone_wetness via gaia-cli,\n'
             '9 km cells weighted by area inside SL, 3-hour means.', fontsize=7.2,
             color=MUTED, va='bottom', linespacing=1.4)
    fig.subplots_adjust(left=left, right=right, top=1 - top_in / height, bottom=bottom_in / height)
    fig.savefig(path, dpi=200, facecolor='white')
    plt.close(fig)


def main(argv=None):
    """Build the ground, SMAP and GNSS-IR series, then write tables, summary and figure."""
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--output-dir', type=Path, default=ROOT / 'outputs/east_bay_landslides')
    parser.add_argument('--sciencebase-dir', type=Path, default=ROOT / 'data/east_bay_landslides/sciencebase')
    parser.add_argument('--smap-cache-dir', type=Path, default=ROOT / 'data/east_bay_landslides/smap_l4')
    parser.add_argument('--gnss-cache-dir', type=Path, default=ROOT / 'data/gnss_ir')
    parser.add_argument('--station-config', type=Path,
                        default=ROOT / 'metadata/gnss_ir/east_bay_landslides_wy2017_stations.json')
    parser.add_argument('--gnss-source', choices=['pbo_h2o', 'gnssrefl'], default='pbo_h2o')
    parser.add_argument('--sites', nargs='+', help='GNSS sites (default P226 for pbo_h2o, ZOA2 for gnssrefl)')
    parser.add_argument('--signal', choices=sorted(sat.SIGNALS), default='l2c',
                        help='GNSS signal for GNSS-IR soil moisture (default l2c)')
    parser.add_argument('--workers', type=int, default=6)
    args = parser.parse_args(argv)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    files = {}

    archive, files[catchment_data.CATCHMENT_FILE] = catchment_data.fetch_catchments(args.sciencebase_dir)
    catchments = catchment_data.load_catchments(archive)
    sl = catchments[catchments['code'] == 'SL']

    name, key, md5 = sat.BALT1_FILE
    balt1_path, files[name] = catchment_data.fetch_sciencebase(args.sciencebase_dir, sat.BALT1_ITEM, name, key, md5)
    vwc = sat.read_balt1(balt1_path)
    ground = sat.ground_saturation(vwc)
    ground_span = (vwc.index.min(), vwc.index.max())
    rain_name, rain_key, rain_md5 = sat.BALT1_RAIN_FILE
    rain_path, files[rain_name] = catchment_data.fetch_sciencebase(args.sciencebase_dir, sat.BALT1_ITEM, rain_name,
                                                                   rain_key, rain_md5)
    rain_daily = sat.daily_rain(sat.read_balt1_rain(rain_path)).dropna(subset=['rain_mm'])
    incomplete = int((rain_daily['n_values'] < 144).sum())

    smap_data, smap_status = sat.stage_smap(sl, sat.WATER_YEAR[0], sat.WATER_YEAR[1], args.smap_cache_dir)
    weights = sat.cell_weights(smap_data, sl)
    smap = sat.in_water_year(sat.catchment_saturation(smap_data, weights))

    cache = args.gnss_cache_dir.resolve()
    if args.gnss_source == 'pbo_h2o':
        sites = args.sites or ['P226']
        gnss, notes = sat.pbo_h2o_vwc(sites, cache, archives.earthscope_token())
        provenance = dict(source='PBO H2O release 2.5', sites=notes)
    else:
        sites = args.sites or ['ZOA2']
        config = json.loads(args.station_config.read_text())
        networks = {s['id']: s['networks'] for s in config['stations']}
        unknown = sorted(set(sites) - set(networks))
        if unknown:
            raise SystemExit(f'Not in {args.station_config}: {unknown}')
        log_path = cache / 'logs' / f'east_bay_saturation_{datetime.now(timezone.utc):%Y%m%dT%H%M%SZ}.log'
        log_path.parent.mkdir(parents=True, exist_ok=True)
        with open(log_path, 'w') as log:
            gnss, notes = sat.gnss_vwc({s: networks[s] for s in sites}, utc_days(sat.GNSS_LEVEL_START, sat.GNSS_END), cache, args.workers, log,
                                        args.signal)
        provenance = dict(source='gnssrefl', days_utc=[str(sat.GNSS_LEVEL_START), str(sat.GNSS_END)], sites=notes,
                          log=str(log_path))

    long = pd.concat([ground.rename('saturation_pct').to_frame().assign(source='ground'),
                      smap.rename('saturation_pct').to_frame().assign(source='smap_l4')])
    long.index.name = 'time_pst'
    long.reset_index()[['time_pst', 'source', 'saturation_pct']].round({'saturation_pct': 2}).to_csv(
        args.output_dir / 'soil_saturation_3hr.csv', index=False)
    gnss.round({'vwc_m3_m3': 4, 'vwc_se_m3_m3': 4}).to_csv(
        args.output_dir / 'gnss_vwc_daily.csv', index=False)
    rain_daily.rename_axis('date_pst').round(2).to_csv(args.output_dir / 'balt1_rain_daily_wy2017.csv')
    cells = weights.to_series().rename('area_in_sl_km2').reset_index()
    summary = dict(
        time_reference='PST (UTC-8) unless noted; GNSS-IR dates are UTC days',
        water_year_pst=[t.isoformat() for t in sat.WATER_YEAR],
        landslide_windows_pst=[[s.isoformat(), e.isoformat()] for s, e in sat.LANDSLIDE_WINDOWS],
        ground=dict(source='doi:10.5066/F7M0449D', file=name, porosity=sat.POROSITY,
                    record_pst=[t.isoformat() for t in ground_span], bins_3hr=len(ground)),
        rain=dict(source='doi:10.5066/F7M0449D', file=rain_name, days=len(rain_daily), incomplete_days=incomplete,
                  total_mm=round(float(rain_daily['rain_mm'].sum()), 1), units='mm per PST calendar day',
                  missing_code=sat.RAIN_MISSING),
        smap=dict(product='SPL4SMGP v008', variable=sat.SMAP_VARIABLE, via='gaia_cli.datasets.smap_l4',
                  cells_epsg6933=cells[cells['area_in_sl_km2'] > 0].round(3).to_dict('records'),
                  sl_area_km2=round(float(sl['area_km2'].iloc[0]), 2), steps=len(smap), cache=smap_status),
        gnss=provenance,
        files=files)
    (args.output_dir / 'saturation_summary.json').write_text(json.dumps(summary, indent=2, default=str) + '\n')
    saturation_figure(ground, smap, sat.SEASONS, ground_span,
                              args.output_dir / 'thomas_fig6a_wy2017.png')
    print(f'Ground {len(ground)} bins, SMAP {len(smap)} steps, GNSS days: '
          f'{gnss.groupby("site").size().to_dict()}; wrote {args.output_dir}')


if __name__ == '__main__':
    main()
