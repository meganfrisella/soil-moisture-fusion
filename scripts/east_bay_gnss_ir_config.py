"""Build the GNSS-IR screening inputs for the East Bay Hills catchments: a station config and NISAR SME2 days.

Run from the repository root after ``east_bay_build_maps.py`` has written ``sites.csv``
and ``catchments.geojson``:

    pixi run python scripts/east_bay_gnss_ir_config.py

then screen with

    pixi run python scripts/screen_gnss_sites.py \
        --config metadata/gnss_ir/east_bay_landslides_stations.json \
        --days-file metadata/gnss_ir/east_bay_landslides_days.txt \
        --cache-dir data/gnss_ir --output-dir metadata/gnss_ir

Stations are the ``current`` GNSS sites in ``sites.csv`` (within 5 km of the
catchments; record within 365 days of the as-of date or NCN "Operational").
``networks`` routes RINEX discovery in ``gnss.archives``: ``NCN`` when NOAA
NCN lists the site, ``NOTA`` when its EarthScope networks include NOTA Core
or NOTA Affiliated, and ``SOPAC`` for every site (anonymous RINEX 2 fallback,
used only when no NCN/EarthScope file exists for a day). Coordinates are WGS84
degrees from the merged site catalogs.

Days are the distinct UTC calendar dates of NISAR L3 SME2 PROVISIONAL
acquisition starts (CMR, public, no credentials) whose original footprint
polygons intersect the union of the ten catchments (WGS84). A UTC date matches
the GNSS daily file containing that acquisition.

Writes ``east_bay_landslides_stations.json`` and ``east_bay_landslides_days.txt``
to ``--output-dir`` (default ``metadata/gnss_ir``).

After screening, select GNSS-IR candidates instead (no CMR query):

    pixi run python scripts/east_bay_gnss_ir_config.py \
        --screening metadata/gnss_ir/east_bay_landslides_screening.json --keep OHLN ZOA1

This writes ``east_bay_landslides_candidates_stations.json``, a station config
with every site that passes the screen plus the ``--keep`` sites. Each entry
records its screening summary: overall result, failed checks, L2 SNR status,
median reflector height (m), number of gnssrefl L2C arcs and the maximum
sampling interval (s). Kept sites that fail carry a ``screening_note``
listing the failed checks.

For the Thomas et al. (2019) study period (water year 2017) instead:

    pixi run python scripts/east_bay_gnss_ir_config.py --study-period

writes ``east_bay_landslides_wy2017_stations.json``: every GNSS site in ``sites.csv``, current or
historical, whose catalog record spans 2016-10-01 to 2017-09-30, ordered by distance (km, NAD83 /
UTM 10N) to USGS BALT1. It also writes ``east_bay_landslides_wy2017_days.txt``: the 15th of each
month from 2016-10 to 2017-09 (12 UTC dates). Screen these with ``scripts/screen_gnss_sites.py``
exactly as above, passing those two files.
"""

import argparse
from datetime import datetime, timezone
import json
from pathlib import Path
import sys

import geopandas as gpd
import pandas as pd
from shapely.geometry import shape

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'src'))
from maps.nisar_footprints import cmr_geometry
from nisar.discovery import search_box

NOTA_CLASSES = ('NOTA Core', 'NOTA Affiliated')
NAME = 'east_bay_landslides'


def networks_for(site):
    """Archive routing labels for one sites.csv GNSS row."""
    labels = []
    if 'NCN' in str(site['rinex_catalog']):
        labels.append('NCN')
    if any(c in str(site['network']) for c in NOTA_CLASSES):
        labels.append('NOTA')
    return labels + ['SOPAC']


STUDY_PERIOD = ('2016-10-01', '2017-09-30')   # Thomas et al. (2019) water year 2017, inclusive dates


def _station_entry(s):
    """Screening config entry for one sites.csv GNSS row."""
    return dict(id=s['id'], name=s['name'], networks=networks_for(s),
                latitude_deg=float(s['latitude_deg']), longitude_deg=float(s['longitude_deg']),
                catalogs=s['source'], catchment=None if pd.isna(s['catchment']) else s['catchment'],
                distance_to_catchments_km=float(s['distance_to_catchments_km']),
                record_end=s['record_end'], status_basis=s['status_basis'])


def station_config(sites):
    """Screening station config (``stations`` list with id, networks, WGS84 coordinates) for current GNSS sites."""
    current = sites[(sites['sensor'] == 'gnss') & (sites['status'] == 'current')]
    stations = [_station_entry(s) for _, s in current.iterrows()]
    return dict(
        description='Current GNSS sites within 5 km of the ten Thomas et al. (2019) East Bay Hills focus catchments.',
        selection_rule='sites.csv rows with sensor gnss and status current (record within 365 days of the as-of '
                       'date, or NCN "Operational")',
        networks_rule='NCN if NOAA NCN lists the site; NOTA if EarthScope networks include NOTA Core/Affiliated; '
                      'SOPAC for every site (anonymous RINEX 2 fallback)',
        units=dict(latitude_deg='decimal degrees, north positive', longitude_deg='decimal degrees, east positive',
                   distance_to_catchments_km='km in NAD83 / UTM 10N, 0 inside a catchment'),
        stations=stations)


def study_period_config(sites, anchor_id='BALT1', period=STUDY_PERIOD):
    """Station config of GNSS sites whose record spans ``period``, nearest to the ``anchor_id`` probe first."""
    gnss = sites[(sites['sensor'] == 'gnss') & (sites['record_start'] <= period[0])
                 & (sites['record_end'] >= period[1])]
    anchor = sites[sites['id'].str.split('.').str[-1] == anchor_id]
    if len(anchor) != 1:
        raise ValueError(f'Expected one {anchor_id} row in sites.csv, found {len(anchor)}')
    points = gpd.GeoSeries(gpd.points_from_xy(pd.concat([anchor, gnss])['longitude_deg'],
                                              pd.concat([anchor, gnss])['latitude_deg']), crs=4326).to_crs(26910)
    gnss = gnss.assign(distance_to_anchor_km=(points.iloc[1:].distance(points.iloc[0]) / 1000).round(2).values)
    stations = [dict(_station_entry(s), record_start=s['record_start'], status=s['status'],
                     **{f'distance_to_{anchor_id.lower()}_km': float(s['distance_to_anchor_km'])})
                for _, s in gnss.sort_values(['distance_to_anchor_km', 'id']).iterrows()]
    return dict(
        description=f'GNSS sites within 5 km of the ten Thomas et al. (2019) East Bay Hills focus catchments whose '
                    f'catalog record spans {period[0]} to {period[1]}, nearest to USGS {anchor_id} first.',
        selection_rule='sites.csv rows with sensor gnss, record_start <= period start and record_end >= period end '
                       '(any status)',
        networks_rule='NCN if NOAA NCN lists the site; NOTA if EarthScope networks include NOTA Core/Affiliated; '
                      'SOPAC for every site (anonymous RINEX 2 fallback)',
        units=dict(latitude_deg='decimal degrees, north positive', longitude_deg='decimal degrees, east positive',
                   distance_to_catchments_km='km in NAD83 / UTM 10N, 0 inside a catchment',
                   **{f'distance_to_{anchor_id.lower()}_km': 'km in NAD83 / UTM 10N'}),
        stations=stations)


def study_period_days(period=STUDY_PERIOD):
    """The 15th of each month in ``period`` (UTC dates)."""
    return [d.date() for d in pd.date_range(period[0], period[1], freq='MS') + pd.Timedelta(days=14)]


def candidate_config(config, screening, keep, screening_path):
    """Station config of screening passes plus ``keep`` sites, each annotated with its screening summary."""
    results = {r['id']: r for r in screening['stations']}
    unknown = set(keep) - set(results)
    if unknown:
        raise ValueError(f'--keep sites not in the screening: {sorted(unknown)}')
    stations = []
    for station in config['stations']:
        result = results.get(station['id'])
        if result is None or (result['overall'] != 'pass' and station['id'] not in keep):
            continue
        checks = result.get('checks', {})
        value = lambda name: (checks.get(name, {}).get('value') or {})
        failed = {name: check['reason'] for name, check in checks.items() if check['status'] != 'pass'}
        if result['overall'] == 'error':
            failed['error'] = result.get('error')
        entry = dict(station, gnss_ir_screening=dict(
            overall=result['overall'], failed_checks=failed, flags=result.get('flags', []),
            l2_snr_status=value('signal').get('l2_snr_status'), median_rh_m=value('antenna_height').get('median_rh_m'),
            l2c_arcs=value('antenna_height').get('n_arcs'),
            max_interval_s=value('sampling_interval').get('max_interval_s')))
        if result['overall'] != 'pass':
            entry['screening_note'] = ('Kept by request although it does not pass the GNSS-IR screen: '
                                       + '; '.join(f'{k}: {v}' for k, v in failed.items()))
        stations.append(entry)
    return dict(
        description='GNSS-IR candidates among the current East Bay Hills GNSS sites: every screening pass, plus '
                    'sites kept by request although they fail (see screening_note).',
        screening=str(screening_path), screening_days=screening['sampled_days_rule'],
        kept_despite_failure=sorted(keep),
        units=dict(config['units'], median_rh_m='metres, antenna phase centre to reflecting surface',
                   max_interval_s='seconds'),
        stations=stations)


def nisar_days(catchments):
    """Distinct UTC dates of SME2 acquisitions whose footprints intersect the catchments, plus search metadata."""
    union = catchments.to_crs(4326).union_all()
    granules, record = search_box(tuple(union.bounds))
    hits = [g for g in granules if shape(cmr_geometry(g.catalog_item['umm'])).intersects(union)]
    return sorted({g.start.date() for g in hits}), hits, record


def main(argv=None):
    """Write the station config and the NISAR-date days file."""
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--sites', type=Path, default=ROOT / 'outputs/east_bay_landslides/sites.csv')
    parser.add_argument('--catchments', type=Path, default=ROOT / 'outputs/east_bay_landslides/catchments.geojson')
    parser.add_argument('--output-dir', type=Path, default=ROOT / 'metadata/gnss_ir')
    parser.add_argument('--screening', type=Path, help='screening JSON; write the candidate config instead')
    parser.add_argument('--keep', nargs='*', default=[], help='site IDs kept although they fail the screen')
    parser.add_argument('--study-period', action='store_true',
                        help='write the WY2017 (Thomas et al. 2019) station config and monthly days instead')
    args = parser.parse_args(argv)
    args.output_dir.mkdir(parents=True, exist_ok=True)

    if args.study_period:
        config = study_period_config(pd.read_csv(args.sites))
        (args.output_dir / f'{NAME}_wy2017_stations.json').write_text(json.dumps(config, indent=1) + '\n')
        days = study_period_days()
        header = ['# GNSS-IR screening days for the Thomas et al. (2019) study period (water year 2017): '
                  'the 15th of each month, UTC dates.']
        (args.output_dir / f'{NAME}_wy2017_days.txt').write_text('\n'.join(header + [d.isoformat() for d in days]) + '\n')
        print(f'{len(config["stations"])} stations ({", ".join(s["id"] for s in config["stations"])}); '
              f'{len(days)} days; wrote {args.output_dir}')
        return

    if args.screening:
        config = json.loads((args.output_dir / f'{NAME}_stations.json').read_text())
        candidates = candidate_config(config, json.loads(args.screening.read_text()), args.keep, args.screening)
        out = args.output_dir / f'{NAME}_candidates_stations.json'
        out.write_text(json.dumps(candidates, indent=1) + '\n')
        print(f'{len(candidates["stations"])} candidates '
              f'({", ".join(s["id"] for s in candidates["stations"])}); wrote {out}')
        return

    config = station_config(pd.read_csv(args.sites))
    (args.output_dir / f'{NAME}_stations.json').write_text(json.dumps(config, indent=1) + '\n')

    days, hits, record = nisar_days(gpd.read_file(args.catchments))
    if not days:
        raise SystemExit('No NISAR SME2 acquisitions intersect the catchments')
    tracks = sorted({(g.track, g.frame) for g in hits})
    header = [
        '# GNSS-IR screening days for the East Bay Hills catchments: UTC calendar dates, one per line.',
        f'# Source: distinct acquisition-start UTC dates of the {len(hits)} NISAR L3 SME2 PROVISIONAL granules whose',
        '# CMR footprints intersect the ten Thomas et al. (2019) catchments',
        f'# ({hits[0].start:%Y-%m-%dT%H:%M:%SZ} to {hits[-1].start:%Y-%m-%dT%H:%M:%SZ}; track/frame {tracks}).',
        f'# CMR query: {record["catalog_query"]}',
        f'# Retrieved {datetime.now(timezone.utc):%Y-%m-%dT%H:%M:%SZ}. A UTC date matches the GNSS daily file containing it.',
    ]
    (args.output_dir / f'{NAME}_days.txt').write_text('\n'.join(header + [d.isoformat() for d in days]) + '\n')
    print(f'{len(config["stations"])} stations; {len(days)} days from {len(hits)} SME2 granules '
          f'({days[0]} to {days[-1]}); wrote {args.output_dir}')


if __name__ == '__main__':
    main()
