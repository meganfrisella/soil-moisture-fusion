"""Map the USGS BALT landslide-monitoring network and every nearby in-situ soil-moisture probe.

The map area is the box around the BALT sites and the ten East Bay Hills catchments (Thomas et al.,
2019), padded by ``--buffer-km`` (default 10 km) in NAD83 / UTM zone 10N (EPSG:26910). The catchments
set the area but are not drawn. The map shows soil-moisture probes (in-ground point sensors and
cosmic-ray (COSMOS) stations, every status: current, historical, unknown; GNSS-IR is not included) over
USGS Watershed Boundary Dataset HUC-12 subwatershed outlines (``wbd.py``).

Probe sources:
  - Catalogs queried by ``sensors.py`` over the box: ISMN station inventory, the USGS BALT data release
    (doi:10.5066/P13T8KQH; BALT1–3), NRCS AWDB (SMS element), NOAA USCRN, AmeriFlux (SWC) and USGS Water
    Data (parameter codes 74207, 46311, 72181).
  - ``--extra-probes`` (default ``metadata/soil_moisture_probes/bay_area_probes.csv``): sites found by a
    manual search of other networks, web pages and publications (BALT4 among them), each with its
    coordinate source and accuracy. Rows whose id a catalog already returned are dropped.
Status: ``current`` = record within 365 days of ``--as-of``; ``historical`` = ended earlier; ``unknown`` =
no end date published (see ``sensors.py``). BALT sites take their status from the ``Last-Modified`` time of
their USGS real-time soil-moisture plots (HTTP HEAD on ``REALTIME_PLOT``; checked each run), since the data
releases carry no end date. Probes whose coordinates are place-name estimates (accuracy ~1 km or coarser)
are labelled with an asterisk.

Run from the repository root after ``pixi install``:

    pixi run python scripts/east_bay_balt_network_map.py

Prerequisites: internet access to ScienceBase, ISMN, NRCS AWDB, NOAA NCEI, AmeriFlux, USGS Water Data,
landslides.usgs.gov, The National Map (WBD) and the Census Bureau. Options: ``--output-dir`` (default ``outputs/east_bay_landslides``),
``--sciencebase-dir`` (MD5-verified catchments and BALT files; default ``data/east_bay_landslides/sciencebase``),
``--cache-dir`` (catalog responses; default ``data/east_bay_landslides/<today>``), ``--ismn-dir`` (default
``data/ismn/<today>``), ``--census-dir`` (Census 1:500k state boundaries; default ``data/gnss_station_catalogs``),
``--wbd-dir`` (cached WBD HUC-12 GeoJSON; default ``data/wbd``),
``--as-of``, ``--buffer-km``, ``--extra-probes``. Existing files are verified and reused; only missing ones
are downloaded.

Writes to ``--output-dir``:
  - ``balt_network_probes_map.png``: the map.
  - ``balt_network_probes.csv``: every probe in the box (WGS84 degrees; record dates UTC calendar dates,
    BALT dates PST) with source, status and basis, sensor type, coordinate source and accuracy, BALT
    membership, ids of the same site in other sources (merged when within 250 m), distance to the nearest
    catchment (km) and containing catchment.
  - ``balt_network_sources.json``: area, file statuses and catalog requests.
"""

import argparse
from datetime import date, datetime, timezone
from email.utils import parsedate_to_datetime
import json
from pathlib import Path
import sys
from urllib.error import HTTPError, URLError
from urllib.request import Request, urlopen

import geopandas as gpd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import pandas as pd
from shapely.geometry import box as box_polygon

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'src'))
from east_bay import catchments as catchment_data  # noqa: E402
from east_bay.figures import HALO, INK, LAND, MUTED, WATER, frame, land_polygon, scale_and_north, tint  # noqa: E402
from east_bay import sensors  # noqa: E402
from east_bay import wbd  # noqa: E402
from gnss import catalogs  # noqa: E402
from ingest.downloads import copy_response, publish_file  # noqa: E402
from insitu import ismn  # noqa: E402
from maps.station_catalogs import Catalog  # noqa: E402

BUFFER_KM = 10
EXTRA_PROBES = ROOT / 'metadata/soil_moisture_probes/bay_area_probes.csv'
EXTRA_COLUMNS = ['id', 'name', 'network', 'provider', 'latitude_deg', 'longitude_deg', 'coordinate_source',
                 'coordinate_accuracy', 'sensor_type', 'depths_cm', 'record_start', 'record_end', 'status',
                 'status_basis', 'data_url', 'public_data', 'notes']
OUTPUT_COLUMNS = ['id', 'name', 'source', 'network', 'latitude_deg', 'longitude_deg', 'sensor_type', 'balt',
                  'record_start', 'record_end', 'status', 'status_basis', 'coordinate_source',
                  'coordinate_accuracy', 'also_listed_as', 'distance_to_catchments_km', 'catchment', 'details']
REALTIME_PLOT = 'https://landslides.usgs.gov/static/landslides-realtime/plots/{site}_ppVWC{nest}_twoWeek.png'
APPROXIMATE = ('~1 km', '~3 km')   # coordinate_accuracy prefixes of place-name estimates (labelled with *)
SAME_SITE_M = 250   # probes of one sensor type from different sources closer than this are one site
# Which listing of a site is kept: earlier sources first (they carry the site's own record span)
SOURCE_ORDER = ['USGS BALT data release', 'NOAA USCRN', 'NRCS AWDB', 'AmeriFlux', 'USGS Water Data', 'ISMN']


def read_extra_probes(path):
    """Manually found probes as site rows plus sensor_type and coordinate provenance columns."""
    table = pd.read_csv(path, dtype=str).fillna('')
    missing = set(EXTRA_COLUMNS) - set(table.columns)
    if missing:
        raise ValueError(f'{path} lacks columns {sorted(missing)}')
    bad = set(table['sensor_type']) - set(PROBE_MARKERS) | set(table['status']) - set(STATUS_FILL)
    if bad:
        raise ValueError(f'{path} has unknown sensor_type/status values {sorted(bad)}')
    rows = []
    for r in table.to_dict('records'):
        details = '; '.join(f'{k}: {r[k]}' for k in ('depths_cm', 'data_url', 'public_data', 'notes') if r[k])
        rows.append(dict(sensors.row(sensor='probe', id=r['id'], name=r['name'], source=r['provider'],
                                     network=r['network'], latitude_deg=float(r['latitude_deg']),
                                     longitude_deg=float(r['longitude_deg']), record_start=r['record_start'] or None,
                                     record_end=r['record_end'] or None, status=r['status'],
                                     status_basis=r['status_basis'], details=details),
                         sensor_type=r['sensor_type'], coordinate_source=r['coordinate_source'],
                         coordinate_accuracy=r['coordinate_accuracy']))
    return rows


def is_balt(ids):
    """True for USGS BALT landslide-monitoring site ids (``USGS.BALT<n>``)."""
    return pd.Series(ids).str.match(r'USGS\.BALT\d+$').to_numpy()


def balt_realtime_status(site, as_of, opener=urlopen):
    """(status, basis) of a BALT site from the newest Last-Modified of its two real-time VWC plots (UTC date)."""
    stamps = []
    for nest in ('us', 'ds'):
        address = REALTIME_PLOT.format(site=site.lower(), nest=nest)
        try:
            with opener(Request(address, method='HEAD', headers={'User-Agent': 'soil-moisture-fusion'}),
                        timeout=60) as response:
                modified = response.headers.get('Last-Modified')
        except (HTTPError, URLError, TimeoutError):
            continue
        if modified:
            stamps.append(parsedate_to_datetime(modified).date())
    if not stamps:
        return 'unknown', 'No USGS real-time soil-moisture plot found; data releases give no end date'
    last = max(stamps)
    return sensors.status_of(last, as_of), f'USGS real-time soil-moisture plot last modified {last} (UTC)'


def map_area(catchments, balt_points, buffer_m):
    """Box (EPSG:26910 polygon) around the catchments and BALT points, padded by ``buffer_m``."""
    extent = gpd.GeoSeries([catchments.union_all(), *balt_points], crs=catchments.crs).total_bounds
    west, south, east, north = extent
    return box_polygon(west - buffer_m, south - buffer_m, east + buffer_m, north + buffer_m)


def catalog_rows(rows):
    """Catalog site rows with sensor_type (ISMN cosmic-ray networks, else point) and catalog coordinates."""
    for r in rows:
        r['sensor_type'] = 'cosmic-ray' if str(r.get('details') or '').startswith('cosmic_ray') else 'point'
        r['coordinate_source'] = r['source'] + ' catalog'
        r['coordinate_accuracy'] = 'catalog'
    return rows


def merge_same_sites(probes, distance_m=SAME_SITE_M):
    """One row per site: probes of one sensor type from different sources within ``distance_m`` are merged.

    ``probes`` is a projected GeoDataFrame. The row kept is the first in ``SOURCE_ORDER`` (manual sources
    after the catalogs); the others' ids go to ``also_listed_as``.
    """
    rank = {source: i for i, source in enumerate(SOURCE_ORDER)}
    probes = probes.assign(_rank=[rank.get(s, len(rank)) for s in probes['source']]).sort_values(['_rank', 'id'])
    kept, merged = [], {}
    for index, site in probes.iterrows():
        match = next((k for k in kept if probes.at[k, 'sensor_type'] == site['sensor_type']
                      and probes.at[k, 'source'] != site['source']
                      and probes.at[k, 'geometry'].distance(site['geometry']) < distance_m), None)
        if match is None:
            kept.append(index)
        else:
            merged.setdefault(match, []).append(site['id'])
    out = probes.loc[kept].drop(columns='_rank')
    out['also_listed_as'] = ['; '.join(merged.get(k, [])) for k in kept]
    return out


PROBE_GROUP_COLORS = {'balt': '#f47230', 'other': '#257de0'}   # categorical slots 2 and 1 (validated)
PROBE_MARKERS = {'point': '^', 'cosmic-ray': 's'}
STATUS_FILL = {'current': 'filled', 'historical': 'hollow', 'unknown': 'pale'}
HUC12_EDGE = '#5e7d96'   # slate blue: the map's only boundary layer, recessive beside the probes


def probe_network_map(huc12, bounds, probes, census_zip, path, as_of, buffer_km, label_limit=40):
    """Write the BALT-network map: WBD HUC-12 outlines and soil-moisture probes over ``bounds`` (EPSG:26910 box).

    ``huc12`` (EPSG:26910) is drawn as subwatershed outlines beneath the probes.

    ``probes`` (GeoDataFrame, EPSG:26910) has ``balt`` (bool), ``sensor_type`` (point | cosmic-ray) and
    ``status``. Colour marks BALT vs other networks, marker the sensor type and fill the status (filled =
    current, hollow = historical, pale = unknown). Every probe is labelled when there are at most
    ``label_limit``; otherwise only BALT sites are.
    """
    fig, ax = plt.subplots(figsize=(8.6, 9.0))
    ax.set_facecolor(WATER)
    frame(ax, bounds)
    extent = box_polygon(ax.get_xlim()[0], ax.get_ylim()[0], ax.get_xlim()[1], ax.get_ylim()[1])
    land_polygon(census_zip, extent).plot(ax=ax, color=LAND, edgecolor='#b9c6cf', linewidth=0.5, zorder=1)
    huc12.boundary.plot(ax=ax, color=HUC12_EDGE, linewidth=0.7, zorder=3)

    handles = []
    for group, group_label in (('balt', 'USGS BALT landslide-monitoring site'), ('other', 'Other soil-moisture probe')):
        for sensor_type, type_label in (('point', ''), ('cosmic-ray', ', cosmic-ray (COSMOS)')):
            for status, fill in STATUS_FILL.items():
                subset = probes[(probes['balt'] == (group == 'balt')) & (probes['sensor_type'] == sensor_type)
                                & (probes['status'] == status)]
                if subset.empty:
                    continue
                color = PROBE_GROUP_COLORS[group]
                face = {'filled': color, 'hollow': 'white', 'pale': tint(color)}[fill]
                edge = INK if fill == 'filled' else color
                ax.scatter(subset.geometry.x, subset.geometry.y, s=90 if group == 'balt' else 55,
                           marker=PROBE_MARKERS[sensor_type], facecolor=face, edgecolor=edge, linewidth=1.0,
                           zorder=6 if group == 'balt' else 5)
                handles.append(Line2D([], [], linestyle='none', marker=PROBE_MARKERS[sensor_type],
                                      markersize=9 if group == 'balt' else 7.5, markerfacecolor=face,
                                      markeredgecolor=edge,
                                      label=f'{group_label}{type_label}, {status} ({len(subset)})'))
    labelled = probes if len(probes) <= label_limit else probes[probes['balt']]
    right_edge = ax.get_xlim()[1] - 8_000
    for site in labelled.itertuples():
        flip = site.geometry.x > right_edge   # keep labels near the right edge inside the frame
        ax.annotate(site.label, (site.geometry.x, site.geometry.y), xytext=(-6 if flip else 6, 4),
                    textcoords='offset points', ha='right' if flip else 'left',
                    fontsize=10 if site.balt else 8, fontweight='bold' if site.balt else 'normal', color=INK,
                    path_effects=HALO, zorder=7)

    handles.append(Line2D([], [], color=HUC12_EDGE, linewidth=1.0, label='HUC-12 subwatershed (USGS WBD)'))
    ax.legend(handles=handles, loc='upper right', fontsize=8.5, frameon=True, framealpha=0.95, edgecolor='#cccccc',
              borderpad=0.5, labelspacing=0.35, handletextpad=0.6)
    scale_and_north(ax)
    ax.set_xlabel('')
    ax.set_ylabel('')
    ax.set_title('USGS BALT landslide-monitoring network and nearby soil-moisture probes',
                 fontsize=10.5, loc='left', color=INK)
    fig.text(0.02, 0.012,
             f'NAD83 / UTM zone 10N. Area: BALT sites and the Thomas et al. (2019) East Bay catchments (not drawn), '
             f'padded {buffer_km:g} km.\nCurrent = record within 365 days of {as_of}; historical = ended earlier; '
             'unknown = no end date published. BALT status from USGS real-time plots.\n'
             '* Location estimated from a place name (±1–3 km). '
             'HUC-12: USGS Watershed Boundary Dataset '
             '(The National Map). Probe sources and coordinates: balt_network_probes.csv.',
             fontsize=6.5, color=MUTED, ha='left', va='bottom')
    fig.subplots_adjust(left=0.02, right=0.98, top=0.96, bottom=0.05)
    fig.savefig(path, dpi=250, bbox_inches='tight', pad_inches=0.15)
    plt.close(fig)


def main(argv=None):
    """Fetch catchments and probe catalogs, select probes in the area, write the table, sources and map."""
    today = datetime.now(timezone.utc).date().isoformat()
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--output-dir', type=Path, default=ROOT / 'outputs/east_bay_landslides')
    parser.add_argument('--sciencebase-dir', type=Path, default=ROOT / 'data/east_bay_landslides/sciencebase')
    parser.add_argument('--cache-dir', type=Path, default=ROOT / 'data/east_bay_landslides' / today)
    parser.add_argument('--ismn-dir', type=Path, default=ROOT / 'data/ismn' / today)
    parser.add_argument('--census-dir', type=Path, default=ROOT / 'data/gnss_station_catalogs')
    parser.add_argument('--wbd-dir', type=Path, default=ROOT / 'data/wbd')
    parser.add_argument('--as-of', type=date.fromisoformat, default=date.fromisoformat(today))
    parser.add_argument('--buffer-km', type=float, default=BUFFER_KM)
    parser.add_argument('--extra-probes', type=Path, default=EXTRA_PROBES)
    args = parser.parse_args(argv)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    files = {}

    archive, files[catchment_data.CATCHMENT_FILE] = catchment_data.fetch_catchments(args.sciencebase_dir)
    catchments = catchment_data.load_catchments(archive)
    balt = {}
    for site, (name, key, md5) in sensors.BALT_FILES.items():
        balt[site], files[name] = catchment_data.fetch_sciencebase(
            args.sciencebase_dir, sensors.BALT_ITEM, name, key, md5)
    everywhere = (-180, -90, 180, 90)
    released = catalog_rows(sensors.balt_sites(balt, everywhere))
    extra = read_extra_probes(args.extra_probes)
    balt_rows = released + [r for r in extra if is_balt([r['id']])[0]]
    points = gpd.points_from_xy([r['longitude_deg'] for r in balt_rows], [r['latitude_deg'] for r in balt_rows],
                                crs=4326).to_crs(catchments.crs)
    area = map_area(catchments, points, args.buffer_km * 1000)
    query_box = tuple(gpd.GeoSeries([area], crs=catchments.crs).to_crs(4326).total_bounds)

    inventory, files[ismn.STATIONS_FILE] = ismn.fetch(args.ismn_dir)
    catalog = Catalog(args.cache_dir)
    rows = released + catalog_rows(
        sensors.ismn_sites(ismn.conus_stations(inventory), ismn.snapshot_date(inventory), query_box)
        + sensors.awdb_sites(catalog, query_box) + sensors.uscrn_sites(catalog, query_box)
        + sensors.ameriflux_sites(catalog, query_box) + sensors.usgs_water_data_sites(catalog, query_box, args.as_of))
    found = {r['id'] for r in rows}
    duplicates = sorted(r['id'] for r in extra if r['id'] in found)
    rows += [r for r in extra if r['id'] not in found]

    frame = sensors.site_frame(rows)
    probes = gpd.GeoDataFrame(frame, geometry=gpd.points_from_xy(frame['longitude_deg'], frame['latitude_deg']),
                              crs=4326).to_crs(catchments.crs)
    probes = merge_same_sites(probes[probes.within(area)])
    probes['balt'] = is_balt(probes['id'])
    realtime = {i: balt_realtime_status(i.split('.')[-1], args.as_of) for i in probes.loc[probes['balt'], 'id']}
    for site_id, (status, basis) in realtime.items():
        probes.loc[probes['id'] == site_id, ['status', 'status_basis']] = [status, basis]
    probes['distance_to_catchments_km'] = (probes.distance(catchments.union_all()) / 1000).round(3)
    joined = gpd.sjoin(probes, catchments[['code', 'geometry']], how='left', predicate='within')
    probes['catchment'] = joined.groupby(level=0)['code'].first()
    probes['label'] = [i.split('.')[-1] + ('*' if str(a).startswith(APPROXIMATE) else '')
                       for i, a in zip(probes['id'], probes['coordinate_accuracy'])]
    probes = probes.sort_values(['balt', 'id'], ascending=[False, True]).reset_index(drop=True)
    probes[OUTPUT_COLUMNS].to_csv(args.output_dir / 'balt_network_probes.csv', index=False)

    huc12, huc12_status = wbd.fetch_huc12(args.wbd_dir, query_box)
    huc12 = huc12.to_crs(catchments.crs)
    huc12 = huc12[huc12.intersects(area)]
    census_zip = args.census_dir / catalogs.STATE_BOUNDARY_FILE

    def zip_ok(path):
        if not Path(path).read_bytes().startswith(b'PK\x03\x04'):
            raise ValueError(f'{path} is not a zip archive')

    files[census_zip.name] = publish_file(
        census_zip, lambda out: copy_response(catalogs.STATE_BOUNDARY_URL, out), zip_ok)
    sources = dict(as_of_utc=args.as_of.isoformat(), buffer_km=args.buffer_km,
                   area_epsg26910=[round(v) for v in area.bounds], query_box_wgs84=[round(v, 4) for v in query_box],
                   ismn_snapshot=ismn.snapshot_date(inventory).isoformat(),
                   extra_probes=str(args.extra_probes.relative_to(ROOT) if args.extra_probes.is_relative_to(ROOT)
                                    else args.extra_probes),
                   extra_probes_already_in_catalogs=duplicates,
                   balt_realtime_status={k: dict(status=s, basis=b) for k, (s, b) in realtime.items()},
                   wbd_huc12=dict(url=wbd.query_url(wbd.outward_box(query_box)), cache=huc12_status,
                                  units_in_area=len(huc12),
                                  latest_load_date_utc=str(pd.to_datetime(huc12['loaddate'], unit='ms').max().date())),
                   files=files,
                   catalog_requests=list(catalog.responses.values()))
    (args.output_dir / 'balt_network_sources.json').write_text(json.dumps(sources, indent=2, default=str) + '\n')

    probe_network_map(huc12, area.bounds, probes, census_zip,
                              args.output_dir / 'balt_network_probes_map.png', args.as_of.isoformat(), args.buffer_km)
    counts = probes.groupby(['balt', 'sensor_type', 'status']).size().to_dict()
    print(f'{len(probes)} probes in the area ({counts}); extra rows already in catalogs: {duplicates}; '
          f'wrote {args.output_dir}')


if __name__ == '__main__':
    main()
