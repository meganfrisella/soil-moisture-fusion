"""In-situ soil-moisture probes and GNSS sites from public catalogs, as one site table.

Every row is one site with WGS84 latitude/longitude (degrees), the catalog
that listed it, its record span (UTC calendar dates; catalog metadata, not a
check of files or data gaps) and a ``status``:

* ``current``: the record ends within ``CURRENT_DAYS`` (365) of the as-of date,
  i.e. the site reports during the NISAR SME2 era; for NCN, status "Operational";
  for AWDB/USCRN/AmeriFlux, an open catalog epoch.
* ``historical``: the record ended earlier, or the catalog closed the site.
* ``unknown``: the catalog does not supply an end date (USGS BALT data releases).

Probe catalogs (``sensor='probe'``):
  - ISMN station inventory (``insitu.ismn``): point probes and COSMOS
    cosmic-ray sites. PBO_H2O GNSS-IR stations are GNSS sites and come from the
    GNSS catalogs instead.
  - USGS Bay Area Landslide Type (BALT) monitoring sites, ScienceBase item
    66ccb50cd34e98e8a92435bf (doi:10.5066/P13T8KQH): site coordinates are read
    from each CSV header (NAD83 / UTM 10N, EPSG:26910 metres; the site point is
    the mean of the soil-moisture sensor nests) and the span from its first and
    last rows (PST). EC-5 VWC (m³/m³) at the depths named in the columns.
  - NRCS AWDB stations with an SMS (soil moisture) element, any network.
  - NOAA USCRN station list (every USCRN station carries soil-moisture probes).
  - AmeriFlux towers whose public variable list includes SWC.
  - USGS Water Data time-series metadata for parameter codes 74207 (soil
    moisture, %), 46311 (soil moisture content, dry-weight %) and 72181
    (volumetric soil moisture, fraction).
GNSS catalogs (``sensor='gnss'``), merged by four-character ID:
  - NOAA NCN ITRF2020 coordinate list (coordinates preferred; status only),
  - EarthScope GAGE site metadata (every network, not only NOTA; session span),
  - Nevada Geodetic Laboratory DataHoldings (every station with daily
    solutions from any public archive; first/last solution date).
``rinex_catalog`` names NCN/EarthScope membership, i.e. whether the repository's
EarthScope/NOAA RINEX downloaders can be expected to find the site. GNSS-IR
suitability (L2C, antenna, reflector height, surroundings) is not assessed.
"""

from datetime import date, datetime, timedelta
import io
import json
from pathlib import Path
import re

import pandas as pd
from pyproj import Transformer

from gnss import catalogs
from ingest.downloads import copy_response, publish_file
from insitu.ismn import in_box
from maps.soil_stations import AMERIFLUX, ameriflux_stations
from maps.station_catalogs import AWDB, USCRN, awdb_stations, paged_features, url

CURRENT_DAYS = 365
COLUMNS = ['sensor', 'id', 'name', 'source', 'network', 'latitude_deg', 'longitude_deg',
           'record_start', 'record_end', 'status', 'status_basis', 'rinex_catalog', 'details']
BALT_ITEM = '66ccb50cd34e98e8a92435bf'
# Site -> (ScienceBase file name, disk key, MD5) as published on the catalog item.
BALT_FILES = {
    'BALT1': ('USGS_BALT1_2022-2023storms_subsurfhydro.csv',
              'b9%2F9b%2F4c%2Fb99b4cfd91998e5abd6c4743f407cb0375112136', 'c25a64ce8975afba8192ad49d748d7ce'),
    'BALT2': ('USGS_BALT2_2022-2023storms_subsurfhydro.csv',
              'e7%2F2f%2Fd7%2Fe72fd74509f64f1657701918708db40042173b82', '2072ac4aa191585922f4a743ef0744b1'),
    'BALT3': ('USGS_BALT3_2022-2023storms_subsurfhydro.csv',
              '23%2F98%2F06%2F239806da157cfb2d1c256079ae92be2e1f9b156c', '33c293b0207e6df7f02ddbb5f45f9a09'),
}
BALT_DOI = 'https://doi.org/10.5066/P13T8KQH'
USGS_TIME_SERIES = 'https://api.waterdata.usgs.gov/ogcapi/v0/collections/time-series-metadata/items'
USGS_SOIL_MOISTURE_CODES = {'74207': 'Soil moisture (%)', '46311': 'Soil moisture content, dry weight (%)',
                            '72181': 'Soil moisture content, volumetric (fraction of total volume)'}
NGL_URL = 'https://geodesy.unr.edu/NGLStationPages/DataHoldings.txt'
NGL_FILE = 'ngl_DataHoldings.txt'
UTM10_TO_WGS84 = Transformer.from_crs('EPSG:26910', 'EPSG:4326', always_xy=True)
LOCATION_RE = re.compile(r'([A-Za-z][A-Za-z ]*?)\s*\((\d+(?:\.\d+)?),\s*(\d+(?:\.\d+)?)\)')


def status_of(end, as_of, days=CURRENT_DAYS):
    """``current`` if ``end`` (date) is within ``days`` of ``as_of``, else ``historical``; ``unknown`` if None."""
    if end is None or pd.isna(end):
        return 'unknown'
    return 'current' if end >= as_of - timedelta(days=days) else 'historical'


def row(**values):
    """One site row with every column present."""
    return {column: values.get(column) for column in COLUMNS}


# --- Probes -------------------------------------------------------------------

def ismn_sites(stations, as_of, box):
    """ISMN probe and cosmic-ray stations inside ``box``; status from the soil-moisture series end."""
    rows = []
    for s in stations:
        if s.kind == 'gnss_ir' or not in_box(s.lat, s.lon, box):
            continue
        depths = '; '.join(f'{a:g}–{b:g} m' for a, b in s.depths_m)
        rows.append(row(sensor='probe', id=f'ISMN.{s.network}.{s.station_id}', name=s.name, source='ISMN',
                        network=s.network, latitude_deg=s.lat, longitude_deg=s.lon,
                        record_start=s.sm_start, record_end=s.sm_end, status=status_of(s.sm_end, as_of),
                        status_basis='ISMN soil-moisture series end date',
                        details=f'{s.kind}; depths {depths}'))
    return rows


def parse_balt(text):
    """Site point (UTM 10N metres), sensor columns and first/last timestamp from a BALT CSV.

    Coordinates come from the ``#Locations:`` header line; the site point is the
    mean of entries labelled as sensors (soil-moisture/piezometer nests), else of all entries.
    """
    lines = text.lstrip('﻿').splitlines()  # BALT2 starts with a UTF-8 byte-order mark
    header = next((line for line in lines if line.startswith('#Locations:') or line.startswith('"#Locations:')), None)
    if header is None:
        raise ValueError('BALT CSV has no #Locations header line')
    places = [(label.strip(), float(x), float(y)) for label, x, y in LOCATION_RE.findall(header)]
    if not places:
        raise ValueError('BALT #Locations line has no (x, y) coordinates')
    sensors = [p for p in places if 'sensor' in p[0].lower()] or places
    x = sum(p[1] for p in sensors) / len(sensors)
    y = sum(p[2] for p in sensors) / len(sensors)
    table = pd.read_csv(io.StringIO('\n'.join(line for line in lines if not line.startswith(('#', '"#')))))
    times = pd.to_datetime(table.iloc[:, 0], format='%m/%d/%Y %H:%M')
    columns = [c for c in table.columns if c.startswith('SM')]
    return dict(x=x, y=y, places=places, soil_moisture_columns=columns,
                start=times.min().date(), end=times.max().date())


def balt_sites(paths, box):
    """USGS BALT landslide-monitoring sites (one per CSV) inside ``box``."""
    rows = []
    for site, path in paths.items():
        parsed = parse_balt(Path(path).read_text())
        lon, lat = UTM10_TO_WGS84.transform(parsed['x'], parsed['y'])
        if not in_box(lat, lon, box):
            continue
        rows.append(row(sensor='probe', id=f'USGS.{site}', name=f'USGS {site} landslide monitoring site',
                        source='USGS BALT data release', network='USGS Landslide Hazards Program',
                        latitude_deg=lat, longitude_deg=lon, record_start=parsed['start'], record_end=parsed['end'],
                        status='unknown',
                        status_basis=('Data release spans the 2022-12-25 to 2023-01-19 storms (PST); '
                                      'current operation not established from the release'),
                        details='EC-5 VWC (m³/m³): ' + '; '.join(parsed['soil_moisture_columns'])
                                + f'; {BALT_DOI}'))
    return rows


def point_sites(points, source):
    """Convert ``maps.station_catalogs.point`` dicts (with ``activity``) to site rows."""
    mapping = {'active': 'current', 'inactive': 'historical'}
    rows = []
    for p in points:
        activity = p.get('activity', {})
        fields = dict(p.get('rows', []))
        rows.append(row(sensor='probe', id=p['id'], name=p['name'], source=source,
                        network=fields.get('Network', source), latitude_deg=p['latitude'],
                        longitude_deg=p['longitude'], status=mapping.get(activity.get('status'), 'unknown'),
                        status_basis=activity.get('basis'),
                        details='; '.join(f'{k}: {v}' for k, v in p.get('rows', []) if k != 'Network')))
    return rows


def awdb_sites(catalog, box):
    """NRCS AWDB stations with an SMS element inside ``box`` (all AWDB networks)."""
    stations = json.loads(catalog.record('NRCS AWDB station catalog', AWDB))
    triplets = [s['stationTriplet'] for s in stations
                if s.get('latitude') is not None and in_box(s['latitude'], s['longitude'], box)]
    if not triplets:
        return []
    address = url(AWDB, stationTriplets=','.join(triplets), returnStationElements='true')
    items = json.loads(catalog.record('NRCS AWDB sensor inventory', address))
    networks = {s['networkCode'] for s in items}
    points = [p for p in awdb_stations(items, networks, address, catalog.responses[address]['retrieved_at_utc'])
              if p['kind'] == 'soil']
    return point_sites(points, 'NRCS AWDB')


def uscrn_sites(catalog, box):
    """USCRN stations inside ``box``; closed when the catalog gives a closing date."""
    text = catalog.record('NOAA USCRN station catalog', USCRN).decode()
    rows = []
    for r in pd.read_csv(io.StringIO(text), sep='\t', dtype=str).fillna('').to_dict('records'):
        lat, lon = float(r['LATITUDE']), float(r['LONGITUDE'])
        if not in_box(lat, lon, box):
            continue
        closed = bool(r['CLOSING'].strip())
        rows.append(row(sensor='probe', id='USCRN.' + r['WBAN'], name=f"{r['LOCATION']} {r['VECTOR']}",
                        source='NOAA USCRN', network='USCRN', latitude_deg=lat, longitude_deg=lon,
                        record_start=r['COMMISSIONING'][:10] or None, record_end=r['CLOSING'][:10] or None,
                        status='historical' if closed else 'current',
                        status_basis=f"USCRN status {r['STATUS'] or 'not supplied'}; closing {r['CLOSING'][:10] or 'none'}",
                        details='Soil moisture at 5, 10, 20, 50, 100 cm (USCRN standard)'))
    return rows


def ameriflux_sites(catalog, box):
    """AmeriFlux towers listing SWC inside ``box``."""
    html = catalog.record('AmeriFlux sensor variables and tower epochs', AMERIFLUX).decode()
    points = ameriflux_stations(html, catalog.responses[AMERIFLUX]['retrieved_at_utc'])
    return point_sites([p for p in points if in_box(p['latitude'], p['longitude'], box)], 'AmeriFlux')


def usgs_water_data_sites(catalog, box, as_of):
    """USGS monitoring locations with soil-moisture time series inside ``box``."""
    west, south, east, north = box
    rows = {}
    for code, label in USGS_SOIL_MOISTURE_CODES.items():
        catalog.sources.append({'name': f'USGS Water Data time series, parameter {code}', 'url': USGS_TIME_SERIES})
        address = url(USGS_TIME_SERIES, f='json', limit=1000, parameter_code=code,
                      bbox=f'{west:.4f},{south:.4f},{east:.4f},{north:.4f}')
        for feature in paged_features(catalog, address):
            p = feature['properties']
            lon, lat = feature['geometry']['coordinates'][:2]
            end = date.fromisoformat(p['end'][:10]) if p.get('end') else None
            site = rows.setdefault(p['monitoring_location_id'], row(
                sensor='probe', id=p['monitoring_location_id'], name=p['monitoring_location_id'],
                source='USGS Water Data', network='USGS', latitude_deg=lat, longitude_deg=lon,
                record_start=p.get('begin', '')[:10] or None, details=label))
            if end and (site['record_end'] is None or end > site['record_end']):
                site['record_end'] = end
    for site in rows.values():
        site['status'] = status_of(site['record_end'], as_of)
        site['status_basis'] = 'USGS time-series metadata end date'
    return list(rows.values())


# --- GNSS ---------------------------------------------------------------------

def fetch_ngl(cache_dir, opener=None):
    """Verify or download the NGL station holdings list; returns (path, status)."""
    target = Path(cache_dir) / NGL_FILE

    def validate(path):
        if b'StaOrigName' not in Path(path).read_bytes()[:500]:
            raise ValueError(f'{path} is not an NGL DataHoldings list')

    return target, publish_file(target, lambda out: copy_response(NGL_URL, out, opener=opener), validate)


def parse_ngl(text, box):
    """NGL stations inside ``box``: id, WGS84 lat/lon (degrees), first/last daily-solution dates."""
    rows = []
    for line in text.splitlines()[1:]:
        parts = line.split()
        if len(parts) < 9:
            continue
        lat, lon = float(parts[1]), float(parts[2])
        lon = lon - 360 if lon > 180 else lon
        if in_box(lat, lon, box):
            rows.append(dict(id=parts[0], latitude_deg=lat, longitude_deg=lon,
                             start=date.fromisoformat(parts[7]), end=date.fromisoformat(parts[8])))
    return pd.DataFrame(rows, columns=['id', 'latitude_deg', 'longitude_deg', 'start', 'end'])


def parse_earthscope(text, box):
    """EarthScope GAGE sites inside ``box`` (all networks): one row per ID with session span."""
    frame = pd.read_csv(io.StringIO(text))
    frame.columns = [re.sub(r'^#fields=|\[.*$', '', column) for column in frame.columns]
    west, south, east, north = box
    frame = frame[frame['latitude'].between(south, north) & frame['longitude'].between(west, east)]
    rows = []
    for site, group in frame.groupby('ID'):
        networks = sorted({n for value in group['networks'].dropna() for n in value.split(';')})
        rows.append(dict(id=site, name=group['station_name'].iloc[0],
                         latitude_deg=float(group['latitude'].iloc[0]), longitude_deg=float(group['longitude'].iloc[0]),
                         networks=networks,
                         start=pd.to_datetime(group['session_start_time'], utc=True).min().date(),
                         end=pd.to_datetime(group['session_stop_time'], utc=True).max().date()))
    return pd.DataFrame(rows, columns=['id', 'name', 'latitude_deg', 'longitude_deg', 'networks', 'start', 'end'])


def gnss_sites(ncn, earthscope, ngl, as_of):
    """Merge NCN, EarthScope and NGL rows by site ID into GNSS site rows.

    Coordinates prefer NCN, then EarthScope, then NGL. The span is the earliest
    start and latest end over EarthScope sessions and NGL solutions. A site is
    current when NCN lists it "Operational" or its span ends within
    ``CURRENT_DAYS`` of ``as_of``.
    """
    by = {name: {r['id']: r for r in frame.to_dict('records')}
          for name, frame in (('NCN', ncn), ('EarthScope', earthscope), ('NGL', ngl))}
    rows = []
    for site in sorted(set().union(*by.values())):
        n, e, g = (by[name].get(site) for name in ('NCN', 'EarthScope', 'NGL'))
        coords = n or e or g
        starts = [r['start'] for r in (e, g) if r]
        ends = [r['end'] for r in (e, g) if r]
        end = max(ends) if ends else None
        if n and n['ncn_status'] == 'Operational':
            status, basis = 'current', 'NCN status Operational'
        else:
            status = status_of(end, as_of) if ends else ('historical' if n else 'unknown')
            basis = ('; '.join(([f"NCN status {n['ncn_status']}"] if n else [])
                               + ([f'latest EarthScope session or NGL solution {end}'] if end else [])))
        listed = [name for name, r in (('NCN', n), ('EarthScope', e), ('NGL', g)) if r]
        details = [f"EarthScope networks: {'; '.join(e['networks'])}"] if e and e['networks'] else []
        out = row(sensor='gnss', id=site, name=(e or {}).get('name') or site, source=' + '.join(listed),
                  network='; '.join(e['networks']) if e and e['networks'] else ' + '.join(listed),
                  latitude_deg=coords['latitude_deg'], longitude_deg=coords['longitude_deg'],
                  record_start=min(starts) if starts else None, record_end=end,
                  status=status, status_basis=basis, details='; '.join(details) or None,
                  rinex_catalog=' + '.join(name for name, r in (('NCN', n), ('EarthScope', e)) if r) or 'NGL only')
        rows.append(out)
    return rows


def load_gnss(catalog_dir, ngl_path, box, as_of):
    """GNSS site rows inside ``box`` from a cached NCN/EarthScope snapshot and the NGL list."""
    catalog_dir = Path(catalog_dir)
    ncn = catalogs.parse_ncn_coords((catalog_dir / catalogs.NCN_COORDS_FILE).read_text(), state=None)
    ncn = ncn[[in_box(a, o, box) for a, o in zip(ncn['latitude_deg'], ncn['longitude_deg'])]]
    earthscope = parse_earthscope((catalog_dir / catalogs.EARTHSCOPE_CONUS_FILE).read_text(), box)
    ngl = parse_ngl(Path(ngl_path).read_text(), box)
    return gnss_sites(ncn, earthscope, ngl, as_of)


def site_frame(rows):
    """Site rows as a DataFrame with ISO date strings."""
    frame = pd.DataFrame(rows)
    for column in ('record_start', 'record_end'):
        frame[column] = [v.isoformat() if isinstance(v, (date, datetime)) else v for v in frame[column]]
    return frame
