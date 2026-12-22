"""NOAA CORS Network (NCN) and NOTA GNSS site catalogs: caching, parsing and operating-site selection.

Sources (public, no account or token):

* NCN ITRF2020 geodetic coordinate list (NOAA NODD, ``noaa-cors-pds``): one row
  per site with the antenna reference point on the GRS80 ellipsoid at epoch
  2020.0, a USPS state code and a site status ("Operational",
  "Decommissioned", "Non-Operational", "Suspended"). Its first line is the
  publication date, used as the catalog snapshot date.
* EarthScope GAGE site-metadata web service: one row per site session and
  equipment period, with 4-decimal latitude/longitude (frame unstated),
  ``session_stop_time`` (UTC) and a semicolon-separated ``networks`` list;
  NOTA sites carry "NOTA Core" or "NOTA Affiliated".
* NCN IGS-format site logs (``noaa-cors-pds/station_log``): receiver
  installation and removal dates (UTC) per site.
* Census 2023 cartographic state boundaries 1:500k (NAD83 geographic), for
  the CONUS and single-state polygons.

Both GNSS catalogs are used as WGS84 degrees; frame differences are well below
a metre. Catalog status and session dates are metadata, not proof of data
files on any given day.
"""

from datetime import date, datetime, timedelta
import io
from pathlib import Path
import re

import pandas as pd
from pyproj import Transformer
import shapefile
from shapely import contains_xy
from shapely.geometry import shape
from shapely.ops import transform, unary_union

from ingest.downloads import copy_response, publish_file

NCN_COORDS_URL = 'https://noaa-cors-pds.s3.amazonaws.com/coord/coord_20/itrf2020_geo.comp.txt'
EARTHSCOPE_CONUS_URL = ('https://web-services.unavco.org/gps/metadata/sites/v1'
                        '?minlatitude=24.0&maxlatitude=49.6&minlongitude=-125.0&maxlongitude=-66.5')
STATE_BOUNDARY_URL = 'https://www2.census.gov/geo/tiger/GENZ2023/shp/cb_2023_us_state_500k.zip'
NCN_SITE_LOG_URL = 'https://noaa-cors-pds.s3.amazonaws.com/station_log/{site}.log.txt'
NCN_COORDS_FILE = 'ncn_itrf2020_geo.comp.txt'
EARTHSCOPE_CONUS_FILE = 'earthscope_sites_conus_box.csv'
STATE_BOUNDARY_FILE = 'cb_2023_us_state_500k.zip'
NCN_SITE_LOG_DIR = 'ncn_site_logs'
NOTA_CLASSES = ('NOTA Core', 'NOTA Affiliated')
NON_CONUS = {'AK', 'HI', 'PR', 'GU', 'VI', 'MP', 'AS'}
CONUS_BUFFER_M = 2_000
ACTIVE_DAYS = 365
WINDOW_START = date(2026, 6, 17)   # UTC; start of the Washington GNSS-IR window (NISAR science operations)
RECEIVER_SECTION_RE = re.compile(r'^3\.\d+\s+Receiver Type', re.M)
ISO_DATE_RE = re.compile(r'\d{4}-\d{2}-\d{2}')
NCN_COORD_RE = re.compile(
    r'^(?P<site>[A-Z0-9]{4})\s+(?P<epoch>\d{4}\.\d{2})\s+'
    r'(?P<lat_d>\d+)\s+(?P<lat_m>\d+)\s+(?P<lat_s>[\d.]+)\s+(?P<lat_h>[NS])\s+'
    r'(?P<lon_d>\d+)\s+(?P<lon_m>\d+)\s+(?P<lon_s>[\d.]+)\s+(?P<lon_h>[EW])\s+'
    r'(?P<height>-?[\d.]+)\s+\S+\s+\S+\s+\S+\s+'
    r'(?P<country>[A-Z]{2})\s+(?P<state>[A-Z]{2})\s+(?P<status>\S+)\s*$'
)


def _check_marker(marker):
    """Validator rejecting files that lack the catalog's format marker."""
    def validate(path):
        if marker not in Path(path).read_bytes():
            raise ValueError(f'{path} does not contain {marker!r}')
    return validate


def fetch_file(url, path, marker, opener=None):
    """Verify ``path`` holds ``marker`` or download ``url`` to it atomically; returns ``path``."""
    publish_file(path, lambda out: copy_response(url, out, opener=opener), _check_marker(marker))
    return Path(path)


def fetch_site_log(site, catalog_dir, opener=None):
    """Text of one NCN site log, verified or downloaded into ``<catalog_dir>/ncn_site_logs/``."""
    site = site.lower()
    path = Path(catalog_dir) / NCN_SITE_LOG_DIR / f'{site}.log.txt'
    return fetch_file(NCN_SITE_LOG_URL.format(site=site), path, b'Site Information Form', opener).read_text(
        errors='replace')


def receiver_dates(site_log):
    """(Date Installed, Date Removed) of each receiver section of an NCN site log, in log order (UTC dates).

    Each section runs to the end of the log, so only its first date lines are read; a date that is
    missing or not ISO (an open removal reads "(CCYY-MM-DDThh:mmZ)") is None.
    """
    out = []
    for block in RECEIVER_SECTION_RE.split(site_log)[1:]:
        found = (re.search(rf'Date {label}\s*:\s*(\S+)', block) for label in ('Installed', 'Removed'))
        out.append(tuple(date.fromisoformat(m[1][:10]) if m and ISO_DATE_RE.match(m[1]) else None for m in found))
    return out


def fetch(catalog_dir, opener=None):
    """Verify or download the CONUS catalogs; returns {file name: status}.

    The NCN and EarthScope files go in ``catalog_dir`` (one directory per
    snapshot); the Census boundary zip is shared by all snapshots and lives in
    its parent directory.
    """
    catalog_dir = Path(catalog_dir)
    targets = [(catalog_dir / NCN_COORDS_FILE, NCN_COORDS_URL, b'ITRF2020'),
               (catalog_dir / EARTHSCOPE_CONUS_FILE, EARTHSCOPE_CONUS_URL, b'#fields=ID'),
               (catalog_dir.parent / STATE_BOUNDARY_FILE, STATE_BOUNDARY_URL, b'PK\x03\x04')]
    return {path.name: publish_file(path, lambda out, url=url: copy_response(url, out, opener=opener),
                                    _check_marker(marker))
            for path, url, marker in targets}


def ncn_publication_date(text):
    """Publication date on the first non-blank line of the NCN coordinate list (e.g. "November 12, 2026")."""
    first = next(line for line in text.splitlines() if line.strip())
    return datetime.strptime(first.strip(), '%B %d, %Y').date()


def parse_ncn_coords(text, state='WA'):
    """Parse NCN ITRF2020 geodetic coordinates, keeping US sites in ``state`` (all US sites if None).

    Coordinates are the antenna reference point on the GRS80 ellipsoid at epoch
    2020.0; longitudes are returned east-positive in decimal degrees.
    """
    rows = []
    for line in text.splitlines():
        match = NCN_COORD_RE.match(line)
        if not match or match['country'] != 'US' or (state is not None and match['state'] != state):
            continue
        lat = int(match['lat_d']) + int(match['lat_m']) / 60 + float(match['lat_s']) / 3600
        lon = int(match['lon_d']) + int(match['lon_m']) / 60 + float(match['lon_s']) / 3600
        rows.append({
            'id': match['site'],
            'latitude_deg': round(lat if match['lat_h'] == 'N' else -lat, 7),
            'longitude_deg': round(lon if match['lon_h'] == 'E' else -lon, 7),
            'ellipsoidal_height_m': float(match['height']),
            'ncn_status': match['status'],
        })
    return pd.DataFrame(rows, columns=['id', 'latitude_deg', 'longitude_deg', 'ellipsoidal_height_m', 'ncn_status'])


def read_earthscope(text):
    """EarthScope GAGE site-metadata CSV as a frame, one row per session and equipment period."""
    frame = pd.read_csv(io.StringIO(text))
    frame.columns = [re.sub(r'^#fields=|\[.*$', '', column) for column in frame.columns]
    return frame


def earthscope_sites(frame):
    """One row per site of a ``read_earthscope`` frame: name, WGS84 lat/lon (degrees), sorted network
    names, and the session span: earliest start and latest stop (UTC dates; None when unparseable)."""
    start = pd.to_datetime(frame['session_start_time'], utc=True, errors='coerce')
    stop = pd.to_datetime(frame['session_stop_time'], utc=True, errors='coerce')
    frame = frame.assign(_start=start, _stop=stop)
    rows = []
    for site, group in frame.groupby('ID'):
        first, last = group['_start'].min(), group['_stop'].max()
        rows.append(dict(id=site, name=group['station_name'].iloc[0],
                         latitude_deg=float(group['latitude'].iloc[0]),
                         longitude_deg=float(group['longitude'].iloc[0]),
                         networks=sorted({n for value in group['networks'].dropna() for n in value.split(';')}),
                         start=None if pd.isna(first) else first.date(),
                         end=None if pd.isna(last) else last.date()))
    return pd.DataFrame(rows, columns=['id', 'name', 'latitude_deg', 'longitude_deg', 'networks', 'start', 'end'])


def parse_earthscope_sites(text, polygon, state='Washington'):
    """Collapse EarthScope GAGE site-metadata rows to one row per NOTA site in ``state``.

    Rows with a blank ``state_prov`` are kept when their lon/lat falls inside ``polygon``;
    with ``state=None`` every row inside ``polygon`` is kept regardless of its label.
    """
    frame = read_earthscope(text)
    inside = contains_xy(polygon, frame['longitude'], frame['latitude'])
    if state is None:
        frame = frame[inside]
    else:
        frame = frame[frame['state_prov'].eq(state) | (frame['state_prov'].isna() & inside)]
    rows = []
    for site in earthscope_sites(frame).itertuples(index=False):
        nota = [n for n in NOTA_CLASSES if n in site.networks]
        if nota:
            rows.append(dict(id=site.id, name=site.name, latitude_deg=site.latitude_deg,
                             longitude_deg=site.longitude_deg, nota_class=nota[0],
                             earthscope_networks=site.networks, session_stop=site.end))
    return pd.DataFrame(rows)


def state_shapes(boundary_zip):
    """Census state polygons (NAD83 geographic, used as WGS84 degrees) keyed by USPS code."""
    reader = shapefile.Reader(str(boundary_zip))
    field = [f[0] for f in reader.fields[1:]].index('STUSPS')
    return {r.record[field]: shape(r.shape.__geo_interface__) for r in reader.iterShapeRecords()}


def state_polygon(boundary_zip, state):
    """One state's polygon (USPS code, e.g. 'WA') from the Census state boundary zip."""
    return state_shapes(boundary_zip)[state]


def conus_polygon(boundary_zip, buffer_m=CONUS_BUFFER_M):
    """CONUS polygon (WGS84 degrees) from Census state shapes, buffered ``buffer_m`` in EPSG:5070."""
    union = unary_union([geometry for code, geometry in state_shapes(boundary_zip).items()
                         if code not in NON_CONUS])
    to_albers = Transformer.from_crs(4326, 5070, always_xy=True).transform
    to_geo = Transformer.from_crs(5070, 4326, always_xy=True).transform
    return transform(to_geo, transform(to_albers, union).buffer(buffer_m))


def operating_sites(ncn, nota, as_of, days=ACTIVE_DAYS, since=None):
    """Merge NCN and NOTA rows into operating sites, one dict per four-character ID.

    A site operates under NCN when its status is "Operational", and under NOTA
    when its last EarthScope session stops within ``days`` of ``as_of``, or on or
    after ``since`` when given (UTC dates). ``networks`` lists only the networks
    under which it operates.
    Coordinates prefer NCN (7 decimals) over EarthScope (4 decimals).
    """
    since = since or as_of - timedelta(days=days)
    nota_by_id = {row.id: row for row in nota.itertuples(index=False)}
    ncn_by_id = {row.id: row for row in ncn.itertuples(index=False)}
    sites = []
    for site_id in sorted(set(ncn_by_id) | set(nota_by_id)):
        n, e = ncn_by_id.get(site_id), nota_by_id.get(site_id)
        networks = [name for name, on in (('NCN', n is not None and n.ncn_status == 'Operational'),
                                          ('NOTA', e is not None and e.session_stop >= since)) if on]
        if not networks:
            continue
        coords = n if n is not None else e
        sites.append(dict(id=site_id, name=e.name if e is not None else None, networks=networks,
                          lat=coords.latitude_deg, lon=coords.longitude_deg,
                          ncn_status=n.ncn_status if n is not None else None,
                          nota_class=e.nota_class if e is not None else None,
                          nota_last_session=e.session_stop.isoformat() if e is not None else None))
    return sites


def load_conus_operating(catalog_dir, days=ACTIVE_DAYS, since=None):
    """Operating CONUS NCN/NOTA sites from cached catalogs; returns (sites, snapshot date)."""
    catalog_dir = Path(catalog_dir)
    text = (catalog_dir / NCN_COORDS_FILE).read_text()
    as_of = ncn_publication_date(text)
    polygon = conus_polygon(catalog_dir.parent / STATE_BOUNDARY_FILE)
    ncn = parse_ncn_coords(text, state=None)
    ncn = ncn[contains_xy(polygon, ncn['longitude_deg'], ncn['latitude_deg'])]
    nota = parse_earthscope_sites((catalog_dir / EARTHSCOPE_CONUS_FILE).read_text(), polygon, state=None)
    return operating_sites(ncn, nota, as_of, days, since), as_of
