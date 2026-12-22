"""GHCN-Daily rain gauge inventory for the conterminous US.

Source: NOAA NCEI Global Historical Climatology Network – Daily station list
and element inventory (public, no account). ``ghcnd-stations.txt`` gives each
station's WGS84 latitude/longitude (decimal degrees), elevation (m), US state
code and name; ``ghcnd-inventory.txt`` gives, per station and element, the
first and last calendar year with data. No observations are read.

A station is a rain gauge *reporting in* a year when its ``PRCP`` (daily
precipitation) inventory has first year ≤ year ≤ last year. This is
year-level metadata: it does not show which days reported, and gaps inside
the span are not visible. CONUS selection uses the station list's state code
(48 states and DC). The network comes from the third character of the
station ID.

Daily values (``fetch_daily``, ``read_daily_precipitation``): the station's NCEI access CSV
(``DAILY_URL``), cached as ``<cache_dir>/<station>.csv``; a cached file is verified and reused, so
delete it to pick up later days. ``PRCP`` is the precipitation (mm; the file stores tenths of mm)
in the 24 hours ending at the station's observation time on ``DATE`` (local time; CoCoRaHS gauges
read about 07:00). ``MDPR`` is a multiday total (mm) over the ``DAPR`` days ending on ``DATE``,
reported instead of PRCP after days without a reading.

These gauges stand in for the gauges behind NOAA CPC's gauge-based daily
precipitation analysis, which publishes gauge counts per 0.25° cell but no
station list; the two sets overlap but are not the same.
"""

from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from urllib.request import build_opener

import pandas as pd

from ingest.downloads import copy_response, publish_file

BASE_URL = 'https://www.ncei.noaa.gov/pub/data/ghcn/daily/'
DAILY_URL = 'https://www.ncei.noaa.gov/data/global-historical-climatology-network-daily/access/{station}.csv'
STATIONS_FILE = 'ghcnd-stations.txt'
INVENTORY_FILE = 'ghcnd-inventory.txt'
USER_AGENT = 'soil-moisture-fusion/0.1 (research workflow)'
ELEMENT = 'PRCP'
# GHCN-Daily network codes (third character of the station ID) seen in the US.
NETWORKS = {'1': 'CoCoRaHS', 'C': 'COOP', 'W': 'WBAN', 'S': 'SNOTEL', 'R': 'RAWS',
            'N': 'NM&HS', 'M': 'WMO', 'E': 'ECA&D', 'P': 'Pre-COOP', '0': 'Unspecified'}
NON_CONUS_STATES = frozenset({'AK', 'HI', 'PR', 'VI', 'GU', 'AS', 'MP', 'UM', 'PI', 'MH', 'FM', 'PW'})
VALIDATE_LINES = 200


@dataclass(frozen=True)
class Gauge:
    """One GHCN-Daily station with a precipitation record (years are calendar years)."""
    station_id: str
    name: str
    state: str
    lat: float
    lon: float
    network: str
    first_year: int
    last_year: int


def parse_station(line):
    """(id, lat, lon, state, name) from one fixed-width ``ghcnd-stations.txt`` line."""
    return line[:11], float(line[12:20]), float(line[21:30]), line[38:40].strip(), line[41:71].strip()


def parse_inventory(line):
    """(id, element, first year, last year) from one ``ghcnd-inventory.txt`` line."""
    return line[:11], line[31:35], int(line[36:40]), int(line[41:45])


def _validator(parse):
    """Reject a cached or downloaded file whose leading lines do not parse."""
    def validate(path):
        with open(path) as handle:
            lines = [line for _, line in zip(range(VALIDATE_LINES), handle)]
        if not lines:
            raise ValueError(f'{path}: empty GHCN-Daily file')
        try:
            for line in lines:
                parse(line)
        except (ValueError, IndexError) as error:
            raise ValueError(f'{path}: not a GHCN-Daily fixed-width file') from error
    return validate


def fetch(cache_dir, opener=None):
    """Reuse verified cached files or download them; return {file name: status}."""
    if opener is None:
        opener = build_opener()
        opener.addheaders = [('User-Agent', USER_AGENT)]
    return {name: publish_file(Path(cache_dir) / name,
                               lambda dest, name=name: copy_response(BASE_URL + name, dest, opener=opener),
                               _validator(parse))
            for name, parse in ((STATIONS_FILE, parse_station), (INVENTORY_FILE, parse_inventory))}


def _validate_daily(path):
    """Reject a cached or downloaded daily file without the GHCN access CSV header."""
    with open(path) as handle:
        header = handle.readline()
    if not header.startswith('"STATION","DATE"') or '"PRCP"' not in header:
        raise ValueError(f'{path}: not a GHCN-Daily access CSV with PRCP')


def fetch_daily(cache_dir, station, opener=None):
    """Verified local path of a station's daily access CSV (downloaded only when missing) and its status."""
    if opener is None:
        opener = build_opener()
        opener.addheaders = [('User-Agent', USER_AGENT)]
    path = Path(cache_dir) / f'{station}.csv'
    status = publish_file(path, lambda dest: copy_response(DAILY_URL.format(station=station), dest, opener=opener),
                          _validate_daily)
    return path, status


def read_daily_precipitation(path):
    """Daily rows: date (observation day), prcp_mm, mdpr_mm (multiday total) and dapr_days; tenths of mm → mm."""
    frame = pd.read_csv(path, low_memory=False, parse_dates=['DATE'])
    out = pd.DataFrame({'date': frame['DATE'].dt.date})
    for column, name in (('PRCP', 'prcp_mm'), ('MDPR', 'mdpr_mm')):
        out[name] = frame[column] / 10 if column in frame else float('nan')
    out['dapr_days'] = frame['DAPR'] if 'DAPR' in frame else float('nan')
    return out


def retrieved_date(cache_dir):
    """UTC calendar date the cached inventory was written (the files carry no date)."""
    modified = (Path(cache_dir) / INVENTORY_FILE).stat().st_mtime
    return datetime.fromtimestamp(modified, timezone.utc).date()


def conus_rain_gauges(cache_dir, year):
    """US stations in the 48 states and DC whose PRCP inventory spans ``year``."""
    spans = {}
    with open(Path(cache_dir) / INVENTORY_FILE) as handle:
        for line in handle:
            if line.startswith('US') and line[31:35] == ELEMENT:
                station_id, _, first, last = parse_inventory(line)
                if first <= year <= last:
                    spans[station_id] = (first, last)
    gauges = []
    with open(Path(cache_dir) / STATIONS_FILE) as handle:
        for line in handle:
            if line[:11] not in spans:
                continue
            station_id, lat, lon, state, name = parse_station(line)
            if not state or state in NON_CONUS_STATES:
                continue
            gauges.append(Gauge(station_id=station_id, name=name, state=state, lat=lat, lon=lon,
                                network=NETWORKS.get(station_id[2], station_id[2]),
                                first_year=spans[station_id][0], last_year=spans[station_id][1]))
    return gauges
