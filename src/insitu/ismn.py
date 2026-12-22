"""ISMN soil moisture station inventory for the conterminous US.

Source: the public station-detail file behind the International Soil Moisture
Network data viewer (https://ismn.earth/en/dataviewer/). It lists every
station's WGS84 location (EPSG:4326 degrees) and, per soil moisture series,
the sensor depth (m below surface) and start/end dates (UTC calendar dates).
No observations are read; downloading ISMN data itself requires an account.

Station kinds, assigned per network:
  - ``probe``: point probes (SCAN, SNOTEL, USCRN, SoilSCAPE, ...).
  - ``gnss_ir``: PBO_H2O GNSS interferometric reflectometry sites (~1000 m²
    footprint, record 2007–2017).
  - ``cosmic_ray``: COSMOS cosmic-ray neutron probes (~hectometre footprint).

A station is *active* when its latest soil moisture series ends within
``ACTIVE_DAYS`` of the inventory snapshot date (the file's ``created_at``).
CONUS selection is a WGS84 box restricted to networks ISMN lists as USA, so
Alaska, Hawaii, Puerto Rico and Canadian networks are excluded; a second box
removes the Bahamas (PBO_H2O San Salvador), east of every Florida coast point.
"""

from dataclasses import dataclass
from datetime import date, timedelta
import json
from pathlib import Path
from urllib.request import build_opener

from ingest.downloads import copy_response, publish_file

STATIONS_URL = 'https://ismn.earth/static/dataviewer/network_station_details.json'
STATIONS_FILE = 'network_station_details.json'
GNSS_IR_NETWORKS = frozenset({'PBO_H2O'})
COSMIC_RAY_NETWORKS = frozenset({'COSMOS'})
ACTIVE_DAYS = 365
# ISMN rejects urllib's default User-Agent; a generic client name is sent instead.
USER_AGENT = 'soil-moisture-fusion/0.1 (research workflow)'
# South, west, north, east in WGS84 degrees.
CONUS_BOX = (-125.0, 24.0, -66.5, 49.5)          # (west, south, east, north), WGS84 degrees
EXCLUDED_BOXES = ((-79.9, 20.0, -70.0, 27.5),)  # Bahamas


@dataclass(frozen=True)
class Station:
    """One ISMN station with at least one soil moisture series."""
    network: str
    station_id: int
    name: str
    lat: float
    lon: float
    kind: str
    sm_start: date
    sm_end: date
    depths_m: tuple

    def active(self, as_of, days=ACTIVE_DAYS):
        """Soil moisture series ends on or after as_of minus ``days``."""
        return self.sm_end >= as_of - timedelta(days=days)


def validate_inventory(path):
    """Reject a cached or downloaded file that is not a station inventory."""
    with open(path) as handle:
        inventory = json.load(handle)
    if not inventory.get('Networks') or 'created_at' not in inventory:
        raise ValueError(f'{path}: not an ISMN station inventory')
    return inventory


def fetch(cache_dir, opener=None):
    """Reuse a verified cached inventory or download it; return (inventory, status)."""
    target = Path(cache_dir) / STATIONS_FILE
    if opener is None:
        opener = build_opener()
        opener.addheaders = [('User-Agent', USER_AGENT)]
    status = publish_file(target, lambda dest: copy_response(STATIONS_URL, dest, opener=opener),
                          validate_inventory)
    return validate_inventory(target), status


def snapshot_date(inventory):
    """UTC calendar date on which ISMN generated the inventory."""
    return date.fromisoformat(inventory['created_at'][:10])


def kind_of(network):
    """Sensor kind from the ISMN network identifier."""
    if network in GNSS_IR_NETWORKS:
        return 'gnss_ir'
    return 'cosmic_ray' if network in COSMIC_RAY_NETWORKS else 'probe'


def in_box(lat, lon, box=CONUS_BOX):
    """Inclusive WGS84 test against (west, south, east, north), degrees."""
    west, south, east, north = box
    return south <= lat <= north and west <= lon <= east


def conus_stations(inventory):
    """Soil moisture stations of US networks inside the CONUS box.

    Stations without a soil moisture series (no ``Timeseries`` entry) are dropped.
    """
    stations = []
    for network in inventory['Networks']:
        if network.get('network_country') != 'USA':
            continue
        for item in network['Stations']:
            series = item.get('Timeseries') or []
            lat, lon = item['lat'], item['lng']
            if (not series or not in_box(lat, lon)
                    or any(in_box(lat, lon, box) for box in EXCLUDED_BOXES)):
                continue
            depths = sorted({(s['depth_from'], s['depth_to']) for s in series})
            stations.append(Station(
                network=network['networkID'], station_id=item['stationID'],
                name=item['station_name'], lat=lat, lon=lon,
                kind=kind_of(network['networkID']),
                sm_start=min(date.fromisoformat(s['start_date']) for s in series),
                sm_end=max(date.fromisoformat(s['end_date']) for s in series),
                depths_m=tuple(depths)))
    return stations


def active_probes(stations, as_of):
    """Point-probe stations whose soil moisture record is current at ``as_of``."""
    return [s for s in stations if s.kind == 'probe' and s.active(as_of)]
