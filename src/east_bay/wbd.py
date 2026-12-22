"""USGS Watershed Boundary Dataset (WBD) 12-digit hydrologic units (HUC-12 subwatersheds) over a box.

Source: The National Map WBD map service, layer 6 "12-digit HU (Subwatershed)"
(``HUC12_QUERY``), queried once per WGS84 box for polygons intersecting it, with fields huc12, name,
areasqkm (km², as published), hutype and loaddate (milliseconds since 1970-01-01 UTC). The response
is GeoJSON in WGS84 (EPSG:4326) and is cached as ``<cache_dir>/wbd_huc12_<west>_<south>_<east>_<north>.geojson`` (box to 0.01°,
rounded outward). An existing file is validated and reused; only a missing one is downloaded. A
response truncated at the service's record limit is rejected rather than cached.
"""

import json
import math
from pathlib import Path
from urllib.parse import urlencode

import geopandas as gpd

from ingest.downloads import copy_response, publish_file

HUC12_QUERY = 'https://hydro.nationalmap.gov/arcgis/rest/services/wbd/MapServer/6/query'
FIELDS = ('huc12', 'name', 'areasqkm', 'hutype', 'loaddate')


def outward_box(box, step=0.01):
    """(west, south, east, north) rounded outward to ``step`` degrees."""
    west, south, east, north = box
    return (math.floor(west / step) * step, math.floor(south / step) * step,
            math.ceil(east / step) * step, math.ceil(north / step) * step)


def query_url(box):
    """WBD HUC-12 query for polygons intersecting a WGS84 box, as GeoJSON."""
    west, south, east, north = box
    return HUC12_QUERY + '?' + urlencode(dict(
        geometry=f'{west:.2f},{south:.2f},{east:.2f},{north:.2f}', geometryType='esriGeometryEnvelope', inSR=4326,
        spatialRel='esriSpatialRelIntersects', outFields=','.join(FIELDS), returnGeometry='true', outSR=4326,
        f='geojson'))


def validate(path):
    """A non-empty GeoJSON FeatureCollection of HUC-12 polygons, not truncated at the record limit."""
    data = json.loads(Path(path).read_text())
    if data.get('type') != 'FeatureCollection' or not data.get('features'):
        raise ValueError(f'{path} is not a non-empty GeoJSON FeatureCollection')
    if data.get('exceededTransferLimit') or data.get('properties', {}).get('exceededTransferLimit'):
        raise ValueError(f'{path} was truncated at the WBD service record limit')
    if any('huc12' not in f.get('properties', {}) for f in data['features']):
        raise ValueError(f'{path} has features without a huc12 field')


def fetch_huc12(cache_dir, box, opener=None):
    """Cached WBD HUC-12 polygons intersecting ``box`` (WGS84); returns (GeoDataFrame in EPSG:4326, status)."""
    box = outward_box(box)
    name = 'wbd_huc12_' + '_'.join(f'{v:.2f}' for v in box) + '.geojson'
    path = Path(cache_dir) / name
    path.parent.mkdir(parents=True, exist_ok=True)
    address = query_url(box)
    status = publish_file(path, lambda out: copy_response(address, out, opener=opener), validate)
    return gpd.read_file(path), status
