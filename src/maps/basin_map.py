"""CONUS gaged-basin attribute map with soil moisture sensors, rain gauges and the SMAP 9 km grid.

Run through scripts/build_conus_basin_map.py. Basin polygons arrive in
EPSG:5070 metres and are simplified there with a tolerance that scales with
basin size (``SIMPLIFY_FRACTION`` × √area, clamped to ``SIMPLIFY_RANGE_M``),
then written as WGS84 longitude/latitude in 1e-4° (~11 m) delta-encoded
integers. The SMAP grid is EASE-Grid 2.0 Global 9 km (EPSG:6933); its edges
are meridians and parallels, so only edge longitudes and latitudes are stored.
Rain gauges are written as column arrays (WGS84 degrees rounded to 1e-4°).
Simplified outlines are display geometry only; analyses use the originals.
"""

from pathlib import Path

import numpy as np
from pyproj import Transformer
import shapely

from maps.common import render_template
from smap.ease2 import box_cells, cell_edges_wgs84

SIMPLIFY_FRACTION = 0.015
SIMPLIFY_RANGE_M = (20.0, 2000.0)
COORD_SCALE = 1e4
# Covers the CONUS box with a margin so grid lines reach the map edges.
SMAP_GRID_BOX = (23.0, -126.0, 50.5, -65.5)
SMAP_GRID_MIN_ZOOM = 7
# Drainage-area filter (key, label): basins of at most SMALL_BASIN_MAX_KM2, then larger ones.
SMALL_BASIN_MAX_KM2 = 100.0
SIZE_CLASSES = (('le100', '≤ 100 km²'), ('gt100', '> 100 km²'))
SEQUENTIAL = ['#cde2fb', '#9ec5f4', '#6da7ec', '#3987e5', '#256abf', '#184f95', '#0d366b']
ATTRIBUTES = [
    dict(key='aridity', label='Aridity (PET / P)', unit='', digits=2,
         breaks=[0.25, 0.5, 0.75, 1.0, 1.5, 2.0],
         note='Hamon PET (1961–1990) ÷ PRISM precipitation (1971–2000). Above 1 is water-limited.'),
    dict(key='forest_frac', label='Forest fraction', unit='', digits=2,
         breaks=[0.1, 0.25, 0.4, 0.55, 0.7, 0.85],
         note='NLCD 2006 deciduous + evergreen + mixed forest share of basin area.'),
    dict(key='snow_frac', label='Snow fraction of precipitation', unit='', digits=2,
         breaks=[0.05, 0.1, 0.2, 0.3, 0.4, 0.5],
         note='Mean 1901–2000 snow share of total precipitation (McCabe and Wolock, 2009).'),
]
BASEMAP_URL = ('https://services.arcgisonline.com/ArcGIS/rest/services/Canvas/'
               'World_Light_Gray_Base/MapServer/tile/{z}/{y}/{x}')
BASEMAP_ATTRIBUTION = 'Tiles © Esri — Esri, HERE, Garmin, FAO, NOAA, USGS, © OpenStreetMap contributors'
MAP_HTML = (Path(__file__).resolve().parent / 'basin_map.html').read_text()


def encode_ring(lon, lat):
    """Delta-encoded [lon, lat, ...] integers in units of 1/COORD_SCALE degrees."""
    q = np.round(np.column_stack([lon, lat]) * COORD_SCALE).astype(np.int64)
    return np.diff(q, axis=0, prepend=0).ravel().tolist()


def encode_polygons(geometries):
    """Simplify EPSG:5070 polygons and encode their rings for the browser."""
    geometries = np.asarray(geometries, dtype=object)
    tolerance = np.clip(SIMPLIFY_FRACTION * np.sqrt(shapely.area(geometries)), *SIMPLIFY_RANGE_M)
    simplified = shapely.simplify(geometries, tolerance, preserve_topology=True)
    to_wgs84 = Transformer.from_crs('EPSG:5070', 'EPSG:4326', always_xy=True)
    encoded = []
    for geometry in simplified:
        polygons = getattr(geometry, 'geoms', [geometry])
        rings = []
        for polygon in polygons:
            if polygon.geom_type != 'Polygon' or polygon.is_empty:
                continue
            for ring in (polygon.exterior, *polygon.interiors):
                xy = np.asarray(ring.coords)
                rings.append(encode_ring(*to_wgs84.transform(xy[:, 0], xy[:, 1])))
        if not rings:
            raise ValueError('Basin has no polygon rings after simplification')
        encoded.append(rings)
    return encoded


def station_record(station):
    """Browser fields for one ISMN station (dates are UTC calendar days)."""
    return dict(network=station.network, id=station.station_id, name=station.name,
                lat=round(station.lat, 5), lon=round(station.lon, 5),
                start=station.sm_start.isoformat(), end=station.sm_end.isoformat(),
                depths=[f'{a:g}–{b:g} m' if a != b else f'{a:g} m' for a, b in station.depths_m])


def smap_grid():
    """Edge longitudes/latitudes of every 9 km cell overlapping the CONUS margin box."""
    rows, columns = box_cells(*SMAP_GRID_BOX)
    lon, lat = cell_edges_wgs84(rows, columns)
    return dict(lon_edges=np.round(lon, 5).tolist(), lat_edges=np.round(lat, 5).tolist(),
                min_zoom=SMAP_GRID_MIN_ZOOM)


def gnss_record(site):
    """Browser fields for one operating NCN/NOTA site (WGS84 degrees, UTC dates)."""
    return dict(site, lat=round(site['lat'], 5), lon=round(site['lon'], 5))


def gauge_columns(gauges):
    """Column arrays for GHCN-Daily rain gauges; ``net`` indexes ``networks`` (record years are calendar years)."""
    networks = sorted({g.network for g in gauges})
    index = {name: i for i, name in enumerate(networks)}
    return dict(networks=networks, net=[index[g.network] for g in gauges],
                id=[g.station_id for g in gauges], name=[g.name for g in gauges],
                lat=[round(g.lat, 4) for g in gauges], lon=[round(g.lon, 4) for g in gauges],
                first=[g.first_year for g in gauges], last=[g.last_year for g in gauges])


def manifest(basins, probes, gnss, gauges, sources):
    """Assemble the embedded map data; basins are ordered largest first so small ones draw on top."""
    basins = sorted(basins, key=lambda b: -b.drain_km2)
    rings = encode_polygons([b.geometry for b in basins])
    records = [dict(id=b.gage_id, name=b.name, state=b.state, area=round(b.drain_km2, 2),
                    size='le100' if b.drain_km2 <= SMALL_BASIN_MAX_KM2 else 'gt100',
                    ref=b.reference, active_2009=b.active_2009,
                    aridity=round(b.aridity, 3), forest_frac=round(b.forest_frac, 3),
                    snow_frac=round(b.snow_frac, 3), rings=r)
               for b, r in zip(basins, rings)]
    return dict(
        title='CONUS gaged basins · soil moisture sensors · rain gauges · SMAP 9 km grid',
        basins=records, attributes=[dict(a, colors=SEQUENTIAL) for a in ATTRIBUTES],
        size_classes=[dict(key=k, label=label) for k, label in SIZE_CLASSES],
        probes=[station_record(s) for s in probes], gnss=[gnss_record(s) for s in gnss],
        gauges=gauge_columns(gauges),
        smap=smap_grid(), sources=sources,
        basemap=dict(url=BASEMAP_URL, attribution=BASEMAP_ATTRIBUTION))


def render(data):
    """Embed the manifest in the Leaflet template."""
    return render_template(MAP_HTML, data)
