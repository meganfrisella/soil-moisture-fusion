"""Distance from basin polygons to the nearest point sensor.

Basins are EPSG:5070 (CONUS Albers, metres) polygons; sensors are WGS84
(EPSG:4326) longitude/latitude. The nearest sensor is selected by planar
distance in EPSG:5070, then the closest pair of points (basin boundary,
sensor) is measured as a GRS80 geodesic in kilometres. A sensor inside the
basin gives 0 km. Albers scale error within CONUS (≲1%) can only reorder
near-ties, so the reported distance is the geodesic length of the planar-
nearest pair, not a separately minimised geodesic distance.
"""

import numpy as np
from pyproj import Geod, Transformer
import shapely

BASIN_CRS = 'EPSG:5070'
GEOD = Geod(ellps='GRS80')


def nearest_sensor_km(basins, lons, lats):
    """Return (geodesic km to the nearest sensor, index of that sensor) per basin."""
    if len(lons) == 0:
        raise ValueError('No sensors supplied')
    to_albers = Transformer.from_crs('EPSG:4326', BASIN_CRS, always_xy=True)
    x, y = to_albers.transform(np.asarray(lons, float), np.asarray(lats, float))
    points = shapely.points(x, y)
    tree = shapely.STRtree(points)
    basins = np.asarray(basins, dtype=object)
    basin_index, sensor_index = tree.query_nearest(basins, all_matches=False)
    order = np.argsort(basin_index)
    if not np.array_equal(basin_index[order], np.arange(len(basins))):
        raise ValueError('Nearest-sensor query did not return one match per basin')
    sensor_index = sensor_index[order]
    lines = shapely.shortest_line(basins, points[sensor_index])
    ends = shapely.get_coordinates(lines).reshape(-1, 2, 2)
    to_wgs84 = Transformer.from_crs(BASIN_CRS, 'EPSG:4326', always_xy=True)
    lon0, lat0 = to_wgs84.transform(ends[:, 0, 0], ends[:, 0, 1])
    lon1, lat1 = to_wgs84.transform(ends[:, 1, 0], ends[:, 1, 1])
    _, _, metres = GEOD.inv(lon0, lat0, lon1, lat1)
    inside = shapely.intersects(basins, points[sensor_index])
    return np.where(inside, 0.0, metres / 1000.0), sensor_index
