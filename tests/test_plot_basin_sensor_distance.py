"""Basin-to-sensor distance: inside sensors, geodesic edge distance and nearest selection."""

from pathlib import Path
import sys
import unittest

import numpy as np
from pyproj import Transformer
from shapely.geometry import box

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / 'src'), str(ROOT / 'scripts')]
from plot_basin_sensor_distance import nearest_sensor_km

TO_WGS84 = Transformer.from_crs('EPSG:5070', 'EPSG:4326', always_xy=True)


def lonlat(x, y):
    """EPSG:5070 metres to WGS84 degrees."""
    return TO_WGS84.transform(np.asarray(x, float), np.asarray(y, float))


class NearestSensorTests(unittest.TestCase):
    BASIN = box(0, 1_500_000, 10_000, 1_510_000)  # 10 km square in central CONUS

    def test_sensor_inside_basin_is_zero(self):
        """A sensor within the polygon gives exactly 0 km."""
        lon, lat = lonlat([5_000], [1_505_000])
        distance, index = nearest_sensor_km([self.BASIN], lon, lat)
        self.assertEqual(distance[0], 0.0)
        self.assertEqual(index[0], 0)

    def test_outside_distance_is_geodesic_to_boundary(self):
        """A sensor 5 km east of the edge is ~5 km away (Albers scale error < 1%)."""
        lon, lat = lonlat([15_000], [1_505_000])
        distance, _ = nearest_sensor_km([self.BASIN], lon, lat)
        self.assertAlmostEqual(distance[0], 5.0, delta=0.05)

    def test_nearest_of_several_sensors_per_basin(self):
        """Each basin reports its own nearest sensor index, in input order."""
        far = box(100_000, 1_500_000, 110_000, 1_510_000)
        lon, lat = lonlat([40_000, 12_000, 130_000], [1_505_000] * 3)
        distance, index = nearest_sensor_km([self.BASIN, far], lon, lat)
        self.assertEqual(index.tolist(), [1, 2])
        self.assertAlmostEqual(distance[0], 2.0, delta=0.05)
        self.assertAlmostEqual(distance[1], 20.0, delta=0.2)

    def test_no_sensors_is_an_error(self):
        """An empty sensor list cannot define a nearest distance."""
        with self.assertRaises(ValueError):
            nearest_sensor_km([self.BASIN], [], [])


if __name__ == '__main__':
    unittest.main()
