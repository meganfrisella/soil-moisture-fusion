"""Basin map encoding, draw order, size classes, rain gauge columns and SMAP grid edges."""

from datetime import date
from pathlib import Path
import sys
import tempfile
import unittest

import numpy as np
from pyproj import Transformer
from shapely.geometry import box

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'src'))
from basins.gagesii import Basin
from insitu.ghcnd import Gauge
from insitu.ismn import Station
from maps.basin_map import COORD_SCALE, encode_ring, manifest, render
from maps.common import read_manifest
from smap.ease2 import CELL_M, X_ORIGIN, Y_ORIGIN, box_cells, cell_edges_wgs84


def decode(ring):
    """Inverse of encode_ring, as done in the browser."""
    return np.cumsum(np.asarray(ring).reshape(-1, 2), axis=0) / COORD_SCALE


def basin(gage_id, x0, size_m):
    """Square EPSG:5070 basin whose drain_km2 matches its polygon area."""
    return Basin(gage_id=gage_id, name=gage_id, state='CO', gage_lat=40.0, gage_lon=-105.0,
                 drain_km2=size_m ** 2 / 1e6, aridity=0.8, forest_frac=0.3, snow_frac=0.1,
                 reference=True, active_2009=True, geometry=box(x0, 1_800_000, x0 + size_m, 1_800_000 + size_m))


class EncodingTests(unittest.TestCase):
    def test_delta_encoding_round_trips_to_1e4_degrees(self):
        """Decoded coordinates match the input to within half a 1e-4° step."""
        lon, lat = np.array([-105.12345, -105.1, -104.99999]), np.array([40.0, 40.05432, 39.9])
        np.testing.assert_allclose(decode(encode_ring(lon, lat)), np.column_stack([lon, lat]), atol=0.5e-4)


class ManifestTests(unittest.TestCase):
    def test_largest_basin_first_with_size_class_and_matching_outline(self):
        """Large basins draw first; a 100 km² basin is in the ≤ 100 km² class; outlines stay at the basin location; gauges become columns."""
        basins = [basin('small', -800_000, 2_000), basin('mid', -700_000, 10_000), basin('large', -600_000, 20_000)]
        probe = Station('SCAN', 1, 'P', 40.0, -105.0, 'probe', date(2020, 1, 1), date(2026, 11, 1), ((0.05, 0.05),))
        gauges = [Gauge('USC00050848', 'BOULDER', 'CO', 40.0, -105.27, 'COOP', 1893, 2026),
                  Gauge('US1COBO0001', 'BOULDER 1.2 N', 'CO', 40.02345, -105.25, 'CoCoRaHS', 2025, 2025)]
        data = manifest(basins, [probe], [], gauges, dict(ismn_snapshot='2026-11-11'))
        self.assertEqual([b['id'] for b in data['basins']], ['large', 'mid', 'small'])
        self.assertEqual([b['size'] for b in data['basins']], ['gt100', 'le100', 'le100'])
        self.assertEqual(data['size_classes'], [dict(key='le100', label='≤ 100 km²'), dict(key='gt100', label='> 100 km²')])
        lon, lat = Transformer.from_crs('EPSG:5070', 'EPSG:4326', always_xy=True).transform(-799_000, 1_801_000)
        np.testing.assert_allclose(decode(data['basins'][2]['rings'][0])[:-1].mean(axis=0)[::-1], [lat, lon], atol=1e-3)
        self.assertEqual(data['probes'][0]['depths'], ['0.05 m'])
        self.assertEqual(data['gauges']['networks'], ['COOP', 'CoCoRaHS'])
        self.assertEqual((data['gauges']['net'], data['gauges']['lat'], data['gauges']['first']),
                         ([0, 1], [40.0, 40.0234], [1893, 2025]))

    def test_rendered_html_embeds_manifest(self):
        """The HTML carries the manifest in the shared map-data block."""
        data = manifest([basin('a', 0, 5_000)], [], [], [], dict(ismn_snapshot='2026-11-11'))
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / 'index.html'
            path.write_text(render(data))
            self.assertEqual(read_manifest(path)['basins'][0]['id'], 'a')


class GridEdgeTests(unittest.TestCase):
    def test_edges_map_back_to_ease_grid_boundaries(self):
        """Edge meridians/parallels transform back to whole multiples of the 9 km cell."""
        rows, cols = box_cells(40.0, -106.0, 41.0, -105.0)
        lon, lat = cell_edges_wgs84(rows, cols)
        self.assertEqual((len(lon), len(lat)), (len(cols) + 1, len(rows) + 1))
        x, y = Transformer.from_crs('EPSG:4326', 'EPSG:6933', always_xy=True).transform(lon, np.full_like(lon, 40.5))
        np.testing.assert_allclose((x - X_ORIGIN) / CELL_M, np.arange(cols[0], cols[-1] + 2), atol=1e-6)
        _, y = Transformer.from_crs('EPSG:4326', 'EPSG:6933', always_xy=True).transform(np.full_like(lat, -105.5), lat)
        np.testing.assert_allclose((Y_ORIGIN - y) / CELL_M, np.arange(rows[0], rows[-1] + 2), atol=1e-6)


if __name__ == '__main__':
    unittest.main()
