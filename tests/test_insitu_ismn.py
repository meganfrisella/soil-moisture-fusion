"""Offline ISMN inventory parsing, CONUS selection, activity and cache checks."""

from datetime import date
import json
from pathlib import Path
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'src'))
from insitu import ismn


def station(sid, lat, lon, series=((0.05, 0.05, '2015-01-01', '2026-10-01'),)):
    """Minimal ISMN station entry; series are (depth_from, depth_to, start, end)."""
    return dict(stationID=sid, station_name=f'S{sid}', lat=lat, lng=lon,
                Timeseries=[dict(depth_from=a, depth_to=b, start_date=s, end_date=e) for a, b, s, e in series])


def inventory():
    """Synthetic inventory covering every selection branch."""
    return {'created_at': '2026-11-11T12:00:00', 'Networks': [
        dict(networkID='SCAN', network_country='USA', Stations=[
            station(1, 40.0, -105.0, [(0.05, 0.05, '2010-01-01', '2020-01-01'),
                                       (0.2, 0.2, '2012-01-01', '2026-11-01')]),
            station(2, 59.4, -161.2),              # Alaska: outside CONUS box
            station(3, 35.0, -100.0, []),          # no soil moisture series
            station(4, 30.0, -90.0, [(0.05, 0.05, '2001-01-01', '2025-11-10')])]),  # ended 366 d before
        dict(networkID='PBO_H2O', network_country='USA', Stations=[
            station(10, 34.3, -110.0, [(0, 0.05, '2008-10-14', '2017-12-16')]),
            station(11, 24.07, -74.53)]),          # Bahamas
        dict(networkID='COSMOS', network_country='USA', Stations=[station(20, 36.0, -97.0)]),
        dict(networkID='RISMA', network_country='Canada', Stations=[station(30, 49.0, -97.0)]),
    ]}


class IsmnSelectionTests(unittest.TestCase):
    def test_conus_selection_drops_offshore_foreign_and_non_soil_moisture_stations(self):
        """Alaska, Bahamas, Canadian networks and stations without SM series are excluded."""
        ids = {s.station_id for s in ismn.conus_stations(inventory())}
        self.assertEqual(ids, {1, 4, 10, 20})

    def test_record_span_and_depths_combine_all_series(self):
        """Start/end span every soil moisture series; depths are unique sorted intervals."""
        s1 = next(s for s in ismn.conus_stations(inventory()) if s.station_id == 1)
        self.assertEqual((s1.sm_start, s1.sm_end), (date(2010, 1, 1), date(2026, 11, 1)))
        self.assertEqual(s1.depths_m, ((0.05, 0.05), (0.2, 0.2)))

    def test_kinds_follow_network(self):
        """PBO_H2O is GNSS-IR, COSMOS is cosmic-ray, others are point probes."""
        kinds = {s.station_id: s.kind for s in ismn.conus_stations(inventory())}
        self.assertEqual(kinds, {1: 'probe', 4: 'probe', 10: 'gnss_ir', 20: 'cosmic_ray'})

    def test_active_probes_use_365_day_window_and_exclude_footprint_sensors(self):
        """A probe ending 366 days before the snapshot is inactive; COSMOS never counts."""
        inv = inventory()
        as_of = ismn.snapshot_date(inv)
        self.assertEqual(as_of, date(2026, 11, 11))
        active = ismn.active_probes(ismn.conus_stations(inv), as_of)
        self.assertEqual([s.station_id for s in active], [1])


class IsmnCacheTests(unittest.TestCase):
    def test_valid_cached_inventory_is_reused_without_network(self):
        """An existing valid file is validated and no request is made."""
        class NoNetwork:
            def open(self, *args, **kwargs):
                raise AssertionError('network used')
        with tempfile.TemporaryDirectory() as folder:
            (Path(folder) / ismn.STATIONS_FILE).write_text(json.dumps(inventory()))
            data, status = ismn.fetch(folder, opener=NoNetwork())
        self.assertEqual(status, 'validated existing')
        self.assertEqual(len(data['Networks']), 4)

    def test_invalid_cached_inventory_is_rejected(self):
        """A cached file without networks fails validation instead of being used."""
        with tempfile.TemporaryDirectory() as folder:
            (Path(folder) / ismn.STATIONS_FILE).write_text('{"Networks": []}')
            with self.assertRaises(ValueError):
                ismn.fetch(folder)


if __name__ == '__main__':
    unittest.main()
