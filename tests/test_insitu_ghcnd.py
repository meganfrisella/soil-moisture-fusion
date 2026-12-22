"""Offline GHCN-Daily rain gauge parsing, CONUS and reporting-year selection, daily reading and cache checks."""

from pathlib import Path
import sys
import tempfile
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'src'))
from insitu import ghcnd


def station_line(station_id, lat, lon, state, name):
    """One fixed-width ghcnd-stations.txt line (elevation fixed at 100.0 m)."""
    return f'{station_id:<11} {lat:8.4f} {lon:9.4f} {100.0:6.1f} {state:<2} {name:<30}\n'


def inventory_line(station_id, lat, lon, element, first, last):
    """One fixed-width ghcnd-inventory.txt line."""
    return f'{station_id:<11} {lat:8.4f} {lon:9.4f} {element:<4} {first:4d} {last:4d}\n'


STATIONS = ''.join([
    station_line('USC00050848', 40.0, -105.27, 'CO', 'BOULDER'),
    station_line('US1COBO0001', 40.02, -105.25, 'CO', 'BOULDER 1.2 N'),
    station_line('USS0005J42S', 40.03, -105.58, 'CO', 'NIWOT'),
    station_line('USW00026451', 61.17, -150.03, 'AK', 'ANCHORAGE INTL AP'),
    station_line('USC00051111', 39.0, -104.0, 'CO', 'TEMPERATURE ONLY'),
    station_line('USC00052222', 38.0, -103.0, 'CO', 'CLOSED 2010'),
    station_line('CA001010066', 48.87, -123.28, 'BC', 'ACTIVE PASS'),
])
INVENTORY = ''.join([
    inventory_line('USC00050848', 40.0, -105.27, 'TMAX', 1893, 2026),
    inventory_line('USC00050848', 40.0, -105.27, 'PRCP', 1893, 2026),
    inventory_line('US1COBO0001', 40.02, -105.25, 'PRCP', 2025, 2025),
    inventory_line('USS0005J42S', 40.03, -105.58, 'PRCP', 1980, 2026),
    inventory_line('USW00026451', 61.17, -150.03, 'PRCP', 1952, 2026),
    inventory_line('USC00051111', 39.0, -104.0, 'TMAX', 1990, 2026),
    inventory_line('USC00052222', 38.0, -103.0, 'PRCP', 1950, 2010),
    inventory_line('CA001010066', 48.87, -123.28, 'PRCP', 1984, 2026),
])


def write_cache(folder, stations=STATIONS, inventory=INVENTORY):
    """Write a synthetic station list and inventory into a cache folder."""
    (Path(folder) / ghcnd.STATIONS_FILE).write_text(stations)
    (Path(folder) / ghcnd.INVENTORY_FILE).write_text(inventory)


class GaugeSelectionTests(unittest.TestCase):
    def test_selection_keeps_conus_precipitation_stations_reporting_in_year(self):
        """Alaska, Canada, temperature-only and closed stations are dropped; one-year records are kept."""
        with tempfile.TemporaryDirectory() as folder:
            write_cache(folder)
            gauges = ghcnd.conus_rain_gauges(folder, 2025)
        self.assertEqual([g.station_id for g in gauges], ['USC00050848', 'US1COBO0001', 'USS0005J42S'])

    def test_network_location_and_record_span_come_from_the_two_files(self):
        """Network follows the ID's third character; span is the PRCP row, not other elements."""
        with tempfile.TemporaryDirectory() as folder:
            write_cache(folder)
            by_id = {g.station_id: g for g in ghcnd.conus_rain_gauges(folder, 2025)}
        self.assertEqual({k: g.network for k, g in by_id.items()},
                         {'USC00050848': 'COOP', 'US1COBO0001': 'CoCoRaHS', 'USS0005J42S': 'SNOTEL'})
        boulder = by_id['USC00050848']
        self.assertEqual((boulder.name, boulder.state, boulder.lat, boulder.lon), ('BOULDER', 'CO', 40.0, -105.27))
        self.assertEqual((boulder.first_year, boulder.last_year), (1893, 2026))

    def test_year_outside_every_record_selects_nothing_new(self):
        """A station whose record ended before the year is absent; an earlier year brings it back."""
        with tempfile.TemporaryDirectory() as folder:
            write_cache(folder)
            ids_2005 = {g.station_id for g in ghcnd.conus_rain_gauges(folder, 2005)}
        self.assertEqual(ids_2005, {'USC00050848', 'USS0005J42S', 'USC00052222'})


class GaugeCacheTests(unittest.TestCase):
    def test_valid_cached_files_are_reused_without_network(self):
        """Existing valid files are validated and no request is made."""
        class NoNetwork:
            def open(self, *args, **kwargs):
                raise AssertionError('network used')
        with tempfile.TemporaryDirectory() as folder:
            write_cache(folder)
            status = ghcnd.fetch(folder, opener=NoNetwork())
        self.assertEqual(status, {ghcnd.STATIONS_FILE: 'validated existing',
                                  ghcnd.INVENTORY_FILE: 'validated existing'})

    def test_invalid_cached_file_is_rejected(self):
        """A cached file that is not fixed-width GHCN-Daily text fails validation."""
        with tempfile.TemporaryDirectory() as folder:
            write_cache(folder, stations='<html>not found</html>\n')
            with self.assertRaises(ValueError):
                ghcnd.fetch(folder)


if __name__ == '__main__':
    unittest.main()


class DailyPrecipitationTests(unittest.TestCase):
    def test_tenths_of_mm_become_mm_and_multiday_fields_are_kept(self):
        """PRCP and MDPR are converted from tenths of mm; DAPR (days) is carried through; absent columns are NaN."""
        import tempfile
        text = ('"STATION","DATE","LATITUDE","LONGITUDE","ELEVATION","NAME","PRCP","PRCP_ATTRIBUTES","MDPR","DAPR"\n'
                '"US1CAAL0043","2026-01-05","37.7","-122.1","100","X","127",",,N,0700",,\n'
                '"US1CAAL0043","2026-01-08","37.7","-122.1","100","X",,,"305","3"\n')
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / 'US1CAAL0043.csv'
            path.write_text(text)
            ghcnd._validate_daily(path)
            out = ghcnd.read_daily_precipitation(path)
        self.assertAlmostEqual(out['prcp_mm'].iloc[0], 12.7)
        self.assertTrue(np.isnan(out['prcp_mm'].iloc[1]))
        self.assertAlmostEqual(out['mdpr_mm'].iloc[1], 30.5)
        self.assertEqual(out['dapr_days'].iloc[1], 3)
