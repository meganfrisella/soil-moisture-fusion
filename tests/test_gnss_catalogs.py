"""Offline NCN/NOTA catalog snapshot dating, operating-site merge and cache reuse."""

from datetime import date
from pathlib import Path
import sys
import tempfile
import unittest

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'src'))
from gnss import catalogs


def ncn(*rows):
    """NCN rows: (id, lat, lon, status)."""
    return pd.DataFrame([dict(id=i, latitude_deg=a, longitude_deg=o, ellipsoidal_height_m=0.0, ncn_status=s)
                         for i, a, o, s in rows])


def nota(*rows):
    """EarthScope NOTA rows: (id, lat, lon, last session stop)."""
    return pd.DataFrame([dict(id=i, name=f'{i} name', latitude_deg=a, longitude_deg=o, nota_class='NOTA Core',
                              earthscope_networks=['NOTA Core'], session_stop=d) for i, a, o, d in rows])


class OperatingSiteTests(unittest.TestCase):
    AS_OF = date(2026, 11, 12)

    def test_publication_date_is_first_line_of_coordinate_list(self):
        """The NCN list's leading date line sets the snapshot date."""
        self.assertEqual(catalogs.ncn_publication_date('\nNovember 12, 2026\n\nITRF2020 ...'), self.AS_OF)

    def test_networks_list_only_those_under_which_a_site_operates(self):
        """Operational NCN and NOTA sessions within 365 days count; decommissioned or stale ones do not."""
        sites = catalogs.operating_sites(
            ncn(('BOTH', 40.0, -105.0, 'Operational'), ('DCOM', 41.0, -106.0, 'Decommissioned'),
                ('NCN1', 42.0, -107.0, 'Operational'), ('GONE', 43.0, -108.0, 'Non-Operational')),
            nota(('BOTH', 40.00001, -105.0, date(2026, 11, 11)), ('DCOM', 41.0, -106.0, date(2025, 11, 12)),
                 ('OLD1', 44.0, -109.0, date(2025, 11, 11))),
            self.AS_OF)
        self.assertEqual({s['id']: s['networks'] for s in sites},
                         {'BOTH': ['NCN', 'NOTA'], 'DCOM': ['NOTA'], 'NCN1': ['NCN']})

    def test_coordinates_prefer_ncn_and_names_come_from_earthscope(self):
        """A site in both catalogs takes NCN's 7-decimal position and EarthScope's station name."""
        [site] = catalogs.operating_sites(ncn(('BOTH', 40.1234567, -105.7654321, 'Operational')),
                                          nota(('BOTH', 40.1235, -105.7654, date(2026, 11, 11))), self.AS_OF)
        self.assertEqual((site['lat'], site['lon'], site['name']), (40.1234567, -105.7654321, 'BOTH name'))
        self.assertEqual(site['nota_last_session'], '2026-11-11')


class FetchTests(unittest.TestCase):
    def test_cached_catalogs_are_validated_without_network(self):
        """Existing files with their format markers are reused; the boundary zip sits in the parent folder."""
        class NoNetwork:
            def open(self, *args, **kwargs):
                raise AssertionError('network used')
        with tempfile.TemporaryDirectory() as folder:
            snapshot = Path(folder) / '2026-11-12'
            snapshot.mkdir()
            (snapshot / catalogs.NCN_COORDS_FILE).write_text('November 12, 2026\nITRF2020 Geod.\n')
            (snapshot / catalogs.EARTHSCOPE_CONUS_FILE).write_text('#fields=ID[type=string]\n')
            (Path(folder) / catalogs.STATE_BOUNDARY_FILE).write_bytes(b'PK\x03\x04rest')
            status = catalogs.fetch(snapshot, opener=NoNetwork())
            self.assertEqual(set(status.values()), {'validated existing'})
            (snapshot / catalogs.EARTHSCOPE_CONUS_FILE).write_text('<html>error</html>')
            with self.assertRaises(ValueError):
                catalogs.fetch(snapshot, opener=NoNetwork())


if __name__ == '__main__':
    unittest.main()
