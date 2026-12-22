"""Synthetic checks of NCN/NOTA catalog parsing and window-activity rules, without network access."""

from datetime import date
from pathlib import Path
import sys
import unittest

from shapely.geometry import box

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from build_gnss_station_config import (
    last_receiver_removed,
    ncn_active,
    parse_earthscope_sites,
    parse_ncn_coords,
)

NCN_COORDS = """\
 SITE   EPOCH       Latitude          Longitude     Ellip. Ht.   Vn      Ve      Vu    Ctry.  State      Site
P020  2020.00  47  0  7.92000 N  118 33 56.88000 W   480.123    -0.5   -12.6    -2.8    US      WA      Operational
WHD6  2020.00  48 18  0.00000 N  122 36  0.00000 W    10.000    -0.5   -12.6    -2.8    US      WA   Decommissioned
P399  2020.00  45 30  0.00000 N  122 40  0.00000 W    50.000    -0.5   -12.6    -2.8    US      OR      Operational
"""

SITE_LOG = """\
3.1  Receiver Type            : TRIMBLE NETR9
     Date Installed           : 2019-03-22T03:31Z
     Date Removed             : 2020-08-16T00:00Z
3.2  Receiver Type            : TRIMBLE NETR9
     Date Installed           : 2020-08-16T00:00Z
     Date Removed             : {removed}
3.x  Receiver Type            : (A20, from rcvr_ant.tab; see instr.)
"""

EARTHSCOPE = """\
#fields=ID[type='string'],station_name[type='string'],latitude,longitude,session_start_time[type='date'],session_stop_time[type='date'],state_prov[type='string'],networks[type='string']
P001,In WA,47.0,-120.0,2008-01-01T00:00:00Z,2026-11-11T23:59:45Z,Washington,NOTA Core;PBO
P001,In WA,47.0,-120.0,2008-01-01T00:00:00Z,2026-11-11T23:59:45Z,Washington,NOTA Core;PANGA
P002,Unlabeled inside,46.0,-121.0,2008-01-01T00:00:00Z,2026-11-11T23:59:45Z,,NOTA Core
P003,Unlabeled outside,44.0,-121.0,2008-01-01T00:00:00Z,2026-11-11T23:59:45Z,,NOTA Core
P004,Not NOTA,47.5,-120.5,2008-01-01T00:00:00Z,2026-11-11T23:59:45Z,Washington,PANGA
P005,Oregon,47.5,-120.5,2008-01-01T00:00:00Z,2026-11-11T23:59:45Z,Oregon,NOTA Core
"""


class StationConfigTests(unittest.TestCase):
    def test_ncn_coords_keep_state_and_sign_longitude(self):
        """Only US/WA rows are kept, DMS converts to decimal degrees, and west longitude is negative."""
        frame = parse_ncn_coords(NCN_COORDS)
        self.assertEqual(frame["id"].tolist(), ["P020", "WHD6"])
        p020 = frame.iloc[0]
        self.assertAlmostEqual(p020.latitude_deg, 47.0022, places=4)
        self.assertAlmostEqual(p020.longitude_deg, -118.5658, places=4)
        self.assertEqual(frame.iloc[1].ncn_status, "Decommissioned")

    def test_last_receiver_removed_reads_latest_section_only(self):
        """The removal date comes from the last real receiver section; a placeholder means open."""
        self.assertEqual(last_receiver_removed(SITE_LOG.format(removed="2026-11-01T16:42Z")), "2026-11-01")
        self.assertIsNone(last_receiver_removed(SITE_LOG.format(removed="(CCYY-MM-DDThh:mmZ)")))

    def test_ncn_activity_rule_edges(self):
        """Operational is active; decommissioned counts only with an in-window removal date."""
        start = date(2026, 6, 17)
        self.assertTrue(ncn_active("Operational", None, start)[0])
        self.assertTrue(ncn_active("Decommissioned", SITE_LOG.format(removed="2026-11-01T16:42Z"), start)[0])
        self.assertFalse(ncn_active("Decommissioned", SITE_LOG.format(removed="2026-06-16T00:00Z"), start)[0])
        self.assertFalse(ncn_active("Non-Operational", SITE_LOG.format(removed="(CCYY-MM-DDThh:mmZ)"), start)[0])

    def test_earthscope_sites_filter_state_nota_and_unlabeled_polygon(self):
        """NOTA sites labelled Washington or unlabeled but inside the boundary are kept, one row per site."""
        frame = parse_earthscope_sites(EARTHSCOPE, box(-125, 45.5, -117, 49))
        self.assertEqual(frame["id"].tolist(), ["P001", "P002"])
        self.assertEqual(frame.iloc[0].earthscope_networks, ["NOTA Core", "PANGA", "PBO"])
        self.assertEqual(frame.iloc[0].session_stop, date(2026, 11, 11))


if __name__ == "__main__":
    unittest.main()
