"""Offline RINEX 2/3 header parsing for GNSS-IR signal, antenna and sampling fields."""

from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from gnss.rinex import l2_flag_counts, parse_header


def record(body: str, label: str) -> str:
    """One fixed-width header line: 60-column body plus label."""
    return f"{body:<60}{label}"


RINEX3 = "\n".join([
    record("     3.04           OBSERVATION DATA    M", "RINEX VERSION / TYPE"),
    record("P449", "MARKER NAME"),
    record(f"{'5133K':<20}{'SEPT POLARX5':<20}{'5.5.0':<20}", "REC # / TYPE / VERS"),
    record(f"{'5000118':<20}{'TRM59800.99':<16}SCIT", "ANT # / TYPE"),
    record("  -2187353.1234 -3833312.4321  4587000.9876", "APPROX POSITION XYZ"),
    record("G   14 C1C L1C D1C S1C C2W L2W D2W S2W C2L L2L D2L S2L C5Q", "SYS / # / OBS TYPES"),
    record("       L5Q", "SYS / # / OBS TYPES"),
    record("R    4 C1C L1C S1C S2C", "SYS / # / OBS TYPES"),
    record("       S2P", "SYS / # / OBS TYPES"),
    record("    15.000", "INTERVAL"),
    record("", "END OF HEADER"),
])

RINEX2 = "\n".join([
    record("     2.11           OBSERVATION DATA    G (GPS)", "RINEX VERSION / TYPE"),
    record(f"{'4750142717':<20}{'TRIMBLE NETRS':<20}{'1.3-2':<20}", "REC # / TYPE / VERS"),
    record(f"{'0220063793':<20}{'TRM29659.00':<16}SCIT", "ANT # / TYPE"),
    record("    10    L1    L2    C1    P2    P1    S1    S2    C2    C5", "# / TYPES OF OBSERV"),
    record("          S5", "# / TYPES OF OBSERV"),
    record("", "END OF HEADER"),
])


class RinexHeaderTests(unittest.TestCase):
    def test_rinex3_gps_codes_include_continuation_and_ignore_other_systems(self):
        """GPS codes span a continuation line; a following GLONASS continuation is not added to GPS."""
        header = parse_header(RINEX3)
        self.assertEqual(header.version, 3.04)
        self.assertEqual(len(header.gps_obs_types), 14)
        self.assertNotIn("S2P", header.gps_obs_types)
        self.assertEqual(header.l2c_snr_codes, ["S2L"])
        self.assertEqual(header.l2_snr_status, "l2c")

    def test_rinex3_equipment_interval_and_position(self):
        """Receiver, antenna, radome, INTERVAL and approximate ECEF position are parsed."""
        header = parse_header(RINEX3)
        self.assertEqual(header.receiver_type, "SEPT POLARX5")
        self.assertEqual((header.antenna_type, header.radome), ("TRM59800.99", "SCIT"))
        self.assertEqual(header.interval_s, 15.0)
        self.assertAlmostEqual(header.approx_xyz_m[2], 4587000.9876)

    def test_rinex2_s2_is_unverified_and_interval_missing(self):
        """RINEX 2 S2 cannot identify L2C; a missing INTERVAL record stays None."""
        header = parse_header(RINEX2)
        self.assertEqual(header.gps_obs_types[-1], "S5")
        self.assertEqual(header.l2_snr_status, "l2c_unverified")
        self.assertIsNone(header.interval_s)

    def test_rinex3_without_l2c_code_is_absent(self):
        """A RINEX 3 file with only S2W has no L2C signal strength."""
        header = parse_header(RINEX3.replace(" S2L", " S2W").replace(" S2W C2L", " S2W C2W"))
        self.assertNotIn("S2L", header.gps_obs_types)
        self.assertEqual(header.l2_snr_status, "absent")

    def test_rejects_non_rinex_text(self):
        """Text without a RINEX VERSION / TYPE record is rejected."""
        with self.assertRaises(ValueError):
            parse_header(record("", "END OF HEADER"))


def obs(value, lli=" "):
    """One RINEX 2 observation field: F14.3, LLI, blank signal strength."""
    return f"{value:14.3f}{lli} " if value is not None else " " * 16


RINEX2_BODY = "\n".join([
    record("     2.11           OBSERVATION DATA    G (GPS)", "RINEX VERSION / TYPE"),
    record("     3    L1    L2    S2", "# / TYPES OF OBSERV"),
    record("", "END OF HEADER"),
    " 26  3 19  0  0  0.0000000  0  3G03G04R05",
    obs(1.0) + obs(2.0, "4") + obs(45.0),      # G03 (L2C satellite): anti-spoofing flagged
    obs(1.0) + obs(2.0) + obs(44.0),           # G04 (no L2C): unflagged
    obs(1.0) + obs(2.0, "4") + obs(40.0),      # GLONASS: ignored
    " 26  3 19  0  0  0.0000000  4  1",       # event record with one comment line
    record("COMMENT LINE", "COMMENT"),
    " 26  3 19  0  0 30.0000000  0  2G03G04",
    obs(1.0) + obs(2.0) + obs(46.0),           # G03 unflagged
    obs(1.0) + obs(2.0, "5") + obs(0.0),       # zero S2: not counted
])


class L2FlagTests(unittest.TestCase):
    def test_counts_by_group_and_flag_skipping_events_glonass_and_zero_snr(self):
        """L2 LLI bit 2 is counted per L2C/other GPS group; event lines, GLONASS and zero S2 are skipped."""
        counts = l2_flag_counts(RINEX2_BODY, {3})
        self.assertEqual(dict(counts), {("l2c", True): 1, ("other", False): 1, ("l2c", False): 1})

    def test_rinex3_rejected(self):
        """Only RINEX 2 observation records are read."""
        with self.assertRaises(ValueError):
            l2_flag_counts(RINEX3 + "\n" + record("", "END OF HEADER"), {3})


if __name__ == "__main__":
    unittest.main()
