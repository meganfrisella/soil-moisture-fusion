"""Offline GNSS-IR screening rules on small synthetic headers, SNR series and arcs."""

from collections import Counter
from pathlib import Path
import sys
import unittest

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from gnss import screening
from gnss.rinex import RinexHeader

ANTENNA_TABLE = """\
+----------------------+-------------------------------------------------------+
| TRM59800.00          |  Dorne Margolin with chokerings, Model 59800.00       |
| JAVRINGANT_DM        |  External GPS L1/L2/L5, GLO L1/L2, GAL E1/E5/E6       |
|                      |  chokering antenna with Dorne Margolin element        |
| TRM115000.00         |  Zephyr 3 Geodetic; switchable MSS filter in LNA;     |
+----------------------+-------------------------------------------------------+
"""


def arcs(rh, passed):
    """Synthetic gnssir arc table."""
    return pd.DataFrame({"rh_m": rh, "passed_gnssir_qc": passed})


def rinex3(antenna="TRM59800.00", codes=("S1C", "S2L")):
    return RinexHeader(version=3.04, antenna_type=antenna, gps_obs_types=list(codes))


class AntennaTests(unittest.TestCase):
    def test_choke_ring_from_first_or_continuation_description(self):
        """'choke' anywhere in the joined IGS description counts; Zephyr and unknown codes do not."""
        table = screening.parse_antenna_table(ANTENNA_TABLE)
        self.assertTrue(screening.is_choke_ring("TRM59800.00", table))
        self.assertTrue(screening.is_choke_ring("JAVRINGANT_DM", table))
        self.assertFalse(screening.is_choke_ring("TRM115000.00", table))
        self.assertIsNone(screening.is_choke_ring("NOT_IN_TABLE", table))

    def test_alternate_or_unlisted_antennas_pass_flagged(self):
        """A non-choke-ring or IGS-unlisted antenna on any sampled day passes but is flagged; choke rings are not."""
        table = screening.parse_antenna_table(ANTENNA_TABLE)
        result = screening.check_antenna([rinex3("TRM59800.00"), rinex3("TRM115000.00"), rinex3("NOT_IN_TABLE")], table)
        self.assertEqual(result["status"], "pass")
        self.assertEqual(result["flags"], ["non-choke-ring antenna: TRM115000.00",
                                           "antenna code not in IGS rcvr_ant.tab: NOT_IN_TABLE"])
        self.assertNotIn("flags", screening.check_antenna([rinex3("JAVRINGANT_DM")], table))


def day(header=None, l2c=25, interval=15.0, max_rh=30.0, l2c_arcs=30, l1_arcs=30, tracking=None):
    """Evaluate one synthetic day (defaults: RINEX 3 L2C, 15 s, 30 accepted arcs per signal)."""
    return screening.evaluate_day(header or rinex3(), l2c, interval, max_rh,
                                  {screening.L2C_CODE: l2c_arcs, screening.L1_CODE: l1_arcs}, tracking)


RINEX2 = RinexHeader(version=2.11, gps_obs_types=["L2", "S2"])
L2C = screening.l2_tracking(Counter({("l2c", False): 990, ("l2c", True): 10, ("other", True): 200}))
L2P = screening.l2_tracking(Counter({("l2c", True): 1000, ("other", True): 200}))
SILENT = screening.l2_tracking(Counter({("l2c", False): 1000, ("other", False): 200}))


class SignalTests(unittest.TestCase):
    def test_signal_judged_on_accepted_arcs_with_l1_fallback(self):
        """L2C needs 10 accepted arcs; otherwise 10 L1 arcs pass as fallback; fewer on both, or no SNR, fail."""
        self.assertEqual(day()["signal_used"], screening.L2C_CODE)
        self.assertEqual(day(l2c_arcs=9)["signal_used"], screening.L1_CODE)
        self.assertEqual(day(rinex3(codes=("S1C", "S2W")))["signal_used"], screening.L1_CODE)
        self.assertEqual(day(l2c=0)["signal_used"], screening.L1_CODE)
        self.assertFalse(day(l2c_arcs=9, l1_arcs=9)["signal_ok"])
        self.assertFalse(day(l2c=None, interval=None, max_rh=None)["passes"])

    def test_lli_p_y_flagged_not_failed(self):
        """A RINEX 2 day whose L2 carries the anti-spoofing flag passes on enough L2C arcs, and is flagged."""
        flagged = day(RINEX2, tracking=L2P)
        self.assertEqual((flagged["signal_used"], flagged["lli_p_y"]), (screening.L2C_CODE, True))
        result = screening.check_signal([flagged, day(RINEX2, tracking=L2C)])
        self.assertEqual(result["status"], "pass")
        self.assertEqual(result["flags"], ["RINEX 2 L2 anti-spoofing LLI flag (P(Y)-like) on 1 of 2 days with files"])

    def test_rinex2_lli_verdicts(self):
        """Anti-spoofing-flagged L2 on L2C satellites is P(Y); unflagged is L2C; no AS reporting is undetermined."""
        self.assertEqual((L2C["verdict"], L2P["verdict"], SILENT["verdict"]), ("l2c", "l2p", "undetermined"))

    def test_site_passes_on_any_signal_day_with_flags(self):
        """One signal day suffices; partial days and L1 fallback are flagged; no signal on any day fails."""
        mixed = screening.check_signal([day(), day(l2c_arcs=2), day(l2c_arcs=2, l1_arcs=2)])
        self.assertEqual(mixed["status"], "pass")
        self.assertEqual(mixed["flags"], ["signal on 2 of 3 days with files", "L1 fallback on 1 of 2 signal days"])
        self.assertEqual(mixed["value"]["days_by_signal"], {"L1": 1, "L2C": 1})
        self.assertNotIn("flags", screening.check_signal([day(), day()]))
        failed = screening.check_signal([day(l2c_arcs=1, l1_arcs=1)] * 3)
        self.assertEqual(failed["status"], "fail")

    def test_no_files_fails(self):
        """A site with no observation files fails rather than passing vacuously."""
        self.assertEqual(screening.check_signal([])["status"], "fail")
        self.assertEqual(screening.check_days([])["status"], "fail")

    def test_passing_day_needs_signal_and_sampling_on_the_same_day(self):
        """A site whose signal days and good-sampling days never coincide fails check_days."""
        days = [day(interval=30.0, max_rh=4.0), day(l2c_arcs=0, l1_arcs=0)]
        self.assertEqual(screening.check_signal(days)["status"], "pass")
        self.assertEqual(screening.check_sampling(days)["status"], "pass")
        self.assertEqual(screening.check_days(days)["status"], "fail")
        good = screening.check_days(days + [day()])
        self.assertEqual((good["status"], good["flags"]), ("pass", ["passes on 1 of 3 days with files"]))

    def test_l1_days_use_the_l1_nyquist_limit(self):
        """At 30 s, an L2 Nyquist limit of 9 m passes for L2C but scales below 8 m for an L1 day."""
        self.assertTrue(day(interval=30.0, max_rh=9.0)["sampling_ok"])
        self.assertFalse(day(interval=30.0, max_rh=9.0, l2c_arcs=0)["sampling_ok"])

    def test_l2c_satellite_count_ignores_non_l2c_prns(self):
        """Non-zero S2 on a satellite outside the L2C list is not counted."""
        snr = pd.DataFrame({"sat": [1, 2, 3], "s2": [40.0, 38.0, 0.0]})
        self.assertEqual(screening.l2c_satellites_with_data(snr, [1, 3]), 1)


class SamplingTests(unittest.TestCase):
    def snr(self, interval):
        """One satellite rising at a constant 0.008 deg/s through 0-30 degrees."""
        sod = np.arange(0, 3600, interval, dtype=float)
        return pd.DataFrame({"sat": 1, "sod": sod, "elevation_deg": 0.008 * sod})

    def test_nyquist_limit_halves_when_interval_doubles(self):
        """The per-arc limit N λ / (4 Δsin e) scales as 1/interval for the same arc."""
        rh15 = screening.max_resolvable_rh_m(self.snr(15), 15)
        rh30 = screening.max_resolvable_rh_m(self.snr(30), 30)
        self.assertAlmostEqual(rh15 / rh30, 2.0, delta=0.03)
        band = self.snr(15)[lambda f: f["elevation_deg"].between(5, 25)]["elevation_deg"]
        span = np.sin(np.radians(band.max())) - np.sin(np.radians(band.min()))
        self.assertAlmostEqual(rh15, len(band) * screening.L2_WAVELENGTH_M / (4 * span), places=6)

    def test_elevation_glitch_and_partial_arcs_do_not_set_the_limit(self):
        """A one-epoch elevation jump splits the arc instead of collapsing the limit; arcs short of e2 are ignored."""
        clean = screening.max_resolvable_rh_m(self.snr(30), 30)
        sod = np.arange(0, 5400, 30, dtype=float)
        glitch = pd.DataFrame({"sat": 1, "sod": sod, "elevation_deg": 0.008 * sod})
        glitch.loc[glitch["sod"] >= 1500, "elevation_deg"] -= 8.0   # sudden 8 degree drop mid-arc
        self.assertGreater(screening.max_resolvable_rh_m(glitch, 30), 0.8 * clean)
        low = self.snr(30)[lambda f: f["elevation_deg"] < 20]
        self.assertTrue(np.isnan(screening.max_resolvable_rh_m(low, 30)))

    def test_interval_from_epochs_and_sampling_rule(self):
        """15 s passes outright; 30 s passes only with a Nyquist limit of at least 8 m."""
        self.assertEqual(screening.epoch_interval_s(self.snr(30)), 30.0)
        self.assertTrue(day(interval=15.0, max_rh=3.0)["sampling_ok"])
        self.assertTrue(day(interval=30.0, max_rh=16.0)["sampling_ok"])
        self.assertFalse(day(interval=30.0, max_rh=6.0)["sampling_ok"])
        self.assertEqual(screening.check_sampling([day(interval=30.0, max_rh=6.0)])["status"], "fail")


class HeightAndOverallTests(unittest.TestCase):
    def test_height_uses_only_qc_passing_arcs(self):
        """Arcs failing gnssir QC do not shift the median reflector height."""
        table = arcs([1.5, 1.6, 9.0, 7.0], [True, True, False, False]).assign(freq=[20.0, 1.0, 20.0, 1.0])
        result = screening.check_antenna_height(table)
        self.assertEqual(result["value"]["median_rh_m"], 1.55)
        self.assertEqual(result["value"]["arcs_by_signal"], {"L1": 1, "L2C": 1})
        self.assertEqual(result["status"], "pass")
        self.assertEqual(screening.check_antenna_height(arcs([3.5, 3.6], [True, True]))["status"], "fail")

    def test_height_tolerance_passes_flagged(self):
        """Medians within 0.05 m outside 1-3 m pass with a flag; further out they fail."""
        near_low = screening.check_antenna_height(arcs([0.96], [True]))
        self.assertEqual((near_low["status"], len(near_low["flags"])), ("pass", 1))
        self.assertEqual(screening.check_antenna_height(arcs([3.04], [True]))["status"], "pass")
        self.assertEqual(screening.check_antenna_height(arcs([0.94], [True]))["status"], "fail")
        self.assertNotIn("flags", screening.check_antenna_height(arcs([1.5], [True])))

    def test_overall_requires_every_check(self):
        """Overall passes only when every remaining check passes."""
        self.assertEqual(screening.overall({"a": {"status": "pass"}, "b": {"status": "fail"}}), "fail")
        self.assertEqual(screening.overall({"a": {"status": "pass"}, "b": {"status": "pass"}}), "pass")
        flagged = {"a": {"status": "pass", "flags": ["x"]}, "b": {"status": "pass", "flags": ["y"]}}
        self.assertEqual((screening.overall(flagged), screening.flags(flagged)), ("pass", ["x", "y"]))


if __name__ == "__main__":
    unittest.main()
