"""Probe-pair helpers: nearest standard depth, display names and UTC-day means of hourly probe values."""

from pathlib import Path
import sys
import unittest

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from insitu import probe_pairs  # noqa: E402


class ProbePairTests(unittest.TestCase):
    def test_daily_mean_needs_18_hours_and_uses_the_nearest_standard_depth(self):
        """AWDB's 2 in (5.08 cm) counts as 5 cm; a UTC day with fewer than 18 hourly values is blank."""
        hours = pd.date_range("2026-07-01", periods=24 + 10, freq="h", tz="UTC")
        hourly = pd.DataFrame({"time_utc": hours, "depth_cm": 5.08, "vwc": 0.2})
        hourly.loc[hourly.index[:24], "vwc"] = [0.1, 0.3] * 12
        daily = probe_pairs.probe_daily(hourly, 0)
        self.assertAlmostEqual(daily.iloc[0], 0.2)
        self.assertTrue(pd.isna(daily.iloc[1]))
        self.assertTrue(probe_pairs.probe_daily(hourly, 1).empty)

    def test_a_window_without_values_gives_an_empty_series(self):
        """A station whose sensors reported only missing codes yields an empty daily series, not an error."""
        empty = pd.DataFrame(columns=["time_utc", "depth_cm", "vwc"])
        self.assertTrue(probe_pairs.probe_daily(empty, 0).empty)

    def test_labels_name_the_network_and_station(self):
        """USCRN file names and AWDB triplets become readable probe names."""
        self.assertEqual(probe_pairs.label(*probe_pairs.PAIRS["KSU1"]), "USCRN Manhattan 6 SSW")
        self.assertEqual(probe_pairs.label(*probe_pairs.PAIRS["P351"]), "SNOTEL Galena Summit")
        self.assertEqual(probe_pairs.label(*probe_pairs.PAIRS["P020"]), "SCAN Lind #1")


if __name__ == "__main__":
    unittest.main()
