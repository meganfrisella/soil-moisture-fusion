"""Offline checks of the daily GNSS-IR runner's handling of gnssrefl track-count refusals."""

from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "scripts")]
import gnss_ir_daily


class GnssIrDailyTests(unittest.TestCase):
    def test_track_count_refusals_trigger_the_fallback(self):
        """Both gnssrefl track-count exits are recognized; other gnssrefl failures are not retried."""
        self.assertTrue(gnss_ir_daily.too_few_tracks(
            "The code thinks you are using  11  satellite tracks but that is pretty close to the default ( 10 )"))
        self.assertTrue(gnss_ir_daily.too_few_tracks(
            "The code thinks you are using  5  satellite tracks but you are requiring 10  for each VWC point."))
        self.assertFalse(gnss_ir_daily.too_few_tracks("No data were found. Check your frequency request"))


if __name__ == "__main__":
    unittest.main()
