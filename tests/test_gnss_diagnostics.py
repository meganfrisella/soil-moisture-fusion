"""GNSS-IR per-pass diagnostics: anomalies, daily SE, solar-time halves, rain days and change statistics."""

from datetime import date, timedelta
from pathlib import Path
import sys
import unittest

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from gnss import diagnostics  # noqa: E402

DAYS = [date(2025, 7, 1) + timedelta(days=k) for k in range(4)]


class DiagnosticsTests(unittest.TestCase):
    def test_anomaly_sign_scale_and_track_mean_removal(self):
        """A pass 1° above its track mean is −0.0148 m³/m³; each track's mean anomaly is zero."""
        arcs = pd.DataFrame({"date": DAYS[:2] * 2, "hour_utc": [12.0] * 4, "phase": [10.0, 12.0, 50.0, 50.0],
                             "track": [1, 1, 2, 2], "epoch": [1, 1, 1, 1]})
        out = diagnostics.pass_anomalies(arcs, lon=-90.0)
        np.testing.assert_allclose(out["anomaly"], [0.0148, -0.0148, 0.0, 0.0])
        self.assertEqual(out["solar_hour"].iloc[0], 6.0)       # 12 UTC − 6 h at 90° W

    def test_halves_need_three_passes_in_the_solar_window(self):
        """Morning means use only 03–10 h solar passes and need at least three of them."""
        arcs = pd.DataFrame({"date": [DAYS[0]] * 4 + [DAYS[1]] * 2, "anomaly": [0.01, 0.02, 0.03, 0.5, 0.1, 0.1],
                             "solar_hour": [4.0, 5.0, 9.0, 13.0, 4.0, 5.0]})
        morning = diagnostics.half_day(arcs, diagnostics.MORNING)
        self.assertAlmostEqual(morning[DAYS[0]], 0.02)
        self.assertTrue(np.isnan(morning[DAYS[1]]))

    def test_rain_days_include_the_following_day_and_jump_shares(self):
        """≥ 1 mm marks that day and the next; rises > 0.03 are counted separately for rain and other days."""
        precip = pd.Series([0.0, 5.0, 0.0, 0.0], index=DAYS)
        rain = diagnostics.rain_days(precip)
        self.assertEqual(list(rain), [False, True, True, False])
        series = pd.Series([0.10, 0.15, 0.16, 0.10], index=DAYS)
        stats = diagnostics.change_stats(series, rain)
        self.assertEqual(stats["rain_days"], {"n": 2, "mean_change": 0.03, "share_rises_gt_jump": 0.5})
        self.assertEqual(stats["other_days"]["n"], 1)

    def test_share_within_noise_uses_both_days_standard_errors(self):
        """A change below 2·√(se₁² + se₂²) counts as noise; a larger one does not."""
        series = pd.Series([0.10, 0.11, 0.20], index=DAYS[:3])
        se = pd.Series([0.01, 0.01, 0.01], index=DAYS[:3])
        self.assertEqual(diagnostics.share_within_noise(series, se), 0.5)


if __name__ == "__main__":
    unittest.main()
