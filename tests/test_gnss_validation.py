"""Offline checks of GNSS-IR vs PBO H2O pairing, dry-floor matching and metrics, without gnssrefl."""

from datetime import date, timedelta
from pathlib import Path
import sys
import unittest

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from gnss import validation


def series(days, values):
    """Daily frame with the gnssrefl/PBO H2O column names."""
    return pd.DataFrame({"date": days, "vwc_m3_m3": values})


class ValidationTests(unittest.TestCase):
    def test_reference_days_keep_published_days_in_years(self):
        """Only days with a finite reference value inside the inclusive year range are processed, sorted."""
        reference = series([date(2017, 3, 2), date(2015, 12, 31), date(2016, 1, 1), date(2018, 1, 1), date(2016, 6, 1)],
                           [0.10, 0.20, 0.15, 0.30, np.nan])
        self.assertEqual(validation.reference_days(reference, (2016, 2017)), [date(2016, 1, 1), date(2017, 3, 2)])

    def test_lowest_mean_follows_gnssrefl_rounding(self):
        """The dry statistic averages the lowest round(15 %) of finite values, or all values when that is 0."""
        self.assertAlmostEqual(validation.lowest_mean(pd.Series(np.arange(1, 21) / 100)), 0.02)
        self.assertAlmostEqual(validation.lowest_mean(pd.Series([0.3, np.nan, 0.1, 0.2])), 0.2)

    def test_matched_tmin_uses_common_days_inside_window(self):
        """Only days present in both series and inside the leveling window set the offset."""
        days = [date(2016, 6, 18) + timedelta(days=k) for k in range(31)]   # DOY 170-179 fall outside (180, 273)
        values = np.linspace(0.05, 0.20, len(days))
        gnss = series(days, values)
        reference = series(days, values - 0.03)
        reference.loc[reference.index[:10], "vwc_m3_m3"] = 0.0   # out-of-window dry days must not matter
        reference = reference.drop(index=reference.index[-1])    # a GNSS-only day is ignored
        tmin = validation.matched_tmin(gnss, reference, 0.05, (180, 273))
        self.assertAlmostEqual(tmin, 0.02)

    def test_matched_tmin_requires_overlap(self):
        """Without common leveling-window days there is nothing to match."""
        with self.assertRaises(ValueError):
            validation.matched_tmin(series([date(2016, 6, 1)], [0.1]), series([date(2016, 6, 2)], [0.1]),
                                    0.05, (150, 200))

    def test_compare_separates_offset_from_anomalies(self):
        """A pure offset gives bias = RMSE, zero unbiased RMSE, r = 1; unpaired days are skipped."""
        reference = pd.Series([0.10, 0.15, 0.20, np.nan, 0.12])
        gnss = pd.Series([0.13, 0.18, 0.23, 0.30, np.nan])
        stats = validation.compare(gnss, reference)
        self.assertEqual(stats["n_days"], 3)
        self.assertAlmostEqual(stats["bias"], 0.03)
        self.assertAlmostEqual(stats["rmse"], 0.03)
        self.assertAlmostEqual(stats["ubrmse"], 0.0)
        self.assertAlmostEqual(stats["r"], 1.0)
        self.assertAlmostEqual(stats["slope"], 1.0)

    def test_compare_needs_three_pairs(self):
        """Fewer than three paired days reports only the count."""
        self.assertEqual(validation.compare(pd.Series([0.1, 0.2]), pd.Series([0.1, 0.2])), {"n_days": 2})


if __name__ == "__main__":
    unittest.main()
