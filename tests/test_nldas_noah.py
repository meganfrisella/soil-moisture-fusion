"""NLDAS-2 Noah Giovanni CSV parsing, unit conversion and UTC-day aggregation."""

from pathlib import Path
import sys
import tempfile
import unittest

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from nldas import noah  # noqa: E402


def giovanni_csv(folder, unit, values, start="2025-07-01 00:00"):
    """Write a Giovanni time-series CSV with a metadata block, a blank line and hourly values."""
    times = pd.date_range(start, periods=len(values), freq="h")
    body = "\n".join(f"{t:%Y-%m-%d %H:%M},{v}" for t, v in zip(times, values))
    path = Path(folder) / "series.csv"
    path.write_text(f"prod_name,NLDAS_NOAH0125_H.2.0\nunit,{unit}\nundef,-9999\n\nTimestamp (UTC),Data\n{body}\n")
    return path


class NoahTests(unittest.TestCase):
    def test_soil_moisture_is_layer_water_over_100_and_undef_is_nan(self):
        """32 kg m⁻² in 0–10 cm is 0.32 m³/m³; the undef value becomes NaN."""
        with tempfile.TemporaryDirectory() as tmp:
            meta, frame = noah.read_csv(giovanni_csv(tmp, "kg m-2", [32.0, -9999]))
            series = noah.to_physical("SoilM_0_10cm", meta, frame)
            self.assertAlmostEqual(series.iloc[0], 0.32)
            self.assertTrue(np.isnan(series.iloc[1]))

    def test_rain_rate_units_and_daily_totals(self):
        """kg m⁻² s⁻¹ rain is scaled to mm/h; days need ≥ 20 hours; rain sums and soil moisture averages."""
        with tempfile.TemporaryDirectory() as tmp:
            meta, frame = noah.read_csv(giovanni_csv(tmp, "kg m-2 s-1", [1 / 3600] * 30))
            rain = noah.to_physical("Rainf", meta, frame)
            self.assertAlmostEqual(rain.iloc[0], 1.0)
            soil = pd.Series(0.3, index=rain.index)
            daily = noah.daily({"SoilM_0_10cm": soil, "Rainf": rain, "SWE": soil * 0})
            self.assertEqual(len(daily), 1)          # the second day has only 6 hours
            self.assertAlmostEqual(daily["rain_mm"].iloc[0], 24.0)
            self.assertAlmostEqual(daily["sm_0_10cm_m3m3"].iloc[0], 0.3)

    def test_unexpected_unit_is_rejected(self):
        """An unrecognised soil-moisture unit raises instead of being silently misconverted."""
        with tempfile.TemporaryDirectory() as tmp:
            meta, frame = noah.read_csv(giovanni_csv(tmp, "m3 m-3", [0.3]))
            with self.assertRaises(ValueError):
                noah.to_physical("SoilM_0_10cm", meta, frame)


if __name__ == "__main__":
    unittest.main()
