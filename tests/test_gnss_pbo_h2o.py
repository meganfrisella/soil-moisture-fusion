"""Offline checks of PBO H2O product parsing and cache validation, without network access."""

from datetime import date
import math
from pathlib import Path
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from gnss import pbo_h2o

HEADER = ("# p448 \n#    45.9 239.99  300.0  (Lat Lon Ht(m))\n"
          '# Date, raw_MP1rms (unit=m),clean_MP1rms(unit=m),Vegetation_QualFlg(valid=1),Veg_NMRI(unit=normalized),'
          'NLDAS_temp_avg (unit="deg C" ), NLDAS_temp_min(unit="deg C" ), NLDAS_temp_max(unit="deg C" ), '
          'NLDAS_precip(unit="mm"), Sensor_temp_avg(unit="deg C" ), Sensor_temp_min(unit="deg C" ), '
          'Sensor_temp_max(unit="deg C" ), Sensor_precip(unit="mm"),  snow_depth(unit="m"),snow_depth_std(unit="m"), '
          'snow_tracks(number), snow_footprint(unit="m^2"), SWE(unit="m"), SWE_std(unit="m"), '
          'volumetric_soil_moisture (unit="cm3 cm-3"), vol_soil_moisture_sigma (unit="cm3 cm-3"),  GPP\n')


def row(day, sm="", sigma=""):
    """One PBO H2O CSV row with only soil moisture fields filled."""
    return f"{day}T12:00:00Z" + "," * 19 + f"{sm},{sigma},\n"


class PboH2oTests(unittest.TestCase):
    def test_read_keeps_days_with_soil_moisture(self):
        """Rows without soil moisture are skipped; dates are UTC days and a missing sigma is NaN."""
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "p448_v1.csv"
            path.write_text(HEADER + row("2016-06-01") + row("2016-06-02", " 0.081", " 0.004") + row("2016-06-03", "0.120"))
            frame = pbo_h2o.read(path)
        self.assertEqual(frame["date"].tolist(), [date(2016, 6, 2), date(2016, 6, 3)])
        self.assertEqual(frame["vwc_m3_m3"].tolist(), [0.081, 0.120])
        self.assertEqual(frame["sigma_m3_m3"].iloc[0], 0.004)
        self.assertTrue(math.isnan(frame["sigma_m3_m3"].iloc[1]))

    def test_cached_file_is_verified_without_a_token(self):
        """A valid cached file is reused without a token; one lacking the soil-moisture column is rejected."""
        with tempfile.TemporaryDirectory() as tmp:
            target = Path(tmp) / "pbo_h2o" / "p448_v1.csv"
            target.parent.mkdir()
            target.write_text(HEADER + row("2016-06-02", "0.081"))
            self.assertEqual(pbo_h2o.fetch("P448", Path(tmp), token=None), target)
            target.write_text("# Date, raw_MP1rms\n2016-06-02T12:00:00Z,0.3\n")
            with self.assertRaises(ValueError):
                pbo_h2o.fetch("P448", Path(tmp), token=None)

    def test_missing_file_needs_a_token(self):
        """Downloading an uncached site without a token fails before any request is made."""
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaises(RuntimeError):
                pbo_h2o.fetch("P448", Path(tmp), token=None)
            self.assertFalse((Path(tmp) / "pbo_h2o" / "p448_v1.csv").exists())

    def test_header_longitude_is_wrapped_to_west_negative(self):
        """The header's 0–360° east longitude becomes −180..180°."""
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "p448_v1.csv"
            path.write_text(HEADER)
            self.assertEqual(pbo_h2o.header_latlon(path), (45.9, 239.99 - 360))

    def test_product_url_uses_lowercase_letter_directory(self):
        """Archive paths are grouped by the site's first letter, in lowercase."""
        self.assertTrue(pbo_h2o.product_url("P448").endswith("/by_site/p/p448_v1.csv"))


if __name__ == "__main__":
    unittest.main()
