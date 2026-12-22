"""TerraClimate climatology decoding, nearest-cell point sampling, aridity and offline cache reuse."""

from pathlib import Path
import sys
import tempfile
import unittest

import h5py
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from climate import terraclimate  # noqa: E402

LAT = np.array([45.0, 44.0, 43.0])          # descending, like TerraClimate
LON = np.array([-120.0, -119.0, -118.0, -117.0])


def write_variable(folder, variable, monthly, fill_cell=None):
    """Write a packed int32 (12, lat, lon) climatology with scale 0.1 and an optional fill cell."""
    raw = np.broadcast_to(np.asarray(monthly)[:, None, None] * 10, (12, len(LAT), len(LON))).astype("int32").copy()
    if fill_cell is not None:
        raw[:, fill_cell[0], fill_cell[1]] = -2147483648
    path = Path(folder) / terraclimate.file_name(variable)
    with h5py.File(path, "w") as data:
        data["lat"], data["lon"] = LAT, LON
        dataset = data.create_dataset(variable, data=raw)
        dataset.attrs["scale_factor"] = np.array([0.1])
        dataset.attrs["add_offset"] = np.array([0.0])
        dataset.attrs["_FillValue"] = np.array([-2147483648], dtype="int32")
    return path


class TerraClimateTests(unittest.TestCase):
    def test_points_take_nearest_cell_and_packing_is_decoded(self):
        """Points snap to the nearest cell centre on a descending latitude axis; scale and fill are applied."""
        with tempfile.TemporaryDirectory() as folder:
            path = write_variable(folder, "ppt", np.arange(1, 13), fill_cell=(2, 3))
            values = terraclimate.monthly_at(path, "ppt", [44.4, 42.9], [-118.8, -117.2])
            np.testing.assert_allclose(values[0], np.arange(1, 13))
            self.assertTrue(np.isnan(values[1]).all())

    def test_aridity_is_annual_precipitation_over_pet(self):
        """Annual totals sum 12 months; aridity index = P/PET; SWE stays monthly."""
        with tempfile.TemporaryDirectory() as folder:
            write_variable(folder, "ppt", np.full(12, 10.0))
            write_variable(folder, "pet", np.full(12, 40.0))
            write_variable(folder, "swe", [50, 20, 0, 0, 0, 0, 0, 0, 0, 0, 5, 30])
            climate = terraclimate.site_climate(folder, [44.0], [-119.0])
            self.assertAlmostEqual(climate["ppt_mm_yr"][0], 120.0)
            self.assertAlmostEqual(climate["aridity_index"][0], 0.25)
            np.testing.assert_allclose(climate["swe_monthly_mm"][0], [50, 20, 0, 0, 0, 0, 0, 0, 0, 0, 5, 30])

    def test_cached_files_are_validated_without_network(self):
        """Existing valid files are reused offline; a non-HDF5 file is rejected."""
        class NoNetwork:
            def open(self, *args, **kwargs):
                raise AssertionError("network used")
        with tempfile.TemporaryDirectory() as folder:
            write_variable(folder, "ppt", np.ones(12))
            self.assertEqual(terraclimate.fetch(folder, ("ppt",), opener=NoNetwork()),
                             {terraclimate.file_name("ppt"): "validated existing"})
            (Path(folder) / terraclimate.file_name("ppt")).write_text("<html>error</html>")
            with self.assertRaises(ValueError):
                terraclimate.fetch(folder, ("ppt",), opener=NoNetwork())


if __name__ == "__main__":
    unittest.main()
