"""SMAP SPL3SMP_E subset reading: containing-cell selection, AM/PM passes, fill and quality flags."""

from pathlib import Path
import sys
import tempfile
import unittest

import h5py
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from smap import ease2, l3e  # noqa: E402

LAT, LON = 39.1009, -96.6094


def write_subset(path, am, pm, am_flag=0, pm_flag=1, am_seconds=804_600_000.0):
    """3 × 3 subset centred on the site's cell; the site cell holds the given AM/PM values."""
    row, column = ease2.containing_cell(LAT, LON)
    y, x = ease2.cell_centers(np.arange(row - 1, row + 2), np.arange(column - 1, column + 2))
    with h5py.File(path, "w") as data:
        data["y_global"], data["x_global"] = y, x
        for name, (group, suffix) in l3e.PASSES.items():
            sm = np.full((3, 3), 0.4, dtype="float32")
            sm[1, 1] = am if name == "AM" else pm
            flags = np.zeros((3, 3), dtype="uint16")
            flags[1, 1] = am_flag if name == "AM" else pm_flag
            seconds = np.full((3, 3), am_seconds if name == "AM" else am_seconds + 39_600.0)
            if sm[1, 1] == l3e.FILL:
                seconds[1, 1] = l3e.FILL
            data[f"{group}/soil_moisture{suffix}"] = sm
            data[f"{group}/retrieval_qual_flag{suffix}"] = flags
            data[f"{group}/tb_time_seconds{suffix}"] = seconds


class L3ETests(unittest.TestCase):
    def test_containing_cell_passes_and_quality(self):
        """The site's own cell is read; AM recommended (flag 0), PM not (bit 0 set); UTC time from the J2000 epoch."""
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "g.nc4"
            write_subset(path, 0.21, 0.19)
            frame = l3e.site_series([path], LAT, LON)
            self.assertEqual(list(frame["pass"]), ["AM", "PM"])
            np.testing.assert_allclose(frame["sm_m3m3"], [0.21, 0.19], atol=1e-6)
            self.assertEqual(list(frame["recommended"]), [True, False])
            self.assertEqual(frame["time_utc"].iloc[0].year, 2025)

    def test_missing_pass_is_skipped(self):
        """A pass whose site cell holds the fill value produces no row."""
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "g.nc4"
            write_subset(path, l3e.FILL, 0.19)
            self.assertEqual(list(l3e.site_series([path], LAT, LON)["pass"]), ["PM"])


if __name__ == "__main__":
    unittest.main()
