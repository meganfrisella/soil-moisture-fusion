"""SMAP SPL4SMGP point reads: granule centre times, cell values from a read window, the per-granule cache and UTC-day means."""

from pathlib import Path
import sys
import tempfile
import unittest

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from smap import l4  # noqa: E402


class L4Tests(unittest.TestCase):
    def test_center_time_from_file_name(self):
        """A granule's 3-hour average is stamped with the UTC centre time in its name."""
        name = "SMAP_L4_SM_gph_20250701T013000_Vv8012_001.h5"
        self.assertEqual(str(l4.center_time(name)), "2025-07-01 01:30:00+00:00")
        with self.assertRaises(ValueError):
            l4.center_time("SMAP_L4_SM_gph.h5")

    def test_cells_are_taken_from_the_window_and_fill_is_missing(self):
        """Cells are indexed relative to the read window; -9999 becomes NaN (e.g. a water cell)."""
        window = (slice(100, 103), slice(200, 204))
        moisture = np.arange(12, dtype="float32").reshape(3, 4) / 100
        moisture[2, 3] = l4.FILL
        grid = {"sm_surface": moisture, "snow_mass": np.zeros((3, 4), dtype="float32")}
        out = l4.cells_window(grid, [(100, 200), (101, 202), (102, 203)], window)
        self.assertAlmostEqual(out["sm_m3m3"].iloc[0], 0.0)
        self.assertAlmostEqual(out["sm_m3m3"].iloc[1], 0.06, places=6)
        self.assertTrue(np.isnan(out["sm_m3m3"].iloc[2]))

    def test_cache_hit_needs_every_requested_cell(self):
        """A granule's cached cells are reused only when they cover all requested cells."""
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "g.csv"
            self.assertIsNone(l4.cached_cells(path, {(1, 2)}))
            pd.DataFrame({"row": [1], "column": [2], "sm_m3m3": [0.2], "snow_mass_kg_m2": [0.0]}).to_csv(path)
            self.assertIsNotNone(l4.cached_cells(path, {(1, 2)}))
            self.assertIsNone(l4.cached_cells(path, {(1, 2), (3, 4)}))

    def test_reread_granule_keeps_cells_cached_for_other_sites(self):
        """Reading a granule for a new site keeps the cells an earlier site set cached, so neither re-reads.

        The batch is signed first: the DMR++ is read by the file's own URL, the chunks by the signed one.
        """
        from unittest import mock

        item = mock.Mock(id="SMAP_L4_SM_gph_20250901T013000_Vv8012_001.h5")
        item.assets = {"data": mock.Mock(href="https://nsidc/g.h5")}
        read, urls = [], []

        def fake_sign(items, assets):
            for it in items:
                it.assets["data"].href += "?signed"

        def fake_read(url, cells, product=l4.GPH, signed=None):
            read.append(sorted(cells))
            urls.append((url, signed))
            return pd.DataFrame({"row": [r for r, _ in cells], "column": [c for _, c in cells],
                                 "sm_m3m3": 0.2, "snow_mass_kg_m2": 0.0})

        with tempfile.TemporaryDirectory() as tmp, \
                mock.patch.object(l4, "granules", return_value=[item]), \
                mock.patch.object(l4, "read_granule", side_effect=fake_read), \
                mock.patch("gaia_cli.earthdata.sign", side_effect=fake_sign), \
                mock.patch.dict("os.environ", {"EARTHDATA_TOKEN": "t"}):
            folder = Path(tmp) / "SPL4SMGP_008" / "points"
            folder.mkdir(parents=True)
            pd.DataFrame({"row": [1], "column": [2], "sm_m3m3": [0.1], "snow_mass_kg_m2": [0.0]}).to_csv(
                folder / f"{item.id}.csv", index=False)
            with mock.patch.object(l4.ease2, "containing_cell", return_value=(3, 4)):
                out = l4.fetch_points(Path(tmp), {"NEW": (40.0, -100.0)}, None, None, workers=1)
            self.assertEqual(read, [[(1, 2), (3, 4)]])
            self.assertEqual(urls, [("https://nsidc/g.h5", "https://nsidc/g.h5?signed")])
            self.assertEqual(len(out), 1)
            self.assertIsNotNone(l4.cached_cells(folder / f"{item.id}.csv", {(1, 2), (3, 4)}))

    def test_daily_mean_needs_enough_values(self):
        """Eight 3-hourly values average to the UTC day; a day with one value is dropped (< 6 of 8)."""
        times = [pd.Timestamp(f"2025-07-01T{h:02d}:30", tz="UTC") for h in range(1, 24, 3)]
        series = pd.DataFrame({"time_utc": times + [pd.Timestamp("2025-07-02T01:30", tz="UTC")],
                               "sm_m3m3": [0.20 + 0.01 * k for k in range(8)] + [0.4],
                               "snow_mass_kg_m2": [0.0] * 9})
        days = l4.daily(series)
        self.assertEqual([str(d) for d in days.index], ["2025-07-01"])
        self.assertAlmostEqual(days["sm_m3m3"].iloc[0], 0.235, places=5)

    def test_analysis_spread_reads_its_own_group_and_columns(self):
        """SPL4SMAU cells come from Analysis_Data's ensemble SD into sm_ensstd_m3m3, fill as NaN, and average per day."""
        window = (slice(10, 12), slice(20, 22))
        spread = np.array([[0.02, l4.FILL], [0.03, 0.04]], dtype="float32")
        out = l4.cells_window({"sm_surface_analysis_ensstd": spread}, [(10, 20), (10, 21)], window, l4.AU.variables)
        self.assertEqual(list(out.columns), ["row", "column", "sm_ensstd_m3m3"])
        self.assertAlmostEqual(out["sm_ensstd_m3m3"].iloc[0], 0.02, places=6)
        self.assertTrue(np.isnan(out["sm_ensstd_m3m3"].iloc[1]))
        self.assertIn("sm_surface_analysis_ensstd", l4.AU.arrays[l4.AU.group])
        times = [pd.Timestamp(f"2026-07-01T{h:02d}:00", tz="UTC") for h in range(0, 24, 3)]
        days = l4.daily(pd.DataFrame({"site": "KSU1", "time_utc": times, "sm_ensstd_m3m3": [0.01, 0.03] * 4}))
        self.assertAlmostEqual(days["sm_ensstd_m3m3"].iloc[0], 0.02, places=6)


if __name__ == "__main__":
    unittest.main()
