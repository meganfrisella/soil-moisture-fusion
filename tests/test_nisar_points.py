"""NISAR SME2 point reads: HTTP byte-range file access, containing-cell lookup, fill handling and daily means."""

from pathlib import Path
import sys
import tempfile
import unittest

import h5py
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from nisar import points  # noqa: E402
from nisar.geometry import INVERSE  # noqa: E402


def write_sme2(path: Path) -> tuple[np.ndarray, np.ndarray]:
    """A 4 × 5 SME2-like file on a 200 m EPSG:6933 grid; returns its cell-centre x and y."""
    dx, dy, row0, col0 = 200.0, -200.0, 1000, 2000
    x0, y0 = 0.0, 4_000_000.0
    rows, cols = np.arange(row0, row0 + 4), np.arange(col0, col0 + 5)
    x, y = x0 + cols * dx, y0 + rows * dy
    with h5py.File(path, "w") as h:
        g = h.create_group(points.GRID)
        g["xCoordinateSpacing"], g["yCoordinateSpacing"], g["projection"] = dx, dy, 6933
        g["EASEGridRowIndex"], g["EASEGridColumnIndex"], g["xCoordinates"], g["yCoordinates"] = rows, cols, x, y
        sm = np.arange(20, dtype="float32").reshape(4, 5) / 100
        sm[3, 4] = points.FILL
        g.create_dataset("soilMoisture", data=sm, chunks=(2, 2), compression="gzip")
        g.create_dataset("soilMoistureUncertainty", data=np.full((4, 5), 0.04, "float32"), chunks=(2, 2))
        g.create_dataset("retrievalQualityFlag", data=np.full((4, 5), 12, "int16"), chunks=(2, 2))
        for algorithm, offset in (("TSR", 0.01), ("DSG", -0.01)):   # PMI did not run: no group
            a = g.create_group(f"algorithmCandidates/{algorithm}")
            a.create_dataset("soilMoisture", data=sm + offset)
            a.create_dataset("soilMoistureUncertainty", data=np.full((4, 5), 0.05, "float32"))
            a.create_dataset("retrievalQualityFlag", data=np.zeros((4, 5), "int16"))
        ident = h.create_group("science/LSAR/identification")
        ident["zeroDopplerStartTime"] = b"2026-07-05T11:37:59.000000"
        ident["trackNumber"], ident["frameNumber"] = 134, 21
    return x, y


class FakeResponse:
    def __init__(self, data: bytes, start: int, size: int):
        self.status_code, self.content = 206, data
        self.headers = {"Content-Range": f"bytes {start}-{start + len(data) - 1}/{size}"}


class NisarPointTests(unittest.TestCase):
    def test_range_reads_match_the_file_and_pick_the_containing_cell(self):
        """Through range requests h5py reads each site's cell, per algorithm too; absent algorithms, off-frame
        sites and fill give NaN."""
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "g.h5"
            x, y = write_sme2(path)
            data = path.read_bytes()

            def get(url, headers):
                start, stop = map(int, headers["Range"].removeprefix("bytes=").split("-"))
                return FakeResponse(data[start:stop + 1], start, len(data))

            inside = INVERSE.transform(x[2] + 60, y[1] - 80)        # within cell (row 1, col 2)
            filled = INVERSE.transform(x[4], y[3])
            sites = {"A": (inside[1], inside[0]), "F": (filled[1], filled[0]), "OUT": (10.0, 10.0)}
            with h5py.File(points.RangeFile("https://asf/g.h5", get), "r") as handle:
                out = points.read_cells(handle, sites).set_index("site")
        self.assertAlmostEqual(out.loc["A", "sm_m3m3"], 0.07, places=6)
        self.assertAlmostEqual(out.loc["A", "sm_uncertainty_m3m3"], 0.04, places=6)
        self.assertEqual(out.loc["A", "retrieval_quality_flag"], 12)
        self.assertAlmostEqual(out.loc["A", "sm_tsr_m3m3"], 0.08, places=6)
        self.assertAlmostEqual(out.loc["A", "sm_dsg_m3m3"], 0.06, places=6)
        self.assertTrue(np.isnan(out.loc["A", "sm_pmi_m3m3"]))     # algorithm absent from the file
        self.assertTrue(np.isnan(out.loc["F", "sm_m3m3"]))
        self.assertTrue(np.isnan(out.loc["OUT", "sm_m3m3"]))
        self.assertEqual(str(out.loc["A", "time_utc"]), "2026-07-05 11:37:59+00:00")
        self.assertEqual((out.loc["A", "track"], out.loc["A", "frame"]), (134, 21))

    def test_cache_hit_needs_each_site_at_its_coordinates(self):
        """Cached rows are reused only when every site was read at the same coordinates with every column."""
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "g.csv"
            row = {c: [np.nan] for c in points.COLUMNS} | {"site": ["KSU1"], "latitude_deg": [39.10075],
                                                           "longitude_deg": [-96.609483]}
            pd.DataFrame(row).to_csv(path)
            self.assertIsNotNone(points.cached(path, {"KSU1": (39.10075, -96.609483)}))
            pd.DataFrame(row).drop(columns="sm_dsg_m3m3").to_csv(path)   # written before per-algorithm columns
            self.assertIsNone(points.cached(path, {"KSU1": (39.10075, -96.609483)}))
            pd.DataFrame(row).to_csv(path)
            self.assertIsNone(points.cached(path, {"KSU1": (39.2, -96.609483)}))
            self.assertIsNone(points.cached(path, {"KSU1": (39.10075, -96.609483), "COPR": (34.4, -119.9)}))

    def test_daily_averages_same_day_acquisitions(self):
        """Two acquisitions on one UTC day average (values and uncertainties, per algorithm too); missing
        retrievals are dropped."""
        series = pd.DataFrame({
            "time_utc": pd.to_datetime(["2026-07-05T01:00Z", "2026-07-05T11:00Z", "2026-07-06T01:00Z"]),
            "sm_m3m3": [0.20, 0.30, np.nan], "sm_uncertainty_m3m3": [0.04, 0.02, np.nan],
            "sm_pmi_m3m3": np.nan, "sm_tsr_m3m3": [0.22, np.nan, 0.1], "sm_dsg_m3m3": [0.18, 0.30, np.nan]})
        for algorithm, unc in (("pmi", np.nan), ("tsr", [0.012, np.nan, 0.02]), ("dsg", [0.03, 0.05, np.nan])):
            series[f"sm_uncertainty_{algorithm}_m3m3"] = unc
        days = points.daily(series)
        self.assertEqual([str(d) for d in days.index], ["2026-07-05"])
        self.assertAlmostEqual(days["sm_m3m3"].iloc[0], 0.25)
        self.assertAlmostEqual(days["sm_uncertainty_m3m3"].iloc[0], 0.03)
        self.assertEqual(days["n_acquisitions"].iloc[0], 2)
        self.assertAlmostEqual(days["sm_tsr_m3m3"].iloc[0], 0.22)
        self.assertAlmostEqual(days["sm_dsg_m3m3"].iloc[0], 0.24)
        self.assertAlmostEqual(days["sm_uncertainty_tsr_m3m3"].iloc[0], 0.012)
        self.assertAlmostEqual(days["sm_uncertainty_dsg_m3m3"].iloc[0], 0.04)


if __name__ == "__main__":
    unittest.main()
