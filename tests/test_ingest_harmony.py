"""Harmony request cache: matching requests reuse files offline; changed requests or missing files do not."""

from datetime import datetime
import json
from pathlib import Path
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from ingest import harmony  # noqa: E402

REQUEST = harmony.describe("C1-PROV", ["a/b"], datetime(2025, 4, 1), datetime(2025, 10, 31, 23, 59),
                           bbox=(-97.0, 39.0, -96.0, 40.0))


class NoNetwork:
    def submit(self, *args, **kwargs):
        raise AssertionError("Harmony contacted")


class HarmonyCacheTests(unittest.TestCase):
    def test_matching_request_is_reused_and_changed_request_is_not(self):
        """A complete cached request is returned without a client call; a different time window is a miss."""
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp) / "SPL4SMGP_008" / "KSU1"
            folder.mkdir(parents=True)
            (folder / "g.nc4").write_bytes(harmony.HDF5_SIGNATURE + b"rest")
            (folder / harmony.MANIFEST).write_text(json.dumps({"request": REQUEST, "status": "successful",
                                                              "files": ["g.nc4"]}))
            files = harmony.fetch(Path(tmp), "SPL4SMGP_008/KSU1", REQUEST, client=NoNetwork())
            self.assertEqual([f.name for f in files], ["g.nc4"])
            other = dict(REQUEST, stop_utc="2025-10-30T00:00:00")
            self.assertIsNone(harmony.cached(folder, other))

    def test_unfinished_job_is_not_a_cache_hit(self):
        """A manifest from a paused (or status-less) job misses the cache even when its files exist."""
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            (folder / "g.nc4").write_bytes(harmony.HDF5_SIGNATURE)
            for status in ("paused", None):
                (folder / harmony.MANIFEST).write_text(json.dumps({"request": REQUEST, "status": status,
                                                                  "files": ["g.nc4"]}))
                self.assertIsNone(harmony.cached(folder, REQUEST))

    def test_missing_or_corrupt_file_invalidates_cache(self):
        """A listed file that is absent misses the cache; a non-HDF5 .nc4 file raises."""
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            (folder / harmony.MANIFEST).write_text(json.dumps({"request": REQUEST, "status": "successful",
                                                              "files": ["g.nc4"]}))
            self.assertIsNone(harmony.cached(folder, REQUEST))
            (folder / "g.nc4").write_text("<html>error</html>")
            with self.assertRaises(ValueError):
                harmony.cached(folder, REQUEST)


if __name__ == "__main__":
    unittest.main()
