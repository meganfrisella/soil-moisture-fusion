"""Offline checks that GNSS-IR station configs and screening results become station-map features."""

from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from maps.gnss_stations import gnss_features

CONFIG = {
    "window": {"end": "2026-11-12"},
    "sources": [{"name": "EarthScope metadata", "url": "https://example.org/sites"},
                {"name": "NCN logs", "url": "https://example.org/<site>.log"}],
    "stations": [
        {"id": "AAAA", "networks": ["NCN"], "latitude_deg": 47.0, "longitude_deg": -119.0,
         "activity_evidence": ["NCN status Operational"]},
        {"id": "BBBB", "networks": ["NOTA"], "latitude_deg": 47.5, "longitude_deg": -118.0, "name": "Bee"},
        {"id": "CCCC", "networks": ["NOTA"], "latitude_deg": 46.5, "longitude_deg": -118.5},
    ],
}
SCREENING = {
    "sampled_days_utc": ["2026-06-17", "2026-07-01"],
    "stations": [
        {"id": "AAAA", "overall": "fail",
         "checks": {"antenna": {"status": "fail", "reason": "not a choke-ring antenna"}},
         "days": {"2026-06-17": {"source": "ncn_rinex2", "receiver": "R", "antenna": "A", "radome": "NONE"},
                  "2026-07-01": {"source": None}}},
        {"id": "BBBB", "overall": "pass", "checks": {}, "days": {}},
    ],
}


class GnssStationTests(unittest.TestCase):
    def test_screening_outcomes_and_unscreened_sites(self):
        """Each config site becomes a gnss feature with pass/fail, or 'not screened' when absent."""
        features = {f["id"]: f for f in gnss_features(CONFIG, SCREENING)}
        self.assertEqual({k: f["gnss_ir_screening"] for k, f in features.items()},
                         {"AAAA": "fail", "BBBB": "pass", "CCCC": "not screened"})
        self.assertTrue(all(f["kind"] == "gnss" for f in features.values()))
        self.assertEqual(features["BBBB"]["name"], "Bee")
        self.assertEqual(features["CCCC"]["name"], "CCCC")

    def test_rows_and_links(self):
        """Failed checks, equipment from the last day with data and an NCN site log are listed; templates are not."""
        feature = gnss_features(CONFIG, SCREENING)[0]
        rows = dict(feature["rows"])
        self.assertEqual(rows["Antenna"], "fail: not a choke-ring antenna")
        self.assertEqual(rows["Antenna / radome"], "A / NONE")
        self.assertEqual(rows["Screened days (UTC)"], "2 days, 2026-06-17 to 2026-07-01")
        urls = [url for _, url in feature["links"]]
        self.assertIn("https://noaa-cors-pds.s3.amazonaws.com/station_log/aaaa.log.txt", urls)
        self.assertNotIn("https://example.org/<site>.log", urls)

    def test_without_screening_every_site_is_unscreened(self):
        """Omitting the screening file still plots every site."""
        self.assertEqual({f["gnss_ir_screening"] for f in gnss_features(CONFIG)}, {"not screened"})


if __name__ == "__main__":
    unittest.main()
