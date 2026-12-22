"""Offline archive product selection (RINEX 3, reflectometry, NCN, RINEX 2) and token lookup."""

from datetime import date
from pathlib import Path
import sys
import tempfile
import unittest
from unittest import mock
import urllib.error

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from gnss import archives


def jwt(expiry):
    """Unsigned JWT with an ``exp`` claim (seconds since epoch)."""
    claims = archives.base64.urlsafe_b64encode(archives.json.dumps({"exp": int(expiry)}).encode()).decode().rstrip("=")
    return f"header.{claims}.signature"


class ArchiveTests(unittest.TestCase):
    def test_pick_rinex3_prefers_shortest_interval_and_regular_stream(self):
        """15 s beats 30 s, R beats S, and other sites or days are ignored."""
        day = date(2026, 7, 19)
        listing = " ".join([
            "P44900USA_R_20262000000_01D_30S_MO.crx.gz", "P44900USA_S_20262000000_01D_15S_MO.crx.gz",
            "P44900USA_R_20262000000_01D_15S_MO.crx.gz", "P44900USA_R_20262010000_01D_15S_MO.crx.gz",
            "P45000USA_R_20262000000_01D_15S_MO.crx.gz"])
        self.assertEqual(archives.pick_rinex3(listing, "P449", day), "P44900USA_R_20262000000_01D_15S_MO.crx.gz")
        self.assertIsNone(archives.pick_rinex3(listing, "P451", day))

    def test_token_from_config_file(self):
        """The token is read from a KEY=VALUE config when the environment variable and token files are absent."""
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "config"
            path.write_text("EARTHSCOPE_TOKEN = 'abc.def'\n")
            with mock.patch.dict(archives.os.environ, {}, clear=True):
                self.assertEqual(archives.earthscope_token(path, Path(tmp) / "none.json", ()), "abc.def")

    def test_expired_tokens_are_skipped_and_all_expired_is_an_error(self):
        """An expired es-login token falls through to a valid config token; if every token is expired, raise."""
        now = archives.datetime(2026, 11, 17, tzinfo=archives.timezone.utc)
        expired, valid = jwt(now.timestamp() - 60), jwt(now.timestamp() + 3600)
        with tempfile.TemporaryDirectory() as tmp, mock.patch.dict(archives.os.environ, {}, clear=True):
            cli, config = Path(tmp) / "tokens.json", Path(tmp) / "config"
            cli.write_text(archives.json.dumps({"access_token": expired}))
            config.write_text(f"EARTHSCOPE_TOKEN={valid}\n")
            self.assertEqual(archives.earthscope_token(config, Path(tmp) / "none.json", (cli,), now), valid)
            config.write_text(f"EARTHSCOPE_TOKEN={expired}\n")
            with self.assertRaisesRegex(archives.EarthScopeTokenError, "tokens.json.*config"):
                archives.earthscope_token(config, Path(tmp) / "none.json", (cli,), now)

    def test_cached_authenticated_file_needs_no_token(self):
        """A cached EarthScope product is verified without a token; only missing ones require one."""
        product = archives.Product("P038", date(2016, 5, 29), "earthscope_reflectometry",
                                   "https://example.org/p0381500.16o.gz", "p0381500.16o.gz", True)
        with tempfile.TemporaryDirectory() as tmp:
            target = archives.raw_path(product, Path(tmp))
            target.parent.mkdir(parents=True)
            target.write_bytes(b"cached")
            with mock.patch.object(archives, "_validate"):
                self.assertEqual(archives.download(product, Path(tmp), None), target)

    def test_refused_listed_file_stops_instead_of_counting_as_missing(self):
        """A 404 for an authenticated product that the listing contains raises EarthScopeTokenError."""
        product = archives.Product("P038", date(2016, 5, 29), "earthscope_reflectometry",
                                   "https://example.org/p0381500.16o.gz", "p0381500.16o.gz", True)
        refusal = urllib.error.HTTPError(product.url, 404, "Not Found", {}, None)
        with tempfile.TemporaryDirectory() as tmp, mock.patch.object(archives, "publish_file", side_effect=refusal):
            with self.assertRaises(archives.EarthScopeTokenError):
                archives.download(product, Path(tmp), "token")

    def test_find_product_priority_prefers_reflectometry_l2c_over_standard_rinex2(self):
        """RINEX 3 wins; else the reflectometry (L2C) file beats NCN and standard RINEX 2 for NOTA sites."""
        day = date(2016, 5, 29)
        listings = {archives.EARTHSCOPE_RINEX3: "", archives.EARTHSCOPE_REFLECTOMETRY: "p0381500.16o.gz",
                    archives.EARTHSCOPE_RINEX2: "p0381500.16d.Z"}
        with mock.patch.object(archives, "_listing", side_effect=lambda cache, root, d: listings[root]), \
                mock.patch.object(archives, "_exists", return_value=True):
            product = archives.find_product("P038", ["NCN", "NOTA"], day, Path("unused"))
            self.assertEqual((product.source, product.rinex_version, product.needs_token),
                             ("earthscope_reflectometry", 2, True))
            self.assertTrue(product.url.endswith("/products/reflectometry/2016/150/p0381500.16o.gz"))
            listings[archives.EARTHSCOPE_REFLECTOMETRY] = ""
            self.assertEqual(archives.find_product("P038", ["NCN", "NOTA"], day, Path("unused")).source, "ncn_rinex2")
            self.assertEqual(archives.find_product("P038", ["NOTA"], day, Path("unused")).source, "earthscope_rinex2")

    def test_sopac_is_the_last_anonymous_fallback(self):
        """SOPAC RINEX 2 is used only for SOPAC-tagged sites and only when no higher-priority product exists."""
        day = date(2026, 11, 14)
        with mock.patch.object(archives, "_listing", return_value=""), \
                mock.patch.object(archives, "_exists", side_effect=lambda url: url.startswith(archives.SOPAC_RINEX2)):
            product = archives.find_product("BRI2", ["NCN", "SOPAC"], day, Path("unused"))
            self.assertEqual((product.source, product.needs_token, product.rinex_version), ("sopac_rinex2", False, 2))
            self.assertTrue(product.url.endswith("/pub/rinex/2026/318/bri23180.26d.Z"))
            self.assertIsNone(archives.find_product("BRI2", ["NCN"], day, Path("unused")))
        with mock.patch.object(archives, "_listing", return_value=""), \
                mock.patch.object(archives, "_exists", return_value=True):
            self.assertEqual(archives.find_product("OHLN", ["NCN", "SOPAC"], day, Path("unused")).source, "ncn_rinex2")

    def test_missing_archive_day_is_an_empty_uncached_listing(self):
        """A 404 day directory (e.g. reflectometry outside 2009-2018) reads as empty and is not cached."""
        error = urllib.error.HTTPError("url", 404, "Not Found", {}, None)
        with tempfile.TemporaryDirectory() as tmp, mock.patch.object(archives.urllib.request, "urlopen", side_effect=error):
            self.assertEqual(archives._listing(Path(tmp), archives.EARTHSCOPE_REFLECTOMETRY, date(2026, 7, 1)), "")
            self.assertFalse(any(Path(tmp).rglob("*.html")))



class ExistsRetryTests(unittest.TestCase):
    def test_connection_reset_is_retried(self):
        """A reset connection on the HEAD check is retried rather than ending a long download run."""
        response = mock.MagicMock(status=200)
        response.__enter__.return_value = response
        effects = [urllib.error.URLError(ConnectionResetError(54, "reset")), response]
        with mock.patch.object(archives.urllib.request, "urlopen", side_effect=effects) as urlopen, \
                mock.patch.object(archives.time, "sleep") as sleep:
            self.assertTrue(archives._exists("https://example.org/f"))
        self.assertEqual(urlopen.call_count, 2)
        sleep.assert_called_once()


if __name__ == "__main__":
    unittest.main()
