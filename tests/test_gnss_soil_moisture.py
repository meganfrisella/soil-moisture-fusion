"""Offline checks of GNSS-IR daily VWC file handling and day selection, without running gnssrefl."""

from datetime import date
from pathlib import Path
import sys
import tempfile
import unittest
from unittest import mock

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from gnss import soil_moisture
from gnss.reflectometry import snr_path


class SoilMoistureTests(unittest.TestCase):
    def test_read_vwc_maps_year_doy_to_utc_dates(self):
        """gnssrefl's FracYr/Year/DOY/VWC rows become dated m³/m³ values; comment lines are skipped."""
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "p449_vwc_24hr.txt"
            path.write_text("% FracYr Year DOY VWC Month Day\n"
                            "2026.4589 2026 168 0.047 6 17\n2026.5014 2026 183 0.076 7 2\n")
            frame = soil_moisture.read_vwc(path)
        self.assertEqual(frame["date"].tolist(), [date(2026, 6, 17), date(2026, 7, 2)])
        self.assertEqual(frame["vwc_m3_m3"].tolist(), [0.047, 0.076])

    def test_available_days_keeps_only_days_with_snr_files(self):
        """Requested days without an SNR file are dropped, duplicates collapse and order is sorted."""
        with tempfile.TemporaryDirectory() as tmp:
            refl = Path(tmp)
            for day in (date(2026, 7, 1), date(2026, 6, 17)):
                path = snr_path(refl, "P449", day)
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_bytes(b"")
            days = [date(2026, 7, 1), date(2026, 6, 17), date(2026, 6, 19), date(2026, 7, 1)]
            self.assertEqual(soil_moisture.available_days("P449", days, refl),
                             [date(2026, 6, 17), date(2026, 7, 1)])

    def test_defaults_match_documented_gnssrefl_values(self):
        """The default settings record gnssrefl 4.2.3's documented VWC defaults."""
        record = soil_moisture.settings_record(soil_moisture.GNSSREFL_DEFAULTS)
        self.assertEqual(record, {"min_req_pts_track": 30, "minvalperbin": 10, "tmin": 0.05, "tmax": 0.5,
                                  "level_doys": [180, 273], "vegetation_model": 1, "warning_value": 5.5,
                                  "snow_filter": False})

    def test_output_paths_follow_gnssrefl_layout(self):
        """Daily L2C phase and VWC files and the per-pass dump live under Files/<sta>/vwc_outputs/f20_G_L2C."""
        paths = soil_moisture.output_paths("P449", Path("/refl"))
        self.assertEqual(paths["vwc"], Path("/refl/Files/p449/vwc_outputs/f20_G_L2C/p449_vwc_24hr.txt"))
        self.assertEqual(paths["passes"], Path("/refl/Files/p449/vwc_outputs/f20_G_L2C/p449_all_phase.txt"))

    def test_daily_se_uses_gnssrefl_daily_filter(self):
        """Only passes with phase > -10° and normalized amplitude > 0.65 count; SE is SD/√n × 0.0148 m³/m³ per degree."""
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "ksu1_all_phase.txt"
            rows = [(2025, 244, phase, 0.9) for phase in (2.0, 4.0, 6.0, 8.0)]
            rows += [(2025, 244, -12.0, 0.9), (2025, 244, 30.0, 0.60), (2025, 245, 5.0, 0.8), (2025, 245, 7.0, 0.8)]
            path.write_text("% header\n" + "".join(
                f"{y} {d} {ph:.2f} 90.0 5 1.5 {amp:.2f} 0.9 12.00 10.0 10.0 1.5 90 0.0 0 60919 1 0\n"
                for y, d, ph, amp in rows))
            passes = soil_moisture.read_passes(path)
        out = soil_moisture.daily_se(passes)
        self.assertEqual(out["n_passes"].tolist(), [4, 2])
        sd = float(np.std([2.0, 4.0, 6.0, 8.0], ddof=1))
        self.assertAlmostEqual(out.loc[date(2025, 9, 1), "vwc_se_m3_m3"], 0.0148 * sd / 2, places=9)
        self.assertEqual(out.index.tolist(), [date(2025, 9, 1), date(2025, 9, 2)])

    def test_prepare_phase_clears_stale_tracks_and_phase(self):
        """Cached tracks.json and earlier phase files in the run's years are removed before gnssrefl runs."""
        with tempfile.TemporaryDirectory() as tmp:
            refl = Path(tmp)
            snr = snr_path(refl, "P020", date(2025, 9, 1))
            snr.parent.mkdir(parents=True)
            snr.write_bytes(b"")
            (refl / "2025" / "results" / "p020").mkdir(parents=True)
            # One passing L2C arc (gnssir result columns), so gnssir is not rerun
            (refl / "2025" / "results" / "p020" / "244.txt").write_text(
                "2025 244 1.5 3 12.0 90.0 10.0 5.0 30.0 300 20 1 1.0 3.5 60.0 60919.5 1\n")
            tracks = refl / "Files" / "p020" / "tracks.json"
            stale = refl / "2025" / "phase" / "p020" / "320.txt"
            for path in (tracks, stale):
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_text("old")
            with mock.patch.object(soil_moisture, "_call") as call:
                soil_moisture.prepare_phase("P020", [date(2025, 9, 1)], refl)
            self.assertFalse(tracks.exists())
            self.assertFalse(stale.exists())
            self.assertEqual(call.call_count, 2)   # vwc_input, then one quickphase day

    def test_gnssir_is_rerun_when_results_lack_the_frequency(self):
        """A day whose results and failQC files hold arcs only on other signals counts as missing for ``frequency``."""
        with tempfile.TemporaryDirectory() as tmp:
            refl = Path(tmp)
            results = refl / "2017" / "results" / "p223"
            (results / "failQC").mkdir(parents=True)
            (results / "015.txt").write_text("")
            (results / "failQC" / "015.txt").write_text(
                "2017 15 1.7 3 12.0 90.0 2.0 5.0 30.0 300 20 1 1.0 2.0 60.0 57768.5 1\n")
            day = date(2017, 1, 15)
            self.assertTrue(soil_moisture.has_gnssir_arcs("P223", day, refl, 20))
            self.assertFalse(soil_moisture.has_gnssir_arcs("P223", day, refl, 1))

    def test_output_paths_for_l1(self):
        """L1 outputs live under gnssrefl's f1_G_L1 directory."""
        paths = soil_moisture.output_paths("P223", Path("/refl"), frequency=1)
        self.assertEqual(paths["vwc"], Path("/refl/Files/p223/vwc_outputs/f1_G_L1/p223_vwc_24hr.txt"))

    def test_vegetation_model_is_downloaded_once_and_installed(self):
        """The lookup table is fetched only when no valid copy exists, rejected when malformed, and copied
        into the package's ``vegetation_models`` folder."""
        table = b"% amp_lsp amp_dsnr delta_heff veg_correction slope_correction\n0.6 0.4 0.09 -84.5 0.49\n"
        calls = []

        def fetch(url):
            calls.append(url)
            return table

        with tempfile.TemporaryDirectory() as tmp:
            cache, package = Path(tmp) / "cache", Path(tmp) / "gnssrefl"
            target = soil_moisture.install_vegetation_model(cache, package, fetch)
            self.assertEqual(target, package / "vegetation_models" / "clara_high_model.txt")
            self.assertEqual(target.read_bytes(), table)
            target.unlink()
            soil_moisture.install_vegetation_model(cache, package, fetch)   # cached copy reused
            self.assertEqual(len(calls), 1)
            self.assertIn("/gnssrefl/vegetation_models/clara_high_model.txt", calls[0])
            self.assertTrue(target.exists())
            with self.assertRaises(RuntimeError):
                soil_moisture.install_vegetation_model(Path(tmp) / "other", Path(tmp) / "pkg2", lambda url: b"404")
            self.assertFalse((Path(tmp) / "other" / "clara_high_model.txt").exists())

    def test_gnssrefl_caches_are_cleared(self):
        """gnssrefl's never-invalidated phase and track caches are emptied so reruns in one process are fresh."""
        from gnssrefl import phase_functions, tracks
        phase_functions._ALL_PHASE_CACHE[("copr", 2025, 2025, "")] = "stale"
        tracks.TRACK_INDEX_CACHE["/tmp/vwc_tracks.json"] = "stale"
        soil_moisture.clear_gnssrefl_caches()
        self.assertEqual((phase_functions._ALL_PHASE_CACHE, tracks.TRACK_INDEX_CACHE), ({}, {}))

    def test_track_count_refusals_trigger_the_fallback(self):
        """Both gnssrefl track-count exits are recognized; other gnssrefl failures are not retried."""
        self.assertTrue(soil_moisture.too_few_tracks(
            "The code thinks you are using  11  satellite tracks but that is pretty close to the default ( 10 )"))
        self.assertTrue(soil_moisture.too_few_tracks(
            "The code thinks you are using  5  satellite tracks but you are requiring 10  for each VWC point."))
        self.assertFalse(soil_moisture.too_few_tracks("No data were found. Check your frequency request"))

    def test_run_site_retries_leveling_at_the_fallback_track_minimum(self):
        """A too-few-tracks refusal reruns leveling once at the fallback; the result records the minimum used."""
        day = date(2025, 9, 1)
        attempts = []

        def level(site, days, refl_code, settings, frequency):
            attempts.append(settings.minvalperbin)
            if settings.minvalperbin == 10:
                print("The code thinks you are using  9  satellite tracks but you are requiring 10")
                raise RuntimeError("gnssrefl vwc exited")
            return pd.DataFrame({"date": [day], "vwc_m3_m3": [0.12]})

        passes = pd.DataFrame({"date": [day, day], "phase_deg": [10.0, 12.0], "norm_amp": [1.0, 1.0]})
        with tempfile.TemporaryDirectory() as tmp, \
                mock.patch.object(soil_moisture, "prepare_snr", return_value={"days_with_snr": 1}), \
                mock.patch.object(soil_moisture, "prepare_phase", return_value=[day]), \
                mock.patch.object(soil_moisture, "level_vwc", side_effect=level), \
                mock.patch.object(soil_moisture, "read_passes", return_value=passes):
            vwc, note = soil_moisture.run_site("P449", ["nota"], [day], Path(tmp), Path(tmp),
                                               fallback_minvalperbin=8)
        self.assertEqual(attempts, [10, 8])
        self.assertEqual(vwc[["vwc_m3_m3", "n_passes", "minvalperbin"]].values.tolist(), [[0.12, 2, 8]])
        self.assertAlmostEqual(vwc["vwc_se_m3_m3"].iloc[0], soil_moisture.VWC_PER_DEGREE * np.sqrt(2) / np.sqrt(2))
        self.assertEqual((note["minvalperbin"], note["days_with_vwc"], note["days_with_phase_inputs"]), (8, 1, 1))
        self.assertNotIn("error", note)


if __name__ == "__main__":
    unittest.main()
