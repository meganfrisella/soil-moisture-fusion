"""gnsstools SNR translation: command construction per RINEX version and gnssrefl-path gzip output."""

from datetime import date
import gzip
from pathlib import Path
import sys
import tempfile
import unittest
from unittest import mock

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from gnss import gnsstools, reflectometry  # noqa: E402
from gnss.rinex import RinexHeader  # noqa: E402

DAY = date(2025, 9, 2)
HEADER = RinexHeader(version=3.04, marker="ksu1", receiver_type="SEPT POLARX5", antenna_type="TRM59800.99",
                     radome="SCIT", interval_s=15.0, approx_xyz_m=(-570503.2549, -4923585.4406, 4001203.9769),
                     gps_obs_types=["S1C", "S2L"])


def fake_run(commands):
    """subprocess.run stand-in: records the command and writes the requested SNR file."""
    def run(command, stdout=None, stderr=None, text=None, **kwargs):
        commands.append(command)
        Path(command[command.index("--snr-file") + 1]).write_text("  7 16.3964 273.1826 0.0 0.0 0 40.25 35.50 0 0 0\n")
        return mock.Mock(returncode=0, stderr="")
    return run


class GnsstoolsTests(unittest.TestCase):
    def test_rinex3_restricts_l2_to_l2c_and_writes_gzipped_snr_where_gnssrefl_looks(self):
        """RINEX 3 runs pass the L2C-only signal list, 15 s decimation and the header position; output is gzipped."""
        commands = []
        with tempfile.TemporaryDirectory() as tmp, \
                mock.patch.object(gnsstools, "parse_header", return_value=HEADER), \
                mock.patch.object(gnsstools, "read_header_text", return_value=""), \
                mock.patch.object(gnsstools, "broadcast_nav", return_value=Path(tmp) / "brdc.rnx.gz"), \
                mock.patch.object(gnsstools, "executable", side_effect=lambda name: Path(name)), \
                mock.patch.object(gnsstools.subprocess, "run", side_effect=fake_run(commands)):
            out = gnsstools.make_snr(Path(tmp) / "obs.crx.gz", "KSU1", DAY, 3, Path(tmp), Path(tmp))
            self.assertEqual(out, reflectometry.snr_path(Path(tmp), "KSU1", DAY))
            with gzip.open(out, "rt") as handle:
                self.assertIn("273.1826", handle.read())
            command = commands[0]
            self.assertEqual(command[command.index("--signals") + 1], gnsstools.RINEX3_SIGNALS)
            self.assertIn("--pos=-570503.2549,-4923585.4406,4001203.9769", command)
            self.assertEqual(command[command.index("--decimate") + 1], "15s")

    def test_rinex2_keeps_s2_as_written(self):
        """RINEX 2 runs pass no signal filter, so the single S2 column is kept like gnssrefl rinex2snr."""
        commands = []
        with tempfile.TemporaryDirectory() as tmp, \
                mock.patch.object(gnsstools, "parse_header", return_value=HEADER), \
                mock.patch.object(gnsstools, "read_header_text", return_value=""), \
                mock.patch.object(gnsstools, "broadcast_nav", return_value=Path(tmp) / "brdc.rnx.gz"), \
                mock.patch.object(gnsstools, "executable", side_effect=lambda name: Path(name)), \
                mock.patch.object(gnsstools.subprocess, "run", side_effect=fake_run(commands)):
            gnsstools.make_snr(Path(tmp) / "obs.d.gz", "KSU1", DAY, 2, Path(tmp), Path(tmp))
            self.assertNotIn("--signals", commands[0])

    def test_unix_compressed_rinex_is_decompressed_before_gnsstools(self):
        """A .Z observation file, which gnsstools cannot read, is passed as a decompressed temporary file."""
        commands, seen = [], []

        def run(command, **kwargs):
            obs = Path(command[command.index("--obs") + 1].removeprefix("rinex:"))
            seen.append((obs.suffix, obs.read_bytes()))
            return fake_run(commands)(command, **kwargs)

        with tempfile.TemporaryDirectory() as tmp, \
                mock.patch.object(gnsstools, "parse_header", return_value=HEADER), \
                mock.patch.object(gnsstools, "read_header_text", return_value=""), \
                mock.patch.object(gnsstools, "decompress", return_value=b"plain rinex"), \
                mock.patch.object(gnsstools, "broadcast_nav", return_value=Path(tmp) / "brdc.rnx.gz"), \
                mock.patch.object(gnsstools, "executable", side_effect=lambda name: Path(name)), \
                mock.patch.object(gnsstools.subprocess, "run", side_effect=run):
            gnsstools.make_snr(Path(tmp) / "p0521500.25d.Z", "P052", DAY, 2, Path(tmp), Path(tmp))
            self.assertEqual(seen, [(".rnx", b"plain rinex")])

    def test_missing_binary_names_the_install_task(self):
        """An unbuilt CLI raises with the pixi task that builds it."""
        with mock.patch.object(gnsstools, "BIN_DIR", Path("/nonexistent")):
            with self.assertRaisesRegex(FileNotFoundError, "install-gnsstools"):
                gnsstools.executable("gnss-process")


if __name__ == "__main__":
    unittest.main()
