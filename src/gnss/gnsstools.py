"""SNR files and per-arc reflector heights from EarthScope gnsstools, in gnssrefl's SNR-file layout.

gnsstools (Berglund, EarthScope; https://gitlab.com/earthscope/gnsstools,
Apache-2.0) is built at a pinned release by ``pixi run install-gnsstools``
into ``.pixi/gnsstools/bin``. Two of its command-line tools are used:

* ``gnss-catalog`` fetches the IGS merged broadcast navigation file
  (``BRDC00IGS_R_<yyyy><ddd>0000_01D_MN.rnx.gz``) for a UTC day from NASA CDDIS,
  with Earthdata credentials from ``nisar.catalog.earthdata_credentials``;
* ``gnss-process gnssir`` reads a RINEX observation file and writes, per
  satellite epoch, geometric (refraction-uncorrected) elevation and azimuth
  (degrees) and SNR per band (dB-Hz for RINEX 3; receiver units for RINEX 2) in
  gnssrefl's SNR-file column layout for elevations of 0–30° (``--snr-file``),
  plus one row per arc with gnssrefl-default Lomb–Scargle reflector heights and
  the fringe phase (``--format csv``).

gnsstools leaves the SNR file's elevation-rate column at 0; gnssrefl's
``gnssir``, ``phase`` and ``vwc`` derive elevation rate from the elevation series
and do not read it. On a 15 s RINEX 3 day at KSU1 (2025-09-02) the GPS S1 and S2
values equal gnssrefl ``rinex2snr`` output on every matched epoch and elevation
and azimuth agree within 0.0004°; ``rinex2snr`` additionally keeps epochs
below 5° elevation that the soil-moisture analysis never uses.

Signals: for RINEX 3, GPS L2 SNR is taken only from L2C codes (``2L``, ``2X``,
``2S``), as gnssrefl does; for RINEX 2 the single ``S2`` column is kept as
written (gnsstools labels it ``2W`` by convention, whatever the receiver
tracked), so RINEX 2 sites remain "L2C unverified". Epochs are decimated to
15 s. gnsstools reads plain, gzip and Hatanaka RINEX but not Unix-compressed
(``.Z``) files, so those (e.g. EarthScope RINEX 2 ``.d.Z``) are decompressed to a
temporary plain file first. Output SNR files go to the path gnssrefl expects
(``gnss.reflectometry.snr_path``), so gnssrefl's soil-moisture steps run
unchanged; per-arc results go next to them under ``<REFL_CODE>/<yyyy>/gnsstools``.
"""

from datetime import date
import gzip
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import time

from gnss.reflectometry import DECIMATE_S, snr_path, station_id
from gnss.rinex import decompress, parse_header, read_header_text
from nisar.catalog import earthdata_credentials

ROOT = Path(__file__).resolve().parents[2]
BIN_DIR = ROOT / ".pixi" / "gnsstools" / "bin"
RINEX3_SIGNALS = "1C,2L,2X,2S,5Q,5X,5I"
SYSTEMS = "GPS"
NAV_ATTEMPTS = 3          # CDDIS listings are occasionally incomplete; re-crawl before giving up


def executable(name: str) -> Path:
    """Path of a gnsstools CLI; raises with the install command if it has not been built."""
    path = BIN_DIR / name
    if not path.exists():
        raise FileNotFoundError(f"{path} missing; run `pixi run install-gnsstools`")
    return path


def _catalog_env() -> dict:
    user, password = earthdata_credentials()
    if not user or not password:
        raise RuntimeError("Earthdata credentials required for CDDIS broadcast navigation files")
    return {**os.environ, "EARTHDATA_USER": user, "EARTHDATA_PASS": password}


def broadcast_nav(day: date, catalog_dir: Path) -> Path:
    """Local IGS merged broadcast navigation file for a UTC day (``gnss-catalog``, CDDIS; cached)."""
    catalog_dir = Path(catalog_dir)
    catalog_dir.mkdir(parents=True, exist_ok=True)
    common = ["--db", str(catalog_dir / "catalog.db"), "--source", "cddis", "--date", day.isoformat()]
    env = _catalog_env()
    get = [str(executable("gnss-catalog")), "get", "--kind", "nav", "--dir", str(catalog_dir / "files"), *common]
    crawl = [str(executable("gnss-catalog")), "crawl", "--kinds", "nav", *common]
    for attempt in range(NAV_ATTEMPTS + 1):
        result = subprocess.run(get, capture_output=True, text=True, env=env)
        lines = result.stdout.strip().splitlines()
        if result.returncode == 0 and lines and Path(lines[-1]).exists():
            return Path(lines[-1])
        if attempt == NAV_ATTEMPTS:
            break
        # Not in the local catalog yet, or CDDIS returned an incomplete listing: crawl the day again.
        time.sleep(5 * attempt)
        subprocess.run(crawl, capture_output=True, text=True, env=env)
    raise FileNotFoundError(f"gnss-catalog found no CDDIS broadcast navigation file for {day}: "
                            f"{result.stderr.strip()[-300:]}")


def arcs_path(refl_code: Path, site: str, day: date) -> Path:
    """Per-arc gnsstools CSV for a site-day (reflector height, QC outcome and fringe phase per arc)."""
    sta, doy = station_id(site), day.timetuple().tm_yday
    return Path(refl_code) / str(day.year) / "gnsstools" / sta / f"{sta}{doy:03d}0.{day.year % 100:02d}.arcs.csv"


def make_snr(raw_file: Path, site: str, day: date, rinex_version: int, refl_code: Path,
             catalog_dir: Path) -> Path | None:
    """Write gnssrefl's gzipped SNR file for one site-day with ``gnss-process gnssir`` unless it exists."""
    target = snr_path(refl_code, site, day)
    if target.exists():
        return target
    header = parse_header(read_header_text(raw_file))
    if header.approx_xyz_m is None:
        return None
    nav = broadcast_nav(day, catalog_dir)
    arcs = arcs_path(refl_code, site, day)
    arcs.parent.mkdir(parents=True, exist_ok=True)
    target.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory() as tmp:
        obs = Path(raw_file)
        if obs.suffix == ".Z":
            obs = Path(tmp) / "obs.rnx"
            obs.write_bytes(decompress(raw_file))
        command = [str(executable("gnss-process")), "gnssir", "--obs", f"rinex:{obs}", "--nav", f"rinex:{nav}",
                   "--pos=" + ",".join(f"{v:.4f}" for v in header.approx_xyz_m), "--systems", SYSTEMS,
                   "--decimate", f"{DECIMATE_S}s", "--format", "csv"]
        if rinex_version >= 3:
            command += ["--signals", RINEX3_SIGNALS]
        snr = Path(tmp) / "snr66"
        command += ["--snr-file", str(snr)]
        with open(arcs, "w") as out:
            result = subprocess.run(command, stdout=out, stderr=subprocess.PIPE, text=True)
        if result.returncode != 0 or not snr.exists() or snr.stat().st_size == 0:
            arcs.unlink(missing_ok=True)
            return None
        partial = target.with_suffix(".gz.part")
        with open(snr, "rb") as source, gzip.open(partial, "wb") as sink:
            shutil.copyfileobj(source, sink)
        partial.rename(target)
    return target
