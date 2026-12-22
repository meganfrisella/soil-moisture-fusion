"""Run gnssrefl SNR translation and L2C reflector-height estimation for one site-day.

gnssrefl (Larson; https://gnssrefl.readthedocs.io) is configured through the
``REFL_CODE``, ``ORBITS`` and ``EXE`` environment variables and writes scratch
files into the working directory, so every call runs inside ``work_root``.
Orbits are GPS broadcast navigation files (``orb='nav'``), which gnssrefl fetches
from SOPAC into ``ORBITS``. SNR files use gnssrefl format 66 (elevation angles
below 66°), decimated to 15 s; signal strength is dB-Hz for RINEX 3 and
receiver-dependent units for RINEX 2. RINEX 3 GPS L2 SNR is taken only from
L2C codes (gnssrefl ``myfavoriteobs``: S2X, S2L, S2S); RINEX 2 ``S2`` is used as
written for L2C-capable satellites, which is why the screen labels it
unverified.

Reflector height (RH) is metres from the antenna phase centre down to the
reflecting surface, with gnssrefl's standard refraction correction and no
antenna phase-centre correction. Each satellite arc (one rising or setting
pass) yields one row in gnssrefl's results file (passing QC) or ``failQC``
file (failing QC); both are read here.
"""

from contextlib import contextmanager
from datetime import date
import gzip
import os
from pathlib import Path
import tempfile

import numpy as np
import pandas as pd
import pyproj

from gnss.rinex import RinexHeader, decompress

SNR_FORMAT = 66
DECIMATE_S = 15
L2C_FREQUENCY = 20          # gnssrefl frequency code for GPS L2C
L1_FREQUENCY = 1            # gnssrefl frequency code for GPS L1 C/A
RESULT_COLUMNS = ["year", "doy", "rh_m", "sat", "utc_hours", "azimuth_deg", "amplitude",
                  "emin_obs_deg", "emax_obs_deg", "n_points", "freq", "rise", "edot_factor",
                  "peak2noise", "duration_min", "mjd", "refraction_model"]
SNR_COLUMNS = ["sat", "elevation_deg", "azimuth_deg", "sod", "edot", "s6", "s1", "s2", "s5"]


@contextmanager
def gnssrefl_environment(work_root: Path):
    """Point gnssrefl's environment variables and cwd at ``work_root`` for the duration."""
    work_root = Path(work_root).resolve()
    dirs = {"REFL_CODE": work_root / "refl_code", "ORBITS": work_root / "orbits", "EXE": work_root / "exe"}
    for path in dirs.values():
        path.mkdir(parents=True, exist_ok=True)
    saved_env = {key: os.environ.get(key) for key in dirs}
    saved_cwd = Path.cwd()
    os.environ.update({key: str(path) for key, path in dirs.items()})
    scratch = work_root / "scratch"
    scratch.mkdir(exist_ok=True)
    os.chdir(scratch)
    try:
        yield dirs
    finally:
        os.chdir(saved_cwd)
        for key, value in saved_env.items():
            if value is None:
                os.environ.pop(key, None)
            else:
                os.environ[key] = value


def station_id(site: str) -> str:
    """gnssrefl's four-character lowercase station name."""
    return site.lower()


def snr_path(refl_code: Path, site: str, day: date) -> Path:
    """Location of gnssrefl's gzipped SNR file for a site-day."""
    sta, doy, yy = station_id(site), day.timetuple().tm_yday, day.year % 100
    return Path(refl_code) / str(day.year) / "snr" / sta / f"{sta}{doy:03d}0.{yy:02d}.snr{SNR_FORMAT}.gz"


def make_snr(raw_file: Path, site: str, day: date, rinex_version: int, refl_code: Path) -> Path | None:
    """Translate one cached RINEX file to an SNR file unless it already exists."""
    target = snr_path(refl_code, site, day)
    if target.exists():
        return target
    from gnssrefl.rinex2snr_cl import rinex2snr

    doy, yy = day.timetuple().tm_yday, day.year % 100
    with tempfile.TemporaryDirectory(dir=Path.cwd()) as tmp:
        if rinex_version >= 3:
            # Keep the archive's RINEX 3 long name; gnssrefl parses station/day from it.
            name = Path(raw_file).name.replace(".crx.gz", ".rnx")
        else:
            name = f"{station_id(site)}{doy:03d}0.{yy:02d}o"
        plain = Path(tmp) / name
        plain.write_bytes(decompress(raw_file))
        rinex2snr(input_file=str(plain), orb="nav", snr=str(SNR_FORMAT), dec=DECIMATE_S)
    return target if target.exists() else None


def read_snr(path: Path) -> pd.DataFrame:
    """Read a gnssrefl SNR file (columns per gnssrefl format; seconds of GPS day)."""
    with gzip.open(path, "rt") as handle:
        data = np.loadtxt(handle, ndmin=2)
    return pd.DataFrame(data[:, : len(SNR_COLUMNS)], columns=SNR_COLUMNS[: data.shape[1]])


def write_gnssir_config(site: str, lat: float, lon: float, height_m: float, settings: dict,
                        frequencies: tuple[int, ...] = (L2C_FREQUENCY,)) -> None:
    """Write gnssrefl's per-station analysis JSON for reflector heights on ``frequencies`` (default L2C only)."""
    from gnssrefl.gnssir_input import make_gnssir_input

    make_gnssir_input(station_id(site), lat=lat, lon=lon, height=height_m, frlist=list(frequencies), **settings)


def configure_from_header(site: str, header: RinexHeader, settings: dict,
                          frequencies: tuple[int, ...] = (L2C_FREQUENCY,)) -> bool:
    """Write the gnssir JSON at the header's APPROX POSITION XYZ (ECEF → WGS84 ellipsoidal); False if absent."""
    if header.approx_xyz_m is None:
        return False
    lon, lat, height = pyproj.Transformer.from_crs(4978, 4979, always_xy=True).transform(*header.approx_xyz_m)
    write_gnssir_config(site, lat, lon, height, settings, frequencies)
    return True


def _read_arcs(path: Path, passed: bool) -> pd.DataFrame:
    if not path.exists():
        return pd.DataFrame(columns=RESULT_COLUMNS + ["passed_gnssir_qc"])
    data = np.loadtxt(path, comments="%", ndmin=2)
    frame = pd.DataFrame(data[:, : len(RESULT_COLUMNS)], columns=RESULT_COLUMNS)
    frame["passed_gnssir_qc"] = passed
    return frame


def run_gnssir(site: str, day: date, refl_code: Path, frequencies: tuple[int, ...] = (L2C_FREQUENCY,)) -> pd.DataFrame:
    """Run gnssir on one day's SNR file and return every arc on ``frequencies`` with its QC outcome."""
    from gnssrefl.gnssir_cl import gnssir

    sta, doy = station_id(site), day.timetuple().tm_yday
    results = Path(refl_code) / str(day.year) / "results" / sta
    for path in (results / f"{doy:03d}.txt", results / "failQC" / f"{doy:03d}.txt"):
        path.unlink(missing_ok=True)
    # midnite=False: adjacent days are not sampled, so arcs crossing 00 UTC are not completed.
    gnssir(sta, day.year, doy, snr=SNR_FORMAT, midnite=False)
    arcs = pd.concat([_read_arcs(results / f"{doy:03d}.txt", True),
                      _read_arcs(results / "failQC" / f"{doy:03d}.txt", False)], ignore_index=True)
    return arcs[arcs["freq"].isin(frequencies)].reset_index(drop=True)
