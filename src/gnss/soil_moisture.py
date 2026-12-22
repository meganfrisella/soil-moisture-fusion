"""Daily GNSS-IR volumetric soil moisture from a station's SNR time series with gnssrefl.

Runs gnssrefl's soil-moisture chain (https://gnssrefl.readthedocs.io/en/latest/pages/README_vwc.html)
for one station over the UTC days whose SNR files exist under ``REFL_CODE``:

1. ``gnssir`` reflector heights for any day without a results file;
2. ``vwc_input``: per-track a-priori reflector heights (``vwc_tracks.json``)
   from QC-passing arcs, keeping tracks with >= ``min_req_pts_track`` arcs;
3. ``phase`` (``quickphase``): per-arc interferogram phase at the a-priori height;
4. ``vwc``: vegetation correction, daily averaging (>= ``minvalperbin`` tracks per 24 h bin),
   phase-to-VWC conversion with the bare-soil slope 1.48 %VWC per degree
   (Small et al. 2016) and leveling.

``vegetation_model`` 2 needs gnssrefl's lookup table ``vegetation_models/clara_high_model.txt``,
which the gnssrefl 4.2.3 wheel leaves out; ``install_vegetation_model`` downloads it from the
gnssrefl repository (the installed version's tag) and copies it into the installed package.

``vwc`` also writes the passes it averages (``<sta>_all_phase.txt``); ``daily_se``
turns their daily spread into a standard error of each day's VWC (m³/m³).

Leveling is relative: for each year the mean of the lowest 15 % of values with
day of year inside ``level_doys`` becomes a node; a polynomial through the nodes
is subtracted and ``tmin`` added, so the driest leveling-window soil is
*assumed* to equal ``tmin``. Output VWC is m³/m³ for the GNSS-IR sensing depth
(~top 5 cm) over the ~1000 m² reflection footprint, one value per UTC day.

``prepare_snr`` downloads RINEX and writes SNR files and the station's gnssrefl
analysis JSON when the screening has not already done so; that JSON must exist; ``VwcSettings`` values are passed explicitly so runs do not depend
on values persisted in that JSON. Call inside ``gnss.reflectometry.gnssrefl_environment``.

The signal is L2C (gnssrefl code 20) unless ``frequency``/``frequencies`` say otherwise; the
phase-to-VWC slope above is an L2C calibration, so VWC from another signal (e.g. L1 C/A, code 1)
applies it unvalidated.
"""

from contextlib import redirect_stderr, redirect_stdout
from dataclasses import asdict, dataclass, replace
from datetime import date
from importlib.metadata import version
from importlib.util import find_spec
import io
from pathlib import Path
import re
import shutil
import urllib.request

import numpy as np
import pandas as pd

from gnss import archives
from gnss.diagnostics import VWC_PER_DEGREE, read_raw_phase
from gnss.reflectometry import (L2C_FREQUENCY, SNR_FORMAT, _read_arcs, configure_from_header, make_snr,
                                run_gnssir, snr_path, station_id)
from gnss.rinex import parse_header, read_header_text
from gnss.screening import GNSSIR_SETTINGS


@dataclass(frozen=True)
class VwcSettings:
    """gnssrefl ``vwc_input``/``vwc`` parameters; defaults equal gnssrefl 4.2.3 defaults."""

    min_req_pts_track: int = 30          # QC-passing arcs needed to keep a track
    minvalperbin: int = 10               # tracks needed per 24 h bin (gnssrefl's former minvalperday)
    tmin: float = 0.05                   # m³/m³ assigned to the leveling-window dry baseline
    tmax: float = 0.50                   # m³/m³ upper soil-texture bound
    level_doys: tuple[int, int] = (180, 273)   # northern-hemisphere default leveling window
    vegetation_model: int = 1            # 1 simple amplitude model; 2 Chew et al. (2016)
    warning_value: float = 5.5           # phase RMS (deg) flagging poor tracks
    snow_filter: bool = False


GNSSREFL_DEFAULTS = VwcSettings()
# gnssrefl 4.2.3 calculate_avg_phase averages a day's passes whose phase exceeds -10°
# and whose normalized LSP amplitude exceeds 0.65
DAILY_MIN_PHASE_DEG = -10.0
DAILY_MIN_NORM_AMP = 0.65


VEGETATION_MODEL_FILE = "clara_high_model.txt"
VEGETATION_MODEL_URL = ("https://raw.githubusercontent.com/kristinemlarson/gnssrefl/{version}/gnssrefl/"
                        "vegetation_models/" + VEGETATION_MODEL_FILE)


def _is_vegetation_model(path: Path) -> bool:
    """True when ``path`` parses as the five-column lookup table (amplitudes, height change, corrections)."""
    try:
        table = np.loadtxt(path, comments="%", ndmin=2)
    except (OSError, ValueError):
        return False
    return table.shape[0] > 0 and table.shape[1] == 5


def install_vegetation_model(cache_dir: Path, package_dir: Path | None = None, fetch=None) -> Path:
    """Put the advanced vegetation model's lookup table where gnssrefl ``vwc`` reads it; return that path.

    The table is downloaded once to ``cache_dir`` from the gnssrefl repository at the installed version's
    tag (an existing copy is reused when it parses) and copied to ``<gnssrefl package>/vegetation_models``
    when missing there. ``fetch(url) -> bytes`` replaces the HTTPS download in tests.
    """
    if package_dir is None:
        package_dir = Path(find_spec("gnssrefl").origin).parent
    target = Path(package_dir) / "vegetation_models" / VEGETATION_MODEL_FILE
    if _is_vegetation_model(target):
        return target
    cached = Path(cache_dir) / VEGETATION_MODEL_FILE
    if not _is_vegetation_model(cached):
        url = VEGETATION_MODEL_URL.format(version=version("gnssrefl"))
        if fetch is None:
            def fetch(address):
                with urllib.request.urlopen(address, timeout=120) as response:
                    return response.read()
        cached.parent.mkdir(parents=True, exist_ok=True)
        partial = cached.with_suffix(".part")
        partial.write_bytes(fetch(url))
        if not _is_vegetation_model(partial):
            partial.unlink()
            raise RuntimeError(f"{url} is not gnssrefl's vegetation model table")
        partial.rename(cached)
    target.parent.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(cached, target)
    return target


def _call(func, *args, **kwargs):
    """Run a gnssrefl entry function, converting its sys.exit calls into exceptions."""
    try:
        return func(*args, **kwargs)
    except SystemExit as error:
        raise RuntimeError(f"gnssrefl {func.__name__} exited ({error.code})") from error


def prepare_snr(site: str, networks: list[str], days: list[date], cache_dir: Path, refl_code: Path,
                workers: int, translator: str = "gnssrefl",
                frequencies: tuple[int, ...] = (L2C_FREQUENCY,)) -> dict:
    """Download RINEX (``gnss.archives`` priority for ``networks``), translate SNR files and write the gnssir JSON.

    ``translator`` makes the SNR files: ``"gnssrefl"`` (``rinex2snr``, SOPAC orbits) or
    ``"gnsstools"`` (``gnss.gnsstools``; CDDIS broadcast navigation cached under
    ``<cache_dir>/gnss_catalog``). Existing SNR files are reused either way.
    The gnssir JSON uses the screening's reflector-height settings on ``frequencies`` at the first
    header's approximate position. Returns requested/RINEX/SNR day counts and RINEX days per archive source.
    """
    if translator == "gnsstools":
        from gnss import gnsstools

        def translate(raw, day, rinex_version):
            return gnsstools.make_snr(raw, site, day, rinex_version, refl_code, Path(cache_dir) / "gnss_catalog")
    elif translator == "gnssrefl":
        def translate(raw, day, rinex_version):
            return make_snr(raw, site, day, rinex_version, refl_code)
    else:
        raise ValueError(f"unknown SNR translator {translator!r}")
    products = archives.fetch_products([{"id": site, "networks": networks}], days, cache_dir, workers)
    if not any(products.values()):
        raise RuntimeError(f"{site}: no RINEX file found or downloaded for {days[0]} to {days[-1]}")
    configured, with_snr = False, 0
    for day in days:
        entry = products[(site, day)]
        if entry is None:
            continue
        product, raw = entry
        if translate(raw, day, product.rinex_version) is None:
            continue
        with_snr += 1
        if not configured:
            configured = configure_from_header(site, parse_header(read_header_text(raw)), GNSSIR_SETTINGS,
                                               frequencies)
    if not configured:
        raise RuntimeError(f"{site}: no RINEX header with an approximate position")
    sources = [entry[0].source for entry in products.values() if entry is not None]
    return {"days_requested": len(days), "days_with_rinex": len(sources), "days_with_snr": with_snr,
            "snr_translator": translator,
            "rinex_sources": {source: sources.count(source) for source in sorted(set(sources))}}


def clear_gnssrefl_caches() -> None:
    """Empty gnssrefl's process-wide caches of per-day phase and track lookups.

    gnssrefl memoizes ``load_sat_phase`` by (station, years) and track indexes by
    file path and never invalidates them ("restart the process if a tracks file is
    rewritten"), so a second run for the same station in one process would reuse
    the first run's phase and tracks.
    """
    from gnssrefl import phase_functions, tracks

    phase_functions._ALL_PHASE_CACHE.clear()
    tracks.TRACK_INDEX_CACHE.clear()


def available_days(site: str, days: list[date], refl_code: Path) -> list[date]:
    """Subset of ``days`` with an SNR file present."""
    return [d for d in sorted(set(days)) if snr_path(refl_code, site, d).exists()]


def output_paths(site: str, refl_code: Path, frequency: int = L2C_FREQUENCY) -> dict[str, Path]:
    """gnssrefl's daily phase and VWC output files and its per-pass dump for ``site`` on ``frequency``."""
    from gnssrefl.gnss_frequencies import get_file_suffix

    sta = station_id(site)
    base = Path(refl_code) / "Files" / sta / "vwc_outputs" / f"f{frequency}{get_file_suffix(frequency)}"
    return {"phase": base / f"{sta}_phase_24hr.txt", "vwc": base / f"{sta}_vwc_24hr.txt",
            "passes": base / f"{sta}_all_phase.txt"}


def read_vwc(path: Path) -> pd.DataFrame:
    """Read gnssrefl's daily VWC file (FracYr Year DOY VWC Month Day) into dated rows."""
    data = np.loadtxt(path, comments="%", ndmin=2)
    frame = pd.DataFrame({"year": data[:, 1].astype(int), "doy": data[:, 2].astype(int), "vwc_m3_m3": data[:, 3]})
    frame["date"] = pd.to_datetime(frame["year"].astype(str) + frame["doy"].astype(str).str.zfill(3), format="%Y%j").dt.date
    return frame[["date", "vwc_m3_m3"]]


def read_passes(path: Path) -> pd.DataFrame:
    """gnssrefl's per-pass dump (``<sta>_all_phase.txt``): UTC date, phase in degrees (each track's
    phase as ``vwc`` uses it, referenced to the track's driest 20 %) and normalized LSP amplitude."""
    data = np.loadtxt(path, comments="%", ndmin=2, usecols=(0, 1, 2, 6))
    dates = pd.to_datetime([f"{int(y)}{int(d):03d}" for y, d in data[:, :2]], format="%Y%j").date
    return pd.DataFrame({"date": dates, "phase_deg": data[:, 2], "norm_amp": data[:, 3]})


def daily_se(passes: pd.DataFrame) -> pd.DataFrame:
    """Per UTC day: the passes gnssrefl averages (its daily filter), their phase SD (degrees, n − 1)
    and the standard error of that day's VWC, SD / √n × 0.0148 m³/m³ per degree.

    It measures pass-to-pass scatter only; the leveling (assumed dry floor), the slowly varying
    vegetation correction and the phase-to-VWC slope add errors it does not include.
    """
    kept = passes[(passes["phase_deg"] > DAILY_MIN_PHASE_DEG) & (passes["norm_amp"] > DAILY_MIN_NORM_AMP)]
    groups = kept.groupby("date")["phase_deg"]
    out = pd.DataFrame({"n_passes": groups.count(), "phase_sd_deg": groups.std(ddof=1)})
    out["vwc_se_m3_m3"] = VWC_PER_DEGREE * out["phase_sd_deg"] / np.sqrt(out["n_passes"])
    return out


def has_gnssir_arcs(site: str, day: date, refl_code: Path, frequency: int) -> bool:
    """Whether ``day``'s gnssir results (passing or failQC) include arcs on ``frequency``."""
    results = Path(refl_code) / str(day.year) / "results" / station_id(site)
    name = f"{day.timetuple().tm_yday:03d}.txt"
    for path in (results / name, results / "failQC" / name):
        if path.exists() and path.stat().st_size and (_read_arcs(path, True)["freq"] == frequency).any():
            return True
    return False


def prepare_phase(site: str, days: list[date], refl_code: Path,
                  settings: VwcSettings = GNSSREFL_DEFAULTS, frequency: int = L2C_FREQUENCY) -> list[date]:
    """Run gnssir (where it has no arcs on ``frequency``), vwc_input and phase for ``site``; return the days used.

    Phase depends on ``min_req_pts_track`` (track selection) but not on the
    leveling settings, so one preparation serves several ``level_vwc`` runs.
    gnssrefl's cached ``tracks.json`` and ``vwc_tracks.json`` are rebuilt each time and per-day phase files
    in the requested years are cleared first, so phase from earlier runs cannot
    leak into ``vwc``; gnssrefl's in-process phase and track caches are cleared too.
    Track selection (``vwc_input``) still uses every gnssir
    result present for the station in those years.
    """
    from gnssrefl.quickPhase import quickphase
    from gnssrefl.vwc_input import vwc_input

    use = available_days(site, days, refl_code)
    if not use:
        raise ValueError(f"{site}: no SNR files for the requested days")
    sta = station_id(site)
    for day in use:
        if not has_gnssir_arcs(site, day, refl_code, frequency):
            run_gnssir(site, day, refl_code, (frequency,))
    clear_gnssrefl_caches()
    # gnssrefl reuses Files/<sta>/tracks.json if present; its track epochs are dated, so a file
    # built for another period silently drops every arc. Rebuild it from this run's years.
    for name in ("tracks.json", "vwc_tracks.json"):
        (Path(refl_code) / "Files" / sta / name).unlink(missing_ok=True)
    # vwc reads every phase file in the year range; drop days left by earlier runs for other periods.
    for year in range(use[0].year, use[-1].year + 1):
        for path in (Path(refl_code) / str(year) / "phase" / sta).glob("*.txt"):
            path.unlink()
    _call(vwc_input, sta, use[0].year, fr=[frequency], year_end=use[-1].year,
          min_req_pts_track=settings.min_req_pts_track, bin_hours=24, minvalperbin=settings.minvalperbin,
          tmin=settings.tmin, tmax=settings.tmax, warning_value=settings.warning_value)
    for day in use:
        _call(quickphase, sta, day.year, day.timetuple().tm_yday, snr=SNR_FORMAT, fr=[frequency],
              plt=False, midnite=False)
    return use


def level_vwc(site: str, days: list[date], refl_code: Path,
              settings: VwcSettings = GNSSREFL_DEFAULTS, frequency: int = L2C_FREQUENCY) -> pd.DataFrame:
    """Run gnssrefl ``vwc`` on phase already prepared for ``days``; return daily VWC (m³/m³).

    gnssrefl's ``vwc`` applies an extra track QC against the daily-average phase
    file left by the *previous* ``vwc`` run (``<sta>_phase_24hr.txt``) and skips
    it when none exists, so its output depends on run history. To be
    deterministic, that file is deleted, ``vwc`` runs once to write it from
    these inputs, and runs again with the QC applied (gnssrefl's own advice:
    "Rerun vwc"); the second run's output is returned. Each run also writes the
    passes it averages (``output_paths(...)["passes"]``, for ``daily_se``).

    gnssrefl writes only values strictly between 0 and 0.5 m³/m³, so a low
    ``tmin`` can drop the driest days rather than shift them.
    """
    from gnssrefl.vwc_cl import vwc

    use = sorted(set(days))
    sta = station_id(site)
    year, year_end = use[0].year, use[-1].year
    paths = output_paths(site, refl_code, frequency)
    paths["phase"].unlink(missing_ok=True)
    paths["vwc"].unlink(missing_ok=True)   # never return an earlier run's (other settings') VWC
    if settings.vegetation_model == 2:
        install_vegetation_model(Path(refl_code) / "vegetation_models")
    clear_gnssrefl_caches()
    for _ in range(2):   # pass 1 writes the average-phase file; pass 2 applies the QC that uses it
        _call(vwc, sta, year, year_end=year_end, fr=frequency, plt=False,
              min_req_pts_track=settings.min_req_pts_track, bin_hours=24, minvalperbin=settings.minvalperbin,
              tmin=settings.tmin, tmax=settings.tmax, warning_value=settings.warning_value,
              vegetation_model=settings.vegetation_model, snow_filter=settings.snow_filter,
              level_doys=list(settings.level_doys), save_tracks=True)
    path = paths["vwc"]
    if not path.exists():
        raise RuntimeError(f"{site}: gnssrefl produced no VWC file at {path}")
    frame = read_vwc(path)
    return frame[frame["date"].isin(use)].reset_index(drop=True)


def too_few_tracks(log_text: str) -> bool:
    """True when gnssrefl's vwc stopped because the site has too few tracks for ``minvalperbin``."""
    return bool(re.search(r"The code thinks you are using\s+\d+\s+satellite tracks", log_text))


def run_site(site: str, networks: list[str], days: list[date], cache_dir: Path, refl_code: Path,
             settings: VwcSettings = GNSSREFL_DEFAULTS, *, frequency: int = L2C_FREQUENCY, workers: int = 8,
             translator: str = "gnssrefl", fallback_minvalperbin: int | None = None, log=None,
             passes_dir: Path | None = None) -> tuple[pd.DataFrame, dict]:
    """Daily VWC for one site: SNR files, gnssir and phase once (``prepare_snr``, ``prepare_phase``), then
    ``level_vwc`` and ``daily_se``.

    When gnssrefl stops for too few tracks, leveling is retried at ``fallback_minvalperbin``. Returns daily
    rows (``date``, ``vwc_m3_m3`` m³/m³, ``vwc_se_m3_m3``, ``n_passes``, ``minvalperbin``; empty when leveling
    fails) and a note: the ``prepare_snr`` record plus day counts and the track minimum used, or ``error``.
    SNR and phase failures are raised. gnssrefl output goes to ``log``. With ``passes_dir``, the successful
    run's per-pass phase (gnssrefl ``raw.phase``) is saved there as ``<site>_passes.csv``.
    """
    log = log or io.StringIO()
    with redirect_stdout(log), redirect_stderr(log):
        note = prepare_snr(site, networks, days, cache_dir, refl_code, workers, translator, (frequency,))
        used = prepare_phase(site, days, refl_code, settings, frequency)
    note["days_with_phase_inputs"] = len(used)
    raw_phase = Path(refl_code) / "Files" / station_id(site) / "raw.phase"
    for minval in dict.fromkeys([settings.minvalperbin, fallback_minvalperbin or settings.minvalperbin]):
        raw_phase.unlink(missing_ok=True)   # gnssrefl appends every attempt; keep only this one's passes
        buffer = io.StringIO()
        try:
            with redirect_stdout(buffer), redirect_stderr(buffer):
                vwc = level_vwc(site, used, refl_code, replace(settings, minvalperbin=minval), frequency)
        except RuntimeError as error:
            log.write(buffer.getvalue())
            lines = [line.strip() for line in buffer.getvalue().splitlines() if line.strip()]
            note["error"] = f"{error}; gnssrefl: {lines[-2] if len(lines) > 1 else ''}".strip()
            if too_few_tracks(buffer.getvalue()):
                continue
            return pd.DataFrame(), note
        log.write(buffer.getvalue())
        note.pop("error", None)
        note.update(minvalperbin=minval, days_with_vwc=int(len(vwc)))
        spread = daily_se(read_passes(output_paths(site, refl_code, frequency)["passes"]))
        vwc = vwc.join(spread[["vwc_se_m3_m3", "n_passes"]], on="date")
        if passes_dir is not None and raw_phase.exists():
            passes_dir.mkdir(parents=True, exist_ok=True)
            read_raw_phase(raw_phase).to_csv(passes_dir / f"{site}_passes.csv", index=False)
        return vwc.assign(minvalperbin=minval), note
    return pd.DataFrame(), note


def settings_record(settings: VwcSettings) -> dict:
    """JSON-ready settings for provenance."""
    return {**asdict(settings), "level_doys": list(settings.level_doys)}
