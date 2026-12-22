"""GNSS-IR site screening: signal, antenna, antenna height and sampling-interval checks.

Thresholds follow the gnssrefl soil-moisture documentation and gnssir defaults
(https://gnssrefl.readthedocs.io/en/latest/pages/README_vwc.html and
.../understand.html):

Signal and sampling are judged per day; a site passes when at least one sampled
day passes both (``check_days``), and antenna height uses only those days'
arcs. Sites passing on only some days are flagged with the count.

* Signal, judged on data: a day passes on L2C when GPS L2 SNR is declared, is
  non-zero on at least one L2C satellite and gnssir accepts at least
  ``MIN_PASSING_ARCS_PER_DAY`` L2C arcs (gnssrefl's VWC ``minvalperday``
  default, 10). Otherwise the day may pass on the L1 C/A fallback with as many
  accepted L1 arcs (flagged: gnssrefl VWC is validated mainly on L2C). RINEX 2
  L2 loss-of-lock indicators (gnssrefl ``check_rinex_file`` heuristic, every
  epoch) no longer decide the signal: days whose L2 on L2C satellites carries
  the anti-spoofing bit (P(Y)-like) are flagged, whatever the data show.
* Antenna: choke rings, from the RINEX ``ANT # / TYPE`` code whose IGS
  ``rcvr_ant.tab`` description contains "choke", pass. Other or unlisted
  antennas also pass but are flagged.
* Antenna height: median L2C reflector height of passing arcs over all sampled
  days within 1.0–3.0 m (gnssrefl supports sites "~1-3 meters above the soil"),
  with ``RH_TOLERANCE_M`` (0.05 m) allowed on either side (flagged when used).
* Sampling: SNR epoch interval <= 15 s, or a Nyquist maximum resolvable
  reflector height >= the 8 m upper search limit on every arc of the day. Per arc the limit is
  N λ_L2 / (4 Δsin e) for N samples spanning Δsin e within 5–25° (gnssrefl
  ``refl_zones.nyquist_simple``, used by ``max_resolve_RH``; Roesler & Larson
  2018), applied to observed SNR arcs that reach within 0.5° of e2, split at
  gaps and at physically impossible elevation jumps.

Screening gnssrefl applies itself is not repeated here: per-arc gnssir QC
(elevation span, amplitude, peak-to-noise, arc length), the per-track minimum
(``min_req_pts_track``) and the per-day track minimum (``minvalperbin``) are
enforced when ``gnss.soil_moisture`` runs gnssrefl. gnssir is run during
screening only to measure reflector height from its QC-passing arcs.

Ground surface, vegetation, snow and frozen ground are screened later.
"""

from collections import Counter
import math
import re

import numpy as np
import pandas as pd

from gnss.rinex import RinexHeader

GPS_L2_HZ = 1_227.60e6
SPEED_OF_LIGHT_M_S = 299_792_458.0
L2_WAVELENGTH_M = SPEED_OF_LIGHT_M_S / GPS_L2_HZ
GNSSIR_SETTINGS = {"e1": 5.0, "e2": 25.0, "h1": 0.5, "h2": 8.0, "peak2noise": 2.8, "ampl": 5.0, "ediff": 2.0}
RH_RANGE_M = (1.0, 3.0)
RH_TOLERANCE_M = 0.05
L2C_MIN_UNFLAGGED = 0.5
AS_MIN_FLAGGED_OTHER = 0.5
FULL_ARC_DEG = 0.5
MIN_PASSING_ARCS_PER_DAY = 10   # gnssrefl vwc_input minvalperday default
L2C_CODE, L1_CODE = 20, 1       # gnssrefl frequency codes
GPS_L1_HZ = 1_575.42e6
L1_WAVELENGTH_M = SPEED_OF_LIGHT_M_S / GPS_L1_HZ
SIGNAL_NAMES = {L2C_CODE: "L2C", L1_CODE: "L1"}
# GPS elevation rates stay below ~0.01 deg/s; faster steps are SNR-file geometry glitches.
MAX_ELEVATION_RATE_DEG_S = 0.02
MAX_INTERVAL_S = 15.0
MIN_RESOLVABLE_RH_M = GNSSIR_SETTINGS["h2"]


def parse_antenna_table(text: str) -> dict[str, str]:
    """Map IGS antenna codes (no radome) to descriptions from ``rcvr_ant.tab``."""
    table: dict[str, str] = {}
    code = None
    for line in text.splitlines():
        match = re.match(r"^\| ([^|]{20}) \|(.*)\|\s*$", line)
        if not match:
            code = None
            continue
        name, description = match[1].strip(), match[2].strip()
        if name and not name.startswith(("IGS Codes", "XXXX")):
            code = name
            table.setdefault(code, description)
        elif code and description:
            # Continuation row of the previous code's description.
            table[code] = f"{table[code]} {description}"
    return table


def is_choke_ring(antenna_type: str | None, antenna_table: dict[str, str]) -> bool | None:
    """True/False from the IGS description; None when the code is unknown."""
    if not antenna_type:
        return None
    description = antenna_table.get(antenna_type.strip())
    if description is None:
        return None
    return "choke" in description.lower()


def epoch_interval_s(snr: pd.DataFrame) -> float:
    """Median spacing (s) between consecutive epochs of the same satellite."""
    gaps = snr.sort_values(["sat", "sod"]).groupby("sat")["sod"].diff().dropna()
    gaps = gaps[gaps > 0]
    return float(gaps.median()) if len(gaps) else math.nan


def arc_nyquist_rh_m(snr: pd.DataFrame, interval_s: float,
                     e1: float = GNSSIR_SETTINGS["e1"], e2: float = GNSSIR_SETTINGS["e2"]) -> list[float]:
    """Nyquist reflector-height limit (m, L2) of every observed rising or setting arc within e1–e2.

    gnssrefl's arc definition: N samples spanning Δsin(e) give N λ / (4 Δsin(e)).
    Arcs split at gaps over twice the interval, where elevation changes
    direction, or at steps faster than ``MAX_ELEVATION_RATE_DEG_S`` (geometry
    glitches, e.g. a PRN jumping 22° in one 30 s epoch); only arcs whose highest sample is within ``FULL_ARC_DEG`` of e2
    count, as in gnssrefl's ``nyquist_simple``.
    """
    frame = snr[snr["elevation_deg"].between(e1, e2)].sort_values(["sat", "sod"])
    limits = []
    for _, sat in frame.groupby("sat"):
        elevation, sod = sat["elevation_deg"].to_numpy(), sat["sod"].to_numpy()
        step = np.sign(np.diff(elevation))
        dt = np.diff(sod)
        breaks = ((dt > 2 * interval_s) | (np.abs(np.diff(elevation)) > MAX_ELEVATION_RATE_DEG_S * dt)
                  | np.r_[False, step[1:] * step[:-1] < 0])
        for arc in np.split(np.arange(len(sat)), np.flatnonzero(breaks) + 1):
            if len(arc) < 3 or elevation[arc].max() < e2 - FULL_ARC_DEG:
                continue
            span = np.sin(np.radians(elevation[arc].max())) - np.sin(np.radians(elevation[arc].min()))
            if span > 0:
                limits.append(len(arc) * L2_WAVELENGTH_M / (4 * span))
    return limits


def max_resolvable_rh_m(snr: pd.DataFrame, interval_s: float,
                        e1: float = GNSSIR_SETTINGS["e1"], e2: float = GNSSIR_SETTINGS["e2"]) -> float:
    """Worst (smallest) per-arc Nyquist reflector-height limit (m) of one SNR file; NaN without full arcs."""
    limits = arc_nyquist_rh_m(snr, interval_s, e1, e2)
    return min(limits) if limits else math.nan


def l2_tracking(counts) -> dict:
    """RINEX 2 L2 tracking verdict from ``rinex.l2_flag_counts``: 'l2c', 'l2p' or 'undetermined'."""
    l2c_total = counts[("l2c", True)] + counts[("l2c", False)]
    other_total = counts[("other", True)] + counts[("other", False)]
    unflagged = counts[("l2c", False)] / l2c_total if l2c_total else math.nan
    other_flagged = counts[("other", True)] / other_total if other_total else math.nan
    if not l2c_total or not other_total or other_flagged < AS_MIN_FLAGGED_OTHER:
        verdict = "undetermined"
    else:
        verdict = "l2c" if unflagged >= L2C_MIN_UNFLAGGED else "l2p"
    return {"verdict": verdict, "l2c_unflagged_fraction": None if math.isnan(unflagged) else round(unflagged, 3),
            "other_flagged_fraction": None if math.isnan(other_flagged) else round(other_flagged, 3)}


def l2c_satellites_with_data(snr: pd.DataFrame, l2c_satellites: list[int]) -> int:
    """Number of L2C-transmitting GPS satellites with non-zero L2 SNR in the file."""
    present = snr.loc[snr["s2"] > 0, "sat"].astype(int).unique()
    return len(set(present) & set(l2c_satellites))


def passing_arcs(arcs: pd.DataFrame) -> pd.DataFrame:
    """Arcs that pass gnssir QC."""
    return arcs[arcs["passed_gnssir_qc"].astype(bool)]


def _result(passed: bool | None, value, reason: str, flags: list[str] | None = None) -> dict:
    status = "pass" if passed else ("not_evaluated" if passed is None else "fail")
    result = {"status": status, "value": value, "reason": reason}
    if flags:
        result["flags"] = flags
    return result


def evaluate_day(header: RinexHeader, l2c_sats_with_data: int | None, interval_s: float | None,
                 max_rh_m: float | None, passing_arcs: dict[int, int] | None = None,
                 tracking: dict | None = None) -> dict:
    """Per-day signal (L2C, else L1 fallback, judged on accepted gnssir arcs) and sampling verdicts.

    ``max_rh_m`` is the L2 worst-arc Nyquist limit; it is rescaled to L1 when
    the day passes on L1. ``None`` SNR inputs mean no SNR file. ``passing_arcs``
    maps gnssrefl frequency codes to accepted arc counts.
    """
    arcs = passing_arcs or {}
    l2c_arcs, l1_arcs = arcs.get(L2C_CODE, 0), arcs.get(L1_CODE, 0)
    used = None
    if l2c_sats_with_data is None:
        reason = "no SNR file"
    elif header.l2_snr_status != "absent" and l2c_sats_with_data >= 1 and l2c_arcs >= MIN_PASSING_ARCS_PER_DAY:
        used, reason = L2C_CODE, f"L2C: {l2c_arcs} accepted arcs"
    elif l1_arcs >= MIN_PASSING_ARCS_PER_DAY:
        used, reason = L1_CODE, f"L1 fallback: {l1_arcs} accepted L1 arcs (L2C {l2c_arcs})"
    else:
        reason = f"fewer than {MIN_PASSING_ARCS_PER_DAY} accepted arcs on L2C and L1"
    limit = max_rh_m
    if used == L1_CODE and limit is not None:
        limit = limit * L1_WAVELENGTH_M / L2_WAVELENGTH_M
    if interval_s is None or math.isnan(interval_s):
        sampling = (False, "no SNR file")
    elif interval_s <= MAX_INTERVAL_S:
        sampling = (True, f"interval <= {MAX_INTERVAL_S:g} s")
    else:
        ok = limit is not None and not math.isnan(limit) and limit >= MIN_RESOLVABLE_RH_M
        sampling = (ok, f"interval > {MAX_INTERVAL_S:g} s; Nyquist RH limit {'>=' if ok else '<'} {MIN_RESOLVABLE_RH_M:g} m")
    return {"header": header, "l2c_sats_with_data": l2c_sats_with_data, "interval_s": interval_s,
            "max_rh_m": limit, "tracking": tracking, "passing_arcs": {L2C_CODE: l2c_arcs, L1_CODE: l1_arcs},
            "lli_p_y": bool(tracking and tracking["verdict"] == "l2p"),
            "signal_used": used, "signal_ok": used is not None, "signal_reason": reason,
            "sampling_ok": sampling[0], "sampling_reason": sampling[1], "passes": used is not None and sampling[0]}


def _partial(ok: int, total: int, what: str) -> list[str]:
    return [f"{what} on {ok} of {total} days with files"] if 0 < ok < total else []


def check_signal(days: list[dict]) -> dict:
    """Passes when at least one day has enough accepted L2C (or fallback L1) arcs; flags L1, partial and LLI days."""
    if not days:
        return _result(False, None, "no observation files")
    headers = [d["header"] for d in days]
    verdicts = [d["tracking"]["verdict"] for d in days if d["tracking"]]
    fractions = [d["tracking"]["l2c_unflagged_fraction"] for d in days
                 if d["tracking"] and d["tracking"]["l2c_unflagged_fraction"] is not None]
    ok = [d for d in days if d["signal_ok"]]
    by_signal = Counter(SIGNAL_NAMES[d["signal_used"]] for d in ok)
    lli = sum(d["lli_p_y"] for d in days)
    value = {"l2_snr_status": sorted({h.l2_snr_status for h in headers}),
             "l2c_codes": sorted({c for h in headers for c in h.l2c_snr_codes}),
             "days_ok": len(ok), "days_with_files": len(days), "days_by_signal": dict(sorted(by_signal.items())),
             "median_accepted_arcs": {name: float(np.median([d["passing_arcs"][code] for d in days]))
                                      for code, name in SIGNAL_NAMES.items()},
             "fail_reasons": dict(sorted(Counter(d["signal_reason"] for d in days if not d["signal_ok"]).items())),
             "rinex2_l2_tracking": dict(sorted(Counter(verdicts).items())),
             "rinex2_min_l2c_unflagged_fraction": min(fractions, default=None)}
    flags = []
    if lli:
        flags.append(f"RINEX 2 L2 anti-spoofing LLI flag (P(Y)-like) on {lli} of {len(days)} days with files")
    if not ok:
        return _result(False, value, "no day has enough accepted L2C or L1 arcs: " + "; ".join(value["fail_reasons"]), flags)
    flags = _partial(len(ok), len(days), "signal") + flags
    if by_signal.get("L1"):
        flags.append(f"L1 fallback on {by_signal['L1']} of {len(ok)} signal days")
    return _result(True, value, f"signal on {len(ok)} of {len(days)} days with files "
                                f"({', '.join(f'{k} {v}' for k, v in sorted(by_signal.items()))})", flags)


def check_antenna(headers: list[RinexHeader], antenna_table: dict[str, str]) -> dict:
    """Choke rings pass; other or IGS-unlisted antennas pass flagged."""
    if not headers:
        return _result(False, None, "no observation files")
    types = sorted({h.antenna_type or "" for h in headers})
    choke = {t: is_choke_ring(t, antenna_table) for t in types}
    value = {"antenna_types": types, "radomes": sorted({h.radome or "" for h in headers})}
    if all(choke.values()):
        return _result(True, value, "IGS description lists choke rings")
    flags = [f"non-choke-ring antenna: {t}" for t, c in choke.items() if c is False]
    flags += [f"antenna code not in IGS rcvr_ant.tab: {t or 'blank'}" for t, c in choke.items() if c is None]
    return _result(True, value, "alternate antenna accepted (flagged)", flags)


def check_antenna_height(arcs: pd.DataFrame) -> dict:
    """Median reflector height of QC-passing arcs (each passing day's signal) within ``RH_RANGE_M`` ± tolerance."""
    good = passing_arcs(arcs)
    if good.empty:
        return _result(False, None, "no passing L2C arcs")
    median = round(float(good["rh_m"].median()), 3)
    value = {"median_rh_m": median, "iqr_rh_m": [round(float(q), 3) for q in good["rh_m"].quantile([0.25, 0.75])],
             "n_arcs": int(len(good))}
    if "freq" in good:
        value["arcs_by_signal"] = {SIGNAL_NAMES.get(int(f), str(int(f))): int(n)
                                   for f, n in good["freq"].value_counts().sort_index().items()}
    lo, hi = RH_RANGE_M
    if lo <= median <= hi:
        return _result(True, value, f"median RH inside {lo}-{hi} m")
    if lo - RH_TOLERANCE_M <= median <= hi + RH_TOLERANCE_M:
        return _result(True, value, f"median RH within {RH_TOLERANCE_M} m of {lo}-{hi} m",
                       [f"median RH {median} m accepted by the {RH_TOLERANCE_M} m tolerance"])
    return _result(False, value, f"median RH outside {lo}-{hi} m (± {RH_TOLERANCE_M} m)")


def check_sampling(days: list[dict]) -> dict:
    """Passes when at least one day meets the interval or Nyquist rule (``evaluate_day``)."""
    measured = [d for d in days if d["interval_s"] is not None and not math.isnan(d["interval_s"])]
    if not measured:
        return _result(False, None, "no SNR files")
    ok = [d for d in days if d["sampling_ok"]]
    limits = [d["max_rh_m"] for d in measured if d["max_rh_m"] is not None and not math.isnan(d["max_rh_m"])]
    value = {"max_interval_s": max(d["interval_s"] for d in measured),
             "min_max_resolvable_rh_m": round(min(limits), 2) if limits else None,
             "days_ok": len(ok), "days_with_files": len(days)}
    if not ok:
        return _result(False, value, f"no day has interval <= {MAX_INTERVAL_S:g} s or Nyquist RH >= {MIN_RESOLVABLE_RH_M:g} m")
    return _result(True, value, f"interval or Nyquist rule met on {len(ok)} of {len(days)} days with files",
                   _partial(len(ok), len(days), "sampling rule met"))


def check_days(days: list[dict]) -> dict:
    """At least one day passes both the signal and sampling rules; flags sites passing on only some days."""
    passing = [d for d in days if d["passes"]]
    value = {"passing_days": len(passing), "days_with_files": len(days)}
    if not passing:
        return _result(False, value, "no day passes both the signal and sampling rules")
    return _result(True, value, f"{len(passing)} of {len(days)} days pass signal and sampling",
                   _partial(len(passing), len(days), "passes"))


def overall(checks: dict[str, dict]) -> str:
    """'pass' only when every check passes (flags do not fail a site)."""
    return "pass" if all(c["status"] == "pass" for c in checks.values()) else "fail"


def flags(checks: dict[str, dict]) -> list[str]:
    """Every check's flags, in check order."""
    return [flag for check in checks.values() for flag in check.get("flags", [])]
