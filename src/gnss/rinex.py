"""RINEX 2/3 observation-header reading for GNSS-IR screening.

Reads the header of a plain or decompressed RINEX observation file (Compact
RINEX/Hatanaka headers carry the same records after two CRINEX lines). Header
times are in the file's time system (GPS for the archives used here);
``APPROX POSITION XYZ`` is ECEF metres in the frame the operator wrote, adequate
only for refraction and geometry at metre level. ``INTERVAL`` is the nominal
sampling interval in seconds and is optional in both versions.

GPS L2C signal-strength codes are identified only from RINEX 3 observation
codes (``S2L``, ``S2X``, ``S2S``; RINEX 3.05 Table A2). RINEX 2 has a single
``S2`` field whose tracking mode (L2C or L2P/semi-codeless) is receiver
dependent, so the header alone reports it as unverified. ``l2_flag_counts``
reads the RINEX 2 observation records to settle it: receivers tracking L2
semi-codelessly set loss-of-lock-indicator bit 2 ("under anti-spoofing") on L2
(the heuristic of gnssrefl's ``check_rinex_file``).
"""

from collections import Counter
from dataclasses import dataclass, field
import gzip
from pathlib import Path

import hatanaka

L2C_SNR_CODES = ("S2L", "S2X", "S2S")


@dataclass
class RinexHeader:
    """Header fields needed by the screening."""

    version: float
    marker: str | None = None
    receiver_type: str | None = None
    antenna_type: str | None = None
    radome: str | None = None
    interval_s: float | None = None
    approx_xyz_m: tuple[float, float, float] | None = None
    gps_obs_types: list[str] = field(default_factory=list)

    @property
    def l2c_snr_codes(self) -> list[str]:
        """RINEX 3 GPS L2C signal-strength codes present in the header."""
        return [code for code in self.gps_obs_types if code in L2C_SNR_CODES]

    @property
    def l2_snr_status(self) -> str:
        """'l2c' (RINEX 3 L2C code), 'l2c_unverified' (RINEX 2 S2) or 'absent'."""
        if self.version >= 3:
            return "l2c" if self.l2c_snr_codes else "absent"
        return "l2c_unverified" if "S2" in self.gps_obs_types else "absent"


def decompress(path: Path) -> bytes:
    """Return plain RINEX bytes from a .gz/.Z/.crx/.d (Hatanaka) observation file."""
    return hatanaka.decompress(Path(path))


def read_header_text(path: Path, max_bytes: int = 200_000) -> str:
    """Read the leading header text of a gzip-compressed (Compact) RINEX file without full decompression."""
    path = Path(path)
    if path.suffix == ".gz":
        with gzip.open(path, "rb") as handle:
            head = handle.read(max_bytes)
    else:
        head = decompress(path)[:max_bytes]
    text = head.decode("ascii", errors="replace")
    end = text.find("END OF HEADER")
    if end < 0:
        raise ValueError(f"{path}: no END OF HEADER in first {max_bytes} bytes")
    return text[: text.find("\n", end) + 1]


def parse_header(text: str) -> RinexHeader:
    """Parse RINEX 2.x or 3.x observation-header records from ``text``."""
    header = None
    rinex2_types: list[str] = []
    rinex3_gps: list[str] = []
    rinex3_system = None
    for line in text.splitlines():
        label = line[60:].strip()
        body = line[:60]
        if label == "RINEX VERSION / TYPE":
            header = RinexHeader(version=float(body[:9]))
        elif header is None:
            continue
        elif label == "MARKER NAME":
            header.marker = body.strip() or None
        elif label == "REC # / TYPE / VERS":
            header.receiver_type = body[20:40].strip() or None
        elif label == "ANT # / TYPE":
            header.antenna_type = body[20:36].strip() or None
            header.radome = body[36:40].strip() or None
        elif label == "INTERVAL":
            header.interval_s = float(body[:10])
        elif label == "APPROX POSITION XYZ":
            header.approx_xyz_m = tuple(float(v) for v in body.split()[:3])
        elif label == "# / TYPES OF OBSERV":
            fields = body.split()
            rinex2_types += fields[1:] if not rinex2_types and fields and fields[0].isdigit() else fields
        elif label == "SYS / # / OBS TYPES":
            # Continuation lines start with a blank and belong to the previous system.
            if body[0] != " ":
                rinex3_system = body[0]
            if rinex3_system == "G":
                rinex3_gps += body[7:].split()
    if header is None:
        raise ValueError("Not a RINEX observation header: no RINEX VERSION / TYPE record")
    header.gps_obs_types = rinex3_gps if header.version >= 3 else rinex2_types
    return header


def l2_flag_counts(text: str, l2c_prns: set[int]) -> Counter:
    """Count RINEX 2 GPS L2 phase observations by satellite group and anti-spoofing flag.

    Only observations with a non-zero ``S2`` are counted. Keys are
    ``(group, flagged)`` with group ``"l2c"`` (PRN in ``l2c_prns``) or ``"other"``,
    and ``flagged`` True when the L2 LLI has bit 2 (value 4) set. Event records
    (epoch flag > 1) are skipped. Raises ValueError for RINEX 3 or files without
    L2 and S2 observables.
    """
    lines = text.splitlines()
    end = next(i for i, line in enumerate(lines) if line[60:].strip() == "END OF HEADER")
    header = parse_header("\n".join(lines[: end + 1]))
    if header.version >= 3:
        raise ValueError("l2_flag_counts reads RINEX 2 observation records only")
    types = header.gps_obs_types
    if "L2" not in types or "S2" not in types:
        raise ValueError("RINEX 2 file lacks L2 or S2 observables")
    per_sat_lines = (len(types) + 4) // 5
    l2, s2 = types.index("L2"), types.index("S2")
    counts: Counter = Counter()
    i = end + 1
    while i < len(lines):
        epoch = lines[i]
        if len(epoch) < 32 or not epoch[29:32].strip().isdigit():
            i += 1
            continue
        flag = int(epoch[28]) if epoch[28].strip() else 0
        n_sat = int(epoch[29:32])
        sats, i = epoch[32:68], i + 1
        if flag > 1:   # event records: n_sat counts the special lines that follow
            i += n_sat
            continue
        while len(sats.rstrip()) < 3 * n_sat and i < len(lines):
            sats += lines[i][32:68]
            i += 1
        for k in range(n_sat):
            sat = sats[3 * k: 3 * k + 3]
            record = "".join(lines[i + r].ljust(80)[:80] for r in range(per_sat_lines) if i + r < len(lines))
            i += per_sat_lines
            if sat[0] not in "G ":
                continue
            snr, phase = record[16 * s2: 16 * s2 + 14].strip(), record[16 * l2: 16 * l2 + 16]
            if not snr or float(snr) == 0 or not phase[:14].strip():
                continue
            lli = phase[14:15].strip()
            group = "l2c" if int(sat[1:]) in l2c_prns else "other"
            counts[(group, bool(lli) and int(lli) & 4 == 4)] += 1
    return counts
