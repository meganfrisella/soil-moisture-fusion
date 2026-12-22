"""NISAR SME2 soil moisture and its reported uncertainty at points, read remotely from each granule.

Product: NISAR L3 SME2 PROVISIONAL (``nisar.catalog.COLLECTION``), one HDF5 file
per frame acquisition on the 200 m EASE-Grid 2.0 (EPSG:6933). For each site the
file's 200 m cell containing the site is read: ``soilMoisture`` (m³/m³, ~0–5 cm,
the product's average of its algorithm retrievals: of the recommended ones when
any are recommended, else of all), ``soilMoistureUncertainty`` (m³/m³, the
product's own uncertainty of that average), ``retrievalQualityFlag`` (bit 0 set =
not recommended; bits 1–3 = PMI, TSR, DSG applied; kept for reference, nothing is
masked) and, from ``algorithmCandidates/<PMI|TSR|DSG>``, each algorithm's own soil
moisture, uncertainty and flag (NaN when that algorithm did not run: its group is
then absent from the file). The time is the
granule's ``zeroDopplerStartTime`` (UTC). Fill values (-9999) become NaN.

Reads: granules come from CMR (``nisar.discovery.search_box`` with a ~200 m box
around each site). Each file is signed by ASF (``gaia_cli.earthdata.signed_url``,
valid for an hour) and opened with h5py through HTTP byte ranges (``RangeFile``,
1 MiB blocks), so only the metadata and the 512 × 512 chunks holding the sites
are transferred (a few MB, against ~95 MB per file). Values are cached per
granule in ``<cache_dir>/NISAR_SME2/points/<granule>.csv`` with the site and
coordinates they were read for; a granule is read again only when a requested
site (or its coordinates) is missing from its cache.
Needs ``EARTHDATA_TOKEN`` or Earthdata credentials (``nisar.catalog.earthdata_token``).
"""

from concurrent.futures import ThreadPoolExecutor
from datetime import date
import io
import os
from pathlib import Path

import numpy as np
import pandas as pd

from nisar.geometry import FORWARD
from nisar.observations import GRID, grid_definition
from nisar.quality import ALGORITHMS

FIELDS = {"soilMoisture": "sm_m3m3", "soilMoistureUncertainty": "sm_uncertainty_m3m3",
          "retrievalQualityFlag": "retrieval_quality_flag"}
# Each algorithm's fields, under algorithmCandidates/<algorithm>/, and their columns (e.g. sm_dsg_m3m3)
ALGORITHM_FIELDS = {"soilMoisture": "sm_{}_m3m3", "soilMoistureUncertainty": "sm_uncertainty_{}_m3m3",
                    "retrievalQualityFlag": "retrieval_quality_flag_{}"}
ALGORITHM_COLUMNS = [column.format(a.lower()) for a in ALGORITHMS for column in ALGORITHM_FIELDS.values()]
FILL = -9999
BLOCK = 2**20
BOX_HALF_DEG = 0.001   # CMR search box around each site (~100–200 m)
COLUMNS = ["site", "latitude_deg", "longitude_deg", "time_utc", *FIELDS.values(), *ALGORITHM_COLUMNS, "track", "frame"]


class RangeFile(io.RawIOBase):
    """Read-only, seekable view of an HTTPS file through byte-range requests, each 1 MiB block fetched once."""

    def __init__(self, url: str, get=None):
        if get is None:
            from gaia_cli import fetch
            get = fetch.get
        self.url, self.get, self.pos, self.blocks = url, get, 0, {}
        first = self._request(0, 0)
        self.size = int(first.headers["Content-Range"].rsplit("/", 1)[1])

    def _request(self, start: int, stop: int):
        response = self.get(self.url, headers={"Range": f"bytes={start}-{stop}"})
        if response.status_code != 206:
            raise OSError(f"range request to {self.url.split('?')[0]} returned HTTP {response.status_code}")
        return response

    def _block(self, k: int) -> bytes:
        if k not in self.blocks:
            self.blocks[k] = self._request(k * BLOCK, min((k + 1) * BLOCK, self.size) - 1).content
        return self.blocks[k]

    def readable(self) -> bool:
        return True

    def seekable(self) -> bool:
        return True

    def tell(self) -> int:
        return self.pos

    def seek(self, offset: int, whence: int = io.SEEK_SET) -> int:
        self.pos = {io.SEEK_SET: 0, io.SEEK_CUR: self.pos, io.SEEK_END: self.size}[whence] + offset
        return self.pos

    def readinto(self, buffer) -> int:
        n = max(0, min(len(buffer), self.size - self.pos))
        out, filled = memoryview(buffer), 0
        while filled < n:
            k, offset = divmod(self.pos + filled, BLOCK)
            chunk = self._block(k)[offset:offset + n - filled]
            out[filled:filled + len(chunk)] = chunk
            filled += len(chunk)
        self.pos += n
        return n


def containing_cell(definition, lat: float, lon: float) -> tuple[int, int]:
    """Global EASE-Grid 2.0 (row, column) of the 200 m cell containing WGS84 (lat, lon), degrees.

    ``definition`` is ``nisar.observations.grid_definition`` of the file's grid.
    """
    dx, dy, xo, yo, _, _ = definition
    x, y = FORWARD.transform(lon, lat)
    return int(round((y - yo) / dy)), int(round((x - xo) / dx))


def acquisition_time(handle) -> pd.Timestamp:
    """An open SME2 file's ``zeroDopplerStartTime`` as a UTC timestamp."""
    when = handle["science/LSAR/identification/zeroDopplerStartTime"][()]
    return pd.Timestamp(when.decode() if isinstance(when, bytes) else str(when)).tz_localize("UTC")


def read_cells(handle, sites: dict[str, tuple[float, float]]) -> pd.DataFrame:
    """Values at each site's containing 200 m cell in an open SME2 file (NaN where the site is off the frame)."""
    grid = handle[GRID]
    definition = grid_definition(grid)
    rows, cols = definition[4], definition[5]
    when = acquisition_time(handle)
    ident = handle["science/LSAR/identification"]
    out = []
    for site, (lat, lon) in sites.items():
        row, col = containing_cell(definition, lat, lon)
        r, c = row - int(rows[0]), col - int(cols[0])
        inside = 0 <= r < len(rows) and 0 <= c < len(cols)
        record = {"site": site, "latitude_deg": lat, "longitude_deg": lon, "time_utc": when,
                  "track": int(ident["trackNumber"][()]), "frame": int(ident["frameNumber"][()])}
        fields = [(field, column) for field, column in FIELDS.items()]
        for algorithm in ALGORITHMS:
            path = f"algorithmCandidates/{algorithm}"
            fields += [(f"{path}/{field}" if path in grid else None, column.format(algorithm.lower()))
                       for field, column in ALGORITHM_FIELDS.items()]
        for field, column in fields:
            value = float(grid[field][r, c]) if inside and field is not None else np.nan
            record[column] = np.nan if value == FILL else value
        out.append(record)
    return pd.DataFrame(out, columns=COLUMNS)


def read_granule(url: str, sites: dict[str, tuple[float, float]]) -> pd.DataFrame:
    """Sign ``url`` and read the sites' cells from it through HTTP byte ranges."""
    import h5py
    from gaia_cli import earthdata

    with h5py.File(RangeFile(earthdata.signed_url(url)), "r") as handle:
        return read_cells(handle, sites)


def cached(path: Path, sites: dict[str, tuple[float, float]]) -> pd.DataFrame | None:
    """A granule's cached rows when they cover every requested site at the same coordinates and every column."""
    if not path.exists():
        return None
    table = pd.read_csv(path)
    if not set(COLUMNS) <= set(table.columns):   # written before a column was added
        return None
    have = {(s, round(a, 6), round(o, 6)) for s, a, o in table[["site", "latitude_deg", "longitude_deg"]].to_numpy()}
    return table if all((s, round(a, 6), round(o, 6)) in have for s, (a, o) in sites.items()) else None


def fetch_points(cache_dir: Path, sites: dict[str, tuple[float, float]], start: date, end: date,
                 workers: int = 8) -> pd.DataFrame:
    """Every SME2 acquisition at each site's containing 200 m cell, UTC days ``start``..``end`` (inclusive).

    Returns a long table (``COLUMNS``) with one row per site and acquisition; sites outside a granule's
    grid are dropped.
    """
    from gaia_cli import earthdata
    from nisar import discovery
    from nisar.catalog import earthdata_token

    found, covers = {}, {}
    for site, (lat, lon) in sites.items():
        box = (lon - BOX_HALF_DEG, lat - BOX_HALF_DEG, lon + BOX_HALF_DEG, lat + BOX_HALF_DEG)
        for granule in discovery.search_box(box, start.isoformat(), end.isoformat())[0]:
            found[granule.name] = granule
            covers.setdefault(granule.name, {})[site] = (lat, lon)
    folder = Path(cache_dir) / "NISAR_SME2" / "points"
    folder.mkdir(parents=True, exist_ok=True)
    path = {name: folder / f"{Path(name).stem}.csv" for name in found}
    todo = [name for name in found if cached(path[name], covers[name]) is None]
    if todo:
        os.environ.setdefault(earthdata.TOKEN, earthdata_token())

    def read_one(name):
        # Keep sites cached by earlier reads, so other site sets stay cache hits
        earlier = (pd.read_csv(path[name]) if path[name].exists() else pd.DataFrame(columns=COLUMNS))
        wanted = {**{s: (a, o) for s, a, o in earlier[["site", "latitude_deg", "longitude_deg"]].to_numpy()},
                  **covers[name]}
        table = read_granule(found[name].url, wanted)
        partial = path[name].with_suffix(".csv.part")
        table.to_csv(partial, index=False)
        partial.rename(path[name])

    with ThreadPoolExecutor(workers) as pool:
        for k, _ in enumerate(pool.map(read_one, todo), 1):
            if k % 25 == 0 or k == len(todo):
                print(f"NISAR SME2: read {k}/{len(todo)} granules", flush=True)
    frames = []
    for name in sorted(found):
        table = pd.read_csv(path[name], parse_dates=["time_utc"])
        frames.append(table[table["site"].isin(list(covers[name]))])
    out = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame(columns=COLUMNS)
    return out.sort_values(["site", "time_utc"]).reset_index(drop=True)


def daily(series: pd.DataFrame) -> pd.DataFrame:
    """Per UTC day: means of that day's acquisitions (averaged product, its reported uncertainty and each
    algorithm's soil moisture and reported uncertainty) and their count."""
    present = series.dropna(subset=["sm_m3m3"])
    grouped = present.groupby(pd.to_datetime(present["time_utc"], utc=True).dt.date)
    algorithm_columns = [f"sm{part}_{a.lower()}_m3m3" for a in ALGORITHMS for part in ("", "_uncertainty")]
    out = grouped[["sm_m3m3", "sm_uncertainty_m3m3", *algorithm_columns]].mean()
    out["n_acquisitions"] = grouped.size()
    return out.rename_axis("date")
