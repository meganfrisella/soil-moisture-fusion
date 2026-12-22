"""NISAR SME2 windows around a site, and the nearest 200 m cell whose retrievals are mostly recommended.

For every SME2 PROVISIONAL acquisition covering a site (CMR via ``nisar.discovery.search_box``), a square
window of the 200 m EASE-Grid 2.0 (EPSG:6933) centred on the site's containing cell (``HALF`` cells each
side; 25 = ±5 km) is read through HTTP byte ranges (``nisar.points.RangeFile``). The window holds:
``soilMoisture`` and ``soilMoistureUncertainty`` (m³/m³, ~0–5 cm), the combined ``retrievalQualityFlag``
(bit 0 set = not recommended), ``surfaceQualityFlag`` and ``ancillaryData/landCover`` (Rev C classes,
1 = tree cover). Fill values (-9999, landCover -127) and cells off the frame are NaN. The time is the
granule's ``zeroDopplerStartTime`` (UTC). Each window is cached as
``<cache_dir>/NISAR_SME2/windows/<row>_<col>_<half>/<granule>.npz`` and read again only when missing.

``nearest_mostly_recommended`` picks, among cells where more than ``min_fraction`` (default 0.5) of the
acquisitions with a value are recommended, the one nearest the site's cell (ties: more recommended
acquisitions). Needs ``EARTHDATA_TOKEN`` or Earthdata credentials (``nisar.catalog.earthdata_token``).
"""

from concurrent.futures import ThreadPoolExecutor
import os
from pathlib import Path

import numpy as np
import pandas as pd

from nisar.geometry import FORWARD
from nisar.observations import GRID, grid_definition
from nisar.points import FILL, RangeFile

HALF = 25
LAYERS = {'sm': 'soilMoisture', 'uncertainty': 'soilMoistureUncertainty', 'flag': 'retrievalQualityFlag',
          'surface_flag': 'surfaceQualityFlag', 'land_cover': 'ancillaryData/landCover'}
LAND_COVER = {1: 'tree cover', 2: 'shrubland', 3: 'grassland', 4: 'cropland', 5: 'built-up',
              6: 'bare/sparse vegetation', 7: 'snow and ice', 8: 'permanent water', 9: 'herbaceous wetland',
              10: 'mangroves', 11: 'moss and lichen'}   # Rev C spec, ancillaryData/landCover


def site_cell(handle, lat, lon):
    """Global EASE-Grid 2.0 (row, column) of the 200 m cell containing (lat, lon), from an open SME2 file."""
    dx, dy, xo, yo, _, _ = grid_definition(handle[GRID])
    x, y = FORWARD.transform(lon, lat)
    return int(round((y - yo) / dy)), int(round((x - xo) / dx))


def read_window(handle, row, col, half=HALF):
    """``LAYERS`` in the (2·half+1)² window centred on global cell (row, col) of an open SME2 file, plus its time."""
    grid = handle[GRID]
    _, _, _, _, rows, cols = grid_definition(grid)
    size = 2 * half + 1
    r0, c0 = row - half - int(rows[0]), col - half - int(cols[0])
    rs, cs = slice(max(r0, 0), min(r0 + size, len(rows))), slice(max(c0, 0), min(c0 + size, len(cols)))
    out = {}
    for key, field in LAYERS.items():
        window = np.full((size, size), np.nan)
        if rs.start < rs.stop and cs.start < cs.stop:
            values = grid[field][rs, cs].astype(float)
            values[(values == FILL) | (values == -127)] = np.nan
            window[rs.start - r0:rs.stop - r0, cs.start - c0:cs.stop - c0] = values
        out[key] = window
    when = handle['science/LSAR/identification/zeroDopplerStartTime'][()]
    out['time_utc'] = np.datetime64(pd.Timestamp(when.decode() if isinstance(when, bytes) else str(when)))
    return out


def fetch_windows(cache_dir, lat, lon, start, end, half=HALF, workers=8):
    """Windows around (lat, lon) for every SME2 acquisition on UTC days start..end; returns (stack, (row, col)).

    ``stack`` maps each ``LAYERS`` key to an (n, size, size) array and ``time_utc`` to n times, sorted by time.
    """
    import h5py
    from gaia_cli import earthdata
    from nisar import discovery
    from nisar.catalog import earthdata_token

    box = (lon - 0.001, lat - 0.001, lon + 0.001, lat + 0.001)
    granules = discovery.search_box(box, start.isoformat(), end.isoformat())[0]
    if not granules:
        raise ValueError(f'No SME2 acquisitions cover ({lat}, {lon}) from {start} to {end}')
    os.environ.setdefault(earthdata.TOKEN, earthdata_token())
    with h5py.File(RangeFile(earthdata.signed_url(granules[0].url)), 'r') as handle:
        row, col = site_cell(handle, lat, lon)
    folder = Path(cache_dir) / 'NISAR_SME2' / 'windows' / f'{row}_{col}_{half}'
    folder.mkdir(parents=True, exist_ok=True)

    def read_one(granule):
        path = folder / f'{Path(granule.name).stem}.npz'
        if not path.exists():
            with h5py.File(RangeFile(earthdata.signed_url(granule.url)), 'r') as handle:
                window = read_window(handle, row, col, half)
            partial = path.with_suffix('.part.npz')
            np.savez_compressed(partial, **window)
            partial.rename(path)
        with np.load(path) as data:
            return {key: data[key] for key in data.files}

    with ThreadPoolExecutor(workers) as pool:
        windows = list(pool.map(read_one, granules))
    windows.sort(key=lambda w: w['time_utc'])
    stack = {key: np.stack([w[key] for w in windows]) for key in [*LAYERS, 'time_utc']}
    return stack, (row, col)


def recommended_counts(stack):
    """Per cell: acquisitions with a soil-moisture value, and those of them recommended (flag bit 0 clear)."""
    valued = np.isfinite(stack['sm']) & np.isfinite(stack['flag'])
    recommended = valued & ((np.nan_to_num(stack['flag']).astype(int) & 1) == 0)
    return valued.sum(axis=0), recommended.sum(axis=0)


def nearest_mostly_recommended(stack, posting_m, min_fraction=0.5):
    """Window (row, col) offset of the nearest cell with > min_fraction recommended, and its stats; None if none."""
    valued, recommended = recommended_counts(stack)
    size = valued.shape[0]
    half = size // 2
    rr, cc = np.mgrid[-half:half + 1, -half:half + 1]
    distance = np.hypot(rr, cc) * posting_m
    ok = (valued > 0) & (recommended > min_fraction * np.maximum(valued, 1))
    if not ok.any():
        return None
    order = np.lexsort((-recommended[ok], distance[ok]))
    r, c = rr[ok][order[0]] + half, cc[ok][order[0]] + half
    land = stack['land_cover'][:, r, c]
    land = land[np.isfinite(land)]
    code = int(pd.Series(land).mode().iloc[0]) if len(land) else None
    return dict(window_row=int(r), window_col=int(c), offset_rows=int(r - half), offset_cols=int(c - half),
                distance_m=round(float(distance[r, c]), 1), acquisitions_with_value=int(valued[r, c]),
                recommended=int(recommended[r, c]), land_cover=LAND_COVER.get(code, code))


def cell_series(stack, r, c):
    """One window cell's acquisitions: time_utc, sm_m3m3, sm_uncertainty_m3m3, retrieval_quality_flag."""
    frame = pd.DataFrame(dict(time_utc=pd.to_datetime(stack['time_utc']), sm_m3m3=stack['sm'][:, r, c],
                              sm_uncertainty_m3m3=stack['uncertainty'][:, r, c],
                              retrieval_quality_flag=stack['flag'][:, r, c]))
    return frame.dropna(subset=['sm_m3m3']).reset_index(drop=True)
