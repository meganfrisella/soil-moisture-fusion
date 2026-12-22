#!/usr/bin/env python3
"""Histogram of distance from each CONUS gaged basin to the nearest in-situ SM probe.

Basins are the conterminous-US GAGES-II polygons (EPSG:5070). Sensors are ISMN
point probes (COSMOS and PBO_H2O GNSS-IR excluded) whose soil moisture series
end within 365 days of the ISMN inventory snapshot. Distance is the GRS80
geodesic length (km) between the basin boundary and the nearest probe; a probe
inside the basin gives 0 km and is shown as its own bar. Each bar is stacked by
GAGES-II drainage-area class (< 9, 9–100, > 100 km², DRAIN_SQKM).

Run from the repository root after pixi install:
    pixi run python scripts/plot_basin_sensor_distance.py --output-dir site/conus_basins

GAGES-II archives (~260 MB, MD5-verified) are cached in --gagesii-dir and the
ISMN station inventory in --ismn-dir; existing files are verified and reused,
missing ones are downloaded. Writes nearest_insitu_distance.png to --output-dir.
"""

import argparse
from datetime import datetime, timedelta, timezone
from pathlib import Path
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'src'))
from basins import gagesii
from basins.proximity import nearest_sensor_km
from insitu import ismn

BIN_KM = 10
SURFACE, INK, INK_2, MUTED, GRID = '#fcfcfb', '#0b0b0b', '#52514e', '#898781', '#e1e0d9'
# Categorical slots 1–3 in ascending size order, stacked from the baseline up.
CLASS_COLORS = {'lt9': '#2a78d6', '9to100': '#eb6834', 'gt100': '#1baf7a'}


def plot(distance_km, size_keys, n_probes, as_of, output):
    """Draw the inside-basin bar plus 10 km bins of positive distances, stacked by size class."""
    size_keys = np.asarray(size_keys)
    inside_mask = distance_km == 0
    inside = int(inside_mask.sum())
    positive = distance_km[~inside_mask]
    edges = np.arange(0, np.ceil(positive.max() / BIN_KM) * BIN_KM + BIN_KM, BIN_KM)
    counts, _ = np.histogram(positive, edges)
    median = float(np.median(distance_km))
    plt.rcParams.update({'font.family': 'sans-serif', 'font.size': 10})
    fig, ax = plt.subplots(figsize=(10, 5.2), facecolor=SURFACE)
    ax.set_facecolor(SURFACE)
    gap = BIN_KM * 0.08
    inside_x = -2.2 * BIN_KM
    inside_base, base = 0, np.zeros(len(edges) - 1)
    handles = []
    for key, label in gagesii.SIZE_CLASSES:
        member = size_keys == key
        in_class = int(np.sum(member & inside_mask))
        class_counts, _ = np.histogram(distance_km[member & ~inside_mask], edges)
        style = dict(width=BIN_KM - 2 * gap, color=CLASS_COLORS[key], align='edge',
                     edgecolor=SURFACE, linewidth=0.8)
        ax.bar(inside_x, in_class, bottom=inside_base, **style)
        handles.append(ax.bar(edges[:-1] + gap, class_counts, bottom=base, **style,
                              label=f'{label} · {member.sum():,} basins, '
                                    f'median {np.median(distance_km[member]):.1f} km'))
        inside_base += in_class
        base += class_counts
    ax.annotate(f'Probe inside basin\n(0 km): {inside:,}', (inside_x + gap, inside),
                xytext=(0, 5), textcoords='offset points', ha='left', va='bottom', color=INK_2, fontsize=9)
    ax.axvline(median, color=INK_2, lw=1, ls=(0, (4, 3)))
    ax.annotate(f'Median, all basins: {median:.1f} km', (median, 0.97), xycoords=('data', 'axes fraction'),
                xytext=(5, 0), textcoords='offset points', ha='left', va='top', color=INK_2, fontsize=9)
    ticks = np.arange(0, edges[-1] + 1, 50)
    ax.set_xticks([inside_x + BIN_KM / 2, *ticks], ['inside', *[f'{t:g}' for t in ticks]])
    ax.set_xlim(inside_x - BIN_KM / 2, edges[-1] + BIN_KM / 2)
    ax.set_ylim(0, max(inside, counts.max()) * 1.2)
    legend = ax.legend(handles=handles[::-1], title='Basin drainage area (top to bottom of each bar)',
                       loc='upper right', frameon=False, fontsize=9, title_fontsize=9, alignment='left')
    plt.setp(legend.get_texts(), color=INK_2)
    legend.get_title().set_color(INK_2)
    ax.set_xlabel(f'Geodesic distance from basin boundary to nearest probe (km, {BIN_KM} km bins)', color=INK_2)
    ax.set_ylabel('Basins', color=INK_2)
    ax.grid(axis='y', color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    for side in ('top', 'right', 'left'):
        ax.spines[side].set_visible(False)
    ax.spines['bottom'].set_color('#c3c2b7')
    ax.tick_params(colors=MUTED, labelcolor=INK_2, length=0)
    since = (as_of - timedelta(days=ismn.ACTIVE_DAYS)).isoformat()
    fig.suptitle('Distance from CONUS gaged basins to the nearest in-situ soil moisture probe',
                 x=0.07, ha='left', fontsize=13, fontweight='bold', color=INK)
    ax.set_title(f'{len(distance_km):,} GAGES-II basins · {n_probes} ISMN point probes with soil moisture '
                 f'records ending on or after {since}\n'
                 f'ISMN inventory {as_of} UTC · COSMOS and GNSS-IR sites excluded',
                 loc='left', fontsize=9, color=INK_2, pad=10)
    fig.subplots_adjust(left=0.07, right=0.98, top=0.83, bottom=0.12)
    output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output, dpi=200, facecolor=SURFACE)
    plt.close(fig)


def main(argv=None):
    """Load basins and active probes, compute nearest distances and save the histogram."""
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--output-dir', type=Path, default=ROOT / 'outputs/conus_basins')
    parser.add_argument('--gagesii-dir', type=Path, default=ROOT / 'data/gagesii',
                        help='Cache for the GAGES-II ScienceBase archives')
    parser.add_argument('--ismn-dir', type=Path,
                        default=ROOT / 'data/ismn' / datetime.now(timezone.utc).date().isoformat(),
                        help='Cache for the ISMN station inventory (dated by retrieval)')
    args = parser.parse_args(argv)

    for name, state in gagesii.fetch(args.gagesii_dir).items():
        print(f'GAGES-II {name}: {state}')
    inventory, state = ismn.fetch(args.ismn_dir)
    as_of = ismn.snapshot_date(inventory)
    print(f'ISMN inventory ({as_of} UTC): {state}')
    probes = ismn.active_probes(ismn.conus_stations(inventory), as_of)
    basins = gagesii.load_basins(args.gagesii_dir)
    distance_km, _ = nearest_sensor_km([b.geometry for b in basins],
                                       [s.lon for s in probes], [s.lat for s in probes])
    output = args.output_dir / 'nearest_insitu_distance.png'
    plot(distance_km, [gagesii.size_class(b.drain_km2) for b in basins], len(probes), as_of, output)
    q25, q50, q75 = np.percentile(distance_km, [25, 50, 75])
    print(f'{len(basins)} basins, {len(probes)} active probes; probe inside basin: '
          f'{np.sum(distance_km == 0)}; geodesic km quartiles {q25:.1f} / {q50:.1f} / {q75:.1f}, '
          f'max {distance_km.max():.1f}')
    print(f'Histogram -> {output}')


if __name__ == '__main__':
    main()
