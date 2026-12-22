"""Shared style and helpers for the East Bay Hills figures: static maps (NAD83 / UTM 10N, EPSG:26910) and
soil-moisture time series.

Map helpers draw the land context (Census 2023 1:500k California boundary, shoreline-clipped), the padded
frame and a 10 km scale bar with north arrow; time-series helpers style panels and the monthly PST axis.
The figures themselves are drawn by the ``scripts/east_bay_*`` entry points.
"""

import geopandas as gpd
import matplotlib

matplotlib.use('Agg')
import matplotlib.dates as mdates
import matplotlib.patheffects as effects
from matplotlib.colors import to_rgb
from matplotlib.patches import Rectangle

CRS = 'EPSG:26910'
INK = '#1f1f1f'
MUTED = '#6b6b6b'
WATER = '#dfe8ee'
LAND = '#f4f2ee'
CATCHMENT = '#d9d4c9'
SENSOR_COLORS = {'probe': '#f47230', 'gnss': '#257de0'}  # categorical slots 2 and 1 (validated)
SENSOR_MARKERS = {'probe': '^', 'gnss': 'o'}
HALO = [effects.withStroke(linewidth=2.2, foreground='white')]
PAD_M = 2_500   # map margin around the drawn bounds (m)


def tint(color, amount=0.55):
    """``color`` blended toward white by ``amount`` (0-1)."""
    r, g, b = to_rgb(color)
    return (r + (1 - r) * amount, g + (1 - g) * amount, b + (1 - b) * amount)


def land_polygon(census_zip, extent):
    """California land (EPSG:26910) clipped to an extent box, from the Census 1:500k state boundaries."""
    states = gpd.read_file(f'zip://{census_zip}')
    land = states[states['STUSPS'] == 'CA'].to_crs(CRS)
    return land.clip(extent)


def frame(ax, bounds):
    """Equal-aspect map frame around ``bounds`` (m) padded by ``PAD_M``, without ticks."""
    xmin, ymin, xmax, ymax = bounds
    ax.set_xlim(xmin - PAD_M, xmax + PAD_M)
    ax.set_ylim(ymin - PAD_M, ymax + PAD_M)
    ax.set_aspect('equal')
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_xlabel('')
    ax.set_ylabel('')
    for spine in ax.spines.values():
        spine.set_color(MUTED)
        spine.set_linewidth(0.6)


def scale_and_north(ax, color=INK):
    """10 km two-segment scale bar and a north arrow (UTM grid north) in the lower left."""
    x0, x1 = ax.get_xlim()
    y0, y1 = ax.get_ylim()
    sx, sy = x0 + 0.05 * (x1 - x0), y0 + 0.04 * (y1 - y0)
    height = 0.008 * (y1 - y0)
    for i, face in enumerate(('white', color)):
        ax.add_patch(Rectangle((sx + i * 5_000, sy), 5_000, height, facecolor=face, edgecolor=color, lw=0.8))
    for km in (0, 5, 10):
        ax.text(sx + km * 1_000, sy + 2.2 * height, str(km), ha='center', va='bottom', fontsize=7.5, color=color)
    ax.text(sx + 10_000 + 600, sy + height / 2, 'km', ha='left', va='center', fontsize=7.5, color=color)
    ax.annotate('N', xy=(sx + 1_500, sy + 0.12 * (y1 - y0)), xytext=(sx + 1_500, sy + 0.06 * (y1 - y0)),
                ha='center', va='top', fontsize=9, fontweight='bold', color=color,
                arrowprops=dict(arrowstyle='-|>', color=color, lw=1.2))


def style(ax):
    """Recessive grid and spines shared by the time-series panels."""
    ax.grid(axis='y', color='#e6e6e6', lw=0.6, zorder=0.5)
    ax.tick_params(colors=MUTED, labelcolor=INK, labelsize=8.5)
    for side in ('top', 'right'):
        ax.spines[side].set_visible(False)
    for side in ('left', 'bottom'):
        ax.spines[side].set_color('#b5b5b5')


def time_axis(ax, start, end):
    """Monthly PST date ticks on the shared x axis."""
    ax.set_xlim(start, end)
    ax.xaxis.set_major_locator(mdates.MonthLocator())
    ax.xaxis.set_major_formatter(mdates.DateFormatter('%Y-%m'))
    ax.set_xlabel('PST (UTC−8)', color=MUTED, fontsize=8.5)
