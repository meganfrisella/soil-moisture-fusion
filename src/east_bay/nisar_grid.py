"""NISAR L3 SME2 200 m EASE-Grid 2.0 cell edges and cell counts over the catchments.

SME2 is posted on the global EASE-Grid 2.0 (EPSG:6933, metres) at
CELL_M / 45 = 200.179 m, nested exactly in the SMAP 9 km cells: cell edges sit at
``X_ORIGIN + k * POSTING_M`` and ``Y_ORIGIN - k * POSTING_M`` (``smap.ease2``;
a cached SME2 granule's grid origin agrees to ~0.03 m). EPSG:6933 is
cylindrical, so column edges are meridians and row edges parallels; in NAD83 /
UTM 10N they appear slightly rotated (grid convergence), so edges are densified
before reprojection. This describes the grid only, not acquisition coverage or
valid retrievals.
"""

import numpy as np
from pyproj import Transformer
import shapely
from shapely import contains_xy
from shapely.geometry import LineString, MultiLineString

from smap.ease2 import CELL_M, NISAR_SUBCELLS, X_ORIGIN, Y_ORIGIN

POSTING_M = CELL_M / NISAR_SUBCELLS
DENSIFY = 64


def reproject(geometry, source, target):
    """``geometry`` with coordinates transformed from CRS ``source`` to ``target``."""
    transformer = Transformer.from_crs(source, target, always_xy=True)
    return shapely.transform(geometry, lambda xy: np.column_stack(transformer.transform(xy[:, 0], xy[:, 1])))


def edges(lower, upper, origin, step):
    """Grid-edge coordinates ``origin + k * step`` covering [lower, upper] (step may be negative)."""
    k = np.sort([(lower - origin) / step, (upper - origin) / step])
    return origin + np.arange(np.floor(k[0]), np.ceil(k[1]) + 1) * step


def grid_lines(region, crs):
    """200 m cell edges, as one MultiLineString in ``crs``, clipped to ``region`` (a polygon in ``crs``)."""
    xmin, ymin, xmax, ymax = reproject(region.segmentize(500), crs, 'EPSG:6933').bounds
    xs = edges(xmin, xmax, X_ORIGIN, POSTING_M)
    ys = edges(ymin, ymax, Y_ORIGIN, -POSTING_M)
    along_y = np.linspace(ys.min(), ys.max(), DENSIFY)
    along_x = np.linspace(xs.min(), xs.max(), DENSIFY)
    lines = ([LineString(np.column_stack([np.full(DENSIFY, x), along_y])) for x in xs]
             + [LineString(np.column_stack([along_x, np.full(DENSIFY, y)])) for y in ys])
    return reproject(MultiLineString(lines), 'EPSG:6933', crs).intersection(region)


def cell_centres(region, crs):
    """Centres (x, y in ``crs``) of the 200 m cells whose centre falls inside ``region``."""
    xmin, ymin, xmax, ymax = reproject(region.segmentize(500), crs, 'EPSG:6933').bounds
    xs = edges(xmin, xmax, X_ORIGIN, POSTING_M)[:-1] + POSTING_M / 2
    ys = edges(ymin, ymax, Y_ORIGIN, -POSTING_M)[:-1] - POSTING_M / 2
    gx, gy = np.meshgrid(xs, ys)
    x, y = Transformer.from_crs('EPSG:6933', crs, always_xy=True).transform(gx.ravel(), gy.ravel())
    inside = contains_xy(region, x, y)
    return x[inside], y[inside]


def cell_counts(catchments):
    """Number of 200 m cells with centres inside each catchment, in catchment row order."""
    return [len(cell_centres(geometry, catchments.crs)[0]) for geometry in catchments.geometry]
