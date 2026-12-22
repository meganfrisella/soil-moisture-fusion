"""Figures for the East Bay Hills catchments: static maps (NAD83 / UTM 10N, EPSG:26910) and soil-moisture time series.

``sites_map``: the ten catchments (Thomas et al., 2019, Fig. 1b codes), with
in-situ soil-moisture probes (triangles; fill marks status: filled = current, hollow = historical,
pale = unknown) and current GNSS sites (circles; with screening, only those passing the GNSS-IR screen)
within the 5 km study-region buffer (it sets the map extent but is not drawn). Every shown site is
labelled; every site, shown or not, is in sites.csv.
``probe_network_map``: the USGS BALT network and nearby soil-moisture probes over WBD HUC-12 outlines.
``nisar_grid_map``: Thomas et al. (2019) Fig. 2c style, with the NISAR SME2
200 m EASE-Grid 2.0 cell edges clipped to the catchments, plus a zoom inset.
Land context is the Census 2023 1:500k California boundary (shoreline-clipped).
``site_moisture_figure``: SMAP L4, GNSS-IR and NISAR SME2 at one GNSS site, with rain (WY2026 figure).
``saturation_figure``: Thomas et al. (2019) Fig. 6a for WY2017 (ground BALT1 and SMAP L4 soil
saturation over the SL catchment, PST) with panels of daily GNSS soil moisture and BALT1 rain.
"""

import geopandas as gpd
import numpy as np
import pandas as pd
import matplotlib

matplotlib.use('Agg')
import matplotlib.dates as mdates
import matplotlib.patheffects as effects
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgb
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle
from shapely.geometry import box

from east_bay.nisar_grid import POSTING_M, grid_lines

CRS = 'EPSG:26910'
INK = '#1f1f1f'
MUTED = '#6b6b6b'
WATER = '#dfe8ee'
LAND = '#f4f2ee'
CATCHMENT = '#d9d4c9'
SENSOR_COLORS = {'probe': '#f47230', 'gnss': '#257de0'}  # categorical slots 2 and 1 (validated)
SENSOR_MARKERS = {'probe': '^', 'gnss': 'o'}
# Map groups (``map_group`` column) drawn, in legend order: (sensor, group) -> (legend label, fill style).
# Other groups (historical GNSS sites, current ones failing the GNSS-IR screen) are not drawn.
GROUPS = {
    ('probe', 'current'): ('Current in-situ soil-moisture probe', 'filled'),
    ('probe', 'historical'): ('Historical in-situ soil-moisture probe', 'hollow'),
    ('probe', 'unknown'): ('In-situ soil-moisture probe', 'pale'),
    ('gnss', 'current'): ('Current GNSS site', 'filled'),   # without screening
    ('gnss', 'pass'): ('Current GNSS site', 'filled'),
}
HALO = [effects.withStroke(linewidth=2.2, foreground='white')]
PAD_M = 2_500
# Catchment-label nudges (metres east, north) away from site labels.
LABEL_OFFSETS = {'DC': (1_800, -2_000)}
# Site-label offsets (points east, north) where the default (5, 4) collides; negative east = right-aligned.
SITE_LABEL_OFFSETS = {'ROCP': (-5, 5)}


def tint(color, amount=0.55):
    """``color`` blended toward white by ``amount`` (0-1)."""
    r, g, b = to_rgb(color)
    return (r + (1 - r) * amount, g + (1 - g) * amount, b + (1 - b) * amount)


def land_polygon(census_zip, extent):
    """California land (EPSG:26910) clipped to an extent box, from the Census 1:500k state boundaries."""
    states = gpd.read_file(f'zip://{census_zip}')
    land = states[states['STUSPS'] == 'CA'].to_crs(CRS)
    return land.clip(extent)


def _frame(ax, bounds):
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


def _scale_and_north(ax, color=INK):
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


def _catchment_labels(ax, catchments, color=INK, halo=HALO):
    for code, geometry in zip(catchments['code'], catchments.geometry):
        point = geometry.representative_point()
        dx, dy = LABEL_OFFSETS.get(code, (0, 0))
        ax.text(point.x + dx, point.y + dy, code, ha='center', va='center', fontsize=10, fontweight='bold',
                color=color, path_effects=halo)


def sites_map(catchments, region, sites, census_zip, path, as_of, buffer_km, screened=False, gnss=True):
    """Write the catchment map with probes and GNSS sites (``sites``: GeoDataFrame in EPSG:26910 with ``map_group``).

    Only ``GROUPS`` are drawn; with ``screened``, the GNSS sites are the current ones passing the GNSS-IR screen.
    With ``gnss=False`` only the in-situ probes are drawn.
    """
    if not gnss:
        sites = sites[sites['sensor'] == 'probe']
    fig, ax = plt.subplots(figsize=(7.6, 8.6))
    ax.set_facecolor(WATER)
    bounds = region.bounds
    _frame(ax, bounds)
    extent = box(*ax.get_xlim()[:1], ax.get_ylim()[0], ax.get_xlim()[1], ax.get_ylim()[1])
    land_polygon(census_zip, extent).plot(ax=ax, color=LAND, edgecolor='#b9c6cf', linewidth=0.5, zorder=1)
    catchments.plot(ax=ax, facecolor=CATCHMENT, edgecolor=INK, linewidth=0.9, alpha=0.9, zorder=3)
    _catchment_labels(ax, catchments)

    handles = []
    for (sensor, group), (label, fill) in GROUPS.items():
        subset = sites[(sites['sensor'] == sensor) & (sites['map_group'] == group)]
        if subset.empty:
            continue
        color = SENSOR_COLORS[sensor]
        face = {'filled': color, 'hollow': 'white', 'pale': tint(color)}[fill]
        edge = INK if fill == 'filled' else color
        size = (70 if sensor == 'probe' else 34) * (2.0 if fill == 'hollow' else 1.0)
        ax.scatter(subset.geometry.x, subset.geometry.y, s=size, marker=SENSOR_MARKERS[sensor], facecolor=face,
                   edgecolor=edge, linewidth=1.0, zorder={'hollow': 4, 'pale': 5, 'filled': 6}[fill] + (sensor == 'probe'))
        handles.append(Line2D([], [], linestyle='none', marker=SENSOR_MARKERS[sensor],
                              markersize=8 if sensor == 'probe' else 6.5, markerfacecolor=face,
                              markeredgecolor=edge,
                              label=f'{label} ({len(subset)})' if sensor == 'gnss' else label))
    shown = sites[[(s, g) in GROUPS for s, g in zip(sites['sensor'], sites['map_group'])]]
    for site in shown.itertuples():
        name = site.id.split('.')[-1] if site.sensor == 'probe' else site.id
        offset = SITE_LABEL_OFFSETS.get(name, (5, 4))
        ax.annotate(name, (site.geometry.x, site.geometry.y), xytext=offset, textcoords='offset points',
                    ha='right' if offset[0] < 0 else 'left',
                    fontsize=10 if site.sensor == 'gnss' else 11, fontweight='bold' if site.sensor == 'probe' else 'normal',
                    color=INK, path_effects=HALO, zorder=7)

    handles.append(Patch(facecolor=CATCHMENT, edgecolor=INK, label='Focus catchment (Thomas et al., 2019)'))
    ax.legend(handles=handles, loc='lower left', bbox_to_anchor=(0.01, 0.15), fontsize=10, frameon=True,
              framealpha=0.95, edgecolor='#cccccc', borderpad=0.5, labelspacing=0.35, handletextpad=0.6)
    _scale_and_north(ax)
    ax.set_xlabel('')
    ax.set_ylabel('')
    ax.set_title('East Bay Hills focus catchments: in-situ soil-moisture probes' + (' and GNSS sites' if gnss else ''),
                 fontsize=10.5, loc='left', color=INK)
    if gnss:
        note = (f'NAD83 / UTM zone 10N. Current = record within 365 days of {as_of} (NISAR SME2 era) or NCN '
                '"Operational"; historical GNSS sites not shown.\n'
                + ('Only GNSS sites passing the GNSS-IR screen are shown.\n' if screened else '')
                + 'Catchments: Corbett & Collins (2023), doi:10.5066/P98MVEGI. Sites: ISMN, USGS BALT, NRCS AWDB, '
                'USCRN, AmeriFlux, USGS Water Data,\nNOAA NCN, EarthScope GAGE, Nevada Geodetic Laboratory (sites '
                f'within {buffer_km:g} km of the catchments; all in sites.csv).')
    else:
        note = ('NAD83 / UTM zone 10N. Catchments: Corbett & Collins (2023), doi:10.5066/P98MVEGI.\n'
                'Probes: ISMN, USGS BALT, NRCS AWDB, USCRN, AmeriFlux, USGS Water Data (probes within '
                f'{buffer_km:g} km of the catchments; all sites in sites.csv).')
    fig.text(0.02, 0.012, note, fontsize=6.5, color=MUTED, ha='left', va='bottom')
    fig.subplots_adjust(left=0.02, right=0.98, top=0.95, bottom=0.09)
    fig.savefig(path, dpi=250)
    plt.close(fig)


PROBE_GROUP_COLORS = {'balt': '#f47230', 'other': '#257de0'}   # categorical slots 2 and 1 (validated)
PROBE_MARKERS = {'point': '^', 'cosmic-ray': 's'}
STATUS_FILL = {'current': 'filled', 'historical': 'hollow', 'unknown': 'pale'}
HUC12_EDGE = '#5e7d96'   # slate blue: the map's only boundary layer, recessive beside the probes


def probe_network_map(huc12, bounds, probes, census_zip, path, as_of, buffer_km, label_limit=40):
    """Write the BALT-network map: WBD HUC-12 outlines and soil-moisture probes over ``bounds`` (EPSG:26910 box).

    ``huc12`` (EPSG:26910) is drawn as subwatershed outlines beneath the probes.

    ``probes`` (GeoDataFrame, EPSG:26910) has ``balt`` (bool), ``sensor_type`` (point | cosmic-ray) and
    ``status``. Colour marks BALT vs other networks, marker the sensor type and fill the status (filled =
    current, hollow = historical, pale = unknown). Every probe is labelled when there are at most
    ``label_limit``; otherwise only BALT sites are.
    """
    fig, ax = plt.subplots(figsize=(8.6, 9.0))
    ax.set_facecolor(WATER)
    _frame(ax, bounds)
    extent = box(ax.get_xlim()[0], ax.get_ylim()[0], ax.get_xlim()[1], ax.get_ylim()[1])
    land_polygon(census_zip, extent).plot(ax=ax, color=LAND, edgecolor='#b9c6cf', linewidth=0.5, zorder=1)
    huc12.boundary.plot(ax=ax, color=HUC12_EDGE, linewidth=0.7, zorder=3)

    handles = []
    for group, group_label in (('balt', 'USGS BALT landslide-monitoring site'), ('other', 'Other soil-moisture probe')):
        for sensor_type, type_label in (('point', ''), ('cosmic-ray', ', cosmic-ray (COSMOS)')):
            for status, fill in STATUS_FILL.items():
                subset = probes[(probes['balt'] == (group == 'balt')) & (probes['sensor_type'] == sensor_type)
                                & (probes['status'] == status)]
                if subset.empty:
                    continue
                color = PROBE_GROUP_COLORS[group]
                face = {'filled': color, 'hollow': 'white', 'pale': tint(color)}[fill]
                edge = INK if fill == 'filled' else color
                ax.scatter(subset.geometry.x, subset.geometry.y, s=90 if group == 'balt' else 55,
                           marker=PROBE_MARKERS[sensor_type], facecolor=face, edgecolor=edge, linewidth=1.0,
                           zorder=6 if group == 'balt' else 5)
                handles.append(Line2D([], [], linestyle='none', marker=PROBE_MARKERS[sensor_type],
                                      markersize=9 if group == 'balt' else 7.5, markerfacecolor=face,
                                      markeredgecolor=edge,
                                      label=f'{group_label}{type_label}, {status} ({len(subset)})'))
    labelled = probes if len(probes) <= label_limit else probes[probes['balt']]
    right_edge = ax.get_xlim()[1] - 8_000
    for site in labelled.itertuples():
        flip = site.geometry.x > right_edge   # keep labels near the right edge inside the frame
        ax.annotate(site.label, (site.geometry.x, site.geometry.y), xytext=(-6 if flip else 6, 4),
                    textcoords='offset points', ha='right' if flip else 'left',
                    fontsize=10 if site.balt else 8, fontweight='bold' if site.balt else 'normal', color=INK,
                    path_effects=HALO, zorder=7)

    handles.append(Line2D([], [], color=HUC12_EDGE, linewidth=1.0, label='HUC-12 subwatershed (USGS WBD)'))
    ax.legend(handles=handles, loc='upper right', fontsize=8.5, frameon=True, framealpha=0.95, edgecolor='#cccccc',
              borderpad=0.5, labelspacing=0.35, handletextpad=0.6)
    _scale_and_north(ax)
    ax.set_xlabel('')
    ax.set_ylabel('')
    ax.set_title('USGS BALT landslide-monitoring network and nearby soil-moisture probes',
                 fontsize=10.5, loc='left', color=INK)
    fig.text(0.02, 0.012,
             f'NAD83 / UTM zone 10N. Area: BALT sites and the Thomas et al. (2019) East Bay catchments (not drawn), '
             f'padded {buffer_km:g} km.\nCurrent = record within 365 days of {as_of}; historical = ended earlier; '
             'unknown = no end date published. BALT status from USGS real-time plots.\n'
             '* Location estimated from a place name (±1–3 km). '
             'HUC-12: USGS Watershed Boundary Dataset '
             '(The National Map). Probe sources and coordinates: balt_network_probes.csv.',
             fontsize=6.5, color=MUTED, ha='left', va='bottom')
    fig.subplots_adjust(left=0.02, right=0.98, top=0.96, bottom=0.05)
    fig.savefig(path, dpi=250, bbox_inches='tight', pad_inches=0.15)
    plt.close(fig)


def nisar_grid_map(catchments, path, inset_centre, inset_label, cell_total, inset_half_m=1_500):
    """Write the Fig. 2c-style map of NISAR SME2 200 m cells over the catchments, with a zoom inset."""
    union = catchments.union_all()
    lines = gpd.GeoSeries([grid_lines(union, CRS)], crs=CRS)
    fig, ax = plt.subplots(figsize=(7.6, 8.6))
    _frame(ax, union.bounds)
    catchments.plot(ax=ax, facecolor='#6e6e6e', edgecolor='none', zorder=1)
    lines.plot(ax=ax, color='white', linewidth=0.12, alpha=0.9, zorder=2)
    catchments.plot(ax=ax, facecolor='none', edgecolor='black', linewidth=1.0, zorder=3)
    _catchment_labels(ax, catchments, color='white', halo=[effects.withStroke(linewidth=2.2, foreground='#333333')])

    cx, cy = inset_centre
    zoom = box(cx - inset_half_m, cy - inset_half_m, cx + inset_half_m, cy + inset_half_m)
    ax.add_patch(Rectangle((cx - inset_half_m, cy - inset_half_m), 2 * inset_half_m, 2 * inset_half_m,
                           facecolor='none', edgecolor='#f2a600', linewidth=1.4, zorder=4))
    inset = ax.inset_axes([0.68, 0.655, 0.30, 0.30])
    gpd.GeoSeries([union.intersection(zoom)], crs=CRS).plot(ax=inset, facecolor='#6e6e6e', edgecolor='none')
    gpd.GeoSeries([grid_lines(zoom, CRS).intersection(union)], crs=CRS).plot(ax=inset, color='white', linewidth=0.8)
    catchments.boundary.clip(zoom).plot(ax=inset, color='black', linewidth=1.0)
    inset.scatter([cx], [cy], marker=SENSOR_MARKERS['probe'], s=70, facecolor=SENSOR_COLORS['probe'],
                  edgecolor=INK, linewidth=0.8, zorder=5)
    inset.annotate(inset_label, (cx, cy), xytext=(6, 5), textcoords='offset points', fontsize=8,
                   fontweight='bold', color=INK, path_effects=HALO)
    inset.set_xlim(cx - inset_half_m, cx + inset_half_m)
    inset.set_ylim(cy - inset_half_m, cy + inset_half_m)
    inset.set_aspect('equal')
    inset.set_facecolor('white')
    inset.set_xticks([])
    inset.set_yticks([])
    for spine in inset.spines.values():
        spine.set_color('#f2a600')
        spine.set_linewidth(1.4)
    inset.set_xlabel('')
    inset.set_ylabel('')
    inset.set_title(f'{2 * inset_half_m / 1000:g} × {2 * inset_half_m / 1000:g} km zoom', fontsize=7.5, color=INK, pad=3)
    ax.indicate_inset_zoom(inset, edgecolor='#f2a600', linewidth=0.8, alpha=0.9)

    _scale_and_north(ax)
    ax.set_xlabel('')
    ax.set_ylabel('')
    ax.set_title('NISAR L3 SME2 200 m grid over the East Bay Hills focus catchments', fontsize=10.5, loc='left', color=INK)
    fig.text(0.02, 0.012,
             f'White lines: SME2 cell edges on EASE-Grid 2.0 (EPSG:6933), posting {POSTING_M:.3f} m = 1/45 of the '
             f'SMAP 9 km cell; {cell_total:,} cells have centres inside the catchments.\n'
             'Drawn in NAD83 / UTM zone 10N; the grid is shown, not SME2 acquisition coverage or valid retrievals.',
             fontsize=6.5, color=MUTED, ha='left', va='bottom')
    fig.subplots_adjust(left=0.02, right=0.98, top=0.95, bottom=0.07)
    fig.savefig(path, dpi=300)
    plt.close(fig)


SERIES_COLORS = {'smap': '#00b894', 'P223': '#257de0'}   # categorical slots 3 and 1 (validated)
FIG6A_COLORS = {'ground': 'black', 'smap': '#808080'}    # Thomas et al. (2019) Fig. 6a: ground black, satellite grey
FIG6A_ASPECT = 2070 / 619   # Fig. 6a panel (a) plot area, width / height


RAIN_COLOR = '#5b6b7a'   # neutral slate: rain has its own panel and axis


def _style(ax):
    """Recessive grid and spines shared by the time-series panels."""
    ax.grid(axis='y', color='#e6e6e6', lw=0.6, zorder=0.5)
    ax.tick_params(colors=MUTED, labelcolor=INK, labelsize=8.5)
    for side in ('top', 'right'):
        ax.spines[side].set_visible(False)
    for side in ('left', 'bottom'):
        ax.spines[side].set_color('#b5b5b5')


def _rain_panel(ax, rain, label):
    """Rain bars (mm/day), one per ``rain`` row spanning start..end (naive PST)."""
    rate = rain['rain_mm'] / ((rain['end'] - rain['start']) / pd.Timedelta(days=1))
    ax.bar(rain['start'], rate, width=rain['end'] - rain['start'], align='edge', zorder=3, color=RAIN_COLOR, lw=0,
           label=label)
    ax.set_ylabel('Rain (mm/day)', color=INK, fontsize=9.5)
    ax.set_ylim(bottom=0)
    ax.legend(loc='upper right', fontsize=8, frameon=True, framealpha=0.95, edgecolor='#cccccc')


def _time_axis(ax, start, end):
    """Monthly PST date ticks on the shared x axis."""
    ax.set_xlim(start, end)
    ax.xaxis.set_major_locator(mdates.MonthLocator())
    ax.xaxis.set_major_formatter(mdates.DateFormatter('%Y-%m'))
    ax.set_xlabel('PST (UTC−8)', color=MUTED, fontsize=8.5)


def saturation_figure(ground, smap, seasons, ground_span, path):
    """Thomas et al. (2019) Fig. 6a: ground and satellite soil saturation (%) on one PST time axis.

    ``ground`` and ``smap`` are % series indexed by naive PST time. ``ground_span`` is the published BALT1
    record's (start, end), PST. Line colors follow Thomas Fig. 6a.
    """
    start, end = seasons['before'][0], seasons['after'][1]
    # Plot area width:height of Thomas Fig. 6a's panel (a) (2070 x 619 px in the published figure, ~3.34)
    width, left, right, top_in, bottom_in = 11, 0.08, 0.965, 0.55, 0.9
    axes_h = width * (right - left) / FIG6A_ASPECT
    height = axes_h + top_in + bottom_in
    fig, top = plt.subplots(figsize=(width, height))
    _style(top)

    top.plot(smap.index, smap.values, color=FIG6A_COLORS['smap'], lw=1.4, zorder=3,
             label='Satellite: SMAP L4 root zone, 0–100 cm')
    top.plot(ground.index, ground.values, color=FIG6A_COLORS['ground'], lw=1.4, zorder=4,
             label='Ground: USGS BALT1, 0.25–1.40 m')
    top.set_ylim(20, 100)
    top.set_ylabel('Soil saturation (%)', color=INK, fontsize=9.5)
    gaps = [(start, ground_span[0]), (ground_span[1], end)]
    for s, e in gaps:
        top.axvspan(s, e, ymin=0, ymax=0.06, color='#ececec', lw=0, zorder=1)
    top.text(gaps[1][0] + (gaps[1][1] - gaps[1][0]) / 2, 22, 'BALT1 not published after 2017-03-31',
             ha='center', va='bottom', fontsize=8, color=MUTED, zorder=2)
    top.text(gaps[0][0] + (gaps[0][1] - gaps[0][0]) / 2, 22, 'not\npublished',
             ha='center', va='bottom', fontsize=7, color=MUTED, linespacing=0.95, zorder=2)
    # Below the spring recession, clear of both lines and the unpublished-record bar
    top.legend(loc='lower left', bbox_to_anchor=(0.5, 0.075), fontsize=8.5, frameon=True, framealpha=0.95,
               edgecolor='#cccccc')
    _time_axis(top, start, end)
    fig.suptitle('Soil moisture, San Leandro (SL) catchment, water year 2017 '
                 '(after Thomas et al., 2019, Fig. 6a)', fontsize=12, color=INK, y=0.975)
    fig.text(0.01, 0.012,
             'Ground: BALT1 array means / porosity (upslope 0.43, downslope 0.34), 3-hour PST means '
             '(doi:10.5066/F7M0449D). Satellite: SPL4SMGP v008 sm_rootzone_wetness via gaia-cli,\n'
             '9 km cells weighted by area inside SL, 3-hour means.', fontsize=7.2,
             color=MUTED, va='bottom', linespacing=1.4)
    fig.subplots_adjust(left=left, right=right, top=1 - top_in / height, bottom=bottom_in / height)
    fig.savefig(path, dpi=200, facecolor='white')
    plt.close(fig)


NISAR_COLOR = '#f47230'   # categorical slot 2 (validated with GNSS slot 1 and SMAP slot 3)


def site_moisture_figure(site, rootzone, surface, gnss, nisar, rain, start, end, labels, title, note, path):
    """Two panels on one PST axis at one GNSS site: volumetric water content (m³/m³) and rain (mm/day).

    VWC panel: SMAP L4 root zone (``rootzone``) and surface (``surface``) series, GNSS-IR daily (``gnss``:
    time_pst, vwc_m3_m3) and NISAR (``nisar``: time_pst, sm_m3m3), as lines without uncertainty. ``rain`` has start, end (naive PST) and rain_mm.
    ``labels`` maps 'rootzone', 'surface', 'gnss', 'nisar' and 'rain' to legend labels; ``note`` is the footnote.
    """
    fig, (vwc_ax, rain_ax) = plt.subplots(2, 1, figsize=(11, 7.4), sharex=True,
                                          gridspec_kw=dict(height_ratios=[1.6, 0.6], hspace=0.12))
    for ax in (vwc_ax, rain_ax):
        _style(ax)

    vwc_ax.plot(rootzone.index, rootzone.values, color=SERIES_COLORS['smap'], lw=1.6, zorder=3,
                label=labels['rootzone'])
    vwc_ax.plot(surface.index, surface.values, color=SERIES_COLORS['smap'], lw=0.9, ls=(0, (3, 1.5)), zorder=3,
                label=labels['surface'])
    rows = gnss[(gnss['time_pst'] >= start) & (gnss['time_pst'] < end)].sort_values('time_pst')
    segment = (rows['time_pst'].diff() > pd.Timedelta(days=3)).cumsum()
    for k, (_, part) in enumerate(rows.groupby(segment)):
        vwc_ax.plot(part['time_pst'], part['vwc_m3_m3'], color=SERIES_COLORS['P223'], lw=1.3, zorder=4,
                    label=labels['gnss'] if k == 0 else None)
    shown = nisar[(nisar['time_pst'] >= start) & (nisar['time_pst'] < end)]
    shown = shown.sort_values('time_pst')
    vwc_ax.plot(shown['time_pst'], shown['sm_m3m3'], color=NISAR_COLOR, lw=1.3, zorder=5, label=labels['nisar'])
    vwc_ax.set_ylabel('Volumetric water content (m³/m³)', color=INK, fontsize=9.5)
    # Headroom above the data holds the legend
    vwc_ax.set_ylim(0, max(0.45, float(np.nanmax(rows['vwc_m3_m3'].tolist() + [0]))) + 0.18)
    vwc_ax.legend(loc='upper right', fontsize=8, frameon=True, framealpha=0.95, edgecolor='#cccccc')

    _rain_panel(rain_ax, rain, labels['rain'])
    _time_axis(rain_ax, start, end)
    fig.suptitle(title, fontsize=12, color=INK, y=0.975)
    fig.text(0.01, 0.012, note, fontsize=7.2, color=MUTED, va='bottom', linespacing=1.4)
    fig.subplots_adjust(left=0.08, right=0.965, top=0.93, bottom=0.18)
    fig.savefig(path, dpi=200, facecolor='white')
    plt.close(fig)
