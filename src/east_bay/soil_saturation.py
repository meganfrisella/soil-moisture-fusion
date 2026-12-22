"""Thomas et al. (2019) Fig. 6a inputs: BALT1 ground soil saturation, SMAP L4 root-zone saturation over the
San Leandro (SL) catchment, and daily GNSS-IR soil moisture at nearby GNSS sites, for water year 2017.

Time: Thomas work in local standard time (PST = UTC−8, no daylight saving); every series here is
returned with a naive PST ``time_pst`` index. The water year is 2016-10-01 00:00 to 2017-10-01 00:00 PST.

Ground (BALT1, USGS data release doi:10.5066/F7M0449D, file ``BALT1-nov2016-mar2017-soil-moisture.csv``):
10-minute Decagon EC-5 volumetric water content (m³/m³) from the upslope array (0.25 and 0.70 m) and the
downslope array (0.30 and 1.40 m), PST, 2016-11-01 to 2017-03-31 only. The rest of WY2017 is not in
any public release. As in Thomas (Section 2.2), each array's two depths are averaged, divided by
that array's porosity, and the two saturations averaged. Thomas give the porosities (0.43 and 0.34)
without assigning them; upslope 0.43 / downslope 0.34 (the stated order) reproduces Fig. 6a's peak
(~86.5 %) and early-March level (~67.5 %); the swapped order differs by at most ~1 percentage point.
Saturation is averaged into 3-hour PST bins (00–03, 03–06, ...) stamped at their centre.

Rain (BALT1, same release, ``BALT1-nov2016-mar2017-rainfall.csv``): on-site Onset HOBO U30 tipping-bucket
10-minute totals (mm), PST, 2016-11-01 to 2017-03-31. 99999 is a missing-value code (not named in the
metadata; parts of 2016-11-03 and 2017-02-15) and becomes NaN. ``daily_rain`` sums the available values per
PST calendar day and records how many of the 144 were present (11 days are incomplete, 2016-11-30 to
2016-12-02 entirely).

Satellite (SMAP L4, SPL4SMGP v008, read through gaia-cli ``gaia_cli.datasets.smap_l4``):
``sm_rootzone_wetness``, the 0–100 cm root-zone water content as a fraction of the Catchment model's
porosity (Thomas' "satellite-based soil saturation"), 3-hour means on the 9 km EASE-Grid 2.0
(EPSG:6933). Thomas used an earlier L4_SM version (doi:10.5067/60HB8VIP2T8W); v008 is the one
archived now. The catchment value is the mean of the cells touching SL weighted by each cell's area
inside SL (EPSG:6933 is equal-area), as Thomas' Thiessen weighting; cells without data are dropped
and the weights renormalized. gaia-cli stamps each 3-hour mean at its end (UTC); here it is
restamped at its centre in PST. Staged months are cached as netCDF under ``cache_dir`` and reused
when complete. Needs ``EARTHDATA_TOKEN`` or Earthdata credentials (``nisar.catalog.earthdata_token``).

GNSS-IR (``gnss.soil_moisture``, gnssrefl defaults): daily phase-based volumetric water content
(m³/m³, ~0–5 cm, ~1000 m² footprint) per UTC day, leveled so the driest 15 % of days in DOY 180–273
of each year equal ``tmin`` (0.05 m³/m³), with gnssrefl's pass-scatter standard error. Days start on
DOY 180 of 2016 so both years have a leveling window. Absolute values carry the ``tmin`` assumption.
The signal is a ``SIGNALS`` key: ``l2c`` (default; the signal gnssrefl's phase-to-VWC slope, 1.48 %VWC
per degree from Small et al. 2016, was calibrated for) or ``l1`` (L1 C/A, the slope applied unvalidated).
In WY2017 P223 and P225 record only semi-codeless P(Y) L2 (RINEX 2 S2 with the anti-spoofing flag on
every epoch): at most 2 L2C arcs a day pass gnssir QC, against ~26–57 L1 arcs, and their L1 VWC is
anti-correlated with BALT1 (see README).

PBO H2O (``gnss.pbo_h2o``, University of Colorado release 2.5, via EarthScope): the published daily
GPS-IR soil moisture (m³/m³, ~0–5 cm, L2C, vegetation-corrected, leveled by its producers to STATSGO
residual soil moisture) and its ``vol_soil_moisture_sigma`` (m³/m³), one value per UTC day, used as is.
"""

from contextlib import redirect_stderr, redirect_stdout
from dataclasses import replace
from datetime import date
import io
import os
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr
from shapely.geometry import box

from gnss import archives, pbo_h2o, reflectometry, soil_moisture
from gnss.rinex import parse_header, read_header_text
from smap.ease2 import CELL_M

PST_OFFSET = pd.Timedelta(hours=8)          # PST = UTC − 8 h
WATER_YEAR = (pd.Timestamp('2016-10-01'), pd.Timestamp('2017-10-01'))   # PST, end exclusive
SEASONS = {'before': (WATER_YEAR[0], pd.Timestamp('2017-01-01')),       # Thomas Fig. 6, PST
           'during': (pd.Timestamp('2017-01-01'), pd.Timestamp('2017-03-01')),
           'after': (pd.Timestamp('2017-03-01'), WATER_YEAR[1])}
# Four probable landslide windows, digitized from Thomas Fig. 6a's dark red bars (PST, ±0.5 day);
# the paper gives no dates.
LANDSLIDE_WINDOWS = [(pd.Timestamp('2017-01-06 12:00'), pd.Timestamp('2017-01-12 12:00')),
                     (pd.Timestamp('2017-01-18 12:00'), pd.Timestamp('2017-01-24 00:00')),
                     (pd.Timestamp('2017-02-05 12:00'), pd.Timestamp('2017-02-12 00:00')),
                     (pd.Timestamp('2017-02-18 00:00'), pd.Timestamp('2017-02-23 12:00'))]
BIN = pd.Timedelta(hours=3)

BALT1_ITEM = '597f50bbe4b0a38ca2774b95'     # doi:10.5066/F7M0449D
BALT1_FILE = ('BALT1-nov2016-mar2017-soil-moisture.csv',
              '28%2Fda%2F30%2F28da30ea94abc65b67600aa191756f46afcd5d9d', 'd68337026c8b0a9990b5ce4bc7d2be69')
RAIN_MISSING = 99999
BALT1_RAIN_FILE = ('BALT1-nov2016-mar2017-rainfall.csv',
                   '71%2Ff1%2F4e%2F71f14e661325b7b6862fbdda71d50fa93d4d6cd4', 'd66f233b7f7c1007dc25148c3c843ffc')
BALT1_COLUMNS = ['upslope_0.25m', 'upslope_0.70m', 'downslope_0.30m', 'downslope_1.40m']
POROSITY = {'upslope': 0.43, 'downslope': 0.34}
BALT1_LATLON = (37.761508, -122.075939)   # WGS84 degrees, from the release's 2010–2016 file header

SMAP_VARIABLE = 'sm_rootzone_wetness'
SMAP_STEP = pd.Timedelta(hours=3)

GNSS_LEVEL_START = date(2016, 6, 28)        # DOY 180 of 2016, the first leveling window
GNSS_END = date(2017, 9, 30)
# Signal key -> (gnssrefl frequency code, label)
SIGNALS = {'l2c': (reflectometry.L2C_FREQUENCY, 'L2C'), 'l1': (reflectometry.L1_FREQUENCY, 'L1 C/A')}


def read_balt1(path):
    """BALT1 10-minute VWC (m³/m³) with a naive PST DatetimeIndex and ``BALT1_COLUMNS``."""
    frame = pd.read_csv(path, skiprows=2, encoding='utf-8-sig')
    if len(frame.columns) != 5 or not frame.columns[0].startswith('Date and time [PST]'):
        raise ValueError(f'{path}: unexpected BALT1 columns {list(frame.columns)}')
    frame.columns = ['time_pst', *BALT1_COLUMNS]
    frame['time_pst'] = pd.to_datetime(frame['time_pst'], format='mixed')
    return frame.set_index('time_pst').sort_index()


def read_balt1_rain(path):
    """BALT1 10-minute rainfall (mm) with a naive PST DatetimeIndex."""
    frame = pd.read_csv(path, skiprows=2, encoding='utf-8-sig')
    if len(frame.columns) != 2 or not frame.columns[0].startswith('Date and time [PST]'):
        raise ValueError(f'{path}: unexpected BALT1 rainfall columns {list(frame.columns)}')
    frame.columns = ['time_pst', 'rain_mm']
    frame['time_pst'] = pd.to_datetime(frame['time_pst'], format='mixed')
    rain = frame.set_index('time_pst').sort_index()['rain_mm']
    return rain.where(rain != RAIN_MISSING)


def daily_rain(rain_10min):
    """Per PST calendar day: rain_mm (sum of the available 10-minute values) and n_values (of 144)."""
    grouped = rain_10min.groupby(rain_10min.index.normalize())
    return pd.DataFrame({'rain_mm': grouped.sum(min_count=1), 'n_values': grouped.count()})


def ground_saturation(vwc):
    """Thomas' ground soil saturation (%): array means / porosity, averaged, in 3-hour PST bins stamped at centre."""
    arrays = [vwc[[c for c in BALT1_COLUMNS if c.startswith(name)]].mean(axis=1) / porosity
              for name, porosity in POROSITY.items()]
    saturation = pd.concat(arrays, axis=1).mean(axis=1, skipna=False) * 100
    binned = saturation.resample(BIN, origin='start_day').mean().dropna()
    binned.index = binned.index + BIN / 2
    return binned.rename('ground_saturation_pct')


def month_windows(first_day, last_day):
    """(first, last) UTC days of each calendar month overlapping [first_day, last_day], clipped to it."""
    first_day, last_day = pd.Timestamp(first_day), pd.Timestamp(last_day)
    starts = pd.date_range(first_day.to_period('M').to_timestamp(), last_day, freq='MS')
    return [(max(s, first_day), min(s + pd.offsets.MonthEnd(0), last_day)) for s in starts]


def smap_steps(first, last):
    """gaia-cli's 3-hour steps (interval ends, UTC) for a date-only window: 00:00 on ``first`` to 21:00 on ``last``."""
    return pd.date_range(first, last + pd.Timedelta(hours=21), freq=SMAP_STEP)


def stage_smap(catchment, first_day, last_day, cache_dir, loader=None, variables=(SMAP_VARIABLE,)):
    """SMAP L4 ``variables`` over ``catchment`` for the 3-hour means ending on UTC days first_day..last_day.

    Each calendar month is staged with gaia-cli (``smap_l4.load``) into
    ``<cache_dir>/<variables joined by +>_<first>_<last>.nc`` and reused when that file holds every
    3-hour step. File names do not encode the area, so use one ``cache_dir`` per area.
    Returns (Dataset, {file name: 'verified' | 'downloaded'}).
    """
    if loader is None:
        from gaia_cli.datasets import smap_l4
        from gaia_cli import earthdata
        from nisar.catalog import earthdata_token
        os.environ.setdefault(earthdata.TOKEN, earthdata_token())

        def loader(aoi, first, last):
            return smap_l4.load(aoi, first, last, variables=tuple(variables))

    cache_dir = Path(cache_dir)
    cache_dir.mkdir(parents=True, exist_ok=True)
    parts, statuses = [], {}
    for first, last in month_windows(first_day, last_day):
        expected = smap_steps(first, last)
        path = cache_dir / f'{"+".join(variables)}_{first:%Y%m%d}_{last:%Y%m%d}.nc'
        if path.exists():
            with xr.open_dataset(path) as cached:
                if pd.DatetimeIndex(cached['time'].values).equals(expected):
                    parts.append(cached.load())
                    statuses[path.name] = 'verified'
                    continue
        staged = loader(catchment, f'{first:%Y-%m-%d}', f'{last:%Y-%m-%d}')[list(variables)]
        staged = staged.sel(time=expected).compute()
        staged.attrs = {k: v for k, v in staged.attrs.items() if isinstance(v, (str, int, float))}
        tmp = path.with_suffix('.tmp.nc')
        staged.to_netcdf(tmp)
        tmp.replace(path)
        parts.append(staged)
        statuses[path.name] = 'downloaded'
        print(f'SMAP L4 staged {path.name}', flush=True)
    return xr.concat(parts, dim='time'), statuses


def point_series(data, lat, lon):
    """SMAP L4 variables at the 9 km cell containing (lat, lon), restamped from interval end (UTC) to centre (PST)."""
    from pyproj import Transformer

    x, y = Transformer.from_crs(4326, 6933, always_xy=True).transform(lon, lat)
    frame = data.sel(x=x, y=y, method='nearest').to_dataframe()[list(data.data_vars)]
    frame.index = pd.DatetimeIndex(frame.index) - SMAP_STEP / 2 - PST_OFFSET
    frame.index.name = 'time_pst'
    return frame


def cell_weights(data, catchment):
    """Area (km²) of each 9 km cell of ``data`` (EPSG:6933 centres x, y) inside ``catchment``, as a (y, x) array."""
    shape = catchment.to_crs(6933).union_all()
    half = CELL_M / 2
    areas = [[box(x - half, y - half, x + half, y + half).intersection(shape).area / 1e6
              for x in data['x'].values] for y in data['y'].values]
    return xr.DataArray(np.array(areas), dims=('y', 'x'), coords={'y': data['y'], 'x': data['x']})


def catchment_saturation(data, weights):
    """Area-weighted catchment ``SMAP_VARIABLE`` (%), restamped from interval end (UTC) to centre (PST)."""
    values = data[SMAP_VARIABLE]
    w = weights.where(values.notnull(), 0)
    mean = (values.fillna(0) * w).sum(('y', 'x')) / w.sum(('y', 'x'))
    series = mean.to_series().where(w.sum(('y', 'x')).to_series() > 0).dropna() * 100
    series.index = pd.DatetimeIndex(series.index) - SMAP_STEP / 2 - PST_OFFSET
    series.index.name = 'time_pst'
    return series.rename('smap_l4_rootzone_saturation_pct')


def in_water_year(series):
    """``series`` restricted to the PST water year."""
    return series[(series.index >= WATER_YEAR[0]) & (series.index < WATER_YEAR[1])]


def snr_observables(site, networks, day, cache_dir, workers=1):
    """GPS SNR observable types in ``site``'s RINEX on ``day`` (empty if the file has none), or None without RINEX."""
    entry = archives.fetch_products([{'id': site, 'networks': networks}], [day], cache_dir, workers)[(site, day)]
    if entry is None:
        return None
    return [t for t in parse_header(read_header_text(entry[1])).gps_obs_types if t.startswith('S')]


def gnss_vwc(sites, days, cache_dir, workers, log, signal='l2c', tmin=soil_moisture.GNSSREFL_DEFAULTS.tmin):
    """Daily GNSS-IR VWC on ``signal`` for each {site: networks}; returns (rows, notes). gnssrefl output goes to ``log``.

    ``tmin`` (m³/m³) is gnssrefl's dry floor: the mean of the driest 15 % of DOY 180–273 days is leveled to it.
    A site whose RINEX on the first and last requested days carries no SNR observables is skipped
    (gnssrefl needs S1/S2); other failures are recorded in the notes rather than raised.
    """
    frequency, label = SIGNALS[signal]
    settings = replace(soil_moisture.GNSSREFL_DEFAULTS, tmin=tmin)
    rows, notes = [], {}
    with reflectometry.gnssrefl_environment(Path(cache_dir) / 'gnssrefl') as dirs:
        for site, networks in sites.items():
            probes = {str(d): snr_observables(site, networks, d, cache_dir, workers) for d in (days[0], days[-1])}
            if not any(probes.values()):
                notes[site] = {'error': 'RINEX has no SNR observables', 'snr_observables_by_probe_day': probes}
                print(f'{site}: skipped ({notes[site]["error"]})', flush=True)
                continue
            buffer = io.StringIO()
            try:
                print(f'{site}: SNR, gnssir, phase, vwc for {len(days)} days', flush=True)
                with redirect_stdout(buffer), redirect_stderr(buffer):
                    notes[site] = soil_moisture.prepare_snr(site, networks, days, cache_dir, dirs['REFL_CODE'], workers,
                                                            frequencies=(frequency,))
                    used = soil_moisture.prepare_phase(site, days, dirs['REFL_CODE'], frequency=frequency)
                    frame = soil_moisture.level_vwc(site, used, dirs['REFL_CODE'], settings, frequency=frequency)
                    passes = soil_moisture.read_passes(
                        soil_moisture.output_paths(site, dirs['REFL_CODE'], frequency)['passes'])
            except (RuntimeError, ValueError) as error:
                notes.setdefault(site, {})['error'] = str(error)
                print(f'{site}: no VWC ({error})', flush=True)
                continue
            finally:
                log.write(buffer.getvalue())
            frame = frame.merge(soil_moisture.daily_se(passes)[['n_passes', 'vwc_se_m3_m3']],
                                left_on='date', right_index=True, how='left')
            notes[site].update(days_with_vwc=len(frame), signal=f'{label} (gnssrefl code {frequency})',
                               settings=soil_moisture.settings_record(settings))
            rows.append(frame.assign(site=site))
            print(f'{site}: {len(frame)} days with VWC', flush=True)
    columns = ['site', 'date', 'vwc_m3_m3', 'vwc_se_m3_m3', 'n_passes']
    return (pd.concat(rows, ignore_index=True)[columns] if rows else pd.DataFrame(columns=columns)), notes


def pbo_h2o_vwc(sites, cache_dir, token):
    """Published PBO H2O daily VWC for each site in ``sites``; returns (rows, notes) like ``gnss_vwc``.

    Files are cached under ``<cache_dir>/pbo_h2o`` and verified before reuse. A site without a file or
    without soil-moisture rows is recorded in the notes rather than raised.
    """
    rows, notes = [], {}
    for site in sites:
        try:
            frame = pbo_h2o.read(pbo_h2o.fetch(site, cache_dir, token))
        except (OSError, RuntimeError, ValueError) as error:
            notes[site] = {'error': f'no PBO H2O file ({error})'}
            continue
        if frame.empty:
            notes[site] = {'error': 'PBO H2O file has no soil-moisture rows'}
            continue
        lat, lon = header_latlon(pbo_h2o.fetch(site, cache_dir, token))
        notes[site] = dict(source='PBO H2O release 2.5 (EarthScope)', url=pbo_h2o.product_url(site),
                           latitude_deg=lat, longitude_deg=lon, distance_to_balt1_km=round(distance_km(
                               (lat, lon), BALT1_LATLON), 1),
                           record_utc=[str(frame['date'].min()), str(frame['date'].max())], days=len(frame))
        rows.append(frame.rename(columns={'sigma_m3_m3': 'vwc_se_m3_m3'}).assign(site=site, n_passes=np.nan))
    columns = ['site', 'date', 'vwc_m3_m3', 'vwc_se_m3_m3', 'n_passes']
    return (pd.concat(rows, ignore_index=True)[columns] if rows else pd.DataFrame(columns=columns)), notes


def header_latlon(path):
    """WGS84 latitude and longitude (degrees east, −180..180) from a PBO H2O CSV's ``(Lat Lon Ht(m))`` line."""
    for line in Path(path).read_text().splitlines():
        if '(Lat Lon Ht' in line:
            lat, lon = (float(v) for v in line.lstrip('#').split()[:2])
            return lat, (lon + 180) % 360 - 180
    raise ValueError(f'{path}: no (Lat Lon Ht(m)) header line')


def distance_km(a, b):
    """Geodesic distance (km, WGS84) between two (lat, lon) points."""
    from pyproj import Geod

    return Geod(ellps='WGS84').inv(a[1], a[0], b[1], b[0])[2] / 1000


