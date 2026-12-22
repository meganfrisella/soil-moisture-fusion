"""Offline synthetic checks of the East Bay landslide site discovery and NISAR grid helpers."""

from datetime import date
from pathlib import Path
import sys
import unittest

import numpy as np
import pandas as pd
from shapely.geometry import box
import geopandas as gpd
import xarray as xr

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / 'scripts'), str(ROOT / 'src')]
import east_bay_balt_network_map
import east_bay_gnss_ir_config
import east_bay_build_maps
from east_bay import nisar_grid
from east_bay import sensors
from east_bay import soil_saturation
import east_bay_wy2026_figure
from east_bay import nisar_cell
from east_bay import wbd
from smap import ease2

BALT_CSV = '﻿' + '\n'.join([
    '"#U.S. Geological Survey, Landslide Hazard Program",,,',
    '#BALTX_Test,,,',
    '"#Locations:  Upslope sensors (581408, 4179752); Downslope sensors (581404, 4179746); '
    'Rain gage (581400, 4179750) [X,Y UTM Zone 10, NAD83, m]",,,',
    '#,,,',
    '"Date and time (MM/DD/YYYY hh:mm, PST)","SM1 (downslope nest, 140 cm) (m^3/m^3)",'
    '"SM2 (upslope nest, 25 cm) (m^3/m^3)",Rain (mm)',
    '12/25/2022 0:00,0.167,0.269,0',
    '12/25/2022 0:05,,0.270,0.2',
    '1/19/2023 23:55,0.170,0.300,0',
])
BOX = (-122.6, 37.4, -121.7, 38.2)


class BaltParsingTest(unittest.TestCase):
    def test_header_with_byte_order_mark(self):
        """A BOM-prefixed BALT CSV yields the mean sensor-nest point, SM columns and the PST date span."""
        parsed = sensors.parse_balt(BALT_CSV)
        self.assertEqual((parsed['x'], parsed['y']), (581406.0, 4179749.0))  # rain gauge excluded
        self.assertEqual(len(parsed['soil_moisture_columns']), 2)
        self.assertEqual((parsed['start'], parsed['end']), (date(2022, 12, 25), date(2023, 1, 19)))

    def test_missing_locations_line_rejected(self):
        """A CSV without a #Locations header cannot place the site."""
        with self.assertRaises(ValueError):
            sensors.parse_balt('Date,SM1\n12/25/2022 0:00,0.1\n')


class StatusTest(unittest.TestCase):
    def test_current_window_boundary(self):
        """Records ending exactly 365 days before the as-of date are current; one day earlier is historical."""
        as_of = date(2026, 12, 1)
        self.assertEqual(sensors.status_of(date(2025, 12, 1), as_of), 'current')
        self.assertEqual(sensors.status_of(date(2025, 11, 30), as_of), 'historical')
        self.assertEqual(sensors.status_of(None, as_of), 'unknown')


class GnssMergeTest(unittest.TestCase):
    def test_merge_priorities_and_status(self):
        """NCN coordinates win, NCN Operational overrides an old span, and NGL-only sites are flagged."""
        ncn = pd.DataFrame([dict(id='AAAA', latitude_deg=37.80001, longitude_deg=-122.2, ncn_status='Operational')])
        earthscope = pd.DataFrame([dict(id='AAAA', name='Site A', latitude_deg=37.8, longitude_deg=-122.2,
                                        networks=['NOTA Core'], start=date(2005, 1, 1), end=date(2010, 1, 1))])
        ngl = pd.DataFrame([dict(id='AAAA', latitude_deg=37.8, longitude_deg=-122.2, start=date(2004, 6, 1),
                                 end=date(2011, 1, 1)),
                            dict(id='BBBB', latitude_deg=37.7, longitude_deg=-122.1, start=date(2012, 1, 1),
                                 end=date(2018, 1, 1))])
        rows = {r['id']: r for r in sensors.gnss_sites(ncn, earthscope, ngl, date(2026, 12, 1))}
        a, b = rows['AAAA'], rows['BBBB']
        self.assertEqual((a['latitude_deg'], a['status'], a['record_start']), (37.80001, 'current', date(2004, 6, 1)))
        self.assertEqual(a['rinex_catalog'], 'NCN + EarthScope')
        self.assertEqual((b['status'], b['rinex_catalog'], b['source']), ('historical', 'NGL only', 'NGL'))

    def test_ngl_parsing_filters_box_and_wraps_longitude(self):
        """NGL rows outside the box are dropped and 0–360 longitudes become negative degrees."""
        text = ('Sta  Lat(deg)   Long(deg) Hgt(m) X Y Z Dtbeg Dtend Dtmod NumSol StaOrigName\n'
                'AAAA 37.80 237.80 10 0 0 0 2010-01-01 2026-11-01 2026-11-20 100\n'
                'BBBB 47.00 -122.0 10 0 0 0 2010-01-01 2026-11-01 2026-11-20 100\n')
        frame = sensors.parse_ngl(text, BOX)
        self.assertEqual(frame['id'].tolist(), ['AAAA'])
        self.assertAlmostEqual(frame['longitude_deg'].iloc[0], -122.2)


class NisarGridTest(unittest.TestCase):
    def test_edges_nest_in_9km_cells(self):
        """200 m edges are integer postings from the origin, and every 45th lands on a SMAP 9 km edge."""
        start = ease2.X_ORIGIN + 1000 * ease2.CELL_M - 3_000
        xs = nisar_grid.edges(start, start + 20_000, ease2.X_ORIGIN, nisar_grid.POSTING_M)
        k = np.round((xs - ease2.X_ORIGIN) / nisar_grid.POSTING_M).astype(int)
        np.testing.assert_allclose(xs, ease2.X_ORIGIN + k * nisar_grid.POSTING_M, atol=1e-6)
        nested = xs[k % ease2.NISAR_SUBCELLS == 0]
        self.assertEqual(len(nested), 2)
        np.testing.assert_allclose(nested, ease2.X_ORIGIN + (k[k % 45 == 0] // 45) * ease2.CELL_M, atol=1e-6)

    def test_cell_count_for_square(self):
        """A 2 km EPSG:6933 square aligned to the grid holds 10 × 10 cells."""
        x0 = ease2.X_ORIGIN + 50_000 * nisar_grid.POSTING_M
        y0 = ease2.Y_ORIGIN - 18_000 * nisar_grid.POSTING_M
        side = 10 * nisar_grid.POSTING_M
        x, _ = nisar_grid.cell_centres(box(x0 + 1, y0 - side + 1, x0 + side - 1, y0 - 1), 'EPSG:6933')
        self.assertEqual(len(x), 100)


class GnssIrConfigTest(unittest.TestCase):
    def test_networks_and_current_selection(self):
        """Only current GNSS rows enter the config; NCN/NOTA follow the catalogs and SOPAC is always last."""
        sites = pd.DataFrame([
            dict(sensor='gnss', id='P225', name='CullCanyon', status='current', rinex_catalog='NCN + EarthScope',
                 network='NOTA Core; PBO', source='NCN + EarthScope + NGL', latitude_deg=37.7, longitude_deg=-122.0,
                 catchment='DC', distance_to_catchments_km=0.0, record_end='2026-11-30', status_basis='x'),
            dict(sensor='gnss', id='BRI2', name='BRI2', status='current', rinex_catalog='NGL only', network='NGL',
                 source='NGL', latitude_deg=37.9, longitude_deg=-122.1, catchment=float('nan'),
                 distance_to_catchments_km=1.0, record_end='2026-11-14', status_basis='x'),
            dict(sensor='gnss', id='CHAB', name='CHAB', status='historical', rinex_catalog='NCN', network='Nucleus',
                 source='NCN', latitude_deg=37.7, longitude_deg=-122.1, catchment='LC',
                 distance_to_catchments_km=0.0, record_end='2012-12-31', status_basis='x'),
            dict(sensor='probe', id='USGS.BALT1', name='BALT1', status='unknown', rinex_catalog=None, network='USGS',
                 source='USGS', latitude_deg=37.7, longitude_deg=-122.1, catchment='SL',
                 distance_to_catchments_km=0.0, record_end='2023-01-19', status_basis='x'),
        ])
        stations = {s['id']: s for s in east_bay_gnss_ir_config.station_config(sites)['stations']}
        self.assertEqual(sorted(stations), ['BRI2', 'P225'])
        self.assertEqual(stations['P225']['networks'], ['NCN', 'NOTA', 'SOPAC'])
        self.assertEqual((stations['BRI2']['networks'], stations['BRI2']['catchment']), (['SOPAC'], None))


class CandidateConfigTest(unittest.TestCase):
    def test_passes_plus_kept_failures_with_notes(self):
        """Passing sites and --keep sites are retained; kept failures carry a note naming the failed checks."""
        check = lambda status, reason='ok', value=None: dict(status=status, reason=reason, value=value)
        passing = {'signal': check('pass', value={'l2_snr_status': ['l2c']}),
                   'antenna': check('pass'), 'antenna_height': check('pass', value={'median_rh_m': 1.2, 'n_arcs': 50}),
                   'sampling_interval': check('pass', value={'max_interval_s': 15.0})}
        failing = dict(passing, antenna=check('fail', 'not a choke-ring antenna'))
        screening = dict(sampled_days_rule='listed', stations=[
            dict(id='AAAA', overall='pass', checks=passing), dict(id='BBBB', overall='fail', checks=failing),
            dict(id='CCCC', overall='fail', checks=failing)])
        config = dict(units={}, stations=[dict(id=i, networks=['SOPAC']) for i in ('AAAA', 'BBBB', 'CCCC')])
        result = east_bay_gnss_ir_config.candidate_config(config, screening, ['BBBB'], 'screening.json')
        stations = {s['id']: s for s in result['stations']}
        self.assertEqual(sorted(stations), ['AAAA', 'BBBB'])
        self.assertNotIn('screening_note', stations['AAAA'])
        self.assertIn('antenna: not a choke-ring antenna', stations['BBBB']['screening_note'])
        self.assertEqual(stations['AAAA']['gnss_ir_screening']['median_rh_m'], 1.2)
        with self.assertRaises(ValueError):
            east_bay_gnss_ir_config.candidate_config(config, screening, ['ZZZZ'], 'screening.json')


class ApplyScreeningTest(unittest.TestCase):
    def test_current_gnss_filtered_historical_and_probes_kept(self):
        """Current GNSS sites map only if they pass or were kept; failing ones stay in the table but leave the map."""
        sites = pd.DataFrame(dict(sensor=['gnss', 'gnss', 'gnss', 'gnss', 'probe'],
                                  id=['PASS', 'KEPT', 'FAIL', 'OLD1', 'USGS.BALT1'],
                                  status=['current', 'current', 'current', 'historical', 'unknown']))
        candidates = dict(stations=[dict(id='PASS', gnss_ir_screening=dict(overall='pass')),
                                    dict(id='KEPT', gnss_ir_screening=dict(overall='fail'))])
        table, mapped = east_bay_build_maps.apply_screening(sites, candidates)
        self.assertEqual(table['gnss_ir_screening'].tolist()[:3], ['pass', 'kept, fails screen', 'fails screen'])
        self.assertEqual(mapped['id'].tolist(), ['PASS', 'KEPT', 'OLD1', 'USGS.BALT1'])
        self.assertEqual(mapped['map_group'].tolist(), ['pass', 'kept', 'historical', 'unknown'])
        unscreened, _ = east_bay_build_maps.apply_screening(sites, None)
        self.assertEqual(unscreened['map_group'].tolist(), sites['status'].tolist())



class GroundSaturationTest(unittest.TestCase):
    """BALT1 ground saturation as in Thomas et al. (2019) Section 2.2."""

    def frame(self, rows):
        index = pd.DatetimeIndex([t for t, *_ in rows], name='time_pst')
        return pd.DataFrame([v for _, *v in rows], index=index, columns=soil_saturation.BALT1_COLUMNS)

    def test_array_means_over_porosity_in_centred_bins(self):
        """Each array's depth mean is divided by its porosity, the arrays averaged and binned 00–03 PST, stamped 01:30."""
        vwc = self.frame([('2017-01-01 00:00', 0.43, 0.43, 0.34, 0.34),
                          ('2017-01-01 02:50', 0.215, 0.215, 0.17, 0.17)])
        out = soil_saturation.ground_saturation(vwc)
        self.assertEqual(list(out.index), [pd.Timestamp('2017-01-01 01:30')])
        self.assertAlmostEqual(out.iloc[0], 75.0)

    def test_missing_array_drops_the_bin(self):
        """A step missing one array's values does not count as a saturation value; empty bins are dropped."""
        vwc = self.frame([('2017-01-01 00:00', 0.43, 0.43, np.nan, np.nan),
                          ('2017-01-01 06:10', 0.43, 0.43, 0.34, 0.34)])
        out = soil_saturation.ground_saturation(vwc)
        self.assertEqual(list(out.index), [pd.Timestamp('2017-01-01 07:30')])
        self.assertAlmostEqual(out.iloc[0], 100.0)

    def test_read_balt1_parses_pst_times(self):
        """The release's two comment lines and PST header are skipped and mixed time formats parsed."""
        import tempfile
        text = ('﻿"Instrument: EC-5",,,,\n"Locations: ...",,,,\n'
                'Date and time [PST],a,b,c,d\n11/1/2016,0.236,0.212,0.287,0.128\n11/1/2016 0:10,0.1,0.2,0.3,0.4\n')
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / 'balt1.csv'
            path.write_text(text, encoding='utf-8')
            frame = soil_saturation.read_balt1(path)
        self.assertEqual(list(frame.index), [pd.Timestamp('2016-11-01 00:00'), pd.Timestamp('2016-11-01 00:10')])
        self.assertEqual(list(frame.columns), soil_saturation.BALT1_COLUMNS)


class SmapCatchmentTest(unittest.TestCase):
    """SMAP L4 staging windows, cell weights and the catchment mean."""

    def test_month_windows_clip_to_request(self):
        """Calendar months are clipped to the requested first and last UTC days."""
        windows = soil_saturation.month_windows('2016-10-15', '2016-12-02')
        self.assertEqual([(a.date().isoformat(), b.date().isoformat()) for a, b in windows],
                         [('2016-10-15', '2016-10-31'), ('2016-11-01', '2016-11-30'), ('2016-12-01', '2016-12-02')])

    def test_steps_match_gaia_cli_date_window(self):
        """A date-only window holds 3-hour means ending 00:00 on the first day through 21:00 on the last."""
        steps = soil_saturation.smap_steps(pd.Timestamp('2017-01-01'), pd.Timestamp('2017-01-02'))
        self.assertEqual((steps[0], steps[-1], len(steps)),
                         (pd.Timestamp('2017-01-01 00:00'), pd.Timestamp('2017-01-02 21:00'), 16))

    def test_area_weighted_mean_skips_missing_cells_and_restamps_to_pst(self):
        """Cells weigh by area inside the catchment, a NaN cell's weight is dropped, and time moves to PST centres."""
        cell = ease2.CELL_M
        x, y = np.array([cell / 2, 3 * cell / 2]), np.array([cell / 2])
        times = pd.DatetimeIndex(['2017-01-01 03:00', '2017-01-01 06:00'])
        values = np.array([[[0.6, 0.9]], [[0.5, np.nan]]])
        data = xr.Dataset({soil_saturation.SMAP_VARIABLE: (('time', 'y', 'x'), values)},
                          coords={'time': times, 'y': y, 'x': x})
        catchment = gpd.GeoDataFrame(geometry=[box(0, 0, 1.5 * cell, cell)], crs=6933)   # cell 1 and half of cell 2
        weights = soil_saturation.cell_weights(data, catchment)
        np.testing.assert_allclose(weights.values, [[1.0, 0.5]] * np.array(cell ** 2 / 1e6))
        out = soil_saturation.catchment_saturation(data, weights)
        self.assertEqual(list(out.index), [pd.Timestamp('2016-12-31 17:30'), pd.Timestamp('2016-12-31 20:30')])
        np.testing.assert_allclose(out.values, [70.0, 50.0])

    def test_stage_smap_reuses_complete_cache(self):
        """A cached month with every step is reused; the loader is called only for missing months."""
        import tempfile
        calls = []

        def loader(aoi, first, last):
            calls.append((first, last))
            steps = soil_saturation.smap_steps(pd.Timestamp(first), pd.Timestamp(last))
            return xr.Dataset({soil_saturation.SMAP_VARIABLE: (('time', 'y', 'x'), np.ones((len(steps), 1, 1)))},
                              coords={'time': steps, 'y': [0.0], 'x': [0.0]})

        with tempfile.TemporaryDirectory() as tmp:
            first, status = soil_saturation.stage_smap(None, '2017-01-30', '2017-02-01', tmp, loader)
            second, status2 = soil_saturation.stage_smap(None, '2017-01-30', '2017-02-01', tmp, loader)
        self.assertEqual(calls, [('2017-01-30', '2017-01-31'), ('2017-02-01', '2017-02-01')])
        self.assertEqual(set(status.values()), {'downloaded'})
        self.assertEqual(set(status2.values()), {'verified'})
        self.assertEqual(second.sizes['time'], 24)


class StudyPeriodConfigTest(unittest.TestCase):
    """WY2017 GNSS station config and screening days."""

    def test_sites_spanning_the_period_are_ordered_by_distance_to_balt1(self):
        """Any-status GNSS sites whose record spans the period are kept, nearest to BALT1 first; others drop."""
        base = dict(sensor='gnss', name='x', source='NCN', network='NCN', rinex_catalog='NCN', catchment=None,
                    distance_to_catchments_km=0.0, status='historical', status_basis='')
        rows = [dict(base, sensor='probe', id='USGS.BALT1', latitude_deg=37.76, longitude_deg=-122.08,
                     record_start='2022-12-25', record_end='2023-01-19'),
                dict(base, id='FAR', latitude_deg=37.90, longitude_deg=-122.08, record_start='2010-01-01',
                     record_end='2020-01-01'),
                dict(base, id='NEAR', latitude_deg=37.77, longitude_deg=-122.08, record_start='2015-01-01',
                     record_end='2026-11-30', status='current'),
                dict(base, id='SHORT', latitude_deg=37.76, longitude_deg=-122.07, record_start='2017-01-01',
                     record_end='2026-11-30')]
        config = east_bay_gnss_ir_config.study_period_config(pd.DataFrame(rows))
        self.assertEqual([s['id'] for s in config['stations']], ['NEAR', 'FAR'])
        self.assertAlmostEqual(config['stations'][0]['distance_to_balt1_km'], 1.11, delta=0.02)

    def test_days_are_mid_month(self):
        """Screening days are the 15th of each month of water year 2017."""
        days = east_bay_gnss_ir_config.study_period_days()
        self.assertEqual((len(days), days[0], days[-1]), (12, date(2016, 10, 15), date(2017, 9, 15)))


class PboH2oTest(unittest.TestCase):
    """Published PBO H2O series as the GNSS soil-moisture source."""

    CSV = ('# author = PBO H2O Data Portal\n# software = x\n# p226\n'
           '#    37.336775   238.174415     5.1  (Lat Lon Ht(m))\n# create_date = x\n'
           '# Date, volumetric_soil_moisture (unit="cm3 cm-3"), vol_soil_moisture_sigma (unit="cm3 cm-3")\n'
           '2016-10-01T12:00:00Z,0.072,\n2016-10-02T12:00:00Z,,\n2016-10-03T12:00:00Z,0.081,0.01\n')

    def test_header_longitude_is_wrapped_to_west_negative(self):
        """The header's 0–360° east longitude becomes −180..180°."""
        import tempfile
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / 'p226_v1.csv'
            path.write_text(self.CSV)
            lat, lon = soil_saturation.header_latlon(path)
        self.assertAlmostEqual(lat, 37.336775)
        self.assertAlmostEqual(lon, 238.174415 - 360)

    def test_rows_keep_days_with_soil_moisture_and_sigma_as_se(self):
        """Only days with soil moisture are kept; sigma becomes vwc_se_m3_m3 (NaN when blank)."""
        import tempfile
        with tempfile.TemporaryDirectory() as tmp:
            (Path(tmp) / 'pbo_h2o').mkdir()
            (Path(tmp) / 'pbo_h2o' / 'p226_v1.csv').write_text(self.CSV)
            rows, notes = soil_saturation.pbo_h2o_vwc(['P226'], Path(tmp), token=None)
        self.assertEqual([str(d) for d in rows['date']], ['2016-10-01', '2016-10-03'])
        self.assertTrue(np.isnan(rows['vwc_se_m3_m3'].iloc[0]))
        self.assertAlmostEqual(rows['vwc_se_m3_m3'].iloc[1], 0.01)
        self.assertAlmostEqual(notes['P226']['distance_to_balt1_km'], 52.1, delta=0.2)

    def test_missing_file_is_noted_not_raised(self):
        """A site whose PBO H2O file cannot be fetched is recorded with the reason."""
        import tempfile
        with tempfile.TemporaryDirectory() as tmp:
            rows, notes = soil_saturation.pbo_h2o_vwc(['P999'], Path(tmp), token=None)
        self.assertTrue(rows.empty)
        self.assertIn('no PBO H2O file', notes['P999']['error'])


class Wy2026FigureTest(unittest.TestCase):
    """WY2026 site series: NISAR quality filter and the SMAP cell at a point."""

    def test_only_recommended_nisar_values_are_kept(self):
        """Rows flagged not recommended (bit 0), missing a flag or missing a value are dropped."""
        nisar = pd.DataFrame(dict(sm_m3m3=[0.2, 0.3, np.nan, 0.25], retrieval_quality_flag=[2, 3, 2, np.nan]))
        kept = east_bay_wy2026_figure.recommended(nisar)
        self.assertEqual(kept['sm_m3m3'].tolist(), [0.2])

    def test_point_series_picks_the_containing_cell_and_restamps_to_pst(self):
        """The 9 km cell whose centre is nearest the point is returned, interval ends moved to PST centres."""
        from pyproj import Transformer
        x, y = Transformer.from_crs(4326, 6933, always_xy=True).transform(-122.1, 37.72)
        cell = ease2.CELL_M
        data = xr.Dataset({'sm_surface': (('time', 'y', 'x'), np.array([[[0.1, 0.2], [0.3, 0.4]]]))},
                          coords={'time': pd.DatetimeIndex(['2026-01-01 03:00']),
                                  'y': [y + 0.3 * cell, y - 0.7 * cell], 'x': [x - 0.7 * cell, x + 0.3 * cell]})
        out = soil_saturation.point_series(data, 37.72, -122.1)
        self.assertEqual(out['sm_surface'].tolist(), [0.2])
        self.assertEqual(list(out.index), [pd.Timestamp('2025-12-31 17:30')])


class NisarCellTest(unittest.TestCase):
    """Nearest NISAR cell with mostly recommended retrievals."""

    def stack(self, flags, sm=None):
        flags = np.asarray(flags, dtype=float)
        sm = np.full(flags.shape, 0.2) if sm is None else np.asarray(sm, dtype=float)
        n = flags.shape[0]
        return dict(flag=flags, sm=sm, uncertainty=np.full(flags.shape, 0.04), land_cover=np.full(flags.shape, 3.0),
                    surface_flag=np.zeros(flags.shape), time_utc=np.arange(n).astype('datetime64[D]'))

    def test_nearest_cell_with_majority_recommended(self):
        """The site cell (all flagged) is skipped; of two qualifying cells the nearer is chosen."""
        flags = np.ones((3, 5, 5))           # every cell not recommended
        flags[:, 2, 3] = [0, 0, 1]           # 1 cell east: 2 of 3 recommended
        flags[:, 0, 0] = [0, 0, 0]           # far corner: 3 of 3
        chosen = nisar_cell.nearest_mostly_recommended(self.stack(flags), posting_m=200.0)
        self.assertEqual((chosen['offset_rows'], chosen['offset_cols'], chosen['recommended']), (0, 1, 2))
        self.assertAlmostEqual(chosen['distance_m'], 200.0)
        self.assertEqual(chosen['land_cover'], 'grassland')

    def test_exactly_half_does_not_qualify_and_missing_values_do_not_count(self):
        """A 1-of-2 cell is not 'mostly'; acquisitions without a value are excluded from the denominator."""
        flags = np.ones((3, 3, 3))
        flags[:, 1, 2] = [0, 1, 1]
        sm = np.full((3, 3, 3), 0.2)
        sm[2, 1, 2] = np.nan                 # 1 of 2 valued acquisitions recommended
        self.assertIsNone(nisar_cell.nearest_mostly_recommended(self.stack(flags, sm), posting_m=200.0))


class RainTest(unittest.TestCase):
    """BALT1 and GHCN-Daily rain handling."""

    def test_balt1_missing_code_and_daily_counts(self):
        """99999 becomes missing; daily totals sum what is present and report how many of 144 values exist."""
        index = pd.date_range('2017-02-15', periods=144, freq='10min')
        rain = pd.Series(0.2, index=index)
        rain.iloc[:3] = soil_saturation.RAIN_MISSING
        rain = rain.where(rain != soil_saturation.RAIN_MISSING)
        daily = soil_saturation.daily_rain(rain)
        self.assertAlmostEqual(daily['rain_mm'].iloc[0], 0.2 * 141)
        self.assertEqual(daily['n_values'].iloc[0], 141)

    def test_cocorahs_days_end_at_the_morning_reading_and_multiday_totals_are_left_out(self):
        """PRCP covers the 24 h ending 07:00 on its date; MDPR-only rows and rows outside the window drop."""
        daily = pd.DataFrame(dict(date=[date(2025, 9, 30), date(2025, 10, 2), date(2025, 10, 5)],
                                  prcp_mm=[1.0, 5.0, np.nan], mdpr_mm=[np.nan, np.nan, 12.0],
                                  dapr_days=[np.nan, np.nan, 3]))
        out = east_bay_wy2026_figure.rain_periods(daily, pd.Timestamp('2025-10-01'), pd.Timestamp('2026-10-01'))
        self.assertEqual(out['end'].tolist(), [pd.Timestamp('2025-10-02 07:00')])
        self.assertEqual(out['start'].tolist(), [pd.Timestamp('2025-10-01 07:00')])
        self.assertEqual(out['rain_mm'].tolist(), [5.0])


class BaltNetworkMapTests(unittest.TestCase):
    """BALT-network probe map: manual probe rows, BALT ids, map area and same-site merging."""

    HEADER = ','.join(east_bay_balt_network_map.EXTRA_COLUMNS)

    def test_extra_probes_become_site_rows_with_provenance(self):
        """A manual row keeps its status, sensor type and coordinate source; blank dates become None."""
        import tempfile
        line = ('USGS.BALT4,BALT4,USGS LHP,USGS,37.6,-122.48,USGS web page,~100 m,point,30; 60,,,unknown,'
                'no release,https://example.org,no,approximate')
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / 'extra.csv'
            path.write_text(self.HEADER + '\n' + line + '\n')
            rows = east_bay_balt_network_map.read_extra_probes(path)
        self.assertEqual(len(rows), 1)
        r = rows[0]
        self.assertEqual((r['id'], r['status'], r['sensor_type'], r['coordinate_accuracy']),
                         ('USGS.BALT4', 'unknown', 'point', '~100 m'))
        self.assertIsNone(r['record_end'])
        self.assertIn('depths_cm: 30; 60', r['details'])

    def test_extra_probes_reject_unknown_sensor_type(self):
        """A sensor type the map cannot draw is an error, not a silently dropped site."""
        import tempfile
        line = 'X.1,x,n,p,37.6,-122.4,s,exact,neutron,,,,current,b,,,'
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / 'extra.csv'
            path.write_text(self.HEADER + '\n' + line + '\n')
            with self.assertRaises(ValueError):
                east_bay_balt_network_map.read_extra_probes(path)

    def test_balt_ids(self):
        """Only USGS.BALT<n> ids are BALT network sites."""
        self.assertEqual(east_bay_balt_network_map.is_balt(['USGS.BALT1', 'USGS.BALT12', 'USGS.BALTX', 'ISMN.BALT1']).tolist(),
                         [True, True, False, False])

    def test_map_area_pads_the_box_around_catchments_and_points(self):
        """The area spans catchments and BALT points, padded by the buffer on every side."""
        catchments = gpd.GeoDataFrame(geometry=[box(0, 0, 1_000, 1_000)], crs='EPSG:26910')
        points = gpd.GeoSeries(gpd.points_from_xy([5_000], [-2_000]), crs='EPSG:26910')
        area = east_bay_balt_network_map.map_area(catchments, points, 10_000)
        self.assertEqual(area.bounds, (-10_000, -12_000, 15_000, 11_000))

    def test_balt_status_from_realtime_plot_last_modified(self):
        """Newest Last-Modified of the two nests sets status; a missing plot (HTTP error) on both means unknown."""
        from urllib.error import HTTPError

        class Response:
            def __init__(self, modified):
                self.headers = {'Last-Modified': modified}

            def __enter__(self):
                return self

            def __exit__(self, *exc):
                return False

        stamps = {'us': 'Tue, 01 Dec 2026 17:55:00 GMT', 'ds': 'Wed, 02 Dec 2026 17:55:00 GMT'}

        def live(request, timeout):
            return Response(stamps['us' if 'VWCus' in request.full_url else 'ds'])

        def missing(request, timeout):
            raise HTTPError(request.full_url, 403, 'Forbidden', {}, None)

        status, basis = east_bay_balt_network_map.balt_realtime_status('BALT4', date(2026, 12, 2), opener=live)
        self.assertEqual(status, 'current')
        self.assertIn('2026-12-02', basis)
        self.assertEqual(east_bay_balt_network_map.balt_realtime_status('BALT9', date(2026, 12, 2), opener=missing)[0],
                         'unknown')
        old = east_bay_balt_network_map.balt_realtime_status('BALT4', date(2028, 6, 1), opener=live)[0]
        self.assertEqual(old, 'historical')

    def test_same_site_from_two_sources_is_merged_but_neighbours_are_not(self):
        """Within 250 m and different sources: one row, other id in also_listed_as; same source or far: kept."""
        frame = pd.DataFrame(dict(
            id=['ISMN.X.1', 'AmeriFlux.US-X', 'AmeriFlux.US-Y', 'AmeriFlux.US-Z'],
            source=['ISMN', 'AmeriFlux', 'AmeriFlux', 'AmeriFlux'], sensor_type='point'))
        probes = gpd.GeoDataFrame(frame, geometry=gpd.points_from_xy([0, 100, 200, 5_000], [0, 0, 0, 0]),
                                  crs='EPSG:26910')
        out = east_bay_balt_network_map.merge_same_sites(probes)
        self.assertEqual(sorted(out['id']), ['AmeriFlux.US-X', 'AmeriFlux.US-Y', 'AmeriFlux.US-Z'])
        self.assertEqual(out.set_index('id').loc['AmeriFlux.US-X', 'also_listed_as'], 'ISMN.X.1')


class WbdTests(unittest.TestCase):
    """WBD HUC-12 cache: box rounding, query and validation of cached responses."""

    def test_box_rounds_outward_to_hundredths(self):
        """Every side moves outward to the 0.01° grid, so the query covers the whole map area."""
        out = wbd.outward_box((-122.6851, 37.4512, -121.7633, 38.1449))
        self.assertEqual([round(v, 2) for v in out], [-122.69, 37.45, -121.76, 38.15])

    def test_truncated_or_fieldless_responses_are_rejected(self):
        """A response cut at the record limit, or features without huc12, never become the cache."""
        import json, tempfile
        feature = {'type': 'Feature', 'properties': {'huc12': '180500020101'}, 'geometry': None}
        with tempfile.TemporaryDirectory() as tmp:
            good = Path(tmp) / 'good.geojson'
            good.write_text(json.dumps({'type': 'FeatureCollection', 'features': [feature]}))
            wbd.validate(good)
            for bad in ({'type': 'FeatureCollection', 'features': [feature], 'exceededTransferLimit': True},
                        {'type': 'FeatureCollection', 'features': [{'type': 'Feature', 'properties': {}}]},
                        {'type': 'FeatureCollection', 'features': []}):
                path = Path(tmp) / 'bad.geojson'
                path.write_text(json.dumps(bad))
                with self.assertRaises(ValueError):
                    wbd.validate(path)


if __name__ == '__main__':
    unittest.main()
