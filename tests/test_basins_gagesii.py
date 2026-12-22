"""Offline GAGES-II size classes, attribute units, boundary reading and archive verification."""

import hashlib
import io
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch
import zipfile

import shapefile

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'src'))
from basins import gagesii


def tables(staid='01234567', pet='600', ppt='120', forest='45.5', snow='20', klass='Ref', active='yes'):
    """One-gage attribute tables in the GAGES-II CSV column names."""
    return dict(
        basinid={staid: dict(STAID=staid, STANAME='Test Creek', STATE='WA', LAT_GAGE='47.0',
                             LNG_GAGE='-121.0', DRAIN_SQKM='42.0')},
        climate={staid: dict(PET=pet, PPTAVG_BASIN=ppt, SNOW_PCT_PRECIP=snow)},
        lc06_basin={staid: dict(FORESTNLCD06=forest)},
        bas_classif={staid: dict(CLASS=klass)},
        flowrec={staid: dict(ACTIVE09=active)})


def boundary_zip(path, records):
    """Write an aggregated-ecoregion style zip of square polygons (gage_id, x0, size)."""
    shp, shx, dbf = io.BytesIO(), io.BytesIO(), io.BytesIO()
    with shapefile.Writer(shp=shp, shx=shx, dbf=dbf, shapeType=shapefile.POLYGON) as writer:
        writer.field('GAGE_ID', 'C', 15)
        for gage_id, x0, size in records:
            writer.poly([[[x0, 0], [x0, size], [x0 + size, size], [x0 + size, 0], [x0, 0]]])
            writer.record(gage_id)
    with zipfile.ZipFile(path, 'w') as bundle:
        for ext, buffer in (('shp', shp), ('shx', shx), ('dbf', dbf)):
            bundle.writestr(f'{gagesii.BOUNDARY_DIR}bas_ref_all.{ext}', buffer.getvalue())


class SizeClassTests(unittest.TestCase):
    def test_boundaries_are_half_open_below_and_closed_at_100(self):
        """< 9 km² is small, 9 and 100 km² are mid, just above 100 km² is large."""
        self.assertEqual([gagesii.size_class(a) for a in (0.5, 8.999, 9, 100, 100.01)],
                         ['lt9', 'lt9', '9to100', '9to100', 'gt100'])
        self.assertEqual([k for k, _ in gagesii.SIZE_CLASSES], ['lt9', '9to100', 'gt100'])


class AttributeTests(unittest.TestCase):
    def test_units_are_converted_to_ratios_and_fractions(self):
        """Aridity = PET mm / (P cm × 10); percentages become 0–1 fractions."""
        row = gagesii.attributes(tables())['01234567']
        self.assertAlmostEqual(row['aridity'], 600 / 1200)
        self.assertAlmostEqual(row['forest_frac'], 0.455)
        self.assertAlmostEqual(row['snow_frac'], 0.20)
        self.assertTrue(row['reference'] and row['active_2009'])

    def test_non_reference_and_inactive_flags(self):
        """Non-ref class and a blank ACTIVE09 are both False."""
        row = gagesii.attributes(tables(klass='Non-ref', active=''))['01234567']
        self.assertFalse(row['reference'] or row['active_2009'])


class BoundaryTests(unittest.TestCase):
    def test_reads_requested_gages_only(self):
        """Gages absent from the attribute table are skipped; areas keep EPSG:5070 metres."""
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / 'bounds.zip'
            boundary_zip(path, [('A', 0, 3000), ('B', 10000, 1000)])
            geometries = gagesii.read_boundaries(path, {'A'})
        self.assertEqual(set(geometries), {'A'})
        self.assertAlmostEqual(geometries['A'].area, 9e6)

    def test_duplicate_boundary_fails(self):
        """Two polygons for one gage are an error rather than a silent overwrite."""
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / 'bounds.zip'
            boundary_zip(path, [('A', 0, 1000), ('A', 5000, 1000)])
            with self.assertRaises(ValueError):
                gagesii.read_boundaries(path, {'A'})


class FetchTests(unittest.TestCase):
    def test_cached_archive_is_verified_and_mismatch_rejected(self):
        """A cached file matching its MD5 is reused offline; a corrupted one raises."""
        class NoNetwork:
            def open(self, *args, **kwargs):
                raise AssertionError('network used')
        with tempfile.TemporaryDirectory() as folder:
            target = Path(folder) / 'a.zip'
            target.write_bytes(b'archive')
            good = {'a.zip': ('key', hashlib.md5(b'archive').hexdigest())}
            with patch.dict(gagesii.ARCHIVES, good, clear=True):
                self.assertEqual(gagesii.fetch(folder, opener=NoNetwork()), {'a.zip': 'validated existing'})
            with patch.dict(gagesii.ARCHIVES, {'a.zip': ('key', '0' * 32)}, clear=True):
                with self.assertRaises(ValueError):
                    gagesii.fetch(folder, opener=NoNetwork())


if __name__ == '__main__':
    unittest.main()
