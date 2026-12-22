"""GAGES-II conterminous-US basin boundaries and climate/land-cover attributes.

Source: USGS ScienceBase item 631405bbd34e36012efa304a (Falcone, 2011,
"GAGES-II: Geospatial Attributes of Gages for Evaluating Streamflow"). The
three archives are verified against the ScienceBase MD5 checksums; existing
files are re-verified and only missing ones are downloaded.

Data boundary (all values are basin-mean, static, with no uncertainty supplied):
  - Boundaries: NAD83 Albers polygons, parameters identical to EPSG:5070 (m).
  - ``drain_km2``: delineated drainage area, km² (GAGES-II ``DRAIN_SQKM``).
  - ``aridity``: PET / P, dimensionless (>1 water-limited). PET is Hamon (1961)
    mm/yr from 1961–1990 PRISM temperature normals; P is PRISM 800 m mean
    annual precipitation, 1971–2000, converted from cm/yr to mm/yr. The two
    climatologies cover different periods.
  - ``forest_frac``: NLCD 2006 classes 41+42+43 fraction of basin area (0–1).
  - ``snow_frac``: snow fraction of total precipitation, 1901–2000 mean, from
    McCabe and Wolock (2009) 1 km grids (0–1).
  - ``reference``: GAGES-II reference (least-disturbed) class.
  - ``active_2009``: ≥50 days of daily discharge in water year 2009. GAGES-II
    does not report current gage status.
"""

import csv
from dataclasses import dataclass
import io
from pathlib import Path
import zipfile

import shapefile
import shapely
from shapely.geometry import shape

from ingest.downloads import copy_response, md5_file, publish_file

ITEM_URL = 'https://www.sciencebase.gov/catalog/item/631405bbd34e36012efa304a'
FILE_URL = 'https://www.sciencebase.gov/catalog/file/get/631405bbd34e36012efa304a?f=__disk__'
# ScienceBase file name -> (disk key, MD5) as published on the catalog item.
ARCHIVES = {
    'basinchar_and_report_sept_2011.zip': (
        '01%2F0a%2Fd2%2F010ad2fb628d42c764b81596fda93f0e86be478c', '88175f5162b01636a319c7b1206dd133'),
    'boundaries_shapefiles_by_aggeco.zip': (
        '03%2Fe7%2F12%2F03e7123a54d9a7e87587595e09da7d093cbbf98d', '607784a4bbb5484e22c3c14069366ac9'),
    'gagesII_9322_point_shapefile.zip': (
        '53%2Fba%2F17%2F53ba17cfb64d2d50d3876864edf519eb7295945a', '288c8e5b84c17537c9a98a1ffaa1dd5b'),
}
BOUNDARY_DIR = 'boundaries-shapefiles-by-aggeco/'
CSV_ARCHIVE = 'spreadsheets-in-csv-format.zip'
# Drainage-area classes (key, label) in ascending order; bounds live in size_class.
SIZE_CLASSES = (('lt9', '< 9 km²'), ('9to100', '9–100 km²'), ('gt100', '> 100 km²'))


@dataclass(frozen=True)
class Basin:
    """One GAGES-II basin; geometry is EPSG:5070 metres."""
    gage_id: str
    name: str
    state: str
    gage_lat: float
    gage_lon: float
    drain_km2: float
    aridity: float
    forest_frac: float
    snow_frac: float
    reference: bool
    active_2009: bool
    geometry: shapely.Geometry


def fetch(cache_dir, opener=None):
    """Verify cached archives and download missing ones; return {name: status}."""
    cache_dir = Path(cache_dir)
    statuses = {}
    for name, (key, expected) in ARCHIVES.items():
        def validate(path, expected=expected, name=name):
            if md5_file(path) != expected:
                raise ValueError(f'{name}: MD5 does not match ScienceBase ({expected})')
        statuses[name] = publish_file(
            cache_dir / name, lambda dest, key=key: copy_response(FILE_URL + key, dest, opener=opener), validate)
    return statuses


def size_class(drain_km2):
    """Key of the drainage-area class: [0, 9), [9, 100], (100, ∞) km²."""
    if drain_km2 < 9:
        return 'lt9'
    return '9to100' if drain_km2 <= 100 else 'gt100'


def read_tables(archive):
    """Join the conterminous-US attribute tables by STAID from the CSV sub-archive."""
    with zipfile.ZipFile(archive) as outer:
        inner = zipfile.ZipFile(io.BytesIO(outer.read(CSV_ARCHIVE)))
    tables = {}
    for name in ('basinid', 'climate', 'lc06_basin', 'bas_classif', 'flowrec'):
        text = inner.read(f'conterm_{name}.txt').decode('latin1')
        tables[name] = {row['STAID']: row for row in csv.DictReader(io.StringIO(text))}
    return tables


def attributes(tables):
    """Per-gage attributes with units converted as documented in the module docstring."""
    out = {}
    for staid, ident in tables['basinid'].items():
        climate = tables['climate'][staid]
        precip_mm = float(climate['PPTAVG_BASIN']) * 10.0
        out[staid] = dict(
            gage_id=staid, name=ident['STANAME'], state=ident['STATE'],
            gage_lat=float(ident['LAT_GAGE']), gage_lon=float(ident['LNG_GAGE']),
            drain_km2=float(ident['DRAIN_SQKM']),
            aridity=float(climate['PET']) / precip_mm,
            forest_frac=float(tables['lc06_basin'][staid]['FORESTNLCD06']) / 100.0,
            snow_frac=float(climate['SNOW_PCT_PRECIP']) / 100.0,
            reference=tables['bas_classif'][staid]['CLASS'].strip().lower() == 'ref',
            active_2009=tables['flowrec'][staid]['ACTIVE09'].strip().lower() == 'yes')
    return out


def read_boundaries(archive, gage_ids):
    """EPSG:5070 polygons for the requested gage IDs from every aggregated-ecoregion file."""
    geometries = {}
    with zipfile.ZipFile(archive) as bundle:
        stems = sorted(n[:-4] for n in bundle.namelist() if n.endswith('.shp'))
        for stem in stems:
            reader = shapefile.Reader(shp=io.BytesIO(bundle.read(stem + '.shp')),
                                      shx=io.BytesIO(bundle.read(stem + '.shx')),
                                      dbf=io.BytesIO(bundle.read(stem + '.dbf')))
            for item in reader.iterShapeRecords():
                gage_id = item.record['GAGE_ID']
                if gage_id not in gage_ids:
                    continue
                if gage_id in geometries:
                    raise ValueError(f'Duplicate GAGES-II boundary for {gage_id}')
                geometries[gage_id] = shapely.make_valid(shape(item.shape.__geo_interface__))
    return geometries


def load_basins(cache_dir):
    """All conterminous-US GAGES-II basins that have both attributes and a boundary."""
    cache_dir = Path(cache_dir)
    table = attributes(read_tables(cache_dir / 'basinchar_and_report_sept_2011.zip'))
    geometries = read_boundaries(cache_dir / 'boundaries_shapefiles_by_aggeco.zip', set(table))
    missing = sorted(set(table) - set(geometries))
    if missing:
        raise ValueError(f'{len(missing)} GAGES-II gages lack boundaries, e.g. {missing[:3]}')
    return [Basin(geometry=geometries[g], **table[g]) for g in sorted(table)]
