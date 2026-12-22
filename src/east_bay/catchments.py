"""Thomas et al. (2019) East Bay Hills focus catchments and the buffered study region.

Source: USGS ScienceBase item 607e0f8ad34e8564d67e3b5a (Corbett & Collins,
2023, "Mapped polygons of landslides triggered by the 2016-2017 storm season,
eastern San Francisco Bay region, California", doi:10.5066/P98MVEGI), file
``EastBayBound-UTM.zip``. Its ten polygons are the ten focus catchments of
Thomas et al. (2019, doi:10.1029/2019WR025577, Fig. 1b and Table 1), whose
catchment shapefiles the paper credits to S. Corbett. Polygons are NAD83 /
UTM zone 10N (EPSG:26910, metres); areas are planimetric km² in that CRS.
The study region is the union of the catchments buffered by ``BUFFER_M``,
matching the paper's 5 km criterion for rain gauges near the East Bay Hills.

ScienceBase files are verified against the MD5 published on the catalog item;
existing files are re-verified and only missing ones are downloaded.
"""

from pathlib import Path
import re

import geopandas as gpd

from ingest.downloads import copy_response, md5_file, publish_file

FILE_URL = 'https://www.sciencebase.gov/catalog/file/get/{item}?f=__disk__{key}'
CATCHMENT_ITEM = '607e0f8ad34e8564d67e3b5a'
CATCHMENT_FILE = 'EastBayBound-UTM.zip'
CATCHMENT_KEY = '05%2Fed%2Fad%2F05edad40000cb9797a5f3b977919f1ab192a7e04'
CATCHMENT_MD5 = '27c5229e2a2ae868f3f54ed67080af4c'
CRS = 'EPSG:26910'
BUFFER_M = 5_000
# Catchment names as printed in Thomas et al. (2019) Table 1, north to south.
PAPER_NAMES = {
    'HC': 'Hercules', 'MZ': 'Martinez', 'SP': 'San Pablo', 'BK': 'Berkeley', 'LF': 'Lafayette',
    'SL': 'San Leandro', 'LC': 'Lake Chabot', 'SR': 'San Ramon', 'DC': 'Don Castro', 'PR': 'Pleasanton Ridge',
}


def fetch_sciencebase(cache_dir, item, name, key, expected_md5, opener=None):
    """Verify or download one ScienceBase file into ``cache_dir``; returns (path, status)."""
    target = Path(cache_dir) / name

    def validate(path):
        if md5_file(path) != expected_md5:
            raise ValueError(f'{name}: MD5 does not match ScienceBase ({expected_md5})')

    address = FILE_URL.format(item=item, key=key)
    status = publish_file(target, lambda out: copy_response(address, out, opener=opener), validate)
    return target, status


def fetch_catchments(cache_dir, opener=None):
    """Verified local path of the catchment archive and its cache status."""
    return fetch_sciencebase(cache_dir, CATCHMENT_ITEM, CATCHMENT_FILE, CATCHMENT_KEY, CATCHMENT_MD5, opener)


def load_catchments(archive):
    """Ten catchments (EPSG:26910) with code, paper name, source name and area_km2, in Table 1 order."""
    frame = gpd.read_file(f'zip://{Path(archive).resolve()}')
    if frame.crs is None or frame.crs.to_epsg() != 26910:
        raise ValueError(f'Expected EPSG:26910 catchments, found {frame.crs}')
    codes = [re.search(r'\(([A-Z]{2})\)\s*$', name) for name in frame['Name']]
    if not all(codes):
        raise ValueError('Every catchment name must end in a two-letter code, e.g. "(SL)"')
    frame = gpd.GeoDataFrame(
        {'code': [m[1] for m in codes], 'source_name': frame['Name']}, geometry=frame.geometry, crs=frame.crs)
    if sorted(frame['code']) != sorted(PAPER_NAMES):
        raise ValueError(f'Expected the ten Thomas et al. (2019) catchments, found {sorted(frame["code"])}')
    frame['name'] = frame['code'].map(PAPER_NAMES)
    frame['area_km2'] = frame.area / 1e6
    order = {code: i for i, code in enumerate(PAPER_NAMES)}
    frame = frame.sort_values('code', key=lambda c: c.map(order)).reset_index(drop=True)
    return frame[['code', 'name', 'source_name', 'area_km2', 'geometry']]


def study_region(catchments, buffer_m=BUFFER_M):
    """Union of the catchments buffered by ``buffer_m`` metres, in the catchments' CRS."""
    return catchments.union_all().buffer(buffer_m)
