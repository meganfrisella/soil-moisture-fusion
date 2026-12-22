"""East Bay Hills landslide catchments: find in-situ probes and GNSS sites, and map them and the NISAR grid.

Exploration for evaluating a fused soil-moisture product (in-situ probes +
GNSS-IR + satellite, including NISAR) on the ten focus catchments of Thomas et
al. (2019, "Assessing the Feasibility of Satellite-Based Thresholds for
Hydrologically Driven Landsliding", WRR, doi:10.1029/2019WR025577).

Run from the repository root after ``pixi install``:

    pixi run python scripts/east_bay_build_maps.py

and, after the GNSS-IR screening (see ``east_bay_gnss_ir_config.py``),

    pixi run python scripts/east_bay_build_maps.py \
        --candidates metadata/gnss_ir/east_bay_landslides_candidates_stations.json

Options: ``--output-dir`` (default ``outputs/east_bay_landslides``),
``--sciencebase-dir`` for the MD5-verified ScienceBase files (catchments, USGS
BALT CSVs; default ``data/east_bay_landslides/sciencebase``), ``--cache-dir`` for
dated catalog responses (AWDB, USCRN, AmeriFlux, USGS Water Data, NGL; default
``data/east_bay_landslides/<UTC date>``), ``--ismn-dir`` and
``--gnss-catalog-dir`` for the shared ISMN and NCN/EarthScope snapshots (default
``data/ismn/<UTC date>``, ``data/gnss_station_catalogs/<UTC date>``; the Census
state boundaries zip lives in its parent), ``--as-of`` (UTC date for the
current/historical split; default today) and ``--buffer-km`` (default 5).
``--candidates`` takes the GNSS-IR candidate config written by
``east_bay_gnss_ir_config.py --screening``: the map then shows only the current GNSS
sites that pass the screen (historical GNSS sites are never drawn); ``sites.csv``
keeps every site and gains a ``gnss_ir_screening`` column.
Existing files are verified and reused; only missing ones are downloaded. No
credentials are needed. See ``sensors.py`` for catalog definitions and status rules.

Writes to ``--output-dir``:
  - ``catchments.geojson``: the ten catchments (WGS84 degrees) with area (km²,
    UTM 10N planimetric) and the count of NISAR 200 m cells centred inside.
  - ``sites.csv``: every probe and GNSS site within the buffer, with WGS84
    coordinates, distance to the nearest catchment (km, 0 inside), containing
    catchment, record span (UTC dates, catalog metadata) and status.
  - ``sources.json``: catalog URLs, retrieval times and cache statuses.
  - ``east_bay_sites_map.png``, ``east_bay_probes_map.png`` (the same map without GNSS sites) and
    ``east_bay_nisar_grid_map.png``.
"""

import argparse
from datetime import date, datetime, timezone
import json
from pathlib import Path
import sys

import geopandas as gpd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'src'))
from east_bay import catchments as catchment_data
from east_bay import figures
from east_bay import nisar_grid
from east_bay import sensors
from gnss import catalogs
from insitu import ismn
from maps.station_catalogs import Catalog


def locate(frame, catchments, buffer_m):
    """Project sites to the catchment CRS, add distance and containing catchment, keep those within the buffer."""
    sites = gpd.GeoDataFrame(frame, geometry=gpd.points_from_xy(frame['longitude_deg'], frame['latitude_deg']),
                             crs='EPSG:4326').to_crs(catchments.crs)
    sites['distance_to_catchments_km'] = (sites.distance(catchments.union_all()) / 1000).round(3)
    joined = gpd.sjoin(sites, catchments[['code', 'geometry']], how='left', predicate='within')
    sites['catchment'] = joined.groupby(level=0)['code'].first()
    sites = sites[sites['distance_to_catchments_km'] <= buffer_m / 1000]
    order = {'probe': 0, 'gnss': 1}
    return sites.sort_values(['sensor', 'distance_to_catchments_km', 'id'],
                             key=lambda c: c.map(order) if c.name == 'sensor' else c).reset_index(drop=True)


def apply_screening(sites, candidates):
    """Add ``gnss_ir_screening`` and ``map_group``; drop current GNSS sites that fail the screen and were not kept.

    Without ``candidates`` every site maps by its status. Returns (all sites, sites to map).
    """
    sites = sites.copy()
    sites['map_group'] = sites['status']
    sites['gnss_ir_screening'] = None
    if candidates is None:
        return sites, sites
    outcome = {s['id']: s['gnss_ir_screening']['overall'] for s in candidates['stations']}
    current = (sites['sensor'] == 'gnss') & (sites['status'] == 'current')
    sites.loc[current, 'gnss_ir_screening'] = [
        {'pass': 'pass'}.get(outcome.get(i), 'kept, fails screen' if i in outcome else 'fails screen')
        for i in sites.loc[current, 'id']]
    sites.loc[current, 'map_group'] = sites.loc[current, 'gnss_ir_screening'].map(
        {'pass': 'pass', 'kept, fails screen': 'kept', 'fails screen': None})
    return sites, sites[sites['map_group'].notna()]


def main(argv=None):
    """Fetch catchments and site catalogs, select sites in the study region, write tables and maps."""
    today = datetime.now(timezone.utc).date().isoformat()
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--output-dir', type=Path, default=ROOT / 'outputs/east_bay_landslides')
    parser.add_argument('--sciencebase-dir', type=Path, default=ROOT / 'data/east_bay_landslides/sciencebase')
    parser.add_argument('--cache-dir', type=Path, default=ROOT / 'data/east_bay_landslides' / today)
    parser.add_argument('--ismn-dir', type=Path, default=ROOT / 'data/ismn' / today)
    parser.add_argument('--gnss-catalog-dir', type=Path, default=ROOT / 'data/gnss_station_catalogs' / today)
    parser.add_argument('--as-of', type=date.fromisoformat, default=date.fromisoformat(today))
    parser.add_argument('--buffer-km', type=float, default=catchment_data.BUFFER_M / 1000)
    parser.add_argument('--candidates', type=Path,
                        help='GNSS-IR candidate config (east_bay_gnss_ir_config.py --screening) to filter current GNSS sites')
    args = parser.parse_args(argv)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    files = {}

    archive, files[catchment_data.CATCHMENT_FILE] = catchment_data.fetch_catchments(args.sciencebase_dir)
    catchments = catchment_data.load_catchments(archive)
    region = catchment_data.study_region(catchments, args.buffer_km * 1000)
    box = tuple(gpd.GeoSeries([region], crs=catchments.crs).to_crs(4326).total_bounds)

    inventory, files[ismn.STATIONS_FILE] = ismn.fetch(args.ismn_dir)
    balt = {}
    for site, (name, key, md5) in sensors.BALT_FILES.items():
        balt[site], files[name] = catchment_data.fetch_sciencebase(
            args.sciencebase_dir, sensors.BALT_ITEM, name, key, md5)
    catalog = Catalog(args.cache_dir)
    rows = (sensors.ismn_sites(ismn.conus_stations(inventory), ismn.snapshot_date(inventory), box)
            + sensors.balt_sites(balt, box) + sensors.awdb_sites(catalog, box) + sensors.uscrn_sites(catalog, box)
            + sensors.ameriflux_sites(catalog, box) + sensors.usgs_water_data_sites(catalog, box, args.as_of))
    files.update(catalogs.fetch(args.gnss_catalog_dir))
    ngl_path, files[sensors.NGL_FILE] = sensors.fetch_ngl(args.cache_dir)
    rows += sensors.load_gnss(args.gnss_catalog_dir, ngl_path, box, args.as_of)
    sites = locate(sensors.site_frame(rows), catchments, args.buffer_km * 1000)
    candidates = json.loads(args.candidates.read_text()) if args.candidates else None
    sites, mapped = apply_screening(sites, candidates)

    catchments['nisar_200m_cells'] = nisar_grid.cell_counts(catchments)
    catchments.to_crs(4326).to_file(args.output_dir / 'catchments.geojson', driver='GeoJSON')
    sites.drop(columns=['geometry', 'map_group']).to_csv(args.output_dir / 'sites.csv', index=False)
    sources = dict(as_of_utc=args.as_of.isoformat(), buffer_km=args.buffer_km,
                   ismn_snapshot=ismn.snapshot_date(inventory).isoformat(),
                   ncn_publication=catalogs.ncn_publication_date(
                       (args.gnss_catalog_dir / catalogs.NCN_COORDS_FILE).read_text()).isoformat(),
                   files=files, catalog_requests=list(catalog.responses.values()),
                   urls=dict(catchments=catchment_data.FILE_URL.format(item=catchment_data.CATCHMENT_ITEM,
                                                                      key=catchment_data.CATCHMENT_KEY),
                             ismn=ismn.STATIONS_URL, ngl=sensors.NGL_URL, ncn=catalogs.NCN_COORDS_URL,
                             earthscope=catalogs.EARTHSCOPE_CONUS_URL))
    (args.output_dir / 'sources.json').write_text(json.dumps(sources, indent=2) + '\n')

    census_zip = args.gnss_catalog_dir.parent / catalogs.STATE_BOUNDARY_FILE
    figures.sites_map(catchments, region, mapped, census_zip, args.output_dir / 'east_bay_sites_map.png',
                      args.as_of.isoformat(), args.buffer_km, screened=candidates is not None)
    figures.sites_map(catchments, region, mapped, census_zip, args.output_dir / 'east_bay_probes_map.png',
                      args.as_of.isoformat(), args.buffer_km, gnss=False)
    probes = sites[sites['sensor'] == 'probe']
    anchor = probes.iloc[0] if len(probes) else None
    centre = (anchor.geometry.x, anchor.geometry.y) if anchor is not None else catchments.union_all().centroid.coords[0]
    label = anchor['id'].split('.')[-1] if anchor is not None else ''
    figures.nisar_grid_map(catchments, args.output_dir / 'east_bay_nisar_grid_map.png', centre, label,
                           int(catchments['nisar_200m_cells'].sum()))

    counts = sites.groupby(['sensor', 'status']).size()
    inside = sites[sites['distance_to_catchments_km'] == 0].groupby('sensor').size()
    print(f'Catchments: {len(catchments)} ({catchments["area_km2"].sum():.1f} km², EPSG:26910); '
          f'NISAR 200 m cells centred inside: {catchments["nisar_200m_cells"].sum():,}')
    print(f'Sites within {args.buffer_km:g} km (as of {args.as_of}):')
    print(counts.to_string())
    if candidates is not None:
        print('GNSS-IR screening of current GNSS sites:', sites['gnss_ir_screening'].value_counts().to_dict())
    print('Inside catchments:', inside.to_dict())
    print(f'Wrote {args.output_dir}')


if __name__ == '__main__':
    main()
