#!/usr/bin/env python3
"""Build the interactive CONUS gaged-basin map and its PNG preview.

Basins are the 9,067 conterminous-US GAGES-II basins, coloured by aridity
(PET/P), forest fraction or snow fraction, with a drainage-area filter
(all, ≤ 100 km², > 100 km²). Overlays: active ISMN in-situ point
probes, operating NOAA CORS Network (NCN) and NOTA GNSS stations, GHCN-Daily
rain gauges, and the SMAP EASE-Grid 2.0 9 km grid (EPSG:6933 cell edges, drawn
at zoom ≥ 7). Map features are WGS84 degrees. A GNSS station is operating when
NCN lists it "Operational" or its latest EarthScope NOTA session ends within
365 days of the NCN coordinate-list publication date (UTC). A rain gauge is
shown when its GHCN-Daily precipitation inventory spans --gauge-year (calendar
year; days reported are not checked) and it lies in the 48 states or DC. The
gauges stand in for those behind the CPC daily gauge analysis, which has no
public station list.

Run from the repository root after pixi install:
    pixi run python scripts/build_conus_basin_map.py --output-dir site/conus_basins

GAGES-II archives (~260 MB, MD5-verified) are cached in --gagesii-dir and the
ISMN station inventory in --ismn-dir, the NCN coordinate list and
EarthScope CONUS site metadata in --gnss-catalog-dir (the Census state
boundaries zip in its parent), and the GHCN-Daily station list and inventory
(~48 MB) in --ghcnd-dir; existing files are verified and reused, missing ones
are downloaded. Cache folders are named by UTC retrieval date; reproduce the
published map with
    --ismn-dir data/ismn/2026-11-12 --gnss-catalog-dir data/gnss_station_catalogs/2026-11-12 --ghcnd-dir data/ghcnd/2026-11-16
Chrome/Chromium plus internet access for Leaflet and Esri tiles are needed for
the PNG; --browser selects the executable.
Writes index.html and basin_map.png to --output-dir.
"""

import argparse
from datetime import datetime, timedelta, timezone
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'src'))
from basins import gagesii
from gnss import catalogs
from insitu import ghcnd, ismn
from maps.basin_map import manifest, render
from maps.preview import render_preview


def main(argv=None):
    """Load basins and stations, write the HTML map, then capture its preview."""
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--output-dir', type=Path, default=ROOT / 'outputs/conus_basins')
    parser.add_argument('--gagesii-dir', type=Path, default=ROOT / 'data/gagesii',
                        help='Cache for the GAGES-II ScienceBase archives')
    parser.add_argument('--ismn-dir', type=Path,
                        default=ROOT / 'data/ismn' / datetime.now(timezone.utc).date().isoformat(),
                        help='Cache for the ISMN station inventory (dated by retrieval)')
    parser.add_argument('--gnss-catalog-dir', type=Path,
                        default=ROOT / 'data/gnss_station_catalogs' / datetime.now(timezone.utc).date().isoformat(),
                        help='Cache for the NCN and EarthScope GNSS site catalogs (dated by retrieval)')
    parser.add_argument('--ghcnd-dir', type=Path,
                        default=ROOT / 'data/ghcnd' / datetime.now(timezone.utc).date().isoformat(),
                        help='Cache for the GHCN-Daily station list and inventory (dated by retrieval)')
    parser.add_argument('--gauge-year', type=int, default=2025,
                        help='Calendar year a rain gauge must report precipitation in (default 2025)')
    parser.add_argument('--browser', type=Path, help='Chrome/Chromium executable for the PNG preview')
    args = parser.parse_args(argv)

    for name, state in gagesii.fetch(args.gagesii_dir).items():
        print(f'GAGES-II {name}: {state}')
    inventory, state = ismn.fetch(args.ismn_dir)
    as_of = ismn.snapshot_date(inventory)
    print(f'ISMN inventory ({as_of} UTC): {state}')
    probes = ismn.active_probes(ismn.conus_stations(inventory), as_of)
    for name, state in catalogs.fetch(args.gnss_catalog_dir).items():
        print(f'GNSS catalog {name}: {state}')
    gnss, gnss_as_of = catalogs.load_conus_operating(args.gnss_catalog_dir)
    for name, state in ghcnd.fetch(args.ghcnd_dir).items():
        print(f'GHCN-Daily {name}: {state}')
    gauges = ghcnd.conus_rain_gauges(args.ghcnd_dir, args.gauge_year)
    basins = gagesii.load_basins(args.gagesii_dir)
    sources = dict(
        ismn_snapshot=as_of.isoformat(),
        active_since=(as_of - timedelta(days=ismn.ACTIVE_DAYS)).isoformat(),
        gnss_snapshot=gnss_as_of.isoformat(),
        gnss_active_since=(gnss_as_of - timedelta(days=catalogs.ACTIVE_DAYS)).isoformat(),
        ghcnd_retrieved=ghcnd.retrieved_date(args.ghcnd_dir).isoformat(), gauge_year=args.gauge_year,
        gagesii_url=gagesii.ITEM_URL)
    html = args.output_dir / 'index.html'
    html.parent.mkdir(parents=True, exist_ok=True)
    html.write_text(render(manifest(basins, probes, gnss, gauges, sources)))
    print(f'{len(basins)} basins, {len(probes)} active probes, {len(gnss)} operating NCN/NOTA GNSS stations, '
          f'{len(gauges)} rain gauges reporting in {args.gauge_year} -> {html}')
    render_preview(html, args.output_dir / 'basin_map.png', args.browser)
    print(f'Preview -> {args.output_dir / "basin_map.png"}')


if __name__ == '__main__':
    main()
