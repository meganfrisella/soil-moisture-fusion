"""List NOAA CORS Network (NCN) and NOTA GNSS sites in Washington active since NISAR start.

Run from the repository root after ``pixi install``::

    pixi run python scripts/build_gnss_station_config.py \
        --cache-dir data/gnss_station_catalogs --output-dir metadata/gnss_ir

Requires internet access to public NOAA NCN files on AWS (``noaa-cors-pds``)
and the EarthScope GAGE station-metadata web service; no EarthScope token is
needed. Catalog snapshots are cached under ``<cache-dir>/<snapshot-date>/``;
existing non-empty files that pass a format check are reused, and only missing
or invalid files are downloaded. Pass ``--snapshot-date`` to rebuild from an
earlier cached snapshot. The output is ``washington_stations.json``, or with
``--region eastern_washington`` the subset inside the shared Eastern Washington
study box (``smap.catalog.BOX``: 46.057370–48.076483° N, 121.241744–117.072163° W,
WGS84), written to ``eastern_washington_stations.json``::

    pixi run python scripts/build_gnss_station_config.py --region eastern_washington \
        --cache-dir data/gnss_station_catalogs --output-dir metadata/gnss_ir --snapshot-date 2026-11-12

Membership uses each network's own state attribute (NCN state code ``WA``;
EarthScope ``state_prov`` "Washington"). EarthScope sites with a blank state
are placed by point-in-polygon against the 2023 Census 1:500k Washington
boundary (NAD83 geographic, treated as WGS84-compatible at this precision).
A site is listed when either network
indicates operation on or after 2026-06-17:

* NCN: status "Operational", or any other status whose latest site-log
  receiver "Date Removed" is on or after the window start.
* NOTA (EarthScope networks "NOTA Core" or "NOTA Affiliated"): site
  ``session_stop_time`` on or after the window start.

These rules use metadata only. File availability in the window, receiver L2C
capability and reflector suitability are screening steps and are not checked
here.
"""

from __future__ import annotations

import argparse
from datetime import date, datetime, timezone
import hashlib
import json
from pathlib import Path
import re
import sys
import urllib.request

import shapefile
from shapely.geometry import shape

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from gnss.catalogs import (NCN_COORDS_FILE, NCN_COORDS_URL, STATE_BOUNDARY_FILE, STATE_BOUNDARY_URL,  # noqa: E402
                           WINDOW_START, parse_earthscope_sites, parse_ncn_coords)


NCN_ROOT = "https://noaa-cors-pds.s3.amazonaws.com"
NCN_SITE_LOG_URL = NCN_ROOT + "/station_log/{site}.log.txt"
EARTHSCOPE_SITES_URL = (
    "https://web-services.unavco.org/gps/metadata/sites/v1"
    "?minlatitude=45.4&maxlatitude=49.1&minlongitude=-125.0&maxlongitude=-116.8"
)
NCN_STATE = "WA"
RECEIVER_SECTION_RE = re.compile(r"^3\.\d+\s+Receiver Type", re.M)
DATE_REMOVED_RE = re.compile(r"Date Removed\s*:\s*(\S+)")
SITE_NAME_RE = re.compile(r"Site Name\s*:\s*(.+)")


def fetch(url: str, path: Path, marker: bytes, timeout: int = 120) -> Path:
    """Download ``url`` to ``path`` unless a valid cached copy already exists."""
    if path.exists() and path.stat().st_size and marker in path.read_bytes():
        return path
    path.parent.mkdir(parents=True, exist_ok=True)
    with urllib.request.urlopen(url, timeout=timeout) as response:
        body = response.read()
    if marker not in body:
        raise ValueError(f"{url} did not contain expected marker {marker!r}")
    path.write_bytes(body)
    return path


def state_polygon(boundary_zip: Path, state: str = NCN_STATE):
    """Return the shapely geometry for ``state`` (USPS code) from a Census state shapefile zip."""
    reader = shapefile.Reader(str(boundary_zip))
    field = [f[0] for f in reader.fields[1:]].index("STUSPS")
    return next(shape(r.shape.__geo_interface__) for r in reader.iterShapeRecords() if r.record[field] == state)


def last_receiver_removed(site_log: str) -> str | None:
    """Return the latest receiver's "Date Removed" (YYYY-MM-DD), or None if open."""
    sections = RECEIVER_SECTION_RE.split(site_log)
    if len(sections) < 2:
        return None
    match = DATE_REMOVED_RE.search(sections[-1])
    if not match or not re.match(r"\d{4}-\d{2}-\d{2}", match[1]):
        return None
    return match[1][:10]


def ncn_active(status: str, site_log: str | None, window_start: date = WINDOW_START) -> tuple[bool, str]:
    """Decide NCN activity from status and site log; return (active, evidence)."""
    if status == "Operational":
        return True, "NCN status Operational"
    removed = last_receiver_removed(site_log) if site_log else None
    if removed is not None:
        return date.fromisoformat(removed) >= window_start, f"NCN status {status}; last receiver removed {removed}"
    return False, f"NCN status {status}; no removal date in site log"


def build(cache_dir: Path, snapshot: date) -> dict:
    """Assemble the Washington station config from cached or downloaded catalogs."""
    snap_dir = cache_dir / snapshot.isoformat()
    coords_path = fetch(NCN_COORDS_URL, snap_dir / NCN_COORDS_FILE, b"ITRF2020")
    sites_path = fetch(EARTHSCOPE_SITES_URL, snap_dir / "earthscope_sites_wa_box.csv", b"#fields=ID")
    boundary_path = fetch(STATE_BOUNDARY_URL, cache_dir / STATE_BOUNDARY_FILE, b"PK\x03\x04")
    ncn = parse_ncn_coords(coords_path.read_text())
    nota = parse_earthscope_sites(sites_path.read_text(), state_polygon(boundary_path))

    stations: dict[str, dict] = {}
    for row in ncn.itertuples(index=False):
        site = row.id.lower()
        log_text = fetch(NCN_SITE_LOG_URL.format(site=site), snap_dir / "ncn_site_logs" / f"{site}.log.txt",
                         b"Site Information Form").read_text(errors="replace")
        active, evidence = ncn_active(row.ncn_status, log_text)
        name_match = SITE_NAME_RE.search(log_text)
        name = name_match[1].strip() if name_match else None
        stations[row.id] = {
            "id": row.id, "name": name, "networks": ["NCN"], "ncn_status": row.ncn_status,
            "latitude_deg": row.latitude_deg, "longitude_deg": row.longitude_deg,
            "ellipsoidal_height_m": row.ellipsoidal_height_m,
            "coordinate_source": "NCN ITRF2020 epoch 2020.0 ARP (GRS80)",
            "active": active, "activity_evidence": [evidence],
        }
    for row in nota.itertuples(index=False):
        active = row.session_stop >= WINDOW_START
        evidence = f"EarthScope {row.nota_class} session stop {row.session_stop.isoformat()}"
        entry = stations.setdefault(row.id, {
            "id": row.id, "name": None, "networks": [], "ncn_status": None,
            "latitude_deg": row.latitude_deg, "longitude_deg": row.longitude_deg,
            "ellipsoidal_height_m": None,
            "coordinate_source": "EarthScope GAGE site metadata (4-decimal lat/lon; frame unstated)",
            "active": False, "activity_evidence": [],
        })
        entry["networks"].append("NOTA")
        entry["name"] = row.name
        entry["nota_class"] = row.nota_class
        entry["earthscope_networks"] = row.earthscope_networks
        entry["active"] = entry["active"] or active
        entry["activity_evidence"].append(evidence)
        if "NCN" in entry["networks"]:
            # Guard against 4-character ID collisions between the two catalogs.
            offset_m = 111_000 * max(abs(entry["latitude_deg"] - row.latitude_deg),
                                     abs(entry["longitude_deg"] - row.longitude_deg))
            if offset_m > 100:
                raise ValueError(f"{row.id}: NCN and EarthScope coordinates differ by ~{offset_m:.0f} m")

    active = sorted((s for s in stations.values() if s["active"]), key=lambda s: s["id"])
    for station in active:
        station.pop("active")
        station.setdefault("nota_class", None)
        station.setdefault("earthscope_networks", [])

    sources = [
        {"name": "NOAA NCN ITRF2020 geodetic coordinates and site status", "url": NCN_COORDS_URL, "path": coords_path},
        {"name": "EarthScope GAGE site metadata (Washington bounding box)", "url": EARTHSCOPE_SITES_URL, "path": sites_path},
        {"name": "Census 2023 cartographic state boundaries 1:500k (only for sites without a state label)",
         "url": STATE_BOUNDARY_URL, "path": boundary_path},
    ]
    return {
        "description": "NOAA CORS Network (NCN) and NOTA GNSS sites in Washington State with "
                       "metadata indicating operation during the study window.",
        "region": "Washington State, by each network's own state attribute; Census boundary where the label is blank",
        "window": {"start": WINDOW_START.isoformat(), "end": snapshot.isoformat(), "time_standard": "UTC dates"},
        "selection_rule": {
            "NCN": "status Operational; or latest site-log receiver Date Removed on/after window start",
            "NOTA": "EarthScope networks include 'NOTA Core' or 'NOTA Affiliated' and site "
                    "session_stop_time on/after window start",
            "combined": "listed if active under either network's rule",
        },
        "not_checked": ["RINEX file availability in window", "L2C tracking", "receiver/antenna history",
                        "reflection-zone suitability"],
        "data_distribution": {
            "NCN": "NOAA NODD s3://noaa-cors-pds rinex/YYYY/DDD/ssss/ (anonymous; RINEX 2, 30 s after 30 days)",
            "NOTA": "EarthScope GAGE archive https://data.earthscope.org/archive/gnss/ (EarthScope token required; "
                    "RINEX 2 and 3, 15 s); mirrored in part at SOPAC Garner",
        },
        "units": {"latitude_deg": "decimal degrees, north positive", "longitude_deg": "decimal degrees, east positive",
                  "ellipsoidal_height_m": "metres above GRS80 ellipsoid at the antenna reference point"},
        "sources": [
            {"name": s["name"], "url": s["url"], "snapshot_date": snapshot.isoformat(),
             "sha256": hashlib.sha256(s["path"].read_bytes()).hexdigest()}
            for s in sources
        ] + [{"name": "NOAA NCN IGS-format site logs (Washington NCN sites)",
              "url": NCN_SITE_LOG_URL.format(site="<site>"), "snapshot_date": snapshot.isoformat()}],
        "counts": {
            "listed": len(active),
            "ncn": sum("NCN" in s["networks"] for s in active),
            "nota": sum("NOTA" in s["networks"] for s in active),
            "both": sum(len(s["networks"]) == 2 for s in active),
            "catalog_sites_in_state_any_era": len(stations),
        },
        "stations": active,
    }


def restrict_to_box(config: dict, box: dict, region: str) -> dict:
    """Keep stations inside a WGS84 box (inclusive edges) and recompute counts."""
    inside = [s for s in config["stations"]
              if box["south"] <= s["latitude_deg"] <= box["north"] and box["west"] <= s["longitude_deg"] <= box["east"]]
    counts = {"listed": len(inside), "ncn": sum("NCN" in s["networks"] for s in inside),
              "nota": sum("NOTA" in s["networks"] for s in inside),
              "both": sum(len(s["networks"]) == 2 for s in inside),
              "washington_sites_listed": config["counts"]["listed"]}
    return {**config, "region": f"{region}: Washington sites inside WGS84 box {box} (inclusive)",
            "counts": counts, "stations": inside}


def main() -> None:
    """Parse arguments, build the config and write ``<region>_stations.json``."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--cache-dir", type=Path, default=Path("data/gnss_station_catalogs"))
    parser.add_argument("--output-dir", type=Path, default=Path("metadata/gnss_ir"))
    parser.add_argument("--snapshot-date", type=date.fromisoformat,
                        default=datetime.now(timezone.utc).date(),
                        help="UTC date naming the catalog snapshot (default: today)")
    parser.add_argument("--region", choices=["washington", "eastern_washington"], default="washington",
                        help="eastern_washington keeps sites inside the shared study box (smap.catalog.BOX)")
    args = parser.parse_args()
    config = build(args.cache_dir, args.snapshot_date)
    if args.region == "eastern_washington":
        from smap.catalog import BOX

        config = restrict_to_box(config, BOX, "Eastern Washington")
    args.output_dir.mkdir(parents=True, exist_ok=True)
    out = args.output_dir / f"{args.region}_stations.json"
    out.write_text(json.dumps(config, indent=2) + "\n")
    print(f"Wrote {out}: {config['counts']}")


if __name__ == "__main__":
    main()
