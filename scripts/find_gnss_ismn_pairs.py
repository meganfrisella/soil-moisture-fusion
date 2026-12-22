"""Find CONUS GNSS (NCN, NOTA) sites within 10 km of ISMN soil-moisture stations.

Run from the repository root after ``pixi install`` and after the station-config
builder has cached a catalog snapshot::

    pixi run python scripts/find_gnss_ismn_pairs.py \
        --catalog-dir data/gnss_station_catalogs/2026-11-12 --ismn-dir data/ismn/2026-11-12 \
        --output-dir metadata/gnss_ir

GNSS sites come from the cached NOAA NCN ITRF2020 coordinate list and the
EarthScope GAGE site metadata for the CONUS box (``earthscope_sites_conus_box.csv``;
fetched here if missing), parsed by ``gnss.catalogs`` in ``src/``. A site counts as
operating when NCN lists it "Operational" or its NOTA session stops on or after
2026-06-17 (NCN site-log removal dates are not consulted at CONUS scale). CONUS
is the 2023 Census 1:500k state boundaries minus AK, HI and territories,
buffered 2 km. ISMN stations are ``insitu.ismn.conus_stations`` (EPSG:4326),
with ``active`` meaning a soil-moisture record within 365 days of the
inventory snapshot. No GNSS-IR screening (L2C, antenna, height) is applied.

Distances are WGS84 geodesic metres between catalogue coordinates (ISMN
coordinates are often rounded to ~1e-4 degrees, ~10 m). Tiers: <= 100 m (same
GNSS-IR footprint), <= 1 km and <= 10 km (same coarse satellite cell scale).
Record overlap: each GNSS site's data-collection span is the earliest session
start to the latest session stop in the EarthScope GAGE metadata (NOTA sites),
or the earliest receiver "Date Installed" to the latest "Date Removed" (open =
the catalog snapshot date) in the NCN site log (NCN-only sites). The ISMN span
is the station's soil-moisture series start/end. ``overlap_start``/``overlap_end``
(UTC dates) intersect the two spans and ``overlap_days`` counts inclusive days
(0 when disjoint). Spans come from metadata, not file inventories, so data gaps
inside them are not detected; EarthScope rows repeat the site-wide span for
every receiver, so receiver changes within the overlap are not resolved.

Outputs: ``conus_gnss_ismn_pairs.csv`` with every pair within 10 km, and
``conus_ismn_200m_stations.json``, a station config (same ``stations`` schema as
``build_gnss_station_config``) of GNSS sites within ``--config-within-m`` (200 m) of
any ISMN station, for ``scripts/screen_gnss_sites.py``. ``--config-kinds`` limits
the config to ISMN station kinds (e.g. ``probe``) and adds them to the name,
e.g. ``conus_ismn_probe_1000m_stations.json``.
"""

import argparse
from datetime import date
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from pyproj import Geod

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from gnss import catalogs  # noqa: E402
from gnss.catalogs import WINDOW_START  # noqa: E402
from insitu import ismn  # noqa: E402

TIERS_M = (100, 1_000, 10_000)
ISMN_KINDS = ("probe", "gnss_ir", "cosmic_ray")
GEOD = Geod(ellps="WGS84")


def gnss_sites(catalog_dir: Path) -> pd.DataFrame:
    """Operating NCN and NOTA sites in CONUS, one row per four-character ID (``gnss.catalogs``)."""
    sites, _ = catalogs.load_conus_operating(catalog_dir, since=WINDOW_START)
    return pd.DataFrame([{"gnss_id": s["id"], "networks": "+".join(s["networks"]), "lat": s["lat"], "lon": s["lon"]}
                         for s in sites])


def site_log_receivers(site: str, log_text: str, snapshot: date) -> pd.DataFrame:
    """NCN site-log receiver installations as (gnss_id, start, stop); an open installation ends at ``snapshot``."""
    rows = [{"gnss_id": site, "start": installed, "stop": removed or snapshot}
            for installed, removed in catalogs.receiver_dates(log_text) if installed]
    return pd.DataFrame(rows, columns=["gnss_id", "start", "stop"])


def gnss_sessions(gnss: pd.DataFrame, catalog_dir: Path, snapshot: date) -> pd.DataFrame:
    """Data-collection spans per GNSS site: EarthScope for NOTA sites, NCN site logs for NCN-only sites."""
    earthscope = (catalogs.earthscope_sites(catalogs.read_earthscope((catalog_dir / catalogs.EARTHSCOPE_CONUS_FILE)
                                                                     .read_text()))
                  .rename(columns={"id": "gnss_id", "end": "stop"})[["gnss_id", "start", "stop"]].dropna(subset=["start"]))
    nota_ids = set(gnss.loc[gnss["networks"].str.contains("NOTA"), "gnss_id"])
    frames = [earthscope[earthscope["gnss_id"].isin(nota_ids)].assign(source="EarthScope GAGE session metadata")]
    for site in sorted(set(gnss["gnss_id"]) - nota_ids):
        frames.append(site_log_receivers(site, catalogs.fetch_site_log(site, catalog_dir), snapshot)
                      .assign(source="NCN site log receiver installations"))
    sessions = pd.concat(frames, ignore_index=True)
    sessions["stop"] = sessions["stop"].map(lambda d: min(d, snapshot))
    return sessions


def add_overlap(pairs: pd.DataFrame, sessions: pd.DataFrame) -> pd.DataFrame:
    """Attach GNSS record span and ISMN/GNSS overlap (UTC dates, inclusive day count)."""
    span = sessions.groupby("gnss_id").agg(gnss_record_start=("start", "min"), gnss_record_end=("stop", "max"),
                                           gnss_record_source=("source", "first")).reset_index()
    out = pairs.merge(span, on="gnss_id", how="left")
    ismn_start = pd.to_datetime(out["ismn_sm_start"]).dt.date
    ismn_end = pd.to_datetime(out["ismn_sm_end"]).dt.date
    start = [max(a, b) if pd.notna(a) else None for a, b in zip(out["gnss_record_start"], ismn_start)]
    end = [min(a, b) if pd.notna(a) else None for a, b in zip(out["gnss_record_end"], ismn_end)]
    out["overlap_days"] = [((e - s).days + 1) if s and e and e >= s else 0 for s, e in zip(start, end)]
    out["overlap_start"] = [s if n else None for s, n in zip(start, out["overlap_days"])]
    out["overlap_end"] = [e if n else None for e, n in zip(end, out["overlap_days"])]
    return out


def pairs_within(gnss: pd.DataFrame, stations: list, as_of: date, max_m: float = TIERS_M[-1]) -> pd.DataFrame:
    """All GNSS-ISMN pairs within ``max_m`` geodesic metres."""
    lat = np.array([s.lat for s in stations])
    lon = np.array([s.lon for s in stations])
    rows = []
    for g in gnss.itertuples(index=False):
        near = np.flatnonzero((np.abs(lat - g.lat) < 0.35) & (np.abs(lon - g.lon) < 0.5))
        if not len(near):
            continue
        _, _, dist = GEOD.inv(np.full(len(near), g.lon), np.full(len(near), g.lat), lon[near], lat[near])
        for k, d in zip(near, dist):
            if d <= max_m:
                s = stations[k]
                rows.append({"gnss_id": g.gnss_id, "gnss_networks": g.networks, "gnss_lat": g.lat, "gnss_lon": g.lon,
                             "ismn_network": s.network, "ismn_station_id": s.station_id, "ismn_name": s.name,
                             "ismn_kind": s.kind, "ismn_lat": s.lat, "ismn_lon": s.lon,
                             "ismn_sm_start": s.sm_start, "ismn_sm_end": s.sm_end, "ismn_active": s.active(as_of),
                             "ismn_shallowest_depth_m": min(d0 for d0, _ in s.depths_m) if s.depths_m else None,
                             "distance_m": round(float(d), 1),
                             "tier_m": next(t for t in TIERS_M if d <= t)})
    return pd.DataFrame(rows).sort_values(["distance_m"], ignore_index=True)


def station_config(pairs: pd.DataFrame, max_m: float, as_of: date, kinds: tuple[str, ...] = ISMN_KINDS) -> dict:
    """Station config of GNSS sites within ``max_m`` of an ISMN station of ``kinds``, with those pairs."""
    near = pairs[(pairs.distance_m <= max_m) & pairs.ismn_kind.isin(kinds)].sort_values("distance_m")
    stations = []
    for gnss_id, group in near.groupby("gnss_id", sort=True):
        first = group.iloc[0]
        stations.append({
            "id": gnss_id, "networks": first.gnss_networks.split("+"),
            "latitude_deg": float(first.gnss_lat), "longitude_deg": float(first.gnss_lon),
            "ismn_within_m": [{"network": r.ismn_network, "station_id": r.ismn_station_id, "name": r.ismn_name,
                               "kind": r.ismn_kind, "active": bool(r.ismn_active), "distance_m": float(r.distance_m),
                               "overlap_start": None if pd.isna(r.overlap_start) else str(r.overlap_start),
                               "overlap_end": None if pd.isna(r.overlap_end) else str(r.overlap_end),
                               "overlap_days": int(r.overlap_days)}
                              for r in group.itertuples(index=False)]})
    return {
        "description": f"Operating CONUS NCN/NOTA GNSS sites within {max_m:g} m (WGS84 geodesic) of an ISMN "
                       f"soil-moisture station of kind {', '.join(kinds)}; built by scripts/find_gnss_ismn_pairs.py.",
        "ismn_snapshot": as_of.isoformat(),
        "selection_rule": {"NCN": "status Operational", "NOTA": f"session_stop on/after {WINDOW_START}",
                           "ismn": "insitu.ismn.conus_stations; active = soil-moisture record within 365 days of snapshot"},
        "not_checked": ["NCN site-log removal dates", "RINEX file availability", "L2C tracking",
                        "receiver/antenna history", "reflection-zone suitability"],
        "units": {"latitude_deg": "WGS84 decimal degrees, north positive",
                  "longitude_deg": "WGS84 decimal degrees, east positive", "distance_m": "geodesic metres"},
        "stations": stations,
    }


def main() -> None:
    """Build the CONUS GNSS-ISMN pair table and print tier counts."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--catalog-dir", type=Path, default=Path("data/gnss_station_catalogs/2026-11-12"))
    parser.add_argument("--ismn-dir", type=Path, default=Path("data/ismn/2026-11-12"))
    parser.add_argument("--output-dir", type=Path, default=Path("metadata/gnss_ir"))
    parser.add_argument("--config-within-m", type=float, default=200,
                        help="distance limit for the screening station config (metres)")
    parser.add_argument("--config-kinds", nargs="+", choices=ISMN_KINDS, default=list(ISMN_KINDS),
                        help="ISMN station kinds a GNSS site must be near to enter the config")
    args = parser.parse_args()

    snapshot = date.fromisoformat(args.catalog_dir.name)   # catalog directories are named by snapshot date
    catalogs.fetch(args.catalog_dir)   # NCN list, EarthScope CONUS sites, and the Census zip in the parent dir
    gnss = gnss_sites(args.catalog_dir)
    inventory, _ = ismn.fetch(args.ismn_dir)
    as_of = ismn.snapshot_date(inventory)
    stations = ismn.conus_stations(inventory)
    pairs = add_overlap(pairs_within(gnss, stations, as_of), gnss_sessions(gnss, args.catalog_dir, snapshot))
    args.output_dir.mkdir(parents=True, exist_ok=True)
    pairs.to_csv(args.output_dir / "conus_gnss_ismn_pairs.csv", index=False)
    kinds = tuple(k for k in ISMN_KINDS if k in args.config_kinds)
    config = station_config(pairs, args.config_within_m, as_of, kinds)
    label = "" if kinds == ISMN_KINDS else "_".join(kinds) + "_"
    config_path = args.output_dir / f"conus_ismn_{label}{args.config_within_m:g}m_stations.json"
    config_path.write_text(json.dumps(config, indent=2) + "\n")
    print(f"Wrote {config_path} ({len(config['stations'])} GNSS sites)")
    print(f"{len(gnss)} operating CONUS GNSS sites ({gnss.networks.value_counts().to_dict()}); "
          f"{len(stations)} CONUS ISMN stations, snapshot {as_of}")
    pairs["group"] = np.select([pairs.ismn_kind.eq("gnss_ir"), pairs.ismn_active],
                               ["PBO_H2O (GNSS-IR, ended 2017)", "active " + pairs.ismn_kind], "inactive " + pairs.ismn_kind)
    for tier in TIERS_M:
        within = pairs[pairs.distance_m <= tier]
        counts = within.groupby("group").agg(gnss_sites=("gnss_id", "nunique"), ismn_stations=("ismn_station_id", "nunique"))
        print(f"\n<= {tier} m: {len(within)} pairs\n{counts.to_string() if len(counts) else '  none'}")


if __name__ == "__main__":
    main()
