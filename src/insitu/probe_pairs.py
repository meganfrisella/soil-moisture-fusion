"""Hourly and daily soil moisture from the in-situ probes paired with GNSS stations (USCRN, NRCS SCAN/SNOTEL).

``PAIRS`` maps each GNSS site to its probe, chosen as the usable pairs within
1000 m (``metadata/gnss_ir/conus_ismn_probe_1000m_stations.json``; the two CW3E
pairs, served only by NOAA PSL, are left out). Requests go to NOAA NCEI (USCRN
hourly02 yearly files) and the NRCS AWDB REST API and are cached by URL with
``maps.station_catalogs.Catalog``.

Units and times: USCRN hourly02 ``SOIL_MOISTURE_{5,10,20,50,100}`` are m³/m³
hour-ending UTC averages (-99/-9999 missing codes removed). AWDB ``SMS`` is
percent at 2/4/8/20/40 in (÷100 → m³/m³), labelled in the station's fixed
standard-time offset and converted to UTC; suspect values are kept. Depths are
grouped by the nearest standard depth (5, 10, 20, 50, 100 cm). ``probe_daily``
gives the UTC-day mean of one depth class from at least 18 hourly values. No
uncertainty is reported by either network.
"""

from datetime import date, datetime, timedelta, timezone
import json
from urllib.parse import urlencode

import pandas as pd

from maps.station_catalogs import Catalog

AWDB = "https://wcc.sc.egov.usda.gov/awdbRestApi/services/v1/"
USCRN = "https://www.ncei.noaa.gov/pub/data/uscrn/products/hourly02/{year}/CRNH0203-{year}-{name}.txt"
# GNSS site -> probe: ("USCRN", station file name) or ("AWDB", (state, network, station name))
PAIRS = {
    "COPR": ("USCRN", "CA_Santa_Barbara_11_W"), "KSU1": ("USCRN", "KS_Manhattan_6_SSW"),
    "P476": ("USCRN", "CA_Fallbrook_5_NE"), "P183": ("USCRN", "CA_Bodega_6_WSW"),
    "P020": ("AWDB", ("WA", "SCAN", "Lind #1")), "P682": ("AWDB", ("WY", "SNTL", "Salt River Summit")),
    "P351": ("AWDB", ("ID", "SNTL", "Galena Summit")),
}
STANDARD_DEPTHS_CM = [5, 10, 20, 50, 100]


def depth_class(depth_cm: float) -> int:
    """Index of the nearest standard depth."""
    return min(range(len(STANDARD_DEPTHS_CM)), key=lambda k: abs(STANDARD_DEPTHS_CM[k] - depth_cm))


def label(kind: str, ref) -> str:
    """Display name of a probe, e.g. "USCRN Manhattan 6 SSW" or "SNOTEL Galena Summit"."""
    if kind == "USCRN":
        return "USCRN " + ref.split("_", 1)[1].replace("_", " ")
    return f"{'SNOTEL' if ref[1] == 'SNTL' else ref[1]} {ref[2]}"


def uscrn_hourly(catalog: Catalog, name: str, start: date, end: date) -> tuple[pd.DataFrame, tuple]:
    """Long table (time_utc, depth_cm, vwc) and (lat, lon) from USCRN hourly02 yearly files."""
    rows, where = [], None
    for year in range(start.year, end.year + 1):
        for line in catalog.get(USCRN.format(year=year, name=name)).decode().splitlines():
            f = line.split()
            time = datetime.strptime(f[1] + f[2].zfill(4), "%Y%m%d%H%M").replace(tzinfo=timezone.utc)
            where = (float(f[7]), float(f[6]))
            if not start <= time.date() <= end:
                continue
            for depth, raw in zip(STANDARD_DEPTHS_CM, f[28:33]):
                if float(raw) > -99:
                    rows.append((time, depth, float(raw)))
    return pd.DataFrame(rows, columns=["time_utc", "depth_cm", "vwc"]), where


def awdb_hourly(catalog: Catalog, state: str, network: str, name: str, start: date, end: date
                ) -> tuple[pd.DataFrame, tuple, str]:
    """Long table (time_utc, depth_cm, vwc) for every SMS depth, (lat, lon) and station triplet."""
    # AWDB rejects returnStationElements on wildcard queries: find the triplet, then ask for its elements.
    stations = json.loads(catalog.get(AWDB + "stations?" + urlencode({"stationTriplets": f"*:{state}:{network}"})))
    (triplet,) = [s["stationTriplet"] for s in stations if s["name"] == name]
    (station,) = json.loads(catalog.get(AWDB + "stations?" + urlencode(
        {"stationTriplets": triplet, "returnStationElements": "true"})))
    depths = sorted({-e["heightDepth"] for e in station["stationElements"]
                     if e["elementCode"] == "SMS" and e["durationName"] == "HOURLY"})
    body = json.loads(catalog.get(AWDB + "data?" + urlencode({
        "stationTriplets": station["stationTriplet"], "elements": ",".join(f"SMS:-{d}:1" for d in depths),
        "duration": "HOURLY", "beginDate": str(start - timedelta(days=1)), "endDate": str(end + timedelta(days=1)),
        "returnFlags": "true", "returnSuspectData": "true", "periodRef": "END"})))
    offset = timezone(timedelta(hours=station["dataTimeZone"]))
    rows = []
    for channel in body[0]["data"]:
        element = channel["stationElement"]
        if element["storedUnitCode"] != "pct":
            raise ValueError(f"{name}: unexpected SMS units {element['storedUnitCode']}")
        depth_cm = -element["heightDepth"] * 2.54
        for v in channel["values"]:
            time = datetime.fromisoformat(v["date"]).replace(tzinfo=offset).astimezone(timezone.utc)
            if v.get("value") is not None and start <= time.date() <= end:
                rows.append((time, depth_cm, v["value"] / 100))
    return pd.DataFrame(rows, columns=["time_utc", "depth_cm", "vwc"]), (station["latitude"], station["longitude"]), \
        station["stationTriplet"]


def hourly(catalog: Catalog, site: str, start: date, end: date) -> tuple[pd.DataFrame, tuple, str]:
    """The probe paired with ``site``: hourly long table, its (lat, lon) and its display name."""
    kind, ref = PAIRS[site]
    if kind == "USCRN":
        table, where = uscrn_hourly(catalog, ref, start, end)
    else:
        table, where, _ = awdb_hourly(catalog, *ref, start, end)
    return table, where, label(kind, ref)


def probe_daily(hourly: pd.DataFrame, depth_index: int, min_hours: int = 18) -> pd.Series:
    """UTC-day mean (m³/m³) of one standard depth class, with >= ``min_hours`` values (empty if none)."""
    h = hourly[hourly["depth_cm"].map(depth_class) == depth_index]
    if h.empty:   # e.g. a station whose sensors reported only missing codes in the window
        return pd.Series(dtype=float)
    stats = h.groupby(h["time_utc"].dt.date)["vwc"].agg(["mean", "count"])
    return stats["mean"].where(stats["count"] >= min_hours)
