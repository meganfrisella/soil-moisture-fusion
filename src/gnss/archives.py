"""Discover and cache daily GNSS RINEX observation files for a site and UTC day.

Product priority per site-day, chosen so GPS L2C SNR is used whenever an
archive provides it:

1. EarthScope GAGE RINEX 3 daily file (``01D``; 15 s preferred over 30 s),
   requires an EarthScope bearer token; L2C is explicit (S2L/S2X/S2S).
2. EarthScope reflectometry ("special") RINEX 2.11 daily file (token), for NOTA
   member sites: files UNAVCO set aside for reflectometry users with L2C SNR in
   ``S2`` (gnssrefl ``rinex2snr -archive special``; years 2009–2018, a handful of
   sites such as P038, P360, NWOT). Standard PBO RINEX 2 files from Trimble
   NetRS receivers carry semi-codeless L2 P(Y) SNR in ``S2`` instead, which
   fails gnssrefl's L2C amplitude QC, so this archive outranks them.
3. NOAA CORS Network RINEX 2 daily Hatanaka file on AWS NODD (anonymous;
   decimated to 30 s after 30 days), for NCN member sites.
4. EarthScope GAGE RINEX 2 daily file (token), for NOTA member sites.
5. SOPAC Garner RINEX 2 daily Hatanaka file (anonymous), for sites tagged
   ``SOPAC`` (e.g. BARD and other California networks absent from NCN/NOTA).
   Its ``S2`` may be semi-codeless L2 P(Y), so L2C is unverified.

Day directories are UTC/GPS calendar days as named by each archive. Listings
and files are cached under ``<cache>/listings`` and ``<cache>/raw``; existing
raw files are verified (full decompression and a RINEX header) before reuse,
and only missing products are downloaded. The EarthScope token comes from
``earthscope_token`` (environment, the SDK device-flow file written by
``scripts/earthscope_login.py`` and refreshed automatically, ``es login`` files,
then ``~/.earthscope/config``); expired tokens and authorisation refusals stop
the run instead of being recorded as missing data. The token is never written
to disk or logs by this module.
"""

import base64
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import dataclass
from datetime import date, datetime, timezone
import json
import os
from pathlib import Path
import re
import time
import urllib.error
import urllib.request

from gnss.rinex import decompress, parse_header, read_header_text
from ingest.downloads import copy_response, publish_file

EARTHSCOPE_RINEX3 = "https://data.earthscope.org/archive/gnss/rinex3/obs"
EARTHSCOPE_RINEX2 = "https://data.earthscope.org/archive/gnss/rinex/obs"
EARTHSCOPE_REFLECTOMETRY = "https://data.earthscope.org/archive/gnss/products/reflectometry"
NCN_RINEX2 = "https://noaa-cors-pds.s3.amazonaws.com/rinex"
SOPAC_RINEX2 = "https://garner.ucsd.edu/pub/rinex"
EARTHSCOPE_CONFIG = Path("~/.earthscope/config")
EARTHSCOPE_SDK_TOKENS = Path("~/.earthscope/sso_tokens.json")
EARTHSCOPE_CLI_TOKENS = (Path("~/.earthscope/default/tokens.json"), Path("~/.earthscope/tokens.json"))
RINEX3_DAILY_RE = r"^{site}\d\d[A-Z]{{3}}_[RSU]_{yyyy}{ddd}0000_01D_(\d\d)S_MO\.crx\.gz$"


@dataclass(frozen=True)
class Product:
    """One daily observation file to fetch."""

    site: str
    day: date
    source: str          # earthscope_rinex3 | earthscope_reflectometry | ncn_rinex2 | earthscope_rinex2 | sopac_rinex2
    url: str
    filename: str
    needs_token: bool

    @property
    def rinex_version(self) -> int:
        """Major RINEX version implied by the source."""
        return 3 if self.source == "earthscope_rinex3" else 2


class EarthScopeTokenError(RuntimeError):
    """No usable EarthScope token, or the archive rejected the one in use."""


def token_expiry(token: str) -> datetime | None:
    """UTC expiry (``exp`` claim) of a JWT access token; None if it is not a JWT with ``exp``."""
    try:
        payload = token.split(".")[1]
        claims = json.loads(base64.urlsafe_b64decode(payload + "=" * (-len(payload) % 4)))
        return datetime.fromtimestamp(claims["exp"], timezone.utc)
    except (IndexError, KeyError, ValueError, TypeError):
        return None


def _sdk_token(path: Path) -> str | None:
    """Access token from an EarthScope SDK device-flow file, refreshed with its refresh token if near expiry."""
    if not path.exists():
        return None
    from earthscope_sdk.auth.device_code_flow import DeviceCodeFlowSimple
    flow = DeviceCodeFlowSimple(path)
    try:
        return flow.get_access_token_refresh_if_necessary()
    except Exception:  # unreadable or unrefreshable: fall back to the stored token so its expiry is reported
        try:
            return json.loads(path.read_text()).get("access_token")
        except ValueError:
            return None


def _token_candidates(config: Path, sdk_tokens: Path, cli_tokens: tuple[Path, ...]):
    """(source, token) pairs in priority order; missing sources are skipped."""
    if os.environ.get("EARTHSCOPE_TOKEN"):
        yield "EARTHSCOPE_TOKEN", os.environ["EARTHSCOPE_TOKEN"]
    token = _sdk_token(sdk_tokens.expanduser())
    if token:
        yield str(sdk_tokens), token
    for path in cli_tokens:
        path = path.expanduser()
        if path.exists():
            try:
                token = json.loads(path.read_text()).get("access_token")
            except ValueError:
                token = None
            if token:
                yield str(path), token
    path = config.expanduser()
    if path.exists():
        match = re.search(r"^\s*EARTHSCOPE_TOKEN\s*=\s*['\"]?([^'\"\s]+)", path.read_text(), re.M)
        if match:
            yield str(config), match[1]


def earthscope_token(config: Path = EARTHSCOPE_CONFIG, sdk_tokens: Path = EARTHSCOPE_SDK_TOKENS,
                     cli_tokens: tuple[Path, ...] = EARTHSCOPE_CLI_TOKENS, now: datetime | None = None) -> str | None:
    """Return the first unexpired EarthScope bearer token, or None if no source holds one.

    Sources, in order: ``EARTHSCOPE_TOKEN``; the EarthScope SDK device-flow file
    (``scripts/earthscope_login.py``; refreshed automatically); ``es login`` token
    files; ``EARTHSCOPE_TOKEN=`` in ``config``. Expired tokens are skipped; if every
    token found has expired, raise ``EarthScopeTokenError`` naming each source and
    expiry, because EarthScope answers some expired-token requests with 404 that
    would otherwise read as missing data.
    """
    now = now or datetime.now(timezone.utc)
    expired = []
    for source, token in _token_candidates(config, sdk_tokens, cli_tokens):
        expiry = token_expiry(token)
        if expiry is None or expiry > now:
            return token
        expired.append(f"{source} (expired {expiry:%Y-%m-%d %H:%M} UTC)")
    if expired:
        raise EarthScopeTokenError("EarthScope token expired: " + "; ".join(expired)
                                   + ". Run `pixi run python scripts/earthscope_login.py` to log in again.")
    return None


def _doy(day: date) -> str:
    return f"{day.timetuple().tm_yday:03d}"


def _listing(cache_dir: Path, root: str, day: date) -> str:
    """Fetch (or reuse) the public directory listing for one archive day; '' if the day has no directory."""
    name = root.split("/archive/")[-1].replace("/", "_")
    path = cache_dir / "listings" / name / f"{day.year}{_doy(day)}.html"
    if not path.exists() or path.stat().st_size == 0:
        try:
            with urllib.request.urlopen(f"{root}/{day.year}/{_doy(day)}/", timeout=120) as response:
                body = response.read()
        except urllib.error.HTTPError as error:
            if error.code == 404:   # e.g. reflectometry archive outside 2009-2018; not cached
                return ""
            raise
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(body)
    return path.read_text(errors="replace")


def pick_rinex3(listing: str, site: str, day: date) -> str | None:
    """Choose the daily RINEX 3 filename for ``site`` from a listing: shortest interval, R before S/U."""
    pattern = re.compile(RINEX3_DAILY_RE.format(site=site.upper(), yyyy=day.year, ddd=_doy(day)))
    names = {n for n in re.findall(r"[A-Z0-9]{9}_[RSU]_\d{11}_01D_\d\dS_MO\.crx\.gz", listing) if pattern.match(n)}
    if not names:
        return None
    return min(names, key=lambda n: (int(pattern.match(n)[1]), n[10] != "R", n))


def _exists(url: str, attempts: int = 3) -> bool:
    """HEAD request for anonymous archives; False on HTTP 403/404. Connection errors are retried."""
    for attempt in range(attempts):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, method="HEAD"), timeout=60) as response:
                return response.status == 200
        except urllib.error.HTTPError as error:
            if error.code in (403, 404):
                return False
            raise
        except (urllib.error.URLError, ConnectionError, TimeoutError):
            if attempt == attempts - 1:
                raise
            time.sleep(5 * (attempt + 1))


def find_product(site: str, networks: list[str], day: date, cache_dir: Path) -> Product | None:
    """Return the highest-priority daily product available for ``site`` on ``day``."""
    site_lc, doy, yy = site.lower(), _doy(day), f"{day.year % 100:02d}"
    if "NOTA" in networks:
        name = pick_rinex3(_listing(cache_dir, EARTHSCOPE_RINEX3, day), site, day)
        if name:
            return Product(site, day, "earthscope_rinex3", f"{EARTHSCOPE_RINEX3}/{day.year}/{doy}/{name}", name, True)
        name = f"{site_lc}{doy}0.{yy}o.gz"
        if name in _listing(cache_dir, EARTHSCOPE_REFLECTOMETRY, day):
            return Product(site, day, "earthscope_reflectometry",
                           f"{EARTHSCOPE_REFLECTOMETRY}/{day.year}/{doy}/{name}", name, True)
    if "NCN" in networks:
        name = f"{site_lc}{doy}0.{yy}d.gz"
        url = f"{NCN_RINEX2}/{day.year}/{doy}/{site_lc}/{name}"
        if _exists(url):
            return Product(site, day, "ncn_rinex2", url, name, False)
    if "NOTA" in networks:
        name = f"{site_lc}{doy}0.{yy}d.Z"
        if name in _listing(cache_dir, EARTHSCOPE_RINEX2, day):
            return Product(site, day, "earthscope_rinex2", f"{EARTHSCOPE_RINEX2}/{day.year}/{doy}/{name}", name, True)
    if "SOPAC" in networks:
        name = f"{site_lc}{doy}0.{yy}d.Z"
        url = f"{SOPAC_RINEX2}/{day.year}/{doy}/{name}"
        if _exists(url):
            return Product(site, day, "sopac_rinex2", url, name, False)
    return None


def raw_path(product: Product, cache_dir: Path) -> Path:
    """Cache location of a product's original compressed file."""
    return cache_dir / "raw" / product.source / str(product.day.year) / _doy(product.day) / product.filename


def _validate(path: Path) -> None:
    """Reject files that do not fully decompress to a RINEX observation file."""
    data = decompress(path)
    if b"END OF HEADER" not in data[:200_000]:
        raise ValueError(f"{path}: decompressed content has no RINEX header")
    parse_header(read_header_text(path))


def download(product: Product, cache_dir: Path, token: str | None) -> Path:
    """Verify a cached product or download it atomically; return its path."""
    target = raw_path(product, cache_dir)
    headers = {}
    if product.needs_token and not target.exists():
        if not token:
            raise EarthScopeTokenError("EarthScope token required: run `pixi run python scripts/earthscope_login.py` "
                                       "or set EARTHSCOPE_TOKEN")
        headers["Authorization"] = f"Bearer {token}"
    request = urllib.request.Request(product.url, headers=headers)
    try:
        publish_file(target, lambda handle: copy_response(request, handle), _validate)
    except urllib.error.HTTPError as error:
        # The public listing says the file exists, so a refusal here is an authorisation problem, not missing data.
        if product.needs_token and error.code in (401, 403, 404):
            raise EarthScopeTokenError(f"EarthScope refused {product.filename} (HTTP {error.code}) although the "
                                       "archive listing has it; the token is invalid or lacks access") from error
        raise
    return target


def fetch_products(stations: list[dict], days: list[date], cache_dir: Path, workers: int) -> dict:
    """Find and download each site-day product; return {(site, day): (Product, Path) | None}.

    ``stations`` are dicts with ``id`` and ``networks`` (``NCN``/``NOTA``/``SOPAC``). Download
    failures are printed and the site-day is returned as missing, except EarthScope
    authorisation failures (``EarthScopeTokenError``), which stop the run.
    """
    found = {}
    for day in days:
        for station in stations:
            found[(station["id"], day)] = find_product(station["id"], station["networks"], day, cache_dir)
    needs_token = any(product.needs_token and not raw_path(product, cache_dir).exists()
                      for product in found.values() if product)
    token = earthscope_token() if needs_token else None
    if needs_token and not token:
        raise EarthScopeTokenError("EarthScope token required: run `pixi run python scripts/earthscope_login.py` "
                                   "or set EARTHSCOPE_TOKEN")
    results = {key: None for key in found}
    with ThreadPoolExecutor(max_workers=workers) as pool:
        futures = {pool.submit(download, product, cache_dir, token): key
                   for key, product in found.items() if product}
        for done, future in enumerate(as_completed(futures), 1):
            key = futures[future]
            try:
                results[key] = (found[key], future.result())
            except EarthScopeTokenError:
                for pending in futures:
                    pending.cancel()
                raise
            except Exception as error:  # record and continue; the site-day counts as missing
                print(f"download failed {key[0]} {key[1]}: {error}", flush=True)
            if done % 50 == 0:
                print(f"downloaded/verified {done}/{len(futures)}", flush=True)
    return results
