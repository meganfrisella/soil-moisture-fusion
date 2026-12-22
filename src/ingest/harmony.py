"""NASA Harmony subsetting requests, cached one directory per request.

Harmony (https://harmony.earthdata.nasa.gov) runs services registered for a
collection on NASA's side and returns only the requested variables and region:
``sds/HOSS`` box subsets of gridded HDF5/netCDF products (one output file per
input granule) and ``giovanni-time-series-adapter`` point time series (one CSV).
Requests go through ``harmony-py`` with Earthdata credentials from
``nisar.catalog.earthdata_credentials``.

Each request is cached in ``<cache_dir>/<label>/``: ``request.json`` records the
collection, variables, region, UTC time window, the Harmony job ID, its final
status and the downloaded file names. A directory whose recorded request
matches, whose job finished ``successful`` and whose files all exist and pass
validation is reused without contacting Harmony. Jobs are submitted with
``skip_preview`` so large ones are not paused for approval; a recorded job that
is still paused or running is resumed and awaited rather than resubmitted. Box
subsets must yield one file per input granule.
"""

from datetime import datetime
import json
from pathlib import Path
import shutil

HDF5_SIGNATURE = b"\x89HDF\r\n\x1a\n"
MANIFEST = "request.json"


def _validate(path: Path) -> None:
    """Reject empty files, non-HDF5 netCDF-4 files and CSVs without a header line."""
    head = path.read_bytes()[:64]
    if not head:
        raise ValueError(f"{path} is empty")
    if path.suffix in (".nc4", ".nc", ".h5") and not head.startswith(HDF5_SIGNATURE):
        raise ValueError(f"{path} is not netCDF-4/HDF5")
    if path.suffix == ".csv" and b"," not in head:
        raise ValueError(f"{path} is not a CSV")


def describe(collection_id: str, variables: list[str], start: datetime, stop: datetime,
             bbox: tuple[float, float, float, float] | None = None, point: tuple[float, float] | None = None,
             output_format: str | None = None) -> dict:
    """JSON-serialisable request record; ``bbox`` is (west, south, east, north), ``point`` (lon, lat), degrees."""
    return {"collection_id": collection_id, "variables": list(variables), "start_utc": start.isoformat(),
            "stop_utc": stop.isoformat(), "bbox_wsen_deg": list(bbox) if bbox else None,
            "point_lon_lat_deg": list(point) if point else None, "format": output_format}


def cached(directory: Path, request: dict) -> list[Path] | None:
    """Files of a completed matching request in ``directory``, or None."""
    manifest = Path(directory) / MANIFEST
    if not manifest.exists():
        return None
    record = json.loads(manifest.read_text())
    if record.get("request") != request or record.get("status") != "successful":
        return None
    files = [Path(directory) / name for name in record.get("files", [])]
    if not files or not all(f.exists() for f in files):
        return None
    for f in files:
        _validate(f)
    return files


def _wait(client, job: str) -> dict:
    """Wait for a job, resuming it if Harmony paused it; return its final status record."""
    for _ in range(3):
        client.wait_for_processing(job, show_progress=False)
        status = client.status(job)
        if status["status"] == "paused":
            client.resume(job)
            continue
        return status
    return client.status(job)


def fetch(cache_dir: Path, label: str, request: dict, client=None, rename: str | None = None) -> list[Path]:
    """Return the request's files, submitting or resuming a Harmony job only when the cache lacks them.

    ``rename`` gives the single output file a fixed name (time-series jobs return one
    file named ``proxy-timeseries``).
    """
    directory = Path(cache_dir) / label
    files = cached(directory, request)
    if files is not None:
        return files
    from harmony import BBox, Client, Collection, Request, WKT
    from nisar.catalog import earthdata_credentials

    client = client or Client(auth=earthdata_credentials())
    manifest = directory / MANIFEST
    record = json.loads(manifest.read_text()) if manifest.exists() else {}
    job = record.get("harmony_job_id") if record.get("request") == request else None
    if job is None:
        spatial = None
        if request["bbox_wsen_deg"]:
            spatial = BBox(*request["bbox_wsen_deg"])
        elif request["point_lon_lat_deg"]:
            spatial = WKT("POINT ({} {})".format(*request["point_lon_lat_deg"]))
        job = client.submit(Request(
            collection=Collection(id=request["collection_id"]), spatial=spatial, variables=request["variables"],
            temporal={"start": datetime.fromisoformat(request["start_utc"]),
                      "stop": datetime.fromisoformat(request["stop_utc"])},
            format=request["format"], skip_preview=True))
    status = _wait(client, job)
    if status["status"] != "successful":
        raise RuntimeError(f"{label}: Harmony job {job} ended {status['status']}: {status.get('message')}")
    if directory.exists():
        shutil.rmtree(directory)
    directory.mkdir(parents=True)
    paths = [Path(future.result()) for future in client.download_all(job, directory=str(directory), overwrite=True)]
    if rename:
        if len(paths) != 1:
            raise ValueError(f"{label}: expected one output file to rename, got {len(paths)}")
        paths = [paths[0].rename(directory / rename)]
    elif request["bbox_wsen_deg"] and status.get("num_input_granules") not in (None, len(paths)):
        raise RuntimeError(f"{label}: {len(paths)} files for {status['num_input_granules']} input granules")
    for path in paths:
        _validate(path)
    manifest.write_text(json.dumps({"request": request, "harmony_job_id": job, "status": status["status"],
                                    "num_input_granules": status.get("num_input_granules"),
                                    "files": sorted(p.name for p in paths)}, indent=2) + "\n")
    return sorted(paths)
