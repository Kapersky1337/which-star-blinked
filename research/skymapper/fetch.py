"""Fetch public archive files, then check them locally. No accounts are needed."""

import csv
import hashlib
import json
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.parse import urlsplit

import requests

ROOT = Path(__file__).resolve().parent
CACHE = ROOT / "cache"


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def stable(raw, path):
    if path.name == "ptf_sources-A-g.txt":
        # Ignore temporary service paths and timestamps. This query is a zero-count coverage test only.
        return digest(
            "\n".join(
                s.strip()
                for s in raw.decode().splitlines()
                if "RowsRetrieved" in s or "SKYAREA" in s or "DATABASE" in s
            ).encode()
        )
    if path.suffix == ".fits":
        from io import BytesIO

        from astropy.io import fits

        z, h = fits.getdata(BytesIO(raw), header=True)
        keys = (
            "MJD-OBS",
            "TIMESYS",
            "EXPTIME",
            "NAXIS1",
            "NAXIS2",
            "CTYPE1",
            "CTYPE2",
            "CRPIX1",
            "CRPIX2",
            "CRVAL1",
            "CRVAL2",
            "CD1_1",
            "CD1_2",
            "CD2_1",
            "CD2_2",
        )
        meta = json.dumps({k: h.get(k) for k in keys})
        return digest(meta.encode() + z.tobytes())
    if path.suffix == ".csv":
        rows = list(csv.reader(raw.decode("utf-8-sig").splitlines()))
        # TAP does not guarantee consistent row ordering.
        if rows:
            return digest(json.dumps([rows[0], sorted(rows[1:])]).encode())
    if path.name == "warps.txt":
        return digest("\n".join(sorted(raw.decode().splitlines())).encode())
    return digest(raw)


def inputs():
    return json.loads((ROOT / "sources.json").read_text())


def check(src, raw):
    if (
        digest(raw) != src["sha256"]
        and stable(raw, Path(src["name"])) != src["sorted_sha256"]
    ):
        raise ValueError(
            f"Archive content changed for {src['name']}. Review before comparing results."
        )


def retrieve(src):
    name = Path(src["name"])
    parsed = urlsplit(src["url"])
    if (
        name.is_absolute()
        or ".." in name.parts
        or parsed.scheme != "https"
        or parsed.netloc
        not in {
            "api.skymapper.nci.org.au",
            "irsa.ipac.caltech.edu",
            "catalogs.mast.stsci.edu",
            "ps1images.stsci.edu",
        }
    ):
        raise ValueError(name)
    path = CACHE / name
    if path.exists():
        check(src, path.read_bytes())
        return
    path.parent.mkdir(exist_ok=True, parents=True)
    for attempt in range(4):
        try:
            with requests.get(src["url"], timeout=100, stream=True) as req:
                req.raise_for_status()
                raw = bytearray()
                for buf in req.iter_content(chunk_size=16384):
                    raw.extend(buf)
                    if len(raw) > 1500000:
                        raise ValueError("Unexpected file size")
                check(src, raw)
                path.write_bytes(raw)
                print(name, flush=True)
                return
        except (requests.RequestException, ValueError):
            if attempt == 3:
                raise
            time.sleep(2 ** (attempt + 1))


if __name__ == "__main__":
    with ThreadPoolExecutor(2) as ex:
        list(ex.map(retrieve, inputs()))
