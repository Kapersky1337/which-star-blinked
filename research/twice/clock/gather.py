"""Snapshot timing columns only. No downloads. Argument 1 supplies contrast, argument 2 timing, others FITS folders."""

import csv
import hashlib
import sys
from pathlib import Path

from astropy.io import fits


def table(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def save(path, rows):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=rows[0].keys())
        w.writeheader()
        w.writerows(rows)


def gather(paths):
    contrast, december, *headers = map(Path, paths)
    inputs = [
        (
            contrast / "point.csv",
            "expid field filtercode ccdid qid obsdate obsjd exptime filefracday",
        ),
        (contrast / "times.csv", "expid tic band bjd_minus_2457000 delta inside"),
        (december / "newcenters.csv", "event test offset_min"),
        (december / "individual.csv", "sector label center"),
    ]
    manifest = []
    for src, columns in inputs:
        keep = [{k: row[k] for k in columns.split()} for row in table(src)]
        save(src.name, keep)
        manifest.append(
            {
                "name": src.name,
                "source_sha256": hashlib.sha256(src.read_bytes()).hexdigest(),
                "selected_sha256": hashlib.sha256(
                    Path(src.name).read_bytes()
                ).hexdigest(),
            }
        )
    save("inputs.csv", manifest)
    hcols = [
        "EXPID",
        "FILTERID",
        "DBFIELD",
        "CCD_ID",
        "QID",
        "OBSJD",
        "OBSMJD",
        "EXPTIME",
        "SHUTOPEN",
        "SHUTCLSD",
        "OBSLON",
        "OBSLAT",
        "OBSALT",
        "FILENAME",
    ]
    captured = {}
    metadata = {r["expid"]: r for r in table(contrast / "point.csv")}
    for folder in headers:
        for p in sorted(folder.glob("*.fits")):
            if p.stem not in metadata:
                continue
            try:
                h = fits.getheader(p)
            except OSError:
                continue
            if any(k not in h for k in hcols):
                continue
            keep = {k: h[k] for k in hcols}
            assert p.stem == str(h["EXPID"])
            candidate = metadata[p.stem]
            assert candidate["filefracday"] in h["FILENAME"]
            assert int(candidate["field"]) == h["DBFIELD"]
            assert p.stem not in captured or keep == captured[p.stem]
            captured[p.stem] = keep
    save("headers.csv", [captured[k] for k in sorted(captured, key=int)])
    print("Header records", len(captured))


if __name__ == "__main__":
    gather(sys.argv[1:])
