"""Reproduce the optional strict date cut against public Gaia transit metadata."""

import argparse
import csv
import io
from pathlib import Path

import requests
from astropy.time import Time

from motion import B_ID, ROOT, URL, read

QUERY = (
    "SELECT TOP 999 * FROM gaiadr4.rvs_transit_description "
    "WHERE source_id IN (3122969475108587520,3122969475108584320)"
)


def fetch(url, params=None):
    r = requests.get(url, params=params, timeout=90)
    r.raise_for_status()
    return list(csv.DictReader(io.StringIO(r.content.decode())))


def screen(meta, data):
    ccd = {m["transit_id"]: m for m in meta if m["source_id"] == B_ID}
    reject = set()
    dates = []
    for row in data:
        assert row["source_id"] == B_ID and row["rv_validity_flag"] == "true"
        time = Time(2455197.5, float(row["obs_time_rv"]), scale="tcb", format="jd")
        day = time.tdb.isot[:10]
        dates.append(day)
        m = ccd[row["transit_id"]]
        if (
            row["outlier_status"] != "0"
            or m["is_ccd_valid"].replace(" ", "") != "(true,true,true)"
            or m["ccd_status"].replace(" ", "") != "(2097152,2097152,2097152)"
        ):
            reject.add(day)
    assert len(ccd) >= len(data) == 28
    assert sorted(dates) == sorted(
        r["day_tdb"] for r in read(ROOT / "motion-samples.csv")
    )
    print(
        "Surviving dates and visits",
        len(set(dates) - reject),
        sum(d not in reject for d in dates),
    )
    print(sorted(reject))
    return reject


if __name__ == "__main__":
    from envelope import STRICT_DAYS

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--offline", type=Path)
    folder = parser.parse_args().offline
    if folder:
        metadata = read(folder / "rvs_transit_description.csv")
        epochs = read(folder / "B-EPOCH_PARAMETERS_RVS_SINGLE.csv")
    else:
        metadata = fetch(
            "https://gea.esac.esa.int/tap-server/tap/sync",
            {"request": "doQuery", "lang": "ADQL", "format": "csv", "query": QUERY},
        )
        epochs = fetch(URL)
    assert screen(metadata, epochs) == STRICT_DAYS
