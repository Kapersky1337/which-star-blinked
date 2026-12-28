"""List exposures at A from the frozen IRSA positional query."""

import csv

import numpy as np
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.time import Time
from astropy.utils import iers

iers.conf.auto_download = False
period = 20.15665269
limit = 0.0847


def rows(file):
    with open(file) as f:
        return list(csv.DictReader(f))


def url(r):
    n = r["filefracday"]
    name = f"ztf_{n}_{int(r['field']):06d}_{r['filtercode']}_c{int(r['ccdid']):02d}_o_q{r['qid']}_sciimg.fits"
    return f"https://irsa.ipac.caltech.edu/ibe/data/ztf/products/sci/{n[:4]}/{n[4:8]}/{n[8:]}/{name}?center=92.03255,0.70510&size=252arcsec&gzip=false"


def main():
    data = sorted(rows("point.csv"), key=lambda e: e["obsjd"])
    known = {r["expid"]: r for r in rows("times.csv") if r["tic"] == "232274475"}
    assert len({r["expid"] for r in data}) == len(data) == 1072
    assert set(known) <= {r["expid"] for r in data}
    loc = EarthLocation.from_geodetic(-116.86, 33.36, 1706)
    a = SkyCoord(92.0301165, 0.7034401, unit="deg")
    t = Time(
        [float(e["obsjd"]) + float(e["exptime"]) / 172800 for e in data],
        format="jd",
        scale="utc",
        location=loc,
    )
    bjd = (t.tdb + t.light_travel_time(a)).jd - 2457000
    deep = (bjd - 1486.45488281 + period / 2) % period - period / 2
    shallow = (bjd - 1483.80941343 + period / 2) % period - period / 2
    offset = np.minimum(abs(deep), abs(shallow))
    ids = []
    for i, e in enumerate(data):
        if offset[i] > limit:
            continue
        ids.append(i)
        for sign in [-1, 1]:
            choices = [
                (abs(bjd[i] - bjd[j]), j)
                for j, f in enumerate(data)
                if f["field"] == e["field"]
                and f["filtercode"] == e["filtercode"]
                and f["infobits"] == "0"
                and sign * (j - i) > 0
                and offset[j] > 0.45
            ]
            ids.extend(j for dt, j in sorted(choices)[:2])
    todo = []
    times = []
    for i, e in enumerate(data):
        k = e["expid"]
        if k in known:
            times.append(86400 * (bjd[i] - float(known[k]["bjd_minus_2457000"])))
        if i not in ids and e["filtercode"] != "zr":
            continue
        event = (
            "deep"
            if abs(deep[i]) <= limit
            else "shallow"
            if abs(shallow[i]) <= limit
            else "other"
        )
        priority = (
            0 if event != "other" else 1 if i in ids else 2 if k not in known else 3
        )
        item = {
            "priority": priority,
            "expid": k,
            "known": int(k in known),
            "kind": event,
            "deep_h": round(24 * deep[i], 6),
            "shallow_h": round(24 * shallow[i], 6),
            "bjd": round(bjd[i], 8),
            "url": url(e),
        }
        item.update(
            {
                a: e[a]
                for a in [
                    "infobits",
                    "filefracday",
                    "filtercode",
                    "obsdate",
                    "field",
                    "ccdid",
                    "qid",
                    "seeing",
                ]
            }
        )
        todo.append(item)
        if priority == 0:
            print(
                k,
                e["obsdate"][:10],
                e["filtercode"],
                event,
                round(24 * min((deep[i], shallow[i]), key=abs), 3),
                item["known"],
                item["infobits"],
                e["field"],
            )
    print("clock residual [s]", np.percentile(times, [0, 50, 100]), "total", len(todo))
    with open("queue.csv", "w") as f:
        w = csv.DictWriter(f, list(todo[0]))
        w.writeheader()
        w.writerows(
            sorted(
                todo,
                key=lambda x: (
                    x["priority"],
                    x["known"],
                    x["infobits"] != "0",
                    -x["bjd"],
                ),
            )
        )


if __name__ == "__main__":
    main()
