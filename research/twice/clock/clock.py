"""Timing-only audit for 1072 IRSA rows. No network and no pixel or catalogue brightness values."""

import csv
import hashlib
from collections import Counter
from pathlib import Path

import erfa
import numpy as np
from astropy import units as u
from astropy.constants import c
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.time import Time, TimeDelta
from astropy.utils import iers

iers.conf.auto_download = False
iers.conf.auto_max_age = None
ROOT = Path(__file__).resolve().parent
P = 20.15665269
EPOCH = np.array([1486.45488281, 1483.80941343])
EVENT = ["deep", "shallow"]
WIDTH = 0.0847
RA = 92.0301165
DEC = 0.7034401
SITE = (-116.8598, 33.3573, 1668.0)


def rows(file):
    with (ROOT / file).open() as f:
        return list(csv.DictReader(f))


def write(file, data):
    with (ROOT / file).open("w", newline="") as f:
        w = csv.DictWriter(f, list(data[0]))
        w.writeheader()
        w.writerows(data)


def bjd(t):
    """Project Earth's barycentric position and rotating observatory vector onto a fixed ICRS ray."""
    tdb = t.tdb
    _, earth = erfa.epv00(tdb.jd1, tdb.jd2)
    lon, lat = np.deg2rad(SITE[:2])
    site = erfa.gd2gc(1, lon, lat, SITE[2])
    # This independent site check neglects sub-arcsecond polar motion.
    tt = t.tt
    ut1 = t.ut1
    rot = erfa.c2t06a(tt.jd1, tt.jd2, ut1.jd1, ut1.jd2, 0.0, 0.0)
    topo = (site @ rot) / u.au.to(u.m)
    ra, dec = np.deg2rad([RA, DEC])
    ray = np.array([np.cos(ra) * np.cos(dec), np.sin(ra) * np.cos(dec), np.sin(dec)])
    delay_s = (earth["p"] + topo) @ ray * u.au.to(u.m) / c.value
    return (tdb.jd1 - 2457000) + tdb.jd2 + delay_s / 86400


def phase(times):
    cycles = np.rint((times[:, None] - EPOCH) / P).astype(int)
    residual = times[:, None] - (EPOCH + cycles * P)
    return cycles, residual


def members(values):
    return {
        (int(keys[i]), EVENT[k]) for i, k in zip(*np.where(np.abs(values) <= WIDTH))
    }


def diff(a, b):
    return ",".join(f"{key}/{label}" for key, label in sorted(a - b))


def report(label, values, base):
    sel = members(values)
    assert {v for v in sel if v[0] not in old} == {
        v for v in base if v[0] not in old
    }, label
    new = {(key, ev) for key, ev in sel if key not in old}
    return {
        "test": label,
        "total": len(sel),
        "extra_count": len(new),
        "dropped": diff(base, sel),
        "gained": diff(sel, base),
    }


def residual_stats(name, v):
    return {
        "time_basis": name,
        "min_seconds": round(float(np.min(v)), 6),
        "median_seconds": round(float(np.median(v)), 6),
        "max_seconds": round(float(np.max(v)), 6),
    }


def timing_tests(epochs, base):
    results = []
    shifts = []
    for name, t in epochs.items():
        now = bjd(t)
        _, d = phase(now)
        assert members(d) == base, name
        results.append(report(name, d, base))
        shifts.append(residual_stats(name, 86400 * (now - reference)))
    for sec in [-120, -60, -30, 30, 60, 120]:
        results.append(report(f"both centers {sec:+d} s", delta - sec / 86400, base))
    for sec in [-4, -2, -1, 1, 2, 4]:
        results.append(report(f"period {sec:+d} s", delta - sec * cycles / 86400, base))
    write("conventions.csv", results)
    return shifts


def december(base):
    models = {}
    for r in rows("newcenters.csv"):
        models.setdefault(r["test"], {})[r["event"]] = float(r["offset_min"])
    assert len(models) == 48 and all(set(m) == set(EVENT) for m in models.values())
    changes = []
    historical = []
    for row in rows("individual.csv"):
        k = EVENT.index(row["label"])
        cycle = {6: 0, 33: 36, 87: 109}[int(row["sector"])]
        shift = 1440 * (float(row["center"]) - EPOCH[k] - cycle * P)
        historical.append([int(k == 0), int(k == 1), cycle, shift])
    for key, offset in models.items():
        updates = np.array([offset[k] for k in EVENT])
        values = delta - updates / 1440
        changes.append(
            dict(
                method="December only, period fixed",
                deep_epoch_sec=round(60 * updates[0], 6),
                shallow_epoch_sec=round(60 * updates[1], 6),
                p_shift_sec=0.0,
                **report(key, values, base),
            )
        )
        # A shared-period sensitivity fit with separate offsets to the 5 historical and 2 December centers.
        X = np.array([*historical, [1, 0, 144, updates[0]], [0, 1, 144, updates[1]]])
        beta = np.linalg.lstsq(X[:, :3], X[:, 3], rcond=None)[0]
        values = delta - (beta[:2] + cycles * beta[2]) / 1440
        changes.append(
            dict(
                method="Seven centers, refit period",
                deep_epoch_sec=round(beta[0] * 60, 6),
                shallow_epoch_sec=round(beta[1] * 60, 6),
                p_shift_sec=round(beta[2] * 60, 6),
                **report(key, values, base),
            )
        )
    write("refits.csv", changes)
    for event in EVENT:
        u = [m[event] for m in models.values()]
        print(event, "offsets min", np.percentile(u, [0, 50, 100]))
    for label in sorted({x["method"] for x in changes}):
        current = [x for x in changes if x["method"] == label]
        print(
            label,
            Counter(
                (x["total"], x["extra_count"], x["dropped"], x["gained"])
                for x in current
            ),
        )


def headers(times, selection):
    lines = rows("headers.csv")
    xyz = set()
    indices = []
    products = []
    for r in lines:
        i = np.where(keys == int(r["EXPID"]))[0].item()
        indices.append(i)
        m = data[i]
        assert (
            r["DBFIELD"] == m["field"]
            and r["CCD_ID"] == m["ccdid"]
            and r["QID"] == m["qid"]
        )
        assert m["filtercode"] == {"1": "zg", "2": "zr", "3": "zi"}[r["FILTERID"]]
        assert float(r["EXPTIME"]) == exposure[i]
        assert abs(float(r["OBSJD"]) - float(m["obsjd"])) < 1e-9
        assert abs(float(r["OBSMJD"]) + 2400000.5 - float(r["OBSJD"])) < 1e-9
        assert m["filefracday"] in r["FILENAME"]
        frac = m["filefracday"]
        img = f"ztf_{frac}_{int(m['field']):06d}_{m['filtercode']}_c{int(m['ccdid']):02d}_o_q{m['qid']}_sciimg.fits"
        url = f"https://irsa.ipac.caltech.edu/ibe/data/ztf/products/sci/{frac[:4]}/{frac[4:8]}/{frac[8:]}/{img}"
        products.append({"expid": r["EXPID"], "full_science_product": url})
        xyz.add(tuple(float(r[k]) for k in ["OBSLON", "OBSLAT", "OBSALT"]))
    write("products.csv", products)
    assert xyz == {SITE}
    assert {i for i, _ in selection} <= set(keys[indices])
    opened = Time([r["SHUTOPEN"] for r in lines], format="isot", scale="utc")
    closed = Time([r["SHUTCLSD"] for r in lines], format="isot", scale="utc")
    mid = opened + (closed - opened) * 0.5
    _, test = phase(bjd(mid))
    assert np.array_equal(abs(delta[indices]) <= WIDTH, abs(test) <= WIDTH)
    diff = (mid - times["obsjd_mid"][indices]).sec
    assert np.max(abs(diff)) < 3
    print(
        "Selected shutter mids [s]",
        np.percentile(
            [v for j, v in zip(indices, diff) if np.min(abs(delta[j])) <= WIDTH],
            [0, 50, 100],
        ),
    )
    print(
        "Header nominal JD minus shutter-open UTC [s]",
        np.percentile((times["obsjd_start"][indices] - opened).sec, [0, 50, 100]),
    )
    stats = residual_stats("shutter midpoint (header subset)", diff)
    print("header check", len(lines), stats)
    return stats, dict(zip(indices, diff))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    for x in rows("inputs.csv"):
        assert (
            hashlib.sha256((ROOT / x["name"]).read_bytes()).hexdigest()
            == x["selected_sha256"]
        )
    data = sorted(rows("point.csv"), key=lambda r: r["obsjd"])
    old = {int(r["expid"]): r for r in rows("times.csv")}
    keys = np.array([int(r["expid"]) for r in data])
    assert (
        len(data) == len(set(keys)) == 1072
        and len(old) == 634
        and old.keys() <= set(keys)
    )
    assert all(r["tic"] == "232274475" for r in old.values())
    exposure = np.array([float(r["exptime"]) for r in data])
    # Parse UTC timestamps independently through the floating Julian day, date string and product name.
    utc = Time([float(r["obsjd"]) for r in data], format="jd", scale="utc")
    assert all(r["obsdate"].endswith("+00") for r in data)
    date = Time([r["obsdate"][:-3] for r in data], format="iso", scale="utc")
    tags = [r["filefracday"] for r in data]
    name = Time(
        [f"{k[:4]}-{k[4:6]}-{k[6:8]}" for k in tags], format="iso", scale="utc"
    ) + TimeDelta([int(k[8:]) * 0.0864 for k in tags], format="sec")
    half = TimeDelta(exposure * 0.5, format="sec")
    times = {
        "obsjd_mid": utc + half,
        "obsjd_start": utc,
        "obsjd_end": utc + half * 2,
        "obsdate_mid": date + half,
        "obsdate_start": date,
        "filefracday_mid": name + half,
        "filefracday_start": name,
    }
    reference = bjd(times["obsjd_mid"])
    alt = Time(times["obsjd_mid"], location=EarthLocation.from_geodetic(*SITE))
    astropy_bjd = (
        alt.tdb + alt.light_travel_time(SkyCoord(RA, DEC, unit="deg"))
    ).jd - 2457000
    print("Astropy agreement (s)", np.max(abs(reference - astropy_bjd)) * 86400)
    assert np.max(abs(reference - astropy_bjd)) * 86400 < 0.001
    cycles, delta = phase(reference)
    base = members(delta)
    assert len(base) == 18
    assert {v for v in base if v[0] not in old} == {
        (v, "deep")
        for v in [
            115517097,
            218328350,
            323133980,
            323142333,
            333214878,
            333220396,
            333223706,
            335225758,
        ]
    }
    k = np.argmin(abs(delta), axis=1)
    residual = np.take_along_axis(delta, k[:, None], axis=1).ravel()
    print("Base", len(base), Counter((e in old, p) for e, p in base))
    shifted = timing_tests(times, base)
    header_summary, header_offsets = headers(times, base)
    shifted.append(header_summary)
    archive = []
    old_times = reference.copy()
    legacy = []
    for i, e in enumerate(keys):
        if e not in old:
            continue
        m = old[e]
        assert data[i]["filtercode"] == "z" + m["band"]
        old_times[i] = float(m["bjd_minus_2457000"])
        archive.append(old_times[i] - reference[i])
        legacy.append([1.0, cycles[i, 0], old_times[i] - float(m["delta"])])
        assert (
            abs(
                float(m["delta"])
                - (float(m["bjd_minus_2457000"]) - 1486.45 - cycles[i, 0] * 20.1569)
            )
            < 3.0e-8
        )
        assert int(m["inside"]) == int(abs(delta[i, 0]) <= WIDTH)
    shifted.append(
        residual_stats("original times.csv (634)", 86400 * np.array(archive))
    )
    design = np.array(legacy)
    print(
        "Inferred legacy deep clock",
        np.linalg.lstsq(design[:, :2], design[:, 2], rcond=None)[0],
    )
    assert members(phase(old_times)[1]) == base
    m = np.isin(keys, list(old))
    tstart = bjd(utc)
    shifted.append(
        residual_stats("original minus start (634)", 86400 * (old_times[m] - tstart[m]))
    )
    assert np.max(abs(old_times[m] - tstart[m])) * 86400 < 0.01
    write("offsets.csv", shifted)
    print("Old vs midpoint", shifted[-2])
    print("Old vs start", shifted[-1])
    summary = []
    for i, r in enumerate(data):
        record = {
            "expid": r["expid"],
            "archive_obsdate_utc": r["obsdate"][:-3],
            "filter": r["filtercode"],
            "field": r["field"],
            "old": int(keys[i] in old),
            "bjd_tdb_2457000": round(reference[i], 10),
            "nearest": EVENT[k[i]],
            "cycle": cycles[i, k[i]],
            "offset_minutes": round(residual[i] * 1440, 6),
            "inside_margin_s": round(86400 * (WIDTH - abs(residual[i])), 4),
            "selected": int(abs(residual[i]) <= WIDTH),
            "shutter_minus_metadata_mid_s": round(header_offsets[i], 5)
            if i in header_offsets
            else "",
        }
        summary.append(record)
    write("all.csv", summary)
    write("selected.csv", [s for s in summary if s["selected"]])
    print("Nearest edges")
    for s in sorted(summary, key=lambda x: abs(x["inside_margin_s"]))[:9]:
        print(
            s["expid"],
            s["old"],
            s["nearest"],
            s["offset_minutes"],
            s["inside_margin_s"],
        )
    margins = np.abs(np.abs(delta) - WIDTH) * 86400
    bounds = []
    for name, mask in [("all", np.ones(len(data), bool)), ("extra pool", ~m)]:
        for uncertainty in [0, 30, 60, 120]:
            remaining = margins - uncertainty
            slack = np.where(
                mask[:, None] & (cycles != 0),
                remaining / np.maximum(1, abs(cycles)),
                np.inf,
            )
            a, b = np.unravel_index(np.argmin(slack), slack.shape)
            bounds.append(
                {
                    "pool": name,
                    "max_center_perturbation_s": uncertainty,
                    "period_perturbation_limit_s": max(0.0, round(slack[a, b], 7)),
                    "expid": keys[a],
                    "event": EVENT[b],
                }
            )
    write("stability.csv", bounds)
    december(base)
