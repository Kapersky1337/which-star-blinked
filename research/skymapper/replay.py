"""Check a fixed TESS clock with earlier ground-based exposures."""

import csv
import hashlib
import os
import warnings
from collections import defaultdict
from pathlib import Path

import numpy as np
from astropy import units as u
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.io import fits
from astropy.time import Time
from astropy.utils import iers
from astropy.wcs import WCS
from fetch import CACHE, ROOT, check, inputs

iers.conf.auto_download = False
targets = {
    "A": (92.03011652485442, 0.703440109781399),
    "B": (92.03571669071134, 0.7104271061354727),
    "C": (92.01692360149984, 0.693595088565117),
    "D": (92.0568070749922, 0.6956591794351316),
}
RESULTS = ROOT / "results"
P = 20.15665269
priors = {"deep": 1486.45488281, "shallow": 1483.80941343}
hw = {"deep": 3.0, "shallow": 2.0}
A = SkyCoord(*targets["A"], unit="deg")
site = EarthLocation.from_geodetic(-156.257, 20.707, 3055 * u.m)


def rows_of(filename, delimiter=","):
    with open(filename, newline="") as f:
        return list(csv.DictReader(f, delimiter=delimiter))


def phases(t, c=0):
    return {k: ((t - x - c + P / 2) % P - P / 2) * 24 for k, x in priors.items()}


def clock(t):
    return (t.tdb + t.light_travel_time(A)).jd - 2457000


def ps1(table):
    data = rows_of(table)
    t = Time(
        [float(r["obsTime"]) for r in data], scale="tai", format="mjd", location=site
    )
    btjd = clock(t)
    offsets = phases(btjd)
    return data, t, btjd, offsets


site2 = EarthLocation.from_geodetic(149.067, -31.273, 1165 * u.m)


def loadsky(p):
    headers = rows_of(p)
    t = (
        Time(
            [float(r["date"]) for r in headers],
            format="mjd",
            scale="utc",
            location=site2,
        )
        + np.array([float(r["exp_time"]) for r in headers]) / 2 * u.s
    )
    b = clock(t)
    o = phases(b)
    return headers, t, b, o


def save(path, rows):
    with open(RESULTS / path, "w") as f:
        w = csv.DictWriter(f, list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def num(v):
    try:
        return float(v)
    except (ValueError, TypeError):
        return np.nan


def med(a):
    v = np.array(a)
    return float(np.nanmedian(v)) if np.isfinite(v).any() else np.nan


def mad(a):
    return 1.4826 * med(abs(np.array(a) - med(a)))


def getall():
    h, t, btjd, offsets = loadsky("headers.csv")
    ix = {r["image_id"]: i for i, r in enumerate(h)}
    out = []
    for s in "ABCD":
        src = SkyCoord(*targets[s], unit="deg")
        data = rows_of("dr4.photometry-sky-" + s + ".csv")
        coord = SkyCoord(
            [float(r["ra_img"]) for r in data],
            [float(r["decl_img"]) for r in data],
            unit="deg",
        )
        sep = coord.separation(src).arcsec
        for r, dist in zip(data, sep):
            n = ix[r["image_id"]]
            assert h[n]["filter"] == r["filter"]
            hh = {k: v[n] for k, v in offsets.items()}
            event = next((k for k, x in hh.items() if abs(x) <= hw[k]), "")
            clear = min(abs(x) for x in hh.values()) > 6
            mag, err = num(r["mag_psf"]), num(r["e_mag_psf"])
            plausible = np.isfinite(mag) and 0 < mag < 28
            clean = (
                plausible
                and 0 < err <= 0.10857
                and dist < 1.0
                and int(r["flags"]) == 0
                and int(r["nimaflags"]) == 0
            )
            y = {
                "star": s,
                "object": r["object_id"],
                "image": r["image_id"],
                "utc": t.utc.isot[n],
                "btjd": btjd[n],
                "band": r["filter"],
                "exposure_s": h[n]["exp_time"],
                "deep_h": hh["deep"],
                "shallow_h": hh["shallow"],
                "event": event,
                "clear": clear,
                "sep_arcsec": dist,
                "grade": int(r["img_qual"]),
                "flags": int(r["flags"]),
                "nimask": int(r["nimaflags"]),
                "clean": bool(clean),
                "allmag": plausible,
                "mag": mag,
                "err": err,
                "chi2": num(r["chi2_psf"]),
                "zp_rms": num(h[n]["zp_rms"]),
                "fwhm": num(h[n]["fwhm_mean"]),
            }
            for aperture in [2, 3, 4, 5, 6, 8, 10]:
                y["ap" + str(aperture)] = num(r[f"mag_apc{aperture:02d}"])
            out.append(y)
    return sorted(out, key=lambda x: (x["star"], x["btjd"]))


def annotate(raw, key="mag", quality="clean"):
    arr = [dict(z) for z in raw]
    for r in arr:
        same = [
            a
            for a in arr
            if a["star"] == r["star"]
            and a["band"] == r["band"]
            and a[quality]
            and np.isfinite(a[key])
            and 0 < a[key] < 30
        ]
        base = [a[key] for a in same if a["clear"]]
        r["usable"] = (
            r[quality] and len(base) >= 3 and np.isfinite(r[key]) and 0 < r[key] < 30
        )
        r["n_base"] = len(base)
        r["base"] = med(base)
        r["scatter"] = mad(base)
        r["drop"] = r[key] - r["base"] if len(base) >= 3 else np.nan
        r["rank"] = 1 + sum(a[key] > r[key] for a in same) if r["usable"] else None
        r["n"] = len(same)
    for r in arr:
        same = [z for z in arr if z["image"] == r["image"] and z["usable"]]
        for star in "BCD":
            good = [s for s in same if s["star"] == star]
            r["delta_" + star] = good[0]["drop"] if len(good) == 1 else np.nan
        d = [r["delta_" + s] for s in "CD"]
        r["n_ctrl"] = int(np.isfinite(d).sum())
        r["corr"] = r["drop"] - med(d)
        r["loss_pct"] = 100 * (1 - 10 ** (-0.4 * r["corr"]))
    return arr


def reference():
    im, t, _b, o = loadsky("fieldhdr.csv")
    frames = {
        r["image_id"]: {
            "t": t.utc.isot[i],
            "base": min(abs(x[i]) for x in o.values()) > 6,
            "length": float(r["exp_time"]),
            "filt": r["filter"],
        }
        for i, r in enumerate(im)
    }
    by = defaultdict(list)
    for f in "izgr":
        for row in rows_of("field-" + f + ".csv"):
            dist = 3600 * np.hypot(
                (float(row["ra_img"]) - 92.030116525) * np.cos(np.deg2rad(0.70344)),
                float(row["decl_img"]) - 0.70344011,
            )
            if dist <= 40:
                continue
            r = frames[row["image_id"]]
            assert r["filt"] == f
            if not (
                int(row["flags"]) == 0
                and int(row["nimaflags"]) == 0
                and 0 < num(row["e_mag_psf"]) < 0.1
                and 0 < num(row["mag_psf"]) < 30
            ):
                continue
            by[row["object_id"], f].append((row, r, float(row["mag_psf"])))
    pool = defaultdict(list)
    for (star, f), group in by.items():
        if star == "0":
            continue
        base = [m for row, r, m in group if r["base"]]
        if len(base) < 5 or not 14.0 <= med(base) <= 17.5 or mad(base) > 0.06:
            continue
        anchor = med(base)
        for row, r, m in group:
            peers = [
                v
                for other, info, v in group
                if info["base"] and abs(info["length"] / r["length"] - 1.0) < 0.10
            ]
            x = med(peers) if len(peers) >= 3 else np.nan
            pool[row["image_id"], row["ccd"]].append((m - anchor, m - x, star))
    return pool


def field(raw):
    a = annotate(raw)
    pool = reference()
    ccd = {r["image_id"]: r["ccd"] for r in rows_of("dr4.photometry-sky-A.csv")}
    for r in a:
        if r["star"] != "A":
            continue
        matches = pool[r["image"], ccd[r["image"]]]
        residuals, similar = ([p[i] for p in matches] for i in range(2))
        n = len(residuals)
        r.update(
            ccd=ccd[r["image"]],
            n_field=n,
            field_median=med(residuals),
            field_mad=mad(residuals),
            ensemble=r["drop"] - med(residuals) if n >= 5 else np.nan,
            n_fainter=sum(v >= r["drop"] for v in residuals),
            n_exp=int(np.sum(np.isfinite(similar))),
            exp_median=med(similar),
        )
        local = [
            s["mag"]
            for s in a
            if s["star"] == "A"
            and s["clean"]
            and s["band"] == r["band"]
            and s["clear"]
            and abs(float(s["exposure_s"]) / float(r["exposure_s"]) - 1.0) < 0.10
        ]
        r["n_exp_baseline"] = len(local)
        r["self_exp"] = r["mag"] - med(local) if len(local) >= 3 else np.nan
        r["exp_residual"] = r["self_exp"] - med(similar) if r["n_exp"] >= 5 else np.nan
    return [r for r in a if r["star"] == "A"]


def shift(rows, what, grid, wide=2.0):
    bjd = np.array([r["btjd"] for r in rows])
    mag = np.array([r["mag"] for r in rows])
    corr = np.array([r["field_median"] for r in rows])
    d = phases(bjd[None, :], np.array(grid)[:, None])
    valid = np.array(
        [r["clean"] if what != "all" else r["allmag"] for r in rows], dtype=bool
    )
    if what == "grade1":
        valid &= np.array([r["grade"] == 1 for r in rows])
    if what == "local":
        valid &= np.array([r["n_field"] >= 5 for r in rows])
    dur = (abs(d["deep"]) <= 3) | (abs(d["shallow"]) <= wide)
    clear = (abs(d["deep"]) > 6) & (abs(d["shallow"]) > 6)
    active = valid[None, :] & dur
    bp = np.array([r["band"] for r in rows])
    v = np.full(active.shape, np.nan)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        for f in set(bp):
            j = (bp == f) & valid
            if j.sum() < 4:
                continue
            ok = clear[:, j]
            ref = np.nanmedian(np.where(ok, mag[j], np.nan), axis=1)
            m = mag[j][None, :] - ref[:, None]
            if what == "local":
                m -= corr[j][None, :]
            v[:, j] = np.where((ok.sum(axis=1) >= 3)[:, None] & active[:, j], m, np.nan)
        dates = np.array([r["utc"][:10] for r in rows])
        nightly = np.array(
            [np.nanmedian(v[:, dates == date], axis=1) for date in sorted(set(dates))]
        )
        n = np.sum(np.isfinite(nightly), axis=0)
        score = np.nanmean(nightly, axis=0)
    return {
        "nights": n,
        "score": score,
        "deep": np.sum(np.isfinite(v) & (abs(d["deep"]) <= 3), axis=1),
        "shallow": np.sum(np.isfinite(v) & (abs(d["shallow"]) <= wide), axis=1),
    }


def tests(rows):
    summary = []
    offsets = []
    for what in ["clean", "grade1", "all", "local"]:
        g = np.arange(10000) * P / 10000
        z = shift(rows, what, g)
        n = z["nights"]
        s = z["score"]
        assert np.isfinite(s[0])
        for name, use in [
            ("same_min_nights", n >= n[0]),
            ("both_types", (n >= n[0]) & (z["deep"] > 0) & (z["shallow"] > 0)),
            (
                "both_types_same_min_counts",
                (n >= n[0])
                & (z["deep"] >= z["deep"][0])
                & (z["shallow"] >= z["shallow"][0]),
            ),
        ]:
            if name == "both_types" and (z["deep"][0] == 0 or z["shallow"][0] == 0):
                continue
            tie = use & (s >= s[0] - 1e-10)
            far = np.minimum(g, P - g) * 24 > 6
            row = {
                "sample": what,
                "condition": name,
                "n_points": int(z["deep"][0] + z["shallow"][0]),
                "n_nights": int(n[0]),
                "score": s[0],
                "eligible": int(use.sum()),
                "as_large": int(tie.sum()),
                "eligible_away_6h": int((use & far).sum()),
                "as_large_away_6h": int((tie & far).sum()),
                "at_least_one_night": int((n > 0).sum()),
                "grid": len(g),
            }
            summary.append(row)
        h = np.arange(-1.0, 1.01, 0.5)
        q = shift(rows, what, h / 24.0)
        offsets.extend(
            dict(
                sample=what,
                offset_h=x,
                shallow_hw=2.0,
                **{k: a[i] for k, a in q.items()},
            )
            for i, x in enumerate(h)
        )
        offsets.append(
            dict(
                sample=what,
                offset_h=0,
                shallow_hw=2.4,
                **{k: a[0] for k, a in shift(rows, what, [0], 2.4).items()},
            )
        )
    return summary, offsets


def apertures(raw):
    r = []
    for a in ["mag", "ap2", "ap3", "ap4", "ap5", "ap6", "ap8", "ap10"]:
        data = annotate(raw, key=a)
        for x in data:
            if x["star"] != "A" or not x["event"]:
                continue
            r.append(
                {
                    "image": x["image"],
                    "band": x["band"],
                    "measurement": a,
                    "offset_mag": x["drop"],
                    "scatter": x["scatter"],
                    "n_base": x["n_base"],
                    "usable": x["usable"],
                }
            )
    return r


def controls(rows):
    fieldrows = reference()
    clean = [x for x in rows if x["usable"] and x["event"]]
    out = []
    for band in ("iz", "giz"):
        group = [x for x in clean if x["band"] in band]
        peers = []
        for x in group:
            peers.append(
                {s: drop for drop, similar, s in fieldrows[x["image"], x["ccd"]]}
            )
        known = set.intersection(*(set(a) for a in peers))

        def score(vals, group=group):
            return float(
                np.mean(
                    [
                        med([v for x, v in zip(group, vals) if x["event"] == event])
                        for event in ("deep", "shallow")
                    ]
                )
            )

        a = score([x["drop"] for x in group])
        values = np.array([score([q[s] for q in peers]) for s in sorted(known)])
        out.append(
            {
                "bands": band,
                "n_images": len(group),
                "target": a,
                "same_stars": len(values),
                "median": med(values),
                "mad": mad(values),
                "maximum": max(values, default=np.nan),
                "as_large": int(np.sum(values >= a)),
            }
        )
    return out


def auditcut(rows):
    out = []
    for x in rows:
        if not x["event"]:
            continue
        name = x["image"] + "-" + x["ccd"]
        meta = fits.getheader(f"cut/{name}_fits.fits")
        z = fits.getdata(f"cut/{name}_fits.fits")
        mask = fits.getdata(f"cut/{name}_mask.fits")
        i, j = WCS(meta).all_world2pix([targets["A"]], 0)[0]
        r, c = np.indices(mask.shape)
        center = np.hypot(c - i, r - j) < 8
        assert meta["TIMESYS"] == "UTC"
        mid = (
            Time(meta["MJD-OBS"], format="mjd", scale="utc")
            + float(meta["EXPTIME"]) / 2 * u.s
        )
        assert abs((mid - Time(x["utc"])).sec) < 0.01
        out.append(
            {
                "image": x["image"],
                "band": x["band"],
                "timesys": meta["TIMESYS"],
                "pixels": int(center.sum()),
                "masked": int((mask[center] != 0).sum()),
                "finite": int(np.isfinite(z[center]).sum()),
                "nearest_cutout_edge_px": round(
                    min(i, j, z.shape[0] - 1 - j, z.shape[1] - 1 - i), 1
                ),
            }
        )
    return out


def otherarchives():
    """Audit time coverage even when a detection fails photometric quality checks."""
    assert not rows_of("ptf_lightcurves-A.csv")
    assert any(
        "RowsRetrieved" in line and int(line.split("=")[1]) == 0
        for line in Path("ptf_sources-A-g.txt").read_text().splitlines()
    )
    out = []
    for name in "ABCD":
        data, _, _, _ = ps1(name + "-visits.csv")
        source = min(rows_of(name + "-mean.csv"), key=lambda r: float(r["distance"]))
        assert float(source["distance"]) * 3600 < 1 and all(
            r["objID"] == source["objID"] for r in data
        )
        center = SkyCoord(*targets[name], unit="deg")
        coord = SkyCoord(
            [float(r["ra"]) for r in data], [float(r["dec"]) for r in data], unit="deg"
        )
        sep = coord.separation(center).arcsec
        clean = []
        for row, d in zip(data, sep):
            f, f2, f3 = [int(row[k]) for k in ["infoFlag", "infoFlag2", "infoFlag3"]]
            # Reject bad fits, saturation, blends, defective pixels, ghosts and bad calibrations.
            bad = f & (
                0x8
                | 0x10
                | 0x80
                | 0x100
                | 0x400
                | 0x800
                | 0x1000
                | 0x2000
                | 0x10000
                | 0x20000
                | 0xE0000000
            )
            bad |= (f2 & 0x78) | (f3 & 0x01002037)
            clean.append(
                not bad
                and d < 1
                and num(row["psfQfPerfect"]) >= 0.85
                and num(row["psfFlux"]) > 0
                and num(row["psfFluxErr"]) > 0
                and num(row["psfFlux"]) / num(row["psfFluxErr"]) >= 10
            )
        area, ut, _, ph = ps1(name + "-region.csv")
        object_ids = {r["detectID"] for r in data}
        field_ids = {r["detectID"] for r in area}
        if name == "A":
            assert field_ids == object_ids
        for kind, x in ph.items():
            j = np.argmin(abs(x))
            out.append(
                {
                    "sample": name,
                    "n_object": len(data),
                    "n_clean": int(sum(clean)),
                    "n_other": len(field_ids - object_ids),
                    "phase": kind,
                    "closest_utc": ut.utc.isot[j],
                    "closest_h": x[j],
                    "n_inside": int(sum(abs(x) <= hw[kind])),
                    "n_expanded": int(sum(abs(x) <= hw[kind] + 1)),
                }
            )
    starts = Time(
        [float(r["mjd"]) for r in rows_of("warps.txt", delimiter=" ")],
        format="mjd",
        scale="tai",
        location=site,
    )
    for kind, x in phases(clock(starts)).items():
        j = np.argmin(abs(x))
        out.append(
            {
                "sample": "warp timestamps",
                "n_object": len(x),
                "n_clean": "",
                "n_other": "",
                "phase": kind,
                "closest_utc": starts.utc.isot[j],
                "closest_h": x[j],
                "n_inside": int(sum(abs(x) <= hw[kind])),
                "n_expanded": int(sum(abs(x) <= hw[kind] + 1)),
            }
        )
    return out


def write_outputs():
    for name, seal in [
        ("plan.md", "frozen.txt"),
        ("sky-criteria.md", "sky-frozen.txt"),
        ("ensemble.md", "ensemble-frozen.txt"),
    ]:
        assert (
            hashlib.sha256((ROOT / name).read_bytes()).hexdigest()
            in (ROOT / seal).read_text()
        )
    for src in inputs():
        check(src, (CACHE / src["name"]).read_bytes())
    RESULTS.mkdir(exist_ok=True)
    os.chdir(CACHE)
    raw = getall()
    rows = field(raw)
    null, shifts = tests(rows)
    save("phase-grid.csv", null)
    save("clock-shifts.csv", shifts)
    save("aperture-check.csv", apertures(raw))
    save("matched-controls.csv", controls(rows))
    save("header-check.csv", auditcut(rows))
    save("ps1-coverage.csv", otherarchives())
    allowed = [
        "image",
        "utc",
        "btjd",
        "band",
        "event",
        "deep_h",
        "shallow_h",
        "grade",
        "flags",
        "nimask",
        "clean",
        "usable",
        "sep_arcsec",
        "drop",
        "scatter",
        "rank",
        "n",
        "n_ctrl",
        "delta_B",
        "delta_C",
        "delta_D",
        "corr",
        "n_field",
        "field_median",
        "field_mad",
        "ensemble",
        "n_exp_baseline",
        "exp_residual",
    ]

    def summary(r):
        return {
            k: (
                round(float(r[k]), 7)
                if isinstance(r[k], (float, np.floating))
                else r[k]
            )
            for k in allowed
        }

    save("windows.csv", [summary(r) for r in rows if r["event"]])
    save("phase-series.csv", [summary(r) for r in rows])
    frames = {r["image"] for r in rows}
    missing = sorted(
        {
            (r["image"], r["band"], r["event"])
            for r in raw
            if r["event"] and r["image"] not in frames
        }
    )
    save("missing.csv", [{"image": n, "band": b, "window": e} for n, b, e in missing])
    print(
        "SkyMapper visits:",
        len(rows),
        "clean and comparable:",
        sum(bool(r["usable"]) for r in rows),
    )
    print(
        "Passes:",
        [
            (r["image"], r["band"], r["rank"], r["n"])
            for r in rows
            if r["event"] and r["usable"]
        ],
    )
    print("Nominal shift check:", null[0])


if __name__ == "__main__":
    write_outputs()
