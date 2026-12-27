"""Aperture measurements on archival Kiso stacks. Coordinates are zero-based."""

import csv
import warnings
from pathlib import Path

import numpy as np
from astropy import units as u
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.io import fits
from astropy.time import Time
from astropy.utils import iers
from astropy.wcs import WCS, FITSFixedWarning

warnings.filterwarnings("ignore", category=FITSFixedWarning)
iers.conf.auto_download = False
K = EarthLocation.from_geodetic(137.625346, 35.797258, 1168)
T = SkyCoord(92.0301165, 0.7034401, unit="deg")
P = 20.15665269


def table(f):
    return list(csv.DictReader(Path(f).read_text().splitlines()))


def write(f, res):
    with Path(f).open("w") as file:
        w = csv.DictWriter(file, fieldnames=res[0], lineterminator="\n")
        w.writeheader()
        w.writerows(res)


def scatter(x):
    return np.nanmedian(np.abs(x - np.nanmedian(x))) * 1.4826


def samples(img, x, y):
    r, c = round(y), round(x)
    if r < 16 or r >= img.shape[0] - 16 or c < 16 or c >= img.shape[1] - 16:
        return None
    j, i = np.mgrid[r - 15 : r + 16, c - 15 : c + 16]
    vals = img[r - 15 : r + 16, c - 15 : c + 16].astype(float)
    dd = np.hypot(i - x, j - y)
    sky = vals[(dd >= 8) & (dd <= 13)]
    bg = np.nanmedian(sky)
    noise = scatter(sky)
    signal = vals - bg
    pos = signal * (dd <= 4.5)
    mx = np.nansum(pos)
    dx = np.nansum(pos * (i - x)) / mx
    dy = np.nansum(pos * (j - y)) / mx
    fwhm = np.hypot(dx, dy)
    return dict(
        bg=bg,
        noise=noise,
        peak=np.nanmax(vals[dd < 4.5]),
        dx=dx,
        dy=dy,
        centroid_offset=fwhm,
        **{"flux" + str(R): np.sum(signal[dd <= R]) for R in [3, 4, 5]},
        **{
            "skyerr" + str(R): noise
            * np.sqrt(np.sum(dd <= R) * (1 + np.pi / 2 * np.sum(dd <= R) / len(sky)))
            for R in [3, 4, 5]
        },
    )


def project(stars, h, t):
    radec = []
    for q in stars:
        year = t.jyear - float(q["ref_epoch"])
        dec = float(q["dec"])
        update = year / 3600000
        radec.append(
            [
                float(q["ra"])
                + update * float(q["pmra"] or 0) / np.cos(np.deg2rad(dec)),
                dec + update * float(q["pmdec"] or 0),
            ]
        )
    return WCS(h).all_world2pix(radec, 0)


def setup():
    stars = table("gaia.csv")
    names = {row["Gaia_DR3_id"]: row["label"] for row in table("targets.csv")}
    sky = SkyCoord([r["ra"] for r in stars], [r["dec"] for r in stars], unit="deg")
    mag = np.array([float(q["phot_g_mean_mag"]) for q in stars])
    labels = {}
    for i, q in enumerate(stars):
        if q["source_id"] in names:
            labels[i] = names[q["source_id"]]
        elif 14.5 <= mag[i] <= 16.6:
            dist = sky[i].separation(sky).arcsec
            if not np.any((dist < 16.8) & (dist > 0.01) & (mag < mag[i] + 3)):
                labels[i] = f"F{i:02d}"
    return stars, labels


def measure(files):
    stars, labels = setup()
    rows = []
    frames = []
    for p in sorted(files):
        num = int(p.stem[13:21])
        img, h = fits.getdata(p, header=True)
        assert h["WCSVALID"] and h["TIMESYS"] == "UTC"
        n = round(h["EXPTIME"] / h["EXPTIME1"])
        assert n == 12 and h["TFRAME"] == 0.5
        midpoint = (h["EXPTIME1"] + (n - 1) * h["TFRAME"]) / 2.0
        t = Time(h["UTC"], scale="utc", location=K) + midpoint * u.s
        btjd = (t.tdb + t.light_travel_time(T)).jd - 2457000
        xy = project(stars, h, t)

        def delta(center, btjd=btjd):
            return ((btjd - center + P / 2) % P - P / 2) * 24

        meta = {
            "exp": num,
            "utc": t.isot,
            "btjd": btjd,
            "deep": delta(1486.45488281),
            "shallow": delta(1483.80941343),
        }
        offsets = []
        for i, name in labels.items():
            x, y = xy[i]
            d = samples(img, x, y)
            if d is None:
                continue
            if name.startswith("F") or name in ["C", "D"]:
                offsets.append([d["dx"], d["dy"]])
            rows.append(
                dict(**meta, name=name, sid=stars[i]["source_id"], x=x, y=y, **d)
            )
        dx, dy = np.nanmedian(offsets, axis=0) if offsets else (np.nan, np.nan)
        frames.append(
            dict(**meta, n=len(offsets), field_dx=dx, field_dy=dy, fmt=h.get("FMTTYPE"))
        )
    return rows, frames


if __name__ == "__main__":
    result, frames = measure(Path("raw").glob("*.fits"))
    write("flux.csv", result)
    write("frames.csv", frames)
    for t in frames:
        w = {r["name"]: r for r in result if r["exp"] == t["exp"]}
        if not {"A", "B", "C", "D"}.issubset(w):
            print(t["exp"], list(w))
            continue
        a, b, c, d = [w[k] for k in "ABCD"]
        print(
            t["exp"],
            t["utc"][:19],
            "field",
            t["n"],
            *(
                round(float(i), 3)
                for i in [
                    t["field_dx"],
                    t["field_dy"],
                    a["flux4"] / np.sqrt(c["flux4"] * d["flux4"]),
                    c["flux4"] / d["flux4"],
                    a["flux4"] / a["skyerr4"],
                    b["peak"],
                ]
            ),
        )
