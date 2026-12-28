"""Exploratory ZTF differential astrometry with empirical cross-convolution."""

import csv
import hashlib
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import map_coordinates, spline_filter
from scipy.optimize import least_squares
from scipy.signal import fftconvolve

BASE = Path(__file__).resolve().parent
FRAMES = BASE / "../contrast/cutouts"


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def save(name, rows):
    with (BASE / name).open("w") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def conv(a, b):
    return fftconvolve(a, b, mode="same")


stars = {r["label"]: r for r in read(BASE / "stars.csv")}
step = 0.5
mid = 32
Y, X = np.mgrid[-mid : mid + 1, -mid : mid + 1] * step
R = np.hypot(X, Y)
core = R <= 6.5
search = R <= 8


def frame(row):
    p = FRAMES / (row["expid"] + ".fits")
    assert hashlib.sha256(p.read_bytes()).hexdigest() == row["sha256"]
    im, h = fits.getdata(p, header=True)
    for key in ("EXPID", "FIELDID", "CCDID", "QID", "INFOBITS"):
        assert int(h[key]) == int(row["field" if key == "FIELDID" else key.lower()])
    assert h["FILTER"] == "ZTF_" + row["filtercode"][1:] and int(row["infobits"]) == 0
    wcs = WCS(h)
    t = 2000 + (float(h["OBSJD"]) - 2451545) / 365.25
    bands = {}
    for star, r in stars.items():
        if star == "D" and row["field"] == "1454":
            continue
        years = t - float(r["ref_epoch"])
        d0 = float(r["dec"])
        ra = float(r["ra"]) + (float(r["pmra"]) * years / 1000 + X) / (
            3600 * np.cos(np.deg2rad(d0))
        )
        dec = d0 + (float(r["pmdec"]) * years / 1000 + Y) / 3600
        x, y = wcs.all_world2pix(ra, dec, 0)
        assert (
            np.min(
                [
                    np.min(x),
                    np.min(y),
                    im.shape[0] - 1 - np.max(y),
                    im.shape[1] - 1 - np.max(x),
                ]
            )
            > 2
        )
        cut = map_coordinates(np.array(im, dtype=float), [y, x], order=3)
        assert np.isfinite(cut).all() and cut[R < 6].max() < h["SATURATE"]
        bands[star] = cut - np.median(cut[(R >= 8) & (R <= 12)])
    return {
        "id": row["expid"],
        "event": row["kind"],
        "group": row["group"],
        "band": h["FILTER"][-1],
        "seeing": h["SEEING"],
        "im": bands,
    }


def kernel(f, comps, rad):
    # Smoothly taper the edges of empirical PSFs, retaining each exposure's offset.
    w = np.clip((rad + 1 - R) / 2, 0, 1)
    z = [f["im"][c] * w for c in comps]
    norms = [v.sum() for v in z]
    assert min(norms) > 0
    norm = np.prod(norms) ** (1 / len(z))
    return np.mean([v / t for v, t in zip(z, norms)], axis=0), norm


def measure(diff, psf):
    # Blind matched-filter maximum in an 8 arcsec disk, then fit the local shape.
    cc = conv(diff, psf[::-1, ::-1])
    y, x = np.unravel_index(np.where(search, cc, -np.inf).argmax(), cc.shape)
    dx, dy = X[y, x], Y[y, x]
    mask = np.hypot(X - dx, Y - dy) < 5.5
    cenx = X[mask] / step + mid
    ceny = Y[mask] / step + mid
    interp = spline_filter(psf)

    def residual(v):
        a, b, k, sky = v
        model = map_coordinates(
            interp, [ceny - b / step, cenx - a / step], order=3, prefilter=False
        )
        return diff[mask] - k * model - sky

    seed = [dx, dy, max(float(cc[y, x] / (psf**2).sum()), 1e-8), 0]
    ans = least_squares(
        residual,
        seed,
        bounds=([dx - 1, dy - 1, 0, -np.inf], [dx + 1, dy + 1, np.inf, np.inf]),
        x_scale="jac",
    )
    assert ans.success
    return ans.x[:3]


def components(a, b, star, refs, rad):
    # Cross-convolve the reference and event with each other's control PSFs.
    ke, ne = kernel(a, refs, rad)
    kr, nr = kernel(b, refs, rad)
    event = conv(a["im"][star] / ne, kr)
    ref = conv(b["im"][star] / nr, ke)
    psf = conv(ke, kr)
    flux = ref[core].sum()
    assert flux > 0
    return ref / flux, event / flux, psf


def difference(a, b, star, refs, rad):
    baseline, event, psf = components(a, b, star, refs, rad)
    return baseline - event, psf


def collect(parts):
    diff, psf = np.mean(np.array(parts), axis=0)
    dx, dy, q = measure(diff, psf)
    return {
        "east": round(dx, 5),
        "north": round(dy, 5),
        "radius": round(np.hypot(dx, dy), 5),
        "fit_fraction": round(q, 5),
        "ap_loss": round(diff[core].sum(), 5),
    }
