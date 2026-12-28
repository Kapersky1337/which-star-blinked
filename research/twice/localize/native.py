"""Native-pixel photocenter diagnostic. No resampling of pixel data or cross-convolution."""

import hashlib
from functools import cache

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.optimize import least_squares

import cross as c


@cache
def patches(expid):
    path = c.FRAMES / (expid + ".fits")
    row = next(r for r in c.read(c.BASE / "sources.csv") if r["expid"] == expid)
    assert hashlib.sha256(path.read_bytes()).hexdigest() == row["sha256"]
    im, h = fits.getdata(path, header=True)
    w = WCS(h)
    out = {}
    for k, s in c.stars.items():
        if row["field"] == "1454" and k == "D":
            continue
        dt = 2000 + (float(h["OBSJD"]) - 2451545) / 365.25 - float(s["ref_epoch"])
        cos = np.cos(np.deg2rad(float(s["dec"])))
        ra = float(s["ra"]) + float(s["pmra"]) * dt / (3600000 * cos)
        dec = float(s["dec"]) + float(s["pmdec"]) * dt / 3600000
        x0, y0 = np.rint(w.all_world2pix(ra, dec, 0)).astype(int)
        y, x = np.mgrid[y0 - 10 : y0 + 11, x0 - 10 : x0 + 11]
        a, d = w.all_pix2world(x, y, 0)
        u = (a - ra) * 3600 * cos
        v = (d - dec) * 3600
        radius = np.hypot(u, v)
        use = radius < 5.5
        assert max(im[y[use], x[use]]) < h["SATURATE"]
        out[k] = (u[use], v[use], im[y[use], x[use]].astype(float), float(h["SEEING"]))
    return out


def centroid(patch, beta):
    x, y, z, fwhm = patch

    def model(p):
        a, b, s, t, r, peak, background, dx, dy = p
        u = (x - a) / s
        v = (y - b) / t
        return (
            background
            + dx * x
            + dy * y
            + peak * (1 + u * u + (v - r * u) ** 2) ** (-beta)
        )

    width = fwhm / 2 / np.sqrt(2 ** (1 / beta) - 1)
    init = [0.0, 0.0, width, width, 0.0, z.max() - np.median(z), np.median(z), 0, 0]
    lower = [-1.0, -1.0, 0.5, 0.5, -0.8, 0.0, -np.inf, -np.inf, -np.inf]
    upper = [1.0, 1.0, 8.0, 8.0, 0.8, np.inf, np.inf, np.inf, np.inf]
    result = least_squares(
        lambda p: model(p) - z, init, bounds=(lower, upper), x_scale="jac"
    )
    assert result.success and not result.active_mask.any()
    a, b, s, t, _r, peak = result.x[:6]
    return np.array([np.pi * peak * s * t / (beta - 1), a, b, np.std(result.fun)])


def relative(table, k, controls):
    flux0, east, north, _ = table[k]
    comp = np.array([table[j] for j in controls])
    f = flux0 / np.exp(np.mean(np.log(comp[:, 0])))
    return np.array(
        [f, f * (east - comp[:, 1].mean()), f * (north - comp[:, 2].mean())]
    )


def main():
    rows = c.read(c.BASE / "sources.csv")
    diagnostics = []
    native = []
    nulls = []
    for beta in [3.5, 2.5, 5.0]:
        fits_by_exp = {}
        for row in rows:
            expid = row["expid"]
            fits_by_exp[expid] = {}
            for k, patch in patches(expid).items():
                fit = centroid(patch, beta)
                fits_by_exp[expid][k] = fit
                diagnostics.append(
                    {
                        "expid": expid,
                        "star": k,
                        "beta": beta,
                        "flux": fit[0],
                        "east": fit[1],
                        "north": fit[2],
                        "rms": fit[3],
                    }
                )
        for event in rows:
            if event["kind"] != "deep":
                continue
            a = event["expid"]
            group = [
                r["expid"]
                for r in rows
                if r["group"] == event["group"] and r["kind"] == "other"
            ]
            cal = "CD" if event["field"] == "409" else "CE"
            assert len(group) == 4
            cand = relative(fits_by_exp[a], "A", cal)
            base = np.mean([relative(fits_by_exp[b], "A", cal) for b in group], axis=0)
            diff = base - cand
            dx, dy = diff[1:] / diff[0]
            native.append(
                {
                    "event": a,
                    "band": event["filtercode"],
                    "beta": beta,
                    "calibrators": cal,
                    "lost_fraction": diff[0] / base[0],
                    "east": dx,
                    "north": dy,
                    "distance": np.hypot(dx, dy),
                }
            )
            for k in "ACDEF":
                if k not in fits_by_exp[a]:
                    continue
                controls = cal.replace(k, "")
                for b in group if k == "A" else [a]:
                    vals = [
                        relative(fits_by_exp[x], k, controls)[0]
                        for x in group
                        if x != b
                    ]
                    measured = relative(fits_by_exp[b], k, controls)[0]
                    nulls.append(
                        {
                            "event": a,
                            "test": b,
                            "star": k,
                            "beta": beta,
                            "calibrators": controls,
                            "lost_fraction": 1 - measured / np.mean(vals),
                        }
                    )
    c.save("native.csv", native)
    c.save("native_nulls.csv", nulls)
    c.save("native_fits.csv", diagnostics)
    print(
        "Native max absolute null fractional change",
        max(abs(r["lost_fraction"]) for r in nulls),
    )


if __name__ == "__main__":
    main()
