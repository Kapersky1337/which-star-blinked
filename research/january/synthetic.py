"""Local stress fixtures, not observations. Deliberately non-Gaussian stars with pixel integration."""

import csv
import datetime as dt
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS

HERE = Path(__file__).resolve().parent
with (HERE / "field.csv").open() as f:
    catalog = list(csv.DictReader(f))


def pair(
    folder,
    seed,
    *,
    depth=0.0,
    fwhm=(2.6, 2.9),
    scale=0.94,
    error_target=None,
    b_ratio=62.0,
    transparency=(1, 0.9),
    write_error=False,
):
    rng = np.random.default_rng(seed)
    files = []
    size = 2 * round(145 / scale)
    # Apply a single 11-year proper-motion shift independently, ignoring sub-0.001 arcsec terms.
    coords = np.array(
        [
            [
                float(r["ra"]) + float(r["pmra"] or 0) * 11 / 3.6e6,
                float(r["dec"]) + float(r["pmdec"] or 0) * 11 / 3.6e6,
            ]
            for r in catalog
        ]
    )
    for i in range(12):
        day = i // 6
        path = folder / f"{i:02d}.fits"
        t = dt.datetime(2027, 1, 2 + day, 15, 49, 5) + dt.timedelta(
            seconds=135 * (i % 6)
        )
        w = WCS(naxis=2)
        w.wcs.ctype = ["RA---TAN", "DEC--TAN"]
        w.wcs.crval = [92.0301165, 0.7034401]
        w.wcs.crpix = rng.normal(size / 2, 1.7, 2)
        theta = np.deg2rad(36 + day * 180 + rng.uniform(-1.5, 1.5))
        w.wcs.cd = (
            scale
            / 3600
            * np.array(
                [[-np.cos(theta), np.sin(theta)], [np.sin(theta), np.cos(theta)]]
            )
        )
        xy = w.all_world2pix(coords, 0)
        hdr = w.to_header()
        hdr["DATE-OBS"] = t.isoformat()
        hdr["TIMESYS"] = "UTC"
        hdr["EXPTIME"] = 75
        hdr["FILTER"] = "rp"
        hdr["GAIN"] = (1.4, "detector gain e-/ADU")
        hdr["SATURATE"] = 16000
        hdr["AIRMASS"] = 1.15 + 0.05 * day
        hdr["BUNIT"] = "ADU"
        shape = (size, size)
        sky = rng.uniform(180, 400)
        model = np.full(shape, sky)
        model += np.linspace(-5, 5, size)[None, :]
        psf = fwhm[day] + rng.uniform(-0.14, 0.14)
        shift = rng.uniform(-0.6, 0.6, 2)
        common = 31500 * transparency[day] * rng.uniform(0.88, 1.09)
        beta = rng.uniform(3.1, 4.2)
        axial = rng.uniform(1.0, 1.09)
        for j, (x, y) in enumerate(xy + shift / scale):
            label = catalog[j]["label"]
            size_arcsec = psf
            if day and error_target == "centroid" and label == "A":
                x += 1.65 / scale
            if day and error_target == "tracking" and label == "A":
                size_arcsec *= 1.8
            relative = (
                [1, b_ratio, 0.67, 0.63, 1.08][j]
                if j < 5
                else 10 ** (-0.4 * (float(catalog[j]["g"]) - 15.58))
            )
            if day and label == "A":
                relative *= 1 - depth
            if day and label == error_target:
                relative *= 1.32
            amplitude = common * relative
            r = round(17 / scale)
            ix, iy = round(x), round(y)
            region = np.s_[iy - r : iy + r + 1, ix - r : ix + r + 1]
            yy, xx = np.mgrid[iy - r : iy + r + 1, ix - r : ix + r + 1]
            alpha = size_arcsec / (2 * scale * np.sqrt(2 ** (1 / beta) - 1))
            weight = np.zeros_like(xx, dtype=float)
            for dx in (-1 / 3, 0, 1 / 3):
                for dy in (-1 / 3, 0, 1 / 3):
                    q = (
                        (xx - x + dx) ** 2 * axial + (yy - y + dy) ** 2 / axial
                    ) / alpha**2
                    weight += (1 + q) ** (-beta)
            model[region] += amplitude * weight / weight.sum()
        variance = model / 1.4 + 4**2
        data = rng.poisson(1.4 * model) / 1.4 + rng.normal(0, 4, shape)
        data = np.minimum(data, 16000).astype("float32")
        dq = np.zeros(shape, dtype="uint8")
        if error_target == "dq" and day:
            ax, ay = np.rint(xy[0]).astype(int)
            dq[ay, ax] = 1
        hdus = [fits.PrimaryHDU(data, hdr), fits.ImageHDU(dq, name="DQ")]
        if write_error:
            hdus.append(fits.ImageHDU(np.sqrt(variance).astype("float32"), name="ERR"))
        fits.HDUList(hdus).writeto(path)
        files.append(path)
    return files
