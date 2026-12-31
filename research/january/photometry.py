"""Aperture photometry for the January field. No network, fitting of periods or stacking."""

import base64
import csv
import datetime as dt
import hashlib
import math
import re
import struct
import warnings
import zlib
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.utils import iers
from astropy.wcs import WCS
from scipy.optimize import least_squares

iers.conf.auto_download = False
HERE = Path(__file__).resolve().parent
with (HERE / "field.csv").open() as f:
    FIELD = list(csv.DictReader(f))
MEASURED = "ABCDE"
REFERENCES = "CDE"
LOG = 2.5 / math.log(10)
EPOCH = dt.datetime(2000, 1, 1, 12, tzinfo=dt.UTC)
INTERVALS = ["2027-01-02", "2027-01-03"]
DQS = ("DQ", "QUALITY", "MASK", "BPM", "BADPIX", "BADMASK")
SIGMA = ("ERR", "ERROR", "UNCERT", "UNCERTAINTY", "SIGMA", "STDDEV")
VAR = ("VAR", "VARIANCE")


def check(condition, flag):
    if not condition:
        raise ValueError(flag)


def positive(x):
    try:
        value = float(x)
    except (ValueError, TypeError):
        return None
    return value if math.isfinite(value) and value > 0 else None


def parse_time(header, exposure, date_is_mid=False):
    # No leap second lies in either requested window. Refuse non-UTC time systems.
    check(str(header.get("TIMESYS", "UTC")).strip().upper() == "UTC", "non_utc")
    for k in (
        "DATE-AVG",
        "DATE-MID",
        "MJD-AVG",
        "MJD-MID",
        "DATE-BEG",
        "DATE-OBS",
        "MJD-BEG",
        "MJD-OBS",
        "OBSMJD",
        "JD-OBS",
        "OBSJD",
    ):
        if k not in header:
            continue
        if k.startswith("DATE"):
            raw = str(header[k]).strip()
            if len(raw) == 10 and k == "DATE-OBS" and "TIME-OBS" in header:
                raw += "T" + str(header["TIME-OBS"])
            check(len(raw) >= 19, "incomplete_time")
            t = dt.datetime.fromisoformat(raw)
            t = t.replace(tzinfo=dt.UTC) if t.tzinfo is None else t.astimezone(dt.UTC)
        else:
            epoch = 51544.5 if "MJD" in k else 2451545.0
            t = EPOCH + dt.timedelta(days=float(header[k]) - epoch)
        mid = k.endswith(("-AVG", "-MID")) or (date_is_mid and not k.endswith("-BEG"))
        return (t if mid else t + dt.timedelta(seconds=exposure / 2)), k + (
            "_mid" if mid else "_start"
        )
    raise ValueError("no_utc_time")


def coordinates(t):
    yrs = (t - EPOCH).total_seconds() / 31557600 - 16
    positions = []
    for r in FIELD:
        ra, dec = float(r["ra"]), float(r["dec"])
        ra += float(r["pmra"] or 0) * yrs / (3.6e6 * math.cos(math.radians(dec)))
        dec += float(r["pmdec"] or 0) * yrs / 3.6e6
        positions.append((ra, dec))
    return np.array(positions)


def sky_position(h, t):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        w = WCS(h, naxis=2).celestial
    check(
        w.pixel_n_dim == 2 and w.wcs.lngtyp == "RA" and w.wcs.lattyp == "DEC",
        "missing_icrs_wcs",
    )
    check(
        w.wcs.radesys in ("ICRS", "FK5", "")
        and (np.isnan(w.wcs.equinox) or abs(w.wcs.equinox - 2000) < 1e-4),
        "unsupported_reference_frame",
    )
    coords = coordinates(t)
    test = coords[0] + np.diag(
        [1.0 / (3600 * math.cos(math.radians(coords[0, 1]))), 1 / 3600]
    )
    px = w.all_world2pix(np.vstack([coords, test]), 0, ra_dec_order=True)
    check(np.isfinite(px).all(), "bad_wcs")
    scales = np.linalg.svd(px[-2:] - px[0], compute_uv=False)
    check(scales.min() > 0 and scales.max() / scales.min() < 1.04, "non_square_pixel")
    scale = 1 / math.sqrt(math.prod(scales))
    check(0.15 <= scale <= 2.3, "bad_scale")
    return px[:-2], scale


def mad(a):
    return float(1.4826 * np.median(np.abs(a - np.median(a))))


def read_stamp(science, masks, errors, xy, scale):
    x, y = np.rint(xy).astype(int)
    r = math.ceil(18 / scale)
    height, width = science.shape
    check(0 <= x - r and 0 <= y - r and x + r < width and y + r < height, "off_chip")
    region = np.s_[y - r : y + r + 1, x - r : x + r + 1]
    data = np.array(science.section[region], dtype=float)
    invalid = ~np.isfinite(data)
    for hdu in masks:
        invalid |= np.asarray(hdu.section[region]) != 0
    var = None
    if errors:
        hdu = errors[0]
        e = np.array(hdu.section[region], dtype=float)
        invalid |= (~np.isfinite(e)) | (e <= 0)
        var = e if hdu.name.upper() in VAR else e**2
    yy, xx = np.mgrid[y - r : y + r + 1, x - r : x + r + 1]
    return data, invalid, var, xx, yy


def fit_core(stamp, xy, scale):
    # Independent core location and width only. All fluxes use the common registration.
    data, bad, _, xx, yy = stamp
    x, y = (xx - xy[0]) * scale, (yy - xy[1]) * scale
    region = (x * x + y * y < 5.8**2) & ~bad
    check(region.sum() >= 16, "not_enough_core")
    u, v, z = x[region], y[region], data[region]
    base = np.median(z)
    amp = float(z.max() - base)
    check(amp > 0, "no_peak")
    z = (z - base) / amp
    weights = np.maximum(z - 0.12, 0)
    mx = np.average(u, weights=weights)
    my = np.average(v, weights=weights)
    check(np.hypot(mx, my) < 3.6, "far_peak")

    def residual(params):
        cx, cy, sx, sy, rho, a, b = params
        dx, dy = (u - cx) / sx, (v - cy) / sy
        q = (dx * dx + dy * dy - 2 * rho * dx * dy) / (1 - rho * rho)
        return a * np.exp(-0.5 * q) + b - z

    result = least_squares(
        residual,
        [mx, my, 1.25, 1.25, 0, 1, 0],
        bounds=([-4, -4, 0.3, 0.3, -0.8, 0.1, -2], [4, 4, 4, 4, 0.8, 4, 2]),
        loss="soft_l1",
        f_scale=0.09,
        max_nfev=48,
    )
    check(result.success, "core_fit_failed")
    cx, cy, sx, sy, rho, a, _b = result.x
    sig = np.sqrt(
        np.linalg.eigvalsh([[sx * sx, sx * sy * rho], [sx * sy * rho, sy * sy]])
    )
    return (
        np.array([cx, cy]) / scale,
        float(2.355 * np.sqrt(sig.prod())),
        float(sig[1] / sig[0]),
        float(abs(result.fun).max() / a),
    )


def fractional(x, y, r):
    d = np.hypot(x, y)
    weights = (d <= r - 0.708).astype(float)
    edge = np.abs(d - r) < 0.708
    offsets = (np.arange(12) + 0.5) / 12 - 0.5
    dx = (x[edge, None, None] + offsets[None, :, None]) ** 2
    dy = (y[edge, None, None] + offsets[None, None, :]) ** 2
    weights[edge] = np.mean(dx + dy < r * r, axis=(1, 2))
    return weights


def clipped_sky(data, sky):
    for _ in range(4):
        check(sky.sum() >= 32, "insufficient_sky")
        med = float(np.median(data[sky]))
        rms = mad(data[sky])
        check(rms > 0, "flat_sky")
        keep = sky & (abs(data - med) < 3.5 * rms)
        if np.array_equal(keep, sky):
            break
        sky = keep
    check(sky.sum() >= 32, "insufficient_sky")
    return sky, float(np.median(data[sky])), mad(data[sky])


def measure(stamp, i, xy, scale, fwhm, meta, star):
    data, bad, var, xx, yy = stamp
    x, y = xx - xy[i, 0], yy - xy[i, 1]
    d = np.hypot(x, y) * scale
    sky = (d >= 8) & (d <= 14)
    expect = sky.sum()
    sky &= ~bad
    # Remove nearby field sources, including the two west of C.
    for j, pos in enumerate(xy):
        if j != i and np.linalg.norm(pos - xy[i]) * scale < 21:
            sky &= (xx - pos[0]) ** 2 + (yy - pos[1]) ** 2 > (
                max(4, 1.65 * fwhm) / scale
            ) ** 2
    sky, bg, rms = clipped_sky(data, sky)
    check(sky.sum() > 0.39 * expect, "sky_masked")
    flags = star["flags"]
    peak = np.max(data[d < max(4.5, fwhm)])
    limit = meta["linear_limit"]
    if limit is None:
        flags.append("unknown_linearity")
    elif peak >= limit:
        flags.append("saturated_or_nonlinear")
    elif peak > 0.9 * limit:
        flags.append("near_limit")
    if np.any(bad & (d < 4.5)):
        flags.append("bad_core")
    if not np.isfinite(peak):
        peak = None
    star.update(peak=peak, sky=bg, sky_sigma=rms, sky_n=int(sky.sum()))
    for name, rad in [("main", meta["radius_arcsec"]), ("small", 3.0), ("large", 5.0)]:
        w = fractional(x, y, rad / scale)
        use = w > 0
        if np.any(use & bad):
            flags.append("bad_" + name + "_aperture")
            continue
        area = float(w.sum())
        flux = float(np.sum(w[use] * (data[use] - bg)))
        check(flux > 0, "nonpositive_flux")
        if var is not None:
            noise = np.sum(var[use] * w[use] ** 2)
        elif meta["gain"] is not None:
            noise = rms**2 * np.sum(w**2) + flux / meta["gain"]
        else:
            noise = None
        err = (
            float(np.sqrt(noise + math.pi / 2 * rms**2 * area**2 / sky.sum()))
            if noise is not None
            else None
        )
        if name == "main":
            if err is None:
                flags.append("unknown_noise")
            elif flux / err < 20:
                flags.append("low_snr")
            halves = [
                float(np.median(data[q & sky]))
                for q in (x > 0, x <= 0, y > 0, y <= 0)
                if np.count_nonzero(q & sky) > 12
            ]
            span = (
                (max(halves) - min(halves)) * area / flux if len(halves) == 4 else None
            )
            if span is None or span > 0.10:
                flags.append("sky_imbalance")
            star.update(
                flux=flux,
                flux_err=err,
                snr=flux / err if err else None,
                sky_span=span,
                mag_err=LOG * err / flux if err else None,
            )
        star["m_" + name] = -2.5 * math.log10(flux / meta["exposure"])
    if flags:
        # Retain measured counts in the diagnostics even where no magnitude is trustworthy.
        for k in ("m_main", "m_small", "m_large", "mag_err"):
            star.pop(k, None)


def png_stamp(stamp, xy, scale, radius, bg, rms):
    """Small local grayscale PNG with later SVG overlay. No FITS metadata."""
    data, bad, _, xx, yy = stamp
    y0, x0 = round(xy[1] - yy[0, 0]), round(xy[0] - xx[0, 0])
    r = int(14 / scale)
    area = np.s_[y0 - r : y0 + r + 1, x0 - r : x0 + r + 1]
    valid = np.where(bad[area], bg, data[area])
    z = np.arcsinh(np.maximum(0, (valid - bg) / max(1, rms) + 1))
    z = (255 * z / max(1, z.max())).astype("uint8")
    rgb = np.repeat(z[:, :, None], 3, axis=2)
    rgb[bad[area]] = [255, 90, 95]
    n = len(rgb)

    def chunk(tag, payload):
        return (
            struct.pack(">I", len(payload))
            + tag
            + payload
            + struct.pack(">I", zlib.crc32(tag + payload))
        )

    png = b"\x89PNG\r\n\x1a\n" + chunk(
        b"IHDR", struct.pack(">IIBBBBB", n, n, 8, 2, 0, 0, 0)
    )
    png += chunk(
        b"IDAT", zlib.compress(b"".join(b"\0" + row.tobytes() for row in rgb[::-1]))
    ) + chunk(b"IEND", b"")
    return {
        "image": base64.b64encode(png).decode(),
        "n": n,
        "cx": n / 2 + (xy[0] - round(xy[0])),
        "cy": n / 2 - (xy[1] - round(xy[1])),
        "r": radius / scale,
    }


def reduce_frame(
    path, *, gain=None, linear_limit=None, date_is_mid=False, preview=False
):
    with path.open("rb") as f:
        digest = hashlib.file_digest(f, "sha256").hexdigest()
    with fits.open(path, memmap=False, lazy_load_hdus=True) as hdus:
        images = [i for i in hdus if i.is_image and i.shape and len(i.shape) == 2]
        options = [h for h in images if h.name.upper() not in DQS + SIGMA + VAR]
        check(len(options) == 1, "expected_one_science_image")
        sci = options[0]
        h = hdus[0].header.copy()
        if sci is not hdus[0]:
            h.update(sci.header)
        masks = [s for s in images if s.name.upper() in DQS]
        errors = [s for s in images if s.name.upper() in SIGMA + VAR]
        check(
            len(errors) <= 1 and all(s.shape == sci.shape for s in errors + masks),
            "bad_extension_shape",
        )
        exp = positive(h.get("EXPTIME", h.get("EXPOSURE")))
        check(exp, "missing_exposure")
        t, clock = parse_time(h, exp, date_is_mid)
        xy, scale = sky_position(h, t)
        if gain is None:
            if "EGAIN" in h:
                gain = positive(h["EGAIN"])
            elif "GAIN" in h:
                comment = h.comments["GAIN"].lower().replace(" ", "")
                if ("e-" in comment or "electron" in comment) and (
                    "adu" in comment or "dn" in comment
                ):
                    gain = positive(h["GAIN"])
        if linear_limit is None:
            limits = [
                positive(h.get(k))
                for k in ("SATURATE", "SATLEVEL", "SATURAT", "LINLIMIT")
            ]
            linear_limit = min((x for x in limits if x), default=None)
        meta = {
            "sha256": digest,
            "mid_utc": t.isoformat(timespec="milliseconds").replace("+00:00", "Z"),
            "time_source": clock,
            "filter": str(h.get("FILTER", "")).strip(),
            "exposure": exp,
            "arcsec_per_pixel": scale,
            "gain": gain,
            "error_model": "variance_plane"
            if errors
            else "sky_plus_counts"
            if gain
            else "none",
            "mask_planes": len(masks),
            "linear_limit": linear_limit,
            "airmass": positive(h.get("AIRMASS")),
            "flags": [],
        }
        if str(h.get("IMAGETYP", h.get("IMGTYPE", "object"))).lower() in (
            "bias",
            "dark",
            "flat",
            "focus",
        ):
            meta["flags"].append("not_science")
        if str(h.get("BUNIT", "")).lower().strip() in (
            "adu/s",
            "electron/s",
            "counts/s",
            "e-/s",
        ):
            meta["flags"].append("rate_units")
        stamps = {}
        stars = {key: {"flags": []} for key in MEASURED}
        centers = {}
        for i, key in enumerate(MEASURED):
            s = stars[key]
            try:
                stamp = stamps[key] = read_stamp(sci, masks, errors, xy[i], scale)
                offset, fwhm, elong, resid = fit_core(stamp, xy[i], scale)
                s.update(
                    dx_arcsec=offset[0] * scale,
                    dy_arcsec=offset[1] * scale,
                    fwhm_arcsec=fwhm,
                    elongation=elong,
                    core_residual=resid,
                )
                if fwhm / scale < 1.5:
                    s["flags"].append("undersampled")
                if fwhm > 4.7:
                    s["flags"].append("broad_psf")
                if elong > 1.6:
                    s["flags"].append("elongated")
                if resid > 0.35:
                    s["flags"].append("core_outlier")
                if np.linalg.norm(offset) * scale > 3:
                    s["flags"].append("wcs_offset")
                centers[key] = offset
            except ValueError as err:
                s["flags"].append(
                    str(err)
                    if re.fullmatch(r"[a-z_]+", str(err))
                    else "measurement_failed"
                )
    refs = [k for k in REFERENCES if k in centers and not stars[k]["flags"]]
    if len(refs) < 2:
        meta["flags"].append("registration_failed")
        return meta, stars, {}
    shift = np.median([centers[k] for k in refs], axis=0)
    width = float(np.median([stars[k]["fwhm_arcsec"] for k in refs]))
    registered = xy + shift
    meta.update(
        offset_x_arcsec=shift[0] * scale,
        offset_y_arcsec=shift[1] * scale,
        fwhm_arcsec=width,
        radius_arcsec=float(np.clip(width * 1.40, 2.8, 4.5)),
    )
    thumbnails = {}
    for i, key in enumerate(MEASURED):
        s = stars[key]
        if key not in stamps:
            continue
        s.update(x_fits=registered[i, 0] + 1, y_fits=registered[i, 1] + 1)
        if key in centers:
            s["residual_arcsec"] = float(np.linalg.norm(centers[key] - shift) * scale)
            if s["residual_arcsec"] > max(0.5, 0.25 * width):
                s["flags"].append("centroid_mismatch")
            if not 0.68 <= s["fwhm_arcsec"] / width <= 1.42:
                s["flags"].append("profile_mismatch")
        try:
            measure(stamps[key], i, registered, scale, width, meta, s)
        except ValueError as err:
            s["flags"].append(
                str(err) if re.fullmatch(r"[a-z_]+", str(err)) else "measurement_failed"
            )
        if preview and "sky" in s:
            thumbnails[key] = png_stamp(
                stamps[key],
                registered[i],
                scale,
                meta["radius_arcsec"],
                s["sky"],
                s["sky_sigma"],
            )

    def diff(key, terms, kind="main"):
        if any(stars[k]["flags"] or "m_" + kind not in stars[k] for k in terms):
            return
        meta[key] = sum(weight * stars[k]["m_" + kind] for k, weight in terms.items())
        if kind == "main":
            meta[key + "_err"] = math.sqrt(
                sum((weight * stars[k]["mag_err"]) ** 2 for k, weight in terms.items())
            )

    for a, b in ("AC", "AD", "AE", "CD", "CE", "DE"):
        diff(a + b, {a: 1, b: -1})
    for who in "AB":
        terms = {who: 1, "C": -0.5, "D": -0.5}
        diff(who + "CD", terms)
        if who == "A":
            for k in ("small", "large"):
                diff("ACD_" + k, terms, k)
    return meta, stars, thumbnails
