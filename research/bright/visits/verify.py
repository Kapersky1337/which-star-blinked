"""Recompute the bright-neighbor visit and lag tables from public SDSS metadata and FITS."""

import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
from urllib.parse import urlparse

import numpy as np
import requests
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.time import Time
from scipy.interpolate import CubicSpline
from scipy.ndimage import gaussian_filter1d

ROOT = Path(__file__).resolve().parent
SOURCES = json.loads((ROOT / "sources.json").read_text())
A = SkyCoord(92.03011652485442, 0.703440109781399, unit="deg")
B = SkyCoord(92.03571669071134, 0.7104271061354727, unit="deg")
C = 299792.458
GAIA = "3122969475108584320"
SDSS = "74943511"
TIC = "232274485"


def require(value, reason):
    if not value:
        raise ValueError(reason)


def read_source(name, cache):
    require(Path(name).name == name, "Invalid source name")
    src = SOURCES[name]
    url = urlparse(src["url"])
    require(
        url.scheme == "https"
        and url.hostname in {"data.sdss.org", "skyserver.sdss.org"},
        "Unexpected archive",
    )
    if cache is None:
        with requests.get(src["url"], timeout=(10, 60), stream=True) as response:
            response.raise_for_status()
            data = bytearray()
            for piece in response.iter_content(65536):
                data.extend(piece)
                require(len(data) <= 1_000_000, "Unexpected response size")
        raw = bytes(data)
    else:
        raw = (cache / name).read_bytes()
    if hashlib.sha256(raw).hexdigest() != src["sha256"]:
        # SQL responses can return the same records in a different order.
        require(
            name.endswith(".csv") and canonical(raw) == src["rows_sha256"],
            "Data changed. Recheck " + name,
        )
    return raw


def canonical(raw):
    lines = raw.decode("utf-8-sig").splitlines()
    return hashlib.sha256("\n".join(lines[:2] + sorted(lines[2:])).encode()).hexdigest()


def table(name, cache):
    raw = read_source("dr20-" + name + ".csv", cache)
    lines = raw.decode("utf-8-sig").splitlines()
    require(lines[0] == "#Table1", "Unexpected SkyServer output")
    return list(csv.DictReader(lines[1:]))


def sep(hdr, star):
    return SkyCoord(hdr["RA"], hdr["DEC"], unit="deg").separation(star).arcsec


def chip(data, number):
    # The files have different sampling. Work on their own grids in increasing log wavelength.
    f, err, bits, w, sky, tr = [
        data[n].data[number, ::-1].astype(float) for n in [1, 2, 3, 4, 5, 7]
    ]
    x = C * np.log(w)
    require(np.all(np.diff(x) > 0), "Nonmonotonic wavelength")
    good = (
        (bits == 0)
        & (f > 0)
        & (err > 0)
        & (f / err > 30)
        & (abs(sky) < 0.3 * f)
        & (tr > 0.95)
    )
    good[:10] = False
    good[-10:] = False
    width = 70 / np.median(np.diff(x))
    norm = gaussian_filter1d(good.astype(float), width)
    cont = gaussian_filter1d(f * good, width) / np.maximum(norm, 1.0e-8)
    good &= norm > 0.25
    require(good.sum() > 500, "Insufficient unmasked spectrum")
    flux = np.where(good, f / np.maximum(cont, 1) - 1, 0)
    return x, flux, good


def ccf(a, b):
    x, y, valid = a
    z, flux, mask = b
    # Fill masked holes only for spline construction. Reject masked brackets at every trial.
    fit = CubicSpline(z, np.interp(z, z[mask], flux[mask]))

    def score(v):
        t = x + v
        j = np.clip(np.searchsorted(z, t), 1, len(z) - 1)
        both = valid & mask[j - 1] & mask[j] & (t >= z[0]) & (t <= z[-1])
        require(both.sum() > 300, "Insufficient overlap")
        return np.corrcoef(y[both], fit(t[both]))[0, 1], int(both.sum())

    coarse = np.arange(-140.0, 141.0)
    peak = coarse[np.argmax([score(v)[0] for v in coarse])]
    grid = np.arange(peak - 1, peak + 1.01, 0.02)
    scores, counts = zip(*(score(v) for v in grid))
    best = np.argmax(scores)
    return grid[best], scores[best], counts[best]


def calculate(cache):
    drp = sorted(table("apogee_drp_allvisit", cache), key=lambda r: r["MJD"])
    matches = {r["mjd"]: r for r in table("sdss-B", cache)}
    rows = table("sdss-B-by-tic", cache)
    families = {r["mjd"]: r for r in table("assignment-status", cache)}
    combined = table("drp-star", cache)
    links = {r["sas_url"] for r in table("allspec", cache) if r["sdss_id"] == SDSS}
    require(
        len(drp) == len(matches) == len(rows) == 2
        and all(r["tic_v8_id"] == TIC for r in rows),
        "Changed visit inventory",
    )
    require(
        len(combined) == 1
        and combined[0]["SDSS_ID"] == SDSS
        and combined[0]["NGOODRVS"] == "2",
        "Changed DRP quality assessment",
    )
    visits = []
    spectra = []
    for d in drp:
        name = d["FILE"]
        require(SOURCES[name]["url"] in links, "Source no longer in allspec")
        m = matches[d["MJD"]]
        cohort = families[d["MJD"]]
        require(
            m["tic_v8_id"] == TIC
            and m["gaia_dr3_source_id"] == GAIA
            and m["sdss_id"] == d["SDSS_ID"] == SDSS,
            "Wrong target",
        )
        require(
            all(m[k] == cohort[k] for k in ("assigned", "valid", "on_target")),
            "Assignment mismatch",
        )
        with fits.open(io.BytesIO(read_source(name, cache)), memmap=False) as f:
            h = f[0].header
            require(
                str(h["GSRCID"]) == GAIA
                and str(h["SDSSID"]) == SDSS
                and h["OBJID"] == d["APOGEE_ID"],
                "FITS identification mismatch",
            )
            require(
                str(h["MJD5"]) == d["MJD"]
                and str(h["FIBERID"]) == d["FIBERID"] == m["fiber"]
                and str(h["PLATE"]) == d["PLATE"] == cohort["plate"],
                "Wrong visit",
            )
            require(
                h["DATE-OBS"] == d["DATEOBS"]
                and abs(Time(h["UT-MID"], scale="utc").jd - h["JD-MID"]) < 1 / 86400,
                "Time mismatch",
            )
            require(sep(h, A) > 31 and sep(h, B) < 0.1, "Pointing mismatch")
            require(
                abs(float(d["VRAD"]) - float(d["VREL"]) - float(d["BC"])) < 1.0e-4
                and abs(float(m["v_rad"]) - float(d["VRAD"])) < 1.0e-4,
                "Velocity mismatch",
            )
            require(
                abs(float(d["SNR"]) - float(h["SNR"])) < 0.001
                and str(h["STARFLAG"]) == d["STARFLAG"],
                "Visit quality mismatch",
            )
            visits.append(
                {
                    "mjd_label": d["MJD"],
                    "plate": d["PLATE"],
                    "fiber": d["FIBERID"],
                    "visit_utc_start": h["DATE-OBS"],
                    "visit_utc_mid": h["UT-MID"],
                    "jd_mid_utc": h["JD-MID"],
                    "exposure_s": h["EXPTIME"],
                    "frames": h["NCOMBINE"],
                    "ra_deg": h["RA"],
                    "dec_deg": h["DEC"],
                    "distance_B_arcsec": f"{sep(h, B):.4f}",
                    "distance_A_arcsec": f"{sep(h, A):.4f}",
                    "snr": h["SNR"],
                    "vrel_kms": d["VREL"],
                    "vrelerr_kms": d["VRELERR"],
                    "bc_kms": d["BC"],
                    "vrad_kms": d["VRAD"],
                    "drp_starflag": d["STARFLAG"],
                    "drp_n_components": d["N_COMPONENTS"],
                    "mwm_spectrum_flags": m["spectrum_flags"],
                    "mwm_doppler_flags": m["doppler_flags"],
                    "mwm_snr": m["snr"],
                    "mwm_valid": m["valid"],
                    "mwm_assigned": m["assigned"],
                    "mwm_on_target": m["on_target"],
                    "fits_valid": h.get("VALID", "absent"),
                    "fits_assigned": h.get("ASSIGNED", "absent"),
                    "fits_ontarget": h.get("ONTARGET", "absent"),
                    "matching_plate_date_rows": cohort["listed"],
                    "apvisit_url": SOURCES[name]["url"],
                }
            )
            spectra.append([chip(f, i) for i in range(3)])
    bc = float(drp[1]["BC"]) - float(drp[0]["BC"])
    checks = []
    for i, (early, late) in enumerate(zip(*spectra)):
        for order, a, b, sign in [
            ("early_grid", early, late, 1),
            ("late_grid", late, early, -1),
        ]:
            peak, score, count = ccf(a, b)
            # Translate the comparison wavelength solution by 42 km/s to test the sign and scale.
            if sign == 1:
                shifted = (b[0] + 42, b[1], b[2])
                require(
                    abs(ccf(a, shifted)[0] - peak - 42) < 0.05, "Lag translation failed"
                )
            checks.append(
                {
                    "chip_index": i,
                    "grid": order,
                    "overlap_pixels": count,
                    "correlation": f"{score:.4f}",
                    "observed_2023_minus_2021_kms": f"{sign * peak:.2f}",
                    "delta_bc_kms": f"{bc:.6f}",
                    "corrected_2023_minus_2021_kms": f"{sign * peak + bc:.3f}",
                }
            )
    return {"visits.csv": visits, "shifts.csv": checks}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--inputs", type=Path, help="Optional offline folder with source basenames"
    )
    parser.add_argument(
        "--out",
        type=Path,
        help="Write derived tables to a new directory instead of comparing",
    )
    args = parser.parse_args()
    tables = calculate(args.inputs)
    if args.out is not None:
        args.out.mkdir()
    for name, rows in tables.items():
        stream = io.StringIO()
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
        text = stream.getvalue()
        if args.out is None:
            require((ROOT / name).read_text() == text, "Derived table differs: " + name)
            print(name, "matches")
        else:
            (args.out / name).write_text(text)
            print(name, "written")


if __name__ == "__main__":
    main()
