"""Recover the five earlier event times in the blended MIT QLP series at B."""

import argparse
import csv
import hashlib
from io import BytesIO
from pathlib import Path

import numpy as np
import requests
from astropy.io import fits
from scipy.optimize import least_squares

HERE = Path(__file__).resolve().parent
TIC = 232274485
PERIOD = 20.15665269
EPOCH = {"shallow": 1483.80941343, "deep": 1486.45488281}
CYCLES = {6: 0, 33: 36, 87: 109}


def table(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def save(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def read_qlp(source, directory):
    sector = int(source["sector"])
    if int(source["cycle"]) != CYCLES[sector]:
        raise ValueError("Unexpected cycle in the QLP manifest")
    if directory is None:
        response = requests.get(source["url"], timeout=(15, 90))
        response.raise_for_status()
        raw = response.content
    else:
        raw = (directory / f"{TIC}-{sector}-QLP.fits").read_bytes()
    if hashlib.sha256(raw).hexdigest() != source["sha256"]:
        raise ValueError(f"Sector {sector} does not match the archived FITS checksum")
    with fits.open(BytesIO(raw)) as hdus:
        primary, series = hdus[0].header, hdus[1].header
        if (primary["TELESCOP"], primary["TICID"], primary["SECTOR"]) != (
            "TESS", TIC, sector
        ):
            raise ValueError("Wrong target or sector")
        if (series["TIMESYS"], series["TIMEREF"], series["BJDREFI"]) != (
            "TDB", "SOLARSYSTEM", 2457000
        ) or series.get("BJDREFF", 0) != 0:
            raise ValueError("Unexpected FITS time convention")
        data = hdus[1].data
        times = data["TIME"].astype(float)
        flux = data[source["flux_column"]].astype(float)
        good = (data["QUALITY"] == 0) & np.isfinite(times) & np.isfinite(flux)
    times, flux = times[good], flux[good]
    if not np.all(np.diff(times) > 0) or np.median(flux) <= 0:
        raise ValueError("Invalid QLP times or normalization")
    return times, 1000 * (1 - flux / np.median(flux))


def integrated_trapezoid(z, duration, ramp, cadence):
    """Unit-height trapezoid averaged over a rectangular cadence, all times in days."""
    width, half = duration * ramp, duration / 2

    def rise_integral(t):
        v = np.clip(t + half, 0, width)
        return 0.5 * v * v / width + np.maximum(0, t + half - width)

    def primitive(t):
        return rise_integral(t) - rise_integral(t - duration + width)

    return (primitive(z + cadence / 2) - primitive(z - cadence / 2)) / cadence


def recover(sector, kind, times, loss):
    cycle = CYCLES[sector]
    predicted = EPOCH[kind] + PERIOD * cycle
    cadence = np.median(np.diff(times))
    dt = times - predicted
    inside = abs(dt) < 0.42
    x, y = dt[inside], loss[inside]
    core = abs(x) <= 0.0847
    window = dict(
        sector=sector, cycle=cycle, label=kind, predicted_btjd=predicted,
        cadence_min=cadence * 1440, samples=len(x), central_samples=int(core.sum()),
        nearest_before_h=x[x < 0].max() * 24, nearest_after_h=x[x > 0].min() * 24,
    )
    # Preserve the original five-event selection, including its omission of the gap.
    if (sector, kind) == (87, "deep"):
        if not (core.sum() == 14 and not np.any(core & (x >= 0))):
            raise ValueError("Sector 87 deep-window coverage differs from the archive")
        return dict(**window, used=0), None

    def residual(p):
        shift, duration, ramp, depth, base, slope = p
        shape = integrated_trapezoid(x - shift, duration, ramp, cadence)
        return y - base - slope * x - depth * shape

    fit = least_squares(
        residual, [0, 0.17, 0.32, 5, 0, 0],
        bounds=([-0.11, 0.05, 0.01, 0, -30, -30], [0.11, 0.32, 0.499, 50, 30, 30]),
    )
    if not fit.success or not np.all(np.isfinite(fit.x)):
        raise RuntimeError(f"Failed to fit {sector} {kind}")
    shift, duration, ramp, depth, base, slope = fit.x
    return dict(**window, used=1), dict(
        sector=sector, label=kind, center=predicted + shift, shift_min=shift * 1440,
        d=duration, depth=depth, ramp_fraction=ramp, baseline_ppt=base,
        trend_ppt_per_day=slope, rms_ppt=np.sqrt(np.mean(fit.fun ** 2)),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fits-dir", type=Path, help="Read exact archived FITS offline")
    parser.add_argument("--out", type=Path, default=HERE, help="Output directory")
    args = parser.parse_args()
    sources = table(HERE / "qlp-sources.csv")
    if [int(s["sector"]) for s in sources] != list(CYCLES):
        raise ValueError("The manifest must contain sectors 6, 33 and 87 in order")
    coverage, results = [], []
    for source in sources:
        times, loss = read_qlp(source, args.fits_dir)
        for kind in EPOCH:
            window, fit = recover(int(source["sector"]), kind, times, loss)
            coverage.append(window)
            if fit is not None:
                results.append(fit)
                print(f"{fit['sector']:2} {kind:7} {fit['center']:.9f} BTJD")
    args.out.mkdir(parents=True, exist_ok=True)
    save(args.out / "historical.csv", results)
    save(args.out / "coverage.csv", coverage)


if __name__ == "__main__":
    main()
