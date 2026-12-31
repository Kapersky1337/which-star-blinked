"""How little motion can an edge-on, single-visible-star explanation predict at B?"""

import argparse
import csv
import hashlib
import io
import sys
from pathlib import Path

import numpy as np
import requests
from astropy.time import Time
from scipy.optimize import brentq

from counterexample import (
    GAP,
    PERIOD,
    SECONDS,
    SEMIMAJOR_KM,
    START,
    TAU,
    geometry,
    read,
    write,
)

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent / "spectra"))
from velocity import relative_rv

B_ID = "3122969475108584320"
URL = (
    "https://gea.esac.esa.int/data-server/data?ID="
    + B_ID
    + "&RELEASE=Gaia+DR4&RETRIEVAL_TYPE=EPOCH_PARAMETERS_RVS_SINGLE"
    "&DATA_STRUCTURE=DATAMODEL_GAIA&FORMAT=csv"
)
SHA = "a039d218d543153b7a74e26919445d2208c71fd4b9bcc9ee485ebadc7bc665bd"
X = brentq(
    lambda x: (np.arccos(x) - x * np.sqrt(1 - x * x)) / np.pi - GAP / PERIOD, 0, 1
)
BETA0 = np.sqrt(1 - X * X)
C = TAU * SEMIMAJOR_KM / (PERIOD * SECONDS)
E_MAX = 0.90
H_MAX = np.sqrt((E_MAX**2 - X**2) / (1 - X**2))
STEPS = 2**18
BOUND = 150000.0  # km/s per unit h. See MOTION.md.


def gaia(path):
    if path:
        raw = path.read_bytes()
    else:
        response = requests.get(URL, timeout=60)
        response.raise_for_status()
        raw = response.content
    if hashlib.sha256(raw).hexdigest() != SHA:
        raise RuntimeError("Gaia input changed. Check table revision and formatting.")
    rows = list(csv.DictReader(io.StringIO(raw.decode())))
    assert len(rows) == len({r["transit_id"] for r in rows}) == 28
    assert all(
        r["source_id"] == B_ID
        and r["rv_validity_flag"] == "true"
        and r["rv_assumed_sb2"] == "false"
        for r in rows
    )
    col = lambda key: np.asarray([float(r[key]) for r in rows])
    # obs_time_rv is already barycentric. Only the time scale and zero point change.
    t = Time(2455197.5, col("obs_time_rv"), format="jd", scale="tcb").tdb
    dates = np.array([d[:10] for d in t.isot])
    assert len(set(dates)) == 21
    return (
        (t.jd1 - 2457000) + t.jd2,
        dates,
        col("radial_velocity"),
        col("radial_velocity_error"),
    )


def orbit(h, time):
    h = np.asarray(h).reshape(-1, 1)
    k = X * np.sqrt(1 - h * h)
    e = np.hypot(k, h)
    beta = np.sqrt(1 - e * e)
    a = X * X - BETA0**2 * h
    b = -BETA0 * X * (1 + h)
    m0 = np.arctan2(b, a) - b
    m = (m0 + TAU * (time - START) / PERIOD + np.pi) % TAU - np.pi
    E = m + 0.85 * e * np.sign(m)
    for _ in range(9):
        E -= (E - e * np.sin(E) - m) / (1 - e * np.cos(E))
    assert np.max(abs(E - e * np.sin(E) - m)) < 2e-13
    v = C * (beta * k * np.cos(E) - h * np.sin(E)) / (e * (1 - e * np.cos(E)))
    return v


def spans(v, dates):
    # An omitted date can shrink the span only if it includes a minimum or maximum.
    lo, hi = v.argmin(axis=1), v.argmax(axis=1)
    full = np.ptp(v, axis=1)
    trimmed = full.copy()
    for j in (lo, hi):
        keep = dates != dates[j, None]
        width = np.max(v, axis=1, initial=-np.inf, where=keep) - np.min(
            v, axis=1, initial=np.inf, where=keep
        )
        trimmed = np.minimum(trimmed, width)
    return np.column_stack((full, trimmed))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--gaia", type=Path, help="Use an existing Gaia response")
    time, dates, measured, err = gaia(p.parse_args().gaia)
    actual = np.ptp(measured)
    print(
        "B actual span, max formal error, constant minimax error",
        actual,
        err.max(),
        actual / 2,
    )
    trial = float(read(ROOT / "timing-only.csv")[1]["h"])
    examples = [trial, 0.0, -H_MAX, H_MAX]
    sampled = orbit(examples, time)
    for h, row in zip(examples, sampled):
        k = X * np.sqrt(1 - h * h)
        f, g = geometry(np.hypot(k, h), np.arctan2(h, k))
        assert abs(g - GAP) < 2e-9
        np.testing.assert_allclose(row, [f(t)[1] for t in time], atol=2e-7, rtol=0)
    shape = relative_rv(time)
    for v in [sampled, shape]:
        expected = np.stack([np.ptp(v[:, dates != d], axis=1) for d in set(dates)]).min(
            axis=0
        )
        np.testing.assert_allclose(spans(v, dates)[:, 1], expected, atol=1e-10, rtol=0)
    hgrid = np.linspace(-H_MAX, H_MAX, STEPS + 1)
    best = np.array([np.inf, np.inf])
    which = np.zeros(2)
    for i in range(0, len(hgrid), 1024):
        h = hgrid[i : i + 1024]
        window = spans(orbit(h, time), dates)
        for j in range(2):
            idx = window[:, j].argmin()
            if window[idx, j] < best[j]:
                best[j], which[j] = window[idx, j], h[idx]
    pad = BOUND * (2 * H_MAX / STEPS)
    print("x, C, h_max, span allowance", X, C, H_MAX, pad)
    print("least sampled spans and h", best, which)
    scenarios = [
        ("timing counterexample", spans(sampled[:1], dates)[0]),
        ("shape family minimum", spans(shape, dates).min(axis=0)),
        ("edge-on grid minimum", best),
        ("edge-on conservative floor", best - pad - 0.001),
    ]
    out = []
    for key, values in scenarios:
        print(key, values)
        for omit, value in enumerate(values):
            factor = 0.1 / 1.1
            out.append(
                {
                    "model": key,
                    "omit_one_date": omit,
                    "relative_span_kms": round(value, 5),
                    "component_span_q01_kms": round(value * factor, 5),
                    "min_error_q01_kms": round(
                        max(0.0, (value * factor - actual) / 2), 5
                    ),
                }
            )
    write("motion-bounds.csv", out)
    write(
        "motion-samples.csv",
        [
            {
                "btjd": round(time[i], 9),
                "day_tdb": dates[i],
                "observed_minus_median_kms": round(
                    measured[i] - np.median(measured), 6
                ),
                "formal_kms": err[i],
                "counterexample_relative_kms": round(sampled[0, i], 5),
                "shape_min_kms": round(min(shape[:, i]), 5),
                "shape_max_kms": round(max(shape[:, i]), 5),
            }
            for i in range(len(time))
        ],
    )


if __name__ == "__main__":
    main()
