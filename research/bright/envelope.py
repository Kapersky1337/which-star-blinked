"""Numerical enclosure for a family of Keplerian single-line velocities."""

from itertools import pairwise, product

import numpy as np

from motion import GAP, PERIOD, ROOT, SECONDS, START, C, read, write

PAD = 2e-10
OMIT_DAYS = {"2016-04-24", "2017-08-10"}
STRICT_DAYS = {
    "2015-03-20",
    "2016-04-24",
    "2016-11-09",
    "2017-08-10",
    "2017-11-10",
    "2017-11-14",
    "2018-05-03",
    "2018-08-19",
    "2019-02-12",
}
NH, NX = 4096, 8


def both(*values):
    arrays = np.broadcast_arrays(*values)
    return np.minimum.reduce(arrays) - PAD, np.maximum.reduce(arrays) + PAD


def multiply(first, second):
    return both(*(a * b for a, b in product(first, second)))


def angle_bounds(m, e):
    # At fixed M, sin(E) cannot change sign as e varies. Do not wrap angles.
    left, right = m - 1.01, m + 1.01
    for _ in range(42):
        mid = (left + right) / 2
        below = mid - e * np.sin(mid) < m
        left, right = np.where(below, mid, left), np.where(below, right, mid)
    return (left + right) / 2


def trig_span(func, pair):
    a, b = pair
    radius = (b - a) / 2 + PAD
    value = func((a + b) / 2)
    return np.maximum(-1.0, value - radius), np.minimum(1.0, value + radius)


def bounds(h0, h1, x0, x1, offsets, crange):
    # x = e cos(omega) / sqrt(1-h^2), h = e sin(omega).
    h2 = both(h0 * h0, h1 * h1, np.where(h0 * h1 <= 0, 0.0, h0 * h0))
    w = (np.maximum(0.0, 1 - h2[1]), np.minimum(1.0, 1 - h2[0]))
    elo = np.sqrt(x0 * x0 + (1 - x0 * x0) * np.maximum(0.0, h2[0])) - PAD
    ehi = np.minimum(1.0, np.sqrt(x1 * x1 + (1 - x1 * x1) * h2[1]) + PAD)
    # At the first conjunction A=e cos(E0), B=e sin(E0). B <= 0.
    a = both(x0 * x0 - (1 - x0 * x0) * h1, x1 * x1 - (1 - x1 * x1) * h0)
    assert 0 < x0 < x1 < 0.70
    bx = (x0 * np.sqrt(1 - x0 * x0), x1 * np.sqrt(1 - x1 * x1))
    b = (-bx[1] * (1 + h1) - PAD, -np.maximum(0.0, bx[0] * (1 + h0) - PAD))
    assert np.all((a[0] > 0) | (b[1] < 0))
    e0 = both(*(np.arctan2(s, c) for s, c in product(b, a)))
    mlo = e0[0] - b[1] + offsets[0]
    mhi = e0[1] - b[0] + offsets[1]
    angles = angle_bounds(
        np.stack([mlo, mlo, mhi, mhi]), np.stack([elo, ehi, elo, ehi])
    )
    E = both(*angles)
    cosine, sine = trig_span(np.cos, E), trig_span(np.sin, E)
    num1 = multiply(multiply(bx, w), cosine)
    num2 = multiply((h0, h1), sine)
    top = multiply((num1[0] - num2[1], num1[1] - num2[0]), crange)
    ec = multiply((elo, ehi), cosine)
    den = multiply((elo, ehi), (1 - ec[1], 1 - ec[0]))
    ok = den[0] > 0.0001
    inv = (1 / np.maximum(0.0001, den[1]), 1 / np.maximum(0.0001, den[0]))
    lo, hi = multiply(top, inv)
    return np.where(ok, lo - 0.001, -np.inf), np.where(ok, hi + 0.001, np.inf)


def setup(t, wide):
    tol = int(wide)
    period = (PERIOD - 10 * tol / SECONDS, PERIOD + 10 * tol / SECONDS)
    gap = (GAP - 30 * tol / 1440, GAP + 30 * tol / 1440)

    def fraction(x):
        return (np.arccos(x) - x * np.sqrt(1 - x * x)) / np.pi

    x0, x1 = (0.619, 0.625) if wide else (0.62209288, 0.62209289)
    assert fraction(x0) > gap[1] / period[0] and fraction(x1) < gap[0] / period[1]
    z = t - START
    anchor = np.rint(z / PERIOD)
    offsets = both(
        *(
            2 * np.pi * ((z + d) / p - anchor)
            for p in period
            for d in (-15 * tol / 1440, 15 * tol / 1440)
        )
    )
    crange = both(*(C * (PERIOD / p) ** (1 / 3) for p in period))
    return np.linspace(x0, x1, NX + 1), offsets, crange


def evaluate(lo, hi, rv, err, factor):
    # Every pair shares one unknown zero point.
    lower = lo[:, :, None] - hi[:, None, :]
    delta = rv[:, None] - rv[None, :]
    low = np.where(lower > 0, lower * factor, -np.inf)
    scale = err[:, None] + err[None, :]
    result = [np.max(lower, axis=(1, 2))]
    for weight in (2.0, scale):
        either = [
            np.max((low - sign * delta) / weight, axis=(1, 2)) for sign in (-1.0, 1.0)
        ]
        result.append(np.minimum(*either))
    return np.stack(result, axis=1)


def load():
    data = read(ROOT / "motion-samples.csv")
    cols = lambda k: np.array([float(r[k]) for r in data])
    return (
        cols("btjd"),
        cols("observed_minus_median_kms"),
        cols("formal_kms"),
        np.array([r["day_tdb"] for r in data]),
    )


def main():
    time, rv, err, dates = load()
    sep = np.min(
        [
            np.abs((time - START - offset + PERIOD / 2) % PERIOD - PERIOD / 2)
            for offset in [0.0, GAP]
        ],
        axis=0,
    )
    clean = (~np.isin(dates, list(OMIT_DAYS))) & (sep > 0.3)
    subsets = {
        "all": np.ones(len(time), bool),
        "far": clean,
        "strict": ~np.isin(dates, list(STRICT_DAYS)),
        "strict_far": (~np.isin(dates, list(STRICT_DAYS))) & (sep > 0.3),
    }
    h = np.linspace(-1.0, 1.0, NH + 1).reshape(-1, 1)
    records = []
    for wide in (False, True):
        xs, offsets, crange = setup(time, wide)
        best = {
            (strict, q): np.full(3, np.inf)
            for strict, q in product(subsets, (0.1, 0.25))
        }
        for x0, x1 in pairwise(xs):
            for i in range(0, NH, 128):
                lo, hi = bounds(
                    h[i : i + 128], h[i + 1 : i + 129], x0, x1, offsets, crange
                )
                assert np.all(lo <= hi)
                for strict, q in best:
                    mask = subsets[strict]
                    val = evaluate(
                        lo[:, mask], hi[:, mask], rv[mask], err[mask], q / (1 + q)
                    )
                    key = (strict, q)
                    best[key] = np.minimum(best[key], val.min(axis=0))
        for (strict, q), v in best.items():
            vals = np.floor((v - 0.001) * 100) / 100
            n = int(subsets[strict].sum())
            print("variable" if wide else "fixed", n, q, vals)
            records.append(
                {
                    "timing": "variable" if wide else "fixed",
                    "screen": strict,
                    "n": n,
                    "q_min": q,
                    "relative_span_kms": vals[0],
                    "minimax_floor_kms": vals[1],
                    "minimax_floor_formal": vals[2],
                }
            )
    write("envelope.csv", records)


if __name__ == "__main__":
    main()
