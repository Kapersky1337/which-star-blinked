"""Challenge every numerical enclosure using a separate half-angle calculation."""

import itertools

import numpy as np

import envelope as E

t, _, _, _ = E.load()
P = 20.15665269
T = 1483.80941343
sec = 86400


def solve(h, x, period=P, shift=0.0):
    # Stable edge-on half angle with no cancellation as h tends to +1.
    b = np.sqrt((1 - x) * (1 + x))
    k = x * np.sqrt((1 - h) * (1 + h))
    e = np.hypot(h, k)
    E0 = -2 * np.arctan(b * (e + h) / ((1 + e) * x))
    m = (2 * np.pi * ((t - T - shift) / period) + E0 - e * np.sin(E0) + np.pi) % (
        2 * np.pi
    ) - np.pi
    a = m - np.pi / 2
    z = m + np.pi / 2
    for _ in range(50):
        v = (a + z) / 2
        f = v - e * np.sin(v) - m
        a, z = np.where(f <= 0, v, a), np.where(f > 0, v, z)
    Ep = (a + z) / 2
    beta = b * np.sqrt((1 + h) * (1 - h))
    # Convert back to true anomaly. Add cos(f+w) and e cos(w) in the orbital frame.
    # cos(f), sin(f) from Kepler, cos(w)=k/e, sin(w)=h/e.
    factor = (2 * np.pi * 1.3271244e20 / (period * sec)) ** (1.0 / 3) / 1000
    # Combine cos(f)+e before dividing by beta for stability.
    return (
        factor
        * ((k / e) * (beta * np.cos(Ep)) - (h / e) * np.sin(Ep))
        / (1 - e * np.cos(Ep))
    )


def stress():
    rng = np.random.default_rng(391)
    hgrid = np.linspace(-1, 1, E.NH + 1).reshape(-1, 1)
    for width in [False, True]:
        xs, offsets, crange = E.setup(t, width)
        n = bad = unbounded = 0
        nearest = np.inf
        rv_min = np.inf
        rv_max = -np.inf
        for x0, x1 in itertools.pairwise(xs):
            ha, hb = hgrid[:-1], hgrid[1:]
            lo, hi = E.bounds(ha, hb, x0, x1, offsets, crange)
            unbounded += np.sum(~np.isfinite(lo))
            for kind in ["left", "right", "random", "random"]:
                if kind == "left":
                    h = np.maximum(ha, -1 + 1.0e-15)
                    x = x0
                    p = P - int(width) * 10 / sec
                    shift = 15 / 1440 * int(width)
                elif kind == "right":
                    h = np.minimum(hb, 1 - 1.0e-15)
                    x = x1
                    p = P + int(width) * 10 / sec
                    shift = -15 / 1440 * int(width)
                else:
                    h = rng.uniform(ha, hb)
                    x = rng.uniform(x0, x1, h.shape)
                    p = P + rng.uniform(-1, 1, h.shape) * 10 / sec * int(width)
                    shift = rng.uniform(-1, 1, h.shape) * 15 / 1440 * int(width)
                vel = solve(h, x, p, shift)
                n += vel.size
                bad += np.count_nonzero((vel < lo) | (vel > hi) | (~np.isfinite(vel)))
                nearest = min(nearest, np.min(vel - lo), np.min(hi - vel))
                rv_min = min(rv_min, np.min(vel))
                rv_max = max(rv_max, np.max(vel))
        print(
            "wide",
            width,
            n,
            "tests, failures",
            bad,
            "unbounded per full grid",
            unbounded,
            "nearest margin",
            nearest,
            "vmin vmax",
            rv_min,
            rv_max,
            flush=True,
        )
        assert bad == 0


def check_residuals():
    # For each tested model and sign, y_i - a*v_i can be fitted with a
    # constant gamma. The exact minimax loss is half its span.
    rng = np.random.default_rng(401)
    _t, y, errors, _ = E.load()
    for _ in range(75):
        v = solve(rng.uniform(-0.99, 0.99), 0.6220928839)
        a = 1 / 11
        for sign in (-1.0, 1.0):
            diff = y - sign * a * v
            z = E.evaluate(v[None, :] - 0.01, v[None, :] + 0.01, y, errors, a)[0]
            assert z[0] <= np.ptp(v) + 1.0e-9
            assert z[1] <= np.ptp(diff) / 2 + 1.0e-9
            exact = np.max(
                (diff[:, None] - diff[None, :]) / (errors[:, None] + errors[None, :])
            )
            assert z[2] <= exact + 1.0e-9
    print("150 explicit velocity curves passed the residual checks.")


if __name__ == "__main__":
    stress()
    check_residuals()
