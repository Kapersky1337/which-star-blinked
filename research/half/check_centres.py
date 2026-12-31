"""Numerical controls independent of the archived time series."""

from fractions import Fraction as F

import numpy as np

from historical import integrated_trapezoid
from period_interval import interval


def area(t, duration, ramp, cadence):
    # The trapezoid is piecewise linear, so the trapezoidal rule at every knot
    # gives its exact integral without using the model's analytic primitive.
    half = duration / 2
    shoulder = half - duration * ramp
    a, b = t - cadence / 2, t + cadence / 2
    knots = np.array([-half, -shoulder, shoulder, half])
    grid = np.unique([a, *knots[(knots > a) & (knots < b)], b])
    height = np.interp(grid, knots, [0, 1, 1, 0], left=0, right=0)
    return np.trapezoid(height, grid) / cadence


def main():
    x = np.linspace(-0.35, 0.35, 201)
    for cadence in (1800 / 86400, 600 / 86400, 200 / 86400):
        for ramp in (0.01, 0.10, 0.45, 0.499):
            actual = integrated_trapezoid(x, 0.17, ramp, cadence)
            check = [area(t, 0.17, ramp, cadence) for t in x]
            np.testing.assert_allclose(actual, check, atol=2e-12, rtol=0)

    # Two cycles apart, a one-second allowance permits +/-1 s in each slope.
    # The measured deep slope is 5 s, shallow 3 s, so the difference spans 0 to 4.
    data = {"shallow": [(0, F(0)), (2, F(6))], "deep": [(0, F(4)), (2, F(14))]}
    a, b = interval(data, F(1))
    np.testing.assert_allclose([a["deep_minus_shallow_s"], b["deep_minus_shallow_s"]], [0, 4])
    data["deep"].append((2, F(17)))
    if interval(data, F(1)):
        raise ArithmeticError("Same-cycle conflict should be infeasible")
    print("Passed 2,412 integrated samples, the exact interval and a same-cycle conflict.")


if __name__ == "__main__":
    main()
