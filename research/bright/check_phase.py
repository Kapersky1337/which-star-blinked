"""Check barycentric timing, the sign of both velocity curves and the timing-only root."""

import argparse
from math import cos, pi, radians, sqrt
from pathlib import Path
import sys

import astropy.units as u
from astropy.constants import c
from astropy.coordinates import SkyCoord, get_body_barycentric
from astropy.time import Time
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

from counterexample import APO, GAP, HERE, PERIOD, SECONDS, START, read


def quadrature(e, omega, elapsed):
    # In a Kepler orbit dt/df is proportional to the squared orbital radius.
    # Integrate in true anomaly, independently of the eccentric-anomaly solver.
    f0 = -pi/2 - omega

    def days(f):
        area = quad(lambda angle: (1 + e*cos(angle))**-2, f0, f, epsabs=1e-12, epsrel=1e-12)[0]
        return PERIOD * (1 - e**2)**1.5 * area / (2*pi)

    gap = days(f0 + pi)
    f = brentq(lambda angle: days(angle) - elapsed % PERIOD, f0, f0 + 2*pi)
    K = (2*pi * 1.3271244e20 / (PERIOD * SECONDS))**(1/3) / 1000 / sqrt(1-e**2)
    return gap, K * (cos(f + omega) + e*cos(omega))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--spectra", type=Path, default=HERE.parent / "spectra")
    args = parser.parse_args()
    sys.path.insert(0, str(args.spectra.resolve()))
    from velocity import relative_rv

    raw = read(HERE / "timing-input.csv")
    visits = read(HERE / "visit-times.csv")
    times = np.array([float(row["btjd"]) for row in visits])
    if len(times) != 2:
        raise ValueError("Expected two midpoint times")
    for row, btjd in zip(raw, times, strict=True):
        t = Time(row["jd_mid_utc"], format="jd", scale="utc", location=APO)
        direction = SkyCoord(float(row["ra_deg"]), float(row["dec_deg"]), unit="deg")
        earth = get_body_barycentric("earth", t).xyz.to_value(u.m)
        site = APO.get_gcrs_posvel(t)[0].xyz.to_value(u.m)
        seconds = np.dot(earth + site, direction.cartesian.xyz.value) / c.value
        calculated = t.tdb.jd - 2457000 + seconds / SECONDS
        np.testing.assert_allclose((calculated - btjd) * SECONDS, 0, atol=0.001, rtol=0)
    np.testing.assert_allclose(times, [2264.66378569, 2974.70436527], atol=2e-7, rtol=0)

    phases = read(HERE / "model-phases.csv")
    expected = relative_rv(times)
    fitted = np.array([[float(row[f"v2_minus_v1_{year}_kms"]) for year in (2021, 2023)]
                       for row in phases])
    np.testing.assert_allclose(fitted, expected, atol=1e-7, rtol=0)
    difference = expected[:, 1] - expected[:, 0]
    np.testing.assert_allclose([difference.min(), difference.max()], [54.83335, 59.04621],
                               atol=0.0001, rtol=0)
    np.testing.assert_allclose([float(row["change_kms"]) for row in phases], difference,
                               atol=1e-7, rtol=0)
    print("Two light times and all 48 signed velocities agree.")

    tests = read(HERE / "timing-only.csv")
    alternate = []
    for row in tests:
        values = []
        for time, year in zip(times, (2021, 2023)):
            gap, rv = quadrature(float(row["e"]), radians(float(row["omega_deg"])), time - START)
            np.testing.assert_allclose(gap, GAP, atol=1e-9, rtol=0)
            np.testing.assert_allclose(rv, float(row[f"v2_minus_v1_{year}_kms"]), atol=1e-7, rtol=0)
            values.append(rv)
        alternate.append(values[1] - values[0])
    if not (alternate[0] < 0 < alternate[2] and abs(alternate[1]) < 1e-7):
        raise ArithmeticError("The sign change or timing-only counterexample failed")
    print("Independent area integrals reproduce all four gaps and the velocity reversal in the bracket.")
    weights = read(HERE / "line-weights.csv")
    for row in weights:
        q = float(row["M2_over_M1"])
        frac = float(row["fraction_of_pair_lines_from_2"])
        scale = float(row["total_mass_solar"])**(1/3)
        first, second = -q * expected / (1 + q), expected / (1 + q)
        centroid = scale * float(row["line_fraction_pair"]) * ((1-frac)*first + frac*second)
        diff = centroid[:, 1] - centroid[:, 0]
        np.testing.assert_allclose([diff.min(), diff.max()],
            [float(row["centroid_change_min_kms"]), float(row["centroid_change_max_kms"])],
            atol=1e-7, rtol=0)
    print(f"Checked {len(weights)} line-weight illustrations.")


if __name__ == "__main__":
    main()
