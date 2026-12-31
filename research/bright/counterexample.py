"""What can two visit times at the bright neighbour B distinguish? No flux input."""

import argparse
import csv
from math import acos, atan2, cos, degrees, hypot, pi, radians, sin, sqrt
from pathlib import Path

import astropy.units as u
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.time import Time
from astropy.utils import iers
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
PERIOD = 20.15665269
START = 1483.80941343
GAP = 1486.45488281 - START
TAU = 2 * pi
SECONDS = 86400
# One nominal solar mass, G M in m^3 s^-2. Physical length below is in km.
SEMIMAJOR_KM = (1.3271244e20 * (PERIOD * SECONDS / TAU)**2)**(1/3) / 1000
APO = EarthLocation.from_geodetic(-(105 + 49/60 + 13.5/3600), 32 + 46/60 + 49.3/3600, 2788)
iers.conf.auto_download = False


def read(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def write(name, rows):
    with (HERE / name).open("w", newline="") as stream:
        writer = csv.DictWriter(stream, list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def visit(row):
    if (row["sdss_id"], row["gaia_source_id"]) != ("74943511", "3122969475108584320"):
        raise ValueError("Expected the bright neighbour B")
    point = SkyCoord(float(row["ra_deg"]), float(row["dec_deg"]), unit="deg")
    t = Time(row["jd_mid_utc"], format="jd", scale="utc", location=APO)
    offset = (t - Time(row["ut_mid"], scale="utc")).to_value(u.s)
    if abs(offset) > 0.5:
        raise ValueError("Midpoint disagrees with UT-MID")
    ltt = t.light_travel_time(point, kind="barycentric")
    btjd = (t.tdb + ltt - Time(2457000, format="jd", scale="tdb")).to_value(u.day)
    bc = point.radial_velocity_correction(obstime=t).to_value(u.km / u.s)
    if abs(bc - float(row["catalog_bc_kms"])) > 0.001:
        raise ValueError("Barycentric velocity correction differs by over 1 m/s")
    return dict(
        visit=row["visit"], jd_minus_ut_mid_s=offset, light_time_s=ltt.to_value(u.s),
        btjd=btjd, phase_from_nominal_shallow=((btjd - START) / PERIOD) % 1,
        calculated_bc_kms=bc,
    )


def mean_anomaly(f, e):
    E = atan2(sqrt(1 - e**2) * sin(f), e + cos(f))
    return E - e * sin(E)


def geometry(e, omega, shift=0.0, inc=pi/2):
    # True longitude is -pi/2 at shallow conjunction, +pi/2 at deep.
    m0 = mean_anomaly(-pi/2 - omega, e)
    gap = ((mean_anomaly(pi/2 - omega, e) - m0) % TAU) * PERIOD / TAU

    def state(time):
        M = (m0 + TAU * (time - START - shift) / PERIOD + pi) % TAU - pi
        E = brentq(lambda x: x - e * sin(x) - M, -pi, pi, xtol=1e-14)
        beta = sqrt(1 - e**2)
        z = (cos(E) - e) * sin(omega) + beta * sin(E) * cos(omega)
        dz = -sin(E) * sin(omega) + beta * cos(E) * cos(omega)
        factor = SEMIMAJOR_KM * sin(inc)
        return factor * z, factor * dz * TAU / (PERIOD * SECONDS * (1 - e * cos(E)))

    return state, gap


def model(row, times, exposure):
    e, omega = float(row["e"]), radians(float(row["omega_deg"]))
    state, gap = geometry(e, omega, float(row["short_shift"]), radians(float(row["inc_deg"])))
    if abs(gap - GAP - float(row["gap_shift"])) > 1e-9:
        raise ValueError("The orbital convention fails to recover this fitted gap")
    v = [state(t)[1] for t in times]
    endpoints = [(t - s/(2*SECONDS), t + s/(2*SECONDS)) for t, s in zip(times, exposure)]
    integrated = [(state(b)[0] - state(a)[0]) / s for (a, b), s in zip(endpoints, exposure)]
    drift = [abs(state(b)[1] - state(a)[1]) for a, b in endpoints]
    varied = [[state(t + step/1440)[1] for step in range(-60, 61, 5)] for t in times]
    return dict(
        series=row["series"], radius_ratio=row["radius_ratio"], e=e,
        omega_deg=row["omega_deg"], h=e*sin(omega),
        v2_minus_v1_2021_kms=v[0], v2_minus_v1_2023_kms=v[1],
        change_kms=v[1] - v[0], integrated_change_kms=integrated[1] - integrated[0],
        span_2021_kms=drift[0], span_2023_kms=drift[1],
        early_late_min_kms=min(varied[1]) - max(varied[0]),
        early_late_max_kms=max(varied[1]) - min(varied[0]),
    )


def timing_only(times):
    # At fixed gap the edge-on family has k / sqrt(1 - h^2) constant.
    x = brentq(lambda z: (acos(z) - z * sqrt(1-z*z))/pi - GAP/PERIOD, 0, 1)

    def trial(h):
        k = x * sqrt(1 - h*h)
        e, omega = hypot(k, h), atan2(h, k)
        state, gap = geometry(e, omega)
        if abs(gap - GAP) > 1e-9:
            raise ValueError("Edge-on trial fails the conjunction timing constraint")
        v = [state(t)[1] for t in times]
        return dict(h=h, k=k, e=e, omega_deg=degrees(omega), gap_days=gap,
                    v2_minus_v1_2021_kms=v[0], v2_minus_v1_2023_kms=v[1],
                    change_kms=v[1]-v[0], short_duration_ratio_deep_over_shallow=(1-h)/(1+h))

    h = brentq(lambda value: trial(value)["change_kms"], -.65, -.50)
    return [trial(-.65), trial(h), trial(-.50), trial(0.0)]


def line_weights(models):
    rows = []
    for name, total, q, f, ell in [
        ("Small mass illustration", 1.001, .001, 1, 0),
        ("Single visible component 1", 1.10, .10, 1, 0),
        ("Single visible component 1", 1.25, .25, 1, 0),
        ("Single visible component 1", 1.50, .50, 1, 0),
        ("Single visible component 2", 1.50, .50, 1, 1),
        ("Unequal weights", 1.50, .50, 1, .10),
        ("Equal twins", 2.0, 1, 1, .50),
        ("Faint pair behind stationary lines", 1.60, .90, .02, .45),
        ("One weak moving line behind stationary lines", 1.50, .50, .01, 0),
        ("Unrelated stationary spectrum", 1.0, 1, 0, .5),
    ]:
        scale = total**(1/3)
        coefficient = f * (ell - q / (1+q))
        diff = [coefficient * scale * m["change_kms"] for m in models]
        first = [scale*abs(m["v2_minus_v1_2021_kms"]) for m in models]
        second = [scale*abs(m["v2_minus_v1_2023_kms"]) for m in models]
        rows.append(dict(
            scenario=name, total_mass_solar=total, M2_over_M1=q, line_fraction_pair=f,
            fraction_of_pair_lines_from_2=ell, coefficient=coefficient,
            centroid_change_min_kms=min(diff), centroid_change_max_kms=max(diff),
            pair_separation_2021_min_kms=min(first), pair_separation_2021_max_kms=max(first),
            pair_separation_2023_min_kms=min(second), pair_separation_2023_max_kms=max(second),
        ))
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--spectra", type=Path, default=HERE.parent / "spectra")
    args = parser.parse_args()
    observations = read(HERE / "timing-input.csv")
    visits = [visit(row) for row in observations]
    times = [row["btjd"] for row in visits]
    if len(times) != 2 or times[1] <= times[0]:
        raise ValueError("Expected two chronological visits")
    duration = [float(row["exptime_s"]) for row in observations]
    shapes = read(args.spectra / "shape.csv")
    if len(shapes) != 24 or not all(r["success"] == "True" for r in shapes):
        raise ValueError("Expected the 24 successful shape fits")
    models = [model(row, times, duration) for row in shapes]
    tests = timing_only(times)
    write("visit-times.csv", visits)
    write("model-phases.csv", models)
    write("timing-only.csv", tests)
    write("line-weights.csv", line_weights(models))
    print("BJD TDB minus 2457000", *times)
    print("Timing-only counterexample", tests[1])


if __name__ == "__main__":
    main()
