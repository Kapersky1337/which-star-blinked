"""Independent square aperture, cadence audit, and test with an artificial dimming."""

import csv
import os
from collections import Counter

import numpy as np
from astropy.io import fits
from astropy.time import Time

from half import early, here, measure
from model import A, B, diff, events, fit_pair, prf, registration, rr

with fits.open(os.environ.get("TESS111", "inputs/astrocut.fits")) as f:
    print("unit", f[1].columns["FLUX"].unit)
    T = f[1].data["TIME"]
    Y = f[1].data["FLUX"]
    Q = f[1].data["QUALITY"]


def direct(when):
    x = T - when
    ok = (Q == 0) & np.isfinite(Y).all((1, 2))
    ix = (np.abs(x) <= 0.0847) & ok
    side = ok & (np.abs(x) <= 0.36) & (np.abs(x) >= 0.16)
    b0, b1 = np.polynomial.polynomial.polyfit(
        x[side], Y[side].astype(float).reshape(-1, 169), 1
    )
    v = (b0 + x[ix].mean() * b1 - Y[ix].astype(float).mean(0).ravel()).reshape(13, 13)
    vv = np.sum(v[6:9, 5:8]) - 9 * np.median(v[rr >= 4.5])
    assert abs(vv - measure(when)["square"]) < 0.00001
    print(
        round(when, 6),
        len(x[ix]),
        "inside. Largest interior gap in minutes",
        round(np.diff(T[ix]).max() * 1440, 1),
        "midpoint coverage in minutes",
        round(min(abs(x[ix])) * 1440, 1),
        "3x3",
        round(vv, 2),
    )


for c in [early, *events.values()]:
    direct(c)
print("half-window times", Time(early + 2457000, format="jd", scale="tdb").iso)
# Inject a constant deficit confined to the trial interval, in precisely the same detector window.
pix, ref, _ = diff(early)
delta = registration(ref)
orig, _ = fit_pair(pix, delta)
for location in [A, B]:
    changed = pix + 45.75 * prf(location + delta)
    rates, _ = fit_pair(changed, delta)
    assert np.allclose(
        rates - orig, [45.75, 0] if location is A else [0, 45.75], atol=1.0e-6
    )
    print("ideal same model injection recovered", rates - orig)
# All retained starts, including allowed and short windows
with (here / "stress.csv").open() as f:
    rows = list(csv.DictReader(f))
for typ in ["deep", "shallow", "P/2 deep"]:
    subset = [r for r in rows if r["event"] == typ]
    print(typ, Counter(r["width"] for r in subset))
    for width in ["0.0847", "0.055"]:
        z = [int(r["shift_min"]) for r in subset if r["width"] == width]
        if z:
            print(width, min(z), max(z))
assert len(rows) == 171
for r in rows:
    v = float(r["lostA"])
    if r["event"] == "P/2 deep":
        assert -1.6 < v < 0
    if r["event"] == "deep":
        assert v > 37.9
    if r["event"] == "shallow":
        assert 17.8 < v < 30
assert not any(r["event"] == "P/2 shallow" for r in rows)
print("All eligible variations passed.")
