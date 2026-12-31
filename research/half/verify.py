"""Independent verification by finite enumeration of intersections of affine constraints."""

import csv
from itertools import combinations
from pathlib import Path

here = Path(__file__).resolve().parent
source = here.parent / "december/timing"


def table(path):
    with path.open() as f:
        return list(csv.DictReader(f))


a = table(source / "individual.csv")
b = table(source / "projects.csv")
assert len(a) == 5 and len(b) == 48


def obs(tests):
    by = {"shallow": [], "deep": []}
    for r in a:
        by[r["label"]].append(
            ({6: 0, 33: 36, 87: 109}[int(r["sector"])], float(r["shift_min"]) * 60)
        )
    for k, g in by.items():
        values = [float(r[k + "_min"]) * 60 for r in tests]
        g.extend((144, m) for m in {min(values), max(values)})
    return by


def exact(data, ds):
    # If the slab half-width is W then |(r2-r1)-slope*(n2-n1)| <= 2W.
    # The common slope is free. Min W occurs at a crossing of constraint lines.
    cuts = []
    for k, entries in data.items():
        for (i, x), (j, y) in combinations(entries, 2):
            dx = j - i
            dy = (y - x) - (ds if k == "deep" else 0) * dx
            cuts.extend([(dy, -dx), (-dy, dx)])
    slopes = {(c - a) / (b - d) for (a, b), (c, d) in combinations(cuts, 2) if b != d}
    return min(max(a + m * b for a, b in cuts) for m in slopes) / 2


D = obs(b)
mismatch = 0
for r in table(here / "profile.csv"):
    delta = float(r["delta_s"])
    err = exact(D, delta)
    assert abs(err - float(r["allowance_min"]) * 60) < 0.00005
    for k in D:
        t0 = float(r[k + "_epoch_btjd"])
        pr = float(r[k + "_period_days"])
        for n, t in D[k]:
            ref = {"shallow": 1483.80941343, "deep": 1486.45488281}[k] + 20.15665269 * n
            dif = abs((t0 + pr * n - ref) * 86400 - t)
            mismatch = max(mismatch, dif - err)
            assert dif <= err + 0.00005
assert (
    abs(
        exact({"shallow": [(0, 0), (1, 4), (2, 2)], "deep": [(0, 9), (2, 15)]}, 2) - 1.5
    )
    < 1.0e-10
)
assert exact({"shallow": [(0, 9), (1, 9)], "deep": [(0, 0), (1, 1)]}, 1) == 0
for r in table(here / "thresholds.csv"):
    (q,) = [v for v in b if v["test"] == r["test"]]
    d = obs([q])
    assert abs(exact(d, 0) - float(r["shared_min_s"])) < 0.00005
    assert (
        abs(max(exact({k: g}, 0) for k, g in d.items()) - float(r["separate_min_s"]))
        < 0.00005
    )
print(
    "PASS 201 profile fits including equal and +10 seconds, 48 single and 48 split thresholds, two exact examples. Maximum verification excess in seconds",
    mismatch,
)
D["shallow"] = [r for r in D["shallow"] if r[0] != 0]
for r in table(here / "omitted.csv"):
    assert abs(exact(D, float(r["delta_s"])) - 60 * float(r["allowance_min"])) < 0.00005
print("PASS 201 omission checks")
