"""Sensitivity of the inferred period difference, conditional on the cycle assignment."""

import csv
import itertools
from pathlib import Path

source = Path(__file__).resolve().parents[1]
dest = Path(__file__).resolve().parent
p = 20.15665269
offsets = {"shallow": 1483.80941343, "deep": 1486.45488281}
epochs = {6: 0, 33: 36, 87: 109}


def load(name):
    with (source / name).open() as f:
        return list(csv.DictReader(f))


old = {label: [] for label in offsets}
for r in load("december/timing/individual.csv"):
    kind = r["label"]
    n = epochs[int(r["sector"])]
    t = float(r["center"])
    shift = (t - (offsets[kind] + p * n)) * 86400
    assert abs(shift - float(r["shift_min"]) * 60) < 0.005
    old[kind].append((n, shift))
pairs = {}
for r in load("december/timing/newcenters.csv"):
    data = pairs.setdefault(r["test"], {})
    assert r["event"] not in data
    data[r["event"]] = float(r["offset_min"]) * 60
assert len(pairs) == 48 and all(d.keys() == offsets.keys() for d in pairs.values())


def dataset(pair):
    return {k: [*v, (144, pair[k])] for k, v in old.items()}


def strips(groups, err):
    # A separate, freely fitted intercept for each group. Slopes in seconds per cycle.
    return [
        ((y2 - y1 - 2 * err) / (n2 - n1), (y2 - y1 + 2 * err) / (n2 - n1))
        for g in groups
        for (n1, y1), (n2, y2) in itertools.combinations(sorted(g), 2)
    ]


def interval(groups, err):
    a = strips(groups, err)
    return max(lo for lo, _ in a), min(hi for _, hi in a)


def minimum(groups):
    # min-max residual. Feasible iff the largest lower slope is <= the smallest upper slope.
    hi = 3600.0
    lo = 0.0
    for _ in range(54):
        t = (lo + hi) * 0.5
        low, high = interval(groups, t)
        if low <= high:
            hi = t
        else:
            lo = t
    return hi


def witness(group, slope, limit):
    u = [y - slope * n for n, y in group]
    a = 0.5 * (max(u) + min(u))
    assert all(abs(y - a - slope * n) <= limit + 1e-7 for n, y in group)
    return a


def measure(test, groups, minutes):
    limit = 60 * minutes
    (a, b), (c, d) = [interval([v], limit) for v in groups.values()]
    ok = min(b, d) >= max(a, c)
    two = b >= a and d >= c
    fields = {
        "test": test,
        "allowance_min": minutes,
        "shared": int(ok),
        "two": int(two),
    }
    if two:
        fields.update(low_deep_minus_shallow_s=c - b, high_deep_minus_shallow_s=d - a)
        for k, t in [("shallow", b), ("deep", c), ("deep", d), ("shallow", a)]:
            witness(groups[k], t, limit)
    if ok:
        fields.update(common_low_s=max(a, c), common_high_s=min(b, d))
        for slope in (max(a, c), min(b, d)):
            for g in groups.values():
                witness(g, slope, limit)
    return fields


def write(name, rows):
    with (dest / name).open("w", newline="") as f:
        fields = list(dict.fromkeys(k for r in rows for k in r))
        w = csv.DictWriter(f, fields, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def run():
    thresholds = []
    ledger = []
    summary = []
    for test, pair in pairs.items():
        groups = dataset(pair)
        thresholds.append(
            {
                "test": test,
                "shared_min_s": minimum(groups.values()),
                "separate_min_s": max(minimum([g]) for g in groups.values()),
            }
        )
    write("thresholds.csv", thresholds)
    for mins in [1.0, 2.0, 3.0, 5.0, 7.2, 14.4, 28.8, 72.0]:
        rows = [measure(test, dataset(pair), mins) for test, pair in pairs.items()]
        ledger += rows
        good = [r for r in rows if r["two"]]
        single = [r for r in good if r["shared"]]
        summary.append({"minutes": mins, "two": len(good), "shared": len(single)})
        if good:
            summary[-1].update(
                low_s=min(r["low_deep_minus_shallow_s"] for r in good),
                high_s=max(r["high_deep_minus_shallow_s"] for r in good),
            )
        if single:
            summary[-1].update(
                shared_low_s=min(r["common_low_s"] for r in single),
                shared_high_s=max(r["common_high_s"] for r in single),
            )
    write("alternatives.csv", ledger)
    write("sensitivity.csv", summary)
    result = {
        k: [min(r[k] for r in thresholds), max(r[k] for r in thresholds)]
        for k in ["shared_min_s", "separate_min_s"]
    }
    print(result)
    print(
        "free timing offsets seconds at 144",
        [
            (k, min(r[k] for r in pairs.values()), max(r[k] for r in pairs.values()))
            for k in offsets
        ],
    )


if __name__ == "__main__":
    run()
