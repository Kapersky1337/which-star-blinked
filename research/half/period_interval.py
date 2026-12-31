"""Bound the continuous period difference using all cycle-144 reductions together."""

import argparse
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

from historical import CYCLES, EPOCH, HERE, PERIOD, save, table


def observations(history, timing):
    # Validate the recovery, then use the recovered times rather than the reference.
    rows = table(history)
    reference = table(timing / "individual.csv")
    keys = [(s, k) for s in CYCLES for k in EPOCH if (s, k) != (87, "deep")]
    for dataset in (rows, reference):
        if [(int(r["sector"]), r["label"]) for r in dataset] != keys:
            raise ValueError("Unexpected historical event inventory")
    groups = {k: [] for k in EPOCH}
    errors = []
    for row, ref in zip(rows, reference, strict=True):
        kind = row["label"]
        n = CYCLES[int(row["sector"])]
        delta = F(row["shift_min"]) * 60
        centre = F(row["center"])
        expected = F(str(EPOCH[kind])) + n * F(str(PERIOD))
        if abs((centre - expected) * 86400 - delta) > F("0.00001"):
            raise ValueError("Shift and absolute BTJD disagree")
        errors.extend([abs(centre - F(ref["center"])) * 86400,
                       abs(delta - F(ref["shift_min"]) * 60)])
        groups[kind].append((n, delta))
    print(f"Largest historical discrepancy {float(max(errors)):.6f} s")
    if max(errors) > 1:
        raise ValueError("Recovered centre differs by more than one second")

    tests = {k: set() for k in EPOCH}
    for row in table(timing / "newcenters.csv"):
        kind, name = row["event"], row["test"]
        if name in tests[kind]:
            raise ValueError("Duplicate December reduction")
        tests[kind].add(name)
        groups[kind].append((144, F(row["offset_min"]) * 60))
    if len(tests["deep"]) != 48 or tests["deep"] != tests["shallow"]:
        raise ValueError("Expected 48 paired December reductions")
    return groups


def slopes(points, limit):
    """All cycle slopes in seconds per cycle admitting an intercept."""
    by_cycle = {}
    for n, y in points:
        by_cycle.setdefault(n, []).append(y)
    if any(max(g) - min(g) > 2 * limit for g in by_cycle.values()):
        return None
    lower, upper = [], []
    for i, j in combinations(sorted(by_cycle), 2):
        a, b = by_cycle[i], by_cycle[j]
        lower.append((max(b) - min(a) - 2 * limit) / (j - i))
        upper.append((min(b) - max(a) + 2 * limit) / (j - i))
    lo, hi = max(lower), min(upper)
    return (lo, hi) if lo <= hi else None


def intercept(points, slope, limit):
    residuals = [y - slope * n for n, y in points]
    centre = (min(residuals) + max(residuals)) / 2
    if any(abs(r - centre) > limit for r in residuals):
        raise ArithmeticError("Endpoint fails at least one timing constraint")
    return centre


def independent_lp(groups, limit):
    # Independent check with all individual rows, separate epochs and a shared
    # base slope plus a free deep-minus-shallow difference. No gridding.
    design, observed = [], []
    for kind, points in groups.items():
        deep = int(kind == "deep")
        for n, y in points:
            design.append([1 - deep, deep, n, deep * n])
            observed.append(float(y))
    x = np.asarray(design, dtype=float)
    y = np.asarray(observed)
    results = []
    for sign in (1, -1):
        fit = linprog(
            [0, 0, 0, sign], np.vstack((x, -x)), np.r_[y, -y] + float(limit),
            bounds=(None, None),
        )
        if fit.status == 2:
            return None
        if not fit.success:
            raise ArithmeticError(fit.message)
        results.append(fit.x[-1])
    return results


def interval(groups, limit):
    shallow = slopes(groups["shallow"], limit)
    deep = slopes(groups["deep"], limit)
    check = independent_lp(groups, limit)
    if shallow is None or deep is None:
        if check is not None:
            raise ArithmeticError("Disagreement on infeasibility")
        return []
    ends = [(shallow[1], deep[0]), (shallow[0], deep[1])]
    differences = [d - s for s, d in ends]
    if check is None or any(abs(float(v) - c) > 1e-7 for v, c in zip(differences, check)):
        raise ArithmeticError("Period interval disagrees with independent LP")
    result = []
    for label, (s, d) in zip(("lower", "upper"), ends, strict=True):
        result.append(dict(
            allowance_min=float(limit / 60), endpoint=label,
            deep_minus_shallow_s=float(d - s),
            shallow_period_shift_s=float(s), deep_period_shift_s=float(d),
            shallow_epoch_shift_s=float(intercept(groups["shallow"], s, limit)),
            deep_epoch_shift_s=float(intercept(groups["deep"], d, limit)),
        ))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--timing-dir", type=Path, default=HERE.parent / "december/timing")
    parser.add_argument("--out", type=Path, default=HERE, help="Directory with historical.csv")
    args = parser.parse_args()
    groups = observations(args.out / "historical.csv", args.timing_dir)
    latest = [y for n, y in groups["deep"] if n == 144]
    floor = (max(latest) - min(latest)) / 2
    if interval(groups, floor - F("0.01")):
        raise ArithmeticError("A tolerance below the same-cycle floor cannot work")
    output = []
    for limit in (floor, F(420)):
        pair = interval(groups, limit)
        lo, hi = (r["deep_minus_shallow_s"] for r in pair)
        if not lo <= 0 <= hi:
            raise ArithmeticError("The shared clock should be feasible")
        if limit == 420 and (round(lo, 2), round(hi, 2)) != (-7.52, 10.53):
            raise ArithmeticError("Seven-minute interval differs from the report")
        print(f"At {float(limit/60):.6f} min, period difference {lo:+.6f} to {hi:+.6f} s")
        output.extend(pair)
    save(args.out / "period-interval.csv", output)


if __name__ == "__main__":
    main()
