"""Find one pair of constant clocks that fits every reduction, including the most discordant ones."""

import numpy as np
from scipy.optimize import linprog

from clocks import offsets, old, p, pairs, write

observations = [(kind, n, t) for kind, group in old.items() for n, t in group] + [
    (kind, 144, pair[kind]) for pair in pairs.values() for kind in offsets
]


def solve(difference, obs=observations):
    # A common baseline slope plus a fixed difference. Define deep period minus shallow period.
    A = np.array([[k == "shallow", k == "deep", n - 72] for k, n, t in obs], float)
    Y = np.array([t - (n - 72) * difference * (k == "deep") for k, n, t in obs])
    out = linprog(
        [0, 0, 0, 1],
        np.column_stack((np.vstack([A, -A]), -np.ones(len(A) * 2))),
        np.r_[Y, -Y],
        bounds=(None, None),
    )
    assert out.success
    a, b, m, margin = out.x
    assert abs(np.max(abs(Y - A @ out.x[:3])) - margin) < 1.0e-6
    r = {"delta_s": difference, "allowance_min": margin / 60}
    for k, zero, slope in [("shallow", a, m), ("deep", b, m + difference)]:
        r[k + "_period_days"] = p + slope / 86400
        r[k + "_epoch_btjd"] = offsets[k] + (zero - 72 * slope) / 86400
        for label, n in [("cycle145", 145), ("cycle163", 163), ("cycle181", 181)]:
            r[k + "_" + label + "_shift_min"] = (zero + (n - 72) * slope) / 60
    return r


if __name__ == "__main__":
    rows = [solve(i) for i in [-20, -10, -5, 0, 5, 10, 20]]
    write("witnesses.csv", rows)
    for row in rows:
        print(row["delta_s"], round(row["allowance_min"], 5))
    write("profile.csv", [solve(i * 0.25) for i in range(-100, 101)])
    omit = [r for r in observations if not (r[0] == "shallow" and r[1] == 0)]
    write("omitted.csv", [solve(i * 0.25, omit) for i in range(-100, 101)])
