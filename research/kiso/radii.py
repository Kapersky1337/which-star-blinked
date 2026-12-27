"""Switch the reference on the same stacks. These choices reuse observations."""

import csv
from itertools import combinations, pairwise
from math import sqrt
from pathlib import Path
from statistics import median


def read(root, name):
    with (root / name).open(newline="") as f:
        return list(csv.DictReader(f))


def run(root):
    references = read(root, "field_changes.csv")
    stars = read(root, "widefield.csv")
    visits = read(root, "epochs_used.csv")
    target = read(root, "flux.csv")
    rows = []
    for radius in (3, 4, 5):
        f = "flux" + str(radius)
        counts = {(r["sid"], r["exp"]): float(r[f]) for r in stars}
        a = {r["exp"]: float(r[f]) for r in target if r["name"] == "A"}
        for group in (1, 2, 3):

            def use(r, radius=radius, group=group):
                return int(r["group"]) == group and int(r["radius"]) == radius

            ids = sorted({r["sid"] for r in references if use(r)})
            times = sorted(
                (r["utc"], r["exp"]) for r in visits if use(r) and r["role"] == "test"
            )
            if len(times) != (5, 2, 5)[group - 1] or not ids:
                raise ValueError("Check the source tables before comparing")
            for n in (1, 2):
                rates = []
                descend = 0
                for chosen in combinations(ids, n):
                    curve = []
                    for _, exp in times:
                        z = counts[chosen[0], exp]
                        ref = z if n == 1 else sqrt(z * counts[chosen[1], exp])
                        curve.append(a[exp] / ref)
                    m = min(2, len(curve) // 2)
                    rates.append(100 * (median(curve[-m:]) / median(curve[:m]) - 1))
                    descend += int(all(y < x for x, y in pairwise(curve)))
                rows.append(
                    {
                        "group": group,
                        "radius": radius,
                        "reference_stars": n,
                        "choices": len(rates),
                        "brighter": sum(t > 0 for t in rates),
                        "fainter": sum(t < 0 for t in rates),
                        "descending": descend,
                        "min_pct": min(rates),
                        "max_pct": max(rates),
                    }
                )
    return rows


if __name__ == "__main__":
    import sys

    rows = run(Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).parent)
    w = csv.DictWriter(sys.stdout, fieldnames=rows[0], lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
