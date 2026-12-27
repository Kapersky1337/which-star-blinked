"""Replace the reference with every single comparison and every distinct pair."""

import csv
import itertools
import json
import math
from pathlib import Path
from statistics import median


def rows(path):
    return list(csv.DictReader(Path(path).read_text().splitlines()))


wide = rows("widefield.csv")
field = rows("field_changes.csv")
ph = rows("flux.csv")
epochs = rows("epochs_used.csv")
results = []
runs = json.loads(Path("data.json").read_text())
for night in runs:
    group = str(night["id"])
    exps = [e["exp"] for e in epochs if e["radius"] == "4" and e["group"] == group]
    n = len(night["utc"])
    assert list(map(int, exps[:n])) == night["exposures"]
    sources = [r["sid"] for r in field if r["radius"] == "4" and r["group"] == group]
    A = {row["exp"]: float(row["flux4"]) for row in ph if row["name"] == "A"}
    comp = {(r["exp"], r["sid"]): float(r["flux4"]) for r in wide}
    night["stars"] = sources
    night["single"] = [[A[e] / comp[e, s] for e in exps] for s in sources]
    for count in (1, 2):
        tests = []
        for use in itertools.combinations(range(len(sources)), count):
            z = [
                A[e] / math.prod(comp[e, sources[i]] for i in use) ** (1 / count)
                for e in exps
            ]
            y = [x / median(z[n:]) for x in z[:n]]
            d = 100 * (
                (y[-1] / y[0] if n == 2 else (y[-1] + y[-2]) / (y[0] + y[1])) - 1
            )
            tests.append(
                {
                    "night": group,
                    "count": count,
                    "first": use[0] + 1,
                    "second": use[1] + 1 if count == 2 else "",
                    "change_pct": round(d, 8),
                    "descending": int(all(a > b for a, b in itertools.pairwise(y))),
                }
            )
        results.extend(tests)
        print(
            group,
            count,
            len(tests),
            sum(q["change_pct"] < 0 for q in tests),
            sum(q["descending"] for q in tests),
            min(x["change_pct"] for x in tests),
            max(x["change_pct"] for x in tests),
        )
with open("switches.csv", "w") as f:
    w = csv.DictWriter(f, fieldnames=results[0], lineterminator="\n")
    w.writeheader()
    w.writerows(results)
Path("explore.json").write_text(
    json.dumps(runs, allow_nan=False, separators=(",", ":")) + "\n"
)
