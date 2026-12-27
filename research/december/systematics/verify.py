"""Check the deposited control summaries using only the Python standard library."""

import csv
import hashlib
import math
import sys
from pathlib import Path

base = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).parent


def read(name):
    with (base / name).open() as f:
        return list(csv.DictReader(f))


assert (
    hashlib.sha256(Path(__file__).with_name("plan.md").read_bytes()).hexdigest()
    == "c4b8a31069087fd915135f3bd827363d1d8f1ab70bbcc697642c3c85fea906bf"
)
rows = read("windows.csv")
maps = read("maps.csv")
flags = read("flags.csv")
assert sum(int(v["count"]) for v in flags) == 8228
assert len(maps) == 676
assert len(rows) == 1014
for label, n, losses, other, peaks in [
    ("zero", 370, [16.30541251, 32.03755950], [0, 0], 0),
    ("all", 640, [16.08248921, 32.37811279], [14, 6], 5),
]:
    tests = [r for r in rows if r["quality"] == label and r["kind"] == "comparison"]
    assert len(tests) == n and sum(int(r["first"]) for r in tests) == peaks
    for i, kind in enumerate(["shallow", "deep"]):
        r = next(r for r in rows if r["quality"] == label and r["kind"] == kind)
        loss = float(r["loss4"])
        assert abs(loss - losses[i]) < 0.001
        assert sum(float(v["loss4"]) >= loss for v in tests) == other[i]
        assert int(r["first"]) == 1
        values = {
            (int(v["x"]), int(v["y"])): float(v["loss"])
            for v in maps
            if v["kind"] == kind and v["quality"] == label
        }
        assert len(values) == 169 and max(values, key=values.get) == (6, 7)
        cells = [values[x, y] for x in (6, 7) for y in (6, 7)]
        assert min(cells) > 0 and math.isclose(loss, sum(cells), abs_tol=1e-6)
        assert math.isclose(
            loss,
            max(
                sum(values[x + i, y + j] for i in [0, 1] for j in [0, 1])
                for x in range(12)
                for y in range(12)
            ),
            abs_tol=1.0e-6,
        )
        print(label, kind, "positive loss in four pixels", loss)
checks = read("sensitivity.csv")
assert len(checks) == 52
assert all(
    min(float(r[k]) for k in ("p6_6", "p6_7", "p7_6", "p7_7")) > 0 for r in checks
)
print("All summary checks passed.")
