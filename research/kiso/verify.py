"""Verify the observations and selected changes with roundoff tolerance."""

import csv
import hashlib
import json
from math import isclose
from pathlib import Path


def rows(name):
    return list(csv.DictReader(Path(name).read_text().splitlines()))


for line in Path("plan.sha256").read_text().splitlines():
    h, f = line.split()
    assert hashlib.sha256(Path(f).read_bytes()).hexdigest() == h
manifest = rows("sources.csv")
assert len(manifest) == 26
s = {int(r["exp"]) for r in manifest}
t = {int(r["exp"]) for r in rows("flux.csv") if r["name"] == "A"}
assert s - t == {214882, 215260}
assert t - {int(r["exp"]) for r in rows("epochs_used.csv")} == {197914, 218953, 429602}
for row in rows("changes.csv"):
    if row["radius"] == "4":
        i = int(row["group"]) - 1
        for k, expect in [
            ("CD", [33.14, -43.13, -13.75]),
            ("wide", [20.95, -43.58, -13.17]),
        ]:
            assert isclose(float(row[k]), expect[i], abs_tol=0.006)
switches = rows("switches.csv")
assert len(switches) == 2 * (52 + 1326) + (53 + 1378)
for size, n, count in [(1, 53, 29), (2, 1378, 904)]:
    test = [r for r in switches if r["night"] == "3" and int(r["count"]) == size]
    assert len(test) == n and all(float(r["change_pct"]) < 0 for r in test)
    assert sum(int(r["descending"]) for r in test) == count
late = next(
    r
    for r in rows("matched_night.csv")
    if r["reference"] == "wide" and r["radius"] == "4"
)
assert isclose(float(late["relative_pct"]), -8.26823, abs_tol=0.0001)
runs = json.loads(Path("explore.json").read_text())
assert [len(n["utc"]) for n in runs] == [5, 2, 5]
assert [len(n["stars"]) for n in runs] == [52, 52, 53]
print(
    "Verified exposure counts, exclusions, both comparison methods, reference choices and matched night."
)
