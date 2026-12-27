"""Regression checks and independent comparison with the recorded color contrasts."""

import csv
from hashlib import sha256
from math import isclose
from pathlib import Path
from statistics import median


def read(name):
    return list(csv.DictReader(Path(name).read_text().splitlines()))


def close(x, y):
    assert isclose(float(x), y, abs_tol=0.000001), (x, y)


assert (
    sha256(Path("plan.md").read_bytes()).hexdigest()
    == Path("plan.sha256").read_text().split()[0]
)
events = ["37602977353233257", "91104105295790861", "91108197548619110"]
assert [
    (r["transit"], r["band"])
    for r in read("flags.csv")
    if r["test"] == "1" and r["neighbor_B"] == "1"
] == [(events[0], "rp"), (events[1], "bp")]
for name, expected in [
    ("paired.csv", [-0.0677735, -0.062944, -0.0171985]),
    ("screened.csv", [-0.00615]),
]:
    records = read(name)
    test = [r for r in records if r["test"] == "1"]
    assert [r["transit"] for r in test] == events[-len(expected) :]
    for r, v in zip(test, expected):
        close(r["color"], v)
        if name == "paired.csv":
            matched = [
                o
                for o in read("matches.csv")
                if o["target_visit"] == r["transit"] and o["key"] != r["transit"]
            ]
            assert len(matched) == int(r["controls"])
            cor = [
                float(r[b + "_mag"]) - median(float(o[b]) for o in matched)
                for b in ["bp", "rp"]
            ]
            close(cor[0] - cor[1], v)
            assert float(r["loo_max"]) < 0
    if name == "screened.csv":
        ordinary = [
            float(r["color"]) for r in records if r["baseline"] == "1" and r["color"]
        ]
        assert (
            len(ordinary) == 28
            and sum(v <= float(test[0]["color"]) for v in ordinary) == 7
        )
        close(median(abs(v - median(ordinary)) for v in ordinary) * 1.4826, 0.02218)
print(
    "All three contrasts, paired fields, crowding identities and screened comparison counts verified."
)
