"""Check the effect of removing one anomalous December 14 exposure from all fits."""

import csv

import numpy as np

from half import here, write
from model import diff, fit_pair, good, registration, rr, t


def run():
    remove = good & (abs(t - 4388.8720772665) < 1e-7)
    assert remove.sum() == 1
    with (here / "stress.csv").open(newline="") as f:
        rows = list(csv.DictReader(f))
    changed = []
    for s in rows:
        data, sky, counts = diff(float(s["btjd"]), float(s["width"]), good & ~remove)
        before = [int(s[k]) for k in ("pre", "inside", "after")]
        assert min(counts[0], counts[2]) >= 55 and counts[1] >= 40
        mask = rr <= float(s["radius"])
        rates, _ = fit_pair(data, registration(sky, mask), mask)
        delta = rates[0] - float(s["lostA"])
        if before == counts:
            assert abs(delta) < 1e-7
        else:
            assert s["event"] == "deep"
            assert np.array_equal(np.subtract(before, counts), [1, 0, 0])
            changed.append(dict(shift_min=s["shift_min"], width=s["width"],
                                radius=s["radius"], original=s["lostA"],
                                omitted=rates[0], change=delta))
    assert {int(v["shift_min"]) for v in changed} == {30, 40, 50, 60}
    write("excursion", changed)
    print(len(rows), "fits,", len(changed), "affected, largest absolute change",
          max(abs(v["change"]) for v in changed))


if __name__ == "__main__":
    run()
