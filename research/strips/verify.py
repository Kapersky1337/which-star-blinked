"""Check the planned rankings and the important exception."""

from csv import DictReader
from math import isclose

with open("measurements.csv") as f:
    data = list(DictReader(f))
for mode, field, count, expected, ranks in [
    ("ipd", "CDE", 68, [0.114012, 0.147357, 0.051263], [2, 1, 3]),
    ("ipd", "PQ", 51, [0.127996, 0.158949, 0.053378], [2, 1, 3]),
    ("edge", "CDE", 68, [0.11537, 0.15100, 0.04076], [2, 1, 5]),
    ("fourier", "CDE", 68, [0.11309, 0.14881, 0.05642], [2, 1, 3]),
    ("g", "CDE", 84, [0.11049, 0.15534, 0.06019], [2, 1, 3]),
]:
    rows = [r for r in data if r["estimator"] == mode and r["field"] == field]
    assert len(rows) == len(set(r["transit"] for r in rows)) == count
    events = [r for r in rows if r["test"] == "1"]
    assert [r["transit"] for r in events] == [
        "37602977353233257",
        "91104105295790861",
        "91108197548619110",
    ]
    assert [int(r["rank"]) for r in events] == ranks
    assert all(
        isclose(float(r["loss"]), v, abs_tol=0.00001) for r, v in zip(events, expected)
    )
    if mode == "ipd" and field == "CDE":
        assert all(r["ref"] == "E" and float(r["max_seconds"]) < 0.45 for r in events)
        assert sum(int(r["pairs"]) for r in events) == 22
    print("OK", mode, field, count)

from measure import read_images, collect, analysis, TEST

direct = collect(read_images(), "CDE", "ipd")
assert sum(r[1] == "D" and r[0] not in TEST for r in direct) == 7
without_edge = [r for r in direct if (r[0], r[1]) != ("120049936495591674", "E")]
check = analysis(without_edge, "omit edge", "CDE")
assert [int(r["rank"]) for r in check if r["test"]] == [2, 1, 3]
