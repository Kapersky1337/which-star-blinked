"""Check selection, input identity, time assignments and all aperture contrasts."""

import math
from pathlib import Path
from statistics import median

from measure import digest
from select_images import rows


def verify():
    series = rows("masked.csv")
    picked = {r["expid"]: r for r in series}
    all_sources = {r["expid"]: r for r in rows("queue.csv")}
    additional = {
        k for k, v in all_sources.items() if v["kind"] == "deep" and v["known"] == "0"
    }
    from_clock = {
        r["expid"]
        for r in rows("../clock/selected.csv")
        if r["nearest"] == "deep" and r["old"] == "0"
    }
    assert len(additional) == 8 and additional == from_clock
    assert {k for k in additional if all_sources[k]["infobits"] == "0"} == {
        r["expid"] for r in series if r["kind"] == "deep"
    }
    assert len(picked) == len(series) == 16
    assert len(rows("point.csv")) == 1072
    manifest = {r["expid"]: r for r in rows("../localize/sources.csv")}
    assert set(manifest) == set(picked)
    for k, e in picked.items():
        assert (
            e["sha256"]
            == manifest[k]["sha256"]
            == digest(Path("cutouts") / (k + ".fits"))
        )
        assert e["mask_sha256"] == digest(Path("masks") / (k + ".fits"))
        assert e["infobits"] == e["header_infobits"] == "0"
        assert all(e[s + "_flagged_6"] == "0" for s in "ACE")
        if e["filtercode"] == "zg":
            assert e["D_flagged_6"] == "0" and e["status"] == "primary"
            expected = (
                3 * float(e["counts_A"]) / sum(float(e["counts_" + s]) for s in "CDE")
            )
            assert abs(expected - float(e["Q"])) < 1e-10
    assert picked["218328350"]["issue"] == "D.off_chip"
    tests = {(r["expid"], r["series"], int(r["mask"])): r for r in rows("depths.csv")}
    clocks = {r["expid"]: r for r in rows("../clock/all.csv")}
    archive = rows("point.csv")
    for (k, s, mask), r in tests.items():
        if not mask:
            continue
        e = picked[k]
        refs = r["references"].split()
        x = all_sources[k]
        assert len(refs) == 4 and len(set(refs)) == 4
        candidates = [
            t
            for t in archive
            if t["filtercode"] == x["filtercode"]
            and t["field"] == x["field"]
            and t["infobits"] == "0"
            and abs(float(clocks[t["expid"]]["offset_minutes"])) > 648
        ]
        ids = (
            sorted(
                (t["expid"] for t in candidates if t["obsdate"] < x["obsdate"]), key=int
            )[-2:]
            + sorted(
                (t["expid"] for t in candidates if t["obsdate"] > x["obsdate"]), key=int
            )[:2]
        )
        assert sorted(refs) == sorted(ids)
        assert all(all_sources[j][f] == x[f] for j in refs for f in ["ccdid", "qid"])
        v = float(e[s])
        ref = median(float(picked[j][s]) for j in refs)
        loss = 100 * (
            1
            - (
                v / ref
                if s in ["Q", "small", "large"]
                else math.pow(10, (ref - v) / 2.5)
            )
        )
        assert abs(loss - float(r["loss"])) < 1e-8
        if s.startswith("A") or s in ("Q", "small", "large"):
            assert float(r["min_individual"]) > 22
        else:
            assert abs(loss) < 4
    actual = [
        round(float(tests[k, "Q", 1]["loss"]), 1)
        for k in ["323133980", "323142333", "333220396"]
    ]
    assert actual == [33.2, 30.6, 31.4]
    print(
        "Verified 8 selections, 16 images, their masks and the single-star and ensemble contrasts."
    )


if __name__ == "__main__":
    verify()
