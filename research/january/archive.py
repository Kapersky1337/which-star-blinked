"""Recheck the archived red images and leave one control out at a time."""

import argparse
import csv
import json
import math
import statistics as st
from collections import defaultdict
from pathlib import Path

from photometry import HERE, LOG, reduce_frame


def loss(event, ref, key):
    return -100 * math.expm1(-(event[key] - st.median(r[key] for r in ref)) / LOG)


def audit(directory):
    groups = defaultdict(dict)
    with (HERE / "ztf_manifest.csv").open() as f:
        for row in csv.DictReader(f):
            path = directory / (row["expid"] + ".fits")
            m, s, _ = reduce_frame(path)
            assert m["sha256"] == row["sha256"], path
            assert m["filter"] == "ZTF_r"
            assert all(
                key in m
                for key in ("ACD", "AC", "AD", "AE", "CD", "ACD_large", "ACD_small")
            )
            if row["expid"] == row["event"]:
                assert "saturated_or_nonlinear" in s["B"]["flags"] and "BCD" not in m
            groups[row["event"]][row["expid"]] = m
    report = {}
    for key, rows in groups.items():
        event = rows.pop(key)
        controls = list(rows.values())
        assert len(controls) == 4
        deltas = {
            k: round(loss(event, controls, k), 3)
            for k in ("ACD", "AC", "AD", "AE", "CD", "ACD_large", "ACD_small")
        }
        null = [
            round(loss(row, [r for r in controls if r is not row], "ACD"), 3)
            for row in controls
        ]
        assert min(deltas[k] for k in ("ACD", "AC", "AD", "AE")) > 17
        assert abs(deltas["CD"]) < 6 and max(abs(v) for v in null) < 6
        report[key] = {"loss_percent": deltas, "control_loss_percent": null}
    assert len(report) == 3
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "archive", type=Path, help="Directory with the original 15 ZTF r cutouts"
    )
    print(json.dumps(audit(parser.parse_args().archive), indent=2))
