"""Direct sum test for three preselected Gaia G visits."""

import csv
import hashlib
import os
from pathlib import Path
from statistics import median
from collections import defaultdict
import numpy as np
import sys

SHAPE = Path(__file__).resolve().parent.parent / "shape"
sys.path.insert(0, str(SHAPE))
import windows

TEST = windows.TEST


def read_images():
    refs = list(csv.DictReader((SHAPE / "sources.csv").open()))
    for row in refs:
        image = SHAPE / "inputs" / (row["key"] + ".csv")
        assert hashlib.sha256(image.read_bytes()).hexdigest() == row["sha256"]
    here = os.getcwd()
    try:
        os.chdir(SHAPE)
        return {k: windows.parse(k) for k in "ACDEPQ"}
    finally:
        os.chdir(here)


def sum_signals(record, mode):
    y, step, theta, bg = record
    if mode == "edge":
        return y.sum() - 18 * float(np.mean(y[[0, 1, -2, -1]]))
    if mode == "fourier":
        return abs(np.fft.rfft(y)[1])
    if mode == "ipd":
        return y.sum() - 18 * 12 * 0.0009828 * 4494 * bg
    raise ValueError(mode)


def collect(data, refs, mode):
    observations = []
    for a in data["A"]:
        for k in refs:
            for b in data[k]:
                if not windows.match(a, b):
                    continue
                ratios = []
                for j in sorted(a["profile"].keys() & b["profile"].keys()):
                    left = sum_signals(a["profile"][j], mode)
                    right = sum_signals(b["profile"][j], mode)
                    if left > 0 and right > 0 and np.isfinite(left + right):
                        ratios.append(left / right)
                if len(ratios) >= 4:
                    observations.append(
                        (
                            a["tid"],
                            k,
                            median(ratios),
                            len(ratios),
                            b["time"] - a["time"],
                        )
                    )
    return observations


def catalogue(refs, band="g"):
    def read(key):
        return [
            (
                line["transit_id"],
                float(line[band + "_obs_time"]),
                float(line[band + "_flux"]),
            )
            for line in windows.rows("inputs/" + key + ".csv")
            if line[band + "_flux"]
            and line[band + "_obs_time"]
            and float(line[band + "_flux"]) > 0
        ]

    reference = {k: read(k) for k in refs}
    return [
        (tid, k, v / w, 1, (t - u) * 86400)
        for tid, t, v in read("A")
        for k in refs
        for _, u, w in reference[k]
        if abs(t - u) * 86400 < 3
    ]


def analysis(series, mode, refs):
    reflevels = {}
    out = defaultdict(list)
    for k in refs:
        base = [ratio for tid, b, ratio, n, dt in series if b == k and tid not in TEST]
        if len(base) >= 10:
            reflevels[k] = median(base)
    for tid, b, ratio, n, dt in series:
        if b in reflevels:
            out[tid].append((b, 1.0 - ratio / reflevels[b], n, abs(dt)))
    result = []
    for tid, values in sorted(out.items(), key=lambda kv: int(kv[0])):
        assert len({k for k, _, _, _ in values}) == len(values)
        result.append(
            dict(
                estimator=mode,
                field=refs,
                transit=tid,
                test=int(tid in TEST),
                ref="".join(v[0] for v in values),
                pairs=sum(v[2] for v in values),
                max_seconds=round(max(v[3] for v in values), 4),
                loss=median(v[1] for v in values),
            )
        )
    others = [r["loss"] for r in result if not r["test"]]
    for r in result:
        r["rank"] = 1 + sum(row["loss"] > r["loss"] for row in result)
    print(
        mode,
        refs,
        len(others),
        "baseline RMS %.4f, max |Δ| %.4f"
        % (np.sqrt(np.mean(np.square(others))), max(map(abs, others))),
        [
            (r["ref"], r["pairs"], round(float(r["loss"]), 4), int(r["rank"]))
            for r in result
            if r["test"]
        ],
    )
    return result


if __name__ == "__main__":
    for row in windows.rows("sources.csv"):
        if (
            hashlib.sha256((Path("inputs") / row["file"]).read_bytes()).hexdigest()
            != row["sha256"]
        ):
            raise ValueError("Photometry file changed")
    data = read_images()
    output = []
    for mode in ("ipd", "edge", "fourier", "g", "bp", "rp"):
        for refs in ("CDE", "PQ"):
            series = (
                collect(data, refs, mode)
                if mode in ("ipd", "edge", "fourier")
                else catalogue(refs, mode)
            )
            output.extend(analysis(series, mode, refs))
    windows.save("measurements.csv", output)
