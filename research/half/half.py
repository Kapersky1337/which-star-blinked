"""A counterprediction at P/2. Reuse the same field and an unchanged measurement rule."""

import csv
import json
import os
import sys
from pathlib import Path

import numpy as np

here = Path(__file__).resolve().parent
prfdir = here.parent / "december/prf"
if "TESS111" in os.environ:
    os.environ["TESS111"] = str(Path(os.environ["TESS111"]).resolve())
os.chdir(prfdir)
sys.path.insert(0, str(prfdir))
from evidence import hashes
from model import diff, events, fit_pair, registration, rr, t

if hashes() != json.loads(Path("fingerprint.json").read_text()):
    raise ValueError(
        "The archive arrays differ from the recorded December input. Check the release."
    )
P = 20.15665269
clock = events["deep"]
early = clock - P / 2


def write(name, rows):
    with (here / (name + ".csv")).open("w", newline="") as f:
        w = csv.DictWriter(f, rows[0].keys(), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def measure(c, hw=0.0847, r=3.0):
    z = diff(c, hw)
    if z is None:
        return None
    v, sky, n = z
    if min(n[:1] + n[2:]) < 55 or n[1] < 40:
        return None
    mask = rr <= r
    delta = registration(sky, mask)
    rates, _ = fit_pair(v, delta, mask)
    u = v - np.median(v[rr >= 4.5])
    return {
        "btjd": c,
        "pre": n[0],
        "inside": n[1],
        "after": n[2],
        "width": hw,
        "radius": r,
        "lostA": rates[0],
        "lostB": rates[1],
        "square": u[6:9, 5:8].sum(),
        "x": delta[0],
        "y": delta[1],
    }


def run():
    rows = []
    for label, c in [
        ("P/2 shallow", events["shallow"] - P / 2),
        ("P/2 deep", early),
        *events.items(),
    ]:
        for dx in range(-60, 61, 10):
            for width in [0.055, 0.0847]:
                for r in [2.5, 3.0, 3.5]:
                    v = measure(c + dx / 1440, width, r)
                    if v is not None:
                        rows.append(dict(event=label, shift_min=dx, **v))
    write("stress", rows)
    print("stress", len(rows))
    for key in ["P/2 shallow", "P/2 deep", "shallow", "deep"]:
        group = [v for v in rows if v["event"] == key]
        core = [
            v
            for v in group
            if v["shift_min"] == 0 and v["width"] == 0.0847 and v["radius"] == 3
        ]
        print(
            key,
            len(group),
            "central",
            [
                (
                    v["pre"],
                    v["inside"],
                    v["after"],
                    float(v["lostA"]),
                    float(v["lostB"]),
                    float(v["square"]),
                )
                for v in core
            ],
        )
        if group:
            print(
                "range",
                np.round(np.percentile([v["lostA"] for v in group], [0, 100]), 3),
            )
    controls = []
    for c in np.arange(4371.25, t.max() - 0.36, 0.125):
        if min(abs(c - cc) for cc in [*events.values(), early]) <= 0.72:
            continue
        v = measure(c)
        if v is not None:
            controls.append(v)
    write("controls", controls)
    print(
        "overlapping control windows",
        len(controls),
        np.percentile([c["lostA"] for c in controls], [0, 50, 100]),
    )


if __name__ == "__main__":
    run()
