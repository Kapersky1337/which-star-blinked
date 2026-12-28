"""Recover the additive residual that would imitate a 10 percent loss using the two references."""

import csv
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
with (HERE / "stars.csv").open() as f:
    stars = {r["label"]: r for r in csv.DictReader(f)}


def test(band):
    flux = {
        k: 10 ** (-0.4 * (float(stars[k][band]) - float(stars["A"][band])))
        for k in "ACDE"
    }
    # (1+s)^2 C D = 0.9^2 (C+s)(D+s)
    c, d = flux["C"], flux["D"]
    a = c * d - 0.81
    b = 2 * c * d - 0.81 * (c + d)
    offset = (-b - math.sqrt(b * b - 4 * a * 0.19 * c * d)) / (2 * a)
    assert 0 < offset < 1
    delta = {k: -2.5 * math.log10(1 + offset / v) for k, v in flux.items()}
    contrast = delta["A"] - 0.5 * (delta["C"] + delta["D"])
    assert abs(contrast + 2.5 * math.log10(0.90)) < 1e-10
    return [
        band,
        offset,
        contrast,
        *[delta[x] - delta[y] for x, y in ("AC", "AD", "CD", "AE", "CE", "DE")],
    ]


if __name__ == "__main__":
    with (HERE / "examples.csv").open("w", newline="") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(
            ["band", "sky_over_A", "ACD_mag", "AC", "AD", "CD", "AE", "CE", "DE"]
        )
        for band in "IVR":
            row = test(band)
            print(row)
            out.writerow(row)
