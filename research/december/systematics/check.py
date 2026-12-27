"""Rebuild Sector 111 control tables from the archived 13 by 13 cutout."""

import argparse
import csv
import io
import zipfile
from hashlib import sha256
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS

EPOCHS = np.array([4386.36740079, 4389.01287017])
DIGEST = "62bf1ec4403b98306e62cabfe7bc2aa2ef8fdaff68b3d17eef63573751cf1776"
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument(
    "cutout", type=Path, help="Local FITS file or the original TESSCut ZIP"
)
parser.add_argument("--out", type=Path, default=Path("recomputed"))
args = parser.parse_args()
if zipfile.is_zipfile(args.cutout):
    with zipfile.ZipFile(args.cutout) as z:
        names = [
            name for name in z.namelist() if name.endswith(".fits") and "s0111" in name
        ]
        if len(names) != 1:
            raise ValueError(
                f"Expected one Sector 111 FITS in archive, found {len(names)}"
            )
        data = z.read(names[0])
else:
    data = args.cutout.read_bytes()
actual = sha256(data).hexdigest()
print("Input FITS SHA-256", actual)
if actual != DIGEST:
    print(
        "Different FITS bytes. Archive updates or regenerated metadata may change results."
    )
with fits.open(io.BytesIO(data)) as hdus:
    if (
        hdus[0].header["SECTOR"] != 111
        or hdus[0].header["CAMERA"] != 1
        or hdus[0].header["CCD"] != 4
    ):
        raise ValueError("Wrong sector or detector")
    t = hdus[1].data["TIME"].astype(float)
    q = hdus[1].data["QUALITY"].astype(int)
    flux = hdus[1].data["FLUX"].astype(float)
    a, b = WCS(hdus[2].header).all_world2pix(
        [[92.03011652, 0.70344011], [92.03571669, 0.71042711]], 0
    )
if flux.shape[1:] != (13, 13) or not np.array_equal(np.rint([a, b]), [[6, 7], [5, 6]]):
    raise ValueError("Different field, shape or pixel alignment")
args.out.mkdir(exist_ok=True, parents=True)
finite = np.isfinite(t) & np.isfinite(flux).all((1, 2))
ok = finite & (q == 0)
training = ok & (abs(t[:, None] - EPOCHS).min(1) > 0.6)
level = np.median(flux[training], axis=0)
sky = level <= np.quantile(level, 0.25)
background = np.median((flux - level)[:, sky], axis=1)
corrected = flux - background[:, None, None]
Y, X = np.mgrid[:13, :13]
target = (X >= 6) & (X <= 7) & (Y >= 6) & (Y <= 7)
far = np.hypot(X[:-1, :-1] + 0.5 - a[0], Y[:-1, :-1] + 0.5 - a[1]) > 2.25


def write(name, rows):
    with (args.out / name).open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        for row in rows:
            w.writerow(
                {
                    k: round(float(v), 8) if isinstance(v, (np.floating, float)) else v
                    for k, v in row.items()
                }
            )


def measure(center, valid, images=corrected, width=0.07):
    delta = t - center
    left, mid, right = [
        np.flatnonzero(valid & use)
        for use in (
            (delta >= -0.42) & (delta < -0.18),
            abs(delta) <= width,
            (delta > 0.18) & (delta <= 0.42),
        )
    ]
    if min(map(len, [left, mid, right])) < 10:
        return None
    x, m, y = [np.median(t[v]) for v in (left, mid, right)]
    w = (m - x) / (y - x)

    def residual(dataset):
        return (
            (1 - w) * np.median(dataset[left], axis=0)
            + w * np.median(dataset[right], axis=0)
            - np.median(dataset[mid], axis=0)
        )

    loss = residual(images)
    pixels = loss[target]
    patches = loss[1:, 1:] + loss[1:, :-1] + loss[:-1, :-1] + loss[:-1, 1:]
    values = dict(
        center=center,
        before=len(left),
        during=len(mid),
        after=len(right),
        loss4=pixels.sum(),
        raw4=residual(flux)[target].sum(),
        A=loss[7, 6],
        B=loss[6, 5],
        sky_loss=residual(background),
        largest_far=patches[far].max(),
        first=int(patches.max() - pixels.sum() < 1e-5),
        **{f"p{x}_{y}": loss[y, x] for y in [6, 7] for x in [6, 7]},
    )
    return values, loss


grid = np.arange(t[0] + 0.42, t[-1] - 0.42, 0.025)
other = grid[np.min(abs(grid[:, None] - EPOCHS), axis=1) > 0.6]
rows = []
maps = []
for name, valid in [("zero", ok), ("all", finite)]:
    for i, c in enumerate([*EPOCHS, *other]):
        result = measure(c, valid)
        if result is None:
            continue
        out, v = result
        kind = ["shallow", "deep"][i] if i < 2 else "comparison"
        rows.append(dict(quality=name, kind=kind, **out))
        if i < 2:
            maps.extend(
                {"quality": name, "kind": kind, "x": x, "y": y, "loss": v[y, x]}
                for y in range(13)
                for x in range(13)
            )
    tests = [r for r in rows if r["quality"] == name and r["kind"] == "comparison"]
    events = [r for r in rows if r["quality"] == name and r["kind"] != "comparison"]
    print(
        name,
        "eligible controls",
        len(tests),
        "largest patch at A",
        sum(r["first"] for r in tests),
    )
    for metric in ["loss4", "raw4"]:
        v = np.array([r[metric] for r in tests])
        print(
            metric,
            "event losses",
            [round(float(r[metric]), 3) for r in events],
            "at least as large",
            [int((v >= r[metric]).sum()) for r in events],
            "maximum",
            round(v.max(), 3),
        )
write("windows.csv", rows)
write("maps.csv", maps)
variants = []


def variant(label, valid, images=corrected, width=0.07):
    for c in EPOCHS:
        val = measure(c, valid, images, width)
        if val is not None:
            variants.append(dict(variant=label, **val[0]))


for j in [0, 1]:
    variant(f"cadence parity {j}", ok & (np.arange(len(t)) % 2 == j))
    variant(f"hour parity {j}", ok & (np.floor(t * 24).astype(int) % 2 == j))
for r in [1, 2, 3, 4, 5]:
    veto = np.convolve((q > 0).astype(int), np.ones(2 * r + 1), mode="same") > 0
    variant(f"remove {r} frames on either side", ok & ~veto)
for width in [0.035, 0.05, 0.085, 0.10, 0.12]:
    variant(f"half-width {width}", ok, width=width)
# Predict common signals using only exterior pixels. Exclude both prediction regions from fitting.
residual = corrected - level
outside = np.hypot(X - a[0], Y - a[1]) > 2.25
wing = (X <= 5) & (X >= 2) & (Y >= 4) & (Y <= 9) & outside
for region, mask in [("wing", wing), ("field", outside)]:
    for period, train in [("full", training), ("late", training & (t > 4384))]:
        u = residual[:, mask]
        u = u - u[train].mean(axis=0)
        directions = np.linalg.svd(u[train], full_matrices=False)[2]
        for n in [2, 5, 9]:
            factors = u @ directions[:n].T
            coeff = np.linalg.lstsq(
                factors[train], residual[train].reshape(train.sum(), -1), rcond=None
            )[0]
            corrected_again = corrected - (factors @ coeff).reshape(flux.shape)
            variant(f"{region} {period} {n} components", ok, corrected_again)
write("sensitivity.csv", variants)
write(
    "flags.csv",
    [
        {
            "quality": int(k),
            "count": int((q == k).sum()),
            "shallow": int(((q == k) & (abs(t - EPOCHS[0]) <= 0.07)).sum()),
            "deep": int(((q == k) & (abs(t - EPOCHS[1]) <= 0.07)).sum()),
        }
        for k in np.unique(q)
    ],
)
