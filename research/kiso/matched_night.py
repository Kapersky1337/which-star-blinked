"""Retrospective comparison between the Dec 5 and Dec 6 time spans."""

import csv
import sys
from pathlib import Path

from astropy.coordinates import AltAz
from astropy.utils import iers

from phot import K, T, Time

iers.conf.auto_download = False
EXPS = [425523, 425791, 427376, 427628]


def read(root, name):
    with (root / name).open(newline="") as f:
        return list(csv.DictReader(f))


def comparison(root):
    epochs = read(root, "epochs_used.csv")
    field = read(root, "widefield.csv")
    refs = read(root, "field_changes.csv")
    target = read(root, "flux.csv")
    first = {int(r["exp"]): r for r in target if r["name"] == "A"}
    for n in EXPS:
        r = first[n]
        time = Time(r["utc"], scale="utc", location=K)
        air = T.transform_to(AltAz(location=K, obstime=time)).secz
        print(
            f"{n} {r['utc']} UTC   airmass {air:.4f}   x={float(r['x']):.2f} y={float(r['y']):.2f}",
            file=sys.stderr,
        )
    for radius in "345":

        def use(r, radius=radius):
            return r["group"] == "3" and r["radius"] == radius

        selected = {int(r["exp"]): r for r in epochs if use(r)}
        if any(
            selected[e]["role"] != role
            for e, role in zip(EXPS, ["test", "test", "normal", "normal"])
        ):
            raise ValueError("Check selected exposures")
        for mode in ["CD", "wide", "C", "D"]:
            z = [float(selected[e][mode]) for e in EXPS]
            dec5 = z[1] / z[0]
            dec6 = z[3] / z[2]
            yield [
                radius,
                mode,
                100 * (dec5 - 1),
                100 * (dec6 - 1),
                100 * (dec5 / dec6 - 1),
            ]

        def relative(counts):
            return (counts[1] / counts[0]) / (counts[3] / counts[2])

        ids = sorted({r["sid"] for r in refs if use(r)})
        counts = {(r["sid"], int(r["exp"])): float(r["flux" + radius]) for r in field}
        star = relative([float(first[e]["flux" + radius]) for e in EXPS])
        comparisons = [relative([counts[s, e] for e in EXPS]) for s in ids]
        n = sum(star < v for v in comparisons)
        print(
            f"{radius} px   larger drop on Dec 5 relative to {n} of {len(ids)} stars",
            file=sys.stderr,
        )


if __name__ == "__main__":
    folder = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).parent
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["radius", "reference", "dec5_pct", "dec6_pct", "relative_pct"])
    writer.writerows(comparison(folder))
