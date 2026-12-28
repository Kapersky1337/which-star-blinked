"""Assemble quantitative measurements and sky grids from the replay."""

import base64
import csv
import json
from pathlib import Path
from datetime import datetime, timedelta
import numpy as np

root = Path("../../research/twice")


def read(file):
    with (root / file).open() as f:
        return list(csv.DictReader(f))


def export():
    observations = {r["expid"]: r for r in read("contrast/masked.csv")}
    diffs = {r["event"]: r for r in read("localize/primary.csv")}
    links = {r["expid"]: r["url"] for r in read("localize/sources.csv")}
    photo = read("contrast/depths.csv")
    data = []
    for k in ["323133980", "323142333", "333220396", "218328350"]:
        e = observations[k]
        fit = diffs[k]
        tests = {r["series"]: r for r in photo if r["expid"] == k and r["mask"] == "1"}
        key = "Q" if "Q" in tests else "AC"
        grid = np.load(root / "localize" / (k + ".npz"))
        assert np.allclose(grid["baseline"] - grid["event"], grid["difference"])
        frames = []
        # Plot 24 arcsec with the conventional north-up and east-left orientation.
        for layer in ("baseline", "event", "difference"):
            a = grid[layer][8:57, 8:57][::-1, ::-1]
            assert a.shape == (49, 49)
            frames.append(base64.b64encode(np.rint(1e6 * a).astype("<i2")).decode())
        data.append(
            dict(
                id=k,
                utc=(
                    datetime.fromisoformat(e["mid_utc"]) + timedelta(seconds=0.5)
                ).isoformat()[:19],
                phase=float(e["deep_h"]),
                url=links[k],
                fit=100 * float(fit["fit_fraction"]),
                distance=float(fit["radius"]),
                tests={name: float(r["loss"]) for name, r in tests.items()},
                controls=[
                    dict(id=i, utc=observations[i]["mid_utc"][:10], url=links[i])
                    for i in tests[key]["references"].split()
                ],
                grids=frames,
            )
        )
    return json.dumps(data, separators=(",", ":"))
