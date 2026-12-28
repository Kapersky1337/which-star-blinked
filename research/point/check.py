"""Verify derived visit measurements, refit X and check the calibration counts."""

import sys, csv
from pathlib import Path
import numpy as np

root = Path(__file__).resolve().parent
sys.path.insert(0, str(root / "locked"))
import model, windows


def read(name):
    with (root / name).open() as f:
        return list(csv.DictReader(f))


x = read("field/field-check.csv")
ang = 2 * np.deg2rad([float(r["theta"]) for r in x])
_, a, b = np.linalg.lstsq(
    np.column_stack((np.ones(len(x)), np.cos(ang), np.sin(ang))),
    [float(r["log13"]) for r in x],
    rcond=None,
)[0]
assert len(x) == 77 and round(np.degrees(np.arctan2(b, a)) / 2 % 180, 2) == 127.96
all_data = windows.process() if "--inputs" in sys.argv else {}
rows = read("contrasts.csv")
for r in read("locked/nearby-fit.csv"):
    ref = r["ref"]
    v = np.array(
        [[float(z[k]) for k in z if k != "ref"] for z in rows if z["ref"] == ref]
    )
    assert len(v) == int(r["visits"])
    if all_data:
        np.testing.assert_allclose(
            v, model.gather(all_data, "X", ref), rtol=1e-8, atol=1e-9
        )
    s, q, t = model.fit(v)[:3]
    assert (
        abs(s - float(r["scale_mas"])) < 0.02
        and abs(t % 180 - float(r["axis_deg"])) < 0.03
    )
    print(
        "X against",
        ref,
        len(v),
        "visits",
        round(s, 2),
        "mas",
        round(t % 180, 2),
        "degrees",
    )
m = read("locked/masked-check.csv")
assert len(m) == 7 and sum(float(d["model_error"]) < 2.4 for d in m) == 6
assert len(read("locked/comparison-controls.csv")) == 35
print("All checks passed")
