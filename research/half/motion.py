"""Repeat the half-period contrast while projecting out the bright neighbour's image derivatives."""

import numpy as np

from half import early, write
from model import A, B, a, blur, diff, events, good, plane, prf, registration, rr, t


def solve(when):
    mask = rr <= 3.5
    delta = registration(diff(when)[1])
    main = prf(A + delta)[mask]
    b = B + delta
    other = prf(b)[mask]
    dx, dy = [
        (prf(b + step) - prf(b - step))[mask] / 0.02 for step in (0.01 * np.eye(2))
    ]
    width = prf(b, blur)[mask] - other
    ix = good & (abs(t - when) <= 0.36)
    u = t[ix] - when
    side = abs(u) >= 0.16
    measured = abs(u) <= 0.0847
    losses = {}
    for name, add in [("fixed", []), ("motion", [dx, dy]), ("width", [dx, dy, width])]:
        design = np.column_stack([plane(mask), other, *add, main])
        data = a[ix][:, mask] @ np.linalg.pinv(design)[-1]
        fit = np.polyval(np.polyfit(u[side], data[side], 1), u)
        losses[name] = fit - data
    box = a[ix, 6:9, 5:8].sum((1, 2)) - 9 * np.median(a[ix][:, rr >= 4.5], axis=1)
    losses["box"] = np.polyval(np.polyfit(u[side], box[side], 1), u) - box
    rows = [
        dict(hour=x * 24, **{k: v[j] for k, v in losses.items()})
        for j, x in enumerate(u)
    ]
    return rows, {k: np.mean(v[measured]) for k, v in losses.items()}


if __name__ == "__main__":
    summary = []
    for name, c in [("half", early), *events.items()]:
        data, avg = solve(c)
        summary.append(dict(event=name, **avg))
        print(name, len(data), np.round(list(avg.values()), 2))
        write("robust-" + name, data)
        if name == "deep":
            z = min(data, key=lambda r: r["fixed"])
            print("largest excursion", np.round(list(z.values()), 2))
    write("robust", summary)
