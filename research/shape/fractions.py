"""Post-hoc extension to weaker G contributions. Frequencies share the same raw samples."""

import numpy as np
from windows import matched, process, save
from transfer import angular


def run(data, tag, qs):
    rows = matched(data)
    x = np.array([[r["log1" + str(mode)] for r in rows] for mode in (2, 3, 4)])
    rms = np.std(x, axis=1)
    project = angular(rows)
    results = {q: [] for q in qs}
    # Reuse the geometry across all G fractions.
    for lo in range(1, 301, 6):
        radii = np.arange(lo, min(lo + 6, 301))
        phase = radii[:, None, None] * project
        numerator = np.sin(phase) ** 2
        denom = (
            np.sin(phase[None, :, :, :] * np.array([2, 3, 4])[:, None, None, None]) ** 2
        )
        for q in qs:
            c = 4 * q * (1 - q)
            expected = 0.5 * np.log(
                (1 - c * numerator[None, :, :, :]) / np.maximum(1 - c * denom, 1e-14)
            )
            errors = np.std(x[:, None, None, :] - expected, axis=3)
            worst = np.max(errors, axis=0)
            normalized = np.max(errors / rms[:, None, None], axis=0)
            for i, radius in enumerate(radii):
                j = np.argmin(worst[i])
                results[q].append(
                    dict(
                        mas=int(radius),
                        pa=int(j),
                        rms_min_max=worst[i, j],
                        mode2=errors[0, i, j],
                        mode3=errors[1, i, j],
                        mode4=errors[2, i, j],
                        rms_min_max_scaled=normalized[i].min(),
                        mode3_alone=errors[1, i, :].min(),
                    )
                )
    summaries = []
    grid = []
    for q, array in results.items():
        row = dict(
            run=tag, q=q, visits=len(rows), null2=rms[0], null3=rms[1], null4=rms[2]
        )
        for tol in (0.02, 0.03, 0.05, 0.1):
            row["largest_mas_" + str(tol)] = max(
                (r["mas"] for r in array if r["rms_min_max"] <= tol), default=0
            )
        for sep in (30, 60, 75, 90, 100, 125, 150, 175, 200, 250, 300):
            row["joint_" + str(sep)] = array[sep - 1]["rms_min_max"]
        row["min100_300"] = min(r["rms_min_max"] for r in array[99:])
        row["min100_300_scaled"] = min(r["rms_min_max_scaled"] for r in array[99:])
        row["mode3_min100_300"] = min(r["mode3_alone"] for r in array[99:])
        summaries.append(row)
        if tag == "default" and q in (0.05, 0.12, 0.15, 0.30):
            grid.extend(dict(q=q, **a) for a in array[::5])
    return summaries, grid


if __name__ == "__main__":
    qs = np.round(np.arange(0.12, 0.301, 0.01), 2).tolist() + [
        0.05,
        0.15047676421107947,
    ]
    summaries, grid = run(process(), "default", qs)
    strict, _ = run(
        process(True), "strict", [0.05, 0.12, 0.15, 0.15047676421107947, 0.3]
    )
    save("fractions.csv", summaries + strict)
    save("fraction-diagnostic.csv", grid)
    for s in summaries + strict:
        if s["q"] in [0.05, 0.12, 0.15, 0.15047676421107947, 0.3]:
            print(
                s["run"],
                s["q"],
                s["largest_mas_0.05"],
                *(
                    round(s[k], 5)
                    for k in [
                        "joint_100",
                        "joint_200",
                        "min100_300",
                        "min100_300_scaled",
                        "mode3_min100_300",
                    ]
                ),
            )
