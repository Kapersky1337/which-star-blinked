"""Grid check for a static two-source transfer function, allowing arbitrary additive offsets."""

from windows import matched, process, save
import numpy as np


def angular(rows):
    theta = np.array([r["theta"] for r in rows])
    step = np.array([r["step_mas"] for r in rows])
    return (
        np.cos(np.radians(np.arange(180)[:, None] - theta[None, :]))
        * np.pi
        / (18 * step[None, :])
    )


def score(rows, mode=3, low=1, high=300, ratios=(0.30,)):
    x = np.array([r["log1" + str(mode)] for r in rows])
    project = angular(rows)
    records = []
    for lo in range(low, high + 1, 8):
        radii = np.arange(lo, min(lo + 8, high + 1))
        phase = radii[:, None, None] * project
        numerator = np.sin(phase) ** 2
        denominator = np.sin(mode * phase) ** 2
        scores = []
        for q in ratios:
            coef = 4 * q * (1 - q)
            expected = 0.5 * np.log(
                (1 - coef * numerator) / np.maximum(1 - coef * denominator, 1e-14)
            )
            resid = x[None, None, :] - expected
            scores.append(np.std(resid, axis=2))
        scores = np.asarray(scores)
        for i, radius in enumerate(radii):
            j, k = np.unravel_index(np.argmin(scores[:, i, :]), (len(ratios), 180))
            records.append(
                dict(
                    mas=int(radius),
                    min_rms=float(scores[j, i, k]),
                    pa=int(k),
                    q=ratios[j],
                )
            )
    return records


def check(rows, mode=3, ratios=(0.3,), file=None):
    result = score(rows, mode, ratios=ratios)
    if file:
        save(file, result)
    low = min(result, key=lambda r: r["min_rms"])
    out = dict(
        visit_count=len(rows),
        mode=mode,
        best_mas=low["mas"],
        best_pa=low["pa"],
        best_q=low["q"],
        best_rms=low["min_rms"],
    )
    for tol in [0.01, 0.02, 0.03, 0.05, 0.10, 0.15, 0.20]:
        out[f"largest_at_{tol}"] = max(
            (r["mas"] for r in result if r["min_rms"] <= tol), default=None
        )
    for size in [20, 30, 40, 50, 60, 80, 100, 150, 200, 250, 300]:
        out["rms_" + str(size)] = result[size - 1]["min_rms"]
    return out


if __name__ == "__main__":
    data = process()
    rows = []
    for case, k, refs, mode, ratios in [
        (
            "primary",
            "A",
            "CDE",
            3,
            [0.30, 0.325, 0.35, 0.375, 0.40, 0.425, 0.45, 0.475, 0.5],
        ),
        ("equal", "A", "CDE", 3, [0.50]),
        ("low_fraction", "A", "CDE", 3, [0.15]),
        ("mode2", "A", "CDE", 2, [0.30]),
        ("mode4", "A", "CDE", 4, [0.30]),
        ("CD", "A", "CD", 3, [0.30]),
        ("E", "A", "E", 3, [0.30]),
    ]:
        result = check(
            matched(data, k, refs),
            mode,
            ratios,
            "grid_" + case + ".csv" if case == "primary" else None,
        )
        rows.append(dict(test=case, **result))
        print(
            case,
            *(round(float(v), 4) if v is not None else "-" for v in result.values()),
            flush=True,
        )
    strict = process(strict=True)
    for star, refs in [("A", "CDE")]:
        sample = matched(strict, star, refs)
        save("strict_" + star + ".csv", sample)
        result = check(
            sample, 3, [0.3, 0.325, 0.35, 0.375, 0.4, 0.425, 0.45, 0.475, 0.5]
        )
        rows.append(dict(test="strict_" + star, **result))
    save("sensitivity.csv", rows)
