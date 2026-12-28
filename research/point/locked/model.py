import numpy as np

import windows

SKIP = set(windows.TEST) | {"120049935593029689"}
from scipy.optimize import least_squares


def metrics(v):
    f = np.fft.rfft(v)[1:5]
    frac = f[1:] / abs(f[0]) * (np.conj(f[0]) / abs(f[0])) ** np.arange(2, 5)
    return frac


def gather(data, key, ref="E"):
    observations = []
    for a in sorted(data[key], key=lambda x: int(x["tid"])):
        if a["tid"] in SKIP:
            continue
        for b in data[ref]:
            if b["tid"] in SKIP or not windows.match(a, b):
                continue
            contrasts = []
            for j in a["profile"].keys() & b["profile"].keys():
                av, step, angle, _ = a["profile"][j]
                bv = b["profile"][j][0]
                v = metrics(av) / metrics(bv)
                contrasts.append([angle, step, *-np.log(abs(v)), *np.angle(v)])
            if len(contrasts) >= 4:
                observations.append([a["fov"], *np.median(contrasts, axis=0)])
    return np.asarray(observations)


def predict(d, p):
    s, q, pa = p[:3]
    dx = 2 * np.pi * s / (18 * d[:, 2]) * np.cos(np.deg2rad(d[:, 1] - pa))
    f = 1 - q + q * np.exp(-1j * np.outer(dx, np.arange(1, 5)))
    frac = (
        f[:, 1:]
        / abs(f[:, :1])
        * (np.conj(f[:, :1]) / abs(f[:, :1])) ** np.arange(2, 5)
    )
    return np.column_stack([-np.log(abs(frac)), np.angle(frac)]) + p[3:]


def fit(d):
    def objective(p):
        return (
            (d[:, 3:] - predict(d, p))
            / np.array([0.003, 0.006, 0.010, 0.003, 0.006, 0.010])
        ).ravel()

    trials = [
        least_squares(
            objective,
            [50, q, angle, *np.zeros(6)],
            bounds=([1, 0.005, 0, *[-0.1] * 6], [300, 0.5, 360, *[0.1] * 6]),
            loss="soft_l1",
        )
        for angle in [45, 125, 225, 305]
        for q in [0.15, 0.4]
    ]
    return min(trials, key=lambda x: x.cost).x
