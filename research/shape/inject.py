"""Superpose real, truncated Gaia detector profiles in finite sample space."""

import numpy as np
from scipy.interpolate import CubicSpline
from windows import TEST, match, process, save


def profile_function(Y):
    # Apply an edge-based sky subtraction, keep observed noise, estimate center from phase.
    z = Y - np.median(Y[:, [0, 1, -2, -1]], axis=1)[:, None]
    z /= z.sum(axis=1)[:, None]
    x = np.arange(18)
    center = (-np.angle(np.fft.rfft(z)[:, 1]) / (2 * np.pi) % 1) * 18
    pads = np.pad(z, ((0, 0), (3, 3)))
    spline = CubicSpline(np.arange(-3, 21), pads, axis=1)

    def sample(delta):
        coord = 3 + x[None, None, :] - delta[:, :, None]
        i = np.clip(np.floor(coord).astype(int), 0, 22)
        t = coord - i
        j = np.arange(len(z))[None, :, None]
        a, b, c, d = spline.c[:, i, j]
        return np.where((coord > 0) & (coord < 23), ((a * t + b) * t + c) * t + d, 0)

    return center, sample


def shape(y):
    f = np.abs(np.fft.rfft(y, axis=2))
    return np.log(f[:, :, 1] / f[:, :, 3])


def run(data, omit=False):
    if omit:
        data["E"] = [r for r in data["E"] if r["tid"] != "120049935593029689"]
    arows = []
    e = []
    info = []
    starts = []
    for a in data["A"]:
        if a["tid"] in TEST:
            continue
        close = [r for r in data["E"] if match(a, r)]
        if not close:
            continue
        assert len(close) == 1
        b = close[0]
        strips = sorted(a["profile"].keys() & b["profile"].keys())
        if len(strips) < 4:
            continue
        starts.append(len(arows))
        for j in strips:
            y, step, theta, _ = a["profile"][j]
            arows.append(y)
            e.append(b["profile"][j][0])
            info.append((step, theta))
    starts.append(len(arows))
    step, theta = np.array(info).T
    if not omit:
        assert len(starts) == 66 and len(arows) == 467
    else:
        assert len(starts) == 65
    A = np.array(arows)
    E = np.array(e)
    comparison = shape(E[None, :, :])
    cenA, sampleA = profile_function(A)
    cenE, sampleE = profile_function(E)

    def summarize(y):
        contrasts = shape(y) - comparison
        med = np.array(
            [
                np.median(contrasts[:, i:j], axis=1)
                for i, j in zip(starts[:-1], starts[1:])
            ]
        )
        return med.std(axis=0)

    null = summarize(A[None, :, :])
    print("Null A versus E", null)
    if not omit:
        assert np.isclose(null[0], 0.0066899417, atol=0.000001)
    values = []
    for q, sizes in [
        (
            0.30,
            [
                20,
                30,
                40,
                50,
                60,
                75,
                80,
                90,
                100,
                110,
                125,
                150,
                175,
                190,
                200,
                210,
                225,
                250,
                275,
                300,
            ],
        ),
        (0.50, [40, 60, 80, 100, 150, 200, 250, 300]),
        (0.15, [50, 75, 100, 150, 200, 250, 300]),
    ]:
        for radius in sizes:
            results = []
            # Signed displacements sample both senses in case the observed LSF is asymmetric.
            for axis in np.arange(0, 360, 15):
                delta = (
                    radius
                    * np.cos(np.deg2rad(np.arange(axis, axis + 15)[:, None] - theta))
                    / step
                )
                base = (1 - q) * sampleA(-q * delta)
                copy = base + q * sampleA((1 - q) * delta)
                other = base + q * sampleE((1 - q) * delta + cenA - cenE)
                results.extend(zip(summarize(copy), summarize(other)))
            values.append(
                dict(
                    q=q,
                    mas=radius,
                    copy_min=min(x[0] for x in results),
                    other_min=min(x[1] for x in results),
                    copy_median=np.median([x[0] for x in results]),
                    other_median=np.median([x[1] for x in results]),
                )
            )
            print(
                q,
                radius,
                round(values[-1]["copy_min"], 4),
                round(values[-1]["other_min"], 4),
                flush=True,
            )
    save("injections-omit.csv" if omit else "injections.csv", values)


if __name__ == "__main__":
    import sys

    run(process(), omit="--omit" in sys.argv)
