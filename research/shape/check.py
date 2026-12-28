"""Sensitivity to scan coverage and comparison stars."""

import numpy as np
from windows import diagnostics, process, save, matched, rows, TEST, shape


def split(data):
    out = []
    for k, ref in [("A", "CDE"), ("A", "E"), ("A", "CD")]:
        v = matched(data, k, ref)
        variants = [
            ("all", v),
            ("early", v[: len(v) // 2]),
            ("late", v[len(v) // 2 :]),
            ("first FoV", [r for r in v if r["fov"] == 1]),
            ("second FoV", [r for r in v if r["fov"] == 2]),
        ]
        for case, sample in variants:
            if len(sample) < 10:
                continue
            for col in ["log13", "log12", "log14"]:
                out.append(
                    dict(
                        target=k,
                        refs=ref,
                        subset=case,
                        channel=col,
                        **diagnostics(sample, col),
                    )
                )
    save("splits.csv", out)


def subpixel(data):
    output = []
    for k in "ACE":
        records = []
        for v in data[k]:
            if k == "A" and v["tid"] in TEST:
                continue
            for j, (y, step, angle, bg) in v["profile"].items():
                z = np.fft.rfft(y)[1]
                c = (-np.angle(z) * 18 / (2 * np.pi)) % 18
                records.append([shape(y)[0], c % 1, c])
        w, p, c = np.array(records).T
        x = np.column_stack(
            [np.cos(p * 2 * np.pi), np.sin(p * 2 * np.pi), np.ones(len(w))]
        )
        b = np.linalg.lstsq(x, w, rcond=None)[0]
        output.append(
            dict(
                target=k,
                n=len(w),
                subpixel_harmonic=np.hypot(*b[:2]),
                width_sd=np.std(w),
                first_centroid=min(c),
                last_centroid=max(c),
            )
        )
    save("phase.csv", output)


def coverage(data):
    audit = []
    for name, obs in data.items():
        visits = rows("inputs/" + name + ".csv")
        audit.append(
            dict(
                key=name,
                visits=len(visits),
                class2=sum(r["g_class"] == "2" for r in visits),
                eligible_visits=len(obs),
                eligible_windows=sum(len(r["profile"]) for r in obs),
                excluded_dips=sum(r["tid"] in TEST for r in obs),
            )
        )
    save("coverage.csv", audit)
    V = matched(data)
    assert not any(r["tid"] in TEST for r in V)
    assert len(V) == 66 and sum(r["n"] for r in V) == 483
    assert np.isclose(diagnostics(V)["rms"], 0.00568506800727)
    assert len(set(r["tid"] for r in V)) == len(V)
    primary = rows("grid_primary.csv")
    assert len(primary) == 300
    assert min(float(r["min_rms"]) for r in primary if int(r["mas"]) >= 100) > 0.064
    assert max(int(r["mas"]) for r in primary if float(r["min_rms"]) <= 0.05) == 88
    injected = rows("injections.csv")
    assert len(injected) == 35
    assert (
        min(
            float(r[col])
            for r in injected
            for col in ["other_min", "copy_min"]
            if int(r["mas"]) >= 100 and float(r["q"]) >= 0.30
        )
        > 0.065
    )


if __name__ == "__main__":
    data = process()
    split(data)
    subpixel(data)
    coverage(data)
    print("66 paired visits and 483 matched CCD windows verified.")
