import functools
import operator

from phot import np, table, write

groups = [
    [198998, 199038, 199102, 199218, 199294],
    [214882, 214883, 215260, 215261],
    [425399, 425523, 425591, 425703, 425791],
]
base = [
    [194305, 195544, 197914, 211143, 212826, 216720, 218245, 218953],
    [427376, 427628, 429602, 430926],
]


def contrast(v, ix, jx):
    return 100 * (np.median(v[jx]) / np.median(v[ix]) - 1)


def key(r):
    return r.get("name", r["sid"])


def passed(r):
    return (
        all(0 < float(r["flux" + str(i)]) < np.inf for i in (3, 4, 5))
        and float(r["peak"]) < 20000
        and float(r["centroid_offset"]) < 1.2
    )


def analyze(minimum=5, prefix=""):
    shots = {int(q["exp"]): q for q in table("frames.csv")}
    values = {
        (int(r["exp"]), key(r)): r
        for file in ["flux.csv", "widefield.csv"]
        for r in table(file)
    }
    candidates = sorted({key(r) for r in table("widefield.csv")})
    summary = []
    detail = []
    stress = []
    pool = []
    for i, group in enumerate(groups):
        year = int(i == 2)
        batch = functools.reduce(operator.iadd, groups[:2], []) if not year else group
        match = [
            k
            for k in base[year]
            if all(
                (k, s) in values
                and float(values[k, s]["flux4"]) / float(values[k, s]["skyerr4"])
                >= minimum
                and all(float(values[k, s]["flux" + str(j)]) > 0 for j in (3, 4, 5))
                for s in "ACD"
            )
        ]
        available = [k for k in batch if (k, "A") in values] + match
        refs = [
            sid
            for sid in candidates
            if all(
                (num, sid) in values and passed(values[num, sid]) for num in available
            )
        ]
        n = len(refs)
        print("group", i + 1, "fields", n, "baseline", len(match))
        keep = [k for k in group if k in available]
        first = [keep.index(k) for k in group[:2] if k in keep]
        last = [keep.index(k) for k in group[-2:] if k in keep]
        for radius in (3, 4, 5):

            def series(s, rx=radius, nums=keep + match):
                return np.array([float(values[m, s]["flux" + str(rx)]) for m in nums])

            a, _b, c, d = map(series, "ABCD")

            boundary = len(keep)

            def normalize(z, idx=boundary):
                return z / np.median(z[idx:])

            grid = np.stack([normalize(series(s)) for s in refs])
            ensemble = np.median(grid, axis=0)
            comp = {
                "CD": a / np.sqrt(c * d),
                "C": a / c,
                "D": a / d,
                "C_D": c / d,
                "wide": a / ensemble,
                "C_wide": c / ensemble,
                "D_wide": d / ensemble,
            }
            rates = {k: contrast(v, first, last) for k, v in comp.items()}
            changes = []
            for j, s in enumerate(refs):
                exclude = np.median(np.delete(grid, j, axis=0), axis=0)
                delta = contrast(grid[j] / exclude, first, last)
                changes.append(delta)
                pool.append(
                    {
                        "group": i + 1,
                        "sid": s,
                        "G": values[keep[0], s]["G"],
                        "radius": radius,
                        "pct": delta,
                        "A_leave_one": contrast(a / exclude, first, last),
                    }
                )
            lower, upper = np.percentile(changes, [5, 95])
            summary.append(
                dict(
                    group=i + 1,
                    radius=radius,
                    n=len(keep),
                    n_base=len(match),
                    n_ref=n,
                    **rates,
                    ref05=lower,
                    ref95=upper,
                    more_extreme=sum(abs(t) >= abs(rates["wide"]) for t in changes),
                )
            )
            print(
                radius,
                *[
                    round(t, 2)
                    for t in [rates[k] for k in ("CD", "C", "D", "C_D", "wide")]
                    + [lower, upper]
                ],
                summary[-1]["more_extreme"],
            )
            for j, m in enumerate(keep + match):
                rec = {
                    "group": i + 1,
                    "radius": radius,
                    "role": "test" if j < len(keep) else "normal",
                    "exp": m,
                    "utc": shots[m]["utc"],
                    "hours": shots[m]["shallow" if year else "deep"],
                    "nref": n,
                }
                for k, v in comp.items():
                    rec[k] = normalize(v)[j]
                detail.append(rec)
            for j in range(len(match)):
                for k in range(j + 1, len(match)):
                    stress.append(
                        dict(
                            group=i + 1,
                            radius=radius,
                            e1=match[j],
                            e2=match[k],
                            **{
                                name: 100 * (s[k + len(keep)] / s[j + len(keep)] - 1)
                                for name, s in comp.items()
                            },
                        )
                    )
    write(prefix + "changes.csv", summary)
    write(prefix + "epochs_used.csv", detail)
    write(prefix + "field_changes.csv", pool)
    write(prefix + "baseline_pairs.csv", stress)


if __name__ == "__main__":
    analyze()
    analyze(0, "positive-")
