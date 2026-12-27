"""Stress tests on blank comparison patches and out-of-event target visits."""

import numpy as np
from scipy.ndimage import shift

import localize as l


def stress():
    frames = [l.frame(r) for r in l.read(l.BASE / "sources.csv")]
    out = []
    blanks = []
    offset = np.array([-4.643, 2.674])
    for a in frames:
        if a["id"] != a["event"]:
            continue
        group = [b for b in frames if b["event"] == a["id"] and b is not a]
        loss = l.collect([l.difference(a, b, "A", "CD", 5) for b in group])[
            "fit_fraction"
        ]
        # Check held-out baseline A against the other three baselines as well as
        # actual event dates on the two control stars.
        for star, refs, x, templates in [("C", "D", a, group), ("D", "C", a, group)] + [
            ("A", "CD", b, [r for r in group if r is not b]) for b in group
        ]:
            tag = dict(
                event=a["event"], band=a["band"], test=x["id"], star=star, refs=refs
            )
            pairs = [l.difference(x, b, star, refs, 5) for b in templates]
            blank, psf = np.mean(np.array(pairs), axis=0)
            amplitude = np.sum(blank[l.core] * psf[l.core]) / np.sum(psf[l.core] ** 2)
            blanks.append(
                dict(
                    **tag,
                    null_psf=round(amplitude, 6),
                    null_ap=round(blank[l.core].sum(), 6),
                )
            )
            # Use the held-out test star's own profile as an injection, independently
            # of the comparator(s) that supplied the matching kernels.
            inj_psf = l.kernel(x, star, 5)[0]
            for label, (east, north) in [
                ("on", np.zeros(2)),
                ("neighbor", offset),
                ("opposite", -offset),
            ]:
                inj = shift(inj_psf, (north / l.step, east / l.step), order=3)
                parts = [
                    (d + loss * l.conv(inj, l.kernel(b, refs, 5)[0]), p)
                    for b, (d, p) in zip(templates, pairs)
                ]
                z = l.collect(parts)
                err = np.hypot(z["east"] - east, z["north"] - north)
                out.append(
                    dict(
                        **tag,
                        mode=label,
                        injected=round(loss, 6),
                        true_east=east,
                        true_north=north,
                        fit_east=z["east"],
                        fit_north=z["north"],
                        error=round(err, 5),
                        amp=z["fit_fraction"],
                    )
                )
    l.save("injections.csv", out)
    l.save("blanks.csv", blanks)
    for event in set(r["event"] for r in out):
        print(event)
        for mode in ["on", "neighbor", "opposite"]:
            d = [r["error"] for r in out if r["event"] == event and r["mode"] == mode]
            print(mode, round(np.median(d), 3), float(max(d)))
        print(
            "max abs blank",
            round(max(abs(r["null_psf"]) for r in blanks if r["event"] == event), 4),
        )


if __name__ == "__main__":
    stress()
