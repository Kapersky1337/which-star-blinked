"""Measure all selected ZTF candidates and null checks. Uses frozen image IDs."""

import math
from itertools import combinations

import numpy as np
from scipy.ndimage import shift

import cross as c


def align():
    rows = c.read(c.BASE / "sources.csv")
    assert len(rows) == len({r["expid"] for r in rows}) == 16
    frames = [c.frame(r) for r in rows]
    for a in frames:
        if a["event"] != "deep":
            continue
        refs = [b for b in frames if b["group"] == a["group"] and b["event"] == "other"]
        assert len(refs) == 4
        selected = [r for r in rows if r["group"] == a["group"]]
        assert (
            len(
                {
                    (r["filtercode"], r["field"], r["ccdid"], r["qid"], r["infobits"])
                    for r in selected
                }
            )
            == 1
        )
        for r in selected:
            if r["kind"] == "other":
                assert min(abs(float(r["deep_h"])), abs(float(r["shallow_h"]))) > 6
        comparison = "CD" if a["band"] == "g" else "CE"
        yield a, refs, comparison


def measure(parts):
    fit = c.collect(parts)
    diff, psf = np.mean(parts, axis=0)

    def estimate(x, y):
        profile = shift(psf, (y / c.step, x / c.step), order=3)
        region = np.hypot(c.X - x, c.Y - y) < 5.5
        model = np.column_stack((profile[region], np.ones(region.sum())))
        coefs = np.linalg.lstsq(model, diff[region], rcond=None)[0]
        return round(float(coefs[0]), 6)

    return {
        **fit,
        "fixed_A": estimate(0, 0),
        "fixed_neighbor": estimate(-4.643552, 2.684137),
    }


def main():
    centroids = []
    pairs = []
    blanks = []
    injections = []
    primary = []
    for a, refs, comp in align():
        tag = {
            "event": a["id"],
            "band": a["band"],
            "group": a["group"],
            "seeing": a["seeing"],
        }
        controls = "CDEF" if comp == "CD" else "CEF"
        choices = [(comp, 5), (comp, 4), (comp, 6), (controls, 5)]
        choices.extend((k, 5) for k in controls)
        choices.extend(
            ("".join(ks), 5) for ks in combinations(controls, 2) if "".join(ks) != comp
        )
        for cal, rad in choices:
            stack = [c.difference(a, b, "A", cal, rad) for b in refs]
            fit = measure(stack)
            rec = {**tag, "calibrators": cal, "radius_psf": rad, **fit}
            centroids.append(rec)
            if cal == comp and rad == 5:
                primary.append(rec)
                loss = fit["fit_fraction"]
                for i, b in enumerate(refs):
                    for method, subset in [
                        ("single", [stack[i]]),
                        ("omit", stack[:i] + stack[i + 1 :]),
                    ]:
                        pairs.append(
                            {
                                **tag,
                                "calibrators": cal,
                                "method": method,
                                "ref": b["id"],
                                "reference_seeing": b["seeing"],
                                **measure(subset),
                            }
                        )
                diff, psf = np.mean(stack, axis=0)
                refimg, eventimg, _ = np.mean(
                    [c.components(a, b, "A", cal, rad) for b in refs], axis=0
                )
                assert (
                    np.allclose(refimg - eventimg, diff, atol=1e-13)
                    and abs(refimg[c.core].sum() - 1) < 1e-13
                )
                np.savez_compressed(
                    c.BASE / (a["id"] + ".npz"),
                    baseline=refimg,
                    event=eventimg,
                    difference=diff,
                    template=psf,
                    east=c.X,
                    north=c.Y,
                    step=c.step,
                )
        todo = [(k, comp.replace(k, ""), a, refs) for k in controls]
        todo.extend(("A", comp, b, [r for r in refs if r is not b]) for b in refs)
        for k, cal, x, refset in todo:
            metadata = {**tag, "object": k, "calibrators": cal, "test": x["id"]}
            parts = [c.difference(x, b, k, cal, 5) for b in refset]
            blanks.append({**metadata, **measure(parts)})
            independent = c.kernel(x, k, 5)[0]
            for how, dx, dy in [
                ("on", 0.0, 0.0),
                ("neighbor", -4.643552, 2.684137),
                ("opposite", 4.643552, -2.684137),
            ]:
                profile = shift(independent, (dy / c.step, dx / c.step), order=3)
                added = [
                    (diff + loss * c.conv(profile, c.kernel(b, cal, 5)[0]), p)
                    for (diff, p), b in zip(parts, refset, strict=True)
                ]
                fit = c.collect(added)
                injections.append(
                    {
                        **metadata,
                        "position": how,
                        "injected": loss,
                        "true_east": dx,
                        "true_north": dy,
                        "east": fit["east"],
                        "north": fit["north"],
                        "error": round(
                            math.hypot(fit["east"] - dx, fit["north"] - dy), 5
                        ),
                        "fit_fraction": fit["fit_fraction"],
                    }
                )
    for name, rows in [
        ("centroids", centroids),
        ("primary", primary),
        ("references", pairs),
        ("blanks", blanks),
        ("injections", injections),
    ]:
        c.save(name + ".csv", rows)
    for r in primary:

        def selected(rows, event=r["event"]):
            return [x for x in rows if x["event"] == event]

        print(
            r["event"],
            "peak",
            r["radius"],
            "fit",
            r["fit_fraction"],
            "controls max",
            max(x["radius"] for x in selected(centroids)),
            "reference max",
            max(x["radius"] for x in selected(pairs)),
            "null search/fixed",
            max(x["fit_fraction"] for x in selected(blanks)),
            max(abs(x["fixed_A"]) for x in selected(blanks)),
            "injection error",
            max(x["error"] for x in selected(injections)),
        )


if __name__ == "__main__":
    main()
