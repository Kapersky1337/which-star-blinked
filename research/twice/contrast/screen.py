"""Apply IRSA pixel masks and compare with nearby epochs of the same filter and field."""

from pathlib import Path
from statistics import median
from tempfile import TemporaryDirectory

import numpy as np
from astropy.io import fits

from measure import digest, process, save
from photometry import reduce_frame
from select_images import rows


def masked(r, work):
    p = Path("cutouts") / (r["expid"] + ".fits")
    mask = Path("masks") / p.name
    f = work / p.name
    with fits.open(p) as hd:
        mh = fits.getheader(mask)
        orig = fits.getdata(mask).astype(np.uint16)
        for key in (
            "NAXIS1",
            "NAXIS2",
            "CRPIX1",
            "CRPIX2",
            "CRVAL1",
            "CRVAL2",
            "CD1_1",
            "CD1_2",
            "CD2_1",
            "CD2_2",
        ):
            assert abs(hd[0].header[key] - mh[key]) < 1.0e-10, (key, p)
        assert orig.max() < 8192
        bad = (orig & 6141) != 0
        hd.append(fits.ImageHDU(bad.astype(np.uint8), name="DQ"))
        hd.writeto(f)
    m, s, _ = reduce_frame(p)
    row = process(r, f)
    row.update(sha256=digest(p), mask_sha256=digest(mask))
    y, x = np.indices(bad.shape) + 1
    for k in "ABCDE":
        a = s[k]
        if "x_fits" not in a:
            continue
        d = np.hypot(x - a["x_fits"], y - a["y_fits"]) * m["arcsec_per_pixel"]
        row[k + "_flagged_6"] = np.sum(bad & (d < 6))
    return row


def compare(data, kind):
    events = [r for r in data if r["kind"] == "deep"]
    out = []
    for e in events:
        q = [
            r
            for r in data
            if r["field"] == e["field"]
            and r["filtercode"] == e["filtercode"]
            and r["kind"] == "other"
        ]
        earlier = [r for r in q if r["obsdate"] < e["obsdate"]]
        later = [r for r in q if r["obsdate"] > e["obsdate"]]
        earlier.sort(key=lambda r: r["obsdate"])
        later.sort(key=lambda r: r["obsdate"])
        q = earlier[-2:] + later[:2]
        assert len(earlier) >= 2 and len(later) >= 2
        for k in ("AC", "AD", "AE", "CD", "CE", "DE", "Q", "small", "large"):
            if k not in e:
                continue
            z = [r for r in q if k in r]
            if not z:
                continue
            ratios = [
                e[k] / r[k]
                if k in ("Q", "small", "large")
                else 10 ** (-0.4 * (e[k] - r[k]))
                for r in z
            ]
            losses = [100 * (1 - v) for v in ratios]
            center = median([r[k] for r in z])
            loss = 100 * (
                1
                - (
                    e[k] / center
                    if k in ("Q", "small", "large")
                    else 10 ** (-0.4 * (e[k] - center))
                )
            )
            out.append(
                {
                    "mask": kind,
                    "expid": e["expid"],
                    "series": k,
                    "value": e[k],
                    "ref_median": center,
                    "n": len(z),
                    "loss": loss,
                    "min_individual": min(losses),
                    "max_individual": max(losses),
                    "references": " ".join(r["expid"] for r in z),
                }
            )
    return out


def main():
    with TemporaryDirectory() as d:
        chosen = [
            r
            for r in rows("queue.csv")
            if (Path("masks") / (r["expid"] + ".fits")).is_file()
        ]
        after = [masked(r, Path(d)) for r in chosen]
        before = [process(r, Path("cutouts") / (r["expid"] + ".fits")) for r in chosen]
    save(after, "masked.csv")
    diffs = compare(before, 0) + compare(after, 1)
    save(diffs, "depths.csv")
    for e in after:
        print(
            e["expid"],
            e["status"],
            e["issue"],
            [e.get(k + "_flagged_6") for k in "ABCDE"],
            round(e.get("Q", -1), 3),
        )
    for e in after:
        if e["kind"] != "deep":
            continue
        print(
            e["expid"],
            {
                x["series"]: round(x["loss"], 2)
                for x in diffs
                if x["expid"] == e["expid"] and x["mask"]
            },
        )


if __name__ == "__main__":
    main()
