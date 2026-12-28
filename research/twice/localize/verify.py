"""Recompute phases and verify exported statistics and registered arrays."""

import numpy as np
from astropy import units as u
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.io import fits
from astropy.time import Time
from astropy.utils import iers
from astropy.wcs import WCS

import cross as c

iers.conf.auto_download = False


def main():
    table = c.read(c.BASE / "sources.csv")
    point = c.stars["A"]
    a = SkyCoord(float(point["ra"]), float(point["dec"]), unit="deg")
    site = EarthLocation.from_geodetic(-116.86, 33.36, 1706 * u.m)
    meta = []
    for row in table:
        expid = row["expid"]
        image, h = fits.getdata(c.FRAMES / (expid + ".fits"), header=True)
        bx, by = np.rint(
            WCS(h).all_world2pix(92.03571669071134, 0.7104271061354727, 0)
        ).astype(int)
        b_peak = (
            float(np.nanmax(image[by - 4 : by + 5, bx - 4 : bx + 5])) / h["SATURATE"]
        )
        assert int(h["INFOBITS"]) == 0 and h["EXPTIME"] == 30
        time = Time(h["OBSJD"], scale="utc", format="jd", location=site) + 15 * u.s
        bjd = (time.tdb + time.light_travel_time(a)).jd - 2457000
        assert abs(bjd - float(row["bjd"])) * 86400 < 0.5
        delta = [
            24 * ((bjd - t + 20.15665269 / 2) % 20.15665269 - 20.15665269 / 2)
            for t in [1486.45488281, 1483.80941343]
        ]
        if row["kind"] == "other":
            assert min(map(abs, delta)) > 10.8
        else:
            assert abs(delta[0]) < 24 * 0.0847 and b_peak >= 1
        d = c.stars["D"]
        x = WCS(h).all_world2pix(float(d["ra"]), float(d["dec"]), 0)[0]
        meta.append(
            {
                "expid": expid,
                "group": row["group"],
                "role": row["kind"],
                "mid_utc": time.utc.isot,
                "mid_btjd": round(float(bjd), 8),
                "deep_h": round(float(delta[0]), 6),
                "shallow_h": round(float(delta[1]), 6),
                "airmass": h["AIRMASS"],
                "seeing_header": h["SEEING"],
                "D_zero_based_x": round(float(x), 4),
                "B_peak_over_saturation": round(b_peak, 5),
            }
        )
    c.save("times.csv", meta)
    counts = {
        "primary": 4,
        "centroids": 48,
        "references": 32,
        "blanks": 31,
        "injections": 93,
        "native": 12,
        "native_nulls": 93,
        "native_fits": 225,
    }
    rows = {name: c.read(c.BASE / (name + ".csv")) for name in counts}
    for name, n in counts.items():
        assert len(rows[name]) == n
    assert (
        len({(r["test"], r["object"], r["calibrators"]) for r in rows["blanks"]}) == 27
    )
    for s in rows["primary"]:
        expid = s["event"]
        with np.load(c.BASE / (expid + ".npz")) as x:
            assert np.array_equal(x["east"], c.X) and np.array_equal(x["north"], c.Y)
            assert np.isclose(x["baseline"][c.core].sum(), 1)
            assert np.allclose(x["baseline"] - x["event"], x["difference"], atol=1e-12)
            fit = c.collect([(x["difference"], x["template"])])
            assert all(abs(float(s[k]) - v) < 2e-5 for k, v in fit.items())
    print("16 exposure times, 4 registered maps and 8 result tables verified.")
    for name, quantity in [
        ("primary", "radius"),
        ("centroids", "radius"),
        ("references", "radius"),
        ("blanks", "fit_fraction"),
        ("blanks", "fixed_A"),
        ("injections", "error"),
        ("native", "distance"),
        ("native_nulls", "lost_fraction"),
    ]:
        print(name, quantity, max(abs(float(r[quantity])) for r in rows[name]))


if __name__ == "__main__":
    main()
