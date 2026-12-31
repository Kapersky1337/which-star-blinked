"""Independent numerical checks for light.py. Offline unless --pixels is requested."""

import argparse
from math import acos, atan2, cos, pi, sin, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import quad

from light import DEFAULT_SHAPES, HERE, limits, product, table


def radial_bound(d, k):
    """Check the slack by analytic extrema and independent ring integration."""
    def fraction(r):
        if d+r <= k:
            return 1.
        if r+d <= 0 or r+k <= d or d+k <= r:
            return 0.
        c = (r*r+d*d-k*k)/(2*r*d)
        return acos(min(1., max(-1., c)))/pi

    def g(r):
        if r <= 0:
            return 0.
        breaks = [z for z in (abs(d-k), d+k) if 0 < z < r]
        return quad(lambda t: 2*t*fraction(t), 0, r, points=breaks,
                    epsabs=3e-10, epsrel=3e-10)[0]

    m = g(1.)
    # g'(s) = fraction(sqrt(s)). Include all roots of fraction=m plus contacts.
    radii = [0., 1., abs(d-k), d+k]
    det = k*k - (d*sin(pi*m))**2
    if det >= 0:
        radii.extend(d*cos(pi*m)+sign*sqrt(det) for sign in (-1., 1.))
    slack = max(m*r*r-g(r) for r in radii if 0 <= r <= 1)
    return m-2*slack


def projection(row, t):
    # Solve in eccentric anomaly by Newton iteration. Project in true longitude.
    e = float(row["e"])
    w, i = np.radians([float(row["omega_deg"]), float(row["inc_deg"])])
    f0 = -pi/2-w
    E0 = 2*atan2(sqrt(1-e)*sin(f0/2), sqrt(1+e)*cos(f0/2))
    M = E0-e*sin(E0)+2*pi*(t-float(row["short_shift"]))/20.15665269
    E = M.copy()
    for _ in range(15):
        E -= (E-e*np.sin(E)-M)/(1-e*np.cos(E))
    np.testing.assert_allclose(E-e*np.sin(E), M, atol=1e-12, rtol=0)
    u = np.arctan2(sqrt(1-e*e)*np.sin(E), np.cos(E)-e)+w
    r = (1-e*np.cos(E))*(1+float(row["radius_ratio"]))/float(row["sum_r_over_a"])
    return r*np.hypot(np.cos(u), np.sin(u)*cos(i)), r*np.sin(u)*sin(i)


def offline(shapes):
    obs = table(HERE/"observations.csv")
    np.testing.assert_allclose([float(o["loss"]) for o in obs],
        [.00257169,.00506861,.00264971,.00496387], atol=1e-8,rtol=0)
    values = table(HERE/"limits.csv")
    if len(values) != 240:
        raise ValueError("Expected 240 records")
    errors = []
    for r in values:
        row = shapes[int(r["row"])]
        k = float(row["radius_ratio"])
        small = r["shallow_back"] == "small"
        for j, key in enumerate(("s","d")):
            star, cover = (k,1.) if bool(j)^small else (1.,k)
            z = float(r["d_max_"+key])
            np.testing.assert_allclose(cover/star,float(r["occultor_"+key]),atol=1e-10,rtol=0)
            o, = [x for x in obs if x["sector"]==r["sector"] and x["event"][0]==key]
            cycle = 0 if o["sector"]=="6" else 36
            t = float(o["btjd"])-1483.80941343-cycle*20.15665269
            span = (float(r["extra_min"])+float(o["cadence_min"])/2)/1440
            sky,los = projection(row,t+np.linspace(-span,span,1001))
            if np.max(sky) > z*star+1e-10 or np.any((2*j-1)*los <= 0):
                raise ValueError("Separation or foreground failed")
            b = radial_bound(z,cover/star)
            errors.append(b-float(r["blocked_min_"+key]))
        sb,db = [float(r["blocked_min_"+key]) for key in ("s","d")]
        # Evaluate the extremal light allocation that makes both lower losses equal.
        fs = .9*db/(sb+db)
        fd = .9-fs
        np.testing.assert_allclose([sb*fs,db*fd], float(r["min_one_drop_if_pair_90pct"]),
                                   atol=1e-10, rtol=0)
    if min(errors)<-1e-8 or max(errors)>0.000123:
        raise ValueError("Continuous extremum check failed")
    print(f"480 intervals passed. Largest slack against independent integral {max(errors):.7f}.")
    summary = table(HERE/"summary.csv")
    for r in summary:
        group = [q for q in values if q["sector"]==r["sector"] and q["extra_min"]==r["extra_min"]]
        if len({(q["row"],q["shallow_back"]) for q in group}) != 40:
            raise ValueError("Missing assignment")
        for key,op in [("pair_max_if_exact",max),("pair_max_at_one_pct",max),
                       ("min_one_drop_if_pair_90pct",min)]:
            np.testing.assert_allclose(op(float(q[key]) for q in group),float(r[key]),atol=1e-12,rtol=0)
    np.testing.assert_allclose([float(r["pair_max_at_one_pct"]) for r in summary],
        [.0530072,.0557147,.0663329,.0515947,.0531116,.0602431],atol=1e-7,rtol=0)
    # With no intensity cap, a very concentrated core could escape a grazing chord.
    # Row 22 deep event, larger star behind, ±50 minutes about nominal deep centre.
    floor = limits(shapes[22], 2.64546938, 50/1440)[0]
    if floor <= .85+.01:
        raise ValueError("Core counterexample failed")
    print(f"All six extrema passed. Row 22 deep separation lower bound {floor:.4f} larger radii.")


def pixels(sector, folder, shapes):
    with product(sector, "TESS-SPOC", folder) as curve, product(sector, "tp", folder) as pix:
        lc, image = curve[1].data, pix[1].data
        if not pix[1].header["BACKAPP"]:
            raise ValueError("Expected background-subtracted pixels")
        np.testing.assert_array_equal(lc["CADENCENO"],image["CADENCENO"])
        aperture = (pix[2].data & 2) != 0
        flux = image["FLUX"][:,aperture].astype(float).sum(axis=1)
        mask = (lc["QUALITY"]==0)&np.isfinite(lc["TIME"])&np.isfinite(lc["SAP_FLUX"])
        np.testing.assert_array_equal(lc["TIME"][mask],image["TIME"][mask])
        diff = np.max(np.abs(lc["SAP_FLUX"][mask]-flux[mask]))
        if not diff < .0012:
            raise ValueError("Pixel sum does not reproduce SAP")
        print(f"Sector {sector}   {mask.sum()} cadences   {aperture.sum()} pixels   max {diff:.7f} e/s")
        for j, centre in enumerate([1483.80941343,1486.45488281]):
            x = lc["TIME"]-centre-(36 if sector==33 else 0)*20.15665269
            side = mask & (abs(x)<.39) & (abs(x)>.17)
            for r in shapes:
                times = x[side,None]+j*2.64546938+np.linspace(-1,1,51)*((15 if sector==6 else 5)+30)/1440
                sep,_ = projection(r,times)
                if sep.min() <= 1+float(r["radius_ratio"]):
                    raise ValueError("A baseline sample crosses an eclipse")
            i = np.flatnonzero(mask)[abs(x[mask]).argmin()]
            design = np.column_stack([np.ones(side.sum()), x[side]])
            c = np.linalg.lstsq(design, flux[side],rcond=None)[0]
            loss = 1-flux[i]/(c[0]+c[1]*x[i])
            row, = [o for o in table(HERE/"observations.csv")
                    if int(o["sector"])==sector and o["event"]==("shallow","deep")[j]]
            np.testing.assert_allclose(loss,float(row["loss"]),atol=3e-7,rtol=0)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pixels", action="store_true", help="Also check against archived target pixels")
    parser.add_argument("--folder", type=Path, help="Read existing FITS files instead of MAST")
    parser.add_argument("--shapes", type=Path, default=DEFAULT_SHAPES)
    args = parser.parse_args()
    shapes = table(args.shapes)
    offline(shapes)
    if args.pixels:
        for sector in [6,33]:
            pixels(sector, args.folder, shapes)
