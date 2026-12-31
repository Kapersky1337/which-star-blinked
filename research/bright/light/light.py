"""How much aperture light can a pair with the frozen geometries supply?"""

import argparse
import csv
import hashlib
from io import BytesIO
from math import atan2, cos, pi, radians, sin, sqrt
from pathlib import Path
import urllib.request

from astropy.io import fits
import numpy as np
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
DEFAULT_SHAPES = HERE.parents[1] / "spectra/shape.csv"
P = 20.15665269
N = 2 * pi / P
START = 1483.80941343
GAP = 1486.45488281 - START
CYCLES = {6: 0, 33: 36}
EVENTS = ("shallow", "deep")
CAP = 2.0  # local intensity / disc mean
CELLS = 16384
S = np.arange(1, CELLS, dtype=float) / CELLS


def table(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def save(name, rows):
    with (HERE / name).open("w", newline="") as stream:
        writer = csv.DictWriter(stream, list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def product(sector, name, folder):
    row, = [r for r in table(HERE / "sources.csv")
            if int(r["sector"]) == sector and r["product"] == name]
    if folder is None:
        with urllib.request.urlopen(row["url"], timeout=90) as reply:
            data = reply.read()
    else:
        data = (folder / row["file"]).read_bytes()
    if hashlib.sha256(data).hexdigest() != row["sha256"]:
        raise ValueError(f"Archived digest differs for {row['file']}")
    hdus = fits.open(BytesIO(data))
    h, times = hdus[0].header, hdus[1].header
    if (h["TICID"], h["SECTOR"]) != (232274485, sector):
        raise ValueError("Unexpected target or sector")
    if (times["TIMESYS"], times["TIMEREF"], times["BJDREFI"],
        times.get("BJDREFF", 0), times["TIMEPIXR"]) != ("TDB", "SOLARSYSTEM", 2457000, 0, .5):
        raise ValueError("Unexpected time system or timestamp reference")
    return hdus


def extract(sector, folder):
    with product(sector, "TESS-SPOC", folder) as hdus:
        h, data = hdus[1].header, hdus[1].data
        t, flux = (data[k].astype(float) for k in ["TIME", "SAP_FLUX"])
        good = (data["QUALITY"] == 0) & np.isfinite(t) & np.isfinite(flux)
        rows, flanks = [], []
        for j, event in enumerate(EVENTS):
            nominal = START + j * GAP + CYCLES[sector] * P
            x = t - nominal
            use = good & (abs(x) < .39)
            side = use & (abs(x) > .17)
            i = np.flatnonzero(use)[np.argmin(abs(x[use]))]
            slope, level = np.polyfit(x[side], flux[side], 1)
            baseline = level + slope * x[i]
            loss = 1 - flux / (level + slope*x)
            rows.append(dict(
                sector=sector, event=event, btjd=t[i], cadence_id=int(data["CADENCENO"][i]),
                offset_min=1440*x[i], cadence_min=1440*h["TIMEDEL"], crowdsap=h["CROWDSAP"],
                flux_e_s=flux[i], baseline_e_s=baseline, loss=loss[i], max_window_loss=max(loss[use]),
                before=int(np.sum(side & (x < 0))), after=int(np.sum(side & (x > 0))),
                flank_rms=float(np.sqrt(np.mean(loss[side]**2))),
            ))
            flanks.append(x[side] + j*GAP)
    return rows, np.concatenate(flanks)


def limits(row, t, half_width):
    """Enclose all projected separations and line-of-sight coordinates in a time interval.

    Time is in days from the nominal shallow epoch. Length is in larger radii.
    """
    e = float(row["e"])
    w, i = radians(float(row["omega_deg"])), radians(float(row["inc_deg"]))
    beta = sqrt(1-e*e)
    f0 = -pi/2-w
    E0 = atan2(beta*sin(f0), e+cos(f0))
    M = (E0-e*sin(E0)+N*(t-float(row["short_shift"]))+pi) % (2*pi)-pi
    E = brentq(lambda a: a-e*sin(a)-M, -pi, pi, xtol=1e-14)
    rotate = np.array([[cos(w), -sin(w)], [cos(i)*sin(w), cos(i)*cos(w)],
                       [sin(i)*sin(w), sin(i)*cos(w)]])
    pos = rotate @ np.array([cos(E)-e, beta*sin(E)])
    vel = rotate @ np.array([-sin(E), beta*cos(E)]) * N / (1-e*cos(E))
    scale = (1+float(row["radius_ratio"]))/float(row["sum_r_over_a"])
    # Acceleration magnitude <= n^2/(1-e)^2 in units of a/day^2.
    error = .5*(N*half_width/(1-e))**2 + 1e-11
    ends = [pos + s*half_width*vel for s in (-1,1)]
    upper = max(np.linalg.norm(v[:2]) for v in ends) + error
    dt = np.clip(-pos[:2]@vel[:2] / (vel[:2]@vel[:2]), -half_width, half_width)
    lower = np.linalg.norm(pos[:2]+dt*vel[:2]) - error
    return scale*np.array([lower, upper, min(v[2] for v in ends)-error,
                           max(v[2] for v in ends)+error])


def overlap(s, d, k):
    """Disc overlap divided by pi, radii sqrt(s) and k, centre distance d."""
    s = np.asarray(s, dtype=float)
    r = np.sqrt(s)
    if d <= 0:
        return np.minimum(s, k*k)
    x = (d*d + s - k*k)/(2*d)
    phi = np.arccos(np.clip(x/np.maximum(r, 1e-30), -1, 1))
    theta = np.arccos(np.clip((d-x)/k, -1, 1))
    g = (s*phi+k*k*theta-d*np.sqrt(np.maximum(s-x*x, 0)))/pi
    return np.where(d >= r+k, 0, np.where(d <= abs(r-k), np.minimum(s, k*k), g))


def blocked(d, k):
    """Lower bound over a continuous family of radial profiles. See README."""
    m = float(overlap(1., d, k))
    # On a whole cell [a,b], m*s-g(s) <= m*b-g(a), since both terms increase.
    # The first cell starts at 0 and g(0)=0. No untested gap between grid nodes.
    slack = max(m/CELLS, np.max(m*(S+1/CELLS)-overlap(S, d, k)))
    return max(0., m-CAP*slack-1e-8)


def calculate(shapes, observations, flanks):
    if len(shapes) != 24 or not all(r["success"] == "True" for r in shapes):
        raise ValueError("Expected the 24 published geometries")
    all_rows, summary = [], []
    for sector in CYCLES:
        obs = [r for r in observations if r["sector"] == sector]
        if [r["event"] for r in obs] != list(EVENTS):
            raise ValueError("Missing or reordered visits")
        cadence = obs[0]["cadence_min"]
        # Check every baseline observation even under the largest timing shift.
        flank_floor = min(limits(r, t, (30+cadence/2)/1440)[0]/(1+float(r["radius_ratio"]))
                          for r in shapes for t in flanks[sector])
        if flank_floor <= 1:
            raise ValueError("A baseline sample could fall within eclipse")
        for shift in (0, 10, 30):
            rows = []
            for idx, row in enumerate(shapes):
                k = float(row["radius_ratio"])
                positions = [limits(row, j*GAP + o["offset_min"]/1440,
                                    (shift+cadence/2)/1440) for j, o in enumerate(obs)]
                if positions[0][3] >= 0 or positions[1][2] <= 0:
                    raise ValueError("The foreground order is uncertain")
                for small_first in ([True, False] if k < 1 else [True]):
                    radii = (k, 1.) if small_first else (1., k)
                    d = [positions[j][1]/radii[j] for j in range(2)]
                    occ = [radii[1-j]/radii[j] for j in range(2)]
                    b = [blocked(z, a) for z, a in zip(d, occ)]
                    if min(b) <= 0:
                        raise ValueError("This geometry has no useful lower bound")
                    factor = 1/b[0] + 1/b[1]
                    rows.append(dict(
                        sector=sector, extra_min=shift, row=idx, series=row["series"], radius_ratio=k,
                        shallow_back="equal" if k == 1 else ("small" if small_first else "large"),
                        d_max_s=d[0], occultor_s=occ[0], blocked_min_s=b[0],
                        d_max_d=d[1], occultor_d=occ[1], blocked_min_d=b[1],
                        pair_max_if_exact=sum(o["loss"]/z for o,z in zip(obs,b)),
                        pair_max_at_one_pct=.01*factor,
                        min_one_drop_if_pair_90pct=.9/factor,
                    ))
            if len(rows) != 40:
                raise ValueError("Expected 40 distinct assignments")
            all_rows.extend(rows)
            worst = max(rows, key=lambda r:r["pair_max_at_one_pct"])
            summary.append(dict(
                sector=sector, extra_min=shift, assignments=len(rows),
                pair_max_if_exact=max(r["pair_max_if_exact"] for r in rows),
                pair_max_at_one_pct=worst["pair_max_at_one_pct"],
                min_one_drop_if_pair_90pct=worst["min_one_drop_if_pair_90pct"],
                weakest_row=worst["row"], weakest_shallow_back=worst["shallow_back"],
                baseline_floor_sum_radii=flank_floor,
            ))
    return all_rows, summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--folder", type=Path, help="Read the source filenames locally instead of MAST")
    parser.add_argument("--shapes", type=Path, default=DEFAULT_SHAPES)
    args = parser.parse_args()
    obs, flanks = [], {}
    for sector in CYCLES:
        rows, flanks[sector] = extract(sector, args.folder)
        obs.extend(rows)
    details, summary = calculate(table(args.shapes), obs, flanks)
    save("observations.csv", obs)
    save("limits.csv", details)
    save("summary.csv", summary)
    for r in summary:
        print(f"Sector {r['sector']:2}   ±{r['extra_min']:2} min   "
              f"pair ≤ {100*r['pair_max_at_one_pct']:.3f}% if both losses ≤ 1%")


if __name__ == "__main__":
    main()
