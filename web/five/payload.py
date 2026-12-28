"""Project the archival science samples onto a north-up tangent grid for a finder."""

import base64
import csv
import hashlib
import json
import sys
import urllib.request
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import map_coordinates

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "research/five"
URL = "https://irsa.ipac.caltech.edu/ibe/data/ztf/products/sci/2024/1025/420509/ztf_20241025420509_000409_zr_c15_o_q2_sciimg.fits?center=92.03255,0.70510&size=252arcsec&gzip=false"
SHA = "935bcc5c4ff1737ecb0f41226af03f9daac8f1de98e0a8a7bc7c676a7ef733d5"


def export():
    path = Path(sys.argv[1]) if len(sys.argv) > 1 else DATA / "285442050.fits"
    if not path.exists():
        if len(sys.argv) > 1:
            raise FileNotFoundError(path)
        path.write_bytes(urllib.request.urlopen(URL, timeout=60).read())
    assert hashlib.sha256(path.read_bytes()).hexdigest() == SHA
    field = list(csv.DictReader((DATA / "stars.csv").open()))
    arr, h = fits.getdata(path, header=True)
    assert int(h["EXPID"]) == 285442050
    world = WCS(h)
    north = WCS(naxis=2)
    north.wcs.crpix = [114, 114]
    north.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    north.wcs.crval = [float(field[0][k]) for k in ["ra_deg", "dec_deg"]]
    north.wcs.cdelt = [-1 / 3600, -1 / 3600]
    yy, xx = np.indices((227, 227))
    x, y = world.all_world2pix(*north.all_pix2world(xx, yy, 0), 0)
    values = map_coordinates(arr, [y, x], order=1, cval=np.nan)
    assert np.isfinite(values).all()
    med = float(np.median(values))
    scale = 1.4826 * float(np.median(np.abs(values - med)))
    plot = np.clip(47 * np.arcsinh((values - med) / (5 * scale)), 0, 255).astype(
        "uint8"
    )
    regions = (ROOT / "field.reg").read_text().rstrip() + "\n"
    for row in field:
        coord = [[float(row[k]) for k in ["ra_deg", "dec_deg"]]]
        ax, ay = north.all_world2pix(coord, 0)[0]
        row.update(x=round(ax - 113, 4), y=round(ay - 113, 4))
        assert np.hypot(row["x"], row["y"]) < 101
        i, j = round(ax), round(ay)
        offset = plot[j - 2 : j + 3, i - 2 : i + 3]
        assert offset.max() > 90
        print(row["label"], row["x"], row["y"], offset.max())
    e = field[-1]
    assert e["label"] == "E"
    regions += f"""circle({float(e["ra_deg"]):.8f},{float(e["dec_deg"]):.8f},4") # color=cyan text={{E Sky check}}\n"""
    (ROOT / "five.reg").write_text(regions)
    return json.dumps(
        {"field": field, "pixels": base64.b64encode(plot.tobytes()).decode()},
        separators=(",", ":"),
    )
