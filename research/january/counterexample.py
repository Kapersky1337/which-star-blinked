"""Known limitation. An unresolved artificial companion can drive a strong apparent dip."""

import json
import math
import tempfile
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS

from photometry import HERE
from reduce import assess, run
from synthetic import pair


def exercise_blend():
    seed = 582335
    rng = np.random.default_rng(42063)
    with tempfile.TemporaryDirectory(dir=HERE) as folder:
        files = pair(Path(folder), seed, depth=0, fwhm=(2.75, 2.75))
        null = assess(run(files))
        assert null["screen"] == "NO_CLEAR_CHANGE"
        for path in files[:6]:
            # Add a made-up companion on night 1 only, 0.30 arcsec east of stable A.
            # Estimate the synthetic star's center and brightness before the injection.
            with fits.open(path, mode="update") as hdus:
                data = hdus[0].data
                w = WCS(hdus[0].header)
                a, east = w.all_world2pix(
                    [[92.0301165, 0.7034401], [92.0301165 + 0.30 / 3600, 0.7034401]], 0
                )
                scale = 0.94
                y, x = np.mgrid[: data.shape[0], : data.shape[1]]
                d = scale * np.hypot(x - a[0], y - a[1])
                sky = np.median(data[(d > 7) & (d < 13)])
                source = np.where(d < 5.5, data - sky, 0.0)
                cx, cy = np.array(
                    [np.average(x, weights=source), np.average(y, weights=source)]
                ) + (east - a)
                alpha = 2.75 / (2 * scale * math.sqrt(2 ** (1 / 3.6) - 1))
                companion = (1 + ((x - cx) ** 2 + (y - cy) ** 2) / alpha**2) ** -3.6
                data += (
                    rng.poisson(1.4 * 0.44 * source.sum() * companion / companion.sum())
                    / 1.4
                )
        rows = run(files)
        test = assess(rows)
        assert test["screen"] == "FAINTER"
        assert test["accepted"] == [6, 6]
        return {
            "fixture": "Simulated unresolved source only. No real companion is asserted.",
            "A_intrinsic_loss_percent": 0,
            "companion_offset_arcsec": 0.30,
            "without_companion_apparent_loss_percent": round(
                null["series"]["ACD"]["loss_percent"], 3
            ),
            "with_companion_apparent_loss_percent": round(
                test["series"]["ACD"]["loss_percent"], 3
            ),
            "largest_A_centroid_residual_arcsec": round(
                max(s["A"]["residual_arcsec"] for _, s, _ in rows), 3
            ),
            "screen": test["screen"],
            "meaning": "The A aperture varies relative to the field. These data alone cannot identify which unresolved light source varied.",
        }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions must be enabled")
    print(json.dumps(exercise_blend(), indent=2))
