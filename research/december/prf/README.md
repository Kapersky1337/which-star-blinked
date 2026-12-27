# Two dips, one patch of sky

Zeel Patel · 27 December 2026 UTC · Independent analysis with computational assistance

**The missing light falls closer to the faint star A in both preselected windows.** A is TIC 232274475. B is the brighter TIC 232274485, about 1.54 detector pixels away. This supports the proposed source assignment. A closer unresolved blend is still possible. These data do not establish an orbit or identify either stellar component.

![Two TESS difference images and their fitted centers](two-dips.svg)

| Fixed window | Center in BTJD | Good samples before, inside, after | Signed centroid distance to A / B, pixels | Fitted distance to A / B, pixels |
|---|---|---|---|---|
| Shallow | 4386.36740079 | 71, 61, 71 | 0.096 / 1.461 | 0.098 / 1.502 |
| Deep | 4389.01287017 | 71, 60, 72 | 0.039 / 1.506 | 0.049 / 1.577 |

## Measurement

The [local plan](plan.md) was saved before this analysis read the cutout. It was not independently preregistered. This is a cross-check of the same Sector 111 exposures used in the companion analysis. The timing rule is cycle 144 of the earlier 20.15665269-day clock. Time here is the TESSCut TIME column as supplied, BJD TDB minus 2,457,000. The times were never recentered on the observed dips.

1. For finite frames with zero quality flags, fit a line per pixel using both flanks 0.16 to 0.36 day away. Take predicted minus observed flux averaged within ±0.0847 day of each center. Subtract the spatial median beyond 4.5 pixels from the midpoint. Compute [centroids](moments.csv) within 3 pixels of the midpoint. Both signed and positive-only variants, all three radii and both time widths favor A.
2. Use the [mission response files](source.csv) and their 9 × 9 subpixel sampling. Bilinear interpolation across four camera 1, CCD 4 reference sites gives a common response. Cubic interpolation shifts it inside the image. Fit the mean baseline with two profiles, a common translation and a tilted sky plane. The fitted translations are 0.024 and 0.039 pixel. Fit each difference image first with both stars fixed, then with one freely positioned source starting midway between A and B. The table shows the free position after subtracting the baseline translation. All [72 fit variants](prffits.csv), including unregistered and broadened profiles and a 44-column calibration sensitivity test, favor A. These variants share the data.
3. Fixed-position fits give losses at A of 22.04 and 45.75 electrons per second. The fitted losses at B are 0.13 and −0.64. An [exploratory check](sensitivity.csv) allows B's amplitude, pointing and blur to vary in a 3.5-pixel aperture. The corresponding losses at A are 19.61 and 46.18. Do not interpret these counts as undiluted percentages.

## How far to trust it

The [control design](controls.md) was set after examining the two event images. In [69 overlapping off-event windows](nulls.csv), the largest apparent loss at A was 7.77 electrons per second with the baseline model. At B one control reached 31.94. With the full pointing and blur check the largest off-event loss at A was 2.39.

In [552 injections](injections.csv), the free fit selected the wrong side of the midpoint or a nonpositive loss 12 times. Ten failures were at 20 electrons per second and two at 45. The 12 nonoverlapping windows gave two failures in 96 tests. These trials reuse images and model families. They do not give independent probabilities or a false-alarm rate. The fitted distances in the table are **not astrometric uncertainties**. At 20 electrons per second the 95th percentile distance for injections at A was 0.85 pixel. At 45 it was 0.12 pixel. Pointing, focus and model mismatch remain important.

## Replay

Use a fresh working copy. This command downloads [the 13 × 13 TESSCut](https://mast.stsci.edu/tesscut/api/v0.1/astrocut?ra=92.0301168&dec=0.703441&y=13&x=13&units=px&sector=111) and the four reference files to inputs, checks the data and regenerates the CSV outputs and chart.

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python replay.py
```

With a matching extracted cutout, use `python replay.py --cutout /path/to/astrocut.fits`. Add `--offline` when the four response files are already in inputs. The code checks [numerical fingerprints](fingerprint.json) instead of a service-generated archive name. Updated mission data may change those digests. [Local plan checksum](frozen.txt) and [control checksum](control-freeze.txt) are records of the files used here, not third-party timestamps.

The source data come from NASA TESS, accessed via [MAST TESSCut](https://mast.stsci.edu/tesscut/). See the [MAST response-function guide](https://spacetelescope.github.io/mast_notebooks/notebooks/TESS/interm_tess_prf_retrieve/interm_tess_prf_retrieve.html) and the [camera 1, CCD 4 model directory](https://archive.stsci.edu/missions/tess/models/prf_fitsfiles/start_s0004/cam1_ccd4/). Archive products retain their providers’ terms.
