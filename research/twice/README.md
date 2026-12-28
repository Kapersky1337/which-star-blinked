# Two hours apart

Zeel Patel, a researcher · December 28, 2026 · Unreviewed analysis with computational assistance

[Compare the pictures](https://kapersky1337.github.io/which-star-blinked/twice.html) · [Image sources](localize/sources.csv) · [All timing matches](clock/selected.csv) · [Measurements](contrast/depths.csv)

**On November 6, 2025 the Zwicky Transient Facility at Palomar caught TIC 232274475 about a third fainter than usual on both sides of a predicted minimum.** Five cycles later, on February 15, 2026, a third green exposure showed a similar drop. All three exposures were outside the earlier 634-point light curve. They share a survey, a target and a timing hypothesis. Two were taken on the same night. They do not measure the duration of a continuous fade.

| Date and nominal midpoint in UTC | Minutes from predicted center | Band | Relative loss against C, D and E | Using each neighbor separately | Fitted loss in difference image |
|---|---:|:---:|---:|---:|---:|
| 2025 Nov 6 at 08:09:34 | −51 | g | 33.2% | 32.7 to 34.8% | 33.7% |
| 2025 Nov 6 at 10:09:51 | +69 | g | 30.6% | 30.4 to 32.1% | 29.9% |
| 2026 Feb 15 at 04:53:58 | +65 | g | 31.4% | 30.1 to 32.2% | 29.8% |
| 2022 Dec 24 at 06:48:30 | +80 | r | Unavailable | 23.2% vs C, 22.9% vs E | 22.7% |

The earlier red exposure has D at the edge of the quadrant, 0.54 pixels from the first pixel center. It fails the four-star test. The partial check against two available stars is useful, and is kept separate. The bright star B saturates in all four images. None of the images establish what B did. A source unresolved inside A is still possible.

## Which frames were selected?

I retrieved [image metadata from IRSA](https://irsa.ipac.caltech.edu/ibe/search/ztf/products/sci?POS=92.0301165%2C0.7034401&ct=csv) at A and compared all 1,072 exposure IDs with the [earlier series](contrast/times.csv). Of 438 additional frames, eight fall within 0.0847 days of a predicted deep center. No extra exposure falls in the equivalent shallow window. The rule uses 20.15665269 days and centers at 1486.45488281 and 1483.80941343 in BJD TDB minus 2457000. These are retrospective timing tests. The period comes from TESS, and the field had already been studied. The [local plan](contrast/PLAN.md) was written after the earlier catalog work and before review of the additional images. This page covers the predicted-window analysis. It makes no claim about a false-alarm rate across the broader red survey.

The [independent timing calculation](clock/) tested header conventions, clock shifts and alternative fits. The old catalog contains exposure starts and earlier phase offsets. This analysis recomputes every offset from the nominal exposure midpoint. Using shutter times instead changes the selected times by about a second. The eight extra exposures survive all 96 timing refits. One older exposure only barely enters the window and can slip out.

I excluded four of the eight additional matches for nonzero archive image flags. They are 115517097, 333214878, 333223706 and 335225758. The [archive table](contrast/point.csv) can contain more flags than the FITS header. The four remaining exposures and 12 comparison frames all have zero image flags in both places. The comparison frames are the nearest two before and after each candidate, in the same field and band, more than 0.45 day from both types of predicted center. The November pair shares all four references.

## Where was the missing light?

Use the [four field positions](contrast/field.csv) A, C, D and E, with nearby resolved neighbors masked in the sky estimate. The [photometry code](contrast/photometry.py) uses Gaia positions propagated to each visit and a common registration shift from comparison stars. Circular aperture radius is 1.4 times the median comparison width, bounded between 2.8 and 4.5 arcsec. Subtract local median sky in a masked 8 to 14 arcsec annulus. Check 3 and 5 arcsec radii separately. Reject saturated cores, suspect pixels, poor image profiles and low signal. Published measurements include the [ZTF pixel masks](https://irsa.ipac.caltech.edu/data/ZTF/docs/ztf_pipelines_deliverables.pdf#page=78), using bit template 6141 to allow only detection bits 1 and 11. The [test](contrast/screen.py) also reruns the apertures without those mask planes. The primary stars in the green comparison have no bad pixels within six arcseconds.

For each green exposure divide three times A’s net counts by the sum of C, D and E. Report the percentage loss relative to the median of that ratio in the four reference frames. For individual stars subtract the median magnitude difference, then convert that change to a fractional flux loss. The comparison pairs shift by at most 3.7% in those three visits. The tests reuse measurements. Their spread describes choices of control and aperture and gives no formal confidence interval.

A [second measurement](localize/) matches the image blur before differencing. The main fits locate the missing light within 0.1 arcsec of A. Tests with simulated fades show offsets as large as 0.31 arcsec. A separate fit on the original pixels checks sensitivity to the image processing. The maps in the replay show 24 arcsec around A with north up and east left. The panels share an inverse hyperbolic sine stretch with a common scale in normalized flux units. Negative values are violet. The positive residual is green. Smoothing and display colors help show the result. All measurements use the numerical arrays.

## Replay

Use Python 3.14 with the [image dependencies](contrast/requirements.txt) and [timing dependencies](clock/requirements.txt). From this folder run the following commands. The download step verifies the 32 exact hash matches locally if the files are already present. Otherwise it retrieves them from IRSA. Archive metadata can change, so the original selection uses a frozen snapshot.

```sh
(cd clock && python -B clock.py)
(cd contrast && python -B select_images.py && python -B download.py && python -B screen.py && python -B verify.py)
(cd localize && python -B checks.py && python -B native.py && python -B verify.py)
```

To regenerate the interactive page install the dependencies from the web directory with npm install. Run python -B build.py from web/twice after the analysis. The page embeds derived numerical maps and requires no network for its controls.

Data from the [Zwicky Transient Facility](https://www.ztf.caltech.edu/ztf-public-releases.html) at Palomar via [NASA/IPAC IRSA](https://irsa.ipac.caltech.edu/Missions/ztf.html), [ESA Gaia and DPAC](https://www.cosmos.esa.int/web/gaia/dr3), and [NASA TESS via MAST](https://archive.stsci.edu/missions-and-data/tess). Original archive data retain their providers’ terms.
