# Two dips. The same four pixels.

Zeel Patel · 28 December 2026 IST · Independent, unreviewed analysis with computational assistance

[Interactive data](https://kapersky1337.github.io/which-star-blinked/december.html) · [January observing request](https://kapersky1337.github.io/which-star-blinked/#observe) · [Earlier timing rule](https://github.com/Kapersky1337/which-star-blinked/blob/d81f26f/orbit.pdf)

Both predicted dips appear in the partial public TESS Sector 111 images. The strongest decrease in each 13 × 13 image is on detector pixel (6, 7) in zero-based cutout coordinates. That is the pixel nearest **TIC 232274475** (A). The much brighter **TIC 232274485** (B) lies 32 arcseconds northeast. The data favor a source near A, with room for an unresolved neighbor. They do not establish a unique source, a specific orbit or discovery priority.

The older TESS fit used sectors 6, 33 and 87. I used its published period of 20.15665269 days with cycle number 144 and epochs of 1483.80941343 and 1486.45488281. This gives December 11 and 14, 2026, at 4386.36740079 and 4389.01287017 in BJD TDB minus 2,457,000. The earlier repository version predates retrieval of this cutout. The images already existed. The test is retrospective and was not externally preregistered.

There is evidence for variability in earlier catalogs. [Gaia DR4](https://gea.esac.esa.int/tap-server/tap/sync?request=doQuery&lang=ADQL&format=csv&query=SELECT+%2A+FROM+gaiadr4.vari_gvd_classifier_feature+WHERE+source_id+IN+%283122969475108587520%2C3122969475108584320%29) reports a high general variability score for Gaia source 3122969475108587520. Both TIC identifiers appear in [Kostov et al. Table 2](https://doi.org/10.3847/1538-4365/ade2d8/data1). The question here is which star carries the 20.15665-day pattern and whether the next deep event can be resolved from the ground.

## What changes with the method?

| Measurement | Dec 11 | Dec 14 | Comparison |
|---|---:|---:|---|
| [Four pixels, median losses](systematics/) | 16.31 | 32.04 | Maximum 11.46 in 370 windows with quality zero and field correction |
| [Same box with flagged frames](systematics/) | 16.08 | 32.38 | Maximum 172.42 in 640 windows. Background changes matter |
| [Three by three, average losses](verify/) | 15.53 | 36.00 | Positive loss centroid 0.18 and 0.19 pixel from A |
| [Earlier shape with fixed timing](fixed.csv) | 17.16 | 30.90 | Maximum 2.39 and 2.22 in 217 windows per shape |
| [Detector model with motion and blur](prf/) | 19.61 | 46.18 | Maximum 2.39 in 69 windows |

The values are **electrons per second**. The methods capture different amounts of light and use different windows and baselines. None gives the isolated star’s percentage loss. Every row uses the same data. The controls overlap and the counts have no direct probability interpretation. Tests with artificial signals in the detector model failed in 12 of 552 trials. The nearest exposure to the predicted deeper center is flagged. Exact central brightness is unknown.

The interactive uses the first two rows. Take each pixel’s median over the central ±0.07 day and compare with the line between the two flanking medians. Sum the signed losses in columns 6 and 7 and rows 6 and 7. For the plots, sum those pixels frame by frame, subtract the same line and take medians in 20-minute bins. Each map shows columns 3 to 9 and rows 4 to 9 with a common scale from 0 to 11 electrons per second in each direction and a 0.65 power stretch. The apparent brightening about 3.4 hours before the deep dip coincides with changes around B. No physical interpretation is assigned.

For the fourth row I took the TESS-SPOC shape with radius ratio 0.85 from [the original grid](../orbit/shape.csv). The geometric model is only a template. I knew another reduction had found both dips. The [local analysis note](plan.txt) records these limits. I used Gaussian pixel weights with sigma 0.8 pixel at each catalog position. The fit solves for an amplitude and linear baseline within 0.4 day of each fixed center. The additional fitted shifts are exploratory. The [control table](control.csv) uses the same fixed templates at offsets every 0.04 day with coverage cuts and both events excluded. Event indices 0 and 1 denote the shallow and deep templates.

## Replay

The [MAST TESScut query](https://mast.stsci.edu/tesscut/api/v0.1/astrocut?ra=92.0301168&dec=0.703441&y=13&x=13&units=px&sector=111) returned 8,228 images, camera 1 CCD 4 through December 15, on December 27, 2026 UTC. SHA-256 of the extracted FITS was `62bf1ec4403b98306e62cabfe7bc2aa2ef8fdaff68b3d17eef63573751cf1776`. Archive reprocessing or extra dates can change this result. The [fingerprints](prf/fingerprint.json) describe the numerical arrays used. All data are from NASA TESS through [MAST](https://archive.stsci.edu/missions-and-data/tess). Their providers' terms apply.

From this directory, in a Python 3.14 environment, the following runs without further downloads after installation.

```sh
python -m pip install -r verify/requirements.txt
(cd verify && python verify.py && python project.py)
(cd systematics && python verify.py)
```

For the full-sector comparisons download the partial cutout, unzip it and set FITS to its absolute path. Use the original matching pixels. Run in a working copy. These commands regenerate output files.

```sh
python chartdata.py "$FITS"
python tests.py "$FITS"
(cd systematics && python check.py "$FITS")
(cd prf && python replay.py --cutout "$FITS")
```

The last command also retrieves detector response files. See [the replay notes](prf/) for offline options. To rebuild the interactive using the supplied panels.json, run `npm install` in the repository’s web directory, then `python build.py` from this directory. The result is written to the root as december.html. The standard page needs no installation.
