# Which comparisons should I use?

**TIC 232274475 · Zeel Patel · December 28, 2026**

Use C and D from the [field guide](https://kapersky1337.github.io/which-star-blinked/guide.pdf) for a red sequence. Check each separately. D has the cleanest surroundings. C has a neighbor just 9.65 arcsec west. Exclude that neighbor from C's aperture and sky annulus. If the field permits, also measure **E** at 92.00816954°, +0.71613288°, Gaia DR3 3122969646907281536. It lies about 79 arcsec west and 46 arcsec north of A.

Make three plots against time. Show A minus C, A minus D, and C minus D. Compare each to its own baseline outside the dip that night. A change in the third plot calls for checking seeing, sky subtraction, saturation and the E measurement. Save the individual measurements and flags, including any anomalous frames.

## What the archive can support

Across the public ZTF observations available on December 27 UTC, both comparisons were measured on the same exposure as A in every clean red frame. For each of the three large excursions, the target still dims against **each of C, D and E**. The table gives the change in A minus each comparison, in magnitudes. Positive means A became fainter relative to the comparison.

| UTC date | Exposure | C | D | E | Mean of C and D |
|---|---|---:|---:|---:|---:|
| 2018-11-03 | 67145084 | 0.410 | 0.391 | 0.398 | 0.400 |
| 2021-03-19 | 153819401 | 0.456 | 0.447 | 0.438 | 0.452 |
| 2024-11-08 | 286850378 | 0.294 | 0.330 | 0.283 | 0.312 |

On the third exposure D was 0.031 mag brighter than its own median. Choosing one reference changes the estimated depth. The sign of all three dips survives. [Individual measurements](dips.csv)

| Filter | C accepted / all | D accepted / all | Common exposures | Scatter of C minus D | 95th percentile of absolute residual | Residual above 0.05 mag in either direction |
|---|---:|---:|---:|---:|---:|---:|
| r | 382 / 430 | 381 / 431 | 376 | 0.0138 | 0.0290 | 2 |
| g | 370 / 426 | 366 / 424 | 363 | 0.0189 | 0.0441 | 13 |

The largest absolute C minus D residuals were 0.067 mag in r and 0.122 mag in g. The archive is sparse. In the target's field, only four pairs of clean r visits and no pairs of clean g visits were 1 to 6 hours apart with C, D and E present. The data cannot establish continuous stability through an eclipse.

In field 409, the median pairwise slope for C minus D was −0.00126 mag per year over 7.54 years in r. C minus E shifted at a similar rate, while D minus E changed by +0.00012 mag per year. Calibration, seeing and source variability remain possible explanations. Set a new baseline each night. [By year and field](annual.csv) · [Slope checks](drift.csv)

## Is E worth adding?

Using the same 322 clean red frames, including the dips, A minus the mean of C and D has robust scatter 0.0164 mag. Adding E gives 0.0147. The 95th percentile of the absolute residual increases from 0.0320 to 0.0340 mag. E is useful as an independent check. There is no clear reason to replace the two charted references. E is bluer, so inspect trends with airmass. These comparisons are retrospective and include the target's own variation. [Matched comparison sets](performance.csv)

| Star | PS1 r | PS1 g minus r | Nearest other Gaia DR3 source | Its G |
|---|---:|---:|---:|---:|
| A | 15.569 | 0.782 | 5.36 arcsec | unavailable |
| C | 15.980 | 0.814 | 9.65 arcsec | 18.38 |
| D | 16.024 | 0.847 | 24.22 arcsec | 20.11 |
| E | 15.532 | 0.555 | 11.65 arcsec | 18.02 |

[Gaia and Pan-STARRS matches](neighbors.csv) use catalogue positions. At C, the western source has Pan-STARRS r = 18.41. Another Gaia star lies 10.8 arcsec away. No second primary, best-detection Pan-STARRS stacked source was found within 8 arcsec of C, D or E. Weaker catalogue entries exist. Unresolved companions and seeing-dependent contamination remain possible. Check your image.

## Reproduce

Run `python3 examine.py` in this directory with Python 3.10 or later. The script verifies all eleven input hashes before computing the [paired measurements](matched.csv), [source checks](stars.csv), [pair statistics](pairs.csv) and other tables. The [archive](archive/) includes the exact requests, dates and SHA-256 hashes beside each CSV. Optional `python3 refresh.py` compares the live responses to those files. Ordering or a later data release can change the bytes.

- I requested all light curves in a 2 arcsec cone around each [Gaia DR3 position](field.csv) from [ZTF at NASA/IPAC IRSA](https://irsa.ipac.caltech.edu/docs/program_interface/ztf_lightcurve_api.html). [C](https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves?POS=CIRCLE+92.01692360149984+0.693595088565117+0.000555555556&FORMAT=csv) and [D](https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves?POS=CIRCLE+92.0568070749922+0.6956591794351316+0.000555555556&FORMAT=csv) each yielded two object IDs per band, in fields 409 and 1454. Retained astrometric positions are within 0.55 arcsec of the catalogue positions. The available observations span March 2018 to October 2025.
- I used catflags equal to zero, kept all remaining measurements and required the same filter, exposure ID, MJD and field in each pair. The script rejects duplicates. No interpolation or clipping was applied. Scatter is 1.4826 times the median absolute deviation. For each event I subtracted each star's median across the same 322 red exposures, then took differences. Reference means are unweighted in magnitude space.
- [ESA Gaia DR3 and DPAC via IRSA](archive/IRGAIA.json) and [Pan-STARRS DR2 via MAST](archive/PS1.json) supply the crowding checks. The PS1 neighbor column uses a positive mean r magnitude and at least three detections. [C](archive/Cstack.json), [D](archive/Dstack.json) and [E](archive/Estack.json) have separate stack queries. All archived measurements retain their providers' terms. This exploratory check used computational assistance.
