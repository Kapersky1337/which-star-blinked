# Where did the light disappear?

Zeel Patel, a researcher · 28 December 2026 · Exploratory analysis

**Four images on three nights place the missing light near TIC 232274475, star A.** On November 6 the telescope looked twice, two hours apart. The star looked faint both before and after the predicted center. Neither image measured the center itself.

| Midpoint in UTC | Exposure | Band | Hours from predicted center | East, arcsec | North, arcsec | Offset, arcsec | Fitted deficit | Native pixel check |
|---|---|---|---:|---:|---:|---:|---:|---:|
| 2022 Dec 24 06:48:30 | 218328350 | r | +1.34 | −0.009 | −0.016 | 0.018 | 22.7% | 24.1% |
| 2025 Nov 6 08:09:34 | 323133980 | g | −0.85 | +0.083 | +0.022 | 0.086 | 33.7% | 33.4% |
| 2025 Nov 6 10:09:51 | 323142333 | g | +1.15 | −0.008 | −0.028 | 0.029 | 29.9% | 31.8% |
| 2026 Feb 15 04:53:58 | 333220396 | g | +1.08 | −0.008 | −0.045 | 0.046 | 29.8% | 31.5% |

[Measured offsets](primary.csv) · [Times and seeing](times.csv) · [Second reduction](native.csv) · [Analysis plan](PLAN.md)

The fitted points land close to A. They are measured locations with **no formal error bars**. The nearest other listed [Gaia DR3 source](https://kapersky1337.github.io/which-star-blinked/research/comparisons/neighbors.csv) is 5.36 arcsec away. The brighter star B is 32.23 arcsec away and saturated in these exposures. An unresolved neighbor of A could still be responsible. The measurements favor a real change close to A, with no identification of the varying component or proof of an orbit.

## The December exception

The standard four-star measurement could not use the 2022 image. D's center is barely inside the left edge, at x = 0.54 in zero-based pixels. The image still contains A, C and E. For all five images in that field, I used C and E to set the brightness scale and match the point spread function. Substituting C or E alone and adding or substituting F all preserve a deficit near A. E and F are bluer. The red reference dates span October 2022 to October 2023. A shift between seasons could affect the result. This check does not restore the missing four-star measurement.

## How much could the fit move?

- In [48 fits](centroids.csv) with different comparison stars and profile radii, the peak stayed within 0.149 arcsec of A. In [32 fits](references.csv) using a single ordinary visit or dropping one, it stayed within 0.105 arcsec. Changing the brightness scale and fitting method changes estimated amplitudes. The table gives approximate missing fractions relative to ordinary visits, without attempting to infer full depth.
- The same search on [comparison stars and ordinary visits to A](blanks.csv) gave a maximum positive fitted amplitude of 5.81% of ordinary light. At the fixed catalog position, allowing either sign, the largest absolute residual was 3.38%. The largest absolute aperture sum was 9.37%. The 31 rows cover 27 distinct checks because November shares a reference set. These tests sample local errors. They do not measure a false alarm rate.
- Adding artificial deficits to these patches gave [93 recovery tests](injections.csv). I placed signals at the center, 4.644 arcsec west and 2.684 arcsec north toward the nearest listed Gaia neighbor, and at the opposite offset. The largest position error was 0.308 arcsec. This measures sensitivity under the tested conditions. It cannot guarantee that precision on sky. The signals use measured profiles and add no new photon noise.
- An [independent fit on the native pixels](native.py) puts the inferred missing-light photocenter within 0.126 arcsec of A in all twelve fits. The corresponding [control measurements](native_nulls.csv) change by at most 9.21% in absolute value. Both methods use the same images and comparison stars. Their agreement checks the measurement technique.

## From image to position

The [source list](sources.csv) fixes four candidate exposures and twelve comparison exposures from the [ZTF image search](../contrast/select_images.py). Each candidate has four comparison images with the same filter, field, CCD and quadrant. The two November candidates share four. Every listed FITS header and archive row has zero image infobits. All comparisons are over 10.8 hours from both predicted centers. The candidates were known from timing and initial aperture checks before this analysis.

The [clock verification](verify.py) adds half a 30 second exposure to the UTC header date, converts at Palomar to barycentric TDB at A and subtracts 2457000. It uses the earlier TESS period 20.15665269 days with centers 1486.45488281 and 1483.80941343. Positive hours mean after the nearest predicted center of the specified kind. No new timing fit was made.

1. [Cross-convolution](cross.py) adapts the [earlier difference analysis](https://kapersky1337.github.io/which-star-blinked/research/centroid/). Propagate [Gaia positions](stars.csv) from 2016.0 by proper motion. Sample 0.5 arcsec steps through each image's sky coordinates, subtract the median sky between 8 and 12 arcsec and taper control profiles from 4 to 6 arcsec. Use C and D for green, C and E for red. Normalize by the geometric mean of the control fluxes.
2. Convolve each image with the other image's mean normalized control profile. Subtract the candidate from the ordinary image and divide by ordinary light inside 6.5 arcsec. Average four differences equally. Search for the largest positive profile correlation within 8 arcsec, then fit the profile, sky and shift within one arcsec per axis of that peak. The final fitted position can leave the initial search disk. The candidate centroids did not. Control stars never supply their own matching profiles in the blank tests.
3. The native check fits an elliptical Moffat profile plus tilted background separately to each star's original pixel values inside 5.5 arcsec. The table uses exponent 3.5 with 2.5 and 5 as sensitivity tests. Normalize the fitted flux by the geometric mean of the control fluxes. Subtract the mean control position error from each centroid. The estimated location is the ordinary mean of flux times position minus the candidate's flux times position, divided by the corresponding flux difference. This diagnostic approximates a light centroid with a fitted profile. A close blend can bias it. [Individual fits](native_fits.csv)
4. Detector pixels span about one arcsecond. Interpolation adds no spatial information. Image quality, sky estimation, scattered light from B, local distortion, atmospheric color shifts and motion errors can affect both methods. The earliest November visit has airmass 1.676, higher than its comparison visits. Fainter F has a cataloged neighbor about 7.5 arcsec away. Several tests reuse the same controls.

## Replay

Run in this folder with the [listed versions](requirements.txt). Place the 16 FITS cutouts from the exact public URLs in [sources.csv](sources.csv) in the sibling folder `../contrast/cutouts/` with exposure IDs as filenames, for example `218328350.fits`. The companion image search already uses this convention. The scripts check SHA-256, exposure IDs, instrument settings and registration. No downloads are made by the analysis scripts.

```sh
python -B checks.py
python -B native.py
python -B verify.py
```

Each exposure's NPZ output contains 65 by 65 grids named baseline, event, difference, template, east and north, plus scalar step. The central sample is row 32, column 32. East increases with column and north with row. Samples span −16 to +16 arcsec in 0.5 arcsec steps. Baseline sums to one inside 6.5 arcsec. Positive difference means light missing from the event. Maps use fractions of that ordinary light per grid cell. Profiles are matched within each event. Seeing varies across events. Use the central 24 arcsec square for display to reduce edge effects.

Data from the [Zwicky Transient Facility at NASA/IPAC IRSA](https://irsa.ipac.caltech.edu/Missions/ztf.html) and [ESA Gaia and DPAC](https://www.cosmos.esa.int/web/gaia/dr3). Stellar coordinates and motions come from the [Gaia field table](https://kapersky1337.github.io/which-star-blinked/research/gaia.csv). This analysis used computational assistance.
