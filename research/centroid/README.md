# Where did the red light go?

**Zeel Patel · 27 December 2026 · Exploratory difference astrometry**

The missing light in all three ZTF red exposures is consistent with TIC 232274475. The nearest resolved Gaia neighbour is 5.36 arcsec away, far beyond the scatter in these tests. A source blended into the target remains possible.

| Exposure | East, arcsec | North, arcsec | Distance, arcsec | Range across PSF choices | Range using one baseline |
|---|---:|---:|---:|---:|---:|
| 67145084 | +0.017 | +0.024 | 0.030 | 0.016 to 0.045 | 0.009 to 0.083 |
| 153819401 | -0.035 | +0.048 | 0.059 | 0.041 to 0.083 | 0.031 to 0.125 |
| 286850378 | -0.057 | +0.156 | 0.166 | 0.116 to 0.227 | 0.136 to 0.221 |

The differences are measured relative to the propagated Gaia DR3 position of TIC 232274475, labelled A. Extra digits show the numerical fit. **Allow a few tenths of an arcsecond for practical localization.** The tests below show sensitivity on the order of 0.2 to 0.3 arcsec in r. They offer no formal confidence radius. The last red event had poorer seeing and a smaller fractional loss.

## How to repeat the measurement

Use the frames downloaded by the main script first. Run `python3 localize.py`, then `python3 perturb.py`. Tested with Astropy 8.0.3, NumPy 2.5.5 and SciPy 1.18.1. The script checks the local image digests. The [manifest](sources.csv) records the public NASA/IPAC IRSA URLs and SHA-256 for 25 ZTF science cutouts. Place them in `frames` named by exposure ID followed by `.fits`. The standalone archive includes these files. The Gaia positions and proper motions from the companion finder appear in [stars.csv](stars.csv).

The same 25 science frames underlie the aperture study. This is a spatial check on those observations. It adds no independent dates. The red analysis uses three known events and four reference exposures per event. The green overlap is provided as a secondary check. Baselines are the two closest earlier and two closest later accepted observations in the same filter more than 0.45 day away from either expected dip.

1. Check input hashes and propagate the Gaia DR3 coordinates of A, C and D from epoch 2016.0 using linear proper motion. Use the image WCS to resample 32 arcsec patches with cubic interpolation on a half-arcsecond east and north grid. Estimate sky as the median between 8 and 12 arcsec. Check that each core is finite and below the saturation keyword. The bright aperture target B is excluded.
2. Estimate the point-spread function (PSF) of each exposure by averaging normalized C and D patches with linear edge tapers from 4 to 6 arcsec. Normalize the image by the geometric mean of those two tapered fluxes. The PSFs retain their measured offsets relative to Gaia. No recentering on A or fitting A's flux to the reference occurs.
3. Convolve the event with the reference PSF and the reference with the event PSF. This equalizes the profile and compensates for shifts common to the local field. Subtract event from reference, divide by reference flux inside 6.5 arcsec and average the four normalized differences with equal weight. The expected residual profile is the mean of the pairwise PSF convolutions.
4. Find the maximum positive correlation with that profile within 8 arcsec. Refine the position by fitting amplitude, constant sky and a shift within 1 arcsec of that peak using pixels within 5.5 arcsec. Each NPZ contains the average difference, model PSF and sky offsets. East increases with array column and north with row. The amplitudes diagnose residuals. Use the companion aperture study for photometric depths.

## Ways the result could fail

**PSF and registration.** [Centroids](centroids.csv) repeat the measurement with C alone, D alone and tapered PSF radii of 4 or 6 arcsec. [Reference checks](references.csv) use individual references and omit each in turn. All red single-reference distances are at most 0.221 arcsec. C and D are the Gaia IDs 3122969337669640832 and 3122966451451607168. Their labels match the aperture study.

**Null checks.** In each event group, compare C against D and D against C. Also use each ordinary visit to A as a mock event against the other three ordinary visits. Across 18 red [blank positions](blanks.csv), the largest absolute fixed-position PSF residual is 1.72% of baseline. The largest absolute 6.5 arcsec aperture residual is 6.33%. The actual red event fits have amplitudes 23.6% to 32.6%. The blank statistic is a diagnostic at a fixed location, so it cannot calibrate the significance of a searched maximum.

**Recovery checks.** Artificially dimming the whole sky-subtracted C or D patch yields offsets up to 0.217 arcsec for the six red tests in [controls.csv](controls.csv). Separately, inject a positive missing-light signal with the test star's own tapered profile into each blank, after matching blur. Use the observed fitted amplitude at the center, at an approximate neighbour displacement (-4.643, +2.674 arcsec) and at the opposite displacement. All 54 red [recoveries](injections.csv) are within 0.208 arcsec of their assigned locations. These are correlated tests made from existing images. They do not independently simulate photon noise, colour shifts, unmodelled wings or every possible blend. Green recoveries have errors up to 0.711 arcsec, so red precision must not be carried over to green.

**Limits.** Native pixels span about one arcsecond. Interpolation cannot create new spatial information. The WCS, local PSF transfer from C and D, field-dependent distortion, background structure, colour-dependent refraction, unknown companions and proper-motion extrapolation can introduce systematic shifts. The residuals support a source near A. They cannot identify which unresolved component is responsible or establish a binary orbit.

Data credit goes to the [Zwicky Transient Facility at NASA/IPAC IRSA](https://irsa.ipac.caltech.edu/Missions/ztf.html) and [ESA Gaia and DPAC](https://www.cosmos.esa.int/gaia). The data retain the providers' own terms.
