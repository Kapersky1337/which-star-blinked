# Measurement and verification

**Zeel Patel, a researcher**

## Measurements

The input is a single two-dimensional science image in a local FITS file, optionally with nonzero bad-pixel flags in DQ, QUALITY, MASK, BPM, BADPIX or BADMASK. ERR, ERROR, SIGMA, STDDEV, UNCERT or UNCERTAINTY must represent total per-pixel standard deviations. VAR or VARIANCE gives total variances. Use one error plane at most. Check whether another extension or a separate file holds flags before reduction. The tool does not calibrate, solve, stack, or repair images.

Positions come from [Gaia DR3](https://www.cosmos.esa.int/web/gaia/dr3), [the project field](https://github.com/Kapersky1337/which-star-blinked/tree/main/research/comparisons) and its local sky catalog. A is TIC 232274475. B is TIC 232274485, 32.24 arcseconds away. C and D are the primary references. E provides an independent, bluer check. The code projects ICRS positions after applying linear proper motions from epoch 2016. Ancillary masks lacking proper motions stay fixed. The sky masks use nearby sources through G 19.9 between 6.1 and 20 arcseconds from each marker. Fainter sources and closer blends remain possible.

1. Use the WCS plate scale near A. The implementation requires nearly square pixels, 0.15 to 2.3 arcseconds per pixel. Fit elliptical Gaussian cores to diagnose centroid, width and elongation only. Apply the median displacement of healthy references to every projected center. A and B never set the shift. At least two usable references must register the field.
2. Use a common radius of 1.4 times the median reference FWHM, limited to 2.8 to 4.5 arcseconds. Repeat at 3 and 5 arcseconds. Pixel edges use a 12 by 12 subgrid. Subtract the clipped median sky from 8 to 14 arcseconds after masking catalog neighbors and invalid pixels. The masks exclude the western neighbor of C from the sky. Its wings can still affect the aperture.
3. For fractional weights w and aperture area S, use the sum of w² times the variance plane. When the noise plane is absent, use sky variance times the sum of w² plus net flux divided by gain. Add π S² times the empirical sky variance divided by twice the retained sky pixel count to approximate median-sky uncertainty. The code checks EGAIN or a GAIN comment identifying electrons per count, and uses the lowest reported SATURATE, SATLEVEL, SATURAT or LINLIMIT value unless overridden. Detector linearity can fail earlier. Formal errors omit flat-field correlations, scintillation, atmospheric color effects, blending and calibration bias.
4. ACD is −2.5 log₁₀ of the A flux divided by the geometric mean of C and D. Combine first-order magnitude errors in quadrature, with half weight on each reference. Subtract the January 2 median from the January 3 median. The relative loss is 100 × (1 − 10^(−0.4 Δmag)). The controls share data. They cannot be counted as independent detections.

## Decision rules

A star is flagged for saturation or proximity above 90% of its input limit, bad aperture pixels, missing detector information, low signal-to-noise below 20, an inadequate sky, excessive sky variation, a poor core, elongation above 1.6, FWHM below 1.5 pixels or above 4.7 arcseconds, or an inconsistent center or width. A residual offset above the larger of 0.5 arcsecond or 0.25 times the field FWHM fails the position check. The code requires A, C, D and E for each accepted frame. B is measured separately only where usable. Very bright wings or bleed can still contaminate A. Inspect the cutouts and originals.

The program flags duplicate hashes, overlapping exposures, mismatched dates, duration or filter, and out-of-slot midpoints. It requires at least four clean frames on each date. Any excluded input or more than six frames on a date triggers review when enough clean measurements remain. The same applies to a comparison-pair shift above 0.05 mag, robust scatter above 0.055 mag or span above 0.13 mag, an ACD span above 0.15 mag, aperture sensitivity above 0.04 mag or a fully measured BCD shift above 0.06 mag.

For each night the screening width is the maximum of 0.010 mag, 1.253 times the quadrature sum of formal errors divided by sample size, and 1.253 times the scaled median absolute deviation divided by the square root of sample size. Combine nights in quadrature. The sign label requires at least 0.08 mag and three widths, with each single-reference change larger than 0.05 mag in that direction. These gates are conservative heuristics. The width has no calibrated significance. Small samples and correlated errors preclude a reliable false-alarm probability here.

## Replay the checks

Run with assertions enabled. The optional archive check reads local unmodified [IRSA ZTF](https://irsa.ipac.caltech.edu/Missions/ztf.html) exposure files named by exposure ID from the [source manifest](https://github.com/Kapersky1337/which-star-blinked/blob/main/research/frames/sources.csv).

```sh
shasum -a 256 -c core.sha256
python accept.py
python counterexample.py
python archive.py /path/to/local/ztf
```

Thirteen holdout trials use seeds distinct from development seed 100, with pixel-integrated Moffat stars, noise, changes in seeing and transparency, pointing offsets, detector rotation and saturation. The reducer fits Gaussian cores. Cases also cover faulty comparisons, B alone varying unsaturated, masked pixels, profile changes, centroid shifts, compressed FITS, uncertain gain, missing saturation, malformed inputs, time handling and duplicate exposures. The fixtures are synthetic. No thresholds were changed after running these holdout trials. They cannot establish instrument performance.

The archive test verifies 15 SHA-256 hashes, measures three selected red events versus four references each and rotates each reference against the remaining three. These are previously known episodes. It tests photometry only and bypasses January timing and cadence checks. Detector masks from separate archive products were not applied. B saturated on all three event images. References within each group are reused, so the 12 controls are correlated. The [unresolved-source simulation](counterexample.py) separately tests a failure mode outside the holdout family.

Sources include ESA Gaia and DPAC, ZTF via NASA/IPAC IRSA, and the project’s prior field analysis. The code uses [Astropy FITS and WCS](https://docs.astropy.org/en/stable/wcs/), NumPy and SciPy. All calculations and reports remain local.
