# Which star will be fainter on January 3?

Zeel Patel, a researcher · December 31, 2026 · Prospective observing plan

**Prediction.** On January 3, 2027, near 15:56 UTC, the aperture centered on TIC 232274475 (A) will be fainter relative to its comparison stars than it was at the same UTC on January 2. A lies 32″ southwest of the much brighter TIC 232274485 (B). A separate shallow event is predicted near January 1 at 00:26 UTC. All dates and times below are UTC.

[Identify A through E](https://kapersky1337.github.io/which-star-blinked/five.html) · [Archived Palomar images](https://kapersky1337.github.io/which-star-blinked/twice.html) · [December TESS check](../december/) · [Timing uncertainty](../december/timing/)

This dated plan and code are a public record of the choices made before January. They are not a journal registration. The archival searches were exploratory. December test images informed quality checks. No January observations enter this version.

## The primary comparison

Use all delivered individual frames from the matched red visits at **15:49 to 16:04 on January 2 and 3**. Each visit requests six 75 s exposures. Choose by UTC exposure midpoint, including the endpoints. Require the same camera, binning, readout mode and Sloan r′ filter. Retain the original files privately and account for every expected exposure, including gaps, exclusions and failed visits. No re-centering the interval on a low point and no replacing a failed primary test with another telescope.

1. Before inspecting A’s flux, record the camera settings, verified linearity limit in image units, calibration, pixel flags, gain or total variance plane, time convention and filter mapping. A saturation threshold alone does not demonstrate linearity. If the metadata cannot support a quantitative comparison, report an inconclusive result, even if the code returns a direction.
2. Use the [fixed aperture procedure](METHODS.md) with the [field list](field.csv). For each frame compute A minus the mean of C and D in magnitudes. Subtract the January 2 median from the January 3 median. A positive difference means less light. Convert to relative loss as 100 × (1 − 10^(−0.4 Δmag)).
3. Require four or more clean exposures per visit. Apply [all fixed gates](reduce.py), including the three comparison pairs, repeated aperture sizes and any excluded frames. The predicted direction requires Δmag at least 0.08 and at least three times the screening width, with changes above 0.05 mag relative to each of C, D and E individually. This is a decision rule. The width is not a calibrated standard error.
4. Report the signed contrast, per-visit counts and time span, comparison changes, aperture sensitivity, and whether B was measurable. List every reason for review. Check the bright-star halo, blank-sky gradients, detector position, orientation, seeing and both visits split in half. Repeat after omitting each frame once. If any leave-one-out median contrast changes sign or the field indicates contamination, retain the original classification in the record and flag the interpretation for review. Never promote a failed screen by removing an inconvenient exposure.

| Screen | Report |
|---|---|
| FAINTER | Relative fading in the A aperture, subject to instrument and field checks |
| BRIGHTER | A change opposite to the prediction |
| NO_CLEAR_CHANGE | No directional change met the rule in these windows |
| REVIEW | A control failed or an input requires inspection |
| NO_READOUT | Insufficient qualified data |

A pair of visits yields one contrast. The exposures, apertures and comparisons share errors. Neither visit measures a proven out-of-eclipse baseline. A flat comparison cannot exclude a dip outside the window. If B saturates or lacks usable short frames, its behavior stays unknown. Where B can be measured, report its contrast and uncertainty separately.

## Other observations

Keep every camera and filter separate. The following secondary comparisons use exposures lying wholly within the listed windows. They cannot replace the primary pair. Report data outside these windows as exploratory time series with their original timestamps. Include null and contrary results. Obtain permission and settle credit before releasing any participant’s material.

| Test | Comparison |
|---|---|
| Shallow event | December 31, 20:35 to 20:55 against January 1, 00:16 to 00:36. Check the air mass and any detector flip. |
| Shallow event at twilight | January 1, 00:45 to 01:05 minus 04:20 to 04:50. Subtract the same early-minus-late contrast on January 4 when available. A missing control leaves an exploratory comparison. |
| Deep recovery | January 3, 16:30 to 16:40 against 18:00 to 18:10, or 18:00 to 18:10 against 20:20 to 20:30 on a separate instrument. Later light should be brighter if the predicted recovery is captured. |

A second site tests whether a result survives a different instrument on the same night. A later cycle tests recurrence. A [simulated unresolved source](counterexample.json) 0.30″ from a constant A produced 29.27% apparent fading and passed the screen. Even an excellent detection could therefore leave the actual source unresolved.

The [spectroscopic prediction](../spectra/) is distinct. Two sets of absorption lines changing separation and order between phases would favor orbital motion. A single apparent velocity or a single spectrum cannot determine an orbit. The existing [Gaia test](../rv/) was inconclusive.

## Reproduce the checks

In a Python 3.14 environment, from this directory, run the commands below. Compare the output with the [synthetic tests](synthetic-results.json) and [blend test](counterexample.json). The optional [archival test](archive-results.json) checks 15 earlier Palomar images. See [methods](METHODS.md) for its inputs.

~~~sh
python -m pip install -r requirements.txt
shasum -a 256 -c core.sha256
python -B accept.py
python -B counterexample.py
~~~

The code and analysis benefited from computational and AI assistance. Sources include NASA TESS via MAST, ZTF via NASA/IPAC IRSA and ESA Gaia/DPAC. [Kostov et al. Table 2](https://doi.org/10.3847/1538-4365/ade2d8/data1) already lists both targets. No priority claim is made.
