# Can you hide a star?

Zeel Patel · 28 December 2026 · [Rotate a hypothetical blend](https://kapersky1337.github.io/which-star-blinked/hide.html)

In three Gaia visits to TIC 232274475 the G flux was 5.6% to 15.0% below its median. The measured positions were ordinary for this star. At each epoch, between 21 and 37 of 76 comparison visits showed an absolute position error at least as large. This gives a useful test of a displaced source of the lost light, with a substantial blind spot.

## A measurement with a direction

The TESS timing model predicts shallow minima at BJD TDB 2458483.80941343 plus integer multiples of 20.15665269 days. Within ±0.08470 day of these centers, Gaia sampled two cycles in three visits. They are the three faintest of 85 valid G measurements. No Gaia point sampled the equivalent deep windows. This is an archival analysis. The photometric result was known before this positional check. See the [local plan](plan.md).

| Gaia transit | Cycle | G loss | Accepted detectors | Along-scan angle | Position residual | Alternate fit |
|---|---:|---:|---:|---:|---:|---:|
| 37602977353233257 | −60 | 11.25% | 9 | −142.88° | +0.135 mas | +0.155 mas |
| 91104105295790861 | −12 | 15.05% | 8 | +47.01° | +0.071 mas | +0.048 mas |
| 91108197548619110 | −12 | 5.59% | 9 | +46.74° | +0.100 mas | +0.085 mas |

The outlier flag needs care. In the three visits, 9 of 9, 8 of 8 and 3 of 9 G detector readings carry bit 7 in the photometry processing field. [ESA’s flag definition](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_photometry/ssec_dm_epoch_photometry.html) says these samples were excluded from the source mean but kept in the individual visit measurements. Dropping all flagged visits would remove all three and could erase genuine variability. In contrast, Gaia accepted all 26 corresponding finite astrometric-field measurements for its position solution. None of those three astrometry rows carries a blend or multiple-peak flag. Photometry and astrometry come from the same mission and their errors can be related.

[The separate color check](../color/) finds the bright neighbor in Gaia’s crowding records for two of the three blue and red pairs. Those flags concern the color detectors. The remaining pair cannot establish a change in color.

## From motion to a test of blending

Start at the center of light outside the dip. A source at angular vector **d** loses a fraction **f** of the *total* light. With a linear centroid, the remaining center moves by **−d f / (1 − f)**. The model predicts a signed shift along a scan at angle θ of −r cos(φ − θ) f / (1 − f), where φ is the direction east of north and r is the distance from the original photocenter. This is different from the separation between the two physical stars.

The interactive fixes r at five milliarcseconds (mas) purely for illustration. At φ = 44° the predicted shifts are +0.629, −0.884 and −0.296 mas, and the largest absolute disagreement is 0.956 mas. At φ = 314° the predictions are +0.076, +0.046 and +0.014 mas. The largest disagreement falls to 0.086 mas. [All 360 directions](angles.csv).

The three axes are just 37.12°, 47.01° and 46.74° modulo 180°. The matrix with rows −f/(1−f) × (sin θ, cos θ) has a singular-value ratio of 12.49. Most information lies along position angle 43.89° modulo 180°. A perpendicular offset is poorly constrained. There is no circular exclusion radius. No displaced source is detected.

## Analysis

* [Gaia DR4 epoch astrometry](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_astrometry/ssec_dm_epoch_astrometry.html) reports along-scan positions in a local tangent plane. The five fit columns are sin θ, cos θ, along-scan parallax factor, t sin θ and t cos θ. Here t is the barycentric time in Julian years relative to J2017.5 TCB. Positions are relative to the catalog tangent point. [ESA’s model](https://gea.esac.esa.int/archive/documentation/GDR4/Data_processing/chap_cu3ast/sec_cu3ast_epoch_data/ssec_cu3ast_epoch_astrom.html) describes the underlying measurements. This simplified fit tests residuals, with no claim of a replacement catalog solution.
* Use AF1 to AF9, at least five accepted detectors per visit. Take the median of their positions and average the fit columns per visit. Remove all measurements within 0.5 day of any event visit. Fit the 76 remaining visits with equal starting weights and a soft L1 loss with 0.15 mas scale. The fit gives parallax 0.919 mas and proper motions −2.098 and −6.407 mas per year. The corresponding catalog proper motions are −2.074 and −6.395. These values are for comparison.
* Predict each comparison position again with its own ±0.5 day neighborhood withheld, keeping the event groups out. Residual scatter is 0.117 mas by scaled median absolute deviation. The 95th percentile of absolute residuals is 0.217 mas. Gray bands use this empirical distance around each observation. There is no joint confidence level. The measurements can be correlated and the star can be harder to center when fainter.
* The alternate fit in the table works directly on 671 reference detector positions, using inverse variance weighting and ordinary least squares. It recovers the photometric selection from magnitudes and converts times using Astropy. [Sensitivity checks](trials.csv) vary the aggregation, include unused finite positions, and perturb the effective wavenumber on the dip visits by ±0.02 inverse micrometers using the supplied color derivatives. This last choice is illustrative. The star can change color in eclipse. Orbital motion, changes in relative position between epochs, chromatic calibration and nonlinear image fitting could invalidate the fixed blend model.
* [A](A-visits.csv) denotes Gaia DR4 3122969475108587520. Bright [B](B-visits.csv) is 3122969475108584320. The [field control](C-visits.csv), 3122969337669640832, has mean G near 16.0. All six control-star visits occur within two seconds of a test observation. Their maximum absolute residuals are 0.040 and 0.135 mas respectively. The two visible stars A and B are separated by 32 arcseconds. The five-mas experiment represents an unresolved source near A.
* Neither a common binary, a measured eccentricity nor any connection between the two kinds of dips follows from these positions. New time series on both dates could distinguish A from B.

## Replay

From this folder use the [research environment](../requirements.txt), Python 3.14 and curl. The [source manifest](sources.csv) specifies ESA DataLink URLs and expected SHA-256 digests. Keep transit identifiers as strings.

```sh
python fetch.py
python move.py
python verify.py
```

The [photometry data model](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_photometry/ssec_dm_epoch_photometry.html) uses BJD TCB relative to JD 2455197.5. Convert once to TDB. The astrometric observation time instead needs the published barycentric correction. Both are in nanoseconds for that product. The cross-check matches by transit ID and compares times.

This work uses data from the European Space Agency's [Gaia](https://www.cosmos.esa.int/web/gaia) mission processed by the [Gaia Data Processing and Analysis Consortium](https://www.cosmos.esa.int/web/gaia/dpac/consortium), funded by national institutions participating in the Gaia Multilateral Agreement. All source data retain their original terms. Independent, unreviewed analysis with computational assistance.
