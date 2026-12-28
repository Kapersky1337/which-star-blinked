# Could two stars look like one?

Zeel Patel, a researcher

[Rotate a pair against the actual scans](../../shape.html) · [Recount the light in the three dips](../strips/README.md) · [Measurements](visits.csv) · [Continuous numerical check](countercheck.md) · [Input requests](sources.csv)

**A static pair separated by 100 to 300 milliarcseconds looks difficult to reconcile with the ordinary Gaia images of TIC 232274475, if each component provides at least 30% of the G light and both have the same normalized image response.** This is a test of that specific configuration. A much tighter pair, a very faint G companion or a changing configuration could escape it. No source has been resolved here.

## What the detector saw

A is Gaia DR4 3122969475108587520. The [field list](field.csv) uses Gaia DR3 positions, colors and astrometry for selection. The actual images come from the [DR4 epoch image archive](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_astrometry/ssec_dm_epoch_image.html). The [local plan](plan.md) and its [digest](planned.txt) were saved before calculating width contrasts. The plan is exploratory and has no external timestamp. Its “class 2” means the field value `g_class=2`, which ESA calls window class 1.

- Of 87 transits, 86 had this class. Require `shape_af=11` throughout. Skip AF1 and use full 18 × 1 sample windows on strips AF2 to AF9 where present, with gate 0, acquisition flags 64, first processing word zero, finite samples and scan angle, and spacing strictly between 58 and 60 mas. At least four strips must pass. This leaves 81 transits.
- Omit the three [previously identified shallow visits](https://kapersky1337.github.io/which-star-blinked/research/motion/trials.csv). The question is how the ordinary image changes with direction. Each comparison must use the same telescope, detector row and strip, with less than three seconds between onboard transit times. Decode the transit identifier as an integer. Avoid spreadsheets that round long identifiers.
- Compare to whichever of C, D and E qualify. Form the median contrast over references per strip, then the median over at least four matched strips per visit. This gives **483 matched target windows in 66 visits**. E dominates the overlap, contributing to 65 visits. C or D contributes to 26. Q had too few matches for a useful comparison and P is bluer. See [coverage](coverage.csv), [control comparisons](matched.csv) and [time and telescope subsets](splits.csv).
- Requiring both processing words clear leaves [65 visits and 454 windows](strict_A.csv). One E transit has a conspicuous extra peak near the edge despite clear flags. Removing that transit from the reference set leaves 66 target visits, since D was also present. The primary scatter changes from 0.00569 to 0.00567. Details are in the [independent implementation log](independent.log).

## What the score means

For each detector window take the natural log of the ratio of Fourier amplitudes 1 and 3. A uniform sky and a common multiplicative flux scale cancel. A broader core generally has a higher score. The ratio need not be monotonic for wide pairs. The same calculation uses amplitudes 1 and 2 or 1 and 4 as checks. All three ratios use the same light.

For two translated copies of one image profile, the ideal change in log ratio for mode m is

    x = π s cos(PA − θ) / (18 p)
    c = 4 q (1 − q)
    change = ½ ln[(1 − c sin² x) / (1 − c sin²(mx))]

Here s is the true angular separation in mas, PA the pair axis east of north modulo 180°, θ the median scan angle and p the median spacing in mas for each visit. The fainter component supplies fraction q of the total ordinary G flux. Swapping the two stars leaves this prediction unchanged. This translation law is idealized for a finite sampled image. Near an amplitude zero the grid calculation floors the denominator at 10⁻¹⁴.

Subtract the prediction from the observed target minus reference contrast. Fit a free constant and report the root mean square of the remaining residuals, giving each visit equal weight. Values are natural log units. The reference scatter about a constant is 0.00333, 0.00569 and 0.00957 for modes 2, 3 and 4 respectively.

The [primary grid](grid_primary.csv) tries 1 through 300 mas at 1 mas intervals, all integer axes from 0° through 179° and q from 0.30 through 0.50 by 0.025. Its lowest mode 3 mismatch anywhere in the 100 to 300 mas range is 0.06497 at 100 mas, 86°, q = 0.30. At 30 mas the best score is 0.00782. A tolerance of 0.05 admits grid points as far out as 88 mas, while 0.10 admits some at 215 mas because of aliasing. Neither tolerance defines a resolution limit. See [sensitivity to assumptions](sensitivity.csv).

## What about a much redder star?

The deeper event was measured in red light. The flagged Gaia G observation at transit 91104105295790861 was 15.05% below the median. Under linear photometry with a reliable baseline and one fading source, the fading source had to supply at least that much G light before this drop. This places **no lower bound** on the other component. Gaia did not observe the deep minimum. The two events could have different causes.

The [additional grid](fractions.csv) tests fixed fractions from 12% to 30% by one percentage point, the measured fraction and a 5% example. At each grid point calculate three residual RMS values and retain the largest. Minimize this worst discrepancy over separations of 100 to 300 mas and orientations. The scaled variant first divides each score by its own observed scatter. These are correlated diagnostics, with no assigned probability.

| Fainter G share | Lowest worst discrepancy | Both flag words clear | Lowest mode 3 alone |
|---|---:|---:|---:|
| 5% | 0.01143 | 0.01185 | 0.00714 |
| 12% | 0.02897 | 0.02923 | 0.01402 |
| 15% | 0.03994 | 0.04040 | 0.01890 |
| 30% | 0.12353 | 0.12369 | 0.06497 |

A [second implementation](countercheck.md) computed the Fourier ratios directly and checked the spaces between grid points by subdivision. With a fixed G split from 15% to 85%, at least one of modes 2 or 3 gives a mismatch greater than 0.025 everywhere from 100 to 300 mas under this model. The calculation uses floating point arithmetic. It gives a numerical bound on the model discrepancy and carries no statistical confidence level.

## A check using real images

The [injection test](injections.csv) uses the 467 strips matched to E in 65 visits. Start from measured A and E profiles, remove the median of the two samples at each end, normalize their sums and estimate centers using the first Fourier phase. Translate zero-padded profiles with cubic splines about the flux-weighted center. Form either A plus a shifted copy of A or A plus a shifted E. Compare each synthetic profile to the original E. Test 360 signed orientations at each listed separation and fraction.

At 100 mas with q = 0.30 the minimum mode 3 scatter was 0.06654 for the A copy and 0.06626 for the E copy. Unmodified A against E gave 0.00669. [Removing the unusual E transit](injections-omit.csv) gives 0.06705 and 0.06677 for the corresponding injections. Shared noise, interpolation and previously truncated profiles limit this test. It tests the expected response. It does not calibrate completeness.

## Limits and next observation

Angles are unevenly sampled, with an 80.26° gap. The model assumes both stars contribute to each retained window with fixed separation and a common normalized response. Variable light shares, different colors and profiles, nonuniform backgrounds, truncation, subpixel sampling, field motion and changes in Gaia’s detection or assignment could alter the pattern. A [phase diagnostic](phase.csv) measures dependence on sampling position for individual windows. The Gaia calibration itself has [documented limits](https://gea.esac.esa.int/archive/documentation/GDR4/Data_processing/chap_cu3ast/sec_cu3ast_epoch_data/ssec_cu3ast_epoch_image.html). A high-resolution image with a measured contrast curve and a time series through an eclipse would test different parts of the ambiguity.

## Replay

Use Python, curl, NumPy and SciPy. Tested with Python 3.14.7, NumPy 2.5.5 and SciPy 1.18.1. Run from this directory in a working copy. The first command downloads the small public ESA files into `inputs/` and checks byte digests. A changed archive response or ordering can trigger a mismatch. Inspect any change before relying on the replay. The last two commands need only the supplied visit tables and NumPy.

```sh
python download.py
python windows.py
python transfer.py
python inject.py
python inject.py --omit
python fractions.py
python check.py
python independent.py .
python envelope.py visits.csv
python envelope.py strict_A.csv
```

## Sources

This work uses observations from the European Space Agency’s [Gaia mission](https://www.cosmos.esa.int/web/gaia), processed by the [Gaia Data Processing and Analysis Consortium](https://www.cosmos.esa.int/web/gaia/dpac/consortium). National institutions, particularly participants in Gaia’s Multilateral Agreement, fund DPAC. The mission and consortium retain their data rights. [Holl and colleagues](https://www.aanda.org/articles/aa/pdf/2023/06/aa45353-22.pdf) discuss scan-angle artifacts. [Marquart](https://arxiv.org/abs/2612.32202) fits empirical profiles to much brighter stars. This analysis is an exploratory, unreviewed application to a particular target.
