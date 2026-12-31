# The dip that didn’t happen

Zeel Patel, a researcher · 31 December 2026 · Retrospective, unreviewed

[Try both measurements and both timing models](https://kapersky1337.github.io/which-star-blinked/half.html) · [Earlier detector tests](../december/prf/) · [Dated January rules](https://github.com/Kapersky1337/which-star-blinked/tree/4b21e0e9ce3b615a4d102bfc8b0789ff5ebf345b/research/january)

The proposed 20.15665269-day clock has two unequal dips, 2.64546938 days apart. Two different objections to a single eccentric binary warrant different tests.

## Would the deep event repeat twice as often?

An unchanged eclipse repeating every 10.078326345 days would put a copy of the December 14 event on December 4. Subtract half the period from BTJD 4389.01287017 to get **4378.934543825**. BTJD is BJD on the TDB scale minus 2,457,000. There are 61 good TESS samples inside ±0.0847 day at the test time, including a sample 0.2 minutes from its centre. The longest gap between samples inside the interval is 13.3 minutes. The analogous earlier shallow event has no usable test.

| December 2026 | Good before / in / after | Fixed A | Fixed B | A with motion and width terms | Square |
|---|---:|---:|---:|---:|---:|
| 4, half-period test | 71 / 61 / 71 | −1.42 | +1.51 | +0.29 | +0.09 |
| 11, shallow | 71 / 61 / 71 | +22.04 | +0.13 | +19.61 | +16.61 |
| 14, deep | 71 / 60 / 72 | +45.75 | −0.64 | +46.18 | +36.05 |

Numbers are mean losses in electrons per second. Negative means brighter. Each column measures the same exposures differently. The square loses part of the star’s light and mixes sources. Compare dates within columns. A is TIC 232274475, 32.2 arcseconds southwest of B, TIC 232274485.

1. [Primary extraction](half.py) uses the previous [two-source detector fit](../december/prf/model.py). Require finite 13 × 13 images, finite times and quality zero. Subtract the central mean from the predicted baseline fitted per pixel using both flanks 0.16 to 0.36 days away. Fit the two registered response patterns plus a plane within three pixels of the midpoint. The positions of A and B stay fixed after registration.
2. [Sensitivity check](stress.csv) shifts each centre from −60 to +60 minutes in ten-minute steps, with half-widths 0.055 and 0.0847 day and fit radii 2.5, 3 and 3.5 pixels. Keep configurations with at least 55 samples per flank and 40 inside. At the wider half-width all 39 settings are available at each of the three centres. Across both widths the 54 available December 4 fits range from −1.49 to approximately −0.06 e⁻/s at A. The 57 December 14 fits span 37.94 to 55.67. The largest loss among [53 overlapping off-event checks](controls.csv) is 7.77. Those checks exclude centres within 0.72 day of the three test times and do not give an independent false-alarm rate.
3. [Alternative extractions](motion.py) use a 3.5-pixel fit with two derivatives of B’s response and a broader response minus the original. The separate 3 × 3 square is centred at column 6, row 7, zero based. Subtract the per-exposure median at radius ≥4.5 pixels before fitting the time baseline. The independent square in [aperture.py](aperture.py) instead estimates sky on the difference image. Its losses are 0.19, 16.51 and 35.31 e⁻/s. An idealized injected deficit verifies signs and component ordering. It uses the fitted response for injection and recovery.
4. The [per-exposure series](robust-deep.csv) retains a strong bright excursion about 3.38 h before the deep event. In the 3.5-pixel fit its apparent loss changes from −188.3 to −18.8 e⁻/s after the extra terms. It lies outside the nominal central and baseline intervals but enters the early baseline at shifts of +30, +40, +50 and +60 minutes. [Removing it](excursion.py) changes [18 of the 171 fits](excursion.csv) by up to 1.3721 e⁻/s. The other two dates are unaffected. Its cause is unresolved. The chart averages 30-minute bins over ±8 h. The displayed mean uses all qualifying samples in the exact central interval before binning.

A recurring deep dip of comparable shape and size on the simple half-period clock is hard to reconcile with these data. This test does not exclude all shorter periods, alternating event depths, timing changes or blended stars. The timing and control choices here were made retrospectively.

## Could the dips belong to two clocks?

Keep the assigned cycles 0, 36, 109 and 144. Take the [five earlier fitted centres](../december/timing/individual.csv) and [48 paired reductions](../december/timing/newcenters.csv) of two more centres. The five historical times use blended MIT QLP light curves at B. Each dip class has its own intercept. Work in seconds relative to the two earlier epochs, BTJD 1483.80941343 and 1486.45488281, and period 20.15665269 days.

For a fixed deep-minus-shallow period difference, minimize the largest absolute discrepancy across the five historical times and **all** alternative reductions at cycle 144. One pair of linear ephemerides must fit every reduction simultaneously. The different reductions are correlated measurements of the same photons.

| Difference | Smallest maximum error | Without first shallow event |
|---:|---:|---:|
| 0 s | 3.791 min | 3.791 min |
| +10 s | 6.679 min | 6.448 min |

The spread of the December deep reductions alone forces a minimum worst discrepancy of 3.791 minutes. A shared period attains that floor. A pair at 20.15657635 and 20.15669209 days illustrates an alternative with a ten-second difference. These fits compare timing alone. They do not assert that two physical binaries would fit the images, or estimate how likely such a coincidence is.

The earliest shallow event has roughly 30-minute cadence. [Omitting this event](omitted.csv) tests its influence. In a separate sensitivity analysis, fitting the 48 paired reductions one at a time, all 48 admit a shared period with three minutes per centre. This looser criterion allows different clocks for each reduction. [Wider tolerances](sensitivity.csv) show why there is no precise measured period difference here.

[Linear programming](witness.py) gives [201 fits](profile.csv) in quarter-second steps. [Independent check](verify.py) eliminates each intercept by pairwise subtraction. For a proposed slope the least possible worst residual in either group is half the range of its residuals. The upper envelope of the signed pair differences is piecewise linear, so it suffices to evaluate the intersections. [Separate calculation](clocks.py) also checks fitted intervals by constructing feasible intercepts. Timing tolerances are sensitivity assumptions. No January observation entered these tests.

[Recover all five earlier times from archival light curves](CENTRES.md). At a tolerance of seven minutes per centre, the full feasible range of deep period minus shallow period is **−7.52 to +10.53 seconds**. This is a constraint given the cycle assignments and reductions, not a statistical uncertainty. The December analysis uses TESSCut times as supplied. [Field and target timing corrections can differ](https://iopscience.iop.org/article/10.3847/1538-3881/ac09f1). The period difference is per cycle, whereas a timestamp offset affects an individual exposure.

## Replay

Use a fresh checkout with Python 3.14 and the [December dependencies](../december/prf/requirements.txt). Run from this directory with assertions enabled. The historical replay reads about 1 MB of public data from MAST. The grid calculations starting at clocks.py use checked-in timing tables. For the image analysis, the December replay retrieves the [NASA TESSCut](https://mast.stsci.edu/tesscut/api/v0.1/astrocut?ra=92.0301168&dec=0.703441&y=13&x=13&units=px&sector=111) and four mission response models. If you already have the original FITS, set TESS111 to its absolute path and pass that same path with the cutout option to the December replay.

~~~sh
python -m pip install -r ../december/prf/requirements.txt
python -B historical.py
python -B period_interval.py
python -B check_centres.py
python clocks.py
python witness.py
python verify.py
python ../december/prf/replay.py
sh replay.sh
python -B excursion.py
~~~

The December 31 download had 8,228 cadences. Time, quality, flux and registered positions matched all four [December fingerprints](../december/prf/fingerprint.json) despite a different container checksum. A changed archive fails the full replay deliberately. [Chart source](../../web/half/) builds with the dependencies in [web](../../web/package.json) and the local build.py. The CSVs remain available for checking the chart without re-fetching images.

NASA TESS data were accessed through MAST. See [MIT Quick-Look Pipeline citations](https://archive.stsci.edu/hlsp/qlp), [TESSCut](https://mast.stsci.edu/tesscut/), and [Kostov et al. screening entries](https://doi.org/10.3847/1538-4365/ade2d8/data1). Computational and AI assistance supported code, analysis and writing. No priority claim.
