# Can Gaia recover the axis of a close pair?

Zeel Patel, a researcher · 28 December 2026 · Unreviewed study

**A target to check** is TIC 232272476, Gaia DR4 3122969749986493568, at 92.008609°, +0.723863° (ICRS epoch 2017.5). Its measured width contrast has a strong repeating pattern. The fit suggests an axis near 128° east of north, modulo 180°. A two-copy model gives a characteristic scale of roughly 45 milliarcseconds. That is smaller than the 59 milliarcsecond spacing of one along-scan sample. Physical separation, companionship and prior discovery status are all open. The axis is the better target for a follow-up. The angular scale and relative brightness are much less secure.

The star was chosen after seeing unusually high Gaia astrometric residuals. It is **different** from the planned January 3 target TIC 232274475. That observation should distinguish two positions separated by 32 arcseconds. It cannot resolve a 45 milliarcsecond pair.

## Detector inputs

The [ESA DR4 epoch image format](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_astrometry/ssec_dm_epoch_image.html) describes samples along the path of a scanning telescope. Each observed direction compresses a two-dimensional scene into a one-dimensional trace for these stars. Use full, ungated class 2 images, instrument flag checks and same-chip reference matching within three seconds. The details, sky estimator sensitivity, catalogue crossmatches and source identifiers are in [field/README.md](field/README.md). Do not let spreadsheet software round the 19-digit IDs.

## What was fitted

For each 18-sample trace compute its discrete Fourier coefficients F. For m = 2, 3, 4 form

    C(m) = F(m) / |F(1)| × [conj(F(1)) / |F(1)|]^m

A uniform sky affects only the unused zero mode. Multiplying all samples by a constant cancels. Under the ideal periodic shift model the phase ramp from translation cancels too. Divide C for the target by C for its reference. Fit negative natural log modulus and principal phase of that quotient. Take the median across paired strips in each visit. Require at least four matched strips and at least ten usable visits for a target-reference pair.

For a shifted copy contributing fraction q, define the projected phase using separation s, orientation a, scan angle θ and along-scan sampling p in the same angular units as s.

    x = 2π s cos(θ − a) / (18 p)
    H(m) = 1 − q + q exp(−i m x)

Apply the same transformation to H. This assumes identical normalized profiles for both components. Unknown colour response, truncated wings and subpixel sampling can break the cancellation. Each mode gets a constant nuisance offset for amplitude and a separate offset for phase. Minimize a soft L1 loss from eight starts with scales 0.003, 0.006 and 0.010 for both kinds of measurements. These weights are numerical choices, not a noise model. The fit does not yield valid formal error bars. Phase is a signed detector statistic. Only the axis modulo 180° is reported. No assignment of the brighter component to one end of the line is justified.

Each reference supplies one fit. Take the mean direction after doubling the angles and halve it again. Report the median fitted scale and flux fraction with the range across reference stars. Five reference fits to one target are correlated.

## Checks that could have failed

- For X, the four acceptable references give model scales of 44.1, 45.4, 45.5 and 56.0 mas. Fitted light fractions range from 0.17 to 0.42. The angle range is 125.9° to 130.6°. [Per-reference results](locked/nearby-fit.csv).
- [Reversing the trial direction](locked/phase-test.csv) preserves the model widths but reverses its phase asymmetry. For X against E, withholding scans nearly along the 128° axis on each side in turn, the fitted direction beats its reversal in 26 of 27 held-out visits and a training-median constant in 20 of 27. The same reversal check for A versus E gives 10 of 26. The direction was first chosen with knowledge of the whole series. Training sets overlap, the samples are correlated, and the comparison is retrospective.
- Among [35 comparison stars](locked/comparison-controls.csv), fitted scales alone ranged from 24 to 126 mas. Most fits put little light in the second copy. One, US804-C, is a caution. A model gave 45 mas and a fraction near 0.40, but individual references ranged from 25 to 45 mas. No one verified that the comparison stars are single. They were selected for good catalogue fits. These tests cannot estimate a discovery rate or give a false-positive probability.
- For X, a conventional unweighted full-window second moment can swing almost 90° with sky estimator. A central weight gives more stable axes. The [field note](field/README.md) also documents a suspect comparison exposure. The complex fit excludes it. The 77-visit twofold pattern in the page uses the original sample.
- The extra comparison between model and catalogue uses Gaia’s image-fit harmonic phase without rotating it. See [the baseline plan](locked/baseline-plan.md). The two approaches use some of the same photons. Neither catalogue fit quality nor the absence of a non-single-star solution establishes that an object is single.

## Prior work and limitations

[Marquart, 2026](https://arxiv.org/abs/2612.32202) describes measuring close pairs from DR4 epoch images with empirical line profiles for a much brighter sample. [Holl et al.](https://www.aanda.org/articles/aa/pdf/2023/06/aa45353-22.pdf) discuss scan-angle effects. [ESA](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_all--source_catalogues/ssec_dm_all_source_astrometry.html) explains why a catalogue harmonic may correspond to different axes. This work claims neither a first use of Gaia for close pairs nor an independently confirmed companion.

A convincing follow-up would report a resolved separation, position angle, contrast, observing epoch, filter and uncertainties, or an injection-calibrated contrast limit if no source is detected. An isolated spectrum or an extra observation with an ordinary seeing-limited camera would not resolve this question.

This is independent, unreviewed research with computational assistance. It uses data from the European Space Agency's [Gaia mission](https://www.cosmos.esa.int/web/gaia), processed by the [Gaia Data Processing and Analysis Consortium](https://www.cosmos.esa.int/web/gaia/dpac/consortium), funded by national institutions participating in the Gaia Multilateral Agreement. All data providers retain their rights. The public package includes derived measurements and the source query URLs. Original image samples are excluded.
