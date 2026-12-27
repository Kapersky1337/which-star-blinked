# Does spectroscopy support the clock?

**No reliable orbital motion emerged from this test.** Of 999 date rearrangements, 751 improved the match over a stationary spectrum by at least as much as the actual dates did. Of 999 phase shifts, 729 did as well or better. The absence of a useful signal with this method is compatible with noisy, blended spectra. It cannot disprove a binary.

Zeel Patel · 28 December 2026 IST · Exploratory analysis with computational assistance

## Two different kinds of velocity

[Gaia’s catalog](gaia/) reports +40.21 ± 6.66 km/s for the fainter star A from the combined information in 33 visits. None of the 33 visits has a valid individual velocity. I therefore stopped the planned [point-velocity fit](plan.md). Instead I tested the [epoch spectra](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_spectroscopy/ssec_dm_rvs_epoch_spectrum.html) directly. [This local design](spectra-plan.md) was written before examining the flux arrays. The local plans are records of method choices, without third-party registration.

The [brighter star B](B-fits.csv) gives a useful wavelength check. The strongest match on the 5 km/s grid is a stationary spectrum at +60 km/s. Gaia lists +60.66 ± 0.23 km/s. This comparison uses the same observations. It checks the wavelength convention and leaves open the much harder question of what we could have detected at the flux of A.

## What failed

For [A](A-fits.csv), the 20 km/s width gives a nominal best grid amplitude of +45 km/s, with a shift of +55 km/s. These are **failed fit diagnostics**. The apparent amplitude drops to +20 for a broader profile. Leaving one day out can reverse the sign. The middle line, at 854.44 nm, contributes almost nothing at the joint best grid position. Do not report the maximizing parameters as measured stellar velocities.

- The test uses 29 spectra from 20 barycentric date bins, requiring at least two CCDs, no flagged contamination, no deblended CCDs, and good flux coverage. Allowing deblended CCDs gives 32 spectra. The TESS timing shape predicts only a limited range of velocities on these dates. The largest positive excursion is poorly sampled.
- Use the normalized barycentric grid from 846 to 870 nm, in 0.025 nm intervals. Convert observation times from BJD TCB minus 2,455,197.5 to BJD TDB minus 2,457,000. No further satellite velocity correction is applied. [Gaia’s processing description](https://arxiv.org/abs/2612.05093) explains the spectroscopic products.
- Use absorption lines at 850.04, 854.44 and 866.45 nm. Subtract each local median. Scale by each visit’s robust scatter. For each velocity, sum the inverse-variance-weighted projection on Gaussian profiles in log wavelength. Divide by the square root of the weighted template norm squared. Interpolate projections and norms from a 1 km/s grid. This is a matching score. It does not account for correlated errors or the search over parameters.
- Use the TESS-SPOC 0.85 radius-ratio model in the [existing shape grid](../orbit/shape.csv). Keep all epochs and orbital angles fixed. Search across signed amplitudes from −150 to +150 and offsets from −200 to +200 km/s, both in steps of 5. Compare the squared positive maximum with the best score at zero amplitude. Shift whole clusters of visits sharing a date to another date anchor while preserving their relative times. Separately shift all visits by a common random phase. Neither control count is an independent detection probability.
- [Dropping one date](leave_day.csv), [permuting dates](permuted.csv) and [shifting phases](shifted.csv) use the same model grid. The control script recovers the injected parameters in two synthetic high-signal tests. Those tests check code only.

## Replay

Run in this folder with the [December environment](../december/verify/requirements.txt). The [ESA URLs and SHA-256 hashes](input.csv) identify the two public Gaia DR4 input tables. The tests use the [conditional velocity calculation](../spectra/). ESA archive updates may change the byte-level checks.

```sh
python retrieve.py
python test.py A
python test.py B
python controls.py
```

This work uses data from the European Space Agency mission Gaia processed by the Gaia Data Processing and Analysis Consortium (DPAC). [Gaia acknowledgment](https://www.cosmos.esa.int/web/gaia/dr4) · [Gaia Archive](https://gea.esac.esa.int/archive/).
