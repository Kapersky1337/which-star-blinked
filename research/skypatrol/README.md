# The same dip reaches back to 2015

**ASAS-SN measured less light near TIC 232274475 in 14 of the 15 sampled deep-eclipse windows**, relative to the usual flux for the camera, field and filter. The earliest window was 11 September 2015. The exception was 14 September 2022, cycle +67. Dates here use the barycentric calendar.

Zeel Patel · 28 December 2026 IST · Exploratory check with computational assistance

## What the archive supports

The two ASAS-SN products use overlapping images. They test sensitivity to processing and **cannot be counted as two independent surveys**. Each cycle gets one vote, regardless of the number of exposures. Positive losses mean dimming. Values are median changes in millijanskys, not estimates of the intrinsic depth.

| Processing | Baseline | Exposures | Cycles with less light | Median loss (mJy) | Median range omitting one cycle (mJy) |
| --- | --- | ---: | ---: | ---: | ---: |
| Aperture | Camera | 44 | 14 of 15 | 0.393 | 0.389 to 0.398 |
| Subtraction | Camera | 42 | 14 of 15 | 0.326 | 0.323 to 0.330 |
| Aperture | Nearby dates on both sides | 15 | 5 of 5 | 0.411 | 0.330 to 0.435 |
| Subtraction | Nearby dates on both sides | 17 | 6 of 6 | 0.255 | 0.216 to 0.294 |

**The original pre-2018 test is inconclusive.** Only two predicted deep events had paired data, 11 September 2015 and 7 January 2017. Only the latter had nearby comparison dates on both sides, below the planned minimum of three cycles. The table uses the full archive. An earlier look at this survey used a rounded clock and detection-only magnitudes. The [local plan](plan.md) fixed the refined timing and cuts before the flux reanalysis. The [additional checks](sensitivity.md) came after the aperture result.

For the deep event, only two shifted windows in each comparison tied or exceeded the measured loss with at least as many cycles. All were ties within two grid steps of the original phase. The camera comparisons had 289 eligible shifts for aperture and 417 for subtraction. The local comparisons had 807 and 779. The overlapping shifts reuse observations. These counts are **not a false-alarm probability**.

## What could still be wrong

- At the shallower event, the target's local loss was +0.014 mJy in aperture photometry and −0.010 mJy in subtraction. This test does not establish a second dip at A.
- The much brighter neighbor B showed an unexpected local loss at that shallow phase. The aperture result was +1.663 mJy over four cycles, with zero of 910 eligible shifts as large. Its camera-baseline result fell to +0.142 mJy, with 337 of 977 shifts as large. Subtraction gave +1.878 mJy locally and +0.850 mJy against camera medians. Sparse local baselines and shared systematics matter. This observation alone cannot assign either event to either star.
- The pixel scale is 8 arcseconds. A and B are 32.24 arcseconds apart, with aperture radii of 8 and 24 arcseconds. Seeing and PSF wings can transfer light between them. B had no comparable repeat at the deep phase across both products. A separate faint comparison C, 59.26 arcseconds from A, was below its camera median in 9 of 15 aperture cycles and 7 of 15 subtraction cycles.
- Restricting the aperture pairs to zero quality bits left 13 of 14 deep cycles below their camera baselines. Seventeen out of the original 44 deep-window aperture exposures at A were marked detections. Keeping detections alone selects by brightness. [Sky Patrol explains this bias](https://asassn-v3.ifa.hawaii.edu/docs/light-curves.html#faint).

## Reproduce

Use Python 3.14 with NumPy 2.5.5 and Astropy 8.0.3. Run in this folder.

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install numpy==2.5.5 astropy==8.0.3
python replay.py
python verify.py
```

The first script downloads six public CSVs to a local cache and checks source identity, units, release, science fields and duplicate exposure identifiers. No account is needed. The [manifest](inputs.csv) lists the original endpoints, BJD cutoffs and SHA-256 digests. Live curves can grow. Rows after each last recorded BJD are ignored. A change to a retained measurement stops the replay. Both commands accept `--cache PATH` to use preserved files named A-red.csv, B-red.csv, C-red.csv, A-sub.csv, B-sub.csv and C-sub.csv.

[Cycle table](cycles.csv) · [Summary and control counts](summary.csv). Repeated rows reflect overlapping samples and baseline choices. Use target A, era all and mask 0x617 for the full results. In the CSVs, red means the reduced-image product, not a color. The second script independently rebuilds dates, matches, cuts, event windows and leave-one-cycle-out ranges from the downloads with Python's standard library.

## Method

1. Use Sky Patrol V3 stars [A](https://asassn-v3.ifa.hawaii.edu/v3/stars/49010994/lc?format=csv) (TIC 232274475), [B](https://asassn-v3.ifa.hawaii.edu/v3/stars/49010995/lc?format=csv) (TIC 232274485) and [C](https://asassn-v3.ifa.hawaii.edu/v3/stars/49010992/lc?format=csv). Match each tested target to B by camera, field, band and image number, allowing a maximum timestamp difference of three seconds. The 60 arcsecond cone contained no additional bright comparison satisfying the separation cut.
2. Read BJD TDB directly. Subtract 2457000 once. Centers are 1486.45488281 and 1483.80941343 plus integer multiples of 20.15665269 days. Use ±0.08470 days. The early sample ends at BJD 2458119.5. Calendar labels are the first sampled BJD TDB date in each window, not local observing dates.
3. Require finite signed fluxes and finite positive errors on both stars. Retain nondetections. Reject [Q5 bits](https://asassn-v3.ifa.hawaii.edu/docs/flags.html) under 0x617. Subtraction stores only bits 0 to 5 and additionally requires good_image equal to 1. Use groups of 20 or more paired exposures per camera, field and band. Pool V and g residuals only after subtracting their separate baselines.
4. Use each group's median flux or a local median from the same group at 0.20 to 7 days on either side of the predicted center. Exclude both event windows from local references and require at least one exposure on each side. Take the median loss within each cycle, then across cycles. A sensitivity column adjusts the target residual by the bright neighbor's residual, using the median pairwise slope among eight equal-count bins of B within each group.
5. Move both windows together by 1 to 999 thousandths of the period. Recompute baselines and compare only shifts with at least the observed number of usable cycles. Counts ending in ge mean at least as large a median loss. Blank cells indicate unavailable measurements or uncomputed checks.

## Sources and credit

[ASAS-SN Sky Patrol V3 citation guidance](https://asassn-v3.ifa.hawaii.edu/docs/citation.html) · Shappee, Kochanek, Stanek et al., Sky Patrol V1.5 and V3, in preparation · [Kochanek et al. 2017](https://doi.org/10.1088/1538-3873/aa80d9) · [Shappee et al. 2014](https://doi.org/10.1088/0004-637X/788/1/48).

Reduced release 85548276addd484b, serve ID 59a069d24cd114b7. Subtraction release 545c5a6c6a4598b7, serve ID 323dcb2d955c0a18. [Full release IDs](inputs.csv) · [Survey documentation](https://asassn-v3.ifa.hawaii.edu/docs/data-stars.html) · [Public API](https://asassn-v3.ifa.hawaii.edu/docs/api.html).

ASAS-SN credits the Moore Foundation (GBMF5490 and GBMF10501), the Sloan Foundation (G-2021-14192 and G-2026-79678) and the US National Science Foundation (AST-2407205). Survey measurements retain the provider's terms. This folder distributes original code, notes and derived statistics only.
