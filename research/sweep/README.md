# Does the period come back if the search has to find it?

Zeel Patel · December 28, 2026 · [Interactive comparison](https://kapersky1337.github.io/which-star-blinked/rewind.html)

The strongest ASAS-SN peak on TIC 232274475 falls near **20.157 days** in two reductions of overlapping images. The peak on the brighter neighbor falls elsewhere. The period and phase search uses no TESS dates or period. I already knew the TESS result and had inspected these archival data at the predicted dates. This is a retrospective check of a known candidate. It cannot measure a blind discovery rate.

## The search

The [local design](PLAN.md) specifies 2 to 60 days and three widths. Start with the [ASAS-SN paired flux series](../skypatrol/) and the same quality filters on both stars, including negative fluxes. Combine close exposures using the median in each field, band and camera with successive gaps at most 20 minutes. Keep at least 20 visits per group. Subtract the group median, divide by 1.4826 times the group median absolute deviation, and clip at ±5 scaled units. Give every visit equal weight.

Run [Astropy BoxLeastSquares](https://docs.astropy.org/en/stable/timeseries/bls.html) in fast likelihood mode, testing all phases on its binned time grid. The step in log period is 0.025 day divided by the span of the visits. The nominal widths 0.12, 0.17 and 0.24 days are represented on the 0.012 day phase grid as 0.120, 0.168 and 0.240 days. Each series has **739,841** trial periods. Adjacent periods overlap heavily. This is a search score and does not measure statistical significance.

| Reduction | Visits | Highest peak on faint A | Highest on bright B | A next distinct peak |
|---|---:|---:|---:|---:|
| Difference flux | 1,694 | 20.156595 to 20.156873 d | 2.000635 d | 40.314148 d |
| Aperture flux | 1,564 | 20.156695 to 20.156880 d | 47.196205 d | 40.313055 d |

The two series are sensitivity checks on the same survey. In each one the winning box contains 13 visits in 13 cycles. A wider [fixed window around the TESS ephemeris](../skypatrol/) has 15 sampled cycles. Both searches omit the sampled cycles +34 and +67. The two counts answer different questions. Sampling gaps, daily aliases, blending, correlated noise and the runner-up near twice the period still matter. Neither product shows whether the shallower signal shares an orbit with the deeper one.

The [maxima](maxima.csv) include every tie within 1e-8 in power. Four subtraction periods and three aperture periods tie. Within each reduction, all tied solutions select the same 13 visits. Each representative fold also passes a direct check that its score equals half the count in the box times the squared difference of the means. The [peaks table](peaks.csv) retains one representative per frequency interval of one inverse baseline around already selected peaks, plus the strongest result within three hours of accumulated drift from the TESS period. The latter is a comparison made after the full search. [Chart data](chart.csv) give the maximum in each of 1,200 consecutive blocks of trial periods.

## What this means for January 3

At the next deep event, the ASAS-SN tied fits place the box centers 32.7 to 58.5 minutes later than the TESS estimate. The winning box is only 2.88 hours wide, and it need not be centered on the physical minimum. Neither this width nor the spread of ties is a timing error estimate. Keep the planned **13:55 to 17:55 UTC** minimum search and obtain a longer baseline if possible. The 15:56 UTC center is still the TESS prediction.

### The same visits allow different times

I tried two additional periods and phases after the search. For each one, center a box on January 3 at the stated offset from the TESS prediction, then step back by whole periods. Take visits within 0.060 day of each center.

| Period | January 3 offset | Difference score | Aperture score |
|---|---:|---:|---:|
| 20.15650 d | +9 min | 73.45157256 | 80.49762465 |
| 20.15695 d | +60 min | 73.45157256 | 80.49762465 |

Both boxes select exactly the same 13 visits as every winning grid fit in each reduction. The centers differ by 51 minutes with no change in score. These two examples illustrate a limitation of sparse sampling. They give no confidence interval or estimate of the physical minimum. [Check both folds](exact_fold.py) with `python exact_fold.py` after the Sky Patrol replay and period search.

## Removing the most recent years

An [additional test](more.md) repeats the search using only data through 2023, then folds later visits at those winning periods with no phase adjustment. The peak remains at 20.1573 to 20.1576 days. The winners include only one to four later visits per trial fit. All selected visits are below their group medians, but the subsets overlap and the second period of time is sparsely sampled. [All six tied fits](split.csv). The cut was chosen after the complete archive was inspected.

## Replay

Use Python 3.14 and the [pinned dependencies](../requirements.txt). First run the [Sky Patrol replay](../skypatrol/) in its own folder. From this folder run the following.

```sh
python sweep.py
python earlier.py
python verify_sweep.py
```

These scripts use the sibling Sky Patrol replay and cache. The searches can take several minutes. The floating-point ordering of ties can vary by platform. Periods, widths and epochs are in days. Epochs are BJD TDB minus 2457000. Phase offsets are in hours. Bright-star maxima are controls, with no physical interpretation assigned to their periods.

[ASAS-SN Sky Patrol V3](https://asassn-v3.ifa.hawaii.edu/docs/citation.html), Shappee, Kochanek, Stanek et al., in preparation, [Kochanek et al. 2017](https://doi.org/10.1088/1538-3873/aa80d9), [Shappee et al. 2014](https://doi.org/10.1088/0004-637X/788/1/48). See the [releases, funding credits and source identifiers](../skypatrol/#sources-and-credit). Independent analysis with computational assistance.
