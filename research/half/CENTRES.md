# Recovering the five earlier times

Zeel Patel, a researcher

The [three public MIT Quick-Look Pipeline light curves](qlp-sources.csv) are for **TIC 232274485**, the bright neighbour B. They measure blended light. This check recovers the previously fitted times under the original cycle assignment. It does not assign either signal to one star or rediscover the period.

| TESS sector | Cycle | QLP flux | Cadence | Shallow BTJD | Deep BTJD |
|---|---:|---|---:|---:|---:|
| 6 | 0 | KSPSAP_FLUX | 30 min | 1483.812364 | 1486.454364 |
| 33 | 36 | KSPSAP_FLUX | 10 min | 2209.449675 | 2212.094338 |
| 87 | 109 | DET_FLUX | 200 s | 3680.882663 | Gap at centre |

The [coverage check](coverage.csv) includes all six predictions. At the expected Sector 87 deep event, the closest usable samples straddle a gap from 1.28 hours before the predicted centre to 4.05 hours after it. All 14 good samples within ±0.0847 day fall before the prediction. We preserve the original omission of that event. The earliest shallow centre relies on only four good samples within the same interval. The [omission test](omitted.csv) examines its influence.

## Replay

From the half directory of a checkout with Python 3.14, run the commands below. The first analysis reads approximately 1 MB of public FITS data from MAST directly into memory. The comparison reads two checked-in CSVs. No private inputs or account are needed.

~~~sh
python -m pip install -r ../december/prf/requirements.txt
python -B historical.py
python -B period_interval.py
python -B check_centres.py
~~~

For an offline run, pass `--fits-dir DIR` to historical.py with the exact three files named `232274485-6-QLP.fits`, `232274485-33-QLP.fits` and `232274485-87-QLP.fits`. Checksums, target, sector and time convention must match. Use the same `--out DIR` on the first two scripts to place new CSVs outside this folder. The first script runs independently with just its manifest and the listed Python dependencies. The second also accepts `--timing-dir DIR` for the two input tables [individual.csv](../december/timing/individual.csv) and [newcenters.csv](../december/timing/newcenters.csv).

## Measurement and checks

[historical.py](historical.py) keeps finite samples with zero quality flags. It uses TIME as delivered, in BJD on the TDB scale minus 2,457,000. For each sector, the loss is 1,000 times one minus the flux divided by the median accepted flux. The time coordinates are centred on reference epochs 1483.80941343 and 1486.45488281 BTJD plus the assigned cycle times 20.15665269 days.

Fit the samples strictly within ±0.42 days by unweighted least squares. The model is a constant plus linear trend and a symmetric trapezoid integrated over a rectangular interval of one median cadence. The [recovered output](historical.csv) records the fitted centre, its signed offset in minutes, full duration d in days, depth in parts per thousand of the blended baseline, ramp length as a fraction of duration, baseline, slope and root mean square residual. The ±0.0847 day count is a coverage diagnostic, not a fitting cut. Printed digits serve reproducibility and do not specify physical precision.

The fitting code never reads the original five reported times. [period_interval.py](period_interval.py) compares the new absolute times and shifts with those values afterwards, allowing one second for numerical differences. This is a software check, not an observational error bar. The [independent integration check](check_centres.py) includes every knot of the piecewise-linear profile and tests two synthetic clock examples.

## Full feasible period difference

With **seven minutes allowed per centre**, the continuous range of deep period minus shallow period is **−7.5193 to +10.5343 seconds**. At the minimum joint allowance of 3.790801 minutes, the range still spans −2.1706 to +4.7831 seconds. These are sensitivity bounds conditional on the same cycle counts. A shared period is feasible in both cases.

Each class has an independent epoch and period. Write its timing shift at cycle n as a + n b, with a in seconds and b in seconds per cycle relative to the reference. A measured offset y gives an interval for a from y − n b − W to y − n b + W at tolerance W. All intervals must intersect, including the 48 alternative reductions per class at cycle 144. Those reductions reuse the same images.

For cycles i < j, bound the slope by subtracting every pair of constraints. The tight lower bound uses the largest offset at j minus the smallest at i minus 2W, divided by j − i. The tight upper bound uses the smallest offset at j minus the largest at i plus 2W, divided by j − i. Within a cycle the full spread must be at most 2W. The December deep spread alone sets the 3.790801-minute floor.

The smallest period difference pairs the lowest deep slope with the highest shallow slope. Reverse these choices for the largest difference. Every intermediate value is feasible by convexity. The [endpoint table](period-interval.csv) supplies a compatible intercept for each slope. Rational arithmetic checks all 101 constraints at each endpoint. A separate linear program checks both extrema using all rows. These bounds do not give a confidence interval or a probability for two sources.

Data come from [MIT QLP at MAST](https://archive.stsci.edu/hlsp/qlp), [dataset DOI](https://doi.org/10.17909/t9-r086-e880). The pipeline references are Huang et al. (2020a, 2020b) and Kunimoto et al. (2021, 2022), linked by MAST.
