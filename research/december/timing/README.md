# If you have only an hour

A short visit is most useful around **15:20 to 16:30 UTC on January 3, 2027**, together with a matching reference outside the eclipse. A flat series near the bottom alone is ambiguous. If possible, obtain another series before 10:25 or after 21:25 UTC, or on a neighboring night with the same filter and comparisons, while the target is visible. Check the [finder and exposure plan](../../../guide.pdf) and record the exposure midpoints in UTC.

## Sensitivity to timing errors

These are planning examples. Assume the 20.15665-day recurrence keeps a constant period, with separate epochs for the shallower and deeper event and one period error shared by both. Use the historical [five fitted QLP centers](individual.csv) and the full range of shifts from 48 reductions of each new December event. Give each center a further symmetric allowance. Then minimize and maximize the predicted January 3 center subject to all those constraints. The [table](constraints.csv) gives scenarios from 7.2 to 72 minutes per measurement. The period limits are shifts relative to the old clock, in seconds.

With an illustrative allowance of 0.02 day (28.8 minutes), the admissible interval contracts from roughly 14:22 to 17:15 to roughly 15:20 to 16:27 UTC. The deep events alone give almost the same answer. With 0.05 day (72 minutes), the updated interval widens to 14:36 to 17:11. The error allowances are hypothetical. The interval has no probabilistic interpretation. Timing variations, wrong cycle assignments, a wrong event pairing or a different source can defeat this calculation. Keep 13:55 to 17:55 UTC for the minimum search if possible.

These are minimum times. The deep event itself lasts about 5.3 to 6 hours in the December trapezoid fits. The broader 10:25 to 21:25 UTC collaboration window allows for the wings, drift and comparison light.

## Replay

Run `python constraints.py` here with the [December dependencies](../verify/requirements.txt) installed. This uses the stored [December fits](newcenters.csv) and historical QLP centers, whose shifts are measured relative to the earlier clock. Barycentric time was converted to a geocentric UTC planning center of 15:55:34.731. The displayed precision is for calculation only. The [earlier source data](../../orbit/sources.json) document the QLP inputs.

To recompute the new centers, run the [detector replay](../prf/) first. If you used a separate FITS input, export its absolute path as TESS111. From this folder run `python clock.py` and then `python constraints.py`. Four ways of extracting each time series, two shape families, three fitting windows and two loss functions yield 48 fits per event. These are the same photons. The [projections](projects.csv) compare fitting both classes, deep events only, double weight on the latest deep residual, and a period based on the shallower events plus a deep timing in December. The [circular residual shifts](shiftcheck.csv) test one extraction and fit. They cannot measure astrophysical timing drift.

Zeel Patel · 28 December 2026 IST · Independent, exploratory work with computational assistance. Data from NASA TESS via MAST, including QLP.
