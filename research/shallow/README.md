# A second set of Palomar images

**Zeel Patel · 28 December 2026 IST · Exploratory, unreviewed**

Does the shallower part of the cycle also point near TIC 232274475? Five exposures from three more nights fall within 0.0847 day of a predicted shallow center. The pooled difference image favors a source near A. One of the five exposures is consistent with no change. The measurements have different colors, seeing and phase offsets. Their mean does not measure the central depth.

| UTC date | Band | Hours from model center | Loss in 4 px aperture | Fit at A | Free position, distance from A |
|---|---|---:|---:|---:|---:|
| 2021 Feb 4 | g | −1.05 | 7.90% | 6.71% | 0.24″ |
| 2021 Nov 13 | g | −1.76 | 4.48% | 4.12% | 0.46″ |
| 2021 Nov 13 | r | −1.21 | 10.29% | 10.38% | 0.29″ |
| 2025 Sep 24 | g | +1.05 | 2.60% | 3.32% | 0.93″ |
| 2025 Sep 24 | r | +1.96 | −0.18% | 0.58% | Too weak to localize |

The clearest example is [exposure 177740000](https://irsa.ipac.caltech.edu/ibe/data/ztf/products/sci/2021/1113/400000/ztf_20211113400000_000409_zr_c15_o_q2_sciimg.fits?center=92.035717,0.710427&size=240arcsec&gzip=false). The [two references taken separately](apertures.csv) give 10.70% and 10.04% losses with a four-pixel radius. The flux ratio of the two comparison stars changes by 0.93%. The fitted loss center is 0.29 arcsec from A. I also tested small injected signals. In the six on-source tests at this event’s fitted depth, the maximum offset was 0.27 arcsec. These few repeats do not define an astrometric error bar.

## Where the lost light falls

![Normalized signed differences in two groups of Palomar images](map.svg)

North is up and east is left. The central cross is A. The small circle to its upper right marks the nearer cataloged neighbor, not the bright star B, which is outside these 16.5 arcsec fields. The dashed ring is a visual guide of radius 1.8 arcsec. Green means missing light and orange means a gain. Each panel has its own scale. The color intensity is the absolute residual divided by its panel maximum, raised to the power 0.65. [Signed difference grid](map.csv) in normalized flux per 0.5 arcsec sample. Run `python map.py` here after both the main repository replay and the shallow replay. The map stacks three red images from the deep windows and five mixed-filter images from the shallow windows. In both cases each event difference uses four references.


Stack all five signed, normalized difference images with equal weights. The fitted center is 0.28 arcsec from A. The nearest other cataloged Gaia source is 5.36 arcsec away. Giving each of the three nights equal weight changes the offset to 0.23 arcsec. Leaving out any night gives 0.12 to 0.38 arcsec. A blend closer to A remains possible.

The [pooled](pooled.csv) fixed-position coefficient is 4.94%. A comparison replaces each of the five observations with one of its four reference frames and uses the other three as the baseline. Across [1,024 combinations](reference-mixes.csv), that coefficient ranges from −1.54% to +1.22%. Each digit is a zero-based reference index in manifest order. These combinations heavily reuse data. The comparison is descriptive. There is no false-alarm probability here.

Individual results are less uniform. The green light is noisy. The latest red frame, nearly two hours after the model center, has no persuasive residual. Its injected signals sometimes land over nine arcseconds from the true position. The [free-position fits](five.csv) can find noise even when the fixed measurement shows little change. Keep all five frames. A single detection at each phase does not by itself establish a common binary.

## Selection and reproduction

I inspected the catalog magnitudes before making the [image test plan](design.txt). The published [634-point series](../times.csv) is the selection pool. Take every accepted detection within 0.0847 day of 1483.80941343 + 20.15665269 × cycle number in BJD TDB minus 2,457,000. The half-width matches the earlier archival test. Use two same-filter references on each side, in time order of proximity, excluding 0.45 day on either side of both classes of event. I downloaded [all 25 images](sources.csv) and checked times, filters and digests. The difference method uses [the earlier cross-convolution code](../centroid/), fitting A relative to C and D. The fixed coefficient projects the difference on the matched point-spread function within 6.5″ of A. The second fit searches a wider area and permits an offset and constant background. The night and reference combinations are follow-up sensitivity checks.

Run these commands in this directory with [the repository’s Python environment](../requirements.txt) and requests. The archive script refuses a missing image or a different SHA-256 digest. The next commands regenerate the [apertures](apertures.csv), [five positions](five.csv), [reference checks](references.csv), [injection checks](injections.csv) and [night comparisons](nights.csv).

```sh
python archive.py
python reduce.py
python nights.py
```

The earlier [deep-event study](../centroid/) addresses different exposures. Together the two sets contain 50 science cutouts, including 40 comparison exposures. They are archival checks on the same original photometry. Public imagery from the [Zwicky Transient Facility at Palomar via NASA/IPAC IRSA](https://irsa.ipac.caltech.edu/Missions/ztf.html). Positions from [ESA Gaia and DPAC](https://www.cosmos.esa.int/web/gaia/dr3). Computational assistance was used.
