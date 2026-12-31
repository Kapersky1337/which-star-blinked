# How bright could the eclipsing pair be?

Zeel Patel, a researcher · Retrospective test · Unreviewed

**If either member of this pair supplied most of the aperture light, at least one eclipse would be much deeper.** The two TESS samples nearest the predicted centres lost about 0.26% and 0.50% of the light. Even allowing up to 1% true loss in each and a 30-minute error in each prediction, the pair could supply **less than 6.7%** of the aperture light under any of the [24 fixed geometries](../../spectra/shape.csv) and the brightness assumptions below.

The bright catalogue object B is TIC 232274485. The TESS-SPOC crowding estimates attribute about 97% of the light to its catalogue position. This makes the specific hypothesis that the pair accounts for **most of B's brightness** difficult to sustain. A faint pair unresolved at B could still pass. This calculation alone cannot locate the missing light or establish that A, TIC 232274475, is the source.

## The measurements

Use the original TESS-SPOC **SAP_FLUX**, the background-subtracted sum in the photometric aperture, before the pipeline's crowding correction. The [MIT QLP](https://arxiv.org/abs/2011.06459) uses a different reference-flux calculation, so its fractional depths need not equal the fractions lost from this aperture. [NASA's crowding guide](https://heasarc.gsfc.nasa.gov/docs/tess/UnderstandingCrowdingv2.html) explains why CROWDSAP is a model estimate. The estimate enters the interpretation only.

| Sector | Cadence | Shallow loss | Deep loss | CROWDSAP |
|---|---:|---:|---:|---:|
| 6 | 30 min | 0.257% | 0.507% | 97.18% |
| 33 | 10 min | 0.265% | 0.496% | 97.06% |

Use the nearest finite, quality-zero sample to each nominal centre. The nominal centres are BTJD 1483.80941343 and 1486.45488281 plus 0 or 36 times 20.15665269 days. BTJD is BJD on TDB minus 2,457,000. For each event fit a straight line to all good samples between 0.17 and 0.39 days away on both sides. The loss is one minus flux divided by that line at the sample time. The nearest samples are all within four minutes of the nominal centres. Flank residual RMS spans 0.027% to 0.057%. [Cadence IDs and rates](observations.csv) · [Public FITS and checksums](sources.csv)

These are individual samples. They need not be the deepest points. The test asks what the specified stars would have blocked **during those exact samples**. A one-percent ceiling on each underlying loss and the timing shifts below are sensitivity assumptions. They carry no assigned confidence. Correlated systematics, an incorrect baseline, clipping of a real signal or simultaneous brightening could undermine the ceiling.

## The light budget

At the shallow event let the star behind provide fraction Fₛ of the ordinary aperture flux. At the deep event the other star is behind and supplies Fᴅ. Let bₛ and bᴅ be lower bounds on the fractions blocked from those stars throughout the respective exposures. If the two aperture losses are at most dₛ and dᴅ, then

```text
Fₛ + Fᴅ ≤ dₛ / bₛ + dᴅ / bᴅ
```

Conversely, if the pair supplies fraction F, at least one of the two drops must be at least F / (1/bₛ + 1/bᴅ). This allows the pair to split its light in whichever way is most favourable. It requires steady out-of-eclipse flux fractions in each sector, opaque circular silhouettes, the same pair at opposite conjunctions, and a linear photometric response. Each star can have a different surface brightness profile.

| Sector | Extra timing freedom per event | Upper bound on pair share if both losses ≤1% | Minimum of the larger loss if pair supplies 90% |
|---|---:|---:|---:|
| 6 | None | 5.31% | 16.97% |
| 6 | ±30 min | 6.64% | 13.56% |
| 33 | None | 5.16% | 17.44% |
| 33 | ±30 min | 6.03% | 14.93% |

Bounds here are rounded outward. Every case includes the full cadence. For example, in the weakest Sector 33 case with ±30 minutes, at least 45.6% of the star behind at shallow eclipse and 26.0% of the star behind at deep eclipse are blocked. Assigning nearly all the light to one star makes one eclipse large.

The [original fits](../../spectra/geometry.py) let the amplitudes float separately. Here we freeze their geometries, including each timing shift, and test their physical light requirements. Radius ratios 0.65 and 0.85 are tried in both orders. Equal radii give one order. The 24 related light-curve fits yield 40 assignments. This is an internal consistency test on partly shared measurements. The 24 choices do not span all possible eclipses. Very different radii, more grazing chords, two separate sources or variable geometry require a new calculation. No mass, radius in physical units, stellar temperature or distance enters the bounds.

[All assignments](limits.csv) · [Extrema including ±10 minutes](summary.csv). The column `pair_max_if_exact` treats the measured losses as exact solely to illustrate the effect of the 1% allowance.

## Why the bound covers whole exposures

Use the [same Keplerian convention](../../spectra/README.md) with relative semimajor axis 1, mean motion n = 2π/P and eccentricity e. Expand the projected relative position about the actual timestamp. A half-width H covers half the cadence **plus** the timing allowance. Acceleration has magnitude at most n²/(1 − e)² because the orbital radius is at least 1 − e. Projection cannot increase that magnitude.

1. The norm of the linear position approximation is convex in time. Take its larger endpoint value and add H² n² / [2(1 − e)²]. This bounds separation throughout the interval. The foreground order is checked separately along the line of sight.
2. For each baseline sample, take the smallest norm on its linear segment and subtract the same error bound. Every baseline exposure remains outside contact even for the widest time window.
3. Convert the upper separation to units of the radius of the star behind. Overlap of two circular discs decreases or stays fixed as their centres separate. The same holds for any outward-nonincreasing radial profile, by superposition of concentric discs. The worst distance gives a lower bound valid at all times and for any nonnegative exposure weights.

## Why the surface brightness assumption matters

Normalize the radius of the star behind to 1 and its disc-average intensity to 1. Assume a nonnegative, radially symmetric intensity decreasing or staying constant toward the limb, **at most twice its disc mean**. The bound allows discontinuities and needs no chosen limb-darkening coefficient. It covers every nonnegative monotone quadratic law in the viewing cosine μ. With central intensity normalized to unity, such a quadratic is a convex combination of 1, μ² and 2μ − μ², whose disc means are 1, 1/2 and 5/6.

For the worst projected separation, let g(s) be the area hidden on a concentric disc of radius √s divided by π. Write m = g(1). At brightness threshold y, all points brighter than y form a disc of squared radius s(y), possibly empty. Stacking these discs reconstructs the star. Mean intensity 1 gives ∫ s(y) dy = 1 over y from 0 to 2. The blocked fraction equals ∫ g(s(y)) dy.

If L bounds m s − g(s) from above for every s between 0 and 1, the blocked fraction is at least **m − 2L**. On each interval [a,b], monotonicity of g gives m s − g(s) ≤ m b − g(a). The code uses all 16,384 equal intervals, including the end cells. This bounds the spaces between the sample points. It subtracts a further 10⁻⁸ from the result for numerical margin. These are floating-point calculations, without formally certified rounding.

**Monotonicity alone is insufficient.** In zero-based row 22, the smaller occultor can miss the centre of the larger star throughout the deep sample. Within 50 minutes of nominal deep centre their separation stays above 0.92 larger radii, while the occultor has radius 0.85. An arbitrarily bright core of radius 0.01 could escape. This mathematical example explains the intensity cap. Strong spots, nonradial emission and transparent occulters are outside this calculation.

## Replay

Run from this folder with Python 3.11 or later. The [calculation](light.py) uses two TESS-SPOC light curves from MAST, about 0.54 MB combined. It checks their digests and processes them in memory. The [numerical check](check_light.py) runs offline with the included CSVs. The optional pixel test reads the light curves and two target-pixel files, about 12 MB total. To avoid network requests pass `--folder PATH` to each command that needs FITS, using the local filenames in [sources.csv](sources.csv).

```sh
python -m pip install -r ../../spectra/requirements.txt
python -B light.py
python -B check_light.py
python -B check_light.py --pixels
```

The check solves for projected positions by a second method at 1,001 points in each of 480 event intervals. It integrates hidden rings independently and checks the continuous extrema of m s − g(s) where the occulted fraction of a ring equals m or a contact occurs. The difference from the conservative cell bound is below 0.000123 in blocked fraction. The pixel test sums the pixels satisfying `(APERTURE & 2) != 0`. Across 976 and 3,485 good cadences these sums agree with SAP_FLUX within 0.0012 electrons per second. These checks validate the calculations on the archived files. They cannot validate the stellar assumptions or detector response.

[NASA TESS-SPOC via MAST](https://archive.stsci.edu/hlsp/tess-spoc) · [Light-curve inputs and credits](../../spectra/README.md) · Computational assistance supported analysis and verification.
