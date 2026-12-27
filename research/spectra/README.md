# When would the two velocities differ most?

**Zeel Patel · TIC 232274475 · December 28, 2026 · Unreviewed forecast**

**January 2 and January 13, 2027 at 04:50 UTC** are useful paired exposure midpoints in the Americas. The first is close to the largest modeled velocity separation. The second catches the opposite sign. This is a prediction from eclipse shapes, conditional on both dips coming from one eccentric binary. No measured velocities enter the calculation.

| UTC midpoint | Predicted relative velocity, km/s | What this visit would test |
|---|---:|---|
| Jan 1, 00:26 | +61.4 to +62.4 | Shallow photometric event |
| **Jan 2, 04:50** | **+160.6 to +162.7** | Widest line separation if two line systems are visible |
| Jan 3, 15:56 | +62.0 to +62.4 | Deep photometric event, possible line distortion |
| Jan 4, 04:50 | +35.3 to +40.1 | Falling separation |
| Jan 5, 04:50 | +5.9 to +14.2 | Early comparison epoch, substantial risk of blending |
| **Jan 13, 04:50** | **−38.1 to −37.8** | Reversed order, smaller separation |
| Jan 14, 04:50 | −38.8 to −37.0 | Alternative reversed phase |

The scale assumes **one solar mass in total**. Multiply all speeds by the cube root of the total mass in solar units. The signs indicate which component is receding relative to the other under the convention below. The absolute difference sets the possible line separation. The ranges span 24 related fits to overlapping light curves. They have no statistical coverage guarantee.

## Timing, exposure and pointing

- Across the fits, positive extrema span January 2 from 02:35 to 07:07 UTC. Every curve reaches at least 99% of its own peak throughout the sampled 04:35 to 05:05 window and 98% from 03:31 to 06:10. The negative extrema span January 12 at 20:12 through January 14 at 15:36. The ratio of absolute extrema is 4.19 to 4.28, independent of mass. [All extrema](extrema.csv) · [Minute grid windows](windows.csv) · [Hourly map](hourly.csv)
- A 30-minute exposure centered at 04:50 UTC on January 2 spans at most 0.571 km/s of relative motion in this model. Shift the whole model clock by up to two hours either way and the mean stays above 97% of each peak, with at most 1.032 km/s of drift. This is a sensitivity exercise. It does not estimate timing uncertainty. On January 13 the unshifted span is under 0.027 km/s. [15, 30 and 60 minute integrations](exposures.csv)
- **Center on A** at 06h 08m 07.23s, +00° 42′ 12.4″, ICRS. The brighter TIC 232274485 is 32.23 arcsec away at position angle 38.71° east of north. Verify acquisition, check the sky aperture and inspect for contaminating light. The January 2 and 13 visits fall on the preceding local evenings. Approximate target altitudes at those midpoints are 59° and 54° near Las Campanas, 51° and 56° near Apache Point. These are location examples only. [Sky checks](visits.csv) · [Field guide](https://kapersky1337.github.io/which-star-blinked/guide.pdf)

## What a spectrum could show

The paired change in **relative** velocity is 198.4 to 200.7 km/s in the illustrative mass scale. For a line tied to body 1, the absolute change is smaller by the factor q/(1+q), where q = M₂/M₁. With q = 0.25 that is about 40 km/s. For body 2 use 1/(1+q). The radius ratios in the input are unrelated to this assumed mass ratio. Neither a mass ratio nor a flux ratio is known. Blends can move a measured peak away from either velocity. A single set of lines, or no detected shift, would need an explicit sensitivity analysis.

Resolving power 22,000 corresponds to about 13.6 km/s per resolution element. This is a useful scale for comparing features, distinct from measurement precision. As an example, the [MIKE manual](https://www.lco.cl/technical-documentation/the-mike-magellan-inamori-kyocera-echelle-users-guide/) lists that red-arm value for a 1 arcsec slit. At a flat AB magnitude 15.5, a 2 m aperture and 30 minutes, 3% to 10% total efficiency gives about 267 to 889 electrons per resolution element. The ideal source shot-noise limit is S/N 16 to 30. Real throughput, sky, seeing, detector noise, stellar rotation and the unknown secondary spectrum can substantially reduce detectability. Use an instrument-specific exposure calculation. [Photon examples](photons.csv)

A consistent wavelength calibration and barycentric correction matter for comparing epochs. The January 3 dip is useful for photometry. During eclipse, changing line profiles can bias spectroscopy. A third out-of-eclipse spectrum would help distinguish component motion from blends and instrumental shifts.

## Convention and independent check

The period is fixed at 20.15665269 days. Each fit starts at BTJD 1483.80941343 plus its own short shift. BTJD means BJD on TDB minus 2,457,000. At the shallow conjunction the true longitude u = f + ω equals −π/2. At the next deep conjunction it equals +π/2. These are the conjunction definitions in the shape calculation. For inclined systems the exact minimum of projected distance may be slightly displaced.

Take positive z away from the observer, with z₂ − z₁ = r sin(i) sin(u). Body 2 is in front at the shallow conjunction. Differentiation gives

```text
v₂ − v₁ = K [cos(u) + e cos(ω)]
K = (2π G M_total / P)^(1/3) sin(i) / sqrt(1 − e²)
```

Swapping labels reverses the sign. A constant systemic velocity cancels. Both conjunctions have the same nonzero e cos(ω) term. The next velocity crossing spans January 5 at 12:08 to January 6 at 01:40 UTC across the models. The calculation assumes a fixed Keplerian orbit with no apsidal motion or other timing perturbations.

The independent check reconstructs the original branch from the fitted gap and e sin(ω), solves Kepler's equation by bracketing, verifies projected separations and differentiates the physical z coordinate over ±10 seconds. Across 903 times per fit the largest difference from the analytic expression was below 0.000001 km/s. That validates the implementation alone. [Check table](check.csv)

## Reproduce

Use a fresh directory containing these files. The three commands below regenerate the tables offline after installing the packages. UTC uses the built-in [Astropy light travel time correction](https://docs.astropy.org/en/stable/time/) at Earth's center. The cadence grid is one minute. The exposure examples average samples by trapezoidal integration. The assumed clock shifts are in one-minute steps. Test-site altitudes are geometric without refraction, horizon or weather constraints.

```sh
python -m pip install -r requirements.txt
python check_velocity.py
python windows.py
python sensitivity.py
```

[velocity.py](velocity.py) accepts barycentric timestamps in BTJD. Its `relative_rv(times)` returns one row per [shape fit](shape.csv), in original order, and one column per time. The calculation uses the [nominal solar mass parameter](https://www.iau.org/static/resolutions/IAU2015_English.pdf) of 1.3271244 × 10²⁰ m³/s². For an optional light-curve refit, run [geometry.py](geometry.py) with [profiles.json](profiles.json) in a separate copy. It replaces shape.csv.

NASA TESS via MAST, including [TESS-SPOC](https://archive.stsci.edu/hlsp/tess-spoc), [QLP](https://archive.stsci.edu/hlsp/qlp) and [T16](https://doi.org/10.17909/8nxx-tw70). [Archival inputs](sources.json) · [Timing source](https://doi.org/10.3847/1538-4365/ae5b6c/data2) · [Gaia and DPAC](https://www.cosmos.esa.int/web/gaia/dr3) · [ZTF via IRSA](https://irsa.ipac.caltech.edu/Missions/ztf.html). Survey data retain their providers' terms. Independent work with computational assistance.
