# Two visits can miss a fast binary

Zeel Patel, a researcher · Unreviewed calculation

At the two times APOGEE observed **B**, the bright neighbour TIC 232274485, all 24 [eclipse-shape fits](../spectra/shape.csv) predict that the stars would reverse their order in radial velocity. Yet a different orbit with the **same nominal eclipse timings** puts them at exactly the same signed separation in velocity at both visits. The durations matter.

This is a test of which models the visits could distinguish. The calculation uses the observation times, with no measured stellar velocities or spectra as inputs. The two visits were about 32 arcseconds from **A**, TIC 232274475. They do not measure A's motion or identify which star eclipses.

## What the two clocks predict

The velocities below are **v₂ − v₁** in km/s for one solar mass in total. Positive means body 2 is receding relative to body 1. Multiply by the cube root of the total mass in solar units. Differences are paired within each orbit.

| Model | 2021 visit | 2023 visit | Change |
|---|---:|---:|---:|
| 24 related shape fits | −38.02 to −33.15 | +16.82 to +25.90 | +54.83 to +59.05 |
| One orbit using only the nominal timings | −44.02 | −44.02 | 0.00 |

The first row is a range over related fits to overlapping light curves. It has no statistical coverage guarantee. Each fit uses its own inclination and shifts from the nominal timings. Neither row fits any spectra. [All 24 predictions](model-phases.csv) · [Timing-only examples](timing-only.csv)

### Construct the counterexample

Use period P = 20.15665269 days. At edge-on inclination, let the shallow eclipse occur at BTJD 1483.80941343 and the deep one at 1486.45488281. Write g = 2.64546938 days for the gap, e for eccentricity and ω for the argument of periastron in the [model convention](../spectra/README.md). If f is true anomaly, the shallow conjunction has f + ω = −π/2 and the deep one +π/2. Body 2 is in front at the shallow conjunction.

The two conjunctions in the edge-on Kepler orbit obey

```text
h = e sin ω                  k = e cos ω
x = k / sqrt(1 − h²)
g / P = [arccos x − x sqrt(1 − x²)] / π
```

The gap fixes x = 0.62209288. It leaves h free. Pick a trial h, set k = x sqrt(1 − h²), then use e = sqrt(k² + h²) and ω = atan2(h, k). Solve Kepler's equation from the shallow conjunction to the two observation times. With E the eccentric anomaly and a the semimajor axis of the relative orbit, the displacement positive away from us is

```text
z₂ − z₁ = a sin i [(cos E − e) sin ω + sqrt(1 − e²) sin E cos ω]
dE/dt = (2π/P) / (1 − e cos E)
```

Differentiating gives the signed velocity. The change between visits switches from −21.21 km/s at h = −0.65 to +14.07 km/s at h = −0.50. Between those values it vanishes at **h = −0.56493781**, or **e = 0.76330960 and ω = −47.741316°**. Even here the stars would still be 44.02 km/s apart at both midpoints. Two visible sets of lines could reveal that separation.

**Why the durations help.** For a central eclipse short compared with the orbital variation timescale, the ratio of deep to shallow duration is approximately (1 − h)/(1 + h). This orbit predicts about **3.60**. The 24 shape fits span **1.06 to 1.31** in their tabulated duration ratios, with h from −0.1524 to −0.0285. The counterexample preserves the two nominal conjunction times, without trying to fit the full light curve. It illustrates a limitation of timing alone. All calculations assume a fixed Keplerian orbit. For inclined fits the adopted conjunctions can differ slightly from the minima of projected separation.

## Which lines would move?

Let q = M₂/M₁ and V = v₂ − v₁. Relative to the systemic velocity, body 1 moves at −q V/(1 + q) and body 2 at V/(1 + q). If body 1 has one solar mass and alone supplies the lines, q = 0.1 predicts a change of **−5.54 to −5.15 km/s** across the shape fits. At q = 0.5 it is **−22.53 to −20.92 km/s**.

A stationary neighbour, faint pair or equal twins complicate this interpretation. For a fixed, ideal line centroid, let F be the fraction of line weight in the aperture from the pair and L the fraction of the pair's line weight from body 2. If the remaining lines stay fixed,

```text
change of centroid = F [L − q/(1 + q)] × change of V
```

- Equal twins with equal weights keep the centroid fixed. At two solar masses total, their lines would be separated by about 42 to 48 km/s at the first visit and 21 to 33 km/s at the second.
- A pair of 1.6 solar masses with q = 0.9, F = 0.02 and L = 0.45 yields only −0.033 to −0.030 km/s. If the pair contributes no lines, its motion leaves no shift at all.

[Ten illustrations](line-weights.csv) use hypothetical weights. They are neither measured flux fractions nor fits to eclipse depths. A pipeline velocity can follow one peak or respond nonlinearly to blends. Testing visibility would require the actual line profiles, noise, templates and injection tests. [APOGEE's resolving power](https://www.sdss.org/instruments/apogee-spectrographs/) of about 22,500 gives about 13 km/s per resolution element. That scale alone cannot establish the velocity precision or detection threshold.

## Visit provenance

The [input rows](timing-input.csv) refer to 2M06080858+0042377, SDSS ID 74943511, Gaia source 3122969475108584320. The [DR20 SkyServer](https://skyserver.sdss.org/dr20/) table supplies the positions, JD and barycentric velocity corrections. The matching public APOGEE 1.3 visit headers at the DR19 archive supply UT-MID, JD-MID and EXPTIME. JD agrees with JD-MID in both. Use the full Julian dates for timing. The integers in the filenames are visit labels.

```sql
SELECT SDSS_ID, APOGEE_ID, APRED_VERS, [FILE], RA, DEC, JD, BC
FROM apogee_drp_allvisit WHERE SDSS_ID = 74943511 ORDER BY JD
```

| Visit header | UT-MID in UTC | JD-MID in UTC | BTJD | Phase from nominal shallow |
|---|---|---:|---:|---:|
| [59264](https://data.sdss.org/sas/dr19/spectro/apogee/redux/1.3/visit/apo25m/GG_084/15227/59264/apVisit-1.3-apo25m-15227-59264-145.fits) | 2021-02-19 03:50:39.3 | 2459264.66018 | 2264.66378569 | 0.739288 |
| [59974](https://data.sdss.org/sas/dr19/spectro/apogee/redux/1.3/visit/apo25m/103451/8493/59974/apVisit-1.3-apo25m-8493-59974-218.fits) | 2023-01-30 04:47:08.5 | 2459974.6994 | 2974.70436527 | 0.965404 |

[Astropy](https://docs.astropy.org/en/stable/time/) converts UTC to TDB and adds the barycentric light time at [Apache Point](https://www.sdss.org/instruments/), +242.35 s and +359.81 s. BTJD is BJD on TDB minus 2,457,000. The small offsets from UT-MID (+0.252 and −0.340 s) are consistent with rounding. Extra digits support numerical replay. The separate barycentric velocity corrections agree with the catalogue to within 1 m/s. [APOGEE's VRAD](https://www.sdss.org/dr20/software/pipelines/apogee/) already includes the correction. Do not add it twice. [Calculated times and corrections](visit-times.csv)

A rectangular average over each header exposure time, 3918.9 s and 457.921 s, changes the paired shift of each shape fit by less than 0.00011 km/s. Real frame timing and weights may differ. Moving each midpoint independently by up to 60 minutes on a five-minute grid gives +52.93 to +60.83 km/s for the 24 fits. This is a sensitivity test, with no assumed clock error distribution.

## Replay offline

Use Python 3.11 or later in this directory with [shape.csv](../spectra/shape.csv) and [velocity.py](../spectra/velocity.py) in the adjacent spectra folder. After installing the dependencies both scripts work offline.

```sh
python -m pip install -r ../spectra/requirements.txt
python -B counterexample.py
python -B check_phase.py
```

[The calculation](counterexample.py) rebuilds four CSVs. [The check](check_phase.py) projects Earth and site positions along the source direction, compares all 48 signed velocities with the existing orbital code, and checks the centroid examples. It also integrates dt/df directly in true anomaly to verify all four timing-only gaps and the velocity sign change without solving Kepler's equation. Numerical agreement validates the implementation alone.

SDSS and APOGEE data retain their providers' terms. [TESS inputs and credits](../spectra/README.md) · Independent work with computational assistance.
