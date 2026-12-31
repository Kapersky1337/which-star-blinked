# A two-date coincidence fails a longer test

Zeel Patel, a researcher · 31 December 2026 · Numerical sensitivity study, unreviewed

A [constructed binary](PHASES.md) has identical velocities at the two APOGEE dates. At the Gaia dates its **relative** velocity spans 141.35 km/s at one solar mass. The 28 valid velocities of the bright neighbour B span just **4.109 km/s**. Comparing those two numbers directly would be misleading. Gaia measures spectral lines, and one component can move much less than the difference between two components.

## The hypothesis we can test

Suppose the two TESS dips are opposite conjunctions in an edge-on Keplerian orbit, with no precession or other timing changes. Assume that the same component supplies the measured velocity at every visit and one constant systemic velocity applies. Set total mass to at least one solar mass, and the smaller mass divided by the larger to at least 0.10. Then the amplitude of that component is at least 1/11 of the relative amplitude for one solar mass. Either sign is allowed. A lower bound of 0.25 on the mass ratio would raise that factor to 1/5.

For one of the strictest checks we retained only 12 measurements on 11 dates. We let the period vary by 10 seconds either way, the shallow epoch by 15 minutes and the short gap by 30 minutes. **Every model in this family misses at least one measurement by 5.11 km/s or more.** The particular measurement can change from model to model. This is a conservative numerical bound, not a likelihood, a mass measurement or a formal significance.

| Visits | Timing | Lowest permitted mass ratio | Lower bound on relative span at one solar mass | At least one absolute residual |
|---|---|---:|---:|---:|
| 28 | Nominal | 0.10 | 125.02 km/s | 5.89 km/s |
| 28 | Varied | 0.10 | 121.91 km/s | 5.77 km/s |
| 12 | Varied | 0.10 | 116.73 km/s | 5.11 km/s |
| 12 | Varied | 0.25 | 116.73 km/s | 11.47 km/s |

An unresolved faint eclipsing pair with an unrelated bright spectrum can escape this test. So can blended or changing line systems, a much smaller mass ratio, poor velocities, different periods or a departure from the assumed geometry. A faint pair inside the same aperture need not move the dominant lines. **No velocity of A enters this test.**

## Measurements

We use single-star velocity measurements for Gaia DR4 source 3122969475108584320. All 28 velocity rows have valid measurements without an assumed double-line solution. The 40 transit descriptions include records with no corresponding single-star velocity row. No velocity was filled in. Quoted single-visit errors range from 0.83 to 1.86 km/s. The [ESA table definition](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_spectroscopy/ssec_dm_rvs_epoch_parameters_single.html) specifies barycentric times. We add 2455197.5 days in TCB, convert to TDB, then subtract 2457000. Adding another light travel correction would be incorrect.

[Measurements and example velocities](motion-samples.csv) · [All numerical bounds](envelope.csv) · [Date checks](quality.py)

* **all** uses the 28 velocities across 21 dates.
* **far** excludes nominal conjunction distances of 0.30 days or less, and the dates 2016-04-24 and 2017-08-10 with an outlier status or deblending. This leaves 22 visits. The time cut alone cannot guarantee an absence of occultation at every retained epoch.
* **strict** keeps only dates on which every contributing visit has all three detectors valid, all three status integers equal to 2097152, and zero outlier status. This optional uniformity check leaves 13 velocities on 12 dates. The pipeline considers the excluded velocities valid.
* **strict_far** applies both cuts and leaves 12 velocities on 11 dates. The two cuts are retrospective. Screen membership uses nominal timings throughout.

## How the calculation works

Write h = e sin ω, k = e cos ω, x = k / √(1 − h²). The shorter gap divided by the period is (arccos x − x√(1 − x²)) / π. See the [conjunction convention](PHASES.md). The nominal period is 20.15665269 days, the shallow epoch BTJD 1483.80941343 and the gap 2.64546938 days. This fixes x near 0.622093 without fixing e.

[The enclosure](envelope.py) divides h from −1 to 1 into 4096 intervals and x into eight. The broader x interval from 0.619 to 0.625 contains the specified gap and period range. The endpoints h = ±1 are only limiting cases. Nothing here implies that stars of finite size can occupy every extreme orbit.

At the first conjunction, write b = √(1 − x²). Then e cos E₀ = x² − b²h and e sin E₀ = −bx(1 + h). These coordinates give the mean anomaly E₀ − e sin E₀. For each observing time, add the elapsed orbital phase, keeping the same integer number of cycles across each parameter cell. Enclose the eccentric anomaly E by solving E − e sin E = M at the four corners in M and e. E increases with M. At fixed M the sign of sin E is constant as e varies, so the extrema occur at endpoints. Sine and cosine change by at most the change in angle, in radians.

For the relative line-of-sight velocity use

~~~text
C = (2π GM / P)^(1/3)
v = C [ x b (1 − h²) cos E − h sin E ] / [ e (1 − e cos E) ]
~~~

The code expands interval endpoints for floating-point arithmetic. For a denominator interval too close to zero, it leaves that observation unconstrained for that cell. Eight such combinations occurred across the wider grid. This broadens the result. These are numerical enclosures, without a machine-certified rounding proof.

If the lower velocity endpoint for visit i exceeds the upper one for visit j by D > 0, the modelled relative difference is at least D. Let f be the minimum component fraction and s the unknown sign. The systemic velocity cancels. For observed velocities y the larger of the two absolute residuals is at least

~~~text
[ f D − s (y_i − y_j) ] / 2
~~~

Use every ordered pair. Take the maximum within a cell and sign, then the minimum across signs and cells. Dividing instead by the sum of the reported uncertainties bounds the worst residual measured in units of the respective quoted errors. These maxima need not occur at the same measurements. Repeated visits can share systematic errors.

[The independent numerical check](check_envelope.py) uses an alternate half-angle equation and tests 7,340,032 velocity values, including h within 10⁻¹⁵ of the physical endpoints. It also checks explicit residuals for 150 signed curves. A separate [fixed-timing calculation](motion.py) checks the example, the 24 shape fits and a grid restricted to e ≤ 0.90 with one date omitted in turn. See [those bounds](motion-bounds.csv).

For that restricted grid, |dM₀/dh| = bx(1 − e²)/e² < 0.8. With |de/dh| < 0.62 and 1 − e cos E ≥ 0.10, |dE/dh| < 15. Also |dω/dh| < 3 and |d√(1 − e²)/dh| < 1.3. The numerator of v/C after cancelling e has absolute value at most one and derivative below 20. Its denominator has derivative below 15. Therefore |dv/dh| < 150000 km/s. The nearest grid point is within half a spacing, so the span allowance is the bound times a whole spacing. This simpler check is separate from the table above.

## Replay

Use the [tested environment](visits/requirements.txt) in this directory. The orbital comparison needs [the existing shape table](../spectra/shape.csv) and [velocity code](../spectra/velocity.py). Run with assertions enabled.

~~~sh
python -m pip install -r visits/requirements.txt
python -B motion.py
python -B envelope.py
python -B check_envelope.py
python -B quality.py
~~~

The first script fetches the public Gaia epoch table and checks its SHA-256 digest. A saved response can be passed with the --gaia option. The next two commands run offline from the checked-in tables. The final optional command independently checks detector flags against the ESA TAP service. With archived inputs use --offline followed by a directory containing rvs_transit_description.csv and B-EPOCH_PARAMETERS_RVS_SINGLE.csv. The original transit response was used for the date audit. A live recheck encountered archive timeouts.

This work uses data from the European Space Agency mission [Gaia](https://www.cosmos.esa.int/web/gaia) processed by the Gaia Data Processing and Analysis Consortium. [Gaia credits and support](https://www.cosmos.esa.int/web/gaia/dpac/consortium) · Computational and AI assistance supported software, analysis and writing.
