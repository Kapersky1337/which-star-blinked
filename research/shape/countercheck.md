# Could a pair hide between grid points?

Zeel Patel, a researcher

A second extraction from [Gaia DR4 epoch images](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_astrometry/ssec_dm_epoch_image.html) reproduced all 66 visit contrasts from 483 matched target windows. Direct sine and cosine sums agreed with the FFT to within 2 × 10⁻¹⁵. In the ideal model, even the most favourable static pair in the tested range would produce more variation than observed.

| Fraction of Gaia G light from one component | At least one of modes 2 or 3 | At least one of modes 2, 3 or 4 |
|---|---:|---:|
| 30% to 70% | >0.050 | >0.075 |
| 15% to 85% | >0.025 | >0.035 |
| 12% to 88% | >0.020 | >0.025 |

These are conservative numerical lower bounds on residual RMS in natural log units for **every fixed separation from 100 to 300 mas and every orientation**. Each mode gets its own fitted constant. Observed RMS about a constant was 0.00333, 0.00569 and 0.00957 for modes 2, 3 and 4. The modes share the same data. The bounds are post hoc diagnostic thresholds with no probability interpretation.

## Method

For an ideal translated copy with the same normalized line profile, the predicted change to log amplitude ratio 1 to m is

    ½ log[(1 − c sin² x) / (1 − c sin²(mx))]
    c = 4q(1 − q)
    x = πs |cos(PA − θ)| / (18p)

Here q is the fainter component's G fraction, s the separation, θ the scan angle and p the along-scan sample width in mas. A companion nearly invisible in one Fourier mode can still stand out in another.

The calculation starts with 10 mas × 10° boxes. It encloses the projected separation at each actual visit, includes all extrema of the squared sine and evaluates the flux coefficient at interval endpoints where the ratio takes its extrema. Each visit can choose any residual in its interval. Bisection brackets the common offset that minimizes mean squared distance to those intervals. Distances to that bracket give a conservative lower bound. Boxes unresolved in every mode are divided into four. The two-mode 30% to 70% check finished with 558 boxes. Ordinary floating-point arithmetic with padding was used. This is a numerical check, without directed rounding.

The 30% to 70% calculation even allows the light split to vary from visit to visit. Wider ranges use adjacent narrower bands covering every fixed fraction. They do not establish a bound for arbitrary changes between bands.

## Stress tests and limits

- Of 87 target records, 83 have finite scan angles. The largest angular gap was 79.86° before selection and 80.26° after it. Every possible companion orientation was tested against this uneven coverage. No completeness claim follows for targets that Gaia missed, separated, or assigned to another source.
- Requiring both processing flag words clear left 65 visits and 454 target windows. All six bounds held. Dropping the first-word processing cut while keeping the geometry and acquisition checks gave 66 visits and 501 windows. Mode 3 RMS was 0.00556. Including the three shallow events in the default cuts gave 69 visits and 0.00580.
- Reference E has a secondary peak near its window edge on transit 120049935593029689 despite clear flags. Omitting E on that visit and retaining D reduced mode 2 RMS from 0.00333 to 0.00304. The two-mode bounds held with this change, with E alone after the omission, and with C and D alone.
- The test assumes both components contribute inside each retained window, with a shared profile and fixed separation vector. Colour, finite sampling, truncation, differential motion and scan-dependent backgrounds can violate that model. A red eclipse depth alone does not establish a G fraction. The most direct follow-up is a resolved image at comparable angular scales with a measured contrast curve, plus time-resolved photometry during an eclipse.

[Marquart (2026)](https://arxiv.org/abs/2612.32202) used empirical profile fits on much brighter sources. This is a target-specific check of the same broadening principle.

## Replay

Run with Python and NumPy in the directory containing the input files. The optional real-space moment diagnostic uses ESA's [gate 0 integration time](https://gea.esac.esa.int/archive/documentation/GDR4/Introduction/chap_cu0int/cu0int_sec_mission/cu0int_ssec_spacecraft_intro.html) and pipeline background. It does not enter the bounds.

```
python independent.py .
python envelope.py visits.csv
python envelope.py strict_A.csv
```
