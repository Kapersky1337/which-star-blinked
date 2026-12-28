# The three dips, counted again

Zeel Patel, a researcher · 28 December 2026 · Independent, unreviewed analysis

Gaia flagged many of the individual detector readings used for the [three shallow visits](../motion/README.md). Do those drops survive if we ignore the published brightness numbers and simply add up the light in each strip?

**Yes, with a caveat about the smallest dip.** The largest three losses in 68 matched visits are the three visits already identified from the timing model. On those dates the comparison star crossed the same detector less than half a second from the target. Changing how we estimate the sky background moves the smallest loss down to fifth place in one test.

| Gaia transit at TIC 232274475 | 37602977353233257 | 91104105295790861 | 91108197548619110 |
|---|---:|---:|---:|
| Detector pairs with E | 8 | 7 | 7 |
| G loss previously reported | 11.25% | 15.05% | 5.59% |
| Sum with archive sky estimate, relative to E | 11.40% | 14.74% | 5.13% |
| Sum with archive sky estimate, relative to P | 12.80% | 15.89% | 5.34% |
| Sum with sky estimated from the ends, relative to E | 11.54% | 15.10% | 4.08% |
| First Fourier amplitude, relative to E | 11.31% | 14.88% | 5.64% |
| Published G relative to C, D and E | 11.05% | 15.53% | 6.02% |

The next largest drop using the main sum is 3.86%. The root mean square variation in the other 65 visits is 1.41% and their largest change in either direction is 4.30%. One comparison strip series shows a second peak at its edge during the largest apparent rise (A transit 120049936495591674). Removing that comparison gives losses of 11.39%, 14.73% and 5.12% at the same ranks. The other visits then have 1.32% RMS. In the alternate reference group, 48 other visits have 1.75% RMS. These are empirical checks, with different comparison counts and reference mixtures. They are not standard errors.

## What this tests

The [local plan](plan.md) was written after we knew the dates and published target brightnesses. This check changes the measurement, using the **same photons** as Gaia's catalogue. No statistical significance follows from counting the same events again. In particular, scattered background, optical effects and contamination may affect both methods.

ESA [photometry bit 7 in `phot_ccd_proc_flags`](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_photometry/ssec_dm_epoch_photometry.html) excluded many of these samples from the source mean. That flag is a reason to inspect the observations. We retained the visits and applied the separate image quality checks described in the [window analysis](../shape/README.md).

If one component alone caused an actual 15% fall in G, it must have supplied at least 15% of the original G light. This places **no minimum** on the light of any other star. A companion might supply only 1%. The red dips sampled by ZTF occurred at a different phase. This test cannot show which source faded in those dips. It does not establish a planet or a particular binary configuration.

## How to reproduce it

1. Use the [image selection](../shape/windows.py) for full 18-sample AF2 to AF9 strips, including the three test visits here. For each comparison, require the same telescope, row and strip within three seconds of onboard time. Require four common usable strips per visit and reference. The four-strip rule retains the 66 ordinary visits in the shape analysis. D has only seven ordinary visits here. The ten-visit minimum below removes D, leaving 65 ordinary matched visits because one visit had D alone.
2. Sum the [bias-corrected samples](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_astrometry/ssec_dm_epoch_image.html) in electrons. Subtract the published background per physical pixel per second times 18 × 12 pixels and a nominal ungated exposure of 4,494 × 0.9828 ms. See [ESA's detector and gate tables](https://gea.esac.esa.int/archive/documentation/GDR4/Introduction/chap_cu0int/cu0int_sec_mission/cu0int_ssec_spacecraft_intro.html). The alternative removes the mean of the outer two samples at both ends. Those samples can contain real stellar wings. A third check uses the magnitude of the first nonconstant Fourier coefficient, which cancels a spatially constant background but depends on shape.
3. Take each visit's median target-to-comparison ratio across matched strips. Divide by that comparison's median ratio away from the three visits. Combine available comparisons by median. Require at least ten other visits per reference. Measure a loss as one minus this relative brightness. Among [C, D and E](../shape/field.csv) only E matched on the same chip at all three events. Only P survives the minimum visit requirement in the P and Q strip comparison.
4. Separately compare positive published G fluxes within three seconds of barycentric time regardless of chip. We also ran the same test on the blue and red photometers. Their other visits reached absolute changes of 89% and 15% in the primary field. Avoid inferring colour changes from these simple ratios.

From this folder with the [research environment](../requirements.txt) and curl, run the following commands. [Image](../shape/sources.csv) and [photometry](sources.csv) manifests record the source IDs and hashes. [All visits](measurements.csv) include ranks and contributing references.

```sh
(cd ../shape && python download.py)
python fetch.py
python measure.py
python verify.py
```

This work uses data from the European Space Agency's [Gaia](https://www.cosmos.esa.int/web/gaia) mission, processed by the [Gaia Data Processing and Analysis Consortium](https://www.cosmos.esa.int/web/gaia/dpac/consortium), funded by national institutions participating in the Gaia Multilateral Agreement. Source data retain their original terms. The analysis used computational assistance.
