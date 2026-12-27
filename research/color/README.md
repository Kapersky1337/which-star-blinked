# What color disappeared?

Zeel Patel · 28 December 2026 · Exploratory analysis with computational assistance

**Gaia made three measurements during two predicted shallow dips, but the color of the missing light is uncertain.** On two of those visits, the bright star 32 arcseconds away turns up in Gaia’s crowding records for the faint one. On the remaining visit, the change in color was smaller than the usual scatter.

## Three visits, two cycles

The blue and red measurements (BP and RP) were taken less than eight seconds apart on each visit. Positive values in the middle columns mean fainter. A negative change in BP minus RP means the remaining light looked bluer. These initial values include every available target pair in the windows. The comparison stars remove some effects shared across the field. They cannot remove light specific to this pair of neighbors.

| Gaia visit | Cycle | BP change, mag | RP change, mag | Color change, mag | Nearby comparisons | B in the crowding record |
|---|---:|---:|---:|---:|---:|---|
| 37602977353233257 | −60 | +0.080 | +0.148 | −0.068 | 11 | Red |
| 91104105295790861 | −12 | +0.150 | +0.212 | −0.063 | 11 | Blue |
| 91108197548619110 | −12 | +0.041 | +0.058 | −0.017 | 10 | Neither |

The [paired measurements](paired.csv) stay bluer when any single comparison is dropped. The two largest shifts also coincide with untreated contamination in [Gaia’s detailed records](flags.csv) from source 3122969475108584320, the bright neighbor B. The [crowding model](https://gea.esac.esa.int/archive/documentation/GDR4/Data_processing/chap_cu5pho/sec_cu5pho_specProcessing/ssec_cu5pho_preproc_crowding.html) estimates light in the detector window. Subtracting that estimate directly from the calibrated band flux can produce impossible results. I used it only as a flag.

After screening both the target and the field stars and recomputing the baselines, only the third visit remains. The [screened color change](screened.csv) is **−0.006 mag**. The formal uncertainty on that pair alone is 0.011 mag. The scatter in 28 other matched visits is 0.022 mag, using 1.4826 times the median absolute deviation. Seven of those 28 visits were at least as blue. Excluding samples Gaia rejected from its long-term source mean leaves no screened pair in the predicted windows.

These are separate detectors from the [Gaia position experiment](../motion/). The crowding flags concern blue and red photometry. A change in color, the temperature of a hidden star, and a common orbit remain open questions. For January, **keep the red sequence continuous**. A second instrument taking simultaneous exposures in another band could test the color separately. Take the same comparison sequence outside the event.

## How to repeat it

From this directory, use Python 3.10 or newer and curl.

```sh
python3 fetch.py
python3 measure.py
python3 verify.py
```

- I knew the three target measurements before [choosing the controls](plan.md). The brightness cut from 14.5 through 16.6 in the [field list](field.csv) gives A and 13 other Gaia DR3 identifiers. DR4 returned a usable series for A and 12 others. Identifier 3122970093583868544 returned an empty response on both attempts. The [successful requests](sources.csv) and [crowding request](crowding.json) include content checks.
- Use the [same time conversion and clock](../motion/) for each band. Require both exposures to fall within 0.08470 day of a shallow center. For each star and each band subtract the median more than 0.20 day from both sets of centers. Match G timestamps within 10 seconds, requiring at least five neighbors. From each target residual subtract the median residual of the [other stars on that pass](matches.csv). Color is the difference of the two corrected residuals. The formal error adds the two single-visit magnitude errors in quadrature, assuming independence. It omits baseline, field and calibration errors.
- In the more restrictive check I excluded all BP and RP processing bits except 9 through 11 for routine corrections and bit 7 for source-mean rejection. I required zero XP information flags and excluded the half-day around each test visit from all baselines. The code also checks the [detailed crowding product](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_spectroscopy/ssec_dm_xp_epoch_crowding.html) against bit 12 of the [photometry flags](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_photometry/ssec_dm_epoch_photometry.html) on every available target pair. The published files contain derived measurements. The script prints the other quality cuts.

This work uses data from the European Space Agency’s [Gaia mission](https://www.cosmos.esa.int/web/gaia) processed by the [Gaia Data Processing and Analysis Consortium](https://www.cosmos.esa.int/web/gaia/dpac/consortium), funded by national institutions participating in the Gaia Multilateral Agreement. Original data retain their own terms.
