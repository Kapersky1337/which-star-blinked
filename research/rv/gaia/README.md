# What Gaia measured

[Gaia DR4](https://gea.esac.esa.int/archive/) reports a velocity for each line of sight. A and B lie 32.24 arcseconds apart on the sky. The proposed eclipsing system is unresolved near A.

| Star | Gaia DR4 source ID | Velocity (km/s) | Transits used | Valid per-visit velocities |
| --- | --- | ---: | ---: | ---: |
| A · TIC 232274475 | 3122969475108587520 | +40.21 ± 6.66 | 33 | 0 |
| B · TIC 232274485 | 3122969475108584320 | +60.66 ± 0.23 | 28 | 28 |

Both values pass Gaia’s catalog validity flag. The [single-star model](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_all--source_catalogues/ssec_dm_all_source_rvs.html) combines cross-correlation functions for A (method 2) and takes the median of B’s velocities (method 1). The uncertainties are Gaia’s calibrated catalog errors. Neither row supplies a fitted systemic velocity. A’s estimate uses the same visits as the spectral test, so it provides no independent confirmation of an orbit.

## Reproduce the table

Run this ADQL in the [ESA Gaia Archive](https://gea.esac.esa.int/archive/).

```sql
SELECT source_id, radial_velocity_single, radial_velocity_single_error,
       radial_velocity_single_is_valid, rv_single_method_used,
       rv_nb_transits, rv_nb_deblended_transits,
       external_apparent_grvs, has_systemic_rv
FROM gaiadr4.all_source_rvs
WHERE source_id IN (3122969475108587520, 3122969475108584320)
```

Count rows with `rv_validity_flag=true` and finite velocity and positive error in the [A visit table](https://gea.esac.esa.int/data-server/data?ID=3122969475108587520&RELEASE=Gaia+DR4&RETRIEVAL_TYPE=EPOCH_PARAMETERS_RVS_SINGLE&DATA_STRUCTURE=DATAMODEL_GAIA&FORMAT=csv) and [B visit table](https://gea.esac.esa.int/data-server/data?ID=3122969475108584320&RELEASE=Gaia+DR4&RETRIEVAL_TYPE=EPOCH_PARAMETERS_RVS_SINGLE&DATA_STRUCTURE=DATAMODEL_GAIA&FORMAT=csv). Keep source and transit IDs as text or 64-bit integers.

A’s external RVS magnitude of 14.56 is fainter than the pipeline limit of 14 for individual velocities. All 33 rows carry [reason 2048, bit 11](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_spectroscopy/ssec_dm_rvs_epoch_parameters_single.html). Four visits used deblending. The [spectrum flags](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_spectroscopy/ssec_dm_rvs_epoch_spectrum.html) mark none as contaminated. Residual light from nearby stars remains possible.

Zeel Patel · Data from [ESA Gaia](https://www.cosmos.esa.int/gaia) and the Gaia Data Processing and Analysis Consortium (DPAC).
