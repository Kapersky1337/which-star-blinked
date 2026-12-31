# Two infrared spectra of the bright neighbor

Zeel Patel, a researcher · 31 December 2026 · Unreviewed archive check

**The dominant lines in B show little change between two visits 710 days apart.** Both spectra point to TIC 232274485, SDSS 74943511, Gaia source 3122969475108584320. Their header coordinates lie within 0.07″ of B and more than 32″ from the faint target A, TIC 232274475. The positions are catalog checks. They do not measure where the light entered the fiber.

| Visit midpoint, UTC | Plate / fiber | Exposure | S/N | Barycentric RV | Formal VRELERR |
|---|---|---:|---:|---:|---:|
| [2021-02-19 03:50:39.3](https://data.sdss.org/sas/dr19/spectro/apogee/redux/1.3/visit/apo25m/GG_084/15227/59264/apVisit-1.3-apo25m-15227-59264-145.fits) | 15227 / 145 | 3918.9 s | 126.9 | +60.4065 | 0.0291 |
| [2023-01-30 04:47:08.5](https://data.sdss.org/sas/dr19/spectro/apogee/redux/1.3/visit/apo25m/103451/8493/59974/apVisit-1.3-apo25m-8493-59974-218.fits) | 8493 / 218 | 457.9 s | 88.8 | +60.4353 | 0.0423 |

Velocities are in km/s. Links open the original SDSS-V APOGEE visit files. [DR20 carries forward DR19 infrared data](https://www.sdss.org/dr20/data_access/). The [pipeline](https://www.sdss.org/dr20/software/pipelines/apogee/) fits stellar parameters jointly. The catalog difference is +0.0288 km/s. Different fibers, sampling and [calibration uncertainties](https://www.sdss.org/dr20/mwm/data/rv/) preclude treating those digits as evidence for motion. The combined spectrum adds no visit.

## A flag worth checking

Both visits have STARFLAG 0, one reported component and zero spectrum and Doppler flags. The combined catalog counts two good velocities. The Milky Way Mapper table lists valid, assigned and on_target as 0, 0, 0 for the first visit. All 245 listed rows for that plate and date share those values. Its FITS header omits these cards. For the second visit both sources give 1, 1, 1. The reason for the earlier zeros remains uncertain. The table also gives S/N −9999 for both. The [visit table](visits.csv) preserves the flags and uses the S/N from the visit files, which agrees with the reduction catalog.

## Check the lines directly

The [visit spectra](https://www.sdss.org/dr20/mwm/astra/) retain the observer's wavelength frame. We cross-correlated each detector separately, then reversed which visit supplied the wavelength grid. All shifts below use 2023 minus 2021. The change in the catalog barycentric correction is +6.671 km/s. Add it once to the observed lag.

| Detector row | Observed lag on 2021 grid | Corrected on 2021 grid | Corrected on 2023 grid |
|---|---:|---:|---:|
| 0 | −5.42 | +1.25 | −0.07 |
| 1 | −6.72 | −0.05 | −0.45 |
| 2 | −6.72 | −0.05 | +0.15 |

The [six checks](shifts.csv) reuse the same two observations. The first detector is particularly sensitive to interpolation. Each grid puts the dominant pattern within 1.3 km/s of zero corrected change. The spread is descriptive and supplies no confidence limit. Small motions, a weak second spectrum, blending, similar velocities at the sampled times and changes between visits all remain possible. These visits cannot identify the source of a brightness dip or measure A.

## Replay

Run `python verify.py` with the [tested dependencies](requirements.txt). The script reads six public SkyServer queries and two FITS files in memory. [Sources](sources.json) lists exact URLs, UTC retrieval times and SHA-256 hashes. For SQL, an alternate digest tolerates row order and newline changes. To regenerate both derived tables, add `--out new-folder`. To use downloaded copies, add `--inputs folder` with the filenames from the manifest.

The [code](verify.py) reads flux, uncertainties, mask, wavelength, sky and telluric arrays. It excludes flagged pixels, edges and low signal, removes a smoothed local continuum and scans log wavelength from −140 to +140 km/s. The best 1 km/s step is refined within ±1 km/s at 0.02 km/s spacing. A synthetic 42 km/s displacement checks the sign and scale. Analysis and code used computational assistance.

These observations come from the Sloan Digital Sky Survey V at Apache Point Observatory. We thank the SDSS Collaboration, its participating institutions, the Astrophysical Research Consortium and the University of Utah's computing center. The Alfred P. Sloan Foundation, Heising-Simons Foundation, National Science Foundation and participating institutions support SDSS-V. [Full SDSS acknowledgment and citation guidance](https://www.sdss.org/collaboration/citing-sdss/) · [APOGEE data reduction](https://www.sdss.org/dr20/software/pipelines/apogee/)
