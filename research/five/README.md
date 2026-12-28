# Keep a fifth star in the frame

Zeel Patel, a researcher · December 28, 2026 · Unreviewed field guide with computational assistance

[Rotate the chart](https://kapersky1337.github.io/which-star-blinked/five.html) · [Coordinates](stars.csv) · [DS9 markers](../../five.reg) · [Earlier field measurements](../twice/)

Compare A against C and D separately. E has a brightness close to A, so it provides a useful check when the background is bright. B is much brighter and can saturate. Use separate short exposures for B if necessary.

## A false dip with a known cause

Let A have unit flux. Set C, D and E from their magnitudes relative to A. Take a clean first exposure. In the second, leave the same amount of sky light s inside each equal-area aperture after subtraction. The second-to-first ratio of A against the geometric mean of C and D is

    (1+s) sqrt(C D / ((C+s)(D+s))).

[check.py](check.py) solves for the positive s that makes this ratio 0.9. All stars are steady. The table shows the change from the first exposure to the second. Positive means the first star in a pair looks fainter relative to the second.

| Experiment | Sky per aperture as % of A | A minus mean of C,D (mag) | C minus D | A minus E | D minus E |
|:---|---:|---:|---:|---:|---:|
| I | 37.26 | +0.1144 | −0.0118 | +0.0216 | −0.0868 |
| V | 26.11 | +0.1144 | +0.0163 | −0.0263 | −0.1488 |
| R | 30.12 | +0.1144 | +0.0125 | −0.0008 | −0.1215 |
| A alone loses 10% with clean sky | 0 | +0.1144 | 0 | +0.1144 | 0 |

These are constructed examples. They do not estimate the chance of an error on a given night or explain the archival dips. Actual errors may differ between apertures. E is bluer, so differential extinction can also shift these comparisons. Check blank apertures, nearby sky annuli, crowding, seeing, detector linearity, filter and air mass. Agreement cannot exclude a problem specific to A or a change shared by all comparison stars.

## Sources and replay

Run `python3 check.py` in this directory to regenerate [examples.csv](examples.csv) with the standard library. The I, V and R columns in [stars.csv](stars.csv) use i_jkc_mag, v_jkc_mag and r_jkc_mag from the [Gaia Synthetic Photometry Catalogue](https://gaia.aip.de/metadata/gaiadr3/synthetic_photometry_gspc/) for each listed Gaia DR3 source ID except B. These synthetic Johnson-Cousins estimates are for planning only. Use instrumental magnitudes for the actual comparison. See [Gaia Collaboration, Montegriffo et al. (2023)](https://doi.org/10.1051/0004-6361/202243709). Coordinates and G magnitudes come from [the field table](../twice/contrast/field.csv). Positions are at reference epoch 2016.0, without proper motion propagation.

The display uses Zwicky Transient Facility r exposure 285442050 from Palomar on October 25, 2024 via [NASA/IPAC IRSA](https://irsa.ipac.caltech.edu/Missions/ztf.html). We selected a sharp field 409 image away from the predicted minima. The header seeing is 1.56 arcseconds. [payload.py](../../web/five/payload.py) contains the archive cutout URL and SHA-256 digest. It uses the FITS world coordinate system to sample a 227 by 227 north-up tangent grid at one arcsecond per pixel, east left, centered on A. Bilinear interpolation and an inverse hyperbolic sine stretch are for display only. The rings identify stars. Choose apertures on the original data.

To rebuild, install NumPy, SciPy and Astropy in a Python environment. Run `npm install` in [web](../../web/), then `cd five` and `python3 build.py`. An optional argument supplies a local copy of the matching cutout. The page embeds display values and open font licenses. The [original four-star file](../../field.reg) remains available.

This work uses data from the ESA Gaia mission, processed by the Gaia Data Processing and Analysis Consortium, and ZTF observations from the Samuel Oschin Telescope. See the [archive study](../twice/) for data acknowledgments.
