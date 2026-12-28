# Inside a point of light

Zeel Patel, a researcher

[Interactive study](https://kapersky1337.github.io/which-star-blinked/point.html#candidate) · [Model and assumptions](Method.md)

**Gaia DR4 3122969749986493568, TIC 232272476** shows a recurring change in the shape of its image with scan direction. The fitted axis is near 128° east of north, modulo 180°. A two-source interpretation is one possibility. No second source has been resolved. This is a different star from the January 3 target.

Run `python3 -B check.py` with NumPy and SciPy to verify the harmonic, refit the four reference comparisons from the derived per-visit measurements, and check the seven additional calibrators. To regenerate contrasts from local ESA epoch image tables, save the public CSVs listed in [sources.csv](sources.csv) under inputs/ with each letter as the filename, such as X.csv. Then run `python3 -B check.py --inputs`. Exact file hashes are checked first. No detector image samples are included.

The [additional comparison set](locked/masked-check.csv) had six small residuals and one miss near 40°. It was a masked comparison inside the analysis, without external preregistration. The catalogue harmonic gives a smaller RMS error overall. See the interactive study for attribution of each published measurement, including the differences between individual epochs and compiled literature values. The [35 reference controls](locked/comparison-controls.csv) show why a positive fit alone is insufficient. Findings are unreviewed and include computational assistance.

This work uses data from the [ESA Gaia mission](https://www.cosmos.esa.int/web/gaia) processed by the [Gaia Data Processing and Analysis Consortium](https://www.cosmos.esa.int/web/gaia/dpac/consortium). Funding for DPAC has been provided by national institutions, in particular the institutions participating in the Gaia Multilateral Agreement.
