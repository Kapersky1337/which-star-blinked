# Check your field

[Run the local checker](https://kapersky1337.github.io/which-star-blinked/check.html) · [Field guide](../../guide.pdf) · [Comparison stars](../../research/comparisons/)

Use this for a test exposure and a first look at a series. Each file is read into local memory. Only four small cutouts and selected header values are used. The browser makes no requests for entered data. Local downloads omit file names. Exported tables remain on your device. The file index refers to the order received by the browser.

## Limits

Use uncompressed 2D primary FITS images with 8, 16, 32, −32 or −64 BITPIX. The plate solution must put RA along the first celestial axis and declination along the second. The code recognizes common linear TAN, TAN-SIP and TPV conventions. Other conventions may fail or misplace the apertures. Check the overlaid circles. Fluxes use the same fixed-position 16 × 16 subpixel quadrature and 8 to 12 pixel sky annulus as the [Python replay](../../research/frames/flux.py). Each stamp is 29 pixels on a side. Saturation is assessed by comparing the peak in the aperture to SATURATE in the same units. Inspect the linearity and saturation criteria independently. A missing flag is not a guarantee.

Use a single instrument, filter and time convention. The magnitude comparison uses the geometric mean of C and D. The plot centers each series separately on its median. It does not fit an eclipse, estimate uncertainties, mask neighbors, reject poor exposures, correct for differential extinction, or infer which exposures are out of eclipse. Save raw frames, record seeing and confirm the UTC clock, comparison stars and proper motions before interpreting the results. Separate measurements of B require shorter unsaturated exposures. The chart cannot replace a reduction that handles a variable PSF or drift.

## Test and build

From this directory, after running the repository replay to retrieve the 25 ZTF cutouts, use Python with [the science dependencies](../../research/requirements.txt) and Node 24 with npm.

```sh
(cd .. && npm install)
python compare_wcs.py
python check_fits.py
python sample.py ../..
python build.py
```

The first test compares four projections per frame to Astropy plus 240 synthetic points. The second verifies primary FITS types, missing pixels, invalid files, time fields, 400 measured aperture fluxes and their saturation flags. The sample regenerates four cutouts from each of five public exposures. It uses the position and photometry of a previously measured event. The app opens with those example stamps in observation order. The final step writes check.html at the repository root.

Independent, exploratory work by Zeel Patel with computational assistance. Data from the [Zwicky Transient Facility](https://irsa.ipac.caltech.edu/Missions/ztf.html) via NASA/IPAC IRSA and [ESA Gaia DR3 and DPAC](https://www.cosmos.esa.int/web/gaia/dr3).
