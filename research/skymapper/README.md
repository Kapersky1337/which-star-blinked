# Two nights before TESS

Zeel Patel · 28 December 2026 · Unreviewed analysis with computational assistance

**In both SkyMapper i and z, the two faintest clean readings of TIC 232274475 landed inside two windows predicted from later TESS data.** One night caught the approach to a deep minimum. The other caught the predicted shallower event. These are five usable images on two nights. This is a retrospective check against another telescope.

| Night, UTC | Window | Filter | Hours from predicted center | Fainter by | Rank, faintest first | After field correction |
|---|---|---|---:|---:|---:|---:|
| 25 Nov 2017 | Deep | i | −2.15 | 0.075 mag | 2 of 22 | 0.077 mag |
| 25 Nov 2017 | Deep | z | −2.12 | 0.070 mag | 2 of 24 | 0.065 mag |
| 22 Jan 2018 | Shallow | g | −1.26 | 0.090 mag | 2 of 19 | 0.088 mag |
| 22 Jan 2018 | Shallow | i | −1.24 | 0.116 mag | 1 of 22 | 0.123 mag |
| 22 Jan 2018 | Shallow | z | −1.23 | 0.098 mag | 1 of 24 | 0.098 mag |

[All window measurements](results/windows.csv) · [Full phase series](results/phase-series.csv) · [Test the clock](results/clock-shifts.csv)

Each rank uses all qualifying visits in the same filter. A positive magnitude difference means less light than the median outside both events. These snapshots measure individual phases. The relative size of these losses does not establish which minimum is deeper.

## What could mislead us?

- **Three exposures fail the primary cuts.** A red image on 22 January has three masked pixels. On 14 February 2018, two points within eight minutes of the predicted deep center look about 0.59 and 0.48 mag faint. Both have [flag 16 for compromised aperture data](https://skymapper.anu.edu.au/data-release/dr4/) and lie near the detector edge. The central eight-pixel radii appear unmasked, which does not clear the flags. We exclude all three. Four further ultraviolet or violet exposures recorded nearby stars without a matched A detection. [Image checks](results/header-check.csv) · [Missing detections](results/missing.csv)
- **Calibration matters.** A January 8 g image puts A 0.233 mag below normal while the local field shifts by 0.238. On January 22, the g loss shrinks to 0.008 mag when compared only with the original C and D stars. These references also have gaps. The i and z pattern is more persuasive. The bright neighboring star B is frequently saturated or masked.
- **There are just two independent nights.** Moving both windows together around 10,000 evenly spaced phases, 1,332 offsets covered at least two nights. Of these, 86 tied or exceeded the observed mean of nightly medians, 0.085 mag. Of those 86, 83 were within six hours of the original clock. Adjacent shifts select the same visits. This count is a sampling diagnostic, not a discovery probability. A one-hour delay in the clock loses all five clean measurements. Requiring grade 1 images alone leaves only the November night. [Phase-grid checks](results/phase-grid.csv)
- **The fixed windows depend on the older period remaining valid.** Neither night establishes an eclipse midpoint. The test does not measure a period change, prove a binary orbit or demonstrate a planet. Further imaging of both stars is worthwhile.

## Cross-checks

A post hoc test uses nearby stars chosen by position, coverage and out-of-window photometric stability. Across the same five exposures, the target's mean of nightly medians is 0.085 mag. The highest of 24 comparisons is 0.0354 mag. In only i and z, 41 matched stars reach at most 0.0495 mag, versus 0.0897 for A. The four-arcsecond aperture estimator on the same images gives positive losses from 0.063 to 0.107 mag in all five cases. These checks share exposures, and comparison stars were selected for stability. [Matched field test](results/matched-controls.csv) · [Apertures](results/aperture-check.csv)

The original Pan-STARRS search found **no visits inside either window**. All 92 detections within two arcseconds of A belong to object 108840920301264596. The closest are 5.97 h before a deep center and 7.99 h after a shallow center. No qualifying time appeared in the 95 warp timestamps either. [Coverage](results/ps1-coverage.csv) includes neighboring detections. The [Palomar Transient Factory](https://irsa.ipac.caltech.edu/Missions/ptf.html) sources and light curve queries returned no rows at A. The NOIRLab service did not return usable data during this check. These are coverage or access limits, with no information about the depth of an eclipse.

## What was fixed

The [initial plan](plan.md) predates the single-visit queries in this analysis. It uses TESS-only QLP times of 1486.45488281 and 1483.80941343 BTJD for deep and shallow, period 20.15665269 days and half-widths three and two hours respectively. The [SkyMapper criteria](sky-criteria.md) were recorded after the timestamps were checked and before comparing the eclipse fluxes. The [local comparison plan](ensemble.md) followed inspection of A through D. Local checksums record the versions. They are not independent timestamps or a registered study.

- SkyMapper DR4 astrometry matches object 76637964. Of 98 visits, 84 passed the clean cuts and 83 had enough baseline. Select clean flags and no masked pixels, centroid within one arcsecond, PSF magnitude uncertainty above zero and at most 0.10857 mag. Use a baseline of at least three observations in the filter, all over six hours from both minima. Report dispersion as 1.4826 times the median absolute deviation. The phase scan recalculates the target baseline at each trial. Positive clock shifts move predictions later.
- Comparison stars used for the field correction lie 40 arcsec to 5 arcmin from A. Require five or more clean out-of-window observations, median 14 to 17.5 mag and scaled scatter at most 0.06 mag. Subtract the same-chip median displacement on that frame. The five clean visits have 63 to 128 such stars. The secondary field phase scan holds these comparison estimates fixed. The primary phase test uses uncorrected target photometry.
- The [SkyMapper metadata](https://skymapper.anu.edu.au/table-browser-standalone/dr4/) give exposure start MJD. For all eight event images we verified UTC in the original headers, added half the exposure and converted to BJD on the TDB scale at the position of A using Astropy and Siding Spring coordinates. Subtract 2,457,000 to obtain BTJD. The [PS1 FAQ](https://outerspace.stsci.edu/spaces/PANSTARRS/pages/298812205/PS1%2BFAQ%2B-%2BFrequently%2Basked%2Bquestions) identifies TAI midpoint times for detections. Use Haleakalā for the correction. Warp-list times are approximate coverage indicators only.

## Replay

Python 3.11 or newer in a virtual environment. Run from this directory.

```sh
python -m pip install -r requirements.txt
python fetch.py
python replay.py
```

[Archive requests and digests](sources.json) list 41 public inputs, about 4.7 MB. Downloads go to the ignored cache directory. The fetcher checks original bytes or normalized contents for row order, time-varying metadata and image headers. Results go to the results directory. Missing temporary archive responses can be retried by rerunning the fetcher. Tested with Python 3.14, NumPy 2.5.5, Astropy 8.0.3 and Requests 2.34.2. No catalog copies or FITS images are distributed here.

## Data and credit

[SkyMapper Southern Survey DR4](https://doi.org/10.25914/5M47-S621) · [Onken et al. 2024, PASA 41, e061](https://skymapper.anu.edu.au/publications/2024/skymapper-southern-survey-data-release-4/) · [ASVO data access](https://skymapper.anu.edu.au/how-to-access/). Credit to the Australian National University SkyMapper team, the Australian Research Council and its LIEF partners, Astronomy Australia Limited, the Australian Government and the National Computational Infrastructure. Formal papers should include [the full required acknowledgment](https://skymapper.anu.edu.au/how-to-cite/).

[Pan-STARRS1 DR2](https://outerspace.stsci.edu/spaces/PANSTARRS/overview) from the PS1 Science Consortium and University of Hawaiʻi via STScI and NASA MAST. [Detection flags](https://outerspace.stsci.edu/spaces/PANSTARRS/pages/298812465/PS1%2BDetection%2BFlags). PTF through NASA/IPAC IRSA. The clock uses NASA TESS data reduced by the MIT Quick-Look Pipeline. Coordinates use ESA Gaia DR3.
