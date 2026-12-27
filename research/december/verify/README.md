# A test in an additional TESS sector

Zeel Patel · December 28, 2026 IST · Exploratory, unreviewed

The two December dips fall where the earlier TESS timing placed them. The planned January pointings miss this field. Ground observations can test which star fades with much finer angular resolution.

## What the December pixels show

The 20.15665269-day clock from sectors 6, 33 and 87 gives two cycle 144 centers. Times are barycentric Julian dates on TDB minus 2,457,000. The [December data](https://mast.stsci.edu/tesscut/api/v0.1/astrocut?ra=92.0301168&dec=0.703441&y=13&x=13&units=px&sector=111) already existed. This calculation used an additional archival sector unseen in the original fit. It was not a prospective observation. The [local plan](unopened.txt) was recorded after examining the timestamps, flags and WCS, before this measurement read the new flux values. Its [local hash and clock record](frozen.sha256) are provided for transparency. They are not an external registration.

| Event | Center | Usable frames in fixed window | Loss, electrons per second | Loss per thousand of aperture flux | Distance from A, pixels | Distance from B, pixels |
|---|---:|---:|---:|---:|---:|---:|
| Dec 11, shallow | 4386.36740079 | 61 | 15.53 | 2.59 | 0.181 | 1.369 |
| Dec 14, deep | 4389.01287017 | 60 | 36.00 | 6.00 | 0.191 | 1.399 |

A denotes TIC 232274475 at 92.0301168°, +0.703441°. B is TIC 232274485 at 92.035717639°, +0.7104279708°. The small aperture includes light from both. These fractional losses cannot be interpreted as the intrinsic depths.

The original 13 × 13 TESScut file contained 8,228 frames through December 15, covering both events. Each ±3-hour window contains 108 exposures at 200-second cadence. Each has 90 with quality zero, 12 with flag 32 and six with flag 40. In both windows the largest interval between good midpoints is about 13.3 minutes. No downlink gap spans either minimum.

I used finite pixels in frames with QUALITY zero. Each frame loses a scalar background estimated from its outer two-pixel border. I interpolated a baseline image between pixelwise medians 0.18 to 0.36 day either side, then averaged baseline minus measurement within 0.0847 day of each center. The table reports the 3 × 3 sum around zero-based column 6, row 7. Position is the centroid of positive losses in columns 3 through 8 and rows 4 through 8. The [shallow](shallow-diff.csv) and [deep](deep-diff.csv) difference images retain negative residuals. The centroid depends on the chosen box, background, spacecraft motion and astrometry. Nearby or unresolved sources remain possible.

The time refinements in [offsets.csv](offsets.csv) are exploratory. A four-pixel core, columns 6 and 7 by rows 6 and 7, gave centers about 0.5 to 1.8 minutes early across 12 local fits per event. Across all four apertures the shifts span about 9 minutes early to 4 minutes late. The optimizer searches only ±39 minutes and uses a generalized Gaussian with a local slope. This is a sensitivity test, not a blind search, error bar or exact eclipse timing. I used the FITS TIME column as delivered. The field-level barycentric correction can differ from the exact source correction by several seconds.

## Why January needs other telescopes

The [MIT mission schedule](https://tess.mit.edu/tess-year-9-observations/) and [NASA sector table](https://heasarc.gsfc.nasa.gov/docs/tess/sector.html) give the following dates. [tess-point](https://github.com/tessgi/tess-point) uses the spacecraft attitude, focal-plane model and active CCD boundaries. An independent [MAST sector query](https://mast.stsci.edu/tesscut/api/v0.1/sector?ra=92.0301168&dec=0.703441) returned sectors 6, 33, 87 and 111 as of this check.

| Event dates | Sector | Projection |
|---|---|---|
| Dec 11 and 14 | [111](https://tess.mit.edu/observations/sector-111/) | Camera 1, CCD 4, approximately column 588, row 888 in the full frame. The archive confirms the detector. |
| Jan 1 and 3 | [112](https://tess.mit.edu/observations/sector-112/) | Outside all four cameras. Nearest optical axis 31.59° away. |
| Jan 21 UTC and Jan 23 UTC (the latter Jan 24 IST) | [113](https://tess.mit.edu/observations/sector-113/) | Outside all four cameras. Nearest optical axis 56.04° away. |

Dates and pointings are provisional. Even the nearest sampled detector perimeter points are about 15° and 40° away in sectors 112 and 113. No location near a chip seam changes the January conclusion under this plan. [boresights.csv](boresights.csv) transcribes the three-decimal MIT spacecraft attitudes and camera axes, including [sector 110](https://tess.mit.edu/observations/sector-110/) for comparison. The [projection](coverage.csv) uses illuminated pixels, columns 45 through 2092 and rows 1 through 2048. Perimeter estimates sample 17 positions per edge for each of 16 detectors. No velocity aberration is applied. Fractional pixel predictions serve only for field placement. The photometry uses the archive WCS.

## Replay

Run in this folder with Python 3.14 and the versions in requirements.txt.

```sh
python -m pip install -r requirements.txt
python verify.py
python project.py
```

The offline input [windows.npz](windows.npz) contains 950 frames within 0.55 day of either center. Each has the delivered time, quality bits, 32-character exposure and processing prefix from FFI_FILE, and measured FLUX pixels. The xy array holds the two source projections from the original cutout WCS. The two scripts write the CSV tables in place.

Use `python verify.py --download` to compare a fresh MAST result with the local snapshot, or `python verify.py --fits path/to/cutout.zip` for a local ZIP or FITS. Only the two time windows are checked, allowing extra dates to arrive. Matching requires identical image IDs, detector positions, flags and pixel values in both windows, and midpoints within 0.01 second. The script reports WCS differences. Header changes alone do not invalidate the check. If a later release recenters the grid, provide a larger [17 × 17 cutout](https://mast.stsci.edu/tesscut/api/v0.1/astrocut?ra=92.0301168&dec=0.703441&y=17&x=17&units=px&sector=111). Revised pixels or flags need a new analysis.

Data from NASA TESS via [MAST TESScut](https://mast.stsci.edu/tesscut/). [Sector 111 original file index](https://archive.stsci.edu/missions/tess/download_scripts/sector/tesscurl_sector_111_ffic.sh). [TESS mission archive](https://archive.stsci.edu/missions-and-data/tess). The archive data retain their providers' terms. This independent work used computational assistance.
