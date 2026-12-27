# Two predicted dips on the same four TESS pixels

Zeel Patel · 28 December 2026 IST · Sector 111 instrumental checks · Exploratory analysis with computational assistance

At both pre-existing prediction times, the patch around TIC 232274475 has the largest decrease among 144 possible two-by-two patches in this cutout. Every pixel in that patch gets fainter. The same sky structure, pointing system, camera and exposures underpin these tests. They support a recurring source near the fainter position. They cannot establish a unique object, a binary orbit, a first discovery, or an isolated star's percentage loss.

## What survived the checks

| Cadence selection | Shallow loss | Deep loss | Largest comparison | Comparisons at least as large, shallow / deep |
| --- | ---: | ---: | ---: | ---: |
| Quality zero, field corrected | 16.31 | 32.04 | 11.46 | 0 / 0 of 370 |
| Quality zero, no correction | 16.08 | 31.91 | 159.38 | 24 / 11 of 370 |
| All flags kept, field corrected | 16.08 | 32.38 | 172.42 | 14 / 6 of 640 |
| All flags kept, no correction | 16.07 | 32.37 | 4818.37 | 62 / 39 of 640 |

Units are electrons per second summed across four pixel losses. The comparison windows overlap heavily. The counts are descriptive. A bright changing background early in the data dominates some comparisons. Even after correction, the comparison centered at BTJD 4371.48050 has a larger decline with all flags included. Its estimated background change is about 3,301 electrons per second per pixel in absolute value. Other parts of that frame change even more. No quality-zero comparison places its largest two-by-two decrease on the proposed patch. Five all-flag comparisons do, each with a loss under 1.94.

## Reproduce

[Download the exact TESSCut request from MAST](https://mast.stsci.edu/tesscut/api/v0.1/astrocut?ra=92.0301168&dec=0.703441&y=13&x=13&units=px&sector=111) and save it beside the scripts as `sector111.zip`. Alternatively replace that filename with the path to the extracted FITS. Archive data can change. The original FITS SHA-256 was `62bf1ec4403b98306e62cabfe7bc2aa2ef8fdaff68b3d17eef63573751cf1776`. The script reports a different digest if a new download changes. The original cutout is a partial sector, ending at BTJD 4390.35126.

Run `python3 verify.py` for an offline check of the included tables with the standard library. For a full recomputation, use a virtual environment. Tested with Python 3.14, NumPy 2.5.5 and Astropy 8.0.3.

```sh
python3 -m pip install numpy astropy
python3 check.py sector111.zip --out recomputed
python3 verify.py recomputed
```

## How to read the evidence

The [analysis plan](plan.md) was saved before this control analysis inspected the new file. The other research work supplied the positions and timings. This was an internal plan, with no external registration or blinding to the proposed answer. The aperture geometry, exact field estimator and additional tests are implementation choices.

- [Windows](windows.csv) use the supplied TIME values in BTJD, with predicted centers 4386.36740079 and 4389.01287017. Compare the median in the central ±0.07 day with a straight interpolation between medians 0.18 to 0.42 day away on either side, using each interval's median observation time. Positive loss means fainter. The interpolation is per pixel. Sum the four signed losses to get loss4. The raw4 column applies the same test to uncorrected FLUX.
- For background subtraction, each pixel's reference level is its median in quality-zero frames more than 0.6 day from either prediction. Take the lowest quartile of those levels, 43 pixels. Subtract from every pixel in every frame the median excursion of those 43 pixels from their respective levels. The all-flags comparison retains this same reference definition. Archive FLUX_BKG and both position-correction columns are zero throughout. They give no measurement of background or pointing here.
- Comparison centers step by 0.025 day beginning 0.42 day after the first timestamp. Omit centers within 0.6 day of either predicted center and require at least ten exposures in each of the three intervals. A repeated event near a control flank or missing frames can affect these summaries.
- [Loss maps](maps.csv) use zero-based column x and row y. WCS places faint A at (6.435, 6.737), bright B at (4.912, 6.476). The four cells use x and y each in {6, 7}. A and B in the window table refer to the nearest individual pixels. The field named first equals one if this patch has the largest loss among all 144 patches. The largest_far field uses patch centers farther than 2.25 pixels from A. Broad pixel responses mix light from different sources.
- [Quality values](flags.csv) show 4,398 of 8,228 exposures have quality zero. Of 61 frames in each central interval, 49 and 52 pass. The closest sample to the deep center has quality 32. The nearest passing frames bracket it at BTJD 4389.00865 and 4389.01791. The exact central flux is unknown. Neither local window contains the 2048 flag. No assumption of perfectly steady pointing follows.
- [Sensitivity checks](sensitivity.csv) split alternate cadences and hours, mask up to five neighboring frames on either side of each flagged frame, change the central half-width and remove common variations learned from pixels farther than 2.25 pixels from A. The component fits use the whole exterior or its x = 2 to 5 and y = 4 to 9 subset, with two, five or nine components. Training uses the same quality-zero reference frames or their subset after BTJD 4384. The four signed losses remain positive throughout. These tests reuse the images and were chosen after inspection.

Data credit goes to NASA TESS, the Science Processing Operations Center and [MAST TESSCut](https://mast.stsci.edu/tesscut/). See [MIT Sector 111](https://tess.mit.edu/observations/sector-111/) and [mission flag documentation](https://tasoc.dk/docs/release_notes/tess_sector_80_drn112_v01.pdf#page=14). The latter illustrates earlier quality conventions. The calculations use the numerical flags present in this file.
