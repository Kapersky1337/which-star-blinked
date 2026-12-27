# Does the Kiso signal survive a different measurement?

**Zeel Patel · TIC 232274475 · December 28, 2026 · Unreviewed analysis**

It does. A brightened on December 11, 2019 and dimmed on December 31, 2019. The December 5, 2020 decline is smaller and less distinct from the comparison stars. This check fits the shape of a star to the same Kiso images used in the aperture analysis. It adds no observing nights.

| UTC date | Usable stacks | Last minus first, mag | Empirical profile, mag | Control scatter, mag | Controls changing at least as much |
|---|---:|---:|---:|---:|---:|
| 2019 Dec 11 | 5 | −0.439 | −0.442 | 0.161 | 0 of 16 |
| 2019 Dec 31 | 2 | +0.409 | +0.398 | 0.125 | 0 of 16 |
| 2020 Dec 5 | 5 | +0.170 | +0.170 | 0.095 | 2 of 16 |

Positive means fainter. Control scatter is the sample standard deviation of the 16 changes obtained by leaving each comparison out of its own reference group. These stars share images and many are fainter than A. Their ranks are descriptive. They do not give a false alarm probability.

The December 11 measurements relative to the first were 0, −0.106, −0.303, −0.370 and −0.439 mag. The series starts about an hour after the predicted minimum. The December 31 points are about 2.71 and 0.51 hours before the next predicted deep minimum. The profile fit gives 31% less flux between those points. The main aperture analysis gives about 43% less. **The size of the December 31 change depends on how the sky is measured.** The stellar profiles were unusually wide that night. Allowing local sky curvature gives 41% less. A single pair cannot measure full eclipse depth or timing.

[All changes](summary.csv) · [Individual exposures](epochs.csv) · [Control stars](controls.csv) · [Stack quality](quality.csv) · [Sky around B](ring.csv)

## Method

The [local plan](plan.md) predates inspection of the intensity arrays. Its [timestamp and digest](recorded.txt) are local records. The detailed shape cuts, exact fitting radii and exploratory checks below were implemented after seeing the images. The final code uses the main replay's exposure midpoints and propagates catalog positions to each date.

1. Start with the parent analysis's 26 stacks from detector 121. Two December 31 pointings miss A. Three off-event stacks lack enough stars for a profile or alignment. Every attempt appears in the quality table. The usable set consists of 12 event-night stacks and nine off-event stacks.
2. Fix comparison positions from Gaia DR3. Use G 14 to 17.25, RUWE below 1.4, at least 15 arcsec from B, and no catalog neighbor within 8 arcsec brighter than G + 3. This gives 16 comparisons including C and D. Keep A and B out of the reference group.
3. Learn an elliptical Moffat point spread function with fixed exponent 3.5 from 22 bright peaks per usable stack, all beyond 170 pixels from A. Also build an empirical profile from the median aligned shapes of those stars. Fit a common astrometric translation from the comparison stars. At the translated positions, fit the amplitude and a tilted background within eight pixels. Fit nearby catalog sources together when their centers lie within 8.5 pixels. Exclude pixels at or above 26,000 ADU. B approaches clipping on several stacks and serves only as a diagnostic.
4. Convert fitted amplitudes into instrumental magnitudes. Subtract the median of the 16 same-frame comparison changes from A's last minus first magnitude. For the additional off-event check, subtract each star's own same-season reference median first. Select stacks more than 7.2 hours from both clocks within 50,000 exposure IDs of the night. This selects six references for 2019 and three for 2020. The resulting changes from the mean of the first two to the mean of the last two magnitudes are −0.330, +0.426 and +0.159 mag. December 31 has one valid stack per side. The aperture study uses its own flux estimator and ensemble.
5. Inspect width changes of ±15%, a five-pixel core, no astrometric shift, a quadratic sky, an empirical profile, floating centers and exclusion of pixels more than one pixel toward B. The ranges across all nine methods are −0.442 to −0.410, +0.378 to +0.579 and +0.101 to +0.175 mag. Varying comparison color or brightness, or omitting one comparison, preserves all three directions.

## Checks and limits

Free centers on the 12 event-night stacks stay within 0.23 detector pixel of A after local alignment. In an exploratory check, rotate the fitted position about B every 20 degrees at constant separation. Fourteen locations per pair lie over seven pixels from any listed star with G below 19. None of their absolute changes reaches A's. These local sky tests are correlated. They cannot exclude an unresolved blend or a spatially localized artifact.

The approximate endpoint noise estimates are 0.068, 0.076 and 0.040 mag. They combine a local sky estimate and an illustrative shot term for an average of twelve exposures at 0.23 electron per ADU with a median reference error estimated from the comparison scatter. The calculation ignores pixel covariance, background model bias and profile error. Refer to the measured control scatter and sensitivity ranges when interpreting these numbers.

## Replay

First run the parent Kiso analysis so that `../raw/` contains the 26 FITS stacks and `../gaia.csv`, `../targets.csv` and `../frames.csv` are present. This script reads those inputs locally. It performs no archive requests. From this folder in an environment with Python 3.11 or newer, run

```sh
python -m pip install -r requirements.txt
python replay.py
```

Use `python replay.py --source path/to/kiso --out path/to/new/results` to use another local input folder and save a separate copy of the tables. The replay checks all five tables, including every exclusion. Numeric checks allow small floating point differences. The quality table uses zero-based pixels. The summary's `percent_change` is the flux change relative to the first exposure. Its `edge_mag` is the separate off-event normalized estimate. The ring table expresses signed changes in units of A's fitted initial amplitude. Zero degrees marks A.

## Credit

Based on public [Tomo-e Gozen](https://tomoe.mtk.ioa.s.u-tokyo.ac.jp/data.html) stacked images from the 1.05 m Kiso Schmidt telescope, Kiso Observatory, Institute of Astronomy, University of Tokyo. Positions and stellar parameters from [ESA Gaia and DPAC](https://www.cosmos.esa.int/web/gaia/dr3) via [CDS VizieR](https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=I/355/gaiadr3). The parent analysis supplies the NASA TESS timing model. Archive terms remain with the providers. Analysis used computational assistance.
