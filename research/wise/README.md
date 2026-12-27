# Three infrared measurements near predicted dips

**Zeel Patel · TIC 232274475 · December 28, 2026 · Independent, unreviewed archival analysis**

The three faintest of 287 WISE and NEOWISE W1 measurements that passed the fixed quality cuts fall within 21 minutes of three centers calculated from a TESS clock. The exposures date to 2016 and 2017. **I noticed the ranking after inspecting the data.** The planned test of the deeper event had just one usable exposure. Its within-visit randomization result was inconclusive.

| Exposure UTC | Center predicted from TESS, UTC | Minutes from center | W1 magnitude | Local baseline | Loss in mag |
|---|---|---:|---:|---:|---:|
| 2016-03-08 07:17:49 | Mar 8 07:37:57 | −20.14 | 13.531 ± 0.037 | 13.2160 | 0.3150 |
| 2016-09-25 21:14:03 | Sep 25 21:15:31 | −1.47 | 13.588 ± 0.041 | 13.2265 | 0.3615 |
| 2017-03-08 18:53:13 | Mar 8 18:47:52 | +5.36 | 13.645 ± 0.062 | 13.2345 | 0.4105 |

W1 measures light near 3.4 microns. The changes correspond to about 25%, 28% and 31% less flux relative to those local baselines. The quoted uncertainties come from each single-exposure catalogue measurement. They do not include uncertainty in the baseline, blending or other systematic errors. The first two points fall near the shallower clock and the third near the deeper one. A single measurement cannot time a minimum or determine the full depth.

[All six in-window exposures in both bands](visits.csv) · [Ranking with exclusions](rankcheck.csv) · [Source requests and checksums](sources.csv)

## What was set in advance

The [local plan](plan.txt), [timestamp](recorded.txt) and [hashes](freeze.sha256) preceded the first IRSA source queries for this test. This record is local, without an independent timestamp. The clock uses two epochs of 1483.80941343 and 1486.45488281 plus integer multiples of 20.15665269 days, all in BJD TDB minus 2,457,000. The [clock table](clock.csv) includes the earlier 2015 cycle −60. Its September 8 and 11 centers were missed. September 2015 observations occurred on the 24th and 25th.

The fixed windows extend 0.0847 day either side of each center. I used the median of at least four measurements in the same visit at least 0.18 day from both streams as baseline. A gap over three days starts a new visit within each release. The primary statistic takes the median in-window change within a visit and then across visits. I did not adjust either epoch, period or window to match the infrared data.

- **Deep W1.** One usable event exposure and six baseline points, all six after the event. The observed 0.4105 mag loss is the largest of seven possible one-point assignments. The exact one-sided tail is 1/7. The planned 10,000 label permutations gave 0.1414. Even injecting a uniform extra 0.30 mag into the assigned in-window samples beat the null 95th percentile only 14.13% of the time. This test has very little power and is conditional on catalogue detection.
- **Clock shifts.** Of 2,000 shifted clocks, 1,781 had at least one usable exposure and visit. Six matched the observed deep score, none exceeded it. Those six are neighboring shifts of the same clock that select the same exposure. The shifts are correlated. Counting them as independent trials would be misleading. [Test results](tests.json)
- **Shallow W1.** Four accepted exposures across three visits give a median visit loss of 0.315 mag. Two observations in March 2019, about 110 minutes before and 79 minutes after the center, show much smaller changes of 0.027 and 0.075 mag. A faint March 6, 2017 frame carried a moon flag and was excluded. [Every stream and comparison](summary.csv)

## Could a different star or an artifact explain this?

The three highlighted detections lie 0.30, 0.31 and 0.11 arcsec from the catalogue position of A. All three have one fitted component, W1 grade A, frameset quality 10, no moon or single-exposure artifact flags and W1 reduced chi-squared below one. They remain the three faintest in [three stricter selections](sensitivity.csv). Without the quality cuts other frames rank among the faintest. There were 315 matches within two arcseconds and 28 W1 rejections, leaving 29 original WISE and 258 NEOWISE W1 measurements.

The bright star B is 32.23 arcsec away. It changed by +0.011 and −0.006 mag on the first two W1 frames. On the third, its W1 profile fit failed the fixed cut. C and D changed by +0.076 and +0.003 mag respectively on that frame. W2 is noisy, and C's W2 change on the third frame was as large as A's. The bands share exposures. W2 supplies no independent confirmation.

The separate early AllWISE multiepoch reduction carries a [possible diffraction-spike flag](https://irsa.ipac.caltech.edu/data/WISE/docs/release/AllWISE/expsup/sec2_1a.html) at A in both bands. None of its 29 A frames survive the fixed cuts and none sample a predicted window. AllWISE duplicates the earlier sky coverage and is kept separate. The later NEOWISE event frames have clear single-frame flags. Catalogue astrometry and flags cannot exclude a blend or image artifact. This analysis does not include pixel-level confirmation or establish a binary.

All six in-window frame IDs seen at any of the four positions had a detection at A. Off-event, A was found on 301 of 320 such frame IDs. This denominator cannot capture exposures missed at all four positions. [Frame recovery](recovery.csv) · [Counterpart audit](matches.csv) · [Positions](targets.csv)

## Reproduce from IRSA

Run in this directory with Python 3.10 or newer. The first script fetches 20 small cones from [NASA/IPAC IRSA](https://irsa.ipac.caltech.edu/Missions/wise.html) and verifies a SHA-256 digest of sorted source records, excluding temporary request headers and row order. Raw files stay in a local cache. The second script recreates the derived tables and checks the [frozen inputs](freeze.sha256).

```sh
python -m pip install -r requirements.txt
python source.py
python replay.py
```

IRSA's [midpoint corrections](https://irsa.ipac.caltech.edu/data/WISE/docs/release/NEOWISE/expsup/sec2_1a.html) precede conversion from MJD UTC to barycentric time. I used the center of Earth as an approximation to the spacecraft. A separate table reader and Earth ephemeris projection check all 315 matched W1 timestamps and ranks. Numerical agreement does not measure absolute clock accuracy. No five-second timing perturbation changes the window assignments.

**Sources.** WISE and NEOWISE data products via NASA/IPAC IRSA, including the [NEOWISE final release](https://irsa.ipac.caltech.edu/data/WISE/docs/release/NEOWISE/), [quality guidance](https://irsa.ipac.caltech.edu/data/WISE/docs/release/NEOWISE/expsup/sec2_3.html) and [AllWISE photometry](https://irsa.ipac.caltech.edu/data/WISE/docs/release/AllWISE/expsup/sec3_1a.html). WISE was a UCLA and JPL/Caltech project. NEOWISE was a JPL/Caltech project. NASA funded both. Positions from [ESA Gaia and DPAC](https://www.cosmos.esa.int/web/gaia/dr3). Clock from NASA TESS via [QLP at MAST](https://archive.stsci.edu/hlsp/qlp) in the field of TIC 232274485. [Original timing context](https://doi.org/10.3847/1538-4365/ae5b6c/data2). Archive terms remain with their providers. Analysis used computational assistance.
