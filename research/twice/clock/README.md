# Which exposures fall in the timing windows?

Zeel Patel, a researcher

**The same eight additional images qualify under every timing test below.** The 1,072 distinct ZTF exposures include 634 from the earlier series and 438 others. The fixed clock selects 13 in the deep window and five in the shallow window. The earlier series accounts for five of each. All eight additions fall in the deep window, across five dates. This check concerns timestamps only.

| UTC date | ZTF exposure | Filter | Cycle | Minutes from center |
| --- | ---: | --- | ---: | ---: |
| 2020-03-01 | 115517097 | g | 21 | −101.77 |
| 2022-12-24 | 218328350 | r | 72 | +80.42 |
| 2025-11-06 | 323133980 | g | 124 | −51.21 |
| 2025-11-06 | 323142333 | g | 124 | +69.08 |
| 2026-02-15 | 333214878 | i | 129 | −14.76 |
| 2026-02-15 | 333220396 | g | 129 | +64.70 |
| 2026-02-15 | 333223706 | r | 129 | +112.35 |
| 2026-03-07 | 335225758 | i | 130 | −86.05 |

[All 18 selected times](selected.csv) · [All 1,072 signed margins](all.csv) · [Clock tests](conventions.csv)

## What changes near a boundary?

The fixed centers are 1486.45488281 and 1483.80941343 in BJD TDB minus 2,457,000. Add an integer multiple of 20.15665269 days. Keep a midpoint within ±0.0847 day, or 121.968 minutes, of the nearest center in either series.

Among the 438 additional images the closest edge is 577.12 seconds away, exposure 333223706. The closest excluded one is 3,226.90 seconds outside. Even a simultaneous change of up to 60 seconds in each epoch and four seconds in the period leaves the additional set unchanged. This is an arithmetic margin, independent of the physical accuracy of the clock. For cycle n, moving a center by at most a seconds and the period by at most b seconds moves the prediction by at most a + |n| b seconds. [Margin calculation](stability.csv)

Two earlier exposures are less robust. Green 67139646 lies 47.11 seconds inside. Moving the deep epoch later by a minute drops it. Shortening the period by four seconds drops 318850194 from the shallow window. The nearest excluded image overall, 175738328, lies 296.02 seconds outside.

## Do December timings alter the result?

December supplies one center per class. Two independent epochs and a shared period cannot be fitted from those two times alone. I therefore held the period fixed and shifted each series to its December center, once per pair of the [48 stored TESS reductions](newcenters.csv). Five versions dropped 67139646 and 43 retained all 18. In a separate test I fitted two epochs and one common period to five historical centers plus each December pair by unweighted least squares. Of 48 versions, 27 dropped 67139646 and 21 retained all 18. No other membership changed. These reductions reuse the same photons. Their counts have no probability interpretation. [All 96 tests](refits.csv)

## Header check and replay

* I computed UTC midpoints using OBSJD plus half the requested exposure. The [55 available header extracts](headers.csv) include all 18 selected images. Their OBSJD values match the positional query. For the 18, averaging SHUTOPEN and SHUTCLSD gives times 0.63 to 1.43 seconds later than the adopted midpoints. All 55 keep the same classifications. [Source product paths](products.csv)
* For all 1,072 rows, using start or end instead of midpoint leaves the selection unchanged. Using the archive date string or the fractional date in the filename also leaves it unchanged, although the filename can differ from OBSJD by almost 65 seconds. [Timing differences](offsets.csv)
* The earlier series’ BJD values match **start** times to within 0.5 millisecond. They precede these midpoints by approximately 15 to 90 seconds. The stored delta column exactly matches a separate calculation with epoch 1486.45 and period 20.1569 days to the precision recorded. I recomputed both residuals from scratch. Replacing all 634 midpoints with the earlier BJDs leaves all 18 memberships unchanged.
* [clock.py](clock.py) projects the Earth’s barycentric position and rotating observatory vector onto the fixed ICRS direction 92.0301165°, +0.7034401°. It uses ERFA epv00 and c2t06a with UT1, zero polar motion and the Palomar coordinates from the headers. A second calculation using Astropy’s light travel time agrees within 0.023 millisecond. Both share time and ephemeris libraries. Agreement is a calculation check, not absolute timestamp accuracy.

Run *python3 clock.py* here with the [tested dependencies](requirements.txt). No network or image downloads are needed. The four reduced input tables retain only identification and timing fields. [Original and reduced hashes](inputs.csv) identify the source snapshots. [gather.py](gather.py) is optional and can rebuild these extracts from local copies. Its arguments are the ZTF source folder, the December timing folder and one or more FITS folders with files named by exposure ID.

The archival inputs come from [ZTF at NASA/IPAC IRSA](https://irsa.ipac.caltech.edu/Missions/ztf.html), the [earlier timing table](https://kapersky1337.github.io/which-star-blinked/research/times.csv), [historical TESS centers](https://kapersky1337.github.io/which-star-blinked/research/december/timing/individual.csv) and the [December TESS reductions](https://kapersky1337.github.io/which-star-blinked/research/december/timing/newcenters.csv).
