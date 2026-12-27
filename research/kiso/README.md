# Five looks at a fading star

**Zeel Patel · 28 December 2026 · Independent archival analysis with computational assistance. Unreviewed.**

[Choose the comparison stars](https://kapersky1337.github.io/which-star-blinked/kiso.html) · [Individual measurements](epochs_used.csv) · [26 original exposure links](sources.csv) · [Separate profile fit](psf/)

On December 5, 2020, five six-second stacks from Japan sampled the approach to a predicted shallow minimum near TIC 232274475. I measured the light at A against two nearby stars C and D. Averaging the last two measurements gave **13.8% less light** than the first two. The wider reference field gave **13.2% less**. The data are sparse and the sizes of individual steps are uncertain.

## Try to erase the fade

I tested every single star and every pair from the 53 selected comparisons on that night. At four pixels, all 53 single references and all 1,378 pairs put the last two measurements below the first two on average. Only 29 single references and 904 pairs preserved every downward step. The different references reuse the same five images. There is no statistical significance attached to those counts.

[All reference choices](switches.csv) · [Sensitivity to aperture size](radii.csv) · [Individual comparison tracks](tracks.csv)

Star numbers are one-based, ordered by increasing Gaia source ID within each night's accepted list. The [interactive data](explore.json) give those IDs and the unnormalized ratios for each single comparison. Pairs use the geometric mean of comparison fluxes. For each display, divide by the median ratio measured in accepted off-event frames in the same observing season. For the wider reference, normalize each comparison by its own baseline median, then take the median of the normalized comparisons. Each grey curve omits its own star from that ensemble.

## Three nights in the archive

I used the [earlier TESS timing rule](../december/) and inspected the Kiso archive dates before measuring any images. I chose two predicted deep events with potential coverage on one side of minimum, plus a five-visit shallow approach. This is a targeted, retrospective check. It does not count independent trials or claim a new binary. Times below are UTC. Negative changes indicate fading. Changes compare the average of the final two readings with the average of the initial two. For December 31, just one usable reading per side was available.

| Night | Stacks on target | Hours from model center | Against C and D | Wider field |
|---|---:|---:|---:|---:|
| Dec 11, 2019 | 5 | +0.99 to +3.03 | +33.1% | +21.0% |
| Dec 31, 2019 | 2 | −2.71 and −0.51 | −43.1% | −43.6% |
| Dec 5, 2020 | 5 | −2.70 to −0.25 | −13.8% | −13.2% |

- **Check the next night.** I noticed a comparison at nearly matching air mass after examining the results. Compare the second and fifth stacks on December 5 against two at similar heights on December 6. The wider-field ratios change by −11.89% and −3.94%, respectively. Dividing the ratios leaves −8.27%. [Aperture range and references](matched_night.csv). The two intervals are about 91 and 89 minutes. One such comparison cannot isolate the atmosphere.
- **Check the image shape.** The [profile fit](psf/) finds the same direction on all three nights. For December 31 the central profile estimate is a 31% fall, compared with about 43% in apertures. Two measurements cannot establish the event depth or time. The December 11 recovery is especially sensitive to background and reference choice. At radius five, 3 of 1,326 pairs even reverse its direction.
- **Check the field.** A and B are roughly 27 pixels apart. B approaches the detector ceiling in some frames. Its wings may affect the sky estimate. Another catalog position lies 5.36 arcseconds from A. Crowding, changes of seeing, color, atmosphere, and calibration all matter. The Kiso filter field reads BLANK. A direct comparison with Palomar r or Gaia G assumes more than the data support.
- **Check the forecast.** These visits do not establish whether both dips come from the same orbit. The [January 3 request](https://kapersky1337.github.io/which-star-blinked/#observe) asks for repeated measurements on a matching night as well as during the possible event.

## How the samples were chosen

The initial [archive search](https://tomoe.mtk.ioa.s.u-tokyo.ac.jp/data/archive/query/) used a 10 arcminute radius, then 24 arcminutes for field centers around 92.0301165°, +0.7034401°. Archive positions can differ from detector centers. [Timing plan](plan.md) · [Nights and aperture](selection.md) · [Wider comparison added after initial measurements](ensemble-plan.md). These are local method notes. There was no external preregistration. The release covers the three primary nights, without an exhaustive search for other visits.

The [26 selected files](sources.csv) include 14 event candidates. Stacks 214882 and 215260 missed A. Nine of 12 off-event frames set the final baselines. After seeing very faint frames I required positive counts at three radii and a four-pixel sum greater than five times the estimated local sky noise at A, C and D. This excluded 197914, 218953 and 429602. The [positive-only sensitivity run](positive-changes.csv) keeps the latter two and gives qualitatively similar directions. Treat the local sky estimate as a quality diagnostic. It omits shot noise and correlated errors.

Use the released TAN-SIP projection with catalog proper motions. Sum pixel centers within four pixels after subtracting the median in the 8 to 13 pixel annulus. [Frames](frames.csv) · [Fluxes](flux.csv) · [Aperture checks](changes.csv) · [Baseline pairs](baseline_pairs.csv). For times use header UTC plus half of the single exposure and half of the eleven 0.5 second frame spacings. Apply the light travel correction with Astropy at Kiso. The [rolling shutter correction](https://tomoe.mtk.ioa.s.u-tokyo.ac.jp/docs/analysis/timestamp/) is omitted. The headers lack TRLSTEP. Interpret phase to minutes.

I selected [69 candidate stars](region.csv) from [Gaia DR3 via VizieR](https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=I%2F355%2Fgaiadr3&-c=92.0301165+%2B0.7034401&-c.rs=510&-out=Source%2CRA_ICRS%2CDE_ICRS%2CGmag%2CBP-RP%2CpmRA%2CpmDE%2CRUWE&-out.max=unlimited&-sort=Gmag). The [selection code](wider.py) includes the exact cuts. Requiring useful measurements throughout the season leaves 52 and 53 references. These stars are candidates for comparison, with no assumption that all are constant.

## Replay

In a fresh directory with the files here, install [the pinned astronomy packages](../requirements.txt) and curl. Run the following with Python 3.14. The first run retrieves about 235 MB of Kiso FITS files. The second script checks the published profile fits. Keep identifiers as text.

```sh
python3 replay.py
python3 verify.py
python3 psf/replay.py
```

The replay uses the supplied 69-star selection. For a catalog selection check, save the linked VizieR response as region.tsv before running. Archive responses and numerical environments can change. File hashes are checked before the reductions run.

Based on public [Tomo-e Gozen](https://tomoe.mtk.ioa.s.u-tokyo.ac.jp/data.html) stacked images from the 1.05 m Kiso Schmidt telescope, Kiso Observatory, Institute of Astronomy, University of Tokyo. Positions from ESA Gaia and the Gaia Data Processing and Analysis Consortium via CDS VizieR. Original data remain under their respective terms.
