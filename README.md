# Which star blinked?

**Zeel Patel, a researcher · 28 December 2026**

[Try the telescope data](https://kapersky1337.github.io/which-star-blinked/) · [Check your sky](https://kapersky1337.github.io/which-star-blinked/visibility.html) · [Field guide](guide.pdf) · [Orbit and caveats](orbit.pdf)

One faint star lost about a third of its red light in a Palomar exposure. Three red dips in the neighborhood of TIC 232274485 localize near **TIC 232274475**, a much fainter star 32 arcseconds southwest. The aim is to test whether the same star fades again at a predicted time. The suggested pairing of two dips in a possible eccentric binary remains unconfirmed.

## The dip that didn’t happen · December 31, 2026

[Try the December 4 test](https://kapersky1337.github.io/which-star-blinked/half.html). An unchanged deep eclipse every 10.078 days should have left another dip. TESS took 61 usable measurements in that interval. Compare the three dates and see why two different periods could still fit the [seven measured times](research/half/).

## January test plan · December 31, 2026

[Read the prediction and decision rules](research/january/) before the January observations. One same-camera comparison is the primary test. A failed control, a brightening and a flat comparison each have their own outcome. The [measurement code](research/january/reduce.py) and [counterexample](research/january/counterexample.json) are available now. No January results are included here.

## Keep a fifth star in the frame

[Rotate the finder to match your camera](https://kapersky1337.github.io/which-star-blinked/five.html). In a simulation, a steady star appears to lose 10% of its light while two comparison stars agree to within 0.012 magnitudes in I. A fifth star in the field helps reveal the sky error. [Calculation and sources](research/five/) · [Five DS9 markers](five.reg) · [Original four markers](field.reg)

## Two hours apart

[Compare four more Palomar images](https://kapersky1337.github.io/which-star-blinked/twice.html). On November 6, 2025 two green exposures bracketed the predicted center. The target was 33.2% and 30.6% fainter relative to nearby stars. A third green exposure five cycles later shows a 31.4% loss. An earlier red image supports a separate two-star check because the third comparison sits at the detector edge. [Methods, timing and source images](research/twice/).

## Could two stars look like one?

[Rotate a hypothetical pair](https://kapersky1337.github.io/which-star-blinked/shape.html) through 66 Gaia visits. The ordinary images vary much less with scan direction than expected for a fixed pair 100 to 300 milliarcseconds apart, if each star contributes at least 30% of the G light and their image profiles match. Closer or fainter companions remain possible. [Methods and limits](research/shape/).

[Counting the light directly](research/strips/) in the original Gaia strips gives drops of 11.40%, 14.74% and 5.13% in the same three shallow visits. This checks a different measurement of the same exposures. The smallest drop is sensitive to background estimation.

## Five looks at a fading star

[Can you erase the fade?](https://kapersky1337.github.io/which-star-blinked/kiso.html) On December 5, 2020, the Tomo-e Gozen survey at Kiso Observatory in Japan caught five readings approaching the predicted shallow minimum. The last two averaged less light than the first two for all 1,378 pairs of selected field stars. Only 904 choices preserved every downward step. These are different ways to check the same five images.

[The measurements and replay](research/kiso/) include an imperfect repeat on the following night, two deeper-event windows from 2019 and a [separate profile fit](research/kiso/psf/). Only two useful exposures covered December 31. Methods give roughly 31% to 43% less light in the later one. The decline is clearer than its size.

## Rewind 205 cycles

[Search the ground observations](https://kapersky1337.github.io/which-star-blinked/rewind.html). In a scan of 739,841 trial periods from 2 to 60 days, the strongest peak for A in ASAS-SN falls near 20.157 days. Both reductions of the same survey agree. The brighter neighbor peaks elsewhere. The [search](research/sweep/) used no TESS dates. I knew the TESS result when I designed it. With the TESS dates restored, [14 of 15 deep windows](research/skypatrol/) show less light than usual at A. September 14, 2022 is the exception.

Three [infrared readings](research/wise/) stand out on the earlier clock. A [check of the original images](research/infrared/) finds less light at A in the same exposures. Two [SkyMapper nights](research/skymapper/) before TESS also show lower readings in both i and z. The evidence is sparse. The data include flagged observations and negative results. None of these results establishes the orbit or priority.

[Can you hide a star?](https://kapersky1337.github.io/which-star-blinked/hide.html) Rotate a hypothetical source through the three Gaia scans. [Positions during the dips](research/motion/) show no unusual displacement, but the scans leave a poorly measured direction. [What color disappeared?](research/color/) Gaia flagged light from B in two of the three color comparisons. The remaining shift is smaller than the ordinary scatter.

## December 28 update

[Two dips. The same four pixels.](https://kapersky1337.github.io/which-star-blinked/december.html) The earlier clock placed both December events in an additional TESS sector. Both show up near the fainter star. Explore the effect of flagged frames and [reproduce the measurements](research/december/). The planned January TESS pointing misses this field.

[Watch the field in 15 seconds](https://kapersky1337.github.io/which-star-blinked/which-star-dimmed.mp4). The star map uses Gaia DR3 coordinates with stylized marker sizes. The curves show the same 20-minute bins as the interactive. Crosses indicate the [positive difference centroids](research/december/verify/fixed.csv) in the wider measurement. The map is a diagram. The time series is measured. No sound.

## What the other archives show

A second set of 25 Palomar cutouts covers [five shallow visits on three nights](research/shallow/) and their comparison images. One strong red exposure lost about 10% of its light. Another was consistent with no change. The combined difference lands near A, as do the earlier red images in the deeper windows. There are now 50 distinct cutouts across the two tests.

[Gaia spectra gave an inconclusive result](research/rv/). The actual dates did no better than many shuffled dates. A useful independent test would be [spectroscopy on January 2 and 13](research/spectra/) around 04:50 UTC, when a common orbit would put the stars at very different relative velocities. There is no measured orbit.

## Have a test exposure?

[Check your field](https://kapersky1337.github.io/which-star-blinked/check.html) reads plate-solved FITS images on your own device and exports differential measurements. Start with the five Palomar exposures or choose your own. Review [technical limits and tests](web/quick/) and the [three-star comparison check](research/comparisons/). All three red dips survive against each reference separately. Make sure the comparison stars are steady on the night.

## Help test the prediction

The provisional center is **January 3, 2027 at 15:56 UTC**. The most useful continuous coverage is roughly 10:25 to 21:25 UTC. The minimum search alone spans about 13:55 to 17:55 UTC. These are planning margins. The center could shift.

- Center on 06h 08m 07.23s, +00° 42′ 12.4″ ICRS. The proposed source has r around 15.5. [Four positions](targets.csv) include two comparison candidates. Confirm stability, linearity and separation on your instrument.
- A red series with 2 to 5 minute sampling would help. Record the UTC midpoint, filter, exposure, uncertainty and image quality. Take separate short frames for the brighter neighbor. [Blank log](observations.csv)
- [Offer a time window or share a public report](https://github.com/Kapersky1337/which-star-blinked/issues). Include a UTC interval and filter. State whether you are offering coverage or reporting a completed sequence. Avoid private details, precise locations and proprietary data. Flat light curves are useful. Keep the original images and calibration files.
- A shallower dip is predicted January 1 at 00:26 UTC. The star will be close to the horizon in Ahmedabad at that time. The [visibility planner](https://kapersky1337.github.io/which-star-blinked/visibility.html) covers both dates.

[Local windows for eight cities](windows.csv) · [Download DS9 markers](field.reg) · [Minimum search calendar](minimum.ics)

The circles in the DS9 overlay identify four stars. Choose apertures based on the seeing and sampling. The optional calendar event is tentative, has no alarm and spans the minimum search only. The site windows sample geometric visibility at one-minute intervals with the star at least 30° up and the Sun at least 18° down. They make no assumptions about scheduling or weather.

## What the data support

A TESS timing rule picked out the three faintest red and two faintest green measurements among 634 accepted ZTF points across three nights. The ranking is retrospective. Green has fewer than the three planned observations per band. [Move the timing windows](https://kapersky1337.github.io/which-star-blinked/timing.html) or [read the original selection note](timing.pdf). Its four-hour selection interval was an archival search width. For actual observing allow about six hours plus baseline and timing drift.

[Remeasuring 25 ZTF images](research/frames/loss.csv) gives three losses of 32.27%, 34.92% and 22.86% in red. An alternative reduction with five other comparison stars gives [similar results](research/checks/stability.csv). Omitting a control with a flagged detector pixel changes 34.92% to 34.61%. The bright neighbor saturates in every event image. [Difference imaging](research/centroid/README.md) localizes the missing red light within a few tenths of an arcsecond of the proposed source. A closer unresolved companion remains possible.

The proposed 2.64547 day gap is 13.12% of a 20.15665 day period. If these are opposite eclipses of one edge-on Keplerian binary, the [timing method of Dong, Katz and Socrates](https://arxiv.org/abs/1201.4399) implies a minimum eccentricity near 0.62. Inclination, timing drift and misidentification matter. Nine of 24 trial shapes violate the available light under a two-uniform-disc interpretation. The other trials do not establish an orbit.

In [Kostov et al. Table 3](https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J%2FApJS%2F279%2F50%2Ftable3&-out.max=unlimited) only 2 of the 4,035 rows with both timings have a smaller fractional gap. In [Tang et al. Table 1](https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J%2FAJ%2F170%2F356&-out.max=unlimited) the count is 4 of 514. These are separate, selected samples. Neither comparison is a global ranking. Both targets already appeared in [Kostov et al. Table 2](https://doi.org/10.3847/1538-4365/ade2d8/data1). Priority and classification are open.

## Reproduction

The public site works without installation. To reproduce the calculations use Python 3.14 in a clean environment, install the packages in [requirements.txt](research/requirements.txt) and run the following from the repository root.

```sh
python -m pip install -r research/requirements.txt
python research/replay.py
```

The replay downloads the 25 public IRSA science cutouts and checks them against the [source manifest](research/frames/sources.csv). It uses fixed Gaia coordinates, median sky and fractional apertures, regenerates the plotted detector grids, reruns the centroid checks and fits the reduced TESS time series in [profiles.json](research/orbit/profiles.json). [Input FITS records](research/orbit/sources.json) document the original TESS products. Archive updates may change hashes. The catalog comparison uses the two catalog links above, saved in research/orbit/catalogs with the filenames given in [counts.py](research/orbit/counts.py). Run that script from research/orbit. The initial results are in [comparison.json](research/orbit/comparison.json).

To rebuild the interactive after running the replay, install the dependencies in web with npm and run `python build.py` there. To regenerate rewind.html and hide.html from the released measurements, run `python build.py` in web/sweep and web/motion after installing the web dependencies. The site uses local fonts. It does not collect observer locations.

## Sources and credit

Independent, unreviewed work by Zeel Patel with computational assistance. Data from the [Zwicky Transient Facility](https://irsa.ipac.caltech.edu/Missions/ztf.html) at Palomar via NASA/IPAC IRSA, NASA TESS via MAST including [TESS-SPOC](https://archive.stsci.edu/hlsp/tess-spoc), [QLP](https://archive.stsci.edu/hlsp/qlp) and [T16](https://doi.org/10.17909/8nxx-tw70), [ESA Gaia and DPAC](https://www.cosmos.esa.int/web/gaia/dr3), and catalogs via CDS VizieR. The investigation began with timing information from [Roth et al.](https://doi.org/10.3847/1538-4365/ae5b6c/data2). Survey data and third-party material retain their own terms.
