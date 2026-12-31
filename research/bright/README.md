# Is the brightest star making the dips?

Zeel Patel, a researcher · 31 December 2026 · Archival checks, unreviewed

TESS recorded two dips in light measured for TIC 232274485, called B. A much fainter star, TIC 232274475 or A, is just 32.2 arcseconds away. What if B itself really were one of the two eclipsing stars?

**That explanation has trouble with both the missing light and the motion of the bright star.** The tests below make different assumptions. They do not identify the components of a binary, measure the velocity of A, or exclude a fainter unresolved pair. The predicted events in January are still separate tests.

## 1. A pair that bright would block more light

For the 24 earlier eclipse geometries, the TESS Sector 6 observations constrain the pair to less than 6.7% of the recorded aperture light. We even allow the two true losses to reach 1% each. This calculation permits timing errors of 30 minutes, either radius assignment and a range of centrally brightened discs. It depends on the specified geometries and surface brightness limits. The later sector gives a similar answer.

[See the two light measurements, assumptions and proof](light/README.md) · [Why a ten-day repeat fails](../half/README.md)

## 2. Two nearly identical velocities can be a coincidence

Two infrared survey spectra centred on B give catalogue velocities differing by 0.029 km/s. Their dominant absorption patterns also line up closely after correcting for the observer's motion. The first visit has ambiguous assignment flags. Neither spectrum measures A.

One constructed orbit that matches the eclipse times gives precisely the same velocity on both survey dates. It predicts very different eclipse durations from the earlier shape fits. Two dates alone cannot settle the question.

[Compare the SDSS-V spectra](visits/README.md) · [Reproduce the counterexample](PHASES.md)

## 3. Gaia looked on 21 dates

The 28 valid Gaia velocities span 4.11 km/s. We asked whether an edge-on binary could match the timing and these velocities if B supplied one consistently tracked set of lines. We allowed either star to supply the lines, a free velocity offset, a total mass of at least one solar mass and a smaller-to-larger mass ratio of at least 0.10.

Even keeping just 12 measurements on 11 dates, and varying the period, gap and epoch, each tested model misses at least one measurement by at least 5.11 km/s. That is a numerical lower bound under the stated assumptions. It is not a statistical significance. Blends can hide moving lines.

[See the full parameter ranges and replay](MOTION.md) · [The earlier test at A was inconclusive](../rv/README.md)

## What would change the interpretation?

A resolved dip on B with a stable comparison at A would directly challenge our working interpretation. A repeat at A would support the position, but still allow a closer unresolved neighbour. Only phase-resolved measurements at A can test its own line motion.

[December difference images](../december/) · [Independent Palomar check](../twice/localize/) · [Dated observing plan](https://github.com/Kapersky1337/which-star-blinked/tree/4b21e0e9ce3b615a4d102bfc8b0789ff5ebf345b/research/january)

Data credits and replay instructions are in each linked note. The light and velocity checks use public TESS, SDSS-V and Gaia data. ChatGPT and coding agents assisted with software, computation, independent checks and writing. No new observer files enter these calculations.
