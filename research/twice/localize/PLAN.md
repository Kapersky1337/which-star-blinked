# Four candidate ZTF exposures

Zeel Patel, a researcher · 28 December 2026

I already know all four candidate IDs, the first aperture measurements, the truncated aperture of D in field 1454 and the local star field. This is a retrospective image validation. No external preregistration.

- Use the four comparison visits selected by [the image search](../contrast/select_images.py) for each time group. Require zero image flags, the same band and the same camera. Check that the exact field, CCD and quadrant match and each reference is over six hours from both prior minima. The November 2025 visits share the same reference set. Keep all four per group and report individual sensitivity.
- Primary test adapts the earlier 0.5 arcsec empirical PSF cross-convolution with C and D on field 409 and C and E on 1454, using an 8 arcsec search radius for the positive residual peak. Exclude D throughout field 1454 because it is at the edge. Repeat with alternate control stars, two PSF radii, each reference, and each reference left out. E differs in color. F serves as a separate comparison star. It is fainter with a neighbor around 7.5 arcsec away.
- Test each comparison star with independent kernels and each ordinary A against the other three. Repeat the same peak search on nulls, also retaining fixed-center residuals. Recover injected signals on, toward and away from the nearest cataloged object. Treat all these tests as correlated and empirical.
- Independently check event direction and rough location with a direct fit on native pixels, based on the flux-weighted photocenter difference between baseline and candidate after registration on other stars. Note all sign disagreements. Report every event. No decision about an orbit or a binary follows.
