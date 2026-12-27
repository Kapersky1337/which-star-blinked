# Where did the infrared light go?

**Zeel Patel · TIC 232274475 · December 28, 2026 · Unreviewed archival analysis**

Three 7.7 second NEOWISE exposures caught star A unusually faint near predicted eclipse centers. Measuring the images directly gives **26%, 30% and 29% less W1 light** at A. The much brighter neighbor B, 32.23 arcseconds away, changed by less than 2% in its own aperture each time.

These are the same exposures highlighted in the catalog analysis. I chose them after seeing the catalog result. This checks whether the signal survives a different measurement of those pixels. It supplies no new observations or independent significance test.

| Exposure UTC | W1 loss at A | W1 loss at B | A using a fitted profile | Usable A controls |
|---|---:|---:|---:|---:|
| 2016 Mar 8 07:17:49 | 25.9% | 0.5% | 26.9% | 9 |
| 2016 Sep 25 21:14:03 | 30.1% | 1.7% | 29.1% | 7 |
| 2017 Mar 8 18:53:13 | 28.7% | 0.3% | 29.6% | 3 |

A was fainter than every usable same-visit comparison exposure on each occasion. The scatter of A's comparison magnitudes was 0.074, 0.041 and 0.019 mag. These are small samples. The scatter does not measure the uncertainty of a single exposure. The second and third visits have usable controls only after the event. Two March 2016 controls are adjacent frames 11 seconds apart.

[Frame list](frames.csv) · [All aperture and profile comparisons](differences.csv) · [Signed image differences](registered.csv) · [Aperture measurements and flags](photometry.csv)

## The hardest frame

On March 8, 2017 the W1 catalog profile fit for B failed its quality cut. B is therefore a diagnostic on that frame. Only two matched A and B controls survive the primary pixel cuts together, too few to report their paired difference. The fitted profiles have four matched controls and give a 0.375 mag change in A relative to B. C also dimmed by 0.103 mag that day. A still dimmed by 0.262 mag relative to C and 0.393 mag relative to D.

A missing pixel 1.5 detector pixels from A contributed an estimated 5.4% of its expected aperture signal in the model. Excluding the missing area from both the event and the comparison images still gives 27.0% less light. A separate exploratory check uses only an entirely unflagged central disk of radius 1.35 pixels and gives 28.2% less light. No completely unflagged 2.5 pixel aperture result exists for this event. The other two event apertures at A have no flagged pixels.

## Measuring the images

The [initial plan](plan.md) and [23 frame identifiers](frames.csv) were fixed locally before image inspection. The [mask rules](masks.md) came after the first mask checks and before aperture extraction. [Local times](recorded.txt) and [hashes](freeze.sha256) document that sequence without external registration.

- Use the three W1 detections of A closest to the predicted centers among catalog detections passing the companion quality cuts. Include every same-visit off frame where A, B, C and D all passed. Visits split at gaps longer than three days. The Gaia DR3 positions at epoch 2016 remain fixed. The script converts ICRS to the header's FK5 J2000 frame and projects through each image's distortion model.
- Use period 20.15665269 days with centers at 1483.80941343 and 1486.45488281 in BJD TDB minus 2457000. The event half-window is 0.0847 day. Controls lie at least 0.18 day from both streams. Subtract 0.57 seconds from each MJD UTC header time following [IRSA timing guidance](https://irsa.ipac.caltech.edu/data/WISE/docs/release/NEOWISE/expsup/sec3_2.html#obstime). Approximate the spacecraft by Earth's center for the barycentric correction toward A. The replay verifies frame times and window assignments.
- Sum a radius 2.5 pixel disk with 32 by 32 edge sampling. Subtract the median sky at radii 5 to 8 pixels. Correct small holes in finite coverage with a centered Gaussian of 0.95 pixel sigma integrated across each pixel. Reject a missing model fraction above 10%. Check different radii, a smaller sky annulus, sky facing away from B, masks and an unweighted Gaussian with a local background plane fitted within four pixels. These profiles approximate the instrumental response.
- The instrumental magnitudes use the frame zero point without an aperture correction. Compare each one with the median magnitude of at least three applicable off frames. A positive difference in mag means dimmer. The fraction lost is one minus ten raised to −0.4 times the magnitude difference. Paired comparisons use only shared frames. Blank cells mean unavailable. The leave-one-out ranges require three remaining controls. Omitting one reference changes A's March and September 2016 losses by less than 0.007 mag.

## Reading the signed maps

[grids.json](grids.json) contains only normalized differences. Each 33 by 33 grid is centered at index 16,16 with north up, east left and a sample spacing of 0.6875 arcsec. Each star has its own normalization. Positive means the event was fainter. Null means missing support.

Subtract local sky, project each image to the same grid by bilinear interpolation and require all four input pixels to be finite and unflagged. At each location, subtract the event value from the median of at least three valid controls. Divide the displayed residuals by the peak of that star's local reference image. To compute integrated losses, sum signed residuals and divide by the reference sum over exactly the same supported disk of radius 6.875 arcsec.

This retains 100%, 100% and 76% of A's disk, giving losses of 24.1%, 30.1% and 27.0%. B's corresponding values are +1.0%, +1.0% and −0.9%. Image shape and alignment can produce positive and negative lobes around bright B. A's strongest local deficit falls within one grid step of the expected position in each case. Each native pixel spans about 2.75 arcsec. Oversampling cannot establish a subarcsecond location. The positive-only centroids are constrained to the search disk and can be biased by gaps.

An exploratory [ring check](ring.csv) rotates the A aperture around B in steps of 30 degrees at the same separation. A lost 223, 250 and 245 digital numbers in the strict-mask apertures. Every one of 29 usable rotated controls changed by less than 73 in absolute value. Four controls failed on the last frame. These positions largely sample sky and share background pixels. They check for broad changes around B. They cannot rule out a localized artifact, another source blended with A or a different cause of dimming. One exposure per event cannot establish an eclipse shape or depth.

## Replay

Use Python 3.11 or newer in a fresh environment. Run these commands from this folder. The downloader makes 46 sequential public [IRSA IBE cutout requests](https://irsa.ipac.caltech.edu/ibe/docs/wise/neowiser/p1bm_frm/) totaling about 4 MB. It reuses files already present. The requested square is 112 pixels across. Some returned cutouts include a boundary pixel or end at the detector edge. All four apertures and sky annuli fit.

```sh
python -m pip install -r requirements.txt
python fetch.py raw
python measure.py raw replay
python localize.py raw replay
python ring.py raw replay
python verify.py raw replay
python check.py replay
```

[fetch.py](fetch.py) constructs each public URL from the scan and frame number. [pixels.csv](pixels.csv) records SHA-256 digests of the intensity and mask arrays in row-major, big-endian 32-bit form. The verification script reintegrates the circular apertures with numerical quadrature. All 85 usable measurements out of 92 agreed within 0.0007 mag. The other seven failed the coverage cut in both implementations. The final check compares all six outputs with this release. Optionally reconstruct the original frame list with `python frame_selection.py path/to/epochs.csv reconstructed.csv` after running the companion catalog analysis.

## Data and credit

This work uses the [NEOWISE-R Level 1b images](https://doi.org/10.26131/IRSA147) and [single-exposure source table](https://doi.org/10.26131/IRSA144). NEOWISE is a NASA-funded project of the Jet Propulsion Laboratory at Caltech and the University of California, Los Angeles. Caltech operates the NASA/IPAC Infrared Science Archive with NASA funding. See the [NEOWISE acknowledgments](https://irsa.ipac.caltech.edu/data/WISE/docs/release/NEOWISE/expsup/sec1_6b.html), [IRSA acknowledgments](https://irsa.ipac.caltech.edu/ack.html), [image cautions](https://irsa.ipac.caltech.edu/data/WISE/docs/release/NEOWISE/expsup/sec3_2.html) and [mask definitions](https://irsa.ipac.caltech.edu/data/WISE/docs/release/NEOWISE/expsup/sec4_2a.html#maskdef).

Positions come from [ESA Gaia and DPAC](https://www.cosmos.esa.int/web/gaia/dr3). Timing draws on NASA TESS data via [QLP at MAST](https://archive.stsci.edu/hlsp/qlp) in the field of TIC 232274485. See the [earlier timing context](https://doi.org/10.3847/1538-4365/ae5b6c/data2). Archive terms remain with the providers. This release contains code and derived measurements. Analysis used computational assistance.
