# Can a single visit identify a deep fade?

Zeel Patel, a researcher · Private archive test · December 28, 2026

## Decision fixed before reading extra images

Use three times the sky-subtracted counts of A divided by the summed counts of C, D and E from one red exposure. This compares A with the arithmetic mean of its three neighbors' fluxes. Let Q below one flag a possible deep fade. Use clean controls, review the images, and always prioritize the change against a matching night on the same telescope. A flag is an instruction to check. No detection follows from the ratio alone.

I chose this rule after looking at differential magnitudes of A against different combinations of C, D and E in the public ZTF catalog. All three known deep red images and no other complete clean red catalog row passed. The fourth lowest Q came from the known shallower event. The goal is to find counterexamples, missing events and failure modes using pixels in the public archive. This is a local plan, with no external timestamp or preregistration.

* Check every public ZTF r image listed by IRSA at A, including the 199 outside the original 322 red catalog exposures. Use the existing January measurement engine. Keep the image, centroid, aperture and noise rules. Primary table requires zero image infobits and no frame or A,C,D,E measurement flags. Do not require unsaturated B. Retain secondary and failed measurements separately. Do not use the result of a reference shift check to remove counterexamples. Summarize primary, 3″ and 5″ apertures. Do not tune the threshold to this sample.
* Test the previous clock, 20.15665269 days from 1486.45488281 (BJD TDB minus 2457000), with the existing ±0.0847 day deep interval and separate earlier center 1483.80941343. Report events outside the intervals explicitly. Coordinates and UTC exposure midpoints come from the archive. Prioritize deep and shallow images for all filters, adjacent comparison images and the full r set, with failures and omissions recorded. Green and i are exploratory only.
* The 1072 image metadata rows are already known, including counts, field IDs and date range. The 634 original catalog exposures, selected science cutouts and other published archive studies are known. Extra images are outside the earlier clean source table. Surveys can overlap in time. The January result is still in the future.
* None of this can establish a binary orbit, an eclipse or a secure detection based on a lone visit. A direct false positive is possible from bad pixels, aperture losses, a contaminating neighbor, filter response or a variable reference. Treat brighter and fainter cases symmetrically when inspecting controls.
