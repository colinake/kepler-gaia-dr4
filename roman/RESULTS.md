# Roman commissioning imaging of the period-matched KOIs: results (29 Dec 2026)

Separate from, and later than, the RNAAS note (AAS85303) and its archive (tag v1.1.0, doi:10.5281/zenodo.25366021). Nothing here was used there.
Not peer reviewed; not independently reviewed.

Data: Roman WFI program 1087 (Dataset E), F146, 28 s frames. The PSF comes from about 90 stars per target on the same detector within
minutes of the host frame. Figure: `fig_roman.png`.

## KOI-5833: no neighbour that could make the dip at 0.8-3.6"

A 783 ppm dip needs a star within 7.8 mag of the host even if it is totally eclipsed. At least 90% of injected stars are recovered to
8.5 mag at 0.8", 9 at 1.0", and at least 9.5 at 1.2-3.6" (the grid stops there). Nothing is detected. Inside about 0.7" is not excluded.

**The 6.9" neighbours are not the source** (PA 148, G 17.1; PA 306, G 20.0). In Kepler pixels a dip on either fits worse than a dip on the
host in all three events, and would need eclipse depths of about 3.7% and 52%. They bias the centroid estimator by only 0.02".

**The centroid offset is most likely systematic.** With the neighbours modelled, the three dips give offsets of (-0.3, +1.4), (+0.3, +1.0) and
(-2.0, -0.9)" (RA, Dec): no common position. KOI-2677, whose dip APOGEE ties to the target, also has one dip offset by 1.1-1.4".
Caveat: the Gaussian PRF fits poorly in two of the three quarters (reduced chi2 about 5-6).

## All period matches

Needed contrast = total eclipse of a star of the host's colour. "Excluded beyond" = 90% recovery at that contrast from there to 3.2-3.6".

| KOI | Needed dmag | Excluded beyond | Note |
|---|---|---|---|
| 1154.01 | 4.6 | 0.6" | |
| 2677.01 | 7.0 | 1.0" | October epoch |
| 3787.01 | 5.3 | 0.8" | October epoch; residual at 0.6" is weaker than in 40% of controls: artifact |
| 4024.01 (Kepler-1541 b) | 9.4 | not tested | needed contrast is deeper than the grid (9) |
| 5156.01 | 3.2 | 0.6" | |
| 5284.01 | 6.5 | 0.6", except the 2.1" star | see below |
| 5833.01 | 7.8 | 0.8" | |
| 5850.01 | 7.1 | 0.8" | three stars at 3.0-3.5", dmag 8.0-8.4: too faint |
| 6068.01 | 6.7 | 0.8" | |

**KOI-5284 has two neighbours**, each seen in two dithers: 2.13", PA 221, dmag 6.51; and about 1.2", PA 62, dmag 7.5. Neither is in Gaia DR3
(G < 20.5) and ExoFOP lists no companion. They may be background stars. The first sits at the needed contrast (6.46), so it could make the dip only
if totally eclipsed and no redder than the host. Neither is in Gaia DR4 or in the Furlan et al. 2017 compilation as carried by ExoFOP.

## Checks and caveats

- 41 of 42 real Gaia companions at 0.7-3.7" recovered; the other fell on masked pixels.
- October frames: before final focus, streaked PSFs, 0.1 Hz pointing oscillation. The pipeline misflags this as jumps, so these frames use
  `data + dumo`, as the Roman documentation suggests. KOI-5833 (November) gives the same answer either way.
- November frames: taken during the AMS temperature test; PSFs up to 1.5x broader.
- Hosts are saturated, so contrasts rest on a G/colour relation from unsaturated stars. Calibration is preliminary.
- A star bluer than the host has a larger F146 contrast than Kepler contrast, so the exclusion is weaker for hot stars and white dwarfs.

## Pilot survey: 50 confirmed small-planet hosts (29 Dec 2026)

Sample: hosts of a confirmed planet < 2.5 Earth radii, Kp 12-15.5, in the November frames, with no high-resolution imaging on ExoFOP beyond
Robo-AO; seeded random order (`data/pilot_sample.csv`). 18 more hosts with known companions form a blind test (Gaia's companions hidden from the code).

- **Blind test: 21 of 22 known companions at 0.6-3.8" recovered.** Missed: KOI-2463, 0.66" and only 1.1 mag fainter; bright close companions
  merge into the saturated core. Matching allows either a co-moving star or a stationary background star since about 2012. The matching rule was
  fixed after seeing the first results (nearest peak replaced by brightest, background motion added), so the test is not fully blind.
- **Background and bound stars separate.** KOI-1499's neighbour is within 0.01" of the stationary-background position and 0.53" from the co-moving
  one; KOI-4292's is within 0.01" of co-moving and 0.36" from background. The older epochs are assumed to be 2012.5.
- **Typical depth:** 6 mag at 0.6", 7 at 0.8", at least 8 beyond 1.0" (grid limit).
- **43 neighbours around 23 of the 50 hosts, each seen in two or more frames, are in neither Gaia DR4 nor ExoFOP** (`data/pilot_detections.csv`, tier `repeat`).
  "Not in Gaia DR4 or ExoFOP" is not "new": other catalogues have not been searched. By brightness 31 of them, around 18 hosts, could in principle matter for the dip.
- **Mostly background.** Density is roughly flat with separation (0.006-0.024 per square arcsec per host, dmag < 8), as for field stars.
- **Planet radii barely change.** The brightest neighbour beyond 0.7" (Kepler-710 b, 0.77", 4.0 mag) dilutes by 2.4%, a 1.2% radius change.
- **What matters is which star the planet transits.** By brightness alone, many neighbours could produce the shallowest dip if they were
  eclipsing binaries. F146 contrast is an upper bound on this: redder neighbours are fainter in the Kepler band. This does not
  undo any validation. The Kepler centroid test has not been applied (Exoplanet Archive service was down).

Detections inside 0.7", or in only one of several frames, are in the table as `inner` or `weak` and should not be used.
Halos of masked Gaia stars are removed with an approximate wing profile; some may remain among `single` entries. Figure: `fig_pilot.png`.
