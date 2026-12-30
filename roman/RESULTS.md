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

**The centroid offset is consistent with noise.** Planting a 783 ppm dip on the host at about 120 other times per quarter gives offsets as large as
the real ones in 21%, 15% and 6% of cases for the three events (12%, 42%, 8% with a quadratic baseline; `data/kepler_null_test.csv`). True errors are
about 0.3-1.2" per axis, not the 0.13-0.20" formal errors. Single-event values also move by up to 0.8" with the baseline chosen.
Corrected 30 Dec: an earlier version argued from the three offsets disagreeing in direction, which was the weaker argument and used the formal errors.
All three do lean west by about 0.7" on average, at roughly 1.5-2.5 sigma. KOI-2677's Q7 dip (1.1" offset) is unusual: 1-5% of planted dips match it.
The Gaussian PRF fits poorly in two of the three quarters (reduced chi2 about 5-6). KOI-5833 and KOI-2677 each have only one usable Roman frame.

## All period matches

Needed contrast = total eclipse of a star of the host's colour. "Excluded beyond" = 90% recovery at that contrast from there to 3.2-3.6".

| KOI | Needed dmag | Excluded beyond | Note |
|---|---|---|---|
| 1154.01 | 4.6 | 0.6" | |
| 2677.01 | 7.0 | 1.0" | October epoch; residual at 0.56" (4.3 mag) is weaker than in 30% of controls: probably an artifact, but not excluded |
| 3787.01 | 5.3 | 0.8" | October epoch; residual at 0.6" is weaker than in 40% of controls: artifact |
| 4024.01 (Kepler-1541 b) | 9.4 | not tested | needed contrast is deeper than the grid (9) |
| 5156.01 | 3.2 | 0.6" | |
| 5284.01 | 6.5 | 0.8", except the 2.1" star | see below; the weaker frame does not support 0.6" |
| 5833.01 | 7.8 | 0.8" | |
| 5850.01 | 7.1 | 0.8" | three stars at 3.0-3.5", dmag 8.0-8.4: too faint |
| 6068.01 | 6.7 | 0.8" | |

**KOI-5284 has two neighbours**, each seen in two dithers: 2.13", PA 221, dmag 6.51; and about 1.2", PA 62, dmag 7.5. Neither is in Gaia DR3
(G < 20.5) and ExoFOP lists no companion. They may be background stars. The first sits at the needed contrast (6.46), so it could make the dip only
if totally eclipsed and no redder than the host. Neither is in Gaia DR4 or in the Furlan et al. 2017 compilation as carried by ExoFOP.

## Checks and caveats

- 41 of 42 real Gaia companions at 0.7-3.7" recovered; the other fell on masked pixels. Nearly all are less than 6 mag fainter than their star, so
  they do not test the 8-9.5 mag limits; those rest on injected stars. Injected limits inside 1" may be about 0.5 mag optimistic.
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
- **Planet radii barely change from neighbours beyond 0.7".** Closer companions can matter much more: see the next section. The brightest neighbour beyond 0.7" (Kepler-710 b, 0.77", 4.0 mag) dilutes by 2.4%, a 1.2% radius change.
- **What matters is which star the planet transits.** By brightness alone, many neighbours could produce the shallowest dip if they were
  eclipsing binaries. F146 contrast is an upper bound on this: redder neighbours are fainter in the Kepler band. This does not
  undo any validation. The Kepler centroid test below rules most of them out.

Detections inside 0.7", or in only one of several frames, are in the table as `inner` or `weak` and should not be used.
Halos of masked Gaia stars are removed with an approximate wing profile; some may remain among `single` entries. Figure: `fig_pilot.png`.

### Kepler centroid test: can a neighbour be the source of the dip?

Each repeat neighbour's position is compared with Kepler's in-transit difference-image offset (Exoplanet Archive, cumulative and DR25 tables),
taking the more forgiving of the two centroid measures and of the bound and background positions, with 0.2" added in quadrature. Excluded = more
than 4 sigma away. Stars already in Gaia DR4 are left out. Table: `data/pilot_centroid_test.csv`; script: `pilot_centroid_test.py`.

43 star-planet pairs (33 stars, 20 hosts; candidates in the same systems included) are bright enough by F146 contrast. **38 are excluded, 5 are not:**

| KOI | Status | Neighbour | dmag (needed) | Sigma from neighbour | Sigma from host |
|---|---|---|---|---|---|
| 1106.02 (Kepler-769) | confirmed | 1.06", PA 161 | 4.7 (9.4) | 1.9 | 0.5 |
| 1106.03 | candidate | 1.06", PA 161 | 4.7 (9.5) | 2.8 | 2.0 |
| 4117.01 (Kepler-1553 b) | confirmed | 2.24", PA 299 | 8.6 (9.3) | 3.2 | 0.6 |
| 566.02 | candidate | 2.86", PA 12 | 9.0 (9.7) | 3.3 | 2.7 |
| 598.02 (Kepler-195) | confirmed | 3.35", PA 84 | 7.0 (8.3) | 3.4 | 0.5 |

Only the two KOI-1106 cases are within 3 sigma. For every confirmed planet here the host fits better than the neighbour: "not excluded" is not
"likely". The 4 sigma cut is a choice: at 3 sigma 2 pairs survive, at 5 sigma 12. Catalogue centroids can have systematic errors near bright neighbours.

- **KOI-5284:** the dip sits on the host (0.4 sigma). The 2.13" neighbour is 7.5 sigma away and the 1.2" one 4.05 sigma, only just past the cut.
  Both are also too faint by F146 contrast (6.51 and 7.5 mag; 6.46 needed), the first by only 0.05 mag, well within the flux uncertainty.
- **Kepler-825 b (KOI-1342.01):** the one confirmed planet whose dip is more than 2.5 sigma from its own host (3.0 sigma; catalogue offset 0.9-1.0",
  PA about 220-230). No repeat Roman neighbour lies there. An unreliable `inner` residual at 0.52", PA 277 does lie on that side. Among 39 KOIs one
  3 sigma outlier is not surprising, so this is a follow-up target, not a finding.
- Stars inside 0.7" are untested here: Kepler centroids generally cannot separate them from the host.

## Independent blind re-analysis and corrections (30 Dec 2026)

A second AI model was given the raw Roman frames, Gaia DR3 and Kepler pixels for six unlabelled stars and neutral questions, without these results or
code. A check of its activity log found no access to either. It then reviewed the code. It used the same images, so shared data problems would not show up.
It is not a substitute for human review.

| KOI | This work | Blind re-analysis |
|---|---|---|
| 5833 | nothing that could make the dip beyond 0.8" | same, beyond 0.7"; margin only 0.25 mag at 0.8" |
| 2677 | nothing that could make the dip beyond 1.0" | same |
| 5284 | 2.13", 6.51 mag; 1.21", 7.5 mag | 2.14", 6.53; 1.24", 7.52 |
| 4150 (Kepler-1941) | 1.77", 4.37 mag | 1.77", 4.30 |
| 3363 | none | none |
| 1377 (Kepler-830) | unreliable residual at 0.45", PA 74 | **close pair: 0.145", PA 77, about 0.75 mag** |

**KOI-1377 / Kepler-830 is very likely a close double, missed by the pilot.** The pair shows in the unsaturated first read of both frames. 1-2 of 40
comparison stars per frame mimic it, but Gaia points the same way: RUWE 34.7 in DR3 and 23.6 in DR4. A separate elongation test
(`scripts/core_check_koi1377.py`) gives PA 73 and 81. ExoFOP lists no companion and Gaia DR4 no binary solution; a short literature search found nothing
specific, but the high RUWE was already public. If the planet orbits the brighter star, its catalogue radius of 1.74 rises by about 22% to 2.1 Earth radii;
more if it orbits the fainter one. This assumes F146 and Kepler contrasts are similar and that the radius was not already corrected.

**Update (30 Dec 2026).** A separate study (branch `claude/kepler-830-binary`, folder `kepler830/`) confirms the pair from Gaia DR4 epoch data: 0.144",
PA 75, 0.80 mag in G. The Roman contrast above is good to only about 0.5 mag. Re-checked here with separate code: the star's Gaia G flux falls from
21,900 to 14,900 e/s as the scan direction approaches PA 75, while BP and RP stay steady; a neighbouring single star stays constant to 0.2%.
The planet radii above are superseded: with both stars refitted they are about 2.5 (2.1-3.0) Earth radii on the brighter star and 2.9 (2.6-3.3) on the fainter.

**The pilot should have screened for this.** Six of the 50 hosts have Gaia DR3 signs of multiplicity (`data/pilot_gaia_flags.csv`): Kepler-830, 1384,
1401, 1075, 1563 and 1854. Gaia DR4 already splits Kepler-1384 (0.22", 0.4 mag) and Kepler-1401 (0.18", 1.5 mag).
The saturated Level 2 cores hide such pairs; Level 1 first reads can show them.

## KOI-5833: does real Kepler noise explain the light-curve preference? (30 Dec 2026)

Question: the joint model prefers "companion passes behind" (occultation) over "in front" (transit) by D = lnL difference of 13.7-13.9 from light curve
plus astrometry, assuming white noise. Could real Kepler noise fake that? Scripts: `noise_core.py`, `noise_test.py`, `noise_robust.py`.

Each best-fit model was injected 700 times into dip-free Kepler data from around the three real dips, detrended the same way, and refit with both models.

| | Real dips | True occultations: median (5-95%) | True transits: median (5-95%) | Transits scoring at least as high as the real dips |
|---|---|---|---|---|
| White-noise score | 13.95 | 15.2 (6.0 to 26.5) | 0.9 (-4.1 to 7.8) | 3 of 700 (0.4%; 95% interval 0.1-1.2%) |
| Allowing for correlated noise | 12.97 | 13.3 (5.3 to 23.3) | 0.5 (-4.0 to 5.3) | 0 of 700 (below 0.5%) |

- **The preference survives, but the nominal number overstates it.** D = 14 would nominally mean odds near a million to one. Real noise
  makes it roughly 30-90 to 1 (white-noise score) or 90-300 to 1 (allowing for correlated noise), from how often each model scores near the real
  value. Few transit cases land there, so these are rough.
- The real score is typical of a true occultation.
- Robust to choices: 13.6-17.0 for seven other detrendings, 9.5-12.3 with any one dip dropped, 11.7 or more for four other limb darkenings.
- Not tested: other transit shapes than the best-fitting one, a third star's light, or errors in the Gaia orbit. The dip-free windows overlap, so the
  700 cases are not fully independent.
- The archival velocity change (+3.5 +- 1.3 km/s; occultation +2.6, transit -1.0) is separate evidence, not used here.
