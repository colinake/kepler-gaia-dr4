# Gaia DR4 Orbits Indicate That Two Long-Period Kepler Planet Candidates, KOI-2677.01 and KOI-5833.01, Are Occultations of M-Dwarf Companions

[AUTHOR NAME], Independent researcher

## Introduction

Gaia Data Release 4 (DR4) provides astrometric and spectroscopic orbits for a large sample of non-single stars (Gaia Collaboration et al. 2026). Long-period Kepler planet candidates (Borucki et al. 2010; Thompson et al. 2018) are hard to vet with ground-based radial velocities, so a Gaia orbit at the Kepler period is a direct test. We report two such cases. Both Gaia orbits require stellar-mass companions, and we argue that each Kepler signal is the occultation (secondary eclipse) of an M-dwarf companion on an eccentric orbit, with the transit at the other conjunction geometrically missed.

## Cross-match

We matched 8,214 Kepler Object of Interest (KOI) hosts to Gaia DR4 through TIC v8.2 (Stassun et al. 2019) and the Gaia neighbourhood tables (8,002 matched). Among 114 pairs of a non-false-positive KOI and a DR4 two-body orbit, 10 have |P_Gaia/P_KOI - 1| < 2%, against 0.43 expected from shuffling periods among hosts (0 of 20,000 shuffles reach 10). Two are KOI-2677.01 and KOI-5833.01 (Table 1). Both hosts also have independent Gaia RVS orbits at the same period. Both KOIs are listed as candidates in the NASA Exoplanet Archive and are not discussed by Gaia Collaboration et al. (2026), who cross-matched confirmed planets.

Archival spectra on ExoFOP give an independent check. For KOI-2677, a McDonald 2.7 m spectrum and a Keck/HIRES spectrum (Petigura et al. 2017) taken 26 days apart in 2013 differ by 8.0 km s^-1. The Gaia astrometric orbit predicts 6.8 ± 1.7 km s^-1 for those dates; a planet would produce about 0.03 km s^-1. Adaptive-optics and speckle images on ExoFOP show no other star within 1.5″ of either host.

## Which body is hidden?

The Gaia companion masses (Table 1) rule out planets. A dark body crossing the primary is also excluded: an M dwarf of this mass passing in front would produce a grazing, V-shaped dip, whereas the observed dips are U-shaped, and their durations (10.5 and 12.2 h) exceed grazing-transit predictions (4 to 8 h). The depths (1,630 and 780 ppm) are instead close to the fraction of the system's Kepler-band light expected from M dwarfs of these masses.

We confirmed two DR4 conventions empirically on Kepler false-positive eclipsing binaries with DR4 orbits before relying on them. First, a blind scan of the periastron reference epoch over 151 SB1-type orbits peaks at JD 2457936.88 (J2017.5). Second, with the published ω, the primary eclipse falls within 0.05 in phase of the companion-in-front conjunction for 75% of these binaries, against 5% at the other conjunction. Under these conventions the RVS orbits place the Kepler dips of KOI-2677 and KOI-5833 near the conjunction with the primary in front, 0.34 and 0.27 in phase away from the companion-in-front conjunction.

## Joint model

We fit the Kepler long-cadence light curves jointly with the Gaia astrometric and RVS orbital elements, treated as independent Gaussian constraints, using emcee (Foreman-Mackey et al. 2013). Two hypotheses were compared: the dip is the companion's occultation, or its transit. Both have the same free parameters and fit the light curves equally well. The Gaia orbits favour occultation by Δln L = 59.7 (KOI-2677) and 102.6 (KOI-5833). Scaling all Gaia uncertainties up by a factor of two would reduce these to about 15 and 26. In the occultation solutions the transit at the other conjunction misses the primary, consistent with the absence of a second dip.

TESS (Ricker et al. 2015) covered one KOI-2677 event, in Sector 54. In the smallest Quick-Look Pipeline aperture (Huang et al. 2020; Kunimoto et al. 2022) we measure 1,850 ± 630 ppm, with the error estimated from fits at other times in the sector. Correcting for light from Gaia neighbours (target share about 0.71) gives 2,600 ± 890 ppm. This is consistent with the occultation prediction of 2,330 ppm but does not discriminate.

## A decisive test

An occultation of a cool companion is strongly chromatic. The model predicts K_s-band depths of 0.55% (68% range 0.49 to 0.63%) for KOI-2677 and 0.48% (0.45 to 0.51%) for KOI-5833, 3 to 6 times the Kepler depths; a transit would be nearly achromatic. The next KOI-2677 events are centred near 2027 October 9 12:00 UT and 2028 June 3 06:50 UT, and the next KOI-5833 event near 2028 May 14 11:50 UT. With durations of 10 to 12 hours, full coverage needs two longitudes. A few radial velocities with a 1.5 m class telescope would independently fix ω.

## Caveats

Companion flux ratios rest on blackbody estimates. Catalog temperatures for KOI-2677 disagree (5,185 K in Thompson et al. 2018; 6,140 K in TIC v8.2), which mainly changes the predicted infrared contrast. A third match, KOI-5850.01 (Kepler 303.23 d; Gaia 304.8 ± 1.7 d), has no RVS orbit, and its Gaia spectra are too faint to constrain one; it remains unresolved.

We conclude that KOI-2677.01 and KOI-5833.01 are not planets but eccentric binaries with M-dwarf companions seen in occultation. We suggest they be treated as astrophysical false positives pending infrared confirmation. Code and data: https://github.com/colinake/kepler-gaia-dr4.

Table 1. Kepler and Gaia DR4 parameters. M_2, e, i and the K_s depth are joint-model posterior medians with 68% ranges; Δln L is occultation minus transit.

|  | KOI-2677.01 | KOI-5833.01 |
|---|---|---|
| KIC / Gaia DR4 source_id | 9958387 / 2128520920714120192 | 10850327 / 2131133948754549376 |
| Kepler period (d) | 237.787 | 440.171 |
| Gaia astrometric period (d) | 237.28 ± 0.73 | 441.2 ± 1.8 |
| Gaia RVS period (d); K (km/s) | 237.7 ± 0.9; 9.5 ± 3.4 | 440.8 ± 1.8; 4.8 ± 2.3 |
| Kepler depth (ppm); duration (h) | 1,628; 10.5 | 784; 12.2 |
| M_2 (M_☉) | 0.39 [0.35, 0.43] | 0.22 [0.21, 0.24] |
| e; i (deg) | 0.44 [0.38, 0.49]; 89.3 | 0.41 [0.37, 0.45]; 89.6 |
| Predicted K_s occultation depth (ppm) | 5,520 [4,890, 6,310] | 4,770 [4,500, 5,090] |
| Δln L (occultation - transit) | 59.7 | 102.6 |

## Acknowledgments

This research used data from the Kepler, Gaia and TESS missions, the NASA Exoplanet Archive and ExoFOP. The analysis and this note were prepared with the assistance of an AI model (Anthropic's Claude); the author reviewed all results and is responsible for the content.

## References

- Borucki, W. J., Koch, D., Basri, G., et al. 2010, Science, 327, 977
- Foreman-Mackey, D., Hogg, D. W., Lang, D., & Goodman, J. 2013, PASP, 125, 306
- Gaia Collaboration, Segransan, D., Delisle, J.-B., et al. 2026, arXiv:2612.06171
- Huang, C. X., Vanderburg, A., Pal, A., et al. 2020, RNAAS, 4, 204 [verify]
- Kunimoto, M., Tey, E., Fong, W., et al. 2022, arXiv:2211.04386
- Petigura, E. A., Howard, A. W., Marcy, G. W., et al. 2017, AJ, 154, 107
- Ricker, G. R., Winn, J. N., Vanderspek, R., et al. 2015, JATIS, 1, 014003
- Stassun, K. G., Oelkers, R. J., Paegert, M., et al. 2019, AJ, 158, 138
- Thompson, S. E., Coughlin, J. L., Hoffman, K., et al. 2018, ApJS, 235, 38

<!-- body word count: 811 -->
