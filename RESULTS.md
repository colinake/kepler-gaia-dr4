# Results log

This file is a dated log, kept in the order the work was done. Later sections sometimes correct earlier ones.
Read **Current status** first. Nothing here is peer reviewed.

## Current status (2026-12-13, after review)

**Conclusion.** KOI-2677.01 and KOI-5833.01 are eccentric binaries with M-dwarf companions. The Kepler dips are most likely occultations of the companion.
- Companions are stellar: high confidence.
- Occultation interpretation: high confidence for KOI-2677, moderate to high for KOI-5833.
- KOI-5850.01 is unresolved. It has no RVS orbit, and its Gaia RVS data are too faint to give one.

| Topic | Current result | Section |
|---|---|---|
| Period matches | 10 KOI-orbit pairs (9 KOIs) within 2%; 0.43 expected | §3 |
| Companion masses (joint model v4) | 0.35 [0.33, 0.38] and 0.22 [0.21, 0.24] M☉ | Joint model v4 |
| Companion radius measured from the dip shape | 0.35 [0.30, 0.39] and 0.27 [0.21, 0.37] R☉ (no mass-radius prior) | Joint model v4 |
| DR4 conventions | t_periastron relative to J2017.5 verified; astrometric ω has a 180° ambiguity; RVS P, e, i, ω, Tp are copied from the astrometric solution | Convention check, joint model v2 |
| Which body is in front at the dips | Primary in front (companion occulted): from the dip shape at the Gaia orbit; RVS sign agrees (~2:1 reliable); KOI-2677 2013 spectra agree | Joint model v3 |
| Occultation vs transit | Δln L = 7 and 13 (light curve + astrometry); 20 and 23 adding RVS K; ~10⁴ and 29 with ground RVs. (v3's 40 and 120 for KOI-2677 were wrong; see below) | Joint model v4 |
| TESS S54 (KOI-2677) | Consistent with occultation after dilution correction, but uninformative | TESS re-check |
| K<sub>s</sub> depth prediction | 6-11× and 7-18× the Kepler depth (empirical colours): 1.0-2.0% and 0.6-1.4%; blackbody gives 0.7% and 0.5% | Joint model v4, `scripts/51` |

**Superseded or withdrawn (kept below for the record):**
- "Both hosts have independent Gaia RVS orbits" is withdrawn: DR4 RVS orbits reuse the astrometric P, e, i, ω, Tp (Joint model v2).
- "Δln L = 59.7 and 102.6" (joint model v1) is withdrawn: it double-counted the astrometry. v2's 134 and 45 rested partly on a companion mass-radius prior; v3 gives 40 and 13 without it.
- "RVS ω convention: 75% vs 5% (59% vs 7% RVS-only)" overstated the check: the 'other' conjunction was put at phase 0.5. Corrected: about 2:1 (Review response).
- "K<sub>s</sub> depth 0.55% and 0.48%" (blackbody) is superseded by the empirical-colour range.
- "Grazing eclipse by a low-mass star" (12 Dec update) was replaced by the occultation picture: durations do not fit a grazing transit.
- "Assumes DR4 t_periastron is relative to JD 2457936.875" is now verified (Convention check).
- "Astrometric ω = RV ω + 180°" is not a fixed convention. It is the standard 180° ambiguity (Convention check).
- "TESS: 1,100 ± 730 ppm, 1–2σ against occultation" is withdrawn. It was a dilution and noise-estimate artifact (TESS re-check).
- The early secondary-eclipse detection and the depth-increase trend were noise or artifacts (12 Dec update).
- "Not yet checked" lists in early sections are partly out of date. The Gaia DR4 papers have been checked (Kepler-94 c section). Morton 2016, the Villanova EB catalog and SIMBAD bibliographies still have not.

**Open weak spots:** listed in README.md.

---

# Log

## 0. Results so far (2026-12-12)

Nothing here is a confirmed claim. These are leads with the checks done so far listed.

## 1. Match coverage
- 8,214 KOI host stars → 8,004 with a clean TIC row and Gaia DR2 id → 8,002 matched to a Gaia DR4 source.
- Path: KIC → TIC v8.2 (MAST) → DR2 → `gaiadr3.dr2_neighbourhood` → `gaiadr4.dr3_neighbourhood`.
- 210 hosts unmatched (no clean TIC row or no DR2 id).

## 2. Controls: DR4 non-single-star rates by Kepler disposition (host level)
| DR4 flag | Confirmed (1,946) | Candidate (1,598) | False positive (4,458) |
|---|---|---|---|
| Two-body orbit (`nss_two_body_orbit`) | 0.7% | 5.1% | 14.4% |
| Any NSS / RV multiple solution | 6.1% | 14.7% | 24.9% |
| RUWE > 1.4 | 6.2% | 8.2% | 9.1% |

DR4 orbits are about 20x more common for known false positives than for confirmed planets, and candidates sit in between.
Caveat: confirmed status partly relied on earlier Gaia RUWE screening, so the confirmed column is not a clean control.

## 3. Gaia orbital period equal to the Kepler transit period
For non-false-positive KOIs whose host has a DR4 two-body orbit (114 KOI-orbit pairs), 10 have |P_Gaia/P_KOI − 1| < 2%.
Shuffling Gaia periods across hosts gives 0.43 expected; 0 of 20,000 shuffles reach 10. These matches are physical.

| KOI | Kepler disp. | Score | P_KOI (d) | P_Gaia (d) | Rp (R⊕) | Gaia solution | Signif. | M2 lower (M☉) | Status elsewhere |
|---|---|---|---|---|---|---|---|---|---|
| K04024.01 (Kepler-1541 b) | CONFIRMED | 0.99 | 8.4069 | 8.4060 ± 0.0027 | 1.95 | SB1 | 8.4 | 0.37 | **Already demoted** by the Exoplanet Archive: companion reclassified as a white dwarf (Gaia Collaboration 2026). Blind recovery = pipeline check. |
| K02677.01 | CANDIDATE | 0.999 | 237.79 | 237.28 ± 0.73 | 9.9 | Astrometric orbit | 10.6 | 0.35 (upper 2.3) | Archive: Candidate, no note |
| K05833.01 | CANDIDATE | 0.94 | 440.17 | 441.2 ± 1.8 | 6.0 | Astrometric orbit | 29.0 | 0.20 (upper 1.8) | Archive: Candidate, no note |
| K05850.01 | CANDIDATE | — | 303.23 | 304.8 ± 1.7 | 3.7 | Astrometric orbit | 14.4 | 0.42 (upper 1.3) | Archive: Candidate, no note |
| K03787.01 | CANDIDATE | 0.00 | 141.73 | 142.2 ± 0.6 | 10.3 | Astrometric orbit | 7.6 | 0.13 (upper 1.2) | Archive: Candidate, no note |
| K05284.01 | CANDIDATE | 0.96 | 389.32 | 388.5 ± 2.3 | 27.6 | Orbital, poorly constrained | 1.0 | — | Archive: Candidate, no note |
| K01154.01 | CANDIDATE | 0.87 | 6.8108 | 6.8106 ± 0.0008 | 26.1 | SB1 | 12.6 | 0.36 | Archive: Candidate, no note |
| K05156.01 | CANDIDATE | — | 1.6803 | 1.6803 ± 0.0001 | 30.9 | SB1 | 19.8 | 0.55 | Archive: Candidate, no note |
| K06068.01 | CANDIDATE | 0.00 | 6.1503 | 6.1509 ± 0.0003 | 100 | SB1 | 42.5 | 0.30 | Archive: Candidate, no note |

Reading: in every case Gaia's companion is at least 0.13–0.55 M☉, i.e. a star or white dwarf, not a planet, orbiting at the
transit period. Simplest interpretation: these 8 candidates are stellar companions (grazing/diluted eclipsing binaries or
white-dwarf companions), so they should be false positives. The three long-period, small-radius ones (K02677.01, K05833.01,
K05850.01) are the interesting cases: a 4–10 R⊕ dip from a ≥0.2 M☉ companion needs either a grazing M-dwarf eclipse or a
compact (white dwarf) companion, as for Kepler-1541. Which one is not yet tested.

Checked: Exoplanet Archive overview pages (all still "Candidate Planet" on 2026-12-12); Skydex merged findings (none).
Not yet checked: Gaia DR4 papers and the arXiv since 2026-12-02, SIMBAD bibliography, ExoFOP notes, Kepler light curves
(secondary eclipse, odd/even depth, shape), DR4 flux ratio (luminous vs dark companion).

## 4. Known gaps
- Tables not yet pulled (archive errors or 60 s limit): `vari_eclipsing_binary`, `vari_planetary_transit`, `vari_summary`,
  `spurious_signal`, `bh_two_body_orbit`, `resolved_pair_orbit`, `optical_pair`, `rvs_two_body_orbit`.
- 13% of matched hosts have more than one DR4 source per DR3 source; not analysed yet.

## Update 12 Dec 2026: light-curve and physics checks on KOI-2677, 5833, 5850

Scripts 06 to 08, figures `fig_three.png`, `fig_period_match.png`, writeup `writeup/three_kois.pdf`.

- Gaia-predicted conjunction falls 1.4, 8.6, 11.3 d from the Kepler transit epoch (0.18, 0.58, 0.71 sigma). Assumes DR4 t_periastron is relative to JD 2457936.875.
- Orbit tilts 90 ± 3, 90 ± 2, 87 ± 3 deg.
- White-dwarf companion disfavored: self-lensing would brighten the star by 300 to 2,800 ppm and occultation would be only 50 to 185 ppm (`data/physics_checks.csv`); a dimming of 775 to 1,600 ppm is observed.
- Observed durations (10.2, 12.3, 1.8 h) are shorter than a central crossing at the Gaia orbit size (10 to 25 h), consistent with grazing eclipses by a low-mass star.
- No secondary eclipse found (about 45 ppm limit for KOI-2677). An early apparent detection at the predicted phase was look-elsewhere noise. Withdrawn.
- Depth increase over time: an artifact of box averaging. Trapezoid fits give constant depth for KOI-5833 (chi2 0.2/2); KOI-2677 depth chi2 10.6/5 is marginal only. Withdrawn.
- Literature (partial): no prior binary identification found; SIMBAD bibliography, the Villanova EB catalog, Morton 2016 and the ExoFOP note contents are not yet checked.

## Update 12 Dec 2026 (later): Gaia DR4 spectroscopic orbits

`gaiadr4.rvs_two_body_orbit` has independent RV orbits for KOI-2677 (P 237.7 ± 0.9 d, K 9.45 ± 3.36 km/s, e 0.26 ± 0.12) and KOI-5833 (P 440.8 ± 1.8 d, K 4.76 ± 2.28 km/s, e 0.51 ± 0.06). Implied m2 (scripts/12_rv_mass.py, `data/rv_mass.csv`): 0.35 (68%: 0.21 to 0.50) and 0.17 (0.09 to 0.26) Msun; 95% lower bounds 0.095 and 0.028 Msun. A 1 Jupiter-mass planet would give K of about 0.03 km/s. KOI-5850 has no RV orbit. TESS: only one predicted KOI-2677 transit (BTJD 2785.7, sector 54 QLP) falls in a TESS window; not yet examined.

TESS check (scripts/13_tess.py, fig_tess_2677.png): KOI-2677 predicted transit at BTJD 2785.706 ± 44 min falls in QLP sector 54 (10-min FFI). Measured depth 1100 ± 733 ppm (point scatter 5,200 ppm). Consistent with the Kepler depth and with zero: inconclusive.

## Centroid and catalog checks (12 Dec 2026)

Kepler difference-image centroid offsets (cumulative table, `data/catalogs/`), offset / error:
KOI-2677 0.23"/0.18 (1.3 sigma) vs OOT, 0.38"/0.14 (2.7 sigma) vs KIC; KOI-5833 1.03"/0.42 (2.5), 0.96"/0.44 (2.2); KOI-5850 0.74"/0.48 (1.5), 0.67"/0.46 (1.5). Flux-weighted centroid shifts all below 1.2 sigma. None reaches the 3 sigma level Kepler used to flag off-target signals; no centroid false-positive flag set in any KOI release (Q1-Q12 to DR25). Kepler pixels are 4"; a blend closer than about 1" is not excluded by this test.
Kepler's own transit fits: impact parameter 0.947 (KOI-2677) and 0.956 (KOI-5833), i.e. Kepler also fit grazing geometries. KOI-5850: a/R* = 1323 against about 189 expected for a 303 d orbit around a 1 Rsun, 0.98 Msun star; the implied stellar density is roughly 300 times too high, which an eccentric orbit (Gaia e 0.46) cannot explain (max duration factor about 1.6). KOI-5850 was a DR24 candidate (MES 9.6) that the final DR25 pipeline did not re-detect (present only in the DR25 supplemental table, no fit).
Not checked (servers unreachable from this environment): Morton et al. 2016 FPP (Exoplanet Archive koifpp; legacy API returns 520, table viewer needs a browser), Kepler Certified False Positive table (fpwg), Villanova Kepler EB catalog (host blocked; VizieR unavailable).

## ExoFOP spectra and imaging (12 Dec 2026)

Files: ExoFOP TIC pages (public zip download; file lists in `data/exofop/<TIC>/filelist.csv`). Scripts 14 (RVs), 15 (comparison with Gaia).

RVs measured from archival spectra (telluric O2 used to put every spectrum on one wavelength frame; stellar cross-correlation; astropy barycentric corrections; absolute zero point good to about +-1 km/s):

| Star | Spectrum | BJD | RV (km/s) |
|---|---|---|---|
| KOI-2677 | McDonald 2.7m recon | 2456498.85 | 13.2 |
| KOI-2677 | Keck/HIRES (CKS) | 2456524.93 | 4.3 |
| KOI-5833 | TRES | 2456864.75 | 13.2 |
| KOI-5833 | Keck/HIRES | 2458623.92 | 13.2 |
| KOI-5850 | Keck/HIRES (CKS) | 2456895.05 | -41.1 |

Absolute RVs agree with Gaia mean RVs (6.6 +- 3.3, 14.9 +- 2.3, -42.1 +- 2.8).

- KOI-2677: RV dropped by 8.0 km/s (direct cross-correlation; 8.9 from the line mask) in 26 days in 2013. Gaia DR4 RV orbit predicts +4.0 +- 2.4 km/s for the same two dates (1.5 sigma); astrometric orbit (omega + 180, the convention that matches the RV orbit for both KOI-2677 and KOI-5833) predicts +6.8 +- 1.7 (0.6 sigma). Only 15% of random 26-day pairs would show a change this large under the Gaia orbit. Independent, pre-Gaia confirmation of a large RV orbit: a planet would give about 0.03 km/s.
- KOI-5833: the two spectra are 1759 d apart = 3.99 orbital periods, so the predicted change is about 0 (-0.1 +- 0.2); observed +0.3. Consistent but not a test.
- KOI-5850: single epoch. Keck RV minus Gaia mean RV = +1.0 km/s (+- about 3). Astrometric orbit predicts -8.3 [-9.7, -6.9] km/s relative to the systemic velocity at that date (omega + 180 convention; +8.3 with omega as published). Mild tension, about 2.5 to 3 sigma, if the Gaia mean RV equals the systemic velocity. Not conclusive with one epoch; a second RV would settle whether the KOI-5850 orbit is real.
- Convention note: for both stars with RV orbits, the RV-orbit argument of periastron equals the astrometric one + 180 deg (307.9 vs 325; 221.7 vs 202.8).

High-resolution imaging (`fig_ao_zoom.png`): Palomar/Keck AO (all three) and Gemini speckle (KOI-5833) show a single star within 1.5". Contrast limits about 2.4 mag at 0.15-0.2", about 4 mag at 0.3-0.4" (K band); speckle 4-5 mag at 0.1-1" (562 nm). Fainter stars several arcsec away in the KOI-5833 and KOI-5850 fields are resolved by Gaia.

## What causes the dips: occultation of the red dwarf (12 Dec 2026)

- Grazing-transit picture (red dwarf clips the front of the primary; scripts/17, `data/grazing_geometry.csv`): predicted durations 4 to 8 h for KOI-2677 and KOI-5833 against observed 10.2 and 12.3 h. Does not fit. Fits KOI-5850 (2.4 vs 1.8 h).
- Which body is in front (scripts/18): from the Gaia RV orbit, the primary's RV is rising when the primary is in front (acceleration toward the centre of mass, away from us). The conjunction with the primary in front falls -14.7 d (68%: -32 to +2) from the KOI-2677 dips and -9.8 d (-19 to 0) from the KOI-5833 dips; the conjunction with the companion in front is +76 d and -118 d away. Primary-in-front is the closer conjunction in 95% and 100% of Monte Carlo draws. The RV-orbit sign convention is validated for KOI-2677 by the 2013 spectra (scripts/15).
- Occultation picture (scripts/19, `data/occultation_consistency.csv`, blackbody fluxes, R ~ M for M dwarfs): the dip is the red dwarf's light disappearing behind the primary. Predicted depth 572 to 3,274 ppm for 0.21 to 0.35 Msun (KOI-2677, observed 1,600) and 373 to 1,458 ppm for 0.17 to 0.26 Msun (KOI-5833, observed 775). The observed durations need occultation impact parameters of 0.7 to 0.96, and the transit at the other conjunction then misses the star (b 1.1 to 1.7 > 1 + k) for every case tried, consistent with no dip seen there.
- KOI-5850: no RV orbit; a grazing transit or a very grazing occultation (b about 1.4) both fit. Unresolved.
- Caveats: the conjunction tests depend on the assumed DR4 t_periastron reference epoch (JD 2457936.875) and on the Gaia RV orbits; flux ratios are blackbody estimates (factor of 2 uncertain). A joint light-curve plus orbit fit is the proper test.

## Dip-shape test (scripts 20, 21; data/shape_test*.csv; fig_shape_*.png)

Physical models fitted to all Kepler dips (per-event times free, quadratic detrending, 29.4-min supersampling):
occultation (companion hidden behind primary, flat bottom) vs transit (dark body in front of limb-darkened primary, grazing allowed).

Unconstrained fits, chi2 (lower is better):

| | occultation | transit, LD fixed | transit, LD free | N points |
|---|---|---|---|---|
| KOI-2677 | 564.9 | 569.4 | 568.3 | 578 |
| KOI-5833 | 328.5 | 329.7 | 330.5 | 340 |
| Kepler-11 g (control, planet, SNR 83) | 1338.0 | 1329.5 | 1329.6 | 974 |
| Kepler-1662 c (control, planet, SNR 53) | 425.9 | 429.3 | 425.9 | 396 |

The high-SNR control prefers transit by about 8.5; the lower-SNR control cannot tell. KOI-2677 leans to occultation by 3 to 4.5; KOI-5833 is about even. Unconstrained occultation fits for the targets use unphysical values (k about 0.38-0.44, no M-dwarf limb darkening).

With the companion size fixed to a red dwarf of the Gaia mass (k = M2/R1, M-dwarf linear LD 0.5 or 0.7): occultation chi2 567-570 (KOI-2677) and 330 (KOI-5833), equal to the best transit fits; grazing red dwarf in front 582-584 and 338-339 (V shape, disfavored). Bias check on Kepler-11 g: same constrained comparison gives occultation 1340 vs grazing 1474, so this part only shows the dip is U- not V-shaped. It rules out a grazing red dwarf in front; it cannot separate an occultation from a small dark body in front (excluded instead by the Gaia mass).

Sky speed implied by the fits (R1 / tau) vs Gaia orbit at the conjunctions:
KOI-2677: occultation needs 43-70 km/s (M2 0.21-0.50; 57 at 0.35); Gaia predicts 49 (RV orbit) to 62 (astrometric) at the primary-in-front conjunction. Grazing red dwarf in front needs about 22; Gaia predicts 32 at the companion-in-front conjunction.
KOI-5833: occultation needs 25-43 (34 at 0.17); Gaia predicts 37-47. Grazing in front needs 13-16; Gaia predicts 23-28.
Verdict: consistent with occultation, not proof. Decisive tests remain infrared photometry of a dip or more RVs.

## Colour predictions, TESS tension, observability (2026-12-12)
- Occultation depth by band, scaled to the Kepler depth (blackbody, `data/band_depths.csv`): KOI-2677 Ks 3,000-10,900 ppm (1.9-6.8x Kepler), TESS band 1,900-2,640 ppm; KOI-5833 Ks 4,150-8,380 ppm. A transit stays near the Kepler depth.
- Primary Teff disagrees between catalogs for KOI-2677: 5185 K (KOI DR25) vs 6140 K (TIC v8.2). Earlier scripts used 6150 K. The cooler value lowers the IR contrast (Ks 1.9-4.4x) and would raise the predicted Kepler-band occultation depth.
- TESS S54 (one KOI-2677 event): 1,100 +- 730 ppm vs 1,900-2,640 predicted for occultation, a 1-2 sigma tension; 0.7 sigma from an achromatic 1,600 ppm. Mild evidence against the occultation picture.
- Fixed: sky-plane speeds in script 21 were 24x too large (tau in days divided by 3600); CSV corrected.
- Observability (alt > 30 deg, Sun < -12 deg): KOI-2677 2027-10-09 11:59 UT: Mauna Kea ingress, Hanle/Mt Abu egress. 2028-06-03 06:52 UT: La Palma ingress, Mauna Kea egress (best). KOI-5833 2028-05-14 11:52 UT: East Asia egress. T14 ~10-12 h, so full coverage needs two sites.

## Convention check on known eclipsing binaries (scripts 26-28)
- DR4 t_periastron reference epoch: a blind scan over JD 2455000-2460000 using 151 SB1-type DR4 orbits of Kepler false-positive EBs peaks at 2457936.88 (assumed 2457936.875, J2017.5). Confirmed.
- RV omega convention (companion in front at omega + f = 90 deg): 75% of SB1-type FP EBs within 0.05 phase of the Kepler eclipse, 5% at the other conjunction. RVS-only table (rvs_two_body_orbit): 59% vs 7% (n = 29). Confirmed; the which-body-in-front result for KOI-2677/5833 stands (their dips sit 0.34 and 0.27 in phase from the companion-in-front conjunction).
- Astrometric omega: not a fixed "+180" convention. Across 21,295 sources with both an astrometric-only and an RVS orbit at the same period, omega_astro - omega_RV is 0 deg (50%) or 180 deg (49%): the standard astrometric 180-deg ambiguity. Kepler FP EBs with astrometric orbits split the same way. For KOI-2677/5833 the RV orbits fix it; for KOI-5850 it is unresolved.

## Kepler-509 b (KOI-276.01): Gaia DR4 SB1 at 2.44 d is almost certainly spurious (scripts 29-30)
- DR4 SB1: P = 2.43847 +- 0.00015 d, K = 2.94 +- 0.45 km/s, e = 0.54 +- 0.13, significance 6.5, implying m2 sin i >= ~17 M_J. The host of a statistically validated planet (Morton et al. 2016), so worth checking.
- Four archival TRES spectra (2010-03-26, 2010-05-25, 2013-05-21, 2013-05-22): relative RVs 0.00, +0.05, +0.32, +0.57 km/s (~0.2-0.3 km/s each). Constant star: chi2 = 2.3/3. Gaia orbit with all elements drawn from their errors (offset free): median chi2 = 120; 1.3% of draws reach p > 0.05 (7% even with 0.5 km/s errors). Predicted 2013-05-21 to 22 change 1.70 +- 0.54 km/s; observed 0.25. TRES absolute RVs -17.3 to -19.3 km/s, Keck -19.8, all near the Gaia mean -19.30.
- Kepler PDCSAP (Q0-Q17, transits masked), folded on the Gaia period: 0.8 ppm at P and 0.7 ppm at P/2 (noise ~0.4 ppm; random-period 95th percentiles 1.4 and 1.1 ppm). Expected from the Gaia orbit: Doppler beaming ~39 ppm at P (fixed by K, independent of inclination) and ellipsoidal 56-84 ppm x sin^2 i at P/2. An injected 39/56 ppm signal is recovered at 36/54 ppm through the same detrending (does not test PDC itself).
- Verdict: the companion described by the DR4 SB1 solution does not exist (high confidence). Kepler-509 b's validation is not undermined by DR4. Gaia flags the star photometrically VARIABLE; RVS S/N 50, 34 transits; the solution may be driven by RVS systematics.

## Kepler-94 c: true mass (script 31)
- Already published: Gaia Collaboration 2026 (arXiv 2612.06171, Table 7) lists Kepler-94 c as a known companion recovered by DR4 astrometry: P = 804 +- 14 d, i = 112 +- 5 deg, Gaia-only M2 = 11.1 M_J. Not a new find.
- Consistency with the Keck RV orbit (Weiss et al. 2024: P = 816.38 +- 0.70 d, e = 0.346, K = 236.0 +- 3.1 m/s, M sin i = 8.885 +- 0.117 M_J): period 0.8 sigma, e 1.1 sigma; K implied by the Gaia astrometry 273 [240, 306] m/s with the RV eccentricity (306 [260, 373] with Gaia's).
- Combining the RV M sin i with the Gaia inclination: M = 9.62 [9.26, 10.09] M_J (95% upper 10.7), more precise than the Gaia-only 11.1 M_J; firmly below 13 M_J. A small refinement, not a discovery.
- That paper also documents the conventions verified in scripts 27-28: epochs relative to J2017.5; astrometric omega refers to the photocentre orbit (companion differs by 180 deg); node restricted to a 180-deg range. Its cross-match used only the Exoplanet Archive planetary-systems table, so KOI-2677/5833/5850 (candidates) are not discussed.

## TESS re-check (2026-12-13, scripts/34_tess_recheck.py, fig_tess_recheck.png)

Script 13's 1,100 +- 730 ppm had three problems:
- **Dilution.** QLP apertures are 1.75/2.5/3.0 px (37-63"), and the QLP data-release notes describe no dilution correction. Gaia DR4 neighbours (G 15.2 at 28", 16.0 at 17", 16.1 at 24", plus ~100 fainter) give the target only 0.71 / 0.55 / 0.42 of the aperture flux (Gaussian PSF, sigma 0.65 px). Local background subtraction removes part of the faint-star floor, so the true share is somewhat higher.
- **Error.** The white-noise error was underestimated. Sliding the same template + quadratic-baseline fit across the rest of the sector gives empirical scatter of 630 (small aperture) to 1,090 ppm (best aperture).
- **Baseline.** The result depends on the baseline choice: a linear baseline gives ~1,100-1,350 ppm, a quadratic or cubic gives 1,770-2,220 ppm.

Joint template fit, quadratic baseline, diluted depths:

| Aperture | Depth (ppm) | Corrected for dilution (ppm) |
|---|---|---|
| SAP (best aperture) | 2,220 +- 1,080 | 4,070 +- 1,990 |
| KSPSAP | 1,770 +- 1,090 | 3,240 +- 1,990 |
| Small aperture | 1,850 +- 630 | 2,610 +- 890 |
| Large aperture | 2,030 +- 1,450 | 4,860 +- 3,470 |

The joint-model OCC prediction is 2,330 [2,220, 2,500]. All four apertures are consistent with it (-0.3 to -0.9 sigma, i.e. at or above the prediction). The small-aperture value is 1.1 sigma from an achromatic 1,600.

The fitted depth at the predicted time exceeds 91% of the noise trials, so TESS does not detect the dip significantly either.

Verdict: the earlier "1-2 sigma against" was a measurement artifact (high confidence that it should be withdrawn; moderate confidence in the exact dilution factor). TESS is uninformative between the two hypotheses.

## Joint model: final hypothesis comparison (scripts/32, resumed TR chains, 2026-12-13)

Both hypotheses have the same parameters, so max log-likelihoods compare directly. The TR values are after 4,000 + 16,000 steps.

| | OCC (dip = companion hidden) | TR (dip = companion in front) | Delta logL |
|---|---|---|---|
| KOI-2677 | -295.1 | -354.8 | 59.7 |
| KOI-5833 | -170.7 | -273.3 | 102.6 |

- **What penalizes TR.** The Kepler light curve fits equally well under both. The TR penalty comes entirely from the Gaia orbit terms (chi^2 contributions):
  - KOI-2677: RV omega 41.5, astrometric a0 25.1.
  - KOI-5833: RV Tp 45.2, astrometric Tp 43.3, astrometric e 33.0, RV e 10.6.
- **Robustness to Gaia errors.** If every Gaia uncertainty were underestimated by a factor 2, the gaps shrink to roughly 15 and 26. That still favors OCC.
- **Caveats.**
  - TR acceptance is 0.12-0.14. A better TR optimum can't be fully excluded, but 20,000 steps plus the initial multi-start optimiser found none.
  - The conclusion rests on DR4 conventions checked on ~180 EBs.
  - KOI-5850 is not modelled (no RV orbit).

## KOI-5850 Gaia RVs: what exists (2026-12-13)

Gaia DR4 gaia_source for KOI-5850 (2086549886125285504):
- G 14.86, Grvs 14.00, rv_nb_transits 37, rv_expected_sig_to_noise 4.1 (KOI-2677: 15.6; KOI-5833: 23.2).
- radial_velocity -42.1 +- 2.8 km/s (all_source_rvs, has_systemic_rv False).
- No row in vari_rad_vel_statistics (the other two have one) and no rvs_two_body_orbit.
- all_source_flags has_epoch_rv = True, so per-transit RVs exist, but only via DataLink/bulk files.
  - DataLink is returning HTTP 500 or empty replies on 12-13 Dec.
  - The archive is down for maintenance on 14 Dec 08:00-16:00 UT.

Expected value of those RVs, rough:
- Per-transit error is about 2.8 x sqrt(37) ~ 17 km/s, if the quoted error reflects the per-transit scatter.
- Expected K for a 0.2-0.4 Msun companion at P = 304 d is ~5-10 km/s (sin i ~ 1).
- A 37-point fit gives sigma(K) ~ 5-6 km/s, so the orbit would be at best a 1-2 sigma detection.
- Verdict: low chance the epoch RVs resolve KOI-5850 (moderate confidence).

## 2026-12-13: Data cards from Kepler pixels and the Gaia astrometric orbit (scripts 36-38)

- **Kepler pixels (36).** For all six KOI-2677 dips and three KOI-5833 dips, the per-dip difference image peaks on the
  target's Gaia position. Raw-pixel depths are constant within errors: KOI-2677 1284-1417 ppm (±30-46), KOI-5833 645-694 ppm.
  These are not corrected for crowding, so they sit below the catalog depth (1,628 ppm for KOI-2677). At 4"/pixel, this rules out
  neighbours more than a few arcseconds away, not a companion at mas separation.
- **Gaia wobble (37).** Both astrometric orbits are edge-on: i = 90.2 ± 3.4° (KOI-2677) and 89.6 ± 1.9° (KOI-5833),
  Ω = 20.4 ± 3.1° and 163.9 ± 1.8°. For an edge-on orbit, the photocentre offset along the nodes is zero at both conjunctions
  (independent of the 180° ω ambiguity). Carried into the Gaia window, the Kepler ephemeris puts the dips at offsets of
  0.012 mas (median |offset|; a0 = 0.212 mas) for KOI-2677 and 0.038 mas (a0 = 0.277 mas) for KOI-5833. That is within 1σ of zero
  for every dip, and 0.5-3.5 d and 6-10 d from the nearest zero crossing. A random time lands that close in 3% and 9% of cases.
  This is a picture of information already inside the joint model (scripts 32-33), not a new independent test.
- **Zoom (38).** The UKIRT J, Palomar AO K and Gemini speckle images of KOI-5833 show a single star. The expected companion
  separation is about 1.6 mas (1.23 AU at parallax 1.31 mas), roughly 14-16× below Gemini's diffraction limit (22-26 mas at 716-832 nm).

## Review response: joint models v2 and v3 (2026-12-13)

An independent AI review (separate session, given the code and data, not our conclusions) was run on v2. Its demonstrated points, our checks, and the fixes:

- **RVS orbits are not independent** (found before the review, from the DR4 data model, rvs_two_body_orbit): P, Tp, e, i, ω come from a preliminary astrometric solution; only K and γ are fitted. All 638,966 published K are positive, so the 180° choice is carried by the sign of the RV curve. v1 counted P, e, ω, Tp twice. v2 (`scripts/39`) uses the astrometric 7×7 covariance block (parallax, a0, ω, i, e, P, Tp), sums over the four equivalent orientations, and keeps only the signed K.
- **The astrometric term is orientation-blind.** Reviewer check: the OCC best point evaluated as TR with ω+180 gives an identical chi_ast. So v2's "Gaia astrometry only" gap (62 and 46) came from the light curve plus priors, not from Gaia.
- **v2 TR solutions were pinned against priors.** KOI-5833 TR (seed 23) sat on the r2 = R2/M2 bound of 0.5, with M1 0.59 and R1 2.16 (log-prior -31). Three TR seeds found different modes (-214.5, -211.0, -215.1).
- **v3** (`scripts/42`): R2/M2 free in 0.02-4, companion Kepler flux free (1e-6 to 0.1), RVS amplitude projected onto the RVS template (v2's step function at 90° let some TR chains sit on its edge), stellar priors documented (KOI-5833 Gaia DR3 FLAME 1.06 ± 0.08 M☉, 1.54 ± 0.08 R☉; KOI-2677 1.10 ± 0.15 M☉, 1.77 ± 0.20 R☉ from TIC 1.69 and DR25 1.85). Chains: OCC seed 11, TR seeds 11, 23, 37 per star; 3,000 steps × 32 walkers.
- **v3 results** (`scripts/45`, `data/joint_v3_evidence.csv`; Δ = OCC − TR, max log-posterior, log-likelihood in brackets):

| | light curve + astrometry | + RVS amplitude | + archival RVs | all |
|---|---|---|---|---|
| KOI-2677 | 44.6 [39.7] | 54.6 [49.6] | 114.6 [109.5] | 124.8 [119.8] |
| KOI-5833 | 13.9 [12.6] | 24.0 [23.2] | 13.0 [11.7] | 23.0 [22.3] |

  - OCC fits measure R2 = 0.41 [0.33, 0.51] and 0.27 [0.21, 0.36] R☉ and F2 = 1,690 and 772 ppm, with M2 = 0.41 and 0.22 M☉: on the M-dwarf main sequence, without assuming it.
  - KOI-2677 TR best: dark body R2 0.11 R☉, M2 0.17, R1 2.34 R☉; fits the light curve equally (chi_lc 581.4 vs 581.2) only by moving the orbit away from Gaia's (chi_ast 81 vs 2).
  - KOI-5833 TR best: dark body R2 0.046 R☉; astrometry fine (chi_ast 4.5 vs 3.5) but the light curve is worse by Δχ² = 24.
  - TR seeds agree on max log-posterior to within 0.4.
- **RVS-sign calibration redone** (`scripts/44`): both conjunctions computed for eccentric orbits. 29 Kepler FP EBs with RVS orbits: at tolerance 0.05 in phase, 13 eclipses at the companion-in-front conjunction, 8 at the other, 8 at neither (tolerance 0.08: 16/8/5). The sign is about 2:1 reliable, not the 59% vs 7% given earlier.
- **K<sub>s</sub> prediction** (`scripts/43`): empirical colours from Pecaut & Mamajek (2013, v2018.08.02), Kepler band bracketed by Rc and (Rc+Ic)/2, T1 over the catalogue range. KOI-2677 3.4-10.0× (mid 6.0), KOI-5833 7.3-18.1× (mid 11.1). The blackbody values (3.2× and 6.4×) were biased low because Tm(M2) runs 100-400 K hot.
- **Not yet done:** correlated-noise (red-noise) treatment of the Kepler light curves; third light; nested-sampling evidence.
- **Reviewer's own confidence (for the record):** occultation 85% (KOI-2677) and 65-70% (KOI-5833), given before v3. Ours after v3: about 90% and 80%.

### Second review of v3 (2026-12-13)

The same reviewer re-checked v3 against its outputs and signed off for submission after two wording fixes, both made:
- "Dip depths match the expected flux share" held for KOI-5833 (expected 390-1,290 ppm vs 772 observed) but not cleanly for KOI-2677 (1,500-9,900 ppm expected vs 1,690; at the low end). `scripts/43`, `data/kepler_flux_share_expected.csv`.
- "Both signals are secondary eclipses" softened to "most likely"; KOI-5833 called the weaker case.
Other checks by the reviewer: Δln L values reproduce; R2 halves of the chain agree; no OCC sample has R2 < 0.1 R☉; KOI-5833's light-curve Δχ² splits 10.1/7.6/7.7 over its three dips; residual lag-1 autocorrelation -0.06 and +0.05 (white). Chains are short (R2 autocorrelation time 180-250 steps; 1,500 post-burn steps).
The TESS paragraph was cut from the research note for length (1,500-word limit); the TESS result is unchanged (TESS re-check section).
Reviewer's confidence after v3: occultation about 90% (KOI-2677) and 80% (KOI-5833); stellar companion about 97% and 94%.



## Update 29 Dec 2026: Roman commissioning imaging (F146)

Roman WFI commissioning frames (program 1087, 28 s, F146), code in `scripts/roman`, tables in `data/roman`, figure `fig_roman.png`.
The PSF is built from about 90 stars per target on the same detector within minutes of the host frame, not from a simulated PSF.

**KOI-5833: no neighbour that could make the dip at 0.8-3.6".** A 783 ppm dip needs a star within 7.8 mag of the host even if it is
totally eclipsed. Injected stars are recovered in >= 90% of trials to 8.5 mag at 0.8", 9 at 1.0" and at least 9.5 at 1.2-3.6" (the grid stops there).
Nothing is detected. Not excluded: anything inside about 0.7".

**The 6.9" neighbours are not the source.** (PA 148, G 17.1; PA 306, G 20.0.) In Kepler pixels, a dip on either star fits worse than a dip on the
host in all three events, and would need eclipse depths of about 3.7% and 52%. They bias the centroid estimator by only 0.02".
With a pixel-integrated PRF and the neighbours modelled, the three dips give offsets of (-0.3, +1.4), (+0.3, +1.0) and (-2.0, -0.9)" (RA, Dec):
no common position. KOI-2677, whose dip APOGEE ties to the target, has one dip offset by 1.1-1.4". The KOI-5833 offset is most likely systematic.
Caveat: the Gaussian PRF is a poor fit in two of the three quarters (reduced chi2 about 5-6).

**Other period matches** (needed contrast = total eclipse of a star of the host's colour):

| KOI | Needed dmag | Excluded beyond | Note |
|---|---|---|---|
| 1154.01 | 4.6 | 0.6" | |
| 2677.01 | 7.0 | 1.25" | streaked epoch; residuals inside 1.7" look like those of control stars |
| 3787.01 | 5.3 | 1.0" | streaked epoch; residual at 0.6" (dmag 4.7), 28% of controls have a stronger one; unconfirmed |
| Kepler-1541 b | 9.4 | not tested | deeper than the grid (9) |
| 5156.01 | 3.2 | 0.6" | |
| 5284.01 | 6.5 | 0.6" except the 2.1" star | two neighbours, below |
| 5833.01 | 7.8 | 0.8" | |
| 5850.01 | 7.1 | 0.8" | three stars at 3.0-3.5", dmag 8.0-8.4, too faint |
| 6068.01 | 6.7 | 0.8" | |

**KOI-5284: two neighbours**, each seen in two dithers: 2.13", PA 221, dmag 6.51; and about 1.2", PA 62, dmag 7.5. Neither is in Gaia DR3 (G < 20.5),
and ExoFOP lists no companion. They may be background stars. The first sits at the needed contrast (6.46), so it could make the 2,600 ppm dip only if
totally eclipsed and no redder than the host. Not checked against Furlan et al. 2017 (VizieR was down) or Gaia DR4.

Checks: 41 of 42 real Gaia companions at 0.7-3.7" recovered (the other fell on masked pixels). Caveats: commissioning data, preliminary
calibration; F146 contrasts use a G/colour relation because the hosts are saturated; a star bluer than the host has a larger F146 contrast than Kepler contrast.

## Update 17 Dec 2026: joint model v4 (two independent implementations)

Spec: v3 plus, for KOI-2677, the 21 APOGEE DR17 visits (error sqrt(vrelerr² + 0.08²), γ profiled) replacing the
McDonald-Keck term; for KOI-5833, v(2014-02-21) − v(2014-07-26) = +3.5 ± 1.3 km/s replacing the absolute-RV term.
Run separately by two agents (`scripts/v4/opus`, `scripts/v4/fable`; tables in `data/joint_v4/`). 32 walkers,
4000-5000 steps, two seeds each; τ 130-340 steps, R-hat ≤ 1.02 except non-converged KOI-2677 TR (irrelevant, 10⁴ worse).

| | KOI-2677 OCC | KOI-5833 OCC |
|---|---|---|
| e | 0.452 [0.450, 0.455] | 0.36 [0.32, 0.40] |
| ω (°) | 329.7 [329.2, 330.2] | 217 [211, 224] |
| M2 (M☉) | 0.354 [0.326, 0.381] | 0.22 [0.21, 0.24] |
| R2 (R☉) | 0.35 [0.30, 0.39] | 0.27 [0.21, 0.37] |
| F2 (ppm) | 1,720 [1,644, 1,860] | 776 [740, 900] |
| K (km/s) | 10.53 | 5.68 |

Δln L (OCC − TR): KOI-2677 6.8 (lc+ast), 20.2 (+RVS), ~9,930 (+APOGEE); KOI-5833 13.4-13.7, 23.4-23.9, 28.8-29.5.
The KOI-2677 lc+ast transit mode (e 0.40, ω ≈ 170°, M1 0.85, R1 2.39, M2 0.28, R2 0.11, F2 ≈ 0) was found only by
the Opus run's per-variant MCMC; I confirmed it in the Fable code (logpost −304.36 both). Note: in
`data/joint_v4/opus/v4_evidence_final.csv` the chi columns of rows marked "variant MCMC" are stale; the
logpost/loglike values are right (see its log).

Other checks: KOI-2677 Td unchanged from v3 (0.13 min); APOGEE conjunction pull +0.05 ± 0.08 to +0.18 ± 0.16 d;
χ²_ast 2.2 → 5.1 (a0 0.186 vs Gaia 0.212 ± 0.020 mas); T1 = 5700 vs 6055 vs 6140 K in the G-band flux share changes
the fit by 0.01 in ln L. K_s depth: empirical colours 0.99-1.96% (KOI-2677) and 0.57-1.40% (KOI-5833)
(`scripts/51`); blackbody 0.71% and 0.50%.

### Chance-coincidence estimates (Dec 2026)

Per object, the probability that an unrelated Kepler-field Gaia DR4 orbit matches the KOI period as closely as observed
(0.21% for KOI-2677, 0.24% for KOI-5833): 0.04-0.08% and 0.11-0.12% (two independent recounts over 33,000-94,000 field
orbits; within 2% it is 0.4-1.0%). Adding that the Kepler dips also fall at the Gaia orbit's predicted conjunction
(3% and 9% chance) gives about 10^-4 or less for an unrelated eclipsing source behind KOI-5833.

### Review of the revision (18 Dec 2026)

An independent review (Fable) checked the revised note against the editor's email and the data. Fixes applied: KOI-5833
velocity sign wording and transit prediction (-1.2 to -1.9 km/s from fits without the ground datum; -1.0 was from chains
already fitted to it); "both dips are therefore occultations" softened; implementation-agreement sentence made accurate;
centroid offsets stated as 1.3-1.8 arcsec (2-3 sigma); uncited references removed. Note: `data/joint_v4/fable/joint_v4_dlnL.csv`
and `joint_v4_evidence.csv` list KOI-2677 TR lc_ast/lc_ast_rvs maxima (39.7, 49.6) that are superseded by the Opus
per-variant MCMC (6.8, 20.2), which reproduces in the Fable code.
