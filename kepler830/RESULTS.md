# Kepler-830 / KOI-1377: results (30 Dec 2026)

KIC 7211469, TIC 271433874, Gaia DR3 2077956171962729856, Gaia DR4 2077956171965293952. Not peer reviewed.

## Summary

- **The host is a close double star. Confidence: high.** Gaia DR4 epoch images: separation 144 mas (+/- 2), PA 74.9 deg (+/- 0.5), fainter star 0.80 mag down in G (+/- 0.05).
- **It is almost certainly bound. Confidence: high.** The two stars share their motion to about 0.4 mas/yr. Projected separation about 250 au (220-310).
- **The Roman frames show the pair, but do not measure it well.** They give the axis; they do not support the earlier "0.75 +/- 0.15 mag".
- **Not a new suspicion.** The star's RUWE has been public since Gaia DR2 and has already marked it as a binary candidate. No published separation, angle or contrast was found (moderate confidence; the search has gaps, below). "First measurement of the pair, as far as we found" is defensible. "Discovery of a binary" is not, yet.
- **Planet b is about 2.5 Earth radii (2.1-3.0) on the brighter star, 2.9 (2.6-3.3) on the fainter**, not 1.74. On A the increase has two roughly equal parts: the companion's light (22%) and a larger star than catalogued (20%). Confidence: moderate, because it rests on a new parallax.
- **Which star it orbits is undecided**, and the Kepler light curve cannot decide it.
- **The signal is still best explained by a planet.** Eclipsing binaries total between 6e-6 and 2e-4 with the companion included.
- **Keck and Gemini: no observation of this star found** in either public archive.

## 1. Is the pair real?

### Gaia DR4 epoch data (new here; the decisive evidence)

Gaia crosses the star at many angles, so a fixed instrument artefact cannot imitate a pair.

- **Photometry.** G drops from 21,800 to 14,850 e/s when the scan runs within about 30 deg of PA 76.8 +/- 1.2 (in 15 of the 24 transits within 25 deg of it). BP and RP, which use wide windows, stay constant (1.7%, 0.8%). G scatter is 13.5%, against 0.2-1.0% in 12 nearby single stars.
- **Images.** 644 CCD windows, 81 transits, 2014.8-2019.9. Line spread function built from 19 single stars of similar G and colour, separately for each CCD strip, row and telescope. A second star lowers chi2 by about 150,000 (of 180,000). The largest drop in the 19 single stars is 157, a thousand times smaller.
- **Injected pairs** (142 mas, 0.84 mag, random angle, in each of the 19 stars) all come back, 1.5 +/- 0.5 mas too close and 0.04 mag too faint. The summary values are corrected for this. Raw: 142.4 mas, 0.84 mag.
- **Direction.** The fainter star is east-northeast. The opposite solution is worse by more than 100,000 in chi2.
- **Weak points.** The two line-spread sets differ by 0.8 deg in PA and 0.3 mas. The fit still leaves about twice the residual of a single star, so the errors above are padded, not formal. The secondary's redder colour is not modelled.

### Roman WFI, F146 (independent refit)

Program 1087 commissioning, 3 Nov 2026. **Only two frames in the archive cover the star**, 85 s apart, same roll. No second roll exists. The PSF was broadened by a thermal test and the calibration is preliminary. The star lies in different corners of the detector in the two frames, so the PSF errors are partly independent, not fully.

Own PSF model from 130-147 stars per frame, first read minus reference read, linearised, star under test left out of its own PSF.

| | Frame 1 | Frame 2 | Joint |
|---|---|---|---|
| chi2, one star to two (81 pixels per frame) | 216 to 116 | 217 to 77 | 449 to 202 |
| Separation | 0.096" | 0.115" | 0.103" |
| PA (mod 180) | 75.6 | 74.6 | 75.2 |
| Contrast (mag) | 0.59 | 0.13 | 0.45 |
| Comparison stars with a larger drop | 1 of 43 | 2 of 55 | 1 of 37 |

- **False positives: 1-2 per frame, as reported before.** All of them have poor fits even with two stars. Among stars with usable fits none matches the target (0 of 27, 0 of 39, 0 of 13 joint). The joint sample is small.
- **Injections** (0.145", 0.75 mag; 33 fits, many repeats of the same few stars): separation 0.141 +/- 0.028", axis good to about 8 deg, direction reversed in 6%, contrast 0.7 mag too faint with 0.47 mag scatter.
- **Verdict on the earlier numbers.** Position 0.145" and PA 76.5 agree with Gaia. The contrast agrees too, but its quoted error is too small: these frames cannot give it to better than about 0.5 mag with this PSF model.
- **Unresolved tension.** Fixing the Gaia offset costs the target 107 in chi2; in 13 stars with the same pair injected the cost is -20 to 63. This fit prefers a smaller separation and the reversed direction. The likely cause is PSF or detector error in a core this bright. One injected star fails the same way. It is not evidence of orbital motion.

## 2. Was it already known?

| Source | What it says |
|---|---|
| Berger et al. 2020 | Lists the star with **RUWE 24.88** (Gaia DR2) and zero resolved Gaia companions. Treats it as single: 1.14 Rsun, 1115 pc |
| Godoy-Rivera et al. 2025 | Marks every Kepler target with DR3 RUWE of 1.4 or more as a binary candidate. At 34.7 this star qualifies. Their table was not readable, so the entry itself is not checked |
| Sullivan, Dattilo & Batalha 2025 | High-RUWE Kepler sample. Requires parallax error below 10%, which this star fails, so it should be absent. Table not checked |
| Ziegler et al. 2017 (Robo-AO III) | Observed 2014 Jul 17, LP600, image quality **"low"**, no companion. A 0.8 mag pair at 0.14" is at the 0.12-0.15" image width: not excluded by that image |
| Furlan et al. 2017 | Lists only the Robo-AO image; no companion |
| Law 2014, Baranec 2016, Ziegler 2018 (IV, V), Kraus 2016, Sullivan 2022-2024 (I-IV) | Star not found in the text or tables distributed with the arXiv versions |
| Berger et al. 2018 | Not in the tables (parallax too poor) |
| Marquart 2026 (pairs in DR4 epoch images) | Same method, but limited to G < 13; this star is G 15 |
| Ziegler et al. 2026 (DR4 recovery test) | Uses known companions only; star not mentioned. Shows DR4 does not split pairs below 0.15" |
| Gaia DR4 | No entry in the non-single-star tables queried, no resolved second source. It does flag 74 of 93 transits as blended |
| ExoFOP | No companion. One image (Robo-AO, 2014 Jul 17) and one spectrum (KPNO 4 m, 2014 Jun 7) |
| Keck Observatory Archive | **Nothing** within 3' in 11 current instrument tables, or within 1' in the other three; nothing under the star's names. A control star returned data |
| Gemini archive | **Nothing** within 1' or under nine spellings of its names. Nearest target is another star about 10' away. A control star returned 500 files |

**Gaps:** VizieR and SIMBAD were down (404 on 30 Dec), so there was no all-catalogue search and no Washington Double Star check. NASA ADS was not reachable. Keck and Gemini were searched on 30 Dec, by position and by name. Speckle cameras brought to Gemini by visiting teams may not be in its archive, so that route is not fully closed. Whether the archives list data still under proprietary restriction was not checked. Private data elsewhere cannot be excluded.

**Morton et al. 2016 (validation of planet b):** false positive probability 1.3e-4, computed for a single star with a 0.5" exclusion radius. No high-resolution image constrains the close pair.

## 3. Bound or chance?

- Field stars with G 14.75-16.75: 4.5e-4 per square arcsec, so 9e-5 within 0.25". Expected bound companions with this separation and brightness: about 1.5% of such stars. Ratio about 180:1.
- Relative motion from the Gaia images: (+0.13, -0.27) mas/yr, errors about 0.2-0.3. Escape speed at this separation is about 0.5 mas/yr at 1750 pc. Only 0.6-5% of field stars would match that closely. Combined: **above 3000:1 for bound**. The prior is an order-of-magnitude estimate.
- **Distance about 1750 pc (1530-2120)**, giving a projected separation of 250 au (220-310) and an orbital period of order 2500 yr. See section 4.

## 4. The two stars

**A new parallax.** The Gaia catalogue parallax (1.00 +/- 0.38 mas) comes from a single-star model that does not fit. The pair model gives the brighter star's own position in every Gaia window, so the ordinary astrometric fit can be redone on that.

- The scatter falls from 8.2 to 1.1 mas, the same as for single stars. This is a further confirmation of the pair.
- **Parallax 0.47 +/- 0.15 mas**, or 0.54 +/- 0.13 with a 0.07 mas zero-point correction. In 19 single stars the same method matches the catalogue with a scatter of 0.08-0.09 mas.
- It is lower than the catalogue value, but only by about 1.3 sigma of the catalogue error.

**Two coeval stars** fitted to seven blended magnitudes, the blended temperature, the resolved G contrast and this parallax:

| | Brighter star (A) | Fainter star (B) | Catalogue, as one star |
|---|---|---|---|
| Mass (Msun) | 1.20 (1.11-1.30) | 1.05 (0.98-1.13) | 1.155 |
| Radius (Rsun) | 1.41 (1.20-1.76) | 1.05 (0.96-1.20) | 1.176 |
| Temperature (K) | 6140 (6030-6250) | 5930 (5760-6120) | 6096 |
| Density (g/cc) | 0.60 (0.33-0.93) | 1.26 (0.91-1.62) | 1.00 |

Distance 1750 pc (1530-2120), age 3.6 Gyr (2.0-5.0). Contrast in J 0.72, in K 0.68.

- **How much the parallax matters.** Radius of A: 1.41 with it, 1.36 with none, 1.27 with the catalogue value. All lie above the catalogued 1.18. Adding a loose spectroscopic gravity gives 1.33.
- The fit is good in all seven bands, but a single larger star fits the colours equally well. Colour does not prove the pair; the images do.
- Evolution tracks are older analytic ones (Hurley et al. 2000), checked on the Sun (1% in radius). Colours come from Kepler-field stars. The KIC-based g magnitude was left out: it disagrees with the other bands by 0.13 mag.

## 5. Planet b on each star

Long-cadence data, 103 usable transits of 118. The noise comes from folding this star's own light curve thousands of times at random times away from the transits.

| | On A | On B |
|---|---|---|
| **Radius (Earth)** | **2.46 (2.12-3.04)** | **2.86 (2.56-3.27)** |
| Radius ratio | 0.016 | 0.023 |
| Impact parameter | 0.42 (0.15-0.66) | 0.24 (0.07-0.46) |
| Best fit, chi2 (40 bins; no transit = 282) | 26.2 | 26.4 |

- **Undecided.** Light curve plus geometry favour A by 1.6-2.1 to 1, depending on the assumed eccentricity. That is no real preference.
- **More Kepler data analysis will not help.** Planets planted on A and on B in real noise give the same spread of odds (median 1.7:1 and 1.6:1 for A).
- **This replaces the earlier 2.1 and 2.4 Earth radii**, which corrected only for the companion's light and kept the catalogue's star size.

## 6. False-positive check with the companion included

Direct checks on the light curve:

- **Odd and even transits agree:** 173 +/- 15 and 198 +/- 17 ppm. The difference is matched or beaten in 30% of noise trials. The catalogue's odd/even statistic (0.017) looked worrying; this test does not support a problem.
- **No secondary eclipse:** -16 +/- 13 ppm at half phase, nothing above 33 ppm at any other phase.
- **Centroid** (catalogue): 0.41 +/- 0.42" from the target. No sign of a wider source; it cannot separate A from B.

| Scenario | Probability |
|---|---|
| Planet on A | 0.61 |
| Planet on B | 0.38 |
| Planet on a third, unseen bound star | 0.008 |
| Planet on a background star | 7e-5 |
| Eclipsing binary behind the pair | 6e-6 |
| Eclipsing binary on A, B or an unseen third star | below 1e-9 |

- **All eclipsing binaries: about 6e-6.** With binaries ten times more common and planets three times rarer than assumed: 2e-4.
- Eclipsing binaries on A or B fail on shape. The best one found reaches chi2 38 on A and 80 on B, against 26 for a planet, and needs a grazing 0.08 Msun companion on a very eccentric orbit.
- **Cross-check with TRICERATOPS 1.1**, with B entered as a known bound star: radii 2.5 and 2.7, eclipsing binaries about 2e-4 (a quarter of that from a star 10" away that the centroid rules out). Its headline false-positive probability is 0.17, almost all of it because it counts a planet on B, or on an unseen companion, as "false".
- **What this supports.** A planet somewhere in this pair: about 99%. A planet on a named star: no. This is not a formal validation.
- **Rates assumed:** planets 0.10 per star per unit ln(radius) at 8-16 days (good to a factor 2); close binaries at that period 0.6% (factor 3); a third star 15%, mass uniform. Background stars from Gaia counts, extrapolated below G 20.
- **Not covered:** white-dwarf companions, brown dwarfs as a separate class, instrumental false alarms, any link between the pair and planet formation. The radius limit between planet and brown dwarf was set at 22 Earth radii.

## 7. What would settle it

1. **One adaptive optics or speckle image on an 8-10 m telescope** (Keck/NIRC2 or Gemini, ideally J and K, or two optical bands). 0.14" at 0.8 mag is easy. Confirms the pair, gives colours, tests whether both stars fit one distance and age.
2. **A resolved or two-component spectrum** (adaptive-optics-fed or high resolution): temperatures and velocities of each star, then firmer radii. The star sizes are now the largest error in the planet's radius.
3. **Which star hosts the planet** is hard: about 280 ppm on A is too shallow for resolved ground-based transits at 0.14". It may stay undecided.
4. **Roman frames at another roll with the final PSF**, if any are taken: free check, but it adds little after item 1.

First, before any claim of priority: repeat the VizieR, SIMBAD and WDS searches when CDS is back.

## Sources

arXiv: 2001.07737, 2501.18719, 2511.02643, 1605.03584, 1612.02392, 1312.4958, 1604.08604, 1712.04454, 1804.10208, 1604.05744, 2206.12304, 2208.07428, 2302.08532, 2406.17648, 1805.00231, 2612.32202, 2612.17811, 1605.02825. Data: MAST, Gaia archive (DR3, DR4), NASA Exoplanet Archive, ExoFOP, Keck Observatory Archive, Gemini Observatory Archive.
