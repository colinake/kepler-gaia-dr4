# Kepler-830 / KOI-1377: results (30 Dec 2026)

KIC 7211469, TIC 271433874, Gaia DR3 2077956171962729856, Gaia DR4 2077956171965293952. Not peer reviewed.

## Summary

- **The host is a close double star. Confidence: high.** Gaia DR4 epoch images: separation 144 mas (+/- 2), PA 74.9 deg (+/- 0.5), fainter star 0.80 mag down in G (+/- 0.05).
- **It is almost certainly bound. Confidence: high.** The two stars share their motion to about 0.4 mas/yr. Projected separation about 200 au (160-230).
- **The Roman frames show the pair, but do not measure it well.** They give the axis; they do not support the earlier "0.75 +/- 0.15 mag".
- **Not a new suspicion.** The star's RUWE has been public since Gaia DR2 and has already marked it as a binary candidate. No published separation, angle or contrast was found (moderate confidence; the search has gaps, below). "First measurement of the pair, as far as we found" is defensible. "Discovery of a binary" is not, yet.
- **Planet b is about 2.1 Earth radii on the brighter star, 2.4 on the fainter**, not 1.74. It is still planet-sized either way. Which star it orbits is unknown.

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
| ExoFOP | No companion |

**Gaps:** VizieR and SIMBAD were down (404 on 30 Dec), so there was no all-catalogue search and no Washington Double Star check. NASA ADS was not reachable. Private or unpublished imaging cannot be excluded.

**Morton et al. 2016 (validation of planet b):** false positive probability 1.3e-4, computed for a single star with a 0.5" exclusion radius. No high-resolution image constrains the close pair.

## 3. Bound or chance?

- Field stars with G 14.75-16.75: 4.5e-4 per square arcsec, so 9e-5 within 0.25". Expected bound companions with this separation and brightness: about 1.5% of such stars. Ratio about 180:1.
- Relative motion from the Gaia images: (+0.13, -0.27) mas/yr, errors about 0.2-0.3. Escape speed at this separation is about 0.7 mas/yr. Only 0.6-5% of field stars would match that closely. Combined: **above 3000:1 for bound**. The prior is an order-of-magnitude estimate.
- **Distance: 1410 pc (1230-1590)**, from the primary's expected luminosity, giving **203 au (178-229)**. Berger et al.'s 1115 pc gives 161 au. The Gaia DR4 parallax (1.00 +/- 0.38 mas) gives 144 au (104-233), but it comes from a failed single-star fit and should not be trusted. Orbital period of order 2000 yr.

## 4. Planet b

Gaia G is close to the Kepler band, so its contrast is used directly. The F146 route needs a colour correction, done with main-sequence stars in the Kepler field.

| | Kepler contrast | On the brighter star | On the fainter star |
|---|---|---|---|
| Radius factor, Gaia contrast | 0.80 +/- 0.07 | 1.216 +/- 0.013 | 1.39 (1.38-1.43) |
| Radius (Earth), star radius 1.15 +/- 0.13 Rsun | | **2.1 (1.8-2.4)** | **2.4 (2.1-2.7)** |
| Radius factor, F146 contrast taken as 0.75 +/- 0.3 | 0.96 (0.56-1.39) | 1.19 (1.13-1.26) | 1.41 (1.38-1.50) |
| True transit depth (ppm) | | 294 | 613 |

- The secondary is about 0.95 Msun if bound and coeval. The factor for it is stable because a fainter star is also a smaller one.
- Most of the error is the star's radius, not the contrast. That radius comes from blended light and has not been re-derived for two stars.
- **Transit duration does not decide it.** A central, circular transit lasts 4.6 h (4.1-5.1) on the primary and 4.2 h (3.9-4.5) on the secondary; observed 4.62 +/- 0.15 h. This favours the primary by only 1.3-2 to 1. The catalogue stellar density, 0.48 (+0.47, -0.39) g/cc, is too uncertain to help. Kepler's centroid (errors about 0.4") cannot separate stars 0.14" apart.
- **Validation needs redoing.** Morton et al. state that their radii assume an unblended target and that a planet on a companion star is not counted as a false positive. The code used did not support a known close companion. Whether an eclipsing binary on either star is now more likely has not been computed. The planet status is not overturned: both radii are planetary. The published radius is too small. It moves the planet from the lower edge of the radius gap to the sub-Neptune side.

## 5. What would settle it

1. **One adaptive optics or speckle image on an 8-10 m telescope** (Keck/NIRC2 or Gemini, ideally J and K, or two optical bands). 0.14" at 0.8 mag is easy. Confirms the pair, gives colours, tests whether both stars fit one distance and age.
2. **A resolved or two-component spectrum** (adaptive-optics-fed or high resolution): temperatures and velocities of each star, then proper radii.
3. **Refit the Kepler transits** with both stars' densities and light, then redo the validation with a tool that accepts a known companion. No new data needed after 1 and 2.
4. **Which star hosts the planet** is hard: 294 ppm is too shallow for resolved ground-based transits at 0.14". It may stay undecided.
5. **Roman frames at another roll with the final PSF**, if any are taken: free check, but it adds little after item 1.

First, before any claim of priority: repeat the VizieR, SIMBAD and WDS searches when CDS is back.

## Sources

arXiv: 2001.07737, 2501.18719, 2511.02643, 1605.03584, 1612.02392, 1312.4958, 1604.08604, 1712.04454, 1804.10208, 1604.05744, 2206.12304, 2208.07428, 2302.08532, 2406.17648, 1805.00231, 2612.32202, 2612.17811, 1605.02825. Data: MAST, Gaia archive (DR3, DR4), NASA Exoplanet Archive, ExoFOP.
