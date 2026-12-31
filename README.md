# Kepler × Gaia DR4

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25263725.svg)](https://doi.org/10.5281/zenodo.25263725)

A hobby project, done with an AI assistant (Anthropic's Claude), that cross-matches every Kepler Object of
Interest (KOI) host star against Gaia Data Release 4 (released December 2026). The goal is to find Kepler
planet candidates whose host star Gaia now shows to have a stellar companion at the planet's period.

**Status: not peer reviewed. Critique is very welcome.** Please open an issue, especially on the weak spots below.
All code was written with an AI assistant and has not been independently reviewed by a person.

## Main result

KOI-2677.01 (P = 237.8 d) and KOI-5833.01 (P = 440.2 d) have Gaia DR4 astrometric orbits at the Kepler period.
Those orbits imply companions of about 0.35 and 0.22 solar masses: stars, not planets.

Our interpretation: each Kepler dip is the **occultation** of an M-dwarf companion (it passes behind the primary
and its light is blocked). The transit at the other conjunction misses because the orbit is eccentric.

| Evidence | Where |
|---|---|
| An unrelated Kepler-field Gaia orbit matches either period this closely only about 0.1% of the time | RESULTS.md (chance estimates) |
| With the orbit fixed by Gaia, the dip shape measures the eclipsed body's radius: 0.35 and 0.27 R☉, as expected for M dwarfs of these masses (no mass-radius relation assumed) | `scripts/v4` |
| 21 APOGEE DR17 velocities of KOI-2677 put the companion-behind conjunction 0.17 ± 0.16 d from the dips and the companion-in-front conjunction 60 d away: transit excluded | `scripts/49` |
| KOI-5833: archival Keck/HIRES and TRES velocities change by +3.5 ± 1.3 km/s; occultation predicts +2.6, transit −1.0 | `scripts/50` |
| Joint model v4, occultation minus transit Δln L: 7 and 13 (light curve + astrometry), ~10⁴ and 29 (all terms) | `scripts/v4`, `data/joint_v4` |
| Prediction: K<sub>s</sub> occultation depths 0.7–2.0% (KOI-2677) and 0.5–1.4% (KOI-5833) | `scripts/51` |

Confidence that the companions are stars: high. Confidence in the occultation interpretation: very high for KOI-2677
(APOGEE), high for KOI-5833. Near-infrared photometry of a dip would confirm it (next KOI-2677 events: 2027-10-09 and 2028-06-03).

These are not the only period matches. Of 8,214 hosts in the Exoplanet Archive cumulative KOI table (9,564 KOIs), 8,002 matched a DR4 source. Nine KOIs not listed as false
positives match a Gaia orbital period within 2% (`data/period_match_nonFP.csv`). Of the other long-period ones, **KOI-5850.01** has no Gaia RVS orbit and is
unresolved, KOI-3787.01 is a false positive in DR25 (a candidate in the cumulative table), and KOI-5284.01 has a poorly constrained Gaia orbit.

Write-ups: [`writeup/rnaas/rnaas.pdf`](writeup/rnaas/rnaas.pdf) (research note, current),
[`writeup/explainer.pdf`](writeup/explainer.pdf) (plain-language explainer, current),
[`writeup/technical_summary.pdf`](writeup/technical_summary.pdf) and [`writeup/three_kois.pdf`](writeup/three_kois.pdf) (older; they predate the v3 model below).
The full log, including claims we later withdrew, is [`RESULTS.md`](RESULTS.md); its first section is the current status.

Public ledger entry: [skydex.org/koi-2677-koi-5833-gaia-dr4-eccentric-binaries](https://skydex.org/koi-2677-koi-5833-gaia-dr4-eccentric-binaries) (SkyDex, 24 Dec 2026; matches the revised RNAAS submission).

## Corrections (2026-12-17, joint model v4)

- **The v3 Δln L = 40 for KOI-2677 (light curve + astrometry) was wrong.** The v3 search never found the best transit
  solution under that likelihood. Two independent v4 implementations agree it is 7 (the transit solution needs a
  2.4 R☉ primary and a dark 0.28 M☉ companion). The v3 "120 with all terms" also included the biased 8 km/s term below.
- **The 8.0 km/s drop between the 2013 McDonald and Keck spectra was biased** (telluric reference bands from different
  chips). Measured on the same chip it is 6.9 km/s, matching the APOGEE orbit (6.86).
- KOI-2677 now uses APOGEE: e = 0.452, M2 = 0.35 M☉, R2 = 0.35 R☉. The old "shallow dip" concern is gone: the
  expected companion flux, 1,090–3,140 ppm, now brackets the observed 1,720 ppm.
- The ExoFOP HIRES files do not share chip zero points between epochs; the earlier KOI-5833 +5.5 km/s was an artefact.

## Corrections after review (2026-12-13)

An independent AI review of the analysis found real problems. What changed:
- **The Gaia RVS orbits are not independent.** In DR4 they reuse P, e, i, ω and Tp from the astrometric solution and fit only K and γ.
  The earlier model (`scripts/32`) counted them as separate evidence, which inflated Δln L to 60 and 103. Those numbers are withdrawn.
- **The Gaia astrometry cannot tell occultation from transit by itself** (ω is ambiguous by 180°). What it does is fix the orbit, so the light curve can measure the companion's size.
- **The v2 transit fits were pinned against a companion mass-radius prior.** v3 (`scripts/42`) drops that prior and the blackbody flux prior; the light curve then measures R2 itself.
- **The RVS-sign check on known eclipsing binaries was too optimistic.** Computing both conjunctions properly for eccentric orbits, the sign picks the eclipsing conjunction about 2 times in 3, not 9 in 10 (`scripts/44`).
- **The K<sub>s</sub> prediction was conservative.** Blackbodies gave 3-6×; empirical colours give about 6× and 11× (`scripts/43`).
- Stellar priors are now documented (Gaia DR3 FLAME for KOI-5833; TIC v8.2 and Kepler DR25 for KOI-2677).

## Known weak spots (please push on these)

1. **KOI-5833 rests mostly on the light-curve shape.** Δln L = 13 from the light curve + astrometry assumes white noise; correlated Kepler noise would lower it.
   Its orientation evidence from the RVS amplitude is 2.1σ and only ~2:1 reliable; its archival RVs are uninformative.
2. ~~KOI-2677's dip is shallow for its companion.~~ Resolved by v4: with M2 = 0.35 M☉ (APOGEE) the expected Kepler-band share is 1,090-3,140 ppm against 1,720 ppm fitted (`scripts/51`).
3. **Maximum-likelihood comparison, not Bayesian evidence.** Log-priors differ by at most 5, so this should not change the sign.
4. **Third light is not modelled.** An unresolved third star would dilute the depths; the photocentre orbit size limits this but does not exclude it.
5. **The catalog Teff of KOI-2677 disagrees**: 5,185 K (DR25) vs 6,140 K (TIC). This mainly moves the K<sub>s</sub> prediction (3-10×).
6. **The TESS sector 54 dilution correction uses a Gaussian-PSF estimate** (`scripts/34`). The TESS event does not discriminate either way.

## Side results

- **Kepler-1541 b**: blind recovery of a known white-dwarf companion. This is a pipeline check, already published.
- **Kepler-509 b**: the DR4 SB1 orbit (P = 2.44 d, K = 2.9 km/s) is ruled out by archival TRES RVs and Kepler photometry.
  The planet's validation stands (`scripts/29-30`).
- **Kepler-94 c**: combining the Keck M sin i with the Gaia DR4 inclination gives M = 9.6 M<sub>J</sub> (`scripts/31`).
  This is a small refinement of a result already in Gaia Collaboration (2026, arXiv:2612.06171).

## Reproducing

```
pip install -r requirements.txt
python scripts/fetch_raw_data.py     # Kepler/TESS light curves, ExoFOP files, Gaia neighbours (not stored in git)
python scripts/05_period_match.py    # then any script below, from the repository root
```

Scripts 00 to 04 rebuild the cross-match from scratch. Their outputs are already in `data/`, so later scripts run without them.
Gaia queries go through `scripts/tap.py`, which uses `requests` and respects HTTPS proxy settings.
The joint model (`scripts/32`) takes 20 to 40 minutes per chain; its chains are saved in `data/joint_model_*.npz`.

| Scripts | What they do |
|---|---|
| 00-04 | KIC → TIC → Gaia DR2 → DR3 → DR4 matching; pull DR4 non-single-star tables; per-host flag summary |
| 05, 09 | Gaia orbital period vs Kepler period; significance by shuffling; figure |
| 06-08, 10 | Kepler light curves, per-dip trapezoid fits, order-of-magnitude physics (white dwarf vs M dwarf) |
| 12 | Companion mass from the RVS orbit |
| 13, 34 | TESS sector 54 check of KOI-2677 (34 supersedes 13: dilution and red-noise errors) |
| 14-16 | Radial velocities from archival ExoFOP spectra, compared with the Gaia orbits |
| 17-19 | Grazing transit vs occultation geometry; which body is in front at the dips |
| 20-21 | Dip-shape fits (occultation vs transit), with Kepler-11 g and Kepler-1662 c as planet controls |
| 22 | Predicted dip depth by photometric band |
| 26-28 | Empirical check of DR4 conventions (t_periastron epoch, ω) on known Kepler eclipsing binaries and all-sky |
| 29-31 | Side results: Kepler-509, Kepler-94 c |
| 32-33 | Joint MCMC model v1 (superseded: treated RVS elements as independent) |
| 39-41 | Joint model v2: Gaia astrometric covariance, signed RVS K, archival RVs (superseded by v3) |
| 42, 45 | Joint model v3: companion radius and flux free, projected RVS amplitude; term-by-term comparison |
| 43 | K<sub>s</sub> depth from empirical dwarf colours (Pecaut & Mamajek 2013) |
| 44 | Corrected RVS-sign check on Kepler false-positive EBs |
| 46-47 | Size-test figure and plain-language explainer PDF |
| 11, 23-25, 35 | Write-ups, schematic, Instagram graphics, research-note draft |
| 36 | Kepler target pixel files: per-dip difference images and raw-pixel depths (downloads TPFs into `data/kepler_tpf/`, ~70 MB) |
| 37 | Gaia DR4 astrometric orbits as on-sky wobble vs time, with Kepler-predicted dip times |
| 38 | KOI-5833 zoom card from ExoFOP images (UKIRT, Palomar AO, Gemini speckle) |

## Data sources

- NASA Exoplanet Archive, KOI cumulative table (DOI 10.26133/NEA4)
- MAST: Kepler light curves, TESS Input Catalog v8.2, TESS QLP high-level science products
- ESA Gaia DR4, via the Gaia Archive (gea.esac.esa.int)
- ExoFOP (exofop.ipac.caltech.edu): archival spectra and high-resolution imaging

## License

Code: MIT (`LICENSE`). Text, figures and derived data: CC BY 4.0 (`LICENSE-content.md`).
