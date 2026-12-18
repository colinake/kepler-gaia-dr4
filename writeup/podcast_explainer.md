# Two "Planets" That Are Really Stars: A Plain-Language Explainer

*Background source for a podcast about a hobby research project by Colin Ake, done with an AI assistant (Anthropic's Claude). It covers what was done, why, the ideas behind each argument, what went wrong along the way, and what is still uncertain. Written December 2026.*

---

## Notes for the hosts

- This is a hobby project by a non-professional astronomer. The research note has been submitted to the journal *Research Notes of the AAS* (RNAAS). The editor asked for revisions and the revised version is being resubmitted. It is **not yet published**. Please don't call it "published" or "confirmed".
- The claim is that two objects listed as possible planets are almost certainly not planets. Each is a pair of stars, a normal star with a small red star orbiting it. The claim is **not** that anyone made a mistake. These were reasonable planet candidates given the data that existed before December 2026.
- The story includes errors that were caught and fixed. That is part of the story, not a footnote.
- Numbers below are rounded for listening. Exact values are in the paper and the public code repository at github.com/colinake/kepler-gaia-dr4.

---

## 1. The one-paragraph version

NASA's Kepler space telescope watched about 150,000 stars for four years, looking for tiny, regular dips in brightness that happen when a planet passes in front of its star. Thousands of dips became "planet candidates". In December 2026 the European Gaia mission released its fourth data catalogue (DR4), which includes measured orbits for many stars that wobble because something is pulling on them. Colin matched the two lists. For two candidates, KOI-2677.01 and KOI-5833.01, Gaia shows the host star wobbling with exactly the same period as the Kepler dip, and the wobble is far too big for a planet. Each star has a companion about a third or a fifth the mass of the Sun: a small red star called an M dwarf. The surprising part is *which way round* the eclipse goes. The dip is not the small star passing in front of the big one. It is the small star passing *behind* the big one and briefly disappearing. Astronomers call that an **occultation**, or secondary eclipse. Several independent pieces of evidence point the same way, and for KOI-2677 a set of 21 velocity measurements from a ground-based survey called APOGEE settles it.

---

## 2. Background: how Kepler finds planets

**The transit method.** If a planet's orbit is lined up edge-on to us, once per orbit the planet passes in front of its star and blocks a little of its light. Kepler measured the brightness of each star every 30 minutes for about four years (2009 to 2013) and looked for dips that repeat on a schedule. The time between dips is the orbital period. How deep the dip is tells you how big the planet is compared with the star. A Jupiter-sized planet in front of a Sun-like star blocks about 1% of the light. An Earth blocks about 0.01%.

**Depth and size.** The blocked fraction is roughly (radius of blocker ÷ radius of star)². This simple rule comes back several times in this story.

**KOIs and candidates.** Every star with a promising dip got a "Kepler Object of Interest" (KOI) number. KOI-2677.01 means the first signal found around star number 2677. Each signal is then labelled a *candidate*, a *confirmed planet*, or a *false positive*.

**False positives.** Many things besides planets make regular dips. The most common is an **eclipsing binary**, a pair of stars that eclipse each other. Sometimes that pair is the target star itself. Sometimes it is a faint background pair whose light is blended into the same pixels. A big part of Kepler science has been sorting real planets from these impostors.

**Why long-period candidates are hard.** KOI-2677.01 repeats every 238 days and KOI-5833.01 every 440 days. In four years Kepler saw only 6 dips of the first and 3 of the second. With so few dips, and with the usual follow-up tools working best on short periods, such candidates often stay unresolved for years.

**The history of these two.** Both were reported by the citizen-science project Planet Hunters (Wang et al. 2013 and 2015), whose volunteers spotted the dips by eye. A large 2016 statistical study by Morton and colleagues estimated how likely each was to be a false positive. It gave 66% for KOI-2677.01 and 43% for KOI-5833.01, with "eclipsing binary" as the most likely false-positive explanation for both. Neither was ever validated as a planet, and both are still listed as candidates in the NASA Exoplanet Archive.

---

## 3. Background: what Gaia measures

**Gaia** is a European Space Agency spacecraft that has been measuring the positions of more than a billion stars with extraordinary precision since 2014.

**Astrometry.** Measuring exactly where a star is on the sky, over and over. If a star has an unseen companion, the two orbit their shared centre of mass, so the visible star traces a tiny ellipse on the sky. Gaia can detect that wobble. For KOI-2677 the wobble is about 0.2 milliarcseconds across, roughly the width of a coin seen from 20,000 km away.

**Data Release 4 (DR4).** Gaia's fourth major catalogue came out in December 2026. It includes fitted orbits ("two-body orbits") for a large number of stars. From the wobble's period, size and shape you can work out the companion's mass.

**RVS.** Gaia also carries a spectrometer, the Radial Velocity Spectrometer. It measures how fast a star moves toward or away from us using the Doppler shift of its light. For some stars DR4 includes a velocity orbit too. For these two stars, though, the velocity orbit was fitted using the period and shape already taken from the wobble. So it only adds the *size* of the velocity swing and, importantly, its *direction*. That direction turns out to matter a great deal (section 7).

---

## 4. Step one: the cross-match

Colin took 8,214 Kepler host stars and found each one in Gaia DR4, then compared every Kepler signal period with every Gaia orbit period for the same star.

Two long-period *planet candidates* stood out, with Gaia periods agreeing with the Kepler periods to about 0.2%:

| | KOI-2677.01 | KOI-5833.01 |
|---|---|---|
| Kepler period | 237.79 days | 440.17 days |
| Gaia orbit period | 237.3 ± 0.7 days | 441.2 ± 1.8 days |
| Kepler dip depth | 0.16% | 0.08% |
| Companion mass from Gaia | about 0.35 solar masses | about 0.22 solar masses |

A third match, KOI-5850.01 (303 days), has no Gaia velocity data and remains unresolved.

**Why the companion can't be a planet.** Jupiter is about 0.001 solar masses. A companion of 0.2 to 0.35 solar masses is hundreds of times heavier. It is a star, and at that mass it should be an **M dwarf**: a small, cool, red star about a third of the Sun's size and giving off about 1% of its light.

**Could the period match be a coincidence?** This is where the journal editor pushed back. The original paper compared the total number of matches with the number expected by chance, and the editor didn't see the point. The fair version of the question is per object: if you took a random Gaia orbit from some other star in the Kepler field, how often would its period land within 0.2% of the Kepler period? About 0.1% of the time (0.04% to 0.12%, depending on the star and the counting). So these matches are physical, not luck. The revised paper keeps only that one sentence.

---

## 5. The big puzzle: which star is being eclipsed?

Once you know there is a small red star orbiting a bigger yellow-white star, the Kepler dip has to be an eclipse in that pair. There are two ways it can happen.

**Transit (primary eclipse).** The small companion passes *in front of* the big star and blocks some of its light.

**Occultation (secondary eclipse).** The small companion passes *behind* the big star. Its own light is briefly hidden, so the total light drops by the companion's share.

The editor asked for the word to be defined precisely, because "occultation" is sometimes used loosely for any eclipse. In this work it means only the second case: **the big star in front, the small star hidden behind it.**

**Why you'd usually expect both.** In a circular orbit the companion goes in front half an orbit after it goes behind, so you would see two dips per orbit. These orbits are **eccentric** (stretched ellipses, eccentricity 0.45 and 0.36). In a stretched orbit, seen at a slight tilt, the companion can line up behind the star at one point while passing just above or below it at the opposite point. So only one kind of eclipse happens. The question is which one.

### Argument 1: the dip is far too shallow for a transit

From the depth rule in section 2: an M dwarf about 0.35 times the Sun's radius, crossing in front of a star about 1.75 times the Sun's radius, would block (0.35/1.75)² ≈ 4% of the light. Kepler saw 0.16%, about 25 times less. For KOI-5833 the mismatch is about 40 times.

In an occultation the depth is the companion's share of the total light. An M dwarf of this mass next to a star like this should contribute roughly 0.1% to 0.3% of the light in Kepler's band. That matches.

### Argument 2: the dip's shape measures the size of the eclipsed body

A dip has a sloped start and end (ingress and egress) and a flat bottom. The slope lasts as long as the smaller body takes to cross the edge of the bigger one. Gaia's orbit tells us how fast the companion moves across the sky. Combine speed with the timing and you get the size of the smaller body directly, without assuming any relation between mass and size. The answer is 0.35 and 0.27 times the Sun's radius: exactly what M dwarfs of these masses should be.

**The loophole and why it fails.** Could a small, *dark* object in front make a shallow dip? It would have to be tiny (about 0.1 Sun radius) to block only 0.16%, and its ingress would then be too short. The best "transit" solutions need things that don't fit: for KOI-2677, a big star 2.4 times the Sun's size (other measurements say about 1.75) and a 0.28 solar-mass companion that gives off no light. Normal stars of that mass shine. For KOI-5833 the transit version simply fits the light curve worse. A white dwarf, a dead star core about the size of Earth, is too small to fit either light curve.

### Argument 3: the direction of motion (radial velocity)

**The blind spot.** Gaia's wobble shows the orbit projected onto the sky. It cannot tell which side of the ellipse is nearer to us and which is farther. Two orbit orientations, mirror images in depth (in the jargon, the periastron angle differs by 180°), produce the same wobble. In one, the companion is *in front* at the time of the Kepler dip. In the other, it is *behind*. So the wobble alone cannot decide between transit and occultation.

**Radial velocity breaks the tie.** A star's speed toward or away from us, measured from the Doppler shift in its spectrum, tells you which way it moves along the line of sight. That reveals which orientation is real.

- **Gaia's own velocity data (RVS)** has the occultation direction for both stars, at moderate confidence (about 2.8 and 2.1 standard deviations). Taken alone this test is imperfect: checked on 29 known Kepler eclipsing binaries, this sign picks the right answer only about two times in three.
- **KOI-2677: APOGEE.** APOGEE is an infrared spectroscopic survey (part of the Sloan Digital Sky Survey) that happened to observe KOI-2677 21 times between 2014 and 2019. Colin found these public measurements late in the project. They trace the full velocity curve with high precision, and fitting an orbit to them *alone* (no Gaia, no Kepler) gives a period of 237.7 days, matching Kepler. Running the orbit forward, the moment when the companion is directly behind the star falls within about 0.2 days of the Kepler dips. The moment when it is directly in front falls 60 days away. A transit would require the dips at that other time. **This settles KOI-2677.**
- **KOI-5833: archival spectra.** No survey like APOGEE covered KOI-5833. But there are three old spectra from big telescopes: Keck (February 2014), TRES in Arizona (July 2014) and Keck again (May 2019). They show the star moving 3.5 ± 1.3 km/s faster away from us in February 2014 than in July 2014 and May 2019 (those two dates are at the same point in the orbit). The occultation orientation predicts about +2.6 km/s and the transit orientation −1.2 to −1.9 km/s, the opposite sign. So the spectra side with occultation. This is a sign test from a few epochs, not a full orbit, and it is the weaker of the two results.

**A technical trap: wavelength zero points.** Measuring a velocity shift of a few km/s means measuring the position of spectral lines to about one part in 100,000. Earth's atmosphere imprints its own absorption lines (**telluric lines**) on every spectrum, and they make a handy fixed ruler. But the spectrograph splits the light across several detector chips, and the archive files turned out not to share the same calibration between chips from one year to another. Mixing a telluric ruler from one chip with stellar lines from another gave wrong answers: an early KOI-5833 measurement of +5.5 km/s was a calibration artefact, and the corrected value is +3.5. The same issue biased an earlier claim about KOI-2677 (section 8).

### Argument 4: the joint model

Finally, everything was fitted together in one model: the Kepler light curves, the Gaia wobble (with its full measurement uncertainties), Gaia's velocity amplitude and the ground-based velocities. The model was run twice, once assuming occultation and once assuming transit, with the same free parameters each time, to see which fits better.

**Likelihood, explained.** For any set of model parameters you can calculate how probable the observed data would be if the model were true: the *likelihood*. Comparing the best achievable likelihood under each hypothesis tells you which explains the data better. Results are quoted as a difference in the natural log, "Δ ln L". A difference of 1 means the better model makes the data about 2.7 times more probable. A difference of 7 means about 1,000 times. Differences above about 5 to 10 are usually treated as strong.

**MCMC.** The fitting used a method called Markov chain Monte Carlo (the `emcee` code). It sends many "walkers" through parameter space to map which combinations of orbit, star sizes and brightnesses fit, giving both best values and uncertainty ranges.

**Results (latest model, "v4"):**

| Evidence used | KOI-2677 | KOI-5833 |
|---|---|---|
| Light curve + Gaia wobble only | 7 | 13 |
| + Gaia velocity amplitude | 20 | 23 |
| + ground-based velocities | about 10,000 | 29 |

Positive numbers favour occultation. The huge number for KOI-2677 comes from APOGEE: no transit orientation can fit those 21 velocities at all.

**Two independent implementations.** To guard against coding mistakes, the v4 model was built twice, independently, by two separate AI agents working from the same written specification without seeing each other's work. Their results agree to within their uncertainties, and the disagreement they did have uncovered a real error (next section).

---

## 6. Mistakes found and fixed

This project has been reviewed repeatedly, by independent AI reviewers and by the journal editor, and several things changed. The podcast should present this honestly.

1. **"Δ ln L = 40" was wrong; it is 7.** The originally submitted paper said the light curve plus the Gaia wobble alone favour occultation for KOI-2677 by 40. When the model was rebuilt twice, one version found a transit solution the earlier search had missed: an odd corner of parameter space with an oversized primary star and a dark companion. With that solution counted, the number drops to 7. The second implementation confirmed it. The revised paper and the letter to the editor state openly that this was an error and has been corrected. The conclusion holds because the APOGEE velocities, not the light curve, now carry the KOI-2677 case. The light-curve evidence alone is weak for KOI-2677.
2. **The "8 km/s velocity drop" claim was biased.** An earlier version said two 2013 spectra of KOI-2677, taken 26 days apart at two different observatories, showed the velocity dropping by 8.0 km/s. Rechecking found the measurement had mixed calibration lines from different detector chips. Done consistently it is 6.9 km/s, which agrees with the APOGEE orbit's prediction of 6.86. The claim was removed from the paper because APOGEE makes it unnecessary.
3. **The KOI-5833 velocity was first overestimated** (+5.5 instead of +3.5 km/s) for the same calibration reason. With the fix it agrees better with the occultation prediction.
4. **The companion mass for KOI-2677 changed** from 0.41 to 0.35 solar masses once APOGEE was added. This resolved an earlier worry that the dip looked too shallow for the companion.
5. **Early public posts** about the project used earlier numbers and framings that have since been refined.

---

## 7. The Morton et al. 2016 question

The editor pointed out that Morton and colleagues had already assessed these systems. Their method combines the light-curve shape, stellar properties and the star's position to estimate how likely each scenario is.

- They found an eclipsing binary to be the single most likely false-positive explanation for both. That is consistent with this work.
- For KOI-5833 they gave a very low probability that the signal comes from the target star at all (about 1 in a million). This is based on a small shift in the star's apparent position during the dips, as if the dimming were happening in a slightly different spot. Colin measured the same shift independently: about 1.3 to 1.8 arcseconds, at 2 to 3 standard deviations.
- **The counter-argument.** If the dips came from some unrelated background star, it would have to match not only the period of the target's own Gaia orbit but also the exact timing of its eclipse alignment. The chance of both is roughly 1 in 10,000 or less. So the target is still the most likely source. This is the main remaining doubt about KOI-5833, and the paper states it openly.

---

## 8. What the editor asked, and what changed

The editor of RNAAS returned five requests:

1. **"Why compare the number of matches with chance?"** Replaced with one per-object sentence that explains the purpose: these two matches are not coincidences.
2. **Use "I", not "we".** RNAAS style for a single author. Done.
3. **Cite Morton et al. 2016.** Done, with their numbers and a discussion of their KOI-5833 position result.
4. **Define "occultation".** Done: the primary passes in front of the companion.
5. **Remove the "decisive test" paragraph.** Removed. The editor noted it didn't consider what a *planet* occultation would look like. The answer, given in the reply letter: a planet passing behind its star hides only the starlight it reflects. At these distances that is less than one part per million, a thousand times too small to make these dips. So a planet occultation is ruled out on its face.

Before resubmitting, a second AI reviewer (a different model) checked the revision against the editor's email and the data, and found six more fixes. Among them: the KOI-5833 transit prediction had been taken from a fit that already included the measurement, and "the dips are occultations" was softened to "best explained as occultations". Beyond the five requests, the revision adds the APOGEE and KOI-5833 velocity evidence, corrects the 40-to-7 error, removes the biased 8 km/s claim, and cites Planet Hunters and the APOGEE data release.

---

## 9. The prediction: an infrared test

Occultations of red stars change with colour. An M dwarf is cool, so it is relatively much brighter in infrared light than the hotter main star is. If the dip is the M dwarf being hidden, the dip should be several times deeper in the near-infrared (the K-band, around 2.2 microns): about 0.7% to 2% for KOI-2677 and 0.5% to 1.4% for KOI-5833, compared with 0.16% and 0.08% in Kepler's visible light. If instead something dark were passing in front, the dip would be about the same depth at every colour.

The next well-placed KOI-2677 events are around 9 October 2027 (about 12:00 UT) and 3 June 2028. The next KOI-5833 event is around 14 May 2028. A team with an infrared camera on a mid-sized telescope could test the prediction directly.

---

## 10. How confident are we?

- **That both companions are stars, not planets:** very high. Gaia's masses are hundreds of times too large for planets, and the period matches are not coincidences.
- **That KOI-2677.01's dip is an occultation:** very high. APOGEE's independent orbit puts the companion behind the star at the dips and in front 60 days later.
- **That KOI-5833.01's dip is an occultation:** high, but less secure. It rests on the dip's size and shape, Gaia's velocity direction, and a velocity change from a few old spectra. There is also an unresolved position shift during the dips.
- **KOI-5850.01:** unresolved; not enough data.

Remaining caveats, in plain terms:

- The comparison uses the best-fitting likelihoods, not the more rigorous Bayesian "evidence".
- The noise in the light curves is assumed to be random; checks show no sign of correlated noise.
- The predicted infrared depths depend on assumptions about stellar colours and could be off by about 30%.

---

## 11. Why it matters

- **Catalogue hygiene.** Long-period planet candidates are rare and valuable, and later studies drew on them. KOI-2677.01, for example, was included in a study of super-eccentric giant planets and KOI-5833.01 in a list of possible habitable-zone giants. Moving them to "astrophysical false positive" keeps later statistics clean.
- **A new tool.** Gaia DR4 orbits give a direct, independent test of long-period candidates that were hard to check any other way. The same cross-match can be applied to every Kepler and TESS candidate.
- **A rarer kind of impostor.** Most eclipsing-binary false positives show the companion passing in front. Here, an eccentric orbit hides one eclipse completely and leaves only the shallow secondary, which looks just like a planet.
- **Citizen science, again.** The dips were found by Planet Hunters volunteers. Fourteen years later a hobbyist with public data and an AI assistant worked out what they are.

---

## 12. How the work was done

- All data are public: Kepler light curves (NASA MAST archive), Gaia DR4 (ESA), APOGEE DR17 (SDSS), archival spectra (Keck Observatory Archive and the ExoFOP follow-up site), and the NASA Exoplanet Archive.
- The analysis code was written with an AI assistant (Claude). Colin directed the work, made the decisions, and is responsible for the content. Independent AI reviewers were used several times to check the reasoning, and the most important model was built twice independently.
- Everything, including the scripts, the data products and a running log with every claim later withdrawn, is public at github.com/colinake/kepler-gaia-dr4 and archived on Zenodo (doi:10.5281/zenodo.25366021).

---

## Glossary

- **APOGEE**: An infrared spectroscopic survey (Sloan Digital Sky Survey) that measured precise velocities for hundreds of thousands of stars.
- **Astrometry**: Precise measurement of star positions; reveals wobbles caused by unseen companions.
- **Conjunction**: A moment when the two bodies line up along our line of sight, one in front of the other.
- **Eccentricity**: How stretched an orbit is. 0 is a circle; 0.45 is a noticeably stretched ellipse.
- **Eclipsing binary**: Two stars that orbit each other and take turns eclipsing.
- **False positive**: A signal that looked like a planet but has a different cause.
- **KOI**: Kepler Object of Interest, a star with a candidate signal.
- **Likelihood (Δ ln L)**: How well a model explains the data; the log difference between two models measures which fits better.
- **M dwarf**: A small, cool, red star, the most common kind in the galaxy.
- **MCMC**: Markov chain Monte Carlo, a method for exploring which model parameters fit the data and how uncertain they are.
- **Occultation (secondary eclipse)**: Here, the larger primary star passes in front of the smaller companion and hides it.
- **Period**: Time for one full orbit.
- **Radial velocity**: A star's speed toward or away from us, from the Doppler shift of its light.
- **RVS**: Gaia's Radial Velocity Spectrometer.
- **Solar mass / solar radius**: The Sun's mass and size, used as units.
- **Telluric lines**: Absorption features from Earth's atmosphere, used as a calibration reference in spectra.
- **Transit (primary eclipse)**: The smaller body passes in front of the larger star and blocks some of its light.
