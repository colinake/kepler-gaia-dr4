# X / Twitter thread

Images are named by tweet: `tweetN.png`, or `tweetNa/b/c.png` when a tweet carries more than one (attach in letter order).
All are 1600×900. `tweet1`, `2a`, `3`, `4a`, `5a` and `6` are rendered from `cards.html` (one `#cN` div each, in that order).
`2b` and `5b` come from `scripts/36_kepler_pixels.py`, `4b` from `scripts/37_gaia_sky_wobble.py`, `4c` from `scripts/38_sky_zoom.py`.

| Tweet | Images |
|---|---|
| 1 | tweet1 (hook) |
| 2 | tweet2a (the dip), tweet2b (all nine real Kepler dips) |
| 3 | tweet3 (funnel) |
| 4 | tweet4a (weights), tweet4b (Gaia wobble vs dip times), tweet4c (KOI-5833 zoom: telescopes see one star) |
| 5 | tweet5a (ducks-behind diagram), tweet5b (Kepler pixels: light lost from the target star) |
| 6 | tweet6 (infrared prediction) |
| 7 | none |

## Thread

**1/7** Having been inspired by some of the tweets on AI in astronomy here, I dove in yesterday. Took NASA's Kepler planet candidates, cross-checked them against Europe's brand-new Gaia DR4 data - and found something super fun. Thread below.

**2/7** Kepler watched ~150,000 stars for tiny dips in brightness - the shadow of a planet passing in front. About 2,000 of its candidates have never been confirmed or ruled out. Gaia just released orbits for stars that wobble because something is tugging on them.

**3/7** So I matched ~8,000 Kepler stars against Gaia's new list. 9 of them dim and wobble on the exact same schedule (random chance would give less than 1). Most were already suspicious - but three looked like small planets on slow, year-long orbits.

**4/7** The twist - the wobble is way too big for a planet. Whatever is orbiting KOI-2677 and KOI-5833 weighs a few hundred Jupiters. That's a red dwarf (a small, cool star), not a planet. The third, KOI-5850, is still an open question - I couldn't get the data to settle it.

**5/7** Best explanation: the red dwarf ducks behind the big star every orbit and its light goes missing for ~10 hours. Kepler wasn't seeing a planet's shadow - it was seeing a red dwarf disappear. Old 2013 spectra of one of them back it up.

**6/7** Not proven yet. The real test is watching the next dip in infrared, where red dwarfs shine brighter - it should be ~3x deeper if I'm right. Next chance is Oct 9, 2027. Writing it up as a short research note now.

**7/7** Built with Claude over a weekend using free public data. Code, data and the known weak spots: github.com/colinake/kepler-gaia-dr4. Would love an astronomer to poke holes in it.

## As posted

Tweet 4 went out without the KOI-5850 sentence, and tweet 1 went out with the old "Three" headline image. This closing tweet was added after tweet 7:

**8/** One correction - the first image says three, but it's two. KOI-2677 and KOI-5833 hold up as red dwarfs. The third, KOI-5850, matches Gaia's timing too, but I couldn't get the velocity data to tell planet from star. If anyone can pull its Gaia epoch RVs, I'd love a look.
