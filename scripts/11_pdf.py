"""Build writeup/three_kois.pdf: a plain-language report on KOI-2677, KOI-5833, KOI-5850."""
import os
from reportlab.lib.pagesizes import letter
from reportlab.lib.styles import getSampleStyleSheet, ParagraphStyle
from reportlab.lib.units import inch
from reportlab.lib import colors
from reportlab.platypus import SimpleDocTemplate, Paragraph, Spacer, Image, Table, TableStyle, PageBreak, CondPageBreak

ss = getSampleStyleSheet()
H1 = ParagraphStyle('h1', parent=ss['Title'], fontSize=18, spaceAfter=6)
H2 = ParagraphStyle('h2', parent=ss['Heading2'], spaceBefore=10, spaceAfter=4)
B = ParagraphStyle('b', parent=ss['BodyText'], fontSize=10.5, leading=14.5, spaceAfter=6)
S = ParagraphStyle('s', parent=B, fontSize=8.5, leading=11, textColor=colors.HexColor('#444444'))
cell = ParagraphStyle('c', parent=B, fontSize=8.5, leading=10.5, spaceAfter=0)
P = lambda t, st=B: Paragraph(t, st)
def bullets(items): return [P('&bull; ' + i) for i in items]

def table(rows, widths):
    t = Table([[P(c, cell) for c in r] for r in rows], colWidths=widths)
    t.setStyle(TableStyle([('GRID', (0, 0), (-1, -1), .4, colors.grey), ('BACKGROUND', (0, 0), (-1, 0), colors.HexColor('#e8eef5')),
                           ('VALIGN', (0, 0), (-1, -1), 'TOP')]))
    return t

story = [P('Three Kepler "planet candidates" that Gaia says are orbiting stars', H1),
         P('A hobby project using public NASA Kepler and ESA Gaia DR4 data. 12 December 2026, updated after the archival-spectra, dip-shape and color checks. Code and data: github.com/colinake/kepler-gaia-dr4', S),
         P('The short version', H2),
         P('Kepler watched about 150,000 stars from 2009 to 2013 and flagged thousands of tiny, repeating dips in brightness as possible planets ("Kepler Objects of Interest", or KOIs). '
           'In December 2026 the Gaia mission released DR4, which measures how stars wobble on the sky. If a star wobbles with exactly the same period as its Kepler dip, '
           'the thing going around it is heavy enough to drag the whole star around, which usually means another star, not a planet.'),
         P('We matched every Kepler KOI host star against Gaia DR4. Among the KOIs still listed as planet candidates or confirmed planets, 10 have a Gaia wobble period equal to the Kepler period. '
           'You would expect about 0.4 such matches by chance (p &lt; 0.00005). One of the 10 was Kepler-1541 b, a "confirmed planet" that the Gaia team has already demoted. Finding it again '
           'with no prior knowledge is a good sign the method works. Five others are obvious eclipsing binaries. <b>Three are long-period, high-quality candidates with no published '
           'identification as binaries that we could find: KOI-2677.01, KOI-5833.01 and KOI-5850.01.</b>'),
         P('<b>Our conclusion:</b> all three are most likely not planets. For two of them, Gaia\'s spectrograph independently measured the star swinging back and forth on the same period, '
           'which implies companions of about 0.35 and 0.17 solar masses. For KOI-2677, two older spectra from 2013 (McDonald Observatory and Keck) also show the star\'s speed '
           'dropping by about 8 km/s in 26 days, in line with Gaia\'s orbit. <b>What we think is happening:</b> each bright star has a small red dwarf companion on a stretched, nearly edge-on orbit. '
           'The Kepler dip is the red dwarf\'s own faint light disappearing as it passes <i>behind</i> the bright star. Half an orbit later it passes the near side '
           'farther out and misses the star entirely, so there is never a second dip. That is why these systems looked so much like planets. '
           '<b>Confidence that each is not a planet: KOI-2677 high, KOI-5833 high, KOI-5850 moderate.</b> KOI-5850 has the weakest case: no velocity orbit from Gaia, and its one archival '
           'spectrum disagrees mildly with Gaia\'s orbit.'),
         Image('fig_schematic.png', width=4.4 * inch, height=3.4 * inch),
         P('Figure 1. Our explanation for KOI-2677 and KOI-5833, as seen from Earth. The red dwarf\'s orbit is stretched, so it is closer to the bright star on the far side and farther away on the '
           'near side. Close in, it ducks behind the star. Far out, it sails past without crossing.', S),
         CondPageBreak(3.5 * inch),
         Image('fig_period_match.png', width=3.5 * inch, height=3.03 * inch),
         P('Figure 2. Each dot is one Kepler KOI whose host star has a Gaia DR4 orbit. The diagonal line is "same period". Gray = already known false positives, which pile up on the line as '
           'expected. The circled orange and blue points sit on the line but are still listed as planets or planet candidates.', S),
         CondPageBreak(3 * inch),
         P('The three objects', H2),
         table([['', 'KOI-2677.01', 'KOI-5833.01', 'KOI-5850.01'],
                ['Kepler ID (KIC)', '9958387', '10850327', '10991389'],
                ['Gaia DR4 source', '2128520920714120192', '2131133948754549376', '2086549886125285504'],
                ['Brightness (Gaia G)', '13.4', '13.0', '14.9'],
                ['Kepler dip period', '237.79 d', '440.17 d', '303.23 d'],
                ['Gaia wobble period', '237.3 &plusmn; 0.7 d', '441.2 &plusmn; 1.8 d', '304.8 &plusmn; 1.7 d'],
                ['Dip depth / length', '~1,600 ppm / 10 h', '~775 ppm / 12 h', '~1,300 ppm / 1.8 h'],
                ['Number of Kepler dips', '6', '3', '4'],
                ['Orbit shape (eccentricity)', '0.55 &plusmn; 0.12', '0.38 &plusmn; 0.06', '0.46 &plusmn; 0.12'],
                ['Orbit tilt (90&deg; = edge-on)', '90 &plusmn; 3&deg;', '90 &plusmn; 2&deg;', '87 &plusmn; 3&deg;'],
                ['Companion mass (Gaia, Suns)', '0.35 to 2.3', '0.20 to 1.8', '0.42 to 1.3'],
                ['Gaia velocity swing', '9.5 &plusmn; 3.4 km/s', '4.8 &plusmn; 2.3 km/s', 'not measured'],
                ['Size if it were a planet', '9.9 Earth radii', '6.0 Earth radii', '3.7 Earth radii'],
                ['Speed from old spectra', '13.2 then 4.3 km/s (2013, 26 days apart)', '13.2 and 13.2 km/s (2014, 2019)', '-41.1 km/s (2014, one only)'],
                ['Kepler vetting score', '0.999 (very planet-like)', '0.94', 'none (dropped from final Kepler catalog)'],
                ['Not a planet? (our confidence)', 'High', 'High', 'Moderate'],
                ['Official status today', 'Candidate', 'Candidate', 'Candidate']],
               [1.7 * inch, 1.6 * inch, 1.6 * inch, 1.6 * inch]),
         P('ppm = parts per million; 1,000 ppm is a 0.1% dip. A Jupiter crossing the Sun makes about 10,000 ppm. A Jupiter-mass planet would weigh about 0.001 Suns, hundreds of times '
           'less than these companions.', S),
         P('What we checked, and what each check says', H2),
         *bullets([
             '<b>Is the period match a coincidence?</b> No. We shuffled the Gaia periods 20,000 times; random pairing gives about 0.4 matches, we see 10. (High confidence.)',
             '<b>Does Gaia\'s orbit predict the dip at the right time, not just the right period?</b> Yes. Using Gaia\'s orbit, we predicted when the companion should pass in front of the star. '
             'Kepler\'s dips fall within 1.4, 8.6 and 11.3 days of the prediction, all inside the Gaia uncertainty (0.2 to 0.7 sigma). The chance of all three lining up this well by luck is '
             'roughly 1 in 3,000. (High confidence. This needed an assumption about how Gaia DR4 sets its clock; we later confirmed it on about 180 known eclipsing binaries, where Gaia\'s orbits predict Kepler\'s eclipse times correctly.)',
             '<b>Is the orbit seen edge-on?</b> Yes, all three tilts are within a few degrees of 90&deg;, which is what you need for anything to pass in front of the star. (High confidence.)',
             '<b>Could the companion be a white dwarf (a small, dead star)?</b> Probably not. At these distances a white dwarf in front of the star would act as a lens and make the star '
             '<i>brighter</i> by about 300 to 2,800 ppm, and it is too small to block much light. We see dimming. (High confidence.)',
             '<b>How long do the dips last?</b> KOI-5850\'s 1.8-hour dip is far too short for a full crossing, so something only clips the edge of the star. KOI-2677 (10 h) and KOI-5833 (12 h) are '
             '<i>too long</i> for a red dwarf clipping the front of the star (4 to 8 h expected). That mismatch is what led to the explanation in the next section.',
             '<b>Is there a second dip half an orbit later?</b> None found, down to about 45 ppm for KOI-2677. In the explanation below, none is expected.',
             '<b>Do the dips change over time?</b> Our first quick look suggested they were getting deeper. A proper fit showed that was mostly an artifact of our method. KOI-5833 is steady; KOI-2677 '
             'varies slightly (about a 1-in-16 chance of being noise). We are not claiming any change.',
         ]),
         Image('fig_three.png', width=4.7 * inch, height=4.7 * inch),
         P('Figure 3. Left: all Kepler dips for each object, stacked on top of each other. Right: depth of each individual dip. KOI-5850 is faint and its dip is short, so its depths are rough.', S),
         P('Old spectra and sharp images (ExoFOP archive)', H2),
         P('Astronomers took spectra and high-resolution images of these stars in 2013 to 2020 while following up Kepler candidates. They are public on ExoFOP. We measured the star\'s '
           'speed toward or away from us in each spectrum, using lines from oxygen in Earth\'s atmosphere as a ruler to correct each telescope\'s calibration.'),
         *bullets([
             '<b>KOI-2677: a pre-Gaia confirmation.</b> Its speed dropped from 13.2 to 4.3 km/s between 25 July and 20 August 2013. A planet would change it by about 0.03 km/s. Gaia\'s orbits, '
             'measured years later, predict a drop over those same dates of 4 to 7 km/s, in the same direction. Only about 1 in 7 random 26-day windows on this orbit would show a change '
             'this big. (High confidence.)',
             '<b>KOI-5833: no test.</b> Its two spectra (2014 and 2019) happen to be almost exactly four orbits apart, so the star was at the same point in its orbit both times. '
             'Both read 13.2 km/s, as Gaia predicts, but a planet would give the same answer.',
             '<b>KOI-5850: a mild problem.</b> Its single spectrum (2014) reads -41.1 km/s, close to Gaia\'s average of -42.1. Gaia\'s wobble orbit says the star should have been about 8 km/s '
             'away from its average on that date. That is a 2.5 to 3 sigma disagreement. It could be noise, or a sign that Gaia\'s orbit for this faint star is less reliable. One new spectrum would settle it.',
             '<b>Sharp images:</b> adaptive-optics images (all three) and Gemini speckle images (KOI-5833) show a single star within 1.5 arcseconds. Combined with Kepler\'s own image-shift test, '
             'which found no significant shift for any of them, the dips appear to come from the target stars rather than a neighbor.',
             '<b>Kepler\'s own planet fits were strained:</b> to fit KOI-2677 and KOI-5833 as planets, the Kepler pipeline needed the object to barely touch the edge of the star (impact parameter 0.95). For KOI-5850, the planet fit only worked by assuming a star about 300 times denser than a Sun-like star can be, a sign that the simple planet model is wrong. KOI-5850 was also not detected again by the final Kepler pipeline in 2017.',
         ]),
         Image('fig_rv_2677.png', width=5.0 * inch, height=2.71 * inch),
         P('Figure 4. KOI-2677. Curves: the star\'s speed predicted by Gaia\'s two orbit solutions (shaded: 68% range). Dots: our measurements from the 2013 spectra (about 1 km/s uncertainty). '
           'The drop between the two dates matches the prediction. The second point sits lower than the curves; the shading leaves out the 3.3 km/s uncertainty in Gaia\'s average '
           'speed for the system, so this is about a 1.5 sigma difference.', S),
         P('What is causing the dips?', H2),
         P('For KOI-2677 and KOI-5833 our best explanation is an <b>occultation</b>: the dip is the red dwarf companion\'s light being blocked as it passes behind the bright star. '
           'The red dwarf supplies roughly 0.1% of the system\'s light, so hiding it dims the system by about 0.1%, which is what makes it look like a planet. On the other side of the '
           'stretched orbit the red dwarf passes farther out and misses the star, so Kepler never saw it cross in front. Every check we could run points the same way:'),
         table([['Test', 'KOI-2677', 'KOI-5833', 'What it says'],
                ['Which star is in front at the time of the dips (from Gaia\'s velocity orbit: the front star\'s speed is rising)', 'Bright star in front (dips within ~15 d; the other way round is 76 d off)',
                 'Bright star in front (within ~10 d; the other way round is 118 d off)', 'Supports'],
                ['Red dwarf\'s share of the light vs dip depth (rough estimate)', '570 to 3,300 ppm vs 1,600 observed', '370 to 1,500 ppm vs 775 observed', 'Supports'],
                ['Dip length', 'Fits; red dwarf in front would give 4 to 8 h, not 10', 'Fits; in front would give 4 to 8 h, not 12', 'Supports'],
                ['Red dwarf misses the star half an orbit later', 'Yes in every case tried', 'Yes in every case tried', 'Consistent'],
                ['Dip shape (flat vs curved bottom)', 'U-shaped; slightly prefers "hidden behind"', 'U-shaped; can\'t tell', 'Consistent, not decisive'],
                ['Speed across the sky implied by the dip vs Gaia\'s orbit', 'Needs 43 to 70 km/s; Gaia: 49 to 62', 'Needs 25 to 43 km/s; Gaia: 37 to 47', 'Supports'],
                ['Dip depth in TESS\'s redder light (one dip, 2022)', 'Should be 1,900 to 2,600 ppm; TESS measured about 2,600 &plusmn; 900 once light from neighbor stars is removed', 'No TESS dip in a window', 'Neutral: too noisy to decide either way']],
               [2.0 * inch, 1.7 * inch, 1.7 * inch, 1.1 * inch]),
         P('Confidence in the occultation explanation: moderate-to-high. An earlier draft listed the one TESS dip as a mild strike against, because it came out shallower than predicted. A closer look undid that: TESS\'s big pixels also catch light from several fainter neighbor stars, which waters the dip down by roughly 30 to 45%, and the measurement is noisier than first estimated. Corrected, TESS matches the prediction, but it is too noisy to count as support either. An infrared measurement is still the real test. Each test leans on Gaia\'s orbits and on rough star sizes. To check the dip-shape test, we ran it on two '
           'confirmed planets: it correctly preferred a planet for the clearer one and could not decide for the fainter one, so it is a weak test at this signal level. '
           'KOI-5850 remains unresolved: without a Gaia velocity orbit we cannot tell which star is in front, and a planet with a faulty Gaia orbit is not ruled out.', S),
         Image('fig_shape_koi2677.png', width=4.0 * inch, height=3.43 * inch),
         P('Figure 5. KOI-2677, all six Kepler dips stacked. The two models (red dwarf hidden behind the star; something passing in front) are almost indistinguishable, '
           'so the dip shape alone cannot decide between them. The other tests in the table above can. The fitted "hidden behind" curve shown uses free parameters; '
           'with realistic red-dwarf values it fits equally well.', S),
         P('Has anyone already found this?', H2),
         P('Not that we could find. The NASA Exoplanet Archive still lists all three as planet candidates. None is in the recent Gaia DR4 papers we read (including the Gaia self-lensing binary '
           'paper, arXiv 2612.16695, and the Gaia team\'s companion paper, arXiv 2612.06171, which compared Gaia\'s orbits with confirmed planets only), arXiv searches by name, or the Skydex open findings list. KOI-5833 appears in exoplanet.eu as a candidate from Planet Hunters. ExoFOP lists no known stellar companions '
           'for any of the three; we could not read its observers\' notes (five for KOI-2677, two for KOI-5833). Places we could not reach from our setup: SIMBAD\'s bibliography, the Villanova Kepler '
           'eclipsing-binary catalog, and the Morton et al. 2016 false-positive probabilities. Any of these could already flag them. <b>So "new" here means "not found in the sources we could reach."</b>'),
         ]
if os.path.exists('writeup/other_obs.txt'):
    story += [P('Other data: Gaia spectroscopy and other telescopes', H2)] + [P(l) for l in open('writeup/other_obs.txt').read().strip().split('\n\n')]
story += [P('What would settle it', H2),
          *bullets(['<b>Watch a dip in infrared light.</b> If the red dwarf is being hidden, the dip should be roughly 2 to 7 times deeper in the near-infrared (K band, about 0.3 to 1.1%) than '
                    'in Kepler\'s light (0.16%), because red dwarfs are relatively bright in the infrared. If something passes in front, the depth stays about the same. A 1.5 to 4 m telescope '
                    'with an infrared camera could settle it. The dips last about 10 hours, longer than a night at one site, so the cleanest plan is two observatories: one catching the start and one the end. '
                    'Next chances for KOI-2677: 9 October 2027 (middle of the dip about 12:00 UT, &plusmn;1 h; start visible from Hawaii, end from India) and 3 June 2028 (about 06:50 UT; start from the Canary Islands, '
                    'end from Hawaii, the best-placed one). KOI-5833: 14 May 2028 (about 11:50 UT; end visible from East Asia).',
                    '<b>More speed measurements.</b> Six to eight spectra per star over one orbit, from a 1.5 m-class telescope, would pin down which star is in front at the time of each dip '
                    'and give KOI-5850 its first velocity orbit (Gaia predicts swings of about 14 km/s).',
                    'A check of the Morton et al. 2016 false-positive probabilities and the Villanova eclipsing-binary catalog, which we could not reach.',
                    'A joint fit of the Kepler light curves and both Gaia orbits, which would give the red dwarfs\' masses, sizes and brightness directly.']),
          P('Caveats', H2),
          P('This was done by one hobbyist with an AI assistant over a couple of days, using public data. It has not been reviewed by a professional astronomer. Our first look made two claims '
            '(a second eclipse and dips getting deeper) that did not hold up under closer checks and have been withdrawn. The color predictions use simple blackbody stars, which is rough for red dwarfs, and catalogs disagree on KOI-2677\'s temperature (5,200 vs 6,100 K). An earlier version of this report said the red dwarf '
            'clips the front of the star; the dip lengths ruled that out for KOI-2677 and KOI-5833. Every number here can be reproduced from the code on GitHub.', S)]

SimpleDocTemplate('writeup/three_kois.pdf', pagesize=letter, leftMargin=.8 * inch, rightMargin=.8 * inch, topMargin=.7 * inch, bottomMargin=.7 * inch,
                  title='Three Kepler planet candidates that Gaia says are orbiting stars').build(story)
print('written')
