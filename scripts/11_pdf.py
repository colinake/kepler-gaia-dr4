"""Build writeup/three_kois.pdf: a plain-language report on KOI-2677, KOI-5833, KOI-5850."""
import os
from reportlab.lib.pagesizes import letter
from reportlab.lib.styles import getSampleStyleSheet, ParagraphStyle
from reportlab.lib.units import inch
from reportlab.lib import colors
from reportlab.platypus import SimpleDocTemplate, Paragraph, Spacer, Image, Table, TableStyle, PageBreak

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
         P('A hobby project using public NASA Kepler and ESA Gaia DR4 data. 12 December 2026. Code and data: github.com/colinake/kepler-gaia-dr4', S),
         P('The short version', H2),
         P('Kepler watched about 150,000 stars from 2009 to 2013 and flagged thousands of tiny, repeating dips in brightness as possible planets ("Kepler Objects of Interest", or KOIs). '
           'In December 2026 the Gaia mission released DR4, which measures how stars wobble on the sky. If a star wobbles with exactly the same period as its Kepler dip, '
           'the thing going around it is heavy enough to drag the whole star around, which usually means another star, not a planet.'),
         P('We matched every Kepler KOI host star against Gaia DR4. Among the KOIs still listed as planet candidates or confirmed planets, 10 have a Gaia wobble period equal to the Kepler period. '
           'You would expect about 0.4 such matches by chance (p &lt; 0.00005). One of the 10 was Kepler-1541 b, a "confirmed planet" that the Gaia team has already demoted. Finding it again '
           'with no prior knowledge is a good sign the method works. Five others are obvious eclipsing binaries. <b>Three are long-period, high-quality candidates with no published '
           'identification as binaries that we could find: KOI-2677.01, KOI-5833.01 and KOI-5850.01.</b>'),
         P('<b>Our conclusion:</b> all three are most likely not planets. For two of them, Gaia\'s spectrograph independently measured the star swinging back and forth on the same period, '
           'which implies companions of about 0.35 and 0.17 solar masses. Each is probably a small red dwarf on a tilted, stretched orbit that clips the edge of its host star once per orbit. '
           'Confidence: high that KOI-2677 and KOI-5833 are not planets, moderate-to-high for KOI-5850, moderate on the exact geometry.'),
         Image('fig_period_match.png', width=4.2 * inch, height=3.63 * inch),
         P('Figure 1. Each dot is one Kepler KOI whose host star has a Gaia DR4 orbit. The diagonal line is "same period". Gray = already known false positives, which pile up on the line as '
           'expected. The circled orange and blue points sit on the line but are still listed as planets or planet candidates.', S),
         PageBreak(),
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
                ['Kepler vetting score', '0.999 (very planet-like)', '0.94', 'none'],
                ['Official status today', 'Candidate', 'Candidate', 'Candidate']],
               [1.7 * inch, 1.6 * inch, 1.6 * inch, 1.6 * inch]),
         P('ppm = parts per million; 1,000 ppm is a 0.1% dip. A Jupiter crossing the Sun makes about 10,000 ppm. A Jupiter-mass planet would weigh about 0.001 Suns, hundreds of times '
           'less than these companions.', S),
         P('What we checked, and what each check says', H2),
         *bullets([
             '<b>Is the period match a coincidence?</b> No. We shuffled the Gaia periods 20,000 times; random pairing gives about 0.4 matches, we see 10. (High confidence.)',
             '<b>Does Gaia\'s orbit predict the dip at the right time, not just the right period?</b> Yes. Using Gaia\'s orbit, we predicted when the companion should pass in front of the star. '
             'Kepler\'s dips fall within 1.4, 8.6 and 11.3 days of the prediction, all inside the Gaia uncertainty (0.2 to 0.7 sigma). The chance of all three lining up this well by luck is '
             'roughly 1 in 3,000. (Moderate-to-high confidence; we had to assume how Gaia DR4 defines its time zero point.)',
             '<b>Is the orbit seen edge-on?</b> Yes, all three tilts are within a few degrees of 90&deg;, which is what you need for anything to pass in front of the star. (High confidence.)',
             '<b>Could the companion be a white dwarf (a small, dead star)?</b> Probably not. At these distances a white dwarf in front of the star would act as a lens and make the star '
             '<i>brighter</i> by about 300 to 2,800 ppm, and it is too small to block much light. We see dimming. (High confidence.)',
             '<b>Is the dip shaped like a planet transit?</b> Partly. The dips are shorter than a full crossing would take at these orbit sizes (we expect 10 to 25 hours; KOI-5850 lasts only 1.8 hours). '
             'Short, V-ish dips are what you get when a body only clips the edge of the star. (Moderate confidence.)',
             '<b>Is there a second, smaller dip half an orbit later?</b> None found, down to about 45 ppm for KOI-2677. A faint red dwarf behind a much brighter star would be hard to see, so this does not rule it out. '
             '(Moderate confidence it is consistent.)',
             '<b>Do the dips change over time?</b> Our first quick look suggested they were getting deeper. A proper fit showed that was mostly an artifact of our method. KOI-5833 is steady; KOI-2677 '
             'varies slightly (about a 1-in-16 chance of being noise). We are not claiming any change.',
         ]),
         Image('fig_three.png', width=5.6 * inch, height=5.6 * inch),
         P('Figure 2. Left: all Kepler dips for each object, stacked on top of each other. Right: depth of each individual dip. KOI-5850 is faint and its dip is short, so its depths are rough.', S),
         P('Has anyone already found this?', H2),
         P('Not that we could find. The NASA Exoplanet Archive still lists all three as planet candidates. None is in the recent Gaia DR4 papers we read (including the Gaia self-lensing binary '
           'paper, arXiv 2612.16695), arXiv searches by name, or the Skydex open findings list. KOI-5833 appears in exoplanet.eu as a candidate from Planet Hunters. ExoFOP (the follow-up '
           'observing database) holds imaging and spectra for all three that we could not open from our setup. Places we did not check: SIMBAD\'s bibliography, the Villanova Kepler '
           'eclipsing-binary catalog, and the Morton et al. 2016 false-positive probabilities. Any of these could already flag them. <b>So "new" here means "not found in the sources we could reach."</b>'),
         ]
if os.path.exists('writeup/other_obs.txt'):
    story += [P('Other data: Gaia spectroscopy and other telescopes', H2)] + [P(l) for l in open('writeup/other_obs.txt').read().strip().split('\n\n')]
story += [P('What would settle it', H2),
          *bullets(['A few radial-velocity measurements from a ground telescope spectrograph would confirm Gaia\'s velocity orbits. They would matter most for KOI-5850, which has none.',
                    'The ExoFOP spectra that already exist for all three stars may already show this.',
                    'A careful joint fit of Kepler light curves and Gaia orbits, which could pin down the companion\'s size and mass.']),
          P('Caveats', H2),
          P('This was done by one hobbyist with an AI assistant over a couple of days, using public data. It has not been reviewed by a professional astronomer. Our first look made two claims '
            '(a second eclipse and dips getting deeper) that did not hold up under closer checks and have been withdrawn. Every number here can be reproduced from the code on GitHub.', S)]

SimpleDocTemplate('writeup/three_kois.pdf', pagesize=letter, leftMargin=.8 * inch, rightMargin=.8 * inch, topMargin=.7 * inch, bottomMargin=.7 * inch,
                  title='Three Kepler planet candidates that Gaia says are orbiting stars').build(story)
print('written')
