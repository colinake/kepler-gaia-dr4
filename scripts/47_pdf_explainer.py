"""Build writeup/explainer.pdf: a plain-language explainer for a technical (non-astronomer) reader. Current as of joint model v3.
Figures: fig_period_match.png (script 09), x/tweet4b.png (script 37), fig_schematic.png (script 23), fig_size_test.png (script 46)."""
from reportlab.lib.pagesizes import letter
from reportlab.lib.styles import getSampleStyleSheet, ParagraphStyle
from reportlab.lib.units import inch
from reportlab.lib import colors
from reportlab.platypus import SimpleDocTemplate, Paragraph, Spacer, Image, Table, TableStyle, KeepTogether

ss = getSampleStyleSheet()
INK, INK2, ACC = colors.HexColor('#1f1f1f'), colors.HexColor('#555555'), colors.HexColor('#257de0')
H1 = ParagraphStyle('h1', parent=ss['Title'], fontSize=21, leading=25, alignment=0, textColor=INK, spaceAfter=4)
SUB = ParagraphStyle('sub', parent=ss['BodyText'], fontSize=11.5, leading=15, textColor=INK2, spaceAfter=2)
H2 = ParagraphStyle('h2', parent=ss['Heading2'], fontSize=14, leading=18, textColor=INK, spaceBefore=12, spaceAfter=4, keepWithNext=1)
B = ParagraphStyle('b', parent=ss['BodyText'], fontSize=10.5, leading=15, textColor=INK, spaceAfter=7)
CAP = ParagraphStyle('cap', parent=B, fontSize=8.8, leading=12, textColor=INK2, spaceAfter=10)
BOX = ParagraphStyle('box', parent=B, fontSize=10.5, leading=15, spaceAfter=4)
CELL = ParagraphStyle('cell', parent=B, fontSize=9.3, leading=12.5, spaceAfter=0)
P = lambda t, st=B: Paragraph(t, st)
W = 6.5 * inch

def fig(path, w_in, h_in, caption):
    return KeepTogether([Image(path, width=w_in * inch, height=h_in * inch), P(caption, CAP)])

def callout(paras):
    t = Table([[[P(x, BOX) for x in paras]]], colWidths=[W])
    t.setStyle(TableStyle([('BACKGROUND', (0, 0), (-1, -1), colors.HexColor('#eef4fc')), ('LINEBEFORE', (0, 0), (0, -1), 3, ACC),
                           ('LEFTPADDING', (0, 0), (-1, -1), 12), ('RIGHTPADDING', (0, 0), (-1, -1), 12),
                           ('TOPPADDING', (0, 0), (-1, -1), 8), ('BOTTOMPADDING', (0, 0), (-1, -1), 6)]))
    return t

def side_by_side(para, path, w_in, h_in, caption):
    t = Table([[para, [Image(path, width=w_in * inch, height=h_in * inch), P(caption, CAP)]]], colWidths=[W - (w_in + 0.25) * inch, (w_in + 0.25) * inch])
    t.setStyle(TableStyle([('VALIGN', (0, 0), (-1, -1), 'TOP'), ('LEFTPADDING', (0, 0), (-1, -1), 0), ('RIGHTPADDING', (0, 0), (0, 0), 12)]))
    return t

def table(rows, widths):
    t = Table([[P(c, CELL) for c in r] for r in rows], colWidths=widths)
    t.setStyle(TableStyle([('LINEBELOW', (0, 0), (-1, 0), 0.8, INK2), ('LINEBELOW', (0, 1), (-1, -1), 0.3, colors.HexColor('#d0d0d0')),
                           ('VALIGN', (0, 0), (-1, -1), 'TOP'), ('TOPPADDING', (0, 0), (-1, -1), 4), ('BOTTOMPADDING', (0, 0), (-1, -1), 4)]))
    return KeepTogether([t])

story = [
    P('Two Kepler "planets" that are probably red dwarfs', H1),
    P('How I cross-checked NASA\'s Kepler data against ESA\'s new Gaia release, what turned up, and how sure I am.', SUB),
    P('Colin Ake &middot; December 2026 &middot; hobby project, not peer reviewed &middot; code and data: github.com/colinake/kepler-gaia-dr4', CAP),

    callout(['<b>The short version.</b> Kepler flagged thousands of stars that dim slightly on a regular schedule, the signature of a planet '
             'passing in front. ESA\'s Gaia mission just released measurements of how stars wobble on the sky. I matched the two datasets and found '
             'stars whose Kepler dip and Gaia wobble repeat on the same schedule, far more often than chance allows.',
             'For two of them, KOI-2677.01 and KOI-5833.01, the wobble is far too big for a planet: the companions weigh about 430 and 235 times '
             'as much as Jupiter, which makes them small stars (red dwarfs). The dips Kepler saw are most likely those red dwarfs ducking '
             '<i>behind</i> their bright partner stars, so their own faint light briefly disappears.',
             'Confidence: high for KOI-2677, moderate to high for KOI-5833. A specific infrared observation on 9 October 2027 could settle it.']),

    P('Two telescopes, two kinds of measurement', H2),
    P('<b>Kepler</b> (NASA, 2009 to 2013) stared at about 150,000 stars and measured their brightness every 30 minutes. A planet crossing in front '
      'of its star blocks a sliver of light, so the star dims by a fraction of a percent for a few hours, then repeats every orbit. Kepler\'s '
      'pipeline flagged thousands of these as "Kepler Objects of Interest" (KOIs). Many were later confirmed as planets; about 2,000 are still '
      'listed as candidates, never confirmed or ruled out. The long-period ones are the hardest to settle: a planet on a 1-year orbit only '
      'crossed its star three or four times during the mission.'),
    P('<b>Gaia</b> (ESA, launched 2013) measures the positions of about two billion stars with absurd precision. Its fourth data release (DR4), '
      'out in December 2026, includes orbits for stars that wobble because something unseen is tugging on them. The wobbles here are '
      'about 400 to 550 micro-arcseconds end to end, roughly the angle a one-meter object on the Moon would cover as seen from Earth.'),
    P('The key physics is simple: a star wobbles in proportion to the mass of whatever orbits it. A planet makes its star wobble a tiny amount. '
      'Another star makes it wobble a lot.'),

    P('The search: a database join with a sanity check', H2),
    P('The cross-match itself is ordinary data plumbing. Kepler stars have Kepler catalogue IDs; Gaia uses its own. I linked them through '
      'an intermediate catalogue (the TESS Input Catalog) and Gaia\'s own cross-match tables, matching 8,002 of 8,214 Kepler host stars. '
      'Then I looked for any Kepler candidate whose Gaia orbit has the same period as its dip, within 2%.'),
    P('Ten KOI-orbit pairs matched. To check that isn\'t a coincidence, I ran a permutation test: shuffle which Gaia period goes with which '
      'Kepler star 20,000 times and count matches. Chance gives about 0.4 on average, and no shuffle reached 10. One of the ten was a '
      '"confirmed planet" (Kepler-1541 b) that the Gaia team had already shown is a star orbiting a white dwarf. Finding it blind was '
      'a useful check that the method works. Most of the others were already obvious eclipsing binaries. Two were long-period, '
      'clean-looking candidates nobody had flagged: KOI-2677.01 (237.8-day period) and KOI-5833.01 (440.2-day period). '
      'A third, KOI-5850.01, also matched but lacks the data needed to go further.'),
    fig('fig_period_match.png', 4.0, 3.46,
        '<b>Figure 1.</b> Every Kepler KOI whose star has a Gaia DR4 orbit. Horizontal: Kepler\'s dip period. Vertical: Gaia\'s wobble period. '
        'Points on the diagonal repeat on the same schedule in both datasets. Gray points are already-known false positives, which pile up on '
        'the line as expected. The circled points sit on the line but are still listed as planets or candidates.'),

    P('Too heavy to be planets', H2),
    P('The size of the wobble, combined with the distance to the star (also from Gaia), gives the companion\'s mass. KOI-2677\'s companion '
      'comes out at about 0.41 times the Sun\'s mass, and KOI-5833\'s at 0.22. That\'s roughly 430 and 235 Jupiters. The heaviest '
      'planets top out around 13 Jupiters, so these are small stars: red dwarfs, the most common type of star in the galaxy, much '
      'fainter and cooler than the Sun.'),
    P('Gaia also says both orbits are seen almost exactly edge-on (tilted 90.2 and 89.6 degrees, where 90 is edge-on). That matters, because an '
      'eclipse can only happen if we view the orbit edge-on. And the timing lines up: projecting Kepler\'s 2009 to 2013 dip schedule forward, '
      'every predicted dip lands where Gaia says the star is passing the middle of its swing, which is exactly where an eclipse has to happen.'),
    fig('x/tweet4b.png', 6.0, 3.38,
        '<b>Figure 2.</b> Gaia\'s measured wobble for each star (curves; shaded band is the 1-sigma range) with the dip times predicted from '
        'Kepler\'s schedule (red lines). This is a picture of information already used in the analysis, not an extra independent test.'),

    P('So what is Kepler actually seeing?', H2),
    P('If the companion is a star, there are two ways it could make a regular dip:'),
    P('<b>1. A transit.</b> The companion passes in front of the bright star and blocks some of its light. This is how planets are found.'),
    P('<b>2. An occultation.</b> The companion passes <i>behind</i> the bright star. The red dwarf gives off a little light of its own, '
      'about 0.1% of the system\'s total here, and that light disappears for a few hours.'),
    side_by_side(P('Normally an eclipsing binary shows both: one dip each orbit when it passes in front, another when it passes behind. These systems show only '
      'one. That fits a stretched (eccentric) orbit seen almost edge-on. On one side of the orbit the red dwarf is close to the star and '
      'lines up to be eclipsed. On the other side it\'s farther away, and at that distance the near-miss is enough for it to pass by without '
      'crossing the star\'s disk. So you get one dip per orbit, which is exactly what a planet looks like.'), 'fig_schematic.png', 2.75, 2.17, '<b>Figure 3.</b> The proposed geometry for KOI-2677, as seen from Earth, roughly to scale. Close in, the red dwarf ducks behind the '
        'star and its light vanishes for about 10 hours. Far out, it passes in front but misses the star.'),

    P('The size test: the part I find most convincing', H2),
    P('Here is the trick that separates the two options. Gaia\'s orbit tells us how fast the companion moves across the face of the star. '
      'Once you know the speed, the dip\'s shape becomes a ruler. The total length of the dip tells you how long a path the companion '
      'travels while eclipsed. The time it takes to fade in and out at the edges (ingress and egress) tells you how big the eclipsed object is: '
      'a bigger object takes longer to slide fully behind the star\'s edge.'),
    P('Fitting the Kepler data this way, with no assumption about what the object should be, the eclipsed body comes out at about 0.41 times '
      'the Sun\'s radius for KOI-2677 and 0.27 for KOI-5833. Those are close to the sizes red dwarfs of those masses should be. That match '
      'wasn\'t built into the model; the data produced it.'),
    P('Now flip it around. If a body that size passed <i>in front</i> of the bright star instead, it would block about 6% and 2% of the light. '
      'Kepler saw 0.17% and 0.08%, about 30 to 40 times less. For a transit to fit, the object would have to be tiny (0.11 and 0.05 solar '
      'radii) and dark, and then the timing stops working. For KOI-5833 the shape of the dip fits noticeably worse. For KOI-2677 the shape '
      'can be matched, but only with an orbit very different from the one Gaia measured. No known object of 0.2 to 0.4 solar masses is that '
      'small and that dark; even a white dwarf is too small.'),
    fig('fig_size_test.png', 6.3, 2.59,
        '<b>Figure 4.</b> Real Kepler data (gray; all dips stacked) with the best-fitting version of each explanation. KOI-2677: both curves match the '
        'dip, but the "dark body in front" version needs an orbit Gaia rules out. KOI-5833: the "in front" version gets the shape wrong. Its edges are too '
        'sharp and its bottom too rounded.'),

    P('Keeping score', H2),
    P('To compare the two explanations I built one statistical model that fits the Kepler light curve and the Gaia orbit at the same time. '
      'I ran it twice, once assuming "red dwarf behind" and once assuming "dark body in front", with identical freedom in each, and '
      'compared how well each could possibly fit. The comparison is a log-likelihood difference. In plain terms, a difference of 13 '
      'means the data are about 400,000 times more probable under the better explanation, each at its best-fitting settings. That is well past the usual threshold for strong evidence (about 5).'),
    table([['', 'KOI-2677', 'KOI-5833'],
           ['Kepler light curve + Gaia orbit only', '40', '13'],
           ['Adding velocity data (Gaia spectra, 2013 archival spectra)', '120', '22']],
          [3.6 * inch, 1.45 * inch, 1.45 * inch]),
    Spacer(1, 8),
    P('Two independent velocity checks point the same way. For KOI-2677, two old telescope spectra from 2013 (McDonald Observatory and '
      'Keck) show the star\'s speed toward us dropping by 8 km/s (about 18,000 mph) in 26 days, matching Gaia\'s orbit in the orientation '
      'that puts the red dwarf behind the star at the dip. Gaia\'s own spectrometer agrees for both stars, although that particular '
      'signal is weak.'),

    P('How I tried to break it', H2),
    P('I did this over a weekend using public data and an AI coding assistant (Anthropic\'s Claude) for the code and analysis. '
      'Since speed makes mistakes easy, I had a separate AI session act as a hostile referee. I gave it the code and data, not my conclusions, '
      'and asked it to find what was wrong. It found real problems, and fixing them changed the numbers:'),
    P('&bull; <b>Double counting.</b> I had treated Gaia\'s velocity orbit as independent evidence. It isn\'t: Gaia builds it by reusing '
      'most of the wobble orbit and fits only two numbers itself. It\'s the same mistake as testing a model on data it was trained on. '
      'The original scores (60 and 103) were inflated and were withdrawn.'),
    P('&bull; <b>A hidden assumption.</b> An earlier version assumed the companion was a normal red dwarf of the size its mass implies. That built the '
      'answer into the model. The current version leaves size free and lets the data measure it, which is the size test above.'),
    P('&bull; <b>An overstated check.</b> A sanity check on known binaries looked like a 9-in-10 success rate; done properly, it\'s about '
      '2 in 3. That evidence is now weighted accordingly.'),
    P('After the fixes, the reviewer re-checked the final numbers against the outputs and signed off on the short research note, with two '
      'wording changes I made. Everything, including the withdrawn claims, is logged in the repository.'),

    P('How sure am I?', H2),
    table([['', 'KOI-2677.01', 'KOI-5833.01'],
           ['Companion is a star, not a planet', 'High (~97%)', 'High (~94%)'],
           ['The dip is the red dwarf hidden behind its star', 'High (~90%)', 'Moderate to high (~80%)'],
           ['Main weak spot', 'The dip is a bit shallower than a red dwarf that heavy should produce. That could mean a lighter companion, a hotter '
            'main star, or a third star diluting the light.', 'Rests mostly on the dip shape: three dips, modest signal. The velocity evidence is weak.']],
          [2.3 * inch, 2.1 * inch, 2.1 * inch]),
    Spacer(1, 6),
    P('The percentages are judgment calls from me and the reviewer, not outputs of a formula. KOI-5850.01, the third match, stays an open question.'),

    P('How this gets settled', H2),
    P('The cleanest test is color. A red dwarf is cool, so it shines relatively brighter in infrared than its Sun-like partner. If the dip is '
      'the red dwarf disappearing, it should be much deeper in infrared: about 6 times deeper for KOI-2677 and 11 times for KOI-5833. If '
      'it\'s a dark object in front of the star, the depth would barely change with color. The next KOI-2677 dip is centered near '
      '<b>9 October 2027, 12:00 UT</b> and lasts about 10 hours, so catching it fully needs telescopes at two longitudes. A few velocity '
      'measurements from a modest (1.5-meter class) telescope would also settle it.'),
    P('I\'ve submitted the result as a short research note to <i>Research Notes of the AAS</i>, the American Astronomical Society\'s '
      'journal for brief results. That puts it on the record where observers can find it and either test it or knock it down. If it holds up, '
      'both KOIs should be reclassified as false positives: not planets, but still interesting binary stars.'),

    P('What made this possible', H2),
    P('Everything here is public: Kepler data from NASA\'s archive, Gaia DR4 from ESA\'s archive, and follow-up spectra and images that '
      'astronomers posted to ExoFOP, a shared community site. The analysis is Python (standard scientific libraries plus an MCMC sampler '
      'called emcee). An AI assistant wrote most of the code and drafts while I directed the questions and checked the results. A second '
      'AI session served as the critic. The whole thing is reproducible from the repository, including the parts that turned out to be wrong.'),
]

def footer(c, d):
    c.saveState(); c.setFont('Helvetica', 8); c.setFillColor(INK2)
    c.drawString(inch, 0.55 * inch, 'Two Kepler "planets" that are probably red dwarfs  |  github.com/colinake/kepler-gaia-dr4')
    c.drawRightString(7.5 * inch, 0.55 * inch, str(d.page)); c.restoreState()

doc = SimpleDocTemplate('writeup/explainer.pdf', pagesize=letter, leftMargin=inch, rightMargin=inch, topMargin=0.8 * inch, bottomMargin=0.85 * inch,
                        title='Two Kepler "planets" that are probably red dwarfs', author='Colin Ake')
doc.build(story, onFirstPage=footer, onLaterPages=footer)
print('wrote writeup/explainer.pdf')
