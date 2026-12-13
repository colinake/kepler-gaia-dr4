"""writeup/technical_summary.pdf: a compact technical summary for professional astronomers."""
import pandas as pd
from reportlab.lib.pagesizes import letter
from reportlab.lib.styles import getSampleStyleSheet, ParagraphStyle
from reportlab.lib.units import inch
from reportlab.lib import colors
from reportlab.platypus import SimpleDocTemplate, Paragraph, Image, Table, TableStyle, CondPageBreak

ss = getSampleStyleSheet()
H1 = ParagraphStyle('h1', parent=ss['Title'], fontSize=15, leading=18, spaceAfter=4)
H2 = ParagraphStyle('h2', parent=ss['Heading3'], fontSize=11, spaceBefore=8, spaceAfter=3)
B = ParagraphStyle('b', parent=ss['BodyText'], fontSize=9.3, leading=12.2, spaceAfter=4)
S = ParagraphStyle('s', parent=B, fontSize=8, leading=10, textColor=colors.HexColor('#444444'))
C = ParagraphStyle('c', parent=B, fontSize=7.8, leading=9.4, spaceAfter=0)
P = lambda t, st=B: Paragraph(t, st)
def bl(items): return [P('&bull; ' + i) for i in items]
def table(rows, widths):
    t = Table([[P(c, C) for c in r] for r in rows], colWidths=widths, repeatRows=1)
    t.setStyle(TableStyle([('GRID', (0, 0), (-1, -1), .3, colors.grey), ('BACKGROUND', (0, 0), (-1, 0), colors.HexColor('#e8eef5')),
                           ('VALIGN', (0, 0), (-1, -1), 'TOP'), ('TOPPADDING', (0, 0), (-1, -1), 1.5), ('BOTTOMPADDING', (0, 0), (-1, -1), 1.5)]))
    return t
pm = '&plusmn;'
bd = pd.read_csv('data/band_depths.csv')
def bdrow(star):
    g = bd[bd.star == star]; out = []
    for b in ['V', 'Kepler', 'TESS', 'J', 'H', 'Ks']:
        v = g[g.band == b].depth_ppm_scaled.values; out.append('%d&ndash;%d' % (v.min(), v.max()) if v.min() != v.max() else '%d' % v[0])
    return out

story = [P('KOI-2677.01, KOI-5833.01 and KOI-5850.01: Gaia DR4 orbits at the Kepler period, and evidence that two of the dips are occultations of M-dwarf companions', H1),
 P('Technical summary of a hobbyist analysis (C. Ake, with an AI assistant), 12 December 2026. Not peer reviewed. All code and intermediate tables: github.com/colinake/kepler-gaia-dr4 '
   '(scripts are numbered; table and figure sources given in brackets below).', S),
 P('Summary', H2),
 P('Cross-matching all 8,214 KOI hosts with Gaia DR4 non-single-star solutions gives 10 non-false-positive KOIs with |P<sub>Gaia</sub>/P<sub>KOI</sub> &minus; 1| &lt; 2%, against 0.43 expected '
   'from shuffling (0/20,000 shuffles reach 10). One is Kepler-1541 b, already reclassified after DR4; five are short-period SB1s with large radii. The remaining three are long-period, '
   'small-depth candidates with DR4 astrometric orbits (significance 10.6, 29.0, 14.4) at the Kepler period and inclinations within 3&deg; of 90&deg;. KOI-2677 and KOI-5833 also have DR4 RV '
   'orbits at the same period (K = 9.4 ' + pm + ' 3.4 and 4.8 ' + pm + ' 2.3 km/s; m<sub>2</sub> ~ 0.35 and ~0.17 M<sub>sun</sub>). Archival 2013 McDonald and Keck/HIRES spectra of KOI-2677 '
   'show an RV change of &minus;8.0 km/s in 26 d, consistent with the DR4 orbits (0.6&ndash;1.5&sigma;). '
   '<b>We propose that the Kepler signals of KOI-2677.01 and KOI-5833.01 are secondary eclipses (occultations of the M dwarf) with no primary eclipse</b>, because the eccentric orbit puts the '
   'companion farther out, and at larger projected separation, at the other conjunction. Conjunction phase, depth vs expected flux ratio, duration and implied sky-plane velocity all '
   'support this; light-curve shape is consistent but not decisive; a single TESS event is consistent once QLP aperture dilution (target share 0.55&ndash;0.71) is removed, but uninformative. KOI-5850.01 has no RV orbit and is unresolved. '
   'A two-site near-IR light curve of one KOI-2677 event would discriminate: the occultation hypothesis predicts a Ks depth 2&ndash;7&times; the Kepler depth; a transit is nearly achromatic.'),
 P('Method', H2),
 *bl(['ID chain: KIC &rarr; TIC v8.2 &rarr; Gaia DR2 &rarr; <font face="Courier">gaiadr3.dr2_neighbourhood</font> &rarr; <font face="Courier">gaiadr4.dr3_neighbourhood</font>; 8,002 of 8,214 hosts matched '
      '(source_ids handled as strings). Orbits from <font face="Courier">nss_two_body_orbit</font> and <font face="Courier">rvs_two_body_orbit</font> via the ESA TAP service [02, 03b, 05].',
      'Kepler: PDCSAP long-cadence light curves; per-event fits with quadratic local detrending and 9&times; supersampling of the 29.4 min cadence [07, 20]. Linear ephemerides from per-event mid-times.',
      'Archival spectra from ExoFOP: RVs by CCF against the KOI-2677 Keck spectrum over 5000&ndash;6250 &Aring; (Na D excluded), zero points from telluric O<sub>2</sub> CCFs (6277&ndash;6310, 6867&ndash;6912, '
      '7594&ndash;7700 &Aring;), barycentric correction with astropy; absolute RVs from a line mask [14].',
      '<b>Conventions, verified [27, 28]:</b> DR4 t_periastron is relative to JD 2457936.875 (J2017.5): a blind scan of the reference epoch over 5000 d using 151 SB1-type orbits of '
      'Kepler false-positive EBs peaks at 2457936.88. With &omega; as published, the companion-in-front conjunction (&omega; + f = 90&deg;) falls within 0.05 in phase of the Kepler '
      'eclipse for 75% of these EBs (5% at the other conjunction); the RVS-only table (<font face="Courier">rvs_two_body_orbit</font>, used for the which-body test) gives 59% vs 7% (n = 29). '
      'Astrometric-only &omega; carries the usual 180&deg; ambiguity: among 21,295 sources with both an astrometric and an RVS orbit at the same period, '
      '&omega;<sub>astro</sub> &minus; &omega;<sub>RV</sub> is 0&deg; for 50% and 180&deg; for 49%. For KOI-2677 and KOI-5833 the RV orbit resolves it (&omega;<sub>astro</sub> + 180&deg;); for KOI-5850 it is unresolved.']),
 P('Parameters', H2),
 table([['', 'KOI-2677.01', 'KOI-5833.01', 'KOI-5850.01'],
        ['KIC / TIC', '9958387 / 271253611', '10850327', '10991389'],
        ['Gaia DR4 source_id', '2128520920714120192', '2131133948754549376', '2086549886125285504'],
        ['G; adopted M<sub>1</sub>, R<sub>1</sub>, T<sub>eff</sub>', '13.4; 1.16, 1.85, 6150 K (DR25: 5185 K)', '13.0; 1.07, 1.68, 6090 K', '14.9; 0.93, 0.96, 5680 K'],
        ['Kepler T<sub>0</sub> (BJD<sub>TDB</sub>), P (d)', '2455029.9721(55), 237.78670(176)', '2455303.3459(87), 440.17661(666)', 'catalog: 303.23'],
        ['N events; depth (ppm); T<sub>14</sub> (h)', '6; 1590; 10.2', '3; 774; 12.1', '4; ~1300; 1.8'],
        ['Kepler fit b; DR25 status', '0.947; CANDIDATE, score 0.999', '0.956; CANDIDATE, 0.94', 'a/R<sub>*</sub> 1323 (expect ~189); not recovered in DR25 (DR24 MES 9.6)'],
        ['DR4 astrometric P (d)', '237.28 ' + pm + ' 0.73', '441.22 ' + pm + ' 1.78', '304.76 ' + pm + ' 1.67'],
        ['e; &omega; (&deg;); i (&deg;)', '0.55 ' + pm + ' 0.12; 145 ' + pm + ' 10; 90.2 ' + pm + ' 3.4', '0.38 ' + pm + ' 0.06; 23 ' + pm + ' 10; 89.6 ' + pm + ' 1.9', '0.46 ' + pm + ' 0.12; 136 ' + pm + ' 16; 87.1 ' + pm + ' 3.1'],
        ['a<sub>0</sub> (mas); significance', '0.212 ' + pm + ' 0.020; 10.6', '0.277 ' + pm + ' 0.010; 29.0', '0.363 ' + pm + ' 0.025; 14.4'],
        ['DR4 RV P (d); K (km/s)', '237.71 ' + pm + ' 0.94; 9.45 ' + pm + ' 3.36', '440.82 ' + pm + ' 1.80; 4.76 ' + pm + ' 2.28', 'none'],
        ['RV e; &omega; (&deg;); &gamma; (km/s); N<sub>transits</sub>', '0.26 ' + pm + ' 0.12; 308 ' + pm + ' 21; 6.6 ' + pm + ' 3.3; 36', '0.51 ' + pm + ' 0.06; 222 ' + pm + ' 7; 14.9 ' + pm + ' 2.3; 44', '&ndash;'],
        ['m<sub>2</sub> from RV orbit (M<sub>sun</sub>): median [68%], 95% lower', '0.35 [0.21, 0.50], 0.095', '0.17 [0.09, 0.26], 0.028', 'astrometric range 0.42&ndash;1.3'],
        ['Archival RVs (BJD&minus;2450000: km/s)', 'McDonald 6498.85: 13.2; HIRES 6524.93: 4.3', 'TRES 6864.75: 13.2; HIRES 8623.92: 13.2', 'HIRES 6895.05: &minus;41.1']],
       [1.75 * inch, 1.85 * inch, 1.75 * inch, 1.65 * inch]),
 P('Kepler ephemeris uncertainties in parentheses apply to the last digits; ephemeris &chi;<sup>2</sup>/dof = 15.3/4 for KOI-2677 (errors scaled). M<sub>1</sub> from DR4 <font face="Courier">nss_masses</font>, R<sub>1</sub> from the KOI table. T<sub>eff</sub> for KOI-2677 is 5185 K in the KOI DR25 table but 6140 K in TIC v8.2; colour predictions below are given for both. '
   'K for a 1 M<sub>J</sub> companion would be ~0.03 km/s for both stars.', S),
 CondPageBreak(3 * inch),
 P('Tests of the occultation hypothesis', H2),
 table([['Test', 'KOI-2677', 'KOI-5833', 'Reading'],
        ['Period and conjunction timing (astrometric orbit)', 'Predicted conjunction 1.4 d from Kepler T<sub>0</sub> (0.2&sigma;)', '8.6 d (0.6&sigma;); KOI-5850 11.3 d (0.7&sigma;)', 'Signal tied to the DR4 companion; joint chance ~1/3000'],
        ['Which body is in front at the dip (RV orbit; primary in front when its RV is rising)', 'Primary-in-front conjunction &minus;14.7 d [&minus;32, +2] from dips; other conjunction +76 d; 95% of MC draws favour primary in front', 'Primary in front &minus;9.8 d; other &minus;118 d; 100% of draws', 'Supports occultation'],
        ['Duration if the M dwarf transits (grazing, in front)', '4&ndash;8 h predicted vs 10.2 h observed', '4&ndash;8 h vs 12.1 h', 'Grazing transit disfavoured; KOI-5850 (1.8 h) fits grazing'],
        ['Occultation depth = M-dwarf Kepler-band flux share (blackbody)', '570&ndash;3270 ppm for m<sub>2</sub> 0.21&ndash;0.35 vs 1590', '370&ndash;1460 ppm for 0.17&ndash;0.26 vs 774', 'Consistent (factor ~2 model uncertainty)'],
        ['Other conjunction misses the disk (b<sub>tr</sub> &gt; 1 + k) given b<sub>occ</sub> from T<sub>14</sub>', 'b<sub>occ</sub> 0.71&ndash;0.96; b<sub>tr</sub> 1.34&ndash;1.52', 'b<sub>occ</sub> 0.60&ndash;0.80; b<sub>tr</sub> 1.07&ndash;1.32', 'Yes in all cases tried; no secondary dip to ~45 ppm (KOI-2677)'],
        ['Sky-plane speed implied by the fitted ingress/duration vs DR4 orbit at that conjunction', 'Occultation needs 43&ndash;70 km/s, orbit gives 49&ndash;62; in-front needs ~22, orbit gives ~32', 'Occ. 25&ndash;43 vs 37&ndash;47; in-front 13&ndash;16 vs 23&ndash;28', 'Supports occultation'],
        ['Shape: occultation vs transit, unconstrained (&chi;<sup>2</sup>)', '564.9 vs 569.4 (fixed LD), 568.3 (free LD)', '328.5 vs 329.7, 330.5', 'Not decisive. Controls: Kepler-11 g prefers transit (1338.0 vs 1329.5); Kepler-1662 c undecided'],
        ['Shape with physical k, LD (&chi;<sup>2</sup>)', 'Occ. 567&ndash;570 vs grazing transit 582&ndash;584', '330 vs 338&ndash;339', 'Measures U vs V only: Kepler-11 g gives 1340 vs 1474'],
        ['TESS S54 (QLP), one event, 2022-07-25', 'QLP 1.75-px aperture 1850 ' + pm + ' 630 ppm (red-noise error); /0.71 for Gaia-neighbour dilution = 2600 ' + pm + ' 890; occultation predicts 2330 [2220, 2500]', 'No event in a TESS window', 'Consistent (0.3&sigma;) but uninformative; also 1.1&sigma; from achromatic 1600'],
        ['Centroids (DR25 dikco/dicco) and imaging', '1.3&sigma;, 2.7&sigma;; AO single within 1.5"', '2.5&sigma;, 2.2&sigma;; AO + speckle single', 'On target at the ~1" level (KOI-5850 1.5&sigma;)']],
       [1.75 * inch, 1.85 * inch, 1.6 * inch, 1.8 * inch]),
 P('Sky-plane speeds in the repository were affected by a days/hours unit bug in script 21 (now fixed; values above are corrected). Duration and b computations assume R<sub>2</sub> &asymp; M<sub>2</sub> '
   '(solar units) and an M-dwarf T<sub>eff</sub>(M) linear between 3000 K (0.1 M<sub>sun</sub>) and 4500 K (0.6 M<sub>sun</sub>) [17&ndash;21].', S),
 Image('fig_rv_2677.png', width=4.6 * inch, height=2.5 * inch),
 P('Figure 1. KOI-2677: DR4 RV-orbit and astrometric-orbit (&omega; + 180&deg;) predictions with 68% bands (excluding the 3.3 km/s &gamma; uncertainty) and the two 2013 archival RVs.', S),
 CondPageBreak(2.5 * inch),
 P('Discriminating observations', H2),
 table([['Band', 'V', 'Kepler', 'TESS', 'J', 'H', 'Ks'],
        ['KOI-2677, occultation (ppm), m<sub>2</sub> 0.21&ndash;0.50, T<sub>eff</sub> 5185&ndash;6150 K'] + bdrow('KOI-2677'),
        ['KOI-5833, occultation (ppm), m<sub>2</sub> 0.09&ndash;0.26, T<sub>eff</sub> 5974&ndash;6090 K'] + bdrow('KOI-5833'),
        ['Transit (either)', '~same as Kepler', '1590 / 774', '~same', '~same', '~same', '~same']],
       [2.1 * inch, .8 * inch, .75 * inch, .8 * inch, .85 * inch, .85 * inch, .85 * inch]),
 P('Depths scaled to the observed Kepler depth by blackbody band-flux ratios (top-hat bands) [22]. Real M-dwarf SEDs are fainter in the optical than a blackbody at the same T<sub>eff</sub>, '
   'which would raise the IR/optical contrast further.', S),
 *bl(['<b>KOI-2677, 2027-10-09 11:59 UT ' + pm + ' 1.1 h</b> (T<sub>14</sub> ~10.2 h). Usable (alt &gt; 30&deg;, Sun &lt; &minus;12&deg;): Mauna Kea &minus;7.1 to &minus;2.8 h (ingress + 2 h baseline); '
      'Hanle / Mt Abu +1.2 to +6.4 h (egress + ~1 h baseline); Xinglong/Okayama in-eclipse only.',
      '<b>KOI-2677, 2028-06-03 06:52 UT ' + pm + ' 1.1 h.</b> Best placed: La Palma &minus;7.9 to &minus;1.7 h (ingress + 2.8 h baseline); Mauna Kea +1.8 to +7.9 h (egress + 2.8 h baseline); Kitt Peak in-eclipse.',
      '<b>KOI-5833, 2028-05-14 11:52 UT ' + pm + ' 2.2 h</b> (T<sub>14</sub> ~12 h). Xinglong/Okayama +2.0 to +7.8 h (egress); Kitt Peak &minus;5.4 to &minus;0.4 h (no pre-ingress baseline).',
      'Precision: at ~0.1% per 30 min, ~4 h in eclipse plus ~2 h baseline gives a depth error near 600 ppm. In Ks the occultation prediction (3000&ndash;10900 ppm) then differs from an achromatic 1600 ppm by 2.5&ndash;9&sigma; per event, depending on m<sub>2</sub> and primary T<sub>eff</sub>. Ks = 12.14, J = 12.40 (KOI table) for KOI-2677; a 1.5&ndash;4 m telescope with a NIR imager is the right class.',
      'RVs: 6&ndash;8 epochs over one orbit at ~0.3 km/s (1.5 m class) would fix &omega; and T<sub>p</sub> independently of the DR4 epoch convention, test the conjunction assignment directly, and give KOI-5850 its first spectroscopic orbit (predicted K ~14 km/s from the astrometry).']),
 P('Caveats and gaps', H2),
 *bl(['The t_periastron reference epoch and RV &omega; convention were verified empirically on known EBs (above), and agree with Gaia Collaboration (2026, arXiv 2612.06171): epochs relative to J2017.5, astrometric &omega; refers to the photocentre orbit, node restricted to a 180&deg; range.',
      'Flux ratios and colour predictions use blackbodies and R ~ M for the M dwarfs, and the occultation-depth test above used T<sub>eff,1</sub> = 6150 K for KOI-2677 (a 5185 K primary would raise the predicted Kepler-band depth); a joint fit of the Kepler light curves with both DR4 orbits (and a proper M-dwarf SED) is the right next analysis.',
      'Each DR4 RV amplitude is only 2&ndash;3&times; its error; the case rests on the independent period agreement and, for KOI-2677, the archival RVs.',
      'KOI-5850: one archival RV (&minus;41.1 km/s vs DR4 mean &minus;42.1 ' + pm + ' 2.8) is 2.5&ndash;3&sigma; from the astrometric-orbit prediction (' + pm + '8.3 km/s about &gamma;). Unresolved; a planet with a spurious DR4 orbit is not excluded.',
      'Not checked (blocked from our environment): Morton et al. 2016 FPPs, the Kepler certified false-positive table, the Villanova Kepler EB catalogue, SIMBAD bibliography, ExoFOP observing notes '
      '(five for KOI-2677, two for KOI-5833), ZTF, VizieR (LAMOST/APOGEE). Not found in the NASA Exoplanet Archive notes, arXiv name searches, or the DR4 papers arXiv 2612.06171 (cross-matched against confirmed planets only) and 2612.16695.',
      'Earlier claims from this project that did not hold up and were withdrawn: a secondary eclipse in KOI-2677, depth evolution, and a grazing-transit interpretation.']),
]
SimpleDocTemplate('writeup/technical_summary.pdf', pagesize=letter, leftMargin=.6 * inch, rightMargin=.6 * inch, topMargin=.55 * inch, bottomMargin=.55 * inch,
                  title='KOI-2677, KOI-5833, KOI-5850: Gaia DR4 orbits and occultation hypothesis').build(story)
print('written')
