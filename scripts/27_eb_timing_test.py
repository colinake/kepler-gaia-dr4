"""Calibrate the DR4 t_periastron reference epoch and the omega convention on known eclipsing binaries.
For each KOI whose DR4 solution period equals the KOI period (or 2x), predict the conjunction with the companion in front
(primary's omega + f = 90 deg) and compare with Kepler's ephemeris, for several candidate reference epochs and for omega vs omega+180."""
import numpy as np, pandas as pd
from scipy.optimize import brentq
d = pd.read_csv('data/eb_orbit_test_input.csv')
d = d[(abs(d.period / d.koi_period - 1) < .01) | (abs(d.period / d.koi_period / 2 - 1) < .01)].copy()
d = d[d.t_periastron.notna() & d.arg_periastron.notna()].drop_duplicates(['kepoi_name', 'solution_type'])
d['T0'] = d.koi_time0bk + 2454833.0
def tconj(tp, P, e, w_deg, phi=90.0):
    f = np.radians(phi - w_deg); E = 2 * np.arctan2(np.sqrt(1 - e) * np.sin(f / 2), np.sqrt(1 + e) * np.cos(f / 2))
    M = E - e * np.sin(E); return tp + (M % (2 * np.pi)) / (2 * np.pi) * P
def resid(tc, T0, Pk):   # phase offset from Kepler eclipse, in units of the KOI period, wrapped to [-0.5, 0.5)
    return ((tc - T0) / Pk + 0.5) % 1 - 0.5
REFS = {'J2017.5 (2457936.875)': 2457936.875, 'J2016.0 (2457389.0)': 2457389.0, 'J2015.5 (2457206.375)': 2457206.375, 'J2010.0 (2455197.5)': 2455197.5}
SB = d.solution_type.isin(['SB1', 'AstroSpectroSB1', 'EclipsingSpectroSB1']); AST = d.solution_type.isin(['Orbital', 'OrbitalAlternative'])
rows = []
for lab, ref in REFS.items():
    for wshift in (0, 180):
        for grp, sel in [('spectroscopic (SB1-type)', SB), ('astrometric (Orbital)', AST)]:
            g = d[sel & (d.koi_disposition == 'FALSE POSITIVE')]
            r = resid(tconj(g.t_periastron + ref, g.period, g.eccentricity.fillna(0), g.arg_periastron + wshift), g.T0, g.koi_period)
            rows.append(dict(ref=lab, omega='w' if wshift == 0 else 'w+180', sample=grp, n=len(g),
                             frac_within_0p05=round((abs(r) < .05).mean(), 2), frac_near_other_conj=round((abs(abs(r) - .5) < .05).mean(), 2),
                             median_abs_phase=round(abs(r).median(), 3)))
R = pd.DataFrame(rows); pd.set_option('display.width', 220); print(R.to_string(index=False))
R.to_csv('data/eb_timing_test.csv', index=False)
# scan the reference epoch: clustering statistic for SB1-type FPs with e < 0.05 is insensitive to omega (use mod-half-period)
g = d[SB & (d.koi_disposition == 'FALSE POSITIVE')]
grid = np.arange(2455000, 2460000, 0.02); best = []
w = np.array(g.arg_periastron); tp = np.array(g.t_periastron); P = np.array(g.period); e = np.array(g.eccentricity.fillna(0)); T0 = np.array(g.T0); Pk = np.array(g.koi_period)
base = tconj(tp, P, e, w)
S = np.array([np.mean(np.cos(4 * np.pi * resid(base + x, T0, Pk))) for x in grid])
i = np.argsort(S)[::-1][:5]; print('reference-epoch scan, top 5 (spectroscopic FPs, mod half period):', [(round(grid[j], 2), round(S[j], 3)) for j in i])
d.assign(resid_J2017p5_w=resid(tconj(d.t_periastron + 2457936.875, d.period, d.eccentricity.fillna(0), d.arg_periastron), d.T0, d.koi_period),
         resid_J2017p5_w180=resid(tconj(d.t_periastron + 2457936.875, d.period, d.eccentricity.fillna(0), d.arg_periastron + 180), d.T0, d.koi_period)
         ).to_csv('data/eb_timing_residuals.csv', index=False)
