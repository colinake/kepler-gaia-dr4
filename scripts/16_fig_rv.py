"""Figure for the writeup: KOI-2677 velocity predicted by the Gaia DR4 orbits around mid-2013, with the two archival RVs."""
import numpy as np, pandas as pd, sys, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
sys.argv = ['x']; S = {}
exec(open('scripts/15_rv_vs_gaia.py').read().split('rows = []')[0], S)     # reuse loaders/orbit model
draw, rv_curve, ab = S['draw'], S['rv_curve'], S['ab']
gam = 6.586                                                                   # Gaia systemic velocity (RV orbit)
a = ab[ab.star == 'KOI-2677'].sort_values('bjd')
t = np.linspace(2456380, 2456700, 400)
fig, ax = plt.subplots(figsize=(7, 3.8), dpi=150)
for src, flip, c, lab in [('RV orbit', False, 'C0', 'Gaia spectroscopic orbit'), ('astrometric orbit', True, 'C2', 'Gaia wobble orbit')]:
    P, Tp, e, w, K = draw(src, 'KOI-2677', flip)
    sel = slice(0, 2000); curves = np.array([rv_curve(t, P[i], Tp[i], e[i], w[i], K[i]) for i in range(2000)])
    lo, mid, hi = np.percentile(curves, [16, 50, 84], axis=0)
    ax.fill_between(t - 2456000, gam + lo, gam + hi, color=c, alpha=.15); ax.plot(t - 2456000, gam + mid, c=c, label=lab)
ax.errorbar(a.bjd - 2456000, a.rv_abs_kms, yerr=1.0, fmt='o', c='k', ms=6, capsize=3, label='measured from 2013 spectra (McDonald, Keck)')
ax.set(xlabel='BJD - 2456000 (days; 2013)', ylabel='star velocity (km/s)', title='KOI-2677: velocity of the star vs Gaia DR4 orbit predictions')
ax.legend(fontsize=7.5, loc='upper left'); plt.tight_layout(); plt.savefig('fig_rv_2677.png'); print('ok')
