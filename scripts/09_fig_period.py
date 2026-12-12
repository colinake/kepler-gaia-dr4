"""Figure: Gaia DR4 orbital period vs Kepler transit period for every KOI whose host has a DR4 orbit."""
import pandas as pd, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
koi = pd.read_csv('data/koi_cumulative.csv')
orb = pd.read_parquet('data/dr4_nss_two_body_orbit.parquet')
orb = orb[orb.period.notna()]
m = koi.merge(orb[['kepid', 'period', 'period_error']], on='kepid')
fig, ax = plt.subplots(figsize=(7, 6), dpi=150)
col = {'FALSE POSITIVE': '#bbbbbb', 'CANDIDATE': '#e08a1e', 'CONFIRMED': '#2a6fb0'}
for d in ['FALSE POSITIVE', 'CANDIDATE', 'CONFIRMED']:
    s = m[m.koi_disposition == d]
    ax.scatter(s.koi_period, s.period, s=9 if d == 'FALSE POSITIVE' else 16, c=col[d], label=f'{d.title()} KOIs ({len(s)})', alpha=.8, lw=0)
x = np.logspace(-0.5, 3.5, 10); ax.plot(x, x, 'k-', lw=.6, alpha=.5); ax.plot(x, 2 * x, 'k:', lw=.6, alpha=.5)
ax.text(1.3, 1.0, 'same period', fontsize=8, rotation=38, alpha=.6); ax.text(1.0, 2.7, 'Gaia = 2 x Kepler', fontsize=8, rotation=38, alpha=.6)
for name, lab in [('K02677.01', 'KOI-2677'), ('K05833.01', 'KOI-5833'), ('K05850.01', 'KOI-5850'), ('K04024.01', 'Kepler-1541')]:
    r = m[m.kepoi_name == name].iloc[0]
    ax.scatter(r.koi_period, r.period, s=110, facecolors='none', edgecolors='crimson', lw=1.5)
    ax.annotate(lab, (r.koi_period, r.period), xytext=(-60 if lab != 'Kepler-1541' else 10, 12), textcoords='offset points', fontsize=9, color='crimson')
ax.set(xscale='log', yscale='log', xlabel='Kepler transit period (days)', ylabel='Gaia DR4 orbital period of the host star (days)',
       xlim=(0.3, 3000), ylim=(0.3, 3000), title='Kepler transit period vs Gaia DR4 orbit period')
ax.legend(loc='lower right', fontsize=8, frameon=False)
plt.tight_layout(); plt.savefig('fig_period_match.png'); print(len(m))
