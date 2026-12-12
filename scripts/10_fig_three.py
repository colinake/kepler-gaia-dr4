"""Writeup figure: folded Kepler light curve for each object + per-transit depth from trapezoid fits (scripts/07)."""
import sys, numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
sys.path.insert(0, 'scripts'); L = __import__('06_lightcurves')
koi = pd.read_csv('data/koi_cumulative.csv'); ev = pd.read_csv('data/event_fits.csv'); tr5850 = pd.read_csv('data/transits_10991389.csv')
fig, axs = plt.subplots(3, 2, figsize=(9, 9), dpi=150, gridspec_kw=dict(width_ratios=[1.6, 1]))
for row, (kic, name, lab) in enumerate([(9958387, 'K02677.01', 'KOI-2677'), (10850327, 'K05833.01', 'KOI-5833'), (10991389, 'K05850.01', 'KOI-5850')]):
    k = koi[koi.kepoi_name == name].iloc[0]; P, t0, dur = k.koi_period, k.koi_time0bk, k.koi_duration / 24
    t, f = L.load(kic); ph = ((t - t0 + P / 2) % P) - P / 2
    near = np.abs(ph) < 3 * dur + 1; t, f, ph = t[near], f[near], ph[near]
    fd = L.detrend(t, f, np.abs(ph) < 0.75 * dur)
    hrs = ph * 24; w = 3 * dur * 24; s = np.abs(hrs) < w
    a = axs[row, 0]; a.plot(hrs[s], (fd[s] - 1) * 1e6, '.', ms=2, c='0.6')
    bins = np.linspace(-w, w, 61); idx = np.digitize(hrs[s], bins)
    bm = [np.nanmedian((fd[s][idx == i] - 1) * 1e6) for i in range(1, len(bins))]
    a.plot(0.5 * (bins[1:] + bins[:-1]), bm, 'k-', lw=1.2)
    a.set(title=f'{lab}: all {near.sum() and len(set(np.round((t - t0) / P)))} Kepler transits stacked (period {P:.1f} d)', xlabel='hours from mid-transit', ylabel='brightness change (ppm)')
    a.title.set_fontsize(9)
    b = axs[row, 1]
    if (ev.kic == kic).any():
        e = ev[ev.kic == kic]; b.errorbar(e.epoch, e.depth_ppm, e.depth_err, fmt='o', c='C0')
        mu = np.average(e.depth_ppm, weights=1 / e.depth_err**2); b.axhline(mu, c='k', lw=.6, ls='--')
        b.set(title='depth of each transit (model fit)', xlabel='transit number', ylabel='depth (ppm)')
    else:
        b.errorbar(tr5850.epoch, tr5850.depth_ppm, tr5850.err_ppm, fmt='o', c='C1')
        b.set(title='depth of each transit (rough box average)', xlabel='transit number', ylabel='depth (ppm)')
    b.title.set_fontsize(9); b.set_ylim(0, None)
plt.tight_layout(); plt.savefig('fig_three.png'); print('ok')
