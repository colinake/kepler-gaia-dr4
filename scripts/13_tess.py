"""TESS QLP sector 54 (10-min FFI) light curve of KOI-2677 (TIC 271253611) around the Kepler-predicted transit."""
import numpy as np, pandas as pd
from astropy.io import fits
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
h = fits.open('data/tess/qlp_s54_v01.fits'); d = h[1].data; print(d.columns.names)
k = pd.read_csv('data/koi_cumulative.csv'); k = k[k.kepoi_name == 'K02677.01'].iloc[0]
ev = pd.read_csv('data/event_fits.csv'); ev = ev[ev.kic == 9958387]          # per-transit times from scripts/07 (BKJD)
A = np.vstack([np.ones(len(ev)), ev.epoch]).T; W = np.diag(1 / ev.tc_err**2)
cov = np.linalg.inv(A.T @ W @ A); (t0, P) = cov @ A.T @ W @ ev.tc; Pe = np.sqrt(cov[1, 1])
cov *= max(1, 15.3 / 4)                                                        # inflate for the timing scatter seen in scripts/07
Pe = np.sqrt(cov[1, 1]); t0 = t0 + 2454833 - 2457000                            # BTJD
n = round((2785.7 - t0) / P); tp = t0 + n * P; tpe = np.sqrt(cov[0, 0] + n**2 * cov[1, 1] + 2 * n * cov[0, 1])
print(f'predicted BTJD {tp:.3f} +- {tpe*24*60:.1f} min (epoch {n})')
t = d['TIME']; fcol = 'KSPSAP_FLUX' if 'KSPSAP_FLUX' in d.columns.names else 'SAP_FLUX'
f = d[fcol]; q = np.isfinite(t) & np.isfinite(f) & (d['QUALITY'] == 0)
t, f = t[q], f[q] / np.nanmedian(f[q])
print('data range', t.min(), t.max(), 'points within +-1 d of prediction:', (np.abs(t - tp) < 1).sum())
dur = k.koi_duration / 24
win = np.abs(t - tp) < 2.5; tin = np.abs(t - tp) < 0.4 * dur
oot = win & ~(np.abs(t - tp) < 0.75 * dur)
if tin.sum() and oot.sum() > 10:
    c = np.polyfit(t[oot] - tp, f[oot], 2); fd = f / np.polyval(c, t - tp)
    sig = np.std(fd[oot]); depth = 1 - np.mean(fd[tin]); err = sig / np.sqrt(tin.sum())
    print(f'column {fcol}: in-transit points {tin.sum()}, depth {depth*1e6:.0f} +- {err*1e6:.0f} ppm (Kepler ~1600), point scatter {sig*1e6:.0f} ppm')
    fig, ax = plt.subplots(figsize=(7, 3.5), dpi=150)
    ax.plot((t[win] - tp) * 24, (fd[win] - 1) * 1e6, '.', c='0.5', ms=3)
    b = np.arange(-60, 60.1, 2); i = np.digitize((t[win] - tp) * 24, b)
    ax.plot(0.5 * (b[1:] + b[:-1]), [np.nanmean((fd[win][i == j] - 1) * 1e6) if (i == j).sum() else np.nan for j in range(1, len(b))], 'k.-')
    ax.axvspan(-dur * 12, dur * 12, color='crimson', alpha=.12, label='expected dip (from Kepler)')
    ax.axhline(-1600, c='crimson', ls=':', lw=.8)
    ax.set(xlabel='hours from predicted mid-transit', ylabel='ppm', title=f'TESS sector 54 (QLP 10-min) KOI-2677: predicted transit BTJD {tp:.2f}')
    ax.legend(fontsize=8); plt.tight_layout(); plt.savefig('fig_tess_2677.png')
