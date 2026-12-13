"""Re-check of the TESS sector 54 (QLP) depth of the KOI-2677 dip.

Script 13 used: KSPSAP flux, box in-transit mean vs a quadratic baseline, white-noise error.
Here:
  1. joint linear fit of (local quadratic baseline + depth * trapezoid template), dip fully masked from the baseline
  2. every flux column QLP ships: SAP (raw), KSPSAP (spline-detrended), and the small and large apertures
  3. empirical error: slide the same template + baseline fit across the rest of the sector (captures red noise)
  4. contamination: Gaia DR4 neighbours, TESS-band magnitudes, Gaussian PSF, QLP circular apertures
     (QLP papers describe no dilution correction, so treat the fluxes as diluted)
  5. compare corrected depths with the joint-model TESS prediction
"""
import numpy as np, pandas as pd
from astropy.io import fits
from scipy.special import erf
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

h = fits.open('data/tess/qlp_s54_v01.fits'); d = h[1].data
TP = 2785.706                     # predicted mid-dip, BTJD (script 13 ephemeris, +-44 min)
DUR = 10.2 / 24                   # joint-model total duration (d); Kepler KOI table 10.3 h
ING = 1.6 / 24                    # ingress/egress length (d), joint-model OCC posterior median order of magnitude
HALF = 1.5                        # half-width of the local fitting window (d)

def template(t, tc):
    x = np.abs(t - tc); a = DUR / 2 - ING; b = DUR / 2
    return np.clip((b - x) / ING, 0, 1) * (x > a) + (x <= a)

def fit(t, f, tc, order=2):
    w = np.abs(t - tc) < HALF
    tt, ff = t[w] - tc, f[w]
    A = np.vstack([tt**k for k in range(order + 1)] + [-template(t[w], tc)]).T
    c, *_ = np.linalg.lstsq(A, ff, rcond=None)
    r = ff - A @ c
    cov = np.linalg.inv(A.T @ A) * np.var(r, ddof=A.shape[1])
    return c[-1] / c[0], np.sqrt(cov[-1, -1]) / c[0], w.sum(), (template(t[w], tc) > 0.5).sum()

rows = []
t0 = d['TIME']
for col in ['SAP_FLUX', 'KSPSAP_FLUX', 'KSPSAP_FLUX_SML', 'KSPSAP_FLUX_LAG']:
    f = d[col]; q = np.isfinite(t0) & np.isfinite(f) & (d['QUALITY'] == 0)
    t, f = t0[q], f[q] / np.nanmedian(f[q])
    for order in (1, 2, 3):
        dep, err, n, nin = fit(t, f, TP, order)
        # empirical noise: same fit centred on every 0.1 d step away from the dip and away from gaps
        trials = []
        for tc in np.arange(t.min() + HALF, t.max() - HALF, 0.1):
            if abs(tc - TP) < DUR + HALF: continue
            w = np.abs(t - tc) < HALF
            if w.sum() < 0.8 * n or (template(t[w], tc) > 0.5).sum() < 0.8 * nin: continue
            trials.append(fit(t, f, tc, order)[0])
        trials = np.array(trials)
        emp = 1.4826 * np.median(np.abs(trials - np.median(trials)))
        rows.append(dict(column=col, baseline_order=order, depth_ppm=dep * 1e6, white_err_ppm=err * 1e6,
                         empirical_err_ppm=emp * 1e6, n_trials=len(trials), n_in=nin))
        if col == 'KSPSAP_FLUX' and order == 2: keep = (t, f, trials)
# timing: scan the template centre within +-3 sigma of the ephemeris (KSPSAP, quadratic)
t, f, trials = keep
scan = np.array([(tc, *fit(t, f, tc, 2)[:2]) for tc in TP + np.arange(-0.15, 0.1501, 0.005)])
res = pd.DataFrame(rows)
print(res.round(0).to_string(index=False))
print('best-fit centre (KSPSAP, quad):', scan[np.argmax(scan[:, 1]), 0] - TP, 'd from prediction; depth there',
      scan[:, 1].max() * 1e6)

# ---------- contamination ----------
nb = pd.read_csv('data/tess/koi2677_neighbours.csv')
c = (nb.bp - nb.rp).fillna(1.0)
nb['tmag'] = nb.g - 0.00522555 * c**3 + 0.0891337 * c**2 - 0.633923 * c + 0.0324473   # Stassun et al. 2019 eq. 1
nb.loc[nb.bp.isna() | nb.rp.isna(), 'tmag'] = nb.g - 0.43
PIX = 21.0; SIG = 0.65            # TESS PSF: ~1 px FWHM core with wings; sigma 0.65 px (~13.7"); try 0.5-1.0 below
def frac_in(sep_pix, r, sig, n=400):
    # fraction of a circular Gaussian PSF at offset s inside a circle of radius r (numerical)
    x = np.linspace(-r, r, n); X, Y = np.meshgrid(x, x); m = X**2 + Y**2 <= r**2
    g = np.exp(-((X - sep_pix)**2 + Y**2) / (2 * sig**2)) / (2 * np.pi * sig**2)
    return (g * m).sum() * (x[1] - x[0])**2
cont = []
for r_ap, name in [(1.75, 'KSPSAP_FLUX_SML'), (2.5, 'KSPSAP_FLUX'), (3.0, 'KSPSAP_FLUX_LAG')]:
    for sig in (0.5, 0.65, 1.0):
        fl = 10**(-0.4 * (nb.tmag - nb.tmag.iloc[0])) * np.array([frac_in(s / PIX, r_ap, sig) for s in nb.sep])
        cont.append(dict(aperture=name, r_pix=r_ap, psf_sigma_pix=sig, target_share=fl.iloc[0] / fl.sum(),
                         contaminating_flux_ratio=fl.iloc[1:].sum() / fl.iloc[0]))
cont = pd.DataFrame(cont); print(cont.round(3).to_string(index=False))
print('target Tmag (from Gaia):', round(nb.tmag.iloc[0], 3), ' TIC:', h[0].header['TESSMAG'])

# ---------- corrected depths ----------
out = res[res.baseline_order == 2].copy()
share = cont[cont.psf_sigma_pix == 0.65].set_index('aperture').target_share
out['target_share'] = out.column.map(lambda c: share.get(c, share['KSPSAP_FLUX']))   # SAP = best aperture
out['depth_corr_ppm'] = out.depth_ppm / out.target_share
out['err_corr_ppm'] = np.maximum(out.white_err_ppm, out.empirical_err_ppm) / out.target_share
PRED, PLO, PHI = 2330, 2220, 2500   # joint-model OCC TESS-band depth (68%)
out['tension_sigma'] = (PRED - out.depth_corr_ppm) / np.hypot(out.err_corr_ppm, (PHI - PLO) / 2)
print(out.round(2).to_string(index=False))
res.to_csv('data/tess_recheck_depths.csv', index=False); cont.to_csv('data/tess_recheck_contamination.csv', index=False)
out.to_csv('data/tess_recheck_summary.csv', index=False)

# ---------- figure ----------
fig, ax = plt.subplots(1, 2, figsize=(10, 3.6), dpi=150)
w = np.abs(t - TP) < HALF
dep, *_ = fit(t, f, TP, 2)
A = np.vstack([(t[w] - TP)**k for k in range(3)]).T
base = A @ np.linalg.lstsq(np.vstack([A.T, -template(t[w], TP)]).T, f[w], rcond=None)[0][:3]
x = (t[w] - TP) * 24; y = (f[w] / base - 1) * 1e6
ax[0].plot(x, y, '.', c='0.7', ms=2)
bins = np.arange(-36, 36.1, 1.5); i = np.digitize(x, bins)
ax[0].plot(0.5 * (bins[1:] + bins[:-1]), [np.mean(y[i == j]) if (i == j).sum() > 2 else np.nan for j in range(1, len(bins))], 'k.-', lw=1)
tt = np.linspace(-36, 36, 600) / 24 + TP
ax[0].plot((tt - TP) * 24, -dep * 1e6 * template(tt, TP), c='#338ced', label=f'best fit {dep*1e6:.0f} ppm (diluted)')
ax[0].plot((tt - TP) * 24, -PRED * share['KSPSAP_FLUX'] * template(tt, TP), c='#e76624', ls='--',
           label=f'prediction {PRED} ppm x dilution {share["KSPSAP_FLUX"]:.2f}')
ax[0].set(xlabel='hours from predicted dip', ylabel='ppm', ylim=(-9000, 6000), title='TESS S54 QLP, KOI-2677'); ax[0].legend(fontsize=7)
ax[1].hist(trials * 1e6, bins=40, color='0.6'); ax[1].axvline(dep * 1e6, c='#338ced', label='at the predicted dip')
ax[1].axvline(PRED * share['KSPSAP_FLUX'], c='#e76624', ls='--', label='prediction (diluted)')
ax[1].set(xlabel='fitted depth at other times in the sector (ppm)', ylabel='count', title='noise check'); ax[1].legend(fontsize=7)
plt.tight_layout(); plt.savefig('fig_tess_recheck.png')
