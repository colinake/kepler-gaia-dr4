"""Fit every individual Kepler eclipse with a trapezoid (mid-time, depth, total duration T14, ingress fraction),
long-cadence integration (29.4 min) included by supersampling. Reports depth, duration and timing per event."""
import glob, sys, numpy as np, pandas as pd
from astropy.io import fits
from scipy.optimize import least_squares
koi = pd.read_csv('data/koi_cumulative.csv')
def load(kic):
    t, f = [], []
    for fn in sorted(glob.glob(f'data/kepler_lc/{kic:09d}/*llc.fits')):
        d = fits.getdata(fn, 1); q = (d['SAP_QUALITY'] == 0) & np.isfinite(d['PDCSAP_FLUX'])
        t.append(d['TIME'][q]); f.append(d['PDCSAP_FLUX'][q] / np.nanmedian(d['PDCSAP_FLUX'][q]))
    return np.concatenate(t), np.concatenate(f)
def trap(t, tc, dep, T14, fin):
    tin = np.clip(fin, 0.01, 0.5) * T14; x = np.abs(t - tc)
    return 1 - dep * np.clip((T14 / 2 - x) / tin, 0, 1)
SS = np.linspace(-14.7, 14.7, 7) / 1440
def model(p, t):
    tc, dep, T14, fin, c0, c1 = p
    tt = t[:, None] + SS[None, :]
    return trap(tt, tc, dep, T14, fin).mean(1) * (c0 + c1 * (t - tc))
rows = []
for kic in [9958387, 10850327, 10991389]:
    k = koi[koi.kepid == kic].iloc[0]; P, T0, D = k.koi_period, k.koi_time0bk, k.koi_duration / 24
    t, f = load(kic)
    for n in range(-1, 12):
        tc0 = T0 + n * P; s = np.abs(t - tc0) < 2.5 * D
        if s.sum() < 20 or (np.abs(t[s] - tc0) < D / 2).sum() < 4: continue
        p0 = [tc0, k.koi_depth * 1e-6, D, 0.3, 1, 0]
        r = least_squares(lambda p: model(p, t[s]) - f[s], p0,
                          bounds=([tc0 - D, 0, 0.3 * D, 0.01, .99, -.01], [tc0 + D, 0.01, 2 * D, 0.5, 1.01, .01]))
        J = r.jac; res = r.fun; s2 = (res**2).sum() / (len(res) - len(p0))
        try: err = np.sqrt(np.diag(np.linalg.inv(J.T @ J)) * s2)
        except np.linalg.LinAlgError: err = np.full(len(p0), np.nan)
        rows.append(dict(kic=kic, koi=k.kepoi_name, epoch=n, tc=r.x[0], tc_err=err[0], depth_ppm=r.x[1] * 1e6, depth_err=err[1] * 1e6,
                         T14_h=r.x[2] * 24, T14_err_h=err[2] * 24, ingress_frac=r.x[3], npts=s.sum()))
R = pd.DataFrame(rows)
for kic, g in R.groupby('kic'):
    k = koi[koi.kepid == kic].iloc[0]
    A = np.vstack([np.ones(len(g)), g.epoch.values]).T; w = (1 / g.tc_err**2).values
    c = np.linalg.lstsq(A * np.sqrt(w)[:, None], g.tc.values * np.sqrt(w), rcond=None)[0]
    R.loc[g.index, 'O_C_min'] = (g.tc - (c[0] + c[1] * g.epoch)) * 1440
    R.loc[g.index, 'O_C_err_min'] = g.tc_err * 1440
    chi_t = (((g.tc - (c[0] + c[1] * g.epoch)) / g.tc_err)**2).sum()
    dw = 1 / g.depth_err**2; dm = (g.depth_ppm * dw).sum() / dw.sum(); chi_d = (((g.depth_ppm - dm) / g.depth_err)**2).sum()
    tw = 1 / g.T14_err_h**2; tm = (g.T14_h * tw).sum() / tw.sum(); chi_T = (((g.T14_h - tm) / g.T14_err_h)**2).sum()
    print(f"{k.kepoi_name}: N={len(g)} | P_fit={c[1]:.4f} d | timing chi2={chi_t:.1f} (dof {len(g)-2}) | depth chi2 vs constant={chi_d:.1f} (dof {len(g)-1}) | T14 chi2 vs constant={chi_T:.1f} (dof {len(g)-1})")
R.to_csv('data/event_fits.csv', index=False)
pd.set_option('display.width', 200)
print(R[['koi', 'epoch', 'depth_ppm', 'depth_err', 'T14_h', 'T14_err_h', 'ingress_frac', 'O_C_min', 'O_C_err_min']].round(2).to_string(index=False))
