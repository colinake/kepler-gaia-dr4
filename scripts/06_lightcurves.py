"""Kepler long-cadence PDCSAP light curves for the three KOIs:
 - per-transit depths, odd/even, transit shape;
 - Gaia DR4 orbit -> predicted times of the two conjunctions, compared with the Kepler transit epoch;
 - search for a secondary eclipse at the other conjunction (and a blind phase scan).
Gaia DR4 t_periastron is taken relative to the DR4 reference epoch J2017.5 = JD 2457936.875 (assumption, see RESULTS)."""
import glob, numpy as np, pandas as pd
from astropy.io import fits
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
BKJD0 = 2454833.0; REF = 2457936.875
T = {9958387: 'K02677.01', 10850327: 'K05833.01', 10991389: 'K05850.01'}
koi = pd.read_csv('data/koi_cumulative.csv'); orb = pd.read_csv('data/three_orbits.csv', dtype={'source_id': str})
sid = {9958387: '2128520920714120192', 10850327: '2131133948754549376', 10991389: '2086549886125285504'}

def load(kic):
    t, f = [], []
    for fn in sorted(glob.glob(f'data/kepler_lc/{kic:09d}/*llc.fits')):
        d = fits.getdata(fn, 1); q = (d['SAP_QUALITY'] == 0) & np.isfinite(d['PDCSAP_FLUX']) & np.isfinite(d['TIME'])
        x, y = d['TIME'][q], d['PDCSAP_FLUX'][q]; t.append(x); f.append(y / np.nanmedian(y))
    return np.concatenate(t), np.concatenate(f)

def detrend(t, f, mask, w=2.0):
    """Running median over +-w days, ignoring masked (in-eclipse) points."""
    out = np.empty_like(f)
    for i, ti in enumerate(t):
        s = (np.abs(t - ti) < w) & ~mask
        out[i] = np.median(f[s]) if s.sum() > 10 else np.nan
    return f / out

def kepler_E(M, e):
    E = M.copy()
    for _ in range(60): E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    return E

def conj_times(P, Tp, e, w_deg):
    """Times (JD) of the two conjunctions: true anomaly f = 90 - w and 270 - w."""
    out = []
    for f0 in (90 - w_deg, 270 - w_deg):
        f = np.radians(f0) % (2 * np.pi)
        E = 2 * np.arctan2(np.sqrt(1 - e) * np.sin(f / 2), np.sqrt(1 + e) * np.cos(f / 2))
        M = (E - e * np.sin(E)) % (2 * np.pi)
        out.append(Tp + M / (2 * np.pi) * P)
    return out

rng = np.random.default_rng(0); rows = []
fig, axes = plt.subplots(3, 3, figsize=(15, 11))
for j, (kic, name) in enumerate(T.items()):
    k = koi[koi.kepid == kic].iloc[0]; o = orb[orb.source_id == sid[kic]].iloc[0]
    P, T0, dur = k.koi_period, k.koi_time0bk, k.koi_duration / 24
    t, f = load(kic)
    ph = ((t - T0) / P + 0.5) % 1 - 0.5
    intr = np.abs(ph * P) < 1.0 * dur
    fd = detrend(t, f, np.abs(ph * P) < 1.5 * dur)
    oot = np.nanstd(fd[~intr & np.isfinite(fd)])
    # individual transits
    n = np.round((t - T0) / P).astype(int); ev = []
    for ni in np.unique(n[intr]):
        s = intr & (n == ni) & (np.abs(ph * P) < 0.5 * dur) & np.isfinite(fd)
        if s.sum() >= 2: ev.append((ni, 1e6 * (1 - np.nanmean(fd[s])), 1e6 * oot / np.sqrt(s.sum()), s.sum()))
    ev = pd.DataFrame(ev, columns=['epoch', 'depth_ppm', 'err_ppm', 'npts'])
    odd, even = ev[ev.epoch % 2 == 1], ev[ev.epoch % 2 == 0]
    wavg = lambda d: (np.average(d.depth_ppm, weights=1 / d.err_ppm**2), 1 / np.sqrt((1 / d.err_ppm**2).sum())) if len(d) else (np.nan, np.nan)
    (do, eo), (de, ee) = wavg(odd), wavg(even)
    # Gaia conjunctions, Monte Carlo over Gaia errors (no correlations available here: approximate)
    Tp = REF + o.t_periastron
    sims = []
    for _ in range(4000):
        e_ = np.clip(rng.normal(o.eccentricity, o.eccentricity_error), 0, 0.95)
        w_ = rng.normal(o.arg_periastron, o.arg_periastron_error); tp_ = rng.normal(Tp, o.t_periastron_error)
        sims.append(conj_times(P, tp_, e_, w_))  # Kepler P: Gaia P agrees within 1 sigma and is less precise
    sims = np.array(sims)
    T0jd = T0 + BKJD0
    res = []
    for c in (0, 1):
        dphase = (((sims[:, c] - T0jd) / P + 0.5) % 1 - 0.5) * P     # offset of conjunction from nearest Kepler transit, days
        res.append((np.median(dphase), np.std(dphase)))
    # which conjunction matches the transit, and where the other one falls in Kepler phase
    best = int(np.argmin([abs(r[0]) / r[1] for r in res])); other = 1 - best
    sec_phase = (((np.median(sims[:, other]) - T0jd) / P) % 1)
    sec_sig = (np.std(sims[:, other]) / P)
    # secondary search: box of the transit duration (scaled for eccentricity unknown -> use 0.5x..2x) at every phase
    phs = ((t - T0) / P) % 1; good = np.isfinite(fd)
    grid = np.linspace(0, 1, 2000, endpoint=False); best_sec = []
    for scale in (0.5, 1, 2):
        hw = scale * dur / P / 2; dep = []
        for g in grid:
            s = good & (np.abs(((phs - g + 0.5) % 1) - 0.5) < hw)
            dep.append(1e6 * (1 - np.mean(fd[s])) if s.sum() > 3 else np.nan)
        best_sec.append(np.array(dep))
    dep1 = best_sec[1]; dep1[np.abs(((grid + 0.5) % 1) - 0.5) < 2 * dur / P] = np.nan
    s_at = good & (np.abs(((phs - sec_phase + 0.5) % 1) - 0.5) < max(dur / P / 2, 3 * sec_sig))
    sec_depth_pred = 1e6 * (1 - np.mean(fd[s_at])) if s_at.sum() > 3 else np.nan
    scat = np.nanstd(dep1)
    rows.append(dict(koi=name, kic=kic, n_transits=len(ev), depth_ppm=round(np.average(ev.depth_ppm, weights=1/ev.err_ppm**2), 1),
        oot_scatter_ppm=round(1e6 * oot), odd_ppm=f'{do:.0f}±{eo:.0f}', even_ppm=f'{de:.0f}±{ee:.0f}',
        odd_even_sigma=round(abs(do - de) / np.hypot(eo, ee), 2) if len(odd) and len(even) else np.nan,
        conj1_offset_d=f'{res[0][0]:+.1f}±{res[0][1]:.1f}', conj2_offset_d=f'{res[1][0]:+.1f}±{res[1][1]:.1f}',
        matched_conj_sigma=round(abs(res[best][0]) / res[best][1], 2), other_conj_kepler_phase=round(sec_phase, 3),
        other_conj_phase_sigma=round(sec_sig, 3), depth_in_other_conj_window_ppm=round(sec_depth_pred, 1),
        phase_scan_max_dip_ppm=round(np.nanmax(dep1), 1), phase_scan_max_dip_phase=round(grid[np.nanargmax(dep1)], 3),
        phase_scan_scatter_ppm=round(scat, 1)))
    ev.to_csv(f'data/transits_{kic}.csv', index=False)
    # plots: folded transit, per-transit depths, phase scan
    a = axes[j, 0]; s = np.abs(ph * P) < 3 * dur
    a.plot(ph[s] * P * 24, fd[s], '.', ms=2, color='0.6')
    b = np.linspace(-3 * dur * 24, 3 * dur * 24, 60); idx = np.digitize(ph[s] * P * 24, b)
    a.plot([(b[i-1] + b[i]) / 2 for i in range(1, len(b))], [np.nanmedian(fd[s][idx == i]) if (idx == i).sum() else np.nan for i in range(1, len(b))], 'k.-')
    a.set_title(f'{name} (KIC {kic}) folded, P={P:.3f} d'); a.set_xlabel('hours from mid-transit'); a.set_ylabel('relative flux')
    a = axes[j, 1]; a.errorbar(ev.epoch, ev.depth_ppm, ev.err_ppm, fmt='o'); a.set_title('depth of each transit'); a.set_xlabel('epoch'); a.set_ylabel('ppm')
    a = axes[j, 2]; a.plot(grid, dep1, lw=0.7); a.axvline(sec_phase, color='r', ls='--', label='other Gaia conjunction')
    a.axvspan(sec_phase - 2 * sec_sig, sec_phase + 2 * sec_sig, color='r', alpha=0.15); a.legend(fontsize=8)
    a.set_title('box-dip depth at every phase (transit masked)'); a.set_xlabel('Kepler phase'); a.set_ylabel('ppm')
plt.tight_layout(); plt.savefig('fig_lightcurves.png', dpi=110)
R = pd.DataFrame(rows); R.to_csv('data/lightcurve_tests.csv', index=False); print(R.T.to_string())
