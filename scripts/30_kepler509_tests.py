"""Kepler-509: (1) full Monte Carlo of the Gaia DR4 SB1 orbit vs the four TRES RVs (offset free); (2) Kepler photometry folded on the
Gaia period: a >=17 M_J companion at 2.44 d should produce ellipsoidal + beaming signals of tens of ppm."""
import sys, glob, numpy as np, pandas as pd
from astropy.io import fits
sys.path.insert(0, 'scripts'); from tap import tap_query, GAIA
g = tap_query(GAIA, 'select period, period_error, eccentricity, eccentricity_error, arg_periastron, arg_periastron_error, t_periastron, t_periastron_error, '
                    'semi_amplitude_primary, semi_amplitude_primary_error from gaiadr4.nss_two_body_orbit where source_id = 2129495057954829952').iloc[0]
R = pd.read_csv('data/kepler509_rv.csv'); T = R[R.instrument == 'TRES']; t = T.bjd.values; y = T.rv_rel.values
SIG = 0.30   # km/s per TRES epoch (split-half scatter suggests ~0.2; 0.3 is conservative)
def rv(t, P, e, w, tp, K):
    M = 2 * np.pi * (t - (tp + 2457936.875)) / P; E = M.copy()
    for _ in range(60): E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    f = 2 * np.arctan2(np.sqrt(1 + e) * np.sin(E / 2), np.sqrt(1 - e) * np.cos(E / 2))
    return K * (np.cos(np.radians(w) + f) + e * np.cos(np.radians(w)))
rng = np.random.default_rng(3); chi = []; N = 20000
for _ in range(N):
    p = (rng.normal(g.period, g.period_error), np.clip(rng.normal(g.eccentricity, g.eccentricity_error), 0, .95), rng.normal(g.arg_periastron, g.arg_periastron_error),
         rng.normal(g.t_periastron, g.t_periastron_error), max(rng.normal(g.semi_amplitude_primary, g.semi_amplitude_primary_error), 0))
    m = rv(t, *p); off = np.mean(y - m); chi.append(np.sum((y - m - off)**2) / SIG**2)
chi = np.array(chi); chi0 = np.sum((y - y.mean())**2) / SIG**2
from scipy.stats import chi2
print(f'constant star: chi2 = {chi0:.2f} (3 dof, p = {chi2.sf(chi0, 3):.2f})')
print(f'Gaia orbit (all elements drawn from their errors): median chi2 = {np.median(chi):.1f}; fraction of draws with p > 0.05: {(chi2.sf(chi, 3) > .05).mean():.3f}; '
      f'with p > 0.01: {(chi2.sf(chi, 3) > .01).mean():.3f}')
for s in (0.2, 0.5):
    c = chi * SIG**2 / s**2; print(f'  if per-epoch error were {s} km/s: fraction of draws with p > 0.05: {(chi2.sf(c, 3) > .05).mean():.3f}')
# (2) Kepler photometry
tt, ff = [], []
for fn in sorted(glob.glob('data/kepler_lc/011133306/*llc.fits')):
    d = fits.getdata(fn, 1); q = (d['SAP_QUALITY'] == 0) & np.isfinite(d['PDCSAP_FLUX'])
    x, z = d['TIME'][q], d['PDCSAP_FLUX'][q] / np.nanmedian(d['PDCSAP_FLUX'][q])
    # remove slow variability: 2-day running median (kept longer than the 2.44 d period would erase it; use 5 d instead)
    s = pd.Series(z).rolling(240, center=True, min_periods=50).median().values      # ~5 d at 29.4 min cadence
    tt.append(x); ff.append(z / s - 1)
t2, f2 = np.concatenate(tt) + 2454833, np.concatenate(ff)
# mask the 41.7 d transits of Kepler-509 b
koi = pd.read_csv('data/koi_cumulative.csv'); k = koi[koi.kepid == 11133306].iloc[0]
ph_tr = ((t2 - (k.koi_time0bk + 2454833)) / k.koi_period + .5) % 1 - .5
ok = np.isfinite(f2) & (abs(ph_tr * k.koi_period) > 0.4)
t2, f2 = t2[ok], f2[ok]; f2 = np.clip(f2, -5 * np.std(f2), 5 * np.std(f2))
from astropy.timeseries import LombScargle
fr = np.linspace(1 / 3.0, 1 / 1.0, 60000); pw = LombScargle(t2, f2).power(fr)
def amp_at(P):
    ph = 2 * np.pi * t2 / P; A = np.vstack([np.ones_like(ph), np.sin(ph), np.cos(ph), np.sin(2 * ph), np.cos(2 * ph)]).T
    c, res, *_ = np.linalg.lstsq(A, f2, rcond=None); s = np.std(f2 - A @ c) / np.sqrt(len(f2) / 2)
    return np.hypot(c[1], c[2]) * 1e6, np.hypot(c[3], c[4]) * 1e6, s * 1e6
Pg = g.period
a1, a2, s = amp_at(Pg); print(f'Kepler at Gaia period {Pg:.5f} d: amplitude at P = {a1:.1f} ppm, at P/2 = {a2:.1f} ppm (white-noise error ~{s:.1f} ppm)')
# Gaia period is uncertain over the Kepler baseline only through Pe; scan +-5 sigma
best = max((amp_at(P) for P in np.linspace(Pg - 5 * g.period_error, Pg + 5 * g.period_error, 41)), key=lambda x: x[1])
print(f'max P/2 amplitude within +-5 sigma of Gaia period: {best[1]:.1f} ppm')
# empirical noise: amplitudes at random nearby periods
rnd = [amp_at(P) for P in rng.uniform(1.5, 3.5, 300)]; r1 = np.array([x[0] for x in rnd]); r2 = np.array([x[1] for x in rnd])
print(f'random periods 1.5-3.5 d: P amplitude 95th pct {np.percentile(r1, 95):.1f} ppm, P/2 amplitude 95th pct {np.percentile(r2, 95):.1f} ppm')
# expected signals for the minimum companion mass
G, Ms, Rs = 6.674e-11, 1.989e30, 6.957e8; M1, R1 = 1.034, 1.171
a = (G * M1 * Ms * (Pg * 86400)**2 / (4 * np.pi**2))**(1 / 3) / Rs
q = 0.0166 / M1
print(f'a/R1 = {a / R1:.2f}; expected ellipsoidal (P/2) ~ {1.0 * q * (R1 / a)**3 * 1e6:.0f}-{1.5 * q * (R1 / a)**3 * 1e6:.0f} ppm (times sin^2 i, larger near periastron for e = 0.54); '
      f'beaming (P) ~ {4 * g.semi_amplitude_primary / 3e5 * 1e6:.0f} ppm')
print('Lomb-Scargle strongest peaks 1-3 d:', [(round(1 / fr[j], 4), round(pw[j], 5)) for j in np.argsort(pw)[::-1][:5]])
# injection-recovery through the same detrending: add the expected beaming (P) and ellipsoidal (P/2) signals to the raw PDCSAP flux
tt, ff = [], []
for fn in sorted(glob.glob('data/kepler_lc/011133306/*llc.fits')):
    d = fits.getdata(fn, 1); q = (d['SAP_QUALITY'] == 0) & np.isfinite(d['PDCSAP_FLUX'])
    x = d['TIME'][q]; z = d['PDCSAP_FLUX'][q] / np.nanmedian(d['PDCSAP_FLUX'][q])
    ph = 2 * np.pi * (x + 2454833) / Pg; z = z * (1 + 39e-6 * np.sin(ph) + 56e-6 * np.cos(2 * ph))
    s = pd.Series(z).rolling(240, center=True, min_periods=50).median().values; tt.append(x); ff.append(z / s - 1)
t2i, f2i = np.concatenate(tt) + 2454833, np.concatenate(ff)
ok = np.isfinite(f2i) & (abs((((t2i - (k.koi_time0bk + 2454833)) / k.koi_period + .5) % 1 - .5) * k.koi_period) > 0.4)
t2, f2 = t2i[ok], np.clip(f2i[ok], -5 * np.std(f2i[ok]), 5 * np.std(f2i[ok]))
a1, a2, s = amp_at(Pg); print(f'injection (39 ppm at P, 56 ppm at P/2) recovered: {a1:.1f} ppm at P, {a2:.1f} ppm at P/2')
