"""Dip-shape test: is each Kepler dip better described by
  (A) OCCULTATION: the companion (radius k R1, flux fraction F2, linear limb darkening uM) disappears behind the primary, or
  (B) TRANSIT: a dark body (radius k R1) crosses the limb-darkened primary (any impact parameter, grazing allowed)?
Occultations have a flat bottom; transits have a bottom curved by the primary's limb darkening (or a V if grazing).
Both models: straight-line sky motion over the dip, z(t) = sqrt(b^2 + ((t - tc)/tau)^2) in primary radii;
per-event mid-times free; 29.4-min Kepler integration supersampled; per-event quadratic detrending on out-of-dip data.
Transit fitted twice: limb darkening fixed at rough Kepler-band values for the star, and limb darkening free.
Controls: two confirmed planets in multi-planet systems (Kepler-11 g, Kepler-1662 c) should prefer TRANSIT."""
import glob, sys, numpy as np, pandas as pd
from astropy.io import fits
from scipy.optimize import least_squares
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

NR = 300; R = (np.arange(NR) + 0.5) / NR; DR = 1 / NR
def lam(z, p, u1, u2=0.0):
    """Fraction of a limb-darkened unit disk's flux blocked by an opaque disk of radius p at centre distance z (vectorised over z)."""
    mu = np.sqrt(1 - R**2); I = (1 - u1 * (1 - mu) - u2 * (1 - mu)**2) * 2 * np.pi * R * DR
    z = np.asarray(z)[:, None]
    with np.errstate(divide='ignore', invalid='ignore'):
        c = (R[None, :]**2 + z**2 - p**2) / (2 * R[None, :] * z)
        frac = np.arccos(np.clip(c, -1, 1)) / np.pi
    frac = np.where(z < 1e-9, (R[None, :] < p).astype(float), frac)
    return (frac * I).sum(1) / I.sum()

SUB = (np.arange(9) - 4) / 9 * (29.4244 / 60 / 24)
def model(theta, kind, t, ev_id, nev, ld):
    tc = theta[:nev]; b, ltau, k = theta[nev:nev + 3]; tau = np.exp(ltau)
    tt = (t[:, None] + SUB[None, :]) - tc[ev_id][:, None]
    z = np.sqrt(b**2 + (tt / tau)**2).ravel()
    if kind == 'occultation':
        F2, uM = theta[nev + 3:nev + 5]
        f = 1 - F2 * lam(z / k, 1 / k, uM)
    else:
        u1, u2 = (theta[nev + 3], theta[nev + 4]) if kind == 'transit_freeLD' else ld
        f = 1 - lam(z, k, u1, u2)
    return f.reshape(tt.shape).mean(1)

def load(kic):
    t, f = [], []
    for fn in sorted(glob.glob(f'data/kepler_lc/{kic:09d}/*llc.fits')):
        d = fits.getdata(fn, 1); q = (d['SAP_QUALITY'] == 0) & np.isfinite(d['PDCSAP_FLUX']) & np.isfinite(d['TIME'])
        t.append(d['TIME'][q]); f.append(d['PDCSAP_FLUX'][q] / np.nanmedian(d['PDCSAP_FLUX'][q]))
    return np.concatenate(t), np.concatenate(f)

def prepare(kic, P, t0, T14h):
    t, f = load(kic); dur = T14h / 24; half = max(1.0, 2.5 * dur)
    T, F, E, ID, tcs = [], [], [], [], []
    for n in range(int((t.min() - t0) / P) - 1, int((t.max() - t0) / P) + 2):
        tc = t0 + n * P; m = np.abs(t - tc) < half
        if m.sum() < 20: continue
        oot = m & (np.abs(t - tc) > 0.75 * dur); inn = m & (np.abs(t - tc) < 0.4 * dur)
        if oot.sum() < 15 or inn.sum() < 2: continue
        c = np.polyfit(t[oot] - tc, f[oot], 2); fd = f[m] / np.polyval(c, t[m] - tc)
        s = np.std(f[oot] / np.polyval(c, t[oot] - tc))
        T.append(t[m]); F.append(fd); E.append(np.full(m.sum(), s)); ID.append(np.full(m.sum(), len(tcs))); tcs.append(tc)
    return np.concatenate(T), np.concatenate(F), np.concatenate(E), np.concatenate(ID).astype(int), np.array(tcs)

def fit(kind, t, f, e, ev, tcs, T14h, depth, ld, rng):
    nev = len(tcs); best = None
    tau0 = T14h / 24 / 2
    for trial in range(14):
        b0 = rng.uniform(0, 1.3); k0 = np.exp(rng.uniform(np.log(0.02), np.log(0.5)))
        x0 = list(tcs + rng.normal(0, 0.005, nev)) + [b0, np.log(tau0 * rng.uniform(0.4, 1.5)), k0]
        lo = list(tcs - 0.1) + [0, np.log(0.01), 0.005]; hi = list(tcs + 0.1) + [2.5, np.log(5), 0.95]
        if kind == 'occultation': x0 += [min(0.2, depth * rng.uniform(1, 2)), rng.uniform(0.2, 0.8)]; lo += [1e-5, 0]; hi += [0.3, 1]
        if kind == 'transit_freeLD': x0 += [rng.uniform(0.1, 0.6), rng.uniform(0, 0.3)]; lo += [0, -0.3]; hi += [1, 1]
        x0 = np.clip(x0, np.array(lo) + 1e-6, np.array(hi) - 1e-6)
        try:
            r = least_squares(lambda th: (f - model(th, kind, t, ev, nev, ld)) / e, x0, bounds=(lo, hi), x_scale='jac', max_nfev=3000)
        except Exception as ex:
            continue
        if best is None or r.cost < best.cost: best = r
    return best

TARGETS = [('KOI-2677', 9958387, 'K02677.01', (0.31, 0.30)), ('KOI-5833', 10850327, 'K05833.01', (0.32, 0.29)),
           ('Kepler-11 g (control)', 6541920, 'K00157.05', (0.40, 0.26)), ('Kepler-1662 c (control)', 10005758, 'K01783.02', (0.36, 0.27))]
koi = pd.read_csv('data/koi_cumulative.csv').set_index('kepoi_name')
rng = np.random.default_rng(5); rows = []; figdata = []
only = sys.argv[1:] or [x[0] for x in TARGETS]
for name, kic, kn, ld in TARGETS:
    if name not in only: continue
    k = koi.loc[kn]; t, f, e, ev, tcs = prepare(kic, k.koi_period, k.koi_time0bk, k.koi_duration)
    res = {}
    for kind in ['occultation', 'transit_fixedLD', 'transit_freeLD']:
        r = fit(kind, t, f, e, ev, tcs, k.koi_duration, k.koi_depth * 1e-6, ld, rng)
        npar = len(r.x); chi2 = 2 * r.cost; res[kind] = (r, chi2, npar)
        nev = len(tcs); b, ltau, kk = r.x[nev:nev + 3]
        extra = dict(F2=r.x[nev + 3], uM=r.x[nev + 4]) if kind == 'occultation' else (dict(u1=r.x[nev + 3], u2=r.x[nev + 4]) if kind == 'transit_freeLD' else {})
        rows.append(dict(target=name, model=kind, n_events=nev, n_points=len(t), chi2=round(chi2, 1), n_par=npar,
                         BIC=round(chi2 + npar * np.log(len(t)), 1), b=round(b, 3), k=round(kk, 4), tau_h=round(np.exp(ltau) * 24, 2),
                         **{kk_: round(v, 4) for kk_, v in extra.items()}))
        print(rows[-1], flush=True)
    figdata.append((name, t, f, e, ev, tcs, ld, res))
out = pd.DataFrame(rows); fn = 'data/shape_test.csv'
try: old = pd.read_csv(fn); out = pd.concat([old[~old.target.isin(out.target)], out])
except FileNotFoundError: pass
out.to_csv(fn, index=False)

# figure: stacked dip (each event re-centred on its fitted mid-time), models, residuals
for name, t, f, e, ev, tcs, ld, res in figdata:
    nev = len(tcs); ro = res['occultation'][0]; rt = res['transit_freeLD'][0]
    dt_o = (t - ro.x[:nev][ev]) * 24
    fig, ax = plt.subplots(2, 1, figsize=(7, 6), dpi=150, sharex=True, gridspec_kw=dict(height_ratios=[2, 1]))
    bins = np.arange(-30, 30.1, 1.0); idx = np.digitize(dt_o, bins)
    xb = 0.5 * (bins[1:] + bins[:-1]); fb = np.array([np.mean(f[idx == j]) if (idx == j).sum() > 2 else np.nan for j in range(1, len(bins))])
    eb = np.array([np.std(f[idx == j]) / np.sqrt((idx == j).sum()) if (idx == j).sum() > 2 else np.nan for j in range(1, len(bins))])
    ax[0].errorbar(xb, (fb - 1) * 1e6, eb * 1e6, fmt='o', c='k', ms=3, label='Kepler data (1-h bins, all dips stacked)')
    for kind, c, lab in [('occultation', 'C3', 'A: red dwarf hidden behind star (flat bottom)'), ('transit_freeLD', 'C0', 'B: body passes in front of star')]:
        r = res[kind][0]; tt = np.linspace(-30, 30, 600) / 24
        th = r.x.copy(); th[:nev] = 0; mm = model(th, kind, tt, np.zeros(len(tt), int), nev, ld)
        ax[0].plot(tt * 24, (mm - 1) * 1e6, c=c, lw=1.5, label=f'{lab}: chi2 = {res[kind][1]:.0f}')
        mres = f - model(r.x, kind, t, ev, nev, ld); idr = np.digitize((t - r.x[:nev][ev]) * 24, bins)
        ax[1].plot(xb, [np.mean(mres[idr == j]) * 1e6 if (idr == j).sum() > 2 else np.nan for j in range(1, len(bins))], 'o-', c=c, ms=3)
    ax[1].axhline(0, c='k', lw=.5); ax[0].set(ylabel='brightness change (ppm)', title=f'{name}: dip shape, two physical models')
    ax[1].set(xlabel='hours from mid-dip', ylabel='data minus model (ppm)'); ax[0].legend(fontsize=7)
    plt.tight_layout(); plt.savefig(f'fig_shape_{name.split()[0].replace("-", "").lower()}.png'); plt.close()
print(pd.read_csv(fn).to_string(index=False))
