"""Joint model of the Kepler light curve and the Gaia DR4 orbits for KOI-2677 and KOI-5833.

Two hypotheses, same parameters, same priors:
  OCC: the Kepler dip is the M-dwarf companion passing BEHIND the primary (conjunction omega + f = 270 deg, primary's omega);
  TR : the Kepler dip is the companion passing IN FRONT of the primary (omega + f = 90 deg).
Parameters: P, T_dip (BJD of the conjunction producing the dip), sqrt(e)cos(w), sqrt(e)sin(w), cos i, M1, M2, R1, R2/M2, ln F2, uM.
Likelihood:
  * Kepler PDCSAP data around every dip (per-event quadratic detrending as in script 20), with sky separation from the full Keplerian
    orbit (not a straight line), 29.4-min integration supersampled x5;
  * Gaia DR4 RVS orbit (P, K, e, omega, Tp) and astrometric orbit (P, e, omega mod 180, Tp, |cos i|, a0 via parallax and the
    companion's light share), each as independent Gaussians (published correlations are not used);
  * the other conjunction: the depth predicted there is compared with a box-depth scan of the Kepler data at that phase.
Priors: M1, R1 Gaussian (catalog spread); R2 = M2 x N(1, 0.1) (M-dwarf mass-radius); F2 (companion/primary flux, Kepler band)
log-normal about a blackbody estimate from M2 (sigma = ln 2.5); M2 uniform 0.05-1.0; uM uniform 0.2-0.9.
Outputs: data/joint_model_<name>_<hyp>.npz (chains), data/joint_model_summary.csv."""
import sys, numpy as np, pandas as pd, emcee, time
exec(open('scripts/20_shape_test.py').read().split('TARGETS = ')[0].replace('NR = 300', 'NR = 120'))
G, Msun, Rsun, AU, day = 6.674e-11, 1.989e30, 6.957e8, 1.495978707e11, 86400.0
REF = 2457936.875
h, c, kB = 6.626e-34, 2.998e8, 1.381e-23; lamK = np.linspace(430e-9, 890e-9, 200)
bb = lambda T: np.trapezoid(1 / (lamK**5 * (np.exp(h * c / (lamK * kB * T)) - 1)), lamK)
Tm = lambda m: 3000 + 1500 * (m - 0.1) / 0.5

S = {'KOI-2677': dict(kic=9958387, kn='K02677.01', sid='2128520920714120192', ld=(0.31, 0.30), M1=(1.16, 0.10), R1=(1.77, 0.15), T1=5700, plx=0.9090),
     'KOI-5833': dict(kic=10850327, kn='K05833.01', sid='2131133948754549376', ld=(0.32, 0.29), M1=(1.07, 0.10), R1=(1.58, 0.15), T1=6100, plx=1.3104)}
rv = pd.read_csv('data/other_obs/gaia_dr4_rvs_two_body_orbit.csv', dtype={'SOURCE_ID': str}).set_index('SOURCE_ID')
ast = pd.read_csv('data/three_orbits.csv', dtype={'source_id': str}).set_index('source_id')
koi = pd.read_csv('data/koi_cumulative.csv').set_index('kepoi_name')
SUB5 = (np.arange(5) - 2) / 5 * (29.4244 / 60 / 24)

def kepler_E(M, e):
    E = M + e * np.sin(M)
    for _ in range(30): E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    return E
def M_of_f(f, e):
    E = 2 * np.arctan2(np.sqrt(1 - e) * np.sin(f / 2), np.sqrt(1 + e) * np.cos(f / 2)); return E - e * np.sin(E)
def wrap(x, P): return (x + P / 2) % P - P / 2

class System:
    def __init__(self, name):
        s = S[name]; self.s = s; k = koi.loc[s['kn']]
        self.P0, self.T00 = k.koi_period, k.koi_time0bk + 2454833
        t, f, e, ev, tcs = prepare(s['kic'], k.koi_period, k.koi_time0bk, k.koi_duration)
        self.t, self.f, self.e = t + 2454833, f, e
        self.rv = rv.loc[s['sid']]; self.ast = ast.loc[s['sid']]
        # box-depth scan for the other conjunction: depth of a 8-h box at each phase (relative to the dip), all events combined
        tt, ff = load(s['kic']); tt = tt + 2454833; ph = ((tt - self.T00) / self.P0) % 1
        grid = np.arange(0, 1, 0.0025); w = 4 / 24 / self.P0; d_, e_ = [], []
        sm = pd.Series(ff).rolling(97, center=True, min_periods=20).median().values; r = ff / sm - 1
        sig = np.nanstd(r)
        for g in grid:
            m = np.abs(((ph - g + .5) % 1) - .5) < w
            d_.append(-np.nanmean(r[m]) if m.sum() > 5 else 0); e_.append(sig / np.sqrt(max(m.sum(), 1)) * 2 if m.sum() > 5 else 1)
        self.scan = (grid, np.array(d_), np.array(e_))

    def geometry(self, th):
        P, Td, sc, ss, ci, M1, M2, R1, r2, lnF2, uM = th
        e = sc**2 + ss**2; w = np.arctan2(ss, sc); i = np.arccos(ci); R2 = r2 * M2
        a = (G * (M1 + M2) * Msun * (P * day)**2 / (4 * np.pi**2))**(1 / 3) / Rsun   # R_sun
        return P, Td, e, w, i, M1, M2, R1, R2, np.exp(lnF2), uM, a

    def flux(self, th, hyp, t):
        P, Td, e, w, i, M1, M2, R1, R2, F2, uM, a = self.geometry(th)
        fc = (1.5 * np.pi if hyp == 'OCC' else 0.5 * np.pi) - w
        Tp = Td - M_of_f(fc, e) / (2 * np.pi) * P
        tt = (t[:, None] + SUB5[None, :]).ravel()
        f = 2 * np.arctan2(np.sqrt(1 + e) * np.sin(kepler_E(2 * np.pi * (tt - Tp) / P, e) / 2), np.sqrt(1 - e) * np.cos(kepler_E(2 * np.pi * (tt - Tp) / P, e) / 2))
        r = a * (1 - e**2) / (1 + e * np.cos(f)); s = np.sin(w + f)
        d = r * np.sqrt(np.clip(1 - s**2 * np.sin(i)**2, 0, None)) / R1; k = R2 / R1
        out = np.ones_like(d); near = (d < 1 + k + 0.02) & ((s < 0) if hyp == 'OCC' else (s > 0))   # right conjunction only
        if near.any():
            if hyp == 'OCC': out[near] = 1 - F2 * lam(d[near] / k, 1 / k, uM) / (1 + F2)
            else: out[near] = 1 - lam(d[near], k, *self.s['ld']) / (1 + F2)
        return out.reshape(-1, 5).mean(1), Tp

    def other_event(self, th, hyp):
        """Depth and phase (relative to the dip) of the event at the other conjunction."""
        P, Td, e, w, i, M1, M2, R1, R2, F2, uM, a = self.geometry(th)
        fd = (1.5 * np.pi if hyp == 'OCC' else 0.5 * np.pi) - w; fo = fd + np.pi
        dph = ((M_of_f(fo, e) - M_of_f(fd, e)) / (2 * np.pi)) % 1
        r = a * (1 - e**2) / (1 + e * np.cos(fo)); b = r * np.cos(i) / R1; k = R2 / R1
        if hyp == 'OCC': dep = lam(np.array([abs(b)]), k, *self.s['ld'])[0] / (1 + F2)      # companion transits primary
        else: dep = F2 * lam(np.array([abs(b) / k]), 1 / k, uM)[0] / (1 + F2)               # companion occulted
        return dph, dep, b

    def gaia_terms(self, th, hyp, Tp):
        P, Td, e, w, i, M1, M2, R1, R2, F2, uM, a = self.geometry(th)
        q = self.rv; A = self.ast; chi = {}
        K = (2 * np.pi * G * Msun / (P * day))**(1 / 3) * M2 * np.sin(i) / (M1 + M2)**(2 / 3) / np.sqrt(1 - e**2) / 1e3
        wd = np.degrees(w) % 360
        chi['rv_P'] = ((P - q.period) / q.period_error)**2
        chi['rv_K'] = ((K - q.semi_amplitude_primary) / q.semi_amplitude_primary_error)**2
        chi['rv_e'] = ((e - q.eccentricity) / q.eccentricity_error)**2
        chi['rv_w'] = (((wd - q.arg_periastron + 180) % 360 - 180) / q.arg_periastron_error)**2
        chi['rv_Tp'] = (wrap(Tp - REF - q.t_periastron, P) / q.t_periastron_error)**2
        chi['ast_P'] = ((P - A.period) / A.period_error)**2
        chi['ast_e'] = ((e - A.eccentricity) / A.eccentricity_error)**2
        chi['ast_w'] = (((wd - A.arg_periastron + 90) % 180 - 90) / A.arg_periastron_error)**2      # 180-deg ambiguity
        chi['ast_Tp'] = (wrap(Tp - REF - A.t_periastron, P) / A.t_periastron_error)**2
        chi['ast_i'] = ((abs(np.cos(i)) - abs(np.cos(np.radians(A.inclination)))) / (np.radians(A.inclination_error)))**2
        a0 = a * Rsun / AU * (M2 / (M1 + M2) - F2 / (1 + F2)) * self.s['plx']
        chi['ast_a0'] = ((a0 - A.semi_major_axis) / A.semi_major_axis_error)**2
        return chi, K, a0

    def logprior(self, th):
        P, Td, sc, ss, ci, M1, M2, R1, r2, lnF2, uM = th
        e = sc**2 + ss**2
        if not (0 <= e < 0.95 and 0 <= ci < 0.2 and 0.05 < M2 < 1.0 and 0.5 < M1 < 2 and 0.8 < R1 < 3 and 0.5 < r2 < 1.6 and 0.2 < uM < 0.9
                and abs(P - self.P0) < 0.05 and abs(Td - self.T00) < 0.3): return -np.inf
        m1, sm1 = self.s['M1']; rr, srr = self.s['R1']
        F2bb = bb(Tm(M2)) * (r2 * M2)**2 / (bb(self.s['T1']) * R1**2)
        return -0.5 * (((M1 - m1) / sm1)**2 + ((R1 - rr) / srr)**2 + ((r2 - 1) / 0.1)**2 + ((lnF2 - np.log(F2bb)) / np.log(2.5))**2)

    def loglike(self, th, hyp, parts=False):
        lp = self.logprior(th)
        if not np.isfinite(lp): return (-np.inf, None) if parts else -np.inf
        m, Tp = self.flux(th, hyp, self.t)
        chi_lc = np.sum(((self.f - m) / self.e)**2)
        chi, K, a0 = self.gaia_terms(th, hyp, Tp)
        dph, dep, b = self.other_event(th, hyp)
        g, dd, ee = self.scan; j = int(round(dph / 0.0025)) % len(g)
        chi['other_event'] = ((dep - dd[j]) / ee[j])**2
        tot = lp - 0.5 * (chi_lc + sum(chi.values()))
        if parts: return tot, dict(chi_lc=chi_lc, **chi, K=K, a0=a0, other_depth_ppm=dep * 1e6, other_phase=dph, b_other=b, Tp=Tp)
        return tot

def start(sysm, hyp, rng, ntop=8):
    """Broad random search (e, omega, M2, F2, cos i free over wide ranges), then Nelder-Mead + Powell from the best 8 points."""
    from scipy.optimize import minimize
    cand = []
    for _ in range(6000):
        e0 = rng.uniform(0, 0.8); w0 = rng.uniform(0, 2 * np.pi)
        th = np.array([sysm.P0 + rng.normal(0, 0.002), sysm.T00 + rng.normal(0, 0.005), np.sqrt(e0) * np.cos(w0), np.sqrt(e0) * np.sin(w0),
                       abs(rng.normal(0, 0.01)), sysm.s['M1'][0] + rng.normal(0, .05), rng.uniform(0.08, 0.8), sysm.s['R1'][0] + rng.normal(0, .1),
                       rng.uniform(0.8, 1.2), np.log(rng.uniform(2e-4, 4e-3)), rng.uniform(0.3, 0.8)])
        L = sysm.loglike(th, hyp)
        if np.isfinite(L): cand.append((L, th))
    cand.sort(key=lambda x: -x[0]); best = (-np.inf, None)
    for L, th in cand[:ntop]:
        x = th
        for meth in ('Nelder-Mead', 'Powell', 'Nelder-Mead'):
            r = minimize(lambda z: -sysm.loglike(z, hyp), x, method=meth, options=dict(maxiter=6000, maxfev=6000, xtol=1e-7, ftol=1e-4) if meth == 'Powell'
                         else dict(maxiter=6000, maxfev=6000, xatol=1e-7, fatol=1e-4))
            if np.isfinite(r.fun): x = r.x
        L2 = sysm.loglike(x, hyp)
        if L2 > best[0]: best = (L2, x)
    return best[1], best[0]

if __name__ == '__main__':
    name, hyp = sys.argv[1], sys.argv[2]; nsteps = int(sys.argv[3]) if len(sys.argv) > 3 else 3000
    seed = int(sys.argv[4]) if len(sys.argv) > 4 else 11; ntop = int(sys.argv[5]) if len(sys.argv) > 5 else 8
    rng = np.random.default_rng(seed); sysm = System(name)
    if len(sys.argv) > 6: x0, L0 = np.load(sys.argv[6])['chain'][-1][0], np.nan
    else: x0, L0 = start(sysm, hyp, rng, ntop)
    print(name, hyp, 'start logL', round(L0, 1), flush=True)
    nw, nd = 32, len(x0)
    scale = np.array([1e-4, 1e-3, 0.01, 0.01, 1e-4, 0.01, 0.01, 0.01, 0.01, 0.05, 0.02])   # absolute, per parameter
    p0 = x0 + scale * rng.normal(size=(nw, nd)); p0[:, 4] = np.abs(p0[:, 4])
    for j in range(nw):
        while not np.isfinite(sysm.loglike(p0[j], hyp)): p0[j] = x0 + 0.3 * scale * rng.normal(size=nd); p0[j, 4] = abs(p0[j, 4])
    if len(sys.argv) > 6:                                   # resume: start walkers from the last step of an earlier chain
        p0 = np.load(sys.argv[6])['chain'][-1]
    sam = emcee.EnsembleSampler(nw, nd, sysm.loglike, args=(hyp,)); t0 = time.time()
    sam.run_mcmc(p0, nsteps, progress=False)
    ch = sam.get_chain(); lp = sam.get_log_prob()
    np.savez_compressed(f'data/joint_model_{name}_{hyp}_s{seed}' + ('_resumed' if len(sys.argv) > 6 else '') + '.npz', chain=ch, logp=lp)
    j = np.unravel_index(np.argmax(lp), lp.shape); best = ch[j]
    tot, parts = sysm.loglike(best, hyp, parts=True)
    print(name, hyp, f'done in {time.time() - t0:.0f}s; max logL {tot:.1f}; acc {np.mean(sam.acceptance_fraction):.2f}', flush=True)
    print({k: (round(v, 2) if isinstance(v, float) else v) for k, v in parts.items()}, flush=True)
