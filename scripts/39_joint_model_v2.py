"""Joint model v2: fixes to how the Gaia DR4 information enters (supersedes the Gaia terms of script 32).

What changed, and why
1. Astrometric orbit: the published 12x12 correlation matrix is used (DR4 order for solution_type Orbital:
   ra, dec, parallax, pmra, pmdec, a0, omega, Omega, i, e, P, Tp). We use the marginal 7x7 block
   (parallax, a0, omega, i, e, P, Tp) as a multivariate Gaussian; ra/dec/pm and Omega are not modelled.
   Parallax is now a free parameter (it is correlated with a0). The astrometric omega/Omega 180-deg ambiguity and
   i <-> 180-i are handled by summing the likelihood over the four equivalent solutions.
   The photocentre uses the companion's flux share in the Gaia G band (blackbody ratio G/Kepler applied to F2).
2. RVS orbit (gaiadr4.rvs_two_body_orbit): DR4 documentation (Datamodel 25.18.6) says LIA takes period, t_periastron,
   eccentricity, inclination and arg_periastron directly from a preliminary astrometric solution; only K and gamma are
   fitted to the spectra. So P, e, omega, Tp of that table are NOT independent constraints, and the small omega error says
   nothing about the 180-deg choice. Every published K is positive (all 638,966 rows have K >= 1 km/s and K >= 2 sigma),
   so the 180-deg choice is encoded by the sign of the RV curve. v1 (script 32) used P, e, omega, Tp as extra independent
   Gaussians, which double-counted the astrometry and converted the 6.8-20 deg omega error into a huge penalty for the
   flipped (transit) geometry. v2 uses only the signed K: s * K_model vs K_obs, with s = +1 if the model omega is within
   90 deg of the RVS omega, else -1.
3. Archival RVs (ExoFOP spectra, scripts 14-15) are added as a separate, optional term:
   KOI-2677: McDonald 2.7 m minus Keck/HIRES 26 d later, dRV = +8.0 km/s (sigma 1.0 incl. instrument zero points);
   KOI-5833: mean absolute RV of TRES and Keck/HIRES, 13.18 km/s, vs Gaia gamma 14.91 +- 2.27 (sigma 2.33 total).
Likelihood terms are reported separately, so the evidence can be read with or without the archival RVs and the RVS sign.
Usage: python scripts/39_joint_model_v2.py KOI-2677 OCC [nsteps] [seed]
Outputs: data/joint_v2_<name>_<hyp>_s<seed>.npz"""
import sys, numpy as np, pandas as pd, emcee, time
from scipy.special import logsumexp
sys.argv_saved = list(sys.argv); sys.argv = ['x']
exec(open('scripts/32_joint_model.py').read().split("if __name__")[0])
sys.argv = sys.argv_saved

lamG = np.linspace(330e-9, 1050e-9, 200)
bbG = lambda T: np.trapezoid(1 / (lamG**5 * (np.exp(h * c / (lamG * kB * T)) - 1)), lamG)
ORDER = ['ra', 'dec', 'parallax', 'pmra', 'pmdec', 'semi_major_axis', 'arg_periastron', 'pos_ascending_node', 'inclination',
         'eccentricity', 'period', 't_periastron']
USE = ['parallax', 'semi_major_axis', 'arg_periastron', 'inclination', 'eccentricity', 'period', 't_periastron']
FULL = pd.read_csv('data/gaia_astrometric_orbits_full_2677_5833.csv', dtype={'source_id': str}).set_index('source_id')
ARCH = {'KOI-2677': dict(kind='dRV', t1=2456498.8520604037, t2=2456524.929437877, obs=8.0, sig=1.0),
        'KOI-5833': dict(kind='abs', t=[2456864.7449656664, 2458623.920447324], obs=np.mean([13.179082121615508, 13.172584244104067]),
                         gamma=None, sig_extra=0.5)}

def corr_matrix(vec, n=12):
    v = np.array([float(x) for x in vec.strip('()').split(',')]); R = np.eye(n); k = 0
    for j in range(1, n):
        for i in range(j):
            R[i, j] = R[j, i] = v[k]; k += 1
    assert k == len(v), (k, len(v)); return R

def rv_model(t, P, Tp, e, w, K):
    E = kepler_E(2 * np.pi * (t - Tp) / P, e)
    f = 2 * np.arctan2(np.sqrt(1 + e) * np.sin(E / 2), np.sqrt(1 - e) * np.cos(E / 2))
    return K * (np.cos(w + f) + e * np.cos(w))

class System2(System):
    def __init__(self, name):
        super().__init__(name); self.name = name
        row = FULL.loc[self.s['sid']]
        R = corr_matrix(row.correlations); ix = [ORDER.index(u) for u in USE]
        sig = np.array([row[u + '_error'] for u in USE]); self.obs = np.array([row[u] for u in USE])
        self.C = R[np.ix_(ix, ix)] * np.outer(sig, sig); self.Ci = np.linalg.inv(self.C)
        assert np.all(np.linalg.eigvalsh(self.C) > 0)
        self.plx0, self.plx_err = row.parallax, row.parallax_error

    def unpack(self, th): return th[:11], th[11]

    def logprior(self, th):
        th11, plx = self.unpack(th)
        if not (0.2 < plx < 3): return -np.inf
        return System.logprior(self, th11)

    def terms(self, th, hyp):
        th11, plx = self.unpack(th)
        m, Tp = self.flux(th11, hyp, self.t)
        P, Td, e, w, i, M1, M2, R1, R2, F2, uM, a = self.geometry(th11)
        out = dict(chi_lc=np.sum(((self.f - m) / self.e)**2))
        # --- astrometric orbit, full covariance, 4 equivalent sky solutions
        T2 = Tm(M2); F2G = F2 * (bbG(T2) / bbG(self.s['T1'])) / (bb(T2) / bb(self.s['T1']))
        a0 = a * Rsun / AU * (M2 / (M1 + M2) - F2G / (1 + F2G)) * plx
        wd, idg = np.degrees(w), np.degrees(i)
        o = self.obs; ch = []
        for dw in (0, 180):
            for ii in (idg, 180 - idg):
                r = np.array([plx - o[0], a0 - o[1], (wd + dw - o[2] + 180) % 360 - 180, ii - o[3], e - o[4], P - o[5],
                              wrap(Tp - REF - o[6], P)])
                ch.append(r @ self.Ci @ r)
        ch = np.array(ch); out['chi_ast'] = -2 * (logsumexp(-0.5 * ch) - np.log(4))
        # --- RVS: signed K only
        q = self.rv
        K = (2 * np.pi * G * Msun / (P * day))**(1 / 3) * M2 * np.sin(i) / (M1 + M2)**(2 / 3) / np.sqrt(1 - e**2) / 1e3
        s = 1 if abs((wd - q.arg_periastron + 180) % 360 - 180) < 90 else -1
        out['chi_rvsK'] = ((s * K - q.semi_amplitude_primary) / q.semi_amplitude_primary_error)**2
        # --- archival RVs
        A = ARCH[self.name]
        if A['kind'] == 'dRV':
            d = rv_model(np.array([A['t1']]), P, Tp, e, w, K)[0] - rv_model(np.array([A['t2']]), P, Tp, e, w, K)[0]
            out['chi_arch'] = ((d - A['obs']) / A['sig'])**2
        else:
            mod = np.mean(rv_model(np.array(A['t']), P, Tp, e, w, K)) + q.center_of_mass_velocity
            out['chi_arch'] = ((mod - A['obs']) / np.hypot(q.center_of_mass_velocity_error, A['sig_extra']))**2
        # --- other conjunction (unchanged from v1)
        dph, dep, b = self.other_event(th11, hyp)
        g, dd, ee = self.scan; j = int(round(dph / 0.0025)) % len(g)
        out['chi_other'] = ((dep - dd[j]) / ee[j])**2
        out.update(K=K, a0=a0, s=s, other_depth_ppm=dep * 1e6, plx=plx)
        return out

    def loglike(self, th, hyp, parts=False, use=('chi_lc', 'chi_ast', 'chi_rvsK', 'chi_arch', 'chi_other')):
        lp = self.logprior(th)
        if not np.isfinite(lp): return (-np.inf, None) if parts else -np.inf
        t = self.terms(th, hyp)
        tot = lp - 0.5 * sum(t[k] for k in use)
        return (tot, dict(t, logprior=lp)) if parts else tot

def best_start(sysm, hyp, rng):
    """Start points: best of the v1 chains for this hypothesis (both seeds), plus a broad random search, then optimise."""
    from scipy.optimize import minimize
    cands = []
    for f in [f'data/joint_model_{sysm.name}_{hyp}_s11.npz', f'data/joint_model_{sysm.name}_{hyp}_s23.npz',
              f'data/joint_model_{sysm.name}_{hyp}_s23_resumed.npz']:
        try:
            z = np.load(f); ch = z['chain'].reshape(-1, 11); lp = z['logp'].ravel()
            for k in np.argsort(-lp)[:200:40]: cands.append(np.append(ch[k], sysm.plx0))
        except FileNotFoundError: pass
    for _ in range(3000):
        e0 = rng.uniform(0, 0.8); w0 = rng.uniform(0, 2 * np.pi)
        th = np.array([sysm.P0 + rng.normal(0, 0.002), sysm.T00 + rng.normal(0, 0.005), np.sqrt(e0) * np.cos(w0), np.sqrt(e0) * np.sin(w0),
                       abs(rng.normal(0, 0.01)), sysm.s['M1'][0] + rng.normal(0, .05), rng.uniform(0.08, 0.8), sysm.s['R1'][0] + rng.normal(0, .1),
                       rng.uniform(0.8, 1.2), np.log(rng.uniform(2e-4, 4e-3)), rng.uniform(0.3, 0.8), sysm.plx0])
        cands.append(th)
    L = np.array([sysm.loglike(c, hyp) for c in cands]); order = np.argsort(-L)[:6]
    best = (-np.inf, None)
    for k in order:
        x = cands[k]
        for meth in ('Nelder-Mead', 'Powell', 'Nelder-Mead'):
            r = minimize(lambda z: -sysm.loglike(z, hyp), x, method=meth, options=dict(maxiter=8000, maxfev=8000))
            if np.isfinite(r.fun): x = r.x
        L2 = sysm.loglike(x, hyp)
        if L2 > best[0]: best = (L2, x)
    return best[1], best[0]

if __name__ == '__main__':
    name, hyp = sys.argv[1], sys.argv[2]; nsteps = int(sys.argv[3]) if len(sys.argv) > 3 else 3000
    seed = int(sys.argv[4]) if len(sys.argv) > 4 else 11
    rng = np.random.default_rng(seed); sysm = System2(name)
    x0, L0 = best_start(sysm, hyp, rng); print(name, hyp, 'start logL', round(L0, 2), flush=True)
    nw, nd = 32, len(x0)
    scale = np.array([1e-4, 1e-3, 0.01, 0.01, 1e-4, 0.01, 0.01, 0.01, 0.01, 0.05, 0.02, 0.005])
    p0 = x0 + scale * rng.normal(size=(nw, nd)); p0[:, 4] = np.abs(p0[:, 4])
    for j in range(nw):
        while not np.isfinite(sysm.loglike(p0[j], hyp)): p0[j] = x0 + 0.3 * scale * rng.normal(size=nd); p0[j, 4] = abs(p0[j, 4])
    sam = emcee.EnsembleSampler(nw, nd, sysm.loglike, args=(hyp,)); t0 = time.time()
    sam.run_mcmc(p0, nsteps, progress=False)
    ch = sam.get_chain(); lp = sam.get_log_prob()
    np.savez_compressed(f'data/joint_v2_{name}_{hyp}_s{seed}.npz', chain=ch, logp=lp)
    j = np.unravel_index(np.argmax(lp), lp.shape); tot, parts = sysm.loglike(ch[j], hyp, parts=True)
    print(name, hyp, f'done in {time.time() - t0:.0f}s; max logL {tot:.2f}; acc {np.mean(sam.acceptance_fraction):.2f}', flush=True)
    print({k: (round(float(v), 3)) for k, v in parts.items()}, flush=True)
