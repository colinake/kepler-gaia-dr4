"""Joint model v3: responds to an independent review of v2 (scripts 39-40). Same light-curve and Gaia astrometric terms as v2.

What changed, and why
1. No mass-radius relation for the companion. v2 used R2/M2 ~ N(1, 0.1) (hard bounds 0.5-1.6); the best v2 transit (TR)
   solutions sat on the 0.5 bound, so the TR penalty came largely from that assumption. Here R2/M2 is free in 0.02-4
   (R2 from ~0.003 to 4 Rsun), so a small dark transiting body is allowed. The light curve, with the Gaia orbit fixing the
   sky speed, then has to measure the companion's size itself.
2. No blackbody prior on the companion's Kepler-band flux (lnF2 free, F2 from 1e-6 to 0.1).
3. Stellar priors documented: KOI-5833 from Gaia DR3 FLAME (R1 1.54, M1 1.06; errors widened to 0.08 for systematics);
   KOI-2677 has no DR3 FLAME/GSP-Phot values, so R1 1.77 +- 0.20 (TIC v8.2 1.69, KOI DR25 1.85) and M1 1.10 +- 0.15.
   Data: data/gaia_dr3_astrophysical_params_2677_5833.csv, data/tic_for_koi_hosts_raw.csv, data/koi_cumulative.csv.
4. RVS term: instead of a step-function sign (v2 flipped at 90 deg and some TR chains sat on that edge), the model RV curve is
   projected onto the RVS template curve (RVS P, e, omega, Tp with K = 1); the projected amplitude is compared with K_obs.
5. Log-likelihood and log-prior are saved separately, so the comparison can be read without the stellar priors.
Usage: python scripts/42_joint_model_v3.py KOI-2677 OCC [nsteps] [seed]
Outputs: data/joint_v3_<name>_<hyp>_s<seed>.npz (chain, logp, loglike)"""
import sys, numpy as np, emcee, time
_ARGV3 = list(sys.argv); sys.argv = ['x']
exec(open('scripts/39_joint_model_v2.py').read().split("\nif __name__ == '__main__':")[0])
sys.argv = _ARGV3

PRIORS = {'KOI-2677': dict(M1=(1.10, 0.15), R1=(1.77, 0.20)), 'KOI-5833': dict(M1=(1.06, 0.08), R1=(1.54, 0.08))}

class System3(System2):
    def __init__(self, name):
        super().__init__(name); self.pr = PRIORS[name]
        q = self.rv; self.tgrid = None
        self.tmpl = dict(P=q.period, Tp=REF + q.t_periastron, e=q.eccentricity, w=np.radians(q.arg_periastron))

    def logprior(self, th):
        P, Td, sc, ss, ci, M1, M2, R1, r2, lnF2, uM, plx = th
        e = sc**2 + ss**2
        if not (0 <= e < 0.95 and 0 <= ci < 0.2 and 0.05 < M2 < 1.0 and 0.5 < M1 < 2 and 0.8 < R1 < 3 and 0.02 < r2 < 4
                and -14 < lnF2 < -2.3 and 0.2 < uM < 0.9 and abs(P - self.P0) < 0.05 and abs(Td - self.T00) < 0.3 and 0.2 < plx < 3):
            return -np.inf
        (m, sm), (r, sr) = self.pr['M1'], self.pr['R1']
        return -0.5 * (((M1 - m) / sm)**2 + ((R1 - r) / sr)**2)

    def terms(self, th, hyp):
        out = System2.terms(self, th, hyp)
        th11, plx = self.unpack(th)
        P, Td, e, w, i, M1, M2, R1, R2, F2, uM, a = self.geometry(th11)
        m, Tp = self.flux(th11, hyp, self.t[:1])
        T = self.tmpl; tt = T['Tp'] + np.linspace(0, T['P'], 400, endpoint=False)
        vt = rv_model(tt, T['P'], T['Tp'], T['e'], T['w'], 1.0); vt -= vt.mean()
        vm = rv_model(tt, P, Tp, e, w, out['K']); vm -= vm.mean()
        Keff = np.sum(vm * vt) / np.sum(vt * vt)
        q = self.rv
        out['chi_rvsK'] = ((Keff - q.semi_amplitude_primary) / q.semi_amplitude_primary_error)**2
        out.update(Keff=Keff, R2=R2, k=R2 / R1, F2=F2)
        return out

    def loglike(self, th, hyp, parts=False, use=('chi_lc', 'chi_ast', 'chi_rvsK', 'chi_arch', 'chi_other'), blob=False):
        lp = self.logprior(th)
        if not np.isfinite(lp):
            if parts: return -np.inf, None
            return (-np.inf, -np.inf) if blob else -np.inf
        t = self.terms(th, hyp); ll = -0.5 * sum(t[k] for k in use)
        if parts: return lp + ll, dict(t, logprior=lp, loglike=ll)
        return (lp + ll, ll) if blob else lp + ll

def starts(sysm, hyp, rng):
    """v2 chain tops for this hypothesis (all seeds) plus a broad random search that includes small dark bodies."""
    import glob
    from scipy.optimize import minimize
    cands = []
    for f in sorted(glob.glob(f'data/joint_v2_{sysm.name}_{hyp}_s*.npz')):
        z = np.load(f); ch = z['chain'].reshape(-1, 12); lp = z['logp'].ravel()
        for k in np.argsort(-lp)[:200:40]: cands.append(ch[k].copy())
    for _ in range(4000):
        e0 = rng.uniform(0, 0.8); w0 = rng.uniform(0, 2 * np.pi); M2 = rng.uniform(0.08, 0.8)
        th = np.array([sysm.P0 + rng.normal(0, 0.002), sysm.T00 + rng.normal(0, 0.005), np.sqrt(e0) * np.cos(w0), np.sqrt(e0) * np.sin(w0),
                       abs(rng.normal(0, 0.01)), sysm.pr['M1'][0] + rng.normal(0, .05), M2, sysm.pr['R1'][0] + rng.normal(0, .05),
                       np.exp(rng.uniform(np.log(0.03), np.log(1.5))), rng.uniform(-12, -4.5), rng.uniform(0.3, 0.8), sysm.plx0])
        cands.append(th)
    L = np.array([sysm.loglike(c, hyp) for c in cands]); order = np.argsort(-L)[:8]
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
    rng = np.random.default_rng(seed); sysm = System3(name)
    x0, L0 = starts(sysm, hyp, rng); print(name, hyp, 'start logpost', round(L0, 2), flush=True)
    nw, nd = 32, len(x0)
    scale = np.array([1e-4, 1e-3, 0.01, 0.01, 1e-4, 0.01, 0.01, 0.01, 0.01, 0.05, 0.02, 0.005])
    p0 = x0 + scale * rng.normal(size=(nw, nd)); p0[:, 4] = np.abs(p0[:, 4])
    for j in range(nw):
        while not np.isfinite(sysm.loglike(p0[j], hyp)): p0[j] = x0 + 0.3 * scale * rng.normal(size=nd); p0[j, 4] = abs(p0[j, 4])
    sam = emcee.EnsembleSampler(nw, nd, sysm.loglike, args=(hyp,), kwargs=dict(blob=True)); t0 = time.time()
    sam.run_mcmc(p0, nsteps, progress=False)
    ch = sam.get_chain(); lp = sam.get_log_prob(); ll = sam.get_blobs()
    np.savez_compressed(f'data/joint_v3_{name}_{hyp}_s{seed}.npz', chain=ch, logp=lp, loglike=ll)
    j = np.unravel_index(np.argmax(lp), lp.shape); tot, parts = sysm.loglike(ch[j], hyp, parts=True)
    print(name, hyp, f'done in {time.time() - t0:.0f}s; max logpost {tot:.2f}; max loglike {np.max(ll):.2f}; acc {np.mean(sam.acceptance_fraction):.2f}', flush=True)
    print({k: (round(float(v), 4)) for k, v in parts.items()}, flush=True)
