"""Joint model v4 (Fable independent run). Must be exec'd/imported with cwd = repo. Does not write into the repo."""
import sys, numpy as np, pandas as pd, glob, time
_A = list(sys.argv); sys.argv = ['x']
exec(open('scripts/42_joint_model_v3.py').read().split("\nif __name__ == '__main__':")[0])
sys.argv = _A

APO_JIT = 0.08
REL5833 = dict(t1=2456710.142, t2=2456864.745, obs=3.5, sig=1.3)
USE4 = ('chi_lc', 'chi_ast', 'chi_rvsK', 'chi_ground', 'chi_other')
VAR = {'lc_ast': ('chi_lc', 'chi_ast', 'chi_other'), 'lc_ast_rvs': ('chi_lc', 'chi_ast', 'chi_other', 'chi_rvsK'),
       'lc_ast_ground': ('chi_lc', 'chi_ast', 'chi_other', 'chi_ground'), 'all': USE4}

class System4(System3):
    def __init__(self, name):
        super().__init__(name)
        if name == 'KOI-2677':
            d = pd.read_csv('data/apogee_dr17_koi2677_visits.csv')
            self.at, self.av = d.jd.values.astype(float), d.vhelio_kms.values.astype(float)
            self.aw = 1.0 / (d.vrelerr_kms.values**2 + APO_JIT**2)

    def terms(self, th, hyp):
        out = System3.terms(self, th, hyp)
        out['chi_arch_v3'] = out.pop('chi_arch')            # old archival term: kept only as a diagnostic, never used
        th11, plx = self.unpack(th)
        P, Td, e, w, i, M1, M2, R1, R2, F2, uM, a = self.geometry(th11)
        fc = (1.5 * np.pi if hyp == 'OCC' else 0.5 * np.pi) - w
        Tp = Td - M_of_f(fc, e) / (2 * np.pi) * P
        K = out['K']
        if self.name == 'KOI-2677':
            r = self.av - rv_model(self.at, P, Tp, e, w, K)
            g = np.sum(self.aw * r) / np.sum(self.aw)           # systemic velocity profiled analytically
            out['chi_ground'] = np.sum(self.aw * (r - g)**2); out['gamma'] = g
        else:
            A = REL5833
            d = rv_model(np.array([A['t1']]), P, Tp, e, w, K)[0] - rv_model(np.array([A['t2']]), P, Tp, e, w, K)[0]
            out['chi_ground'] = ((d - A['obs']) / A['sig'])**2; out['dRV'] = d
        # conjunction times (companion behind: w+f=270; in front: 90) nearest the dip, minus Td
        for lab, tg in (('behind', 1.5 * np.pi), ('front', 0.5 * np.pi)):
            out['dt_' + lab] = wrap(Tp + M_of_f(tg - w, e) / (2 * np.pi) * P - Td, P)
        out['Tp'] = Tp
        return out

    def loglike(self, th, hyp, parts=False, use=USE4, blob=False):
        return System3.loglike(self, th, hyp, parts=parts, use=use, blob=blob)

def starts4(sysm, hyp, rng, nrand=4000, ntop=8, log=print):
    """v3 chain tops (all seeds) + a broad random search (as script 42 starts()), then NM/Powell/NM from the best ntop."""
    from scipy.optimize import minimize
    cands = []
    for f in sorted(glob.glob(f'data/joint_v3_{sysm.name}_{hyp}_s*.npz')):
        z = np.load(f); ch = z['chain'].reshape(-1, 12); lp = z['logp'].ravel()
        for k in np.argsort(-lp)[:200:40]: cands.append(ch[k].copy())
    nv3 = len(cands)
    for _ in range(nrand):
        e0 = rng.uniform(0, 0.8); w0 = rng.uniform(0, 2 * np.pi); M2 = rng.uniform(0.08, 0.8)
        th = np.array([sysm.P0 + rng.normal(0, 0.002), sysm.T00 + rng.normal(0, 0.005), np.sqrt(e0) * np.cos(w0), np.sqrt(e0) * np.sin(w0),
                       abs(rng.normal(0, 0.01)), sysm.pr['M1'][0] + rng.normal(0, .05), M2, sysm.pr['R1'][0] + rng.normal(0, .05),
                       np.exp(rng.uniform(np.log(0.03), np.log(1.5))), rng.uniform(-12, -4.5), rng.uniform(0.3, 0.8), sysm.plx0])
        cands.append(th)
    L = np.array([sysm.loglike(c, hyp) for c in cands])
    order = list(np.argsort(-L)[:ntop])
    k3 = int(np.argmax(L[:nv3]))                       # always include the best v3 top
    if k3 not in order: order.append(k3)
    res = []
    for k in order:
        x = cands[k]
        for meth in ('Nelder-Mead', 'Powell', 'Nelder-Mead'):
            r = minimize(lambda z: -sysm.loglike(z, hyp), x, method=meth, options=dict(maxiter=8000, maxfev=8000))
            if np.isfinite(r.fun): x = r.x
        L2 = sysm.loglike(x, hyp); res.append((L2, x, 'v3' if k < nv3 else 'rand'))
        e = x[2]**2 + x[3]**2
        log(f'  start cand {"v3" if k < nv3 else "rand"}: L0 {L[k]:.1f} -> {L2:.2f}  e {e:.3f} w {np.degrees(np.arctan2(x[3], x[2])) % 360:.1f} M2 {x[6]:.3f} r2 {x[8]:.3f}')
    res.sort(key=lambda r: -r[0])
    return res
