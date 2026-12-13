"""Summary of joint model v3 (script 42): occultation (OCC) vs transit (TR), term by term.

For each system and hypothesis, the best 4 points of every seed's chain are re-optimised (Nelder-Mead) under each set of
likelihood terms. Reported: max log-posterior and the log-likelihood / log-prior at that point. Variants:
  lc_ast        Kepler light curve + Gaia astrometric orbit (+ 'other conjunction' term). Orientation-blind: the astrometric
                term is identical for omega and omega+180, so this measures what the light curve says about the companion's
                size once Gaia fixes the orbit.
  lc_ast_rvs    + RVS amplitude projected on the RVS template (carries the omega choice; empirical reliability ~2:1, script 44)
  lc_ast_arch   + archival RVs (ExoFOP spectra)
  all           all terms
Output: data/joint_v3_evidence.csv, data/joint_v3_posteriors.csv"""
import sys, glob, numpy as np, pandas as pd
from scipy.optimize import minimize
sys.argv = ['x']; exec(open('scripts/42_joint_model_v3.py').read().split("\nif __name__ == '__main__':")[0])
VAR = {'lc_ast': ('chi_lc', 'chi_ast', 'chi_other'), 'lc_ast_rvs': ('chi_lc', 'chi_ast', 'chi_other', 'chi_rvsK'),
       'lc_ast_arch': ('chi_lc', 'chi_ast', 'chi_other', 'chi_arch'), 'all': ('chi_lc', 'chi_ast', 'chi_rvsK', 'chi_arch', 'chi_other')}
q = lambda x: f'{np.median(x):.3g} [{np.percentile(x, 16):.3g}, {np.percentile(x, 84):.3g}]'
from multiprocessing import Pool
def one(job):
        name, hyp = job; s = System3(name); ev, post = [], []
        zs = [np.load(f) for f in sorted(glob.glob(f'data/joint_v3_{name}_{hyp}_s*.npz'))]
        top = np.concatenate([z['chain'].reshape(-1, 12)[np.argsort(-z['logp'].ravel())[:3]] for z in zs])
        for v, use in VAR.items():
            best = (-np.inf, None)
            for x in top:
                r = minimize(lambda z: -s.loglike(z, hyp, use=use), x, method='Nelder-Mead', options=dict(maxiter=3000, maxfev=3000))
                if -r.fun > best[0]: best = (-r.fun, r.x)
            tot, parts = s.loglike(best[1], hyp, parts=True)
            ll = -0.5 * sum(parts[k] for k in use)
            ev.append(dict(system=name, hyp=hyp, variant=v, logpost=round(best[0], 2), loglike=round(ll, 2), logprior=round(parts['logprior'], 2),
                           R2_Rsun=round(parts['R2'], 3), k=round(parts['k'], 4), F2_ppm=round(parts['F2'] * 1e6), M2=round(best[1][6], 3),
                           R1=round(best[1][7], 2), M1=round(best[1][5], 2), chi_lc=round(parts['chi_lc'], 1), chi_ast=round(parts['chi_ast'], 1),
                           Keff=round(parts['Keff'], 2)))
            print(ev[-1], flush=True)
        ch = np.concatenate([z['chain'][1500:].reshape(-1, 12) for z in zs])
        P, Td, sc, ss, ci, M1, M2, R1, r2, lnF2, uM, plx = ch.T
        post.append(dict(system=name, hyp=hyp, n=len(ch), e=q(sc**2 + ss**2), omega_deg=q(np.degrees(np.arctan2(ss, sc)) % 360),
                         incl_deg=q(np.degrees(np.arccos(ci))), M1=q(M1), R1=q(R1), M2_Msun=q(M2), R2_Rsun=q(r2 * M2), F2_ppm=q(np.exp(lnF2) * 1e6)))
        return ev, post
with Pool(4) as pool: res = pool.map(one, [(n, h) for n in ['KOI-2677', 'KOI-5833'] for h in ['OCC', 'TR']])
ev = sum((r[0] for r in res), []); post = sum((r[1] for r in res), [])
E = pd.DataFrame(ev); E.to_csv('data/joint_v3_evidence.csv', index=False)
W = E.pivot_table(index=['system', 'variant'], columns='hyp', values=['logpost', 'loglike'])
W[('d', 'logpost')] = W[('logpost', 'OCC')] - W[('logpost', 'TR')]; W[('d', 'loglike')] = W[('loglike', 'OCC')] - W[('loglike', 'TR')]
print(W.round(2).to_string())
Pd = pd.DataFrame(post); Pd.to_csv('data/joint_v3_posteriors.csv', index=False); print(Pd.T.to_string())
