"""Summary of joint model v2 (script 39): occultation (OCC) vs transit (TR), term by term, and posterior parameters.
For each hypothesis the maximum-likelihood point is re-optimised under several likelihood variants, so the evidence can be
read without the weaker inputs:
  all            : Kepler LC + astrometric orbit (full covariance) + RVS signed K + archival RVs + other-conjunction scan
  no_archival    : drop the archival (ExoFOP) RVs
  gaia_astro_only: Kepler LC + astrometric orbit + other-conjunction scan (no RV information at all)
  archival_sig2  : KOI-2677 archival dRV uncertainty doubled to 2 km/s
Output: data/joint_v2_summary.csv, data/joint_v2_evidence.csv"""
import sys, glob, numpy as np, pandas as pd
from scipy.optimize import minimize
sys.argv = ['x']; exec(open('scripts/39_joint_model_v2.py').read().split("\nif __name__ == '__main__':")[0])
VAR = {'all': ('chi_lc', 'chi_ast', 'chi_rvsK', 'chi_arch', 'chi_other'),
       'no_archival': ('chi_lc', 'chi_ast', 'chi_rvsK', 'chi_other'),
       'gaia_astro_only': ('chi_lc', 'chi_ast', 'chi_other')}
q = lambda x: f'{np.median(x):.3g} [{np.percentile(x, 16):.3g}, {np.percentile(x, 84):.3g}]'
ev, summ = [], []
for name in ['KOI-2677', 'KOI-5833']:
    s = System2(name); best = {}
    for hyp in ['OCC', 'TR']:
        zs = [np.load(f) for f in sorted(glob.glob(f'data/joint_v2_{name}_{hyp}_s*.npz'))]
        # best 4 points from each seed's chain, so every mode a seed found gets re-optimized
        top = np.concatenate([z['chain'].reshape(-1, 12)[np.argsort(-z['logp'].ravel())[:4]] for z in zs])
        for v, use in VAR.items():
            L = -np.inf
            for x in top:
                r = minimize(lambda z: -s.loglike(z, hyp, use=use), x, method='Nelder-Mead', options=dict(maxiter=4000, maxfev=4000))
                if -r.fun > L: L, xb = -r.fun, r.x
            best[(hyp, v)] = (L, xb)
        # archival sigma doubled (KOI-2677 only matters)
        old = ARCH[name].get('sig');
        if old: ARCH[name]['sig'] = 2.0
        L = max(-minimize(lambda z: -s.loglike(z, hyp), x, method='Nelder-Mead', options=dict(maxiter=4000, maxfev=4000)).fun for x in top)
        best[(hyp, 'archival_sig2')] = (L, None)
        if old: ARCH[name]['sig'] = old
        if hyp == 'OCC':
            zs0 = [z['chain'][1500:].reshape(-1, 12) for z in zs]; post = np.concatenate(zs0)
            P, Td, sc, ss, ci, M1, M2, R1, r2, lnF2, uM, plx = post.T
            e = sc**2 + ss**2
            summ.append(dict(system=name, n=len(post), e=q(e), omega_deg=q(np.degrees(np.arctan2(ss, sc)) % 360), incl_deg=q(np.degrees(np.arccos(ci))),
                             M1=q(M1), M2_Msun=q(M2), M2_MJ=q(M2 * 1047.6), F2_kepler_ppm=q(np.exp(lnF2) * 1e6), parallax=q(plx)))
    for v in list(VAR) + ['archival_sig2']:
        o, t = best[('OCC', v)][0], best[('TR', v)][0]
        ev.append(dict(system=name, variant=v, logL_OCC=round(o, 2), logL_TR=round(t, 2), dlnL_OCC_minus_TR=round(o - t, 2)))
    for hyp in ['OCC', 'TR']:
        L, p = s.loglike(best[(hyp, 'all')][1], hyp, parts=True)
        print(name, hyp, {k: round(float(v), 2) for k, v in p.items()})
E = pd.DataFrame(ev); print(E.to_string(index=False)); E.to_csv('data/joint_v2_evidence.csv', index=False)
S_ = pd.DataFrame(summ).T; print(S_.to_string()); S_.to_csv('data/joint_v2_summary.csv')
