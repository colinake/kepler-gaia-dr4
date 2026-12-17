"""Robustness: per-variant max over chain samples (v4 + v3 chains: top 1500 by logp + 1500 random each), to bound optimiser
under-convergence; v3 Td posterior for the conjunction-pull comparison."""
import sys, glob, numpy as np, pandas as pd
OUT = 'data/joint_v4/opus'
_a = list(sys.argv); exec(open('scripts/v4/opus/v4_model.py').read()); sys.argv = _a
VAR = {'lc_ast': ('chi_lc', 'chi_ast', 'chi_other'), 'lc_ast_rvs': ('chi_lc', 'chi_ast', 'chi_other', 'chi_rvsK'),
       'lc_ast_ground': ('chi_lc', 'chi_ast', 'chi_other', 'chi_ground'), 'all': USE4}
def one(job):
    name, hyp = job; s = System4(name); rng = np.random.default_rng(5); best = {v: (-np.inf, '') for v in VAR}
    for f in sorted(glob.glob(f'{OUT}/v4_{name}_{hyp}_s*.npz')) + sorted(glob.glob(f'data/joint_v3_{name}_{hyp}_s*.npz')):
        z = np.load(f); ch = z['chain'].reshape(-1, 12); lp = z['logp'].ravel()
        idx = np.unique(np.concatenate([np.argsort(-lp)[:1500], rng.choice(len(ch), 1500, replace=False)]))
        for k in idx:
            lpk, p = s.loglike(ch[k], hyp, parts=True, use=USE4)
            if p is None: continue
            for v, use in VAR.items():
                val = p['logprior'] - 0.5 * sum(p[t] for t in use)
                if val > best[v][0]: best[v] = (val, f.split('/')[-1])
    out = {v: (round(b[0], 2), b[1]) for v, b in best.items()}
    if hyp == 'OCC':
        zs = [np.load(f)['chain'] for f in sorted(glob.glob(f'data/joint_v3_{name}_OCC_s*.npz'))]
        Td = np.concatenate([c[c.shape[0] // 2:, :, 1].ravel() for c in zs]); out['v3_Td_minus_T00_min'] = np.round(np.percentile((Td - s.T00) * 1440, [16, 50, 84]), 2).tolist()
        out['T00'] = s.T00
    return name, hyp, out
from multiprocessing import Pool
with Pool(2) as pool:
    for r in pool.map(one, [(n, hh) for n in ['KOI-2677', 'KOI-5833'] for hh in ['OCC', 'TR']]): print(r, flush=True)
