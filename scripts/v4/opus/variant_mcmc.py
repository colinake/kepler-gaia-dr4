"""MCMC under a likelihood variant (to find the variant's max logpost when re-optimisation is unreliable).
Usage (cwd=repo): python variant_mcmc.py NAME HYP VARIANT NSTEPS SEED. Start: best chain sample (v4+v3 chains) for that variant."""
import sys, glob, time, numpy as np
OUT = 'data/joint_v4/opus'
_a = list(sys.argv); exec(open('scripts/v4/opus/v4_model.py').read()); sys.argv = _a
import emcee
VAR = {'lc_ast': ('chi_lc', 'chi_ast', 'chi_other'), 'lc_ast_rvs': ('chi_lc', 'chi_ast', 'chi_other', 'chi_rvsK'),
       'lc_ast_ground': ('chi_lc', 'chi_ast', 'chi_other', 'chi_ground'), 'all': USE4}
name, hyp, var, nsteps, seed = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5]); use = VAR[var]
s = System4(name); rng = np.random.default_rng(seed); best = (-np.inf, None)
for f in sorted(glob.glob(f'{OUT}/v4_{name}_{hyp}_s*.npz')) + sorted(glob.glob(f'data/joint_v3_{name}_{hyp}_s*.npz')):
    z = np.load(f); ch = z['chain'].reshape(-1, 12); lp = z['logp'].ravel()
    for k in np.argsort(-lp)[:1500]:
        L = s.loglike(ch[k], hyp, use=use)
        if L > best[0]: best = (L, ch[k].copy())
x0 = best[1]; print(name, hyp, var, 'start', round(best[0], 2), flush=True)
scale = np.array([1e-4, 1e-3, 0.01, 0.01, 1e-4, 0.01, 0.01, 0.01, 0.01, 0.05, 0.02, 0.005]) * 0.3
p0 = x0 + scale * rng.normal(size=(32, 12)); p0[:, 4] = np.abs(p0[:, 4])
for k in range(32):
    while not np.isfinite(s.loglike(p0[k], hyp, use=use)): p0[k] = x0 + 0.3 * scale * rng.normal(size=12); p0[k, 4] = abs(p0[k, 4])
sam = emcee.EnsembleSampler(32, 12, s.loglike, args=(hyp,), kwargs=dict(use=use, blob=True)); t0 = time.time()
sam.run_mcmc(p0, nsteps, progress=False); ch = sam.get_chain(); lp = sam.get_log_prob(); ll = sam.get_blobs()
np.savez_compressed(f'{OUT}/var_{name}_{hyp}_{var}_s{seed}.npz', chain=ch, logp=lp, loglike=ll)
k = np.unravel_index(np.argmax(lp), lp.shape); tot, p = s.loglike(ch[k], hyp, parts=True, use=use)
print(name, hyp, var, f'{time.time() - t0:.0f}s max logpost {tot:.2f} loglike {p["loglike"]:.2f} logprior {p["logprior"]:.2f}',
      {q: round(float(v), 3) for q, v in p.items() if q.startswith('chi') or q in ('R2', 'F2', 'K', 'Keff')}, 'x', np.round(ch[k], 4).tolist(), flush=True)
