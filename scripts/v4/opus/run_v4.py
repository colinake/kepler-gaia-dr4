"""Usage (cwd = repo):  python run_v4.py start NAME HYP        -> OUT/starts_NAME_HYP.npz (optimised candidates)
                        python run_v4.py mcmc NAME HYP SEED NSTEPS RANK -> OUT/v4_NAME_HYP_sSEED.npz (start from RANK-th distinct optimum)"""
import sys, glob, time, numpy as np
OUT = 'data/joint_v4/opus'
_a = list(sys.argv); exec(open('scripts/v4/opus/v4_model.py').read()); sys.argv = _a
import emcee
from scipy.optimize import minimize

def opt(sysm, hyp, x, maxfev=6000):
    for meth in ('Nelder-Mead', 'Powell', 'Nelder-Mead'):
        r = minimize(lambda z: -sysm.loglike(z, hyp), x, method=meth, options=dict(maxiter=maxfev, maxfev=maxfev))
        if np.isfinite(r.fun): x = r.x
    return x, sysm.loglike(x, hyp)

def do_start(name, hyp):
    rng = np.random.default_rng(101); sysm = System4(name); fam, cands = [], []
    for f in sorted(glob.glob(f'data/joint_v3_{name}_{hyp}_s*.npz')):          # v3 chain tops
        z = np.load(f); ch = z['chain'].reshape(-1, 12); lp = z['logp'].ravel()
        for k in np.argsort(-lp)[:200:40]: cands.append(ch[k].copy()); fam.append('v3top')
    for _ in range(4000):                                                         # broad search as scripts/42 starts()
        e0 = rng.uniform(0, 0.8); w0 = rng.uniform(0, 2 * np.pi); M2 = rng.uniform(0.08, 0.8)
        th = np.array([sysm.P0 + rng.normal(0, 0.002), sysm.T00 + rng.normal(0, 0.005), np.sqrt(e0) * np.cos(w0), np.sqrt(e0) * np.sin(w0),
                       abs(rng.normal(0, 0.01)), sysm.pr['M1'][0] + rng.normal(0, .05), M2, sysm.pr['R1'][0] + rng.normal(0, .05),
                       np.exp(rng.uniform(np.log(0.03), np.log(1.5))), rng.uniform(-12, -4.5), rng.uniform(0.3, 0.8), sysm.plx0])
        cands.append(th); fam.append('broad')
    L = np.array([sysm.loglike(c, hyp) for c in cands]); fam = np.array(fam)
    sel = list(np.argsort(-np.where(fam == 'v3top', L, -np.inf))[:4]) + list(np.argsort(-np.where(fam == 'broad', L, -np.inf))[:6])
    res = []
    for k in sel:
        x, Lx = opt(sysm, hyp, cands[k]); res.append((Lx, x, fam[k])); print(name, hyp, fam[k], round(L[k], 1), '->', round(Lx, 2), flush=True)
    res.sort(key=lambda r: -r[0])
    np.savez(f'{OUT}/starts_{name}_{hyp}.npz', L=np.array([r[0] for r in res]), x=np.array([r[1] for r in res]), fam=np.array([r[2] for r in res]))

def distinct(L, X, sysm):
    """indices of optima that are not duplicates (differ in e or omega or M2 noticeably)."""
    keep = []
    for j in range(len(L)):
        e = X[j, 2]**2 + X[j, 3]**2; w = np.degrees(np.arctan2(X[j, 3], X[j, 2]))
        dup = False
        for k in keep:
            ek = X[k, 2]**2 + X[k, 3]**2; wk = np.degrees(np.arctan2(X[k, 3], X[k, 2]))
            if abs(e - ek) < 0.01 and abs((w - wk + 180) % 360 - 180) < 2 and abs(X[j, 6] - X[k, 6]) < 0.01: dup = True
        if not dup: keep.append(j)
    return keep

def do_mcmc(name, hyp, seed, nsteps, rank):
    z = np.load(f'{OUT}/starts_{name}_{hyp}.npz'); sysm = System4(name); rng = np.random.default_rng(seed)
    keep = distinct(z['L'], z['x'], sysm); j = keep[min(rank, len(keep) - 1)]; x0 = z['x'][j]
    print(name, hyp, seed, 'start rank', rank, 'family', z['fam'][j], 'logpost', round(z['L'][j], 2), 'best', round(z['L'][0], 2), flush=True)
    nw, nd = 32, 12
    scale = np.array([1e-4, 1e-3, 0.01, 0.01, 1e-4, 0.01, 0.01, 0.01, 0.01, 0.05, 0.02, 0.005])
    p0 = x0 + scale * rng.normal(size=(nw, nd)); p0[:, 4] = np.abs(p0[:, 4])
    for k in range(nw):
        while not np.isfinite(sysm.loglike(p0[k], hyp)): p0[k] = x0 + 0.3 * scale * rng.normal(size=nd); p0[k, 4] = abs(p0[k, 4])
    sam = emcee.EnsembleSampler(nw, nd, sysm.loglike, args=(hyp,), kwargs=dict(blob=True)); t0 = time.time()
    sam.run_mcmc(p0, nsteps, progress=False)
    ch = sam.get_chain(); lp = sam.get_log_prob(); ll = sam.get_blobs()
    np.savez_compressed(f'{OUT}/v4_{name}_{hyp}_s{seed}.npz', chain=ch, logp=lp, loglike=ll, x0=x0)
    try: tau = sam.get_autocorr_time(discard=nsteps // 3, quiet=True)
    except Exception as ex: tau = np.full(nd, np.nan)
    k = np.unravel_index(np.argmax(lp), lp.shape); tot, parts = sysm.loglike(ch[k], hyp, parts=True)
    print(name, hyp, seed, f'done {time.time() - t0:.0f}s max logpost {tot:.2f} acc {np.mean(sam.acceptance_fraction):.2f} tau {np.round(tau, 0)}', flush=True)
    print({q: round(float(v), 3) for q, v in parts.items()}, flush=True)

if __name__ == '__main__':
    if sys.argv[1] == 'start': do_start(sys.argv[2], sys.argv[3])
    else: do_mcmc(sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]))
