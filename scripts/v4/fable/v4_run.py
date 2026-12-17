"""Usage (cwd = repo): python v4_run.py KOI-2677 OCC nsteps seed ntop maxfev"""
import sys, os
OUT = 'data/joint_v4/fable'
exec(open('scripts/v4/fable/v4_model.py').read())
import emcee
name, hyp, nsteps, seed, ntop = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
rng = np.random.default_rng(seed); sysm = System4(name); t0 = time.time()
log = lambda *a: print(name, hyp, f's{seed}', *a, flush=True)
res = starts4(sysm, hyp, rng, ntop=ntop, log=log)
x0, L0 = res[0][1], res[0][0]
np.save(f'{OUT}/start_{name}_{hyp}_s{seed}.npy', np.array([np.append(r[1], r[0]) for r in res]))
log('start logpost', round(L0, 2), 'from', res[0][2], f'({time.time() - t0:.0f}s)')
nw, nd = 32, 12
scale = np.array([1e-4, 1e-3, 0.01, 0.01, 1e-4, 0.01, 0.01, 0.01, 0.01, 0.05, 0.02, 0.005])
p0 = x0 + scale * rng.normal(size=(nw, nd)); p0[:, 4] = np.abs(p0[:, 4])
for j in range(nw):
    n = 0
    while not np.isfinite(sysm.loglike(p0[j], hyp)):
        n += 1; p0[j] = x0 + 0.3 * scale * (0.5 ** (n // 20)) * rng.normal(size=nd); p0[j, 4] = abs(p0[j, 4])
sam = emcee.EnsembleSampler(nw, nd, sysm.loglike, args=(hyp,), kwargs=dict(blob=True)); t0 = time.time()
sam.run_mcmc(p0, nsteps, progress=False)
ch = sam.get_chain(); lp = sam.get_log_prob(); ll = sam.get_blobs()
np.savez_compressed(f'{OUT}/joint_v4_{name}_{hyp}_s{seed}.npz', chain=ch, logp=lp, loglike=ll)
j = np.unravel_index(np.argmax(lp), lp.shape); tot, parts = sysm.loglike(ch[j], hyp, parts=True)
try: tau = emcee.autocorr.integrated_time(ch[nsteps // 3:], quiet=True)
except Exception as ex: tau = str(ex)
log(f'done in {time.time() - t0:.0f}s; max logpost {tot:.2f}; max loglike {np.max(ll):.2f}; acc {np.mean(sam.acceptance_fraction):.2f}')
log('tau', np.round(tau, 0) if not isinstance(tau, str) else tau)
log({k: (round(float(v), 4)) for k, v in parts.items()})
