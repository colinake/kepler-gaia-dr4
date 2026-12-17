"""Summary for v4 (like repo scripts/45, improved): per variant, re-optimise from v4 chain tops AND v3 chain tops (the TR
optimum without ground RVs can be far from the v4 TR chain), NM then Powell. Posteriors, Ks depth, conjunction offset,
per-term chi2 vs v3, convergence (tau, R-hat between seeds). Run with cwd = repo. Pool(2)."""
import sys, glob, numpy as np, pandas as pd
OUT = 'data/joint_v4/opus'
_a = list(sys.argv); exec(open('scripts/v4/opus/v4_model.py').read()); sys.argv = _a
from scipy.optimize import minimize, least_squares
import emcee
VAR = {'lc_ast': ('chi_lc', 'chi_ast', 'chi_other'), 'lc_ast_rvs': ('chi_lc', 'chi_ast', 'chi_other', 'chi_rvsK'),
       'lc_ast_ground': ('chi_lc', 'chi_ast', 'chi_other', 'chi_ground'), 'all': USE4}
V3USE = ('chi_lc', 'chi_ast', 'chi_rvsK', 'chi_arch_v3', 'chi_other')
q = lambda x: f'{np.median(x):.4g} [{np.percentile(x, 16):.4g}, {np.percentile(x, 84):.4g}]'
T1KS = {'KOI-2677': 6055.0, 'KOI-5833': S['KOI-5833']['T1']}
BANDS = {'Kepler': (430e-9, 890e-9), 'Ks': (2000e-9, 2300e-9)}
def bflux(T, lo, hi):
    l = np.linspace(lo, hi, 200); return np.trapezoid(1 / (l**5 * (np.exp(h * c / (l * kB * T)) - 1)), l)
def Kof(P, e, ci, M1, M2):
    return (2 * np.pi * G * Msun / (P * day))**(1 / 3) * M2 * np.sqrt(1 - ci**2) / (M1 + M2)**(2 / 3) / np.sqrt(1 - e**2) / 1e3

def rhat(chains):   # chains: list of (n, d) arrays, one per seed
    n = min(len(x) for x in chains); X = np.array([x[:n] for x in chains]); m = len(X)
    W = X.var(axis=1, ddof=1).mean(0); B = n * X.mean(1).var(axis=0, ddof=1)
    return np.sqrt(((n - 1) / n * W + B / n) / W)

def one(job):
    name, hyp = job; s = System4(name); ev, post, misc = [], [], {}
    files = sorted(glob.glob(f'{OUT}/v4_{name}_{hyp}_s*.npz')); zs = [np.load(f) for f in files]
    tops = [z['chain'].reshape(-1, 12)[np.argsort(-z['logp'].ravel())[:2]] for z in zs]
    for f in sorted(glob.glob(f'data/joint_v3_{name}_{hyp}_s*.npz')):
        z = np.load(f); tops.append(z['chain'].reshape(-1, 12)[np.argsort(-z['logp'].ravel())[:1]])
    top = np.concatenate(tops); best_all = None
    for v, use in VAR.items():
        best = (-np.inf, None)
        for x in top:
            for meth in ('Nelder-Mead', 'Powell'):
                r = minimize(lambda z: -s.loglike(z, hyp, use=use), x, method=meth, options=dict(maxiter=3000, maxfev=3000))
                if np.isfinite(r.fun): x = r.x
            Lx = s.loglike(x, hyp, use=use)
            if Lx > best[0]: best = (Lx, x)
        tot, parts = s.loglike(best[1], hyp, parts=True, use=use)
        P, Td, sc, ss, ci, M1, M2, R1, r2, lnF2, uM, plx = best[1]
        row = dict(system=name, hyp=hyp, variant=v, logpost=round(best[0], 2), loglike=round(parts['loglike'], 2), logprior=round(parts['logprior'], 2),
                   e=round(sc**2 + ss**2, 3), omega=round(np.degrees(np.arctan2(ss, sc)) % 360, 1), M2=round(M2, 3), R2=round(parts['R2'], 3),
                   F2_ppm=round(parts['F2'] * 1e6), K=round(parts['K'], 2), Keff=round(parts['Keff'], 2))
        for k in ('chi_lc', 'chi_ast', 'chi_rvsK', 'chi_ground', 'chi_other', 'chi_arch_v3'): row[k] = round(parts[k], 2)
        ev.append(row); print(row, flush=True)
        if v == 'all': best_all = best[1]
    # posteriors (second half of each chain)
    chs = [z['chain'][z['chain'].shape[0] // 2:].reshape(-1, 12) for z in zs]; ch = np.concatenate(chs)
    P, Td, sc, ss, ci, M1, M2, R1, r2, lnF2, uM, plx = ch.T; e = sc**2 + ss**2; F2 = np.exp(lnF2)
    K = Kof(P, e, ci, M1, M2)
    pr = dict(system=name, hyp=hyp, n=len(ch), P=q(P), Td_minus_KeplerT0_min=q((Td - s.T00) * 1440), e=q(e), omega_deg=q(np.degrees(np.arctan2(ss, sc)) % 360),
              incl_deg=q(np.degrees(np.arccos(ci))), M1=q(M1), R1=q(R1), M2=q(M2), R2=q(r2 * M2), F2_ppm=q(F2 * 1e6), K_kms=q(K), plx=q(plx))
    if hyp == 'OCC':
        T1 = T1KS[name]; sub = np.arange(0, len(ch), max(1, len(ch) // 3000))
        rat = np.array([bflux(Tm(m), *BANDS['Ks']) / bflux(T1, *BANDS['Ks']) / (bflux(Tm(m), *BANDS['Kepler']) / bflux(T1, *BANDS['Kepler'])) for m in M2[sub]])
        fks = F2[sub] * rat; pr['Ks_depth_ppm'] = q(fks / (1 + fks) * 1e6); pr['Ks_over_Kepler_ratio'] = q(rat)
        pr['companion_Teff_K'] = q(Tm(M2))
    post.append(pr)
    # convergence
    misc['tau'] = {}
    for f, z in zip(files, zs):
        try: misc['tau'][f.split('_')[-1]] = np.round(emcee.autocorr.integrated_time(z['chain'][z['chain'].shape[0] // 3:], quiet=True), 0).tolist()
        except Exception as ex: misc['tau'][f] = str(ex)
        misc.setdefault('maxlogp', {})[f.split('_')[-1]] = round(float(z['logp'].max()), 2)
    if len(chs) > 1:
        tr = lambda c: np.column_stack([c[:, 0], c[:, 1], c[:, 2]**2 + c[:, 3]**2, np.degrees(np.arctan2(c[:, 3], c[:, 2])) % 360, c[:, 4], c[:, 5], c[:, 6], c[:, 7], c[:, 8] * c[:, 6], c[:, 9], c[:, 10], c[:, 11]])
        misc['rhat(P,Td,e,w,ci,M1,M2,R1,R2,lnF2,uM,plx)'] = np.round(rhat([tr(c) for c in chs]), 3).tolist()
    # conjunction pull (KOI-2677): with P, e, w, K fixed at the 'all' MAP, fit APOGEE alone for Tp (and gamma);
    # the companion-behind conjunction implied minus the model dip time Td.
    if name == 'KOI-2677':
        P, Td, sc, ss, ci, M1, M2, R1, r2, lnF2, uM, plx = best_all; e = sc**2 + ss**2; w = np.arctan2(ss, sc)
        Kb = Kof(P, e, ci, M1, M2); fc = (1.5 * np.pi if hyp == 'OCC' else 0.5 * np.pi) - w; Tp0 = Td - M_of_f(fc, e) / (2 * np.pi) * P
        fb = 1.5 * np.pi - w; dTb = M_of_f(fb, e) / (2 * np.pi) * P      # behind conjunction = Tp + dTb
        r = least_squares(lambda p: (APO_V - rv_model(APO_BJD, P, p[0], e, w, Kb) - p[1]) / APO_S, [Tp0, 7.0])
        J = r.jac; cov = np.linalg.inv(J.T @ J); tb = r.x[0] + dTb
        off = wrap(tb - Td, P)
        misc['behind_conj_from_APOGEE_minus_Td_d'] = (round(off, 4), round(np.sqrt(cov[0, 0]), 4))
        misc['behind_conj_model_minus_Td_d'] = round(wrap(Tp0 + dTb - Td, P), 5)
    return ev, post, {f'{name}_{hyp}': misc}

if __name__ == '__main__':
    from multiprocessing import Pool
    with Pool(2) as pool: res = pool.map(one, [(n, hh) for n in ['KOI-2677', 'KOI-5833'] for hh in ['OCC', 'TR']])
    ev = sum((r[0] for r in res), []); post = sum((r[1] for r in res), []); misc = {}
    for r in res: misc.update(r[2])
    E = pd.DataFrame(ev); E.to_csv(f'{OUT}/v4_evidence.csv', index=False)
    W = E.pivot_table(index=['system', 'variant'], columns='hyp', values=['logpost', 'loglike'])
    W[('d', 'logpost')] = W[('logpost', 'OCC')] - W[('logpost', 'TR')]; W[('d', 'loglike')] = W[('loglike', 'OCC')] - W[('loglike', 'TR')]
    pd.set_option('display.width', 250); print(W.round(2).to_string())
    Pd = pd.DataFrame(post); Pd.to_csv(f'{OUT}/v4_posteriors.csv', index=False); print(Pd.T.to_string())
    import json; json.dump(misc, open(f'{OUT}/v4_diagnostics.json', 'w'), indent=1); print(json.dumps(misc, indent=1))
