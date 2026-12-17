"""Summary of joint model v4 (cwd = repo). Outputs in OUT: joint_v4_evidence.csv, joint_v4_posteriors.csv, joint_v4_derived.csv"""
import sys
OUT = 'data/joint_v4/fable'
exec(open('scripts/v4/fable/v4_model.py').read())
from scipy.optimize import minimize
from multiprocessing import Pool
q = lambda x: f'{np.median(x):.4g} [{np.percentile(x, 16):.4g}, {np.percentile(x, 84):.4g}]'
BURN = 1500
T1KS = {'KOI-2677': 6055.0, 'KOI-5833': S['KOI-5833']['T1']}
def bflux(T, lo, hi):
    l = np.linspace(lo, hi, 200); return np.trapezoid(1 / (l**5 * (np.exp(h * c / (l * kB * T)) - 1)), l)
KEP, KS = (430e-9, 890e-9), (2000e-9, 2300e-9)
CHI = ['chi_lc', 'chi_ast', 'chi_rvsK', 'chi_ground', 'chi_other']

def one(job):
    name, hyp = job; s = System4(name); ev, post = [], []
    zs = [np.load(f) for f in sorted(glob.glob(f'{OUT}/joint_v4_{name}_{hyp}_s*.npz'))]
    top = [z['chain'].reshape(-1, 12)[np.argsort(-z['logp'].ravel())[:3]] for z in zs]
    for f in sorted(glob.glob(f'data/joint_v3_{name}_{hyp}_s*.npz')):       # v3 tops: needed for variants without the ground term
        z = np.load(f); top.append(z['chain'].reshape(-1, 12)[np.argsort(-z['logp'].ravel())[:2]])
    for f in sorted(glob.glob(f'{OUT}/start_{name}_{hyp}_s*.npy')): top.append(np.load(f)[:3, :12])
    top = np.concatenate(top)
    for v, use in VAR.items():
        fn = lambda z: -s.loglike(z, hyp, use=use)
        L = np.array([-fn(x) for x in top]); best = (-np.inf, None)
        for k in np.argsort(-L)[:8]:
            x = top[k]
            for _ in range(2):
                r = minimize(fn, x, method='Nelder-Mead', options=dict(maxiter=4000, maxfev=4000))
                if np.isfinite(r.fun): x = r.x
            if -fn(x) > best[0]: best = (-fn(x), x)
        tot, p = s.loglike(best[1], hyp, parts=True, use=use)
        x = best[1]; e = x[2]**2 + x[3]**2
        row = dict(system=name, hyp=hyp, variant=v, logpost=round(best[0], 2), loglike=round(p['loglike'], 2), logprior=round(p['logprior'], 2),
                   e=round(e, 3), omega=round(np.degrees(np.arctan2(x[3], x[2])) % 360, 1), M2=round(x[6], 3), M1=round(x[5], 2), R1=round(x[7], 2),
                   R2=round(p['R2'], 3), F2_ppm=round(p['F2'] * 1e6, 1), K=round(p['K'], 2), Keff=round(p['Keff'], 2), Td=round(x[1], 4), P=round(x[0], 4))
        row.update({k: round(p[k], 1) for k in CHI})
        np.save(f'{OUT}/best_{name}_{hyp}_{v}.npy', x)
        ev.append(row); print(row, flush=True)
    ch = np.concatenate([z['chain'][BURN:].reshape(-1, 12) for z in zs])
    P, Td, sc, ss, ci, M1, M2, R1, r2, lnF2, uM, plx = ch.T
    e = sc**2 + ss**2; i = np.arccos(ci)
    K = (2 * np.pi * G * Msun / (P * day))**(1 / 3) * M2 * np.sin(i) / (M1 + M2)**(2 / 3) / np.sqrt(1 - e**2) / 1e3
    F2 = np.exp(lnF2); w = np.degrees(np.arctan2(ss, sc)) % 360
    wc = (w - np.degrees(np.angle(np.mean(np.exp(1j * np.radians(w))))) + 180) % 360 - 180   # circular-safe
    w0 = np.degrees(np.angle(np.mean(np.exp(1j * np.radians(w))))) % 360
    d = dict(system=name, hyp=hyp, n=len(ch), e=q(e), omega_deg=f'{(w0 + np.median(wc)) % 360:.4g} [{(w0 + np.percentile(wc, 16)) % 360:.4g}, {(w0 + np.percentile(wc, 84)) % 360:.4g}]',
             incl_deg=q(np.degrees(i)), M1=q(M1), M2=q(M2), R1=q(R1), R2=q(r2 * M2), F2_ppm=q(F2 * 1e6), K_kms=q(K), P=q(P), Td_BJD=f'{np.median(Td):.4f} [{np.percentile(Td, 16):.4f}, {np.percentile(Td, 84):.4f}]')
    # per-seed medians (convergence)
    for z, f in zip(zs, sorted(glob.glob(f'{OUT}/joint_v4_{name}_{hyp}_s*.npz'))):
        c = z['chain'][BURN:].reshape(-1, 12); sd = f.split('_s')[-1][:-4]
        d[f'seed{sd}_e'] = q(c[:, 2]**2 + c[:, 3]**2); d[f'seed{sd}_M2'] = q(c[:, 6]); d[f'seed{sd}_R2'] = q(c[:, 8] * c[:, 6])
        d[f'seed{sd}_maxlogp'] = round(float(z['logp'].max()), 2)
    # split R-hat over (seed x half) for the main parameters
    def rhat(vals):
        m = np.array([v.mean() for v in vals]); W = np.mean([v.var(ddof=1) for v in vals]); n = min(len(v) for v in vals)
        return float(np.sqrt(((n - 1) / n * W + m.var(ddof=1)) / W))
    for lab, fn in [('e', lambda c: c[..., 2]**2 + c[..., 3]**2), ('M2', lambda c: c[..., 6]), ('R2', lambda c: c[..., 8] * c[..., 6]), ('lnF2', lambda c: c[..., 9]), ('Td', lambda c: c[..., 1])]:
        parts = []
        for z in zs:
            c = fn(z['chain'][BURN:]); hN = len(c) // 2; parts += [c[:hN].ravel(), c[hN:].ravel()]
        d['Rhat_' + lab] = round(rhat(parts), 3)
    if hyp == 'OCC':
        idx = slice(None, None, 50)
        ratio = np.array([bflux(Tm(m), *KS) / bflux(T1KS[name], *KS) / (bflux(Tm(m), *KEP) / bflux(T1KS[name], *KEP)) for m in M2[idx]])
        f2b = F2[idx] * ratio; d['Ks_depth_ppm'] = q(f2b / (1 + f2b) * 1e6); d['Ks_over_Kepler'] = q(ratio); d['Kepler_depth_ppm'] = q(F2 / (1 + F2) * 1e6)
        d['T2_K'] = q(Tm(M2))
    post.append(d)
    return ev, post

if __name__ == '__main__':
    with Pool(2) as pool: res = pool.map(one, [(n, h_) for n in ['KOI-2677', 'KOI-5833'] for h_ in ['TR', 'OCC']], chunksize=1)
    ev = sum((r[0] for r in res), []); post = sum((r[1] for r in res), [])
    E = pd.DataFrame(ev); E.to_csv(OUT + '/joint_v4_evidence.csv', index=False)
    W = E.pivot_table(index=['system', 'variant'], columns='hyp', values=['logpost', 'loglike'])
    W[('d', 'logpost')] = W[('logpost', 'OCC')] - W[('logpost', 'TR')]; W[('d', 'loglike')] = W[('loglike', 'OCC')] - W[('loglike', 'TR')]
    print(W.round(2).to_string()); W.round(2).to_csv(OUT + '/joint_v4_dlnL.csv')
    Pd = pd.DataFrame(post); Pd.to_csv(OUT + '/joint_v4_posteriors.csv', index=False); print(Pd.T.to_string())
