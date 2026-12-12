"""Same fits as scripts/20, but with the companion's size fixed to a red dwarf of the Gaia mass (R2 ~ M2, k = R2/R1)
and, for occultation, the red dwarf's Kepler-band linear limb darkening fixed at 0.5 or 0.7 (typical M dwarf, rough).
Question: can a REALISTIC red dwarf produce the observed shape, either hidden behind the star or passing in front?"""
import sys, numpy as np, pandas as pd
sys.argv = ['x', 'none']; S = {}
exec(open('scripts/20_shape_test.py').read().split("TARGETS = [")[0], S)
model, prepare, least_squares = S['model'], S['prepare'], S['least_squares']
koi = pd.read_csv('data/koi_cumulative.csv').set_index('kepoi_name'); rng = np.random.default_rng(6)
CASES = {'Kepler-11 g (control)': (6541920, 'K00157.05', (0.40, 0.26), 1.0, [0.10, 0.19]), 'KOI-2677': (9958387, 'K02677.01', (0.31, 0.30), 1.85, [0.21, 0.35, 0.50]),
         'KOI-5833': (10850327, 'K05833.01', (0.32, 0.29), 1.68, [0.09, 0.17, 0.26])}
def fit_fixed(kind, t, f, e, ev, tcs, T14h, depth, ld, kfix, uMfix=None):
    nev = len(tcs); best = None
    for trial in range(12):
        x0 = list(tcs + rng.normal(0, .005, nev)) + [rng.uniform(0, 1 + kfix), np.log(T14h / 48 * rng.uniform(.4, 1.6)), kfix]
        lo = list(tcs - .1) + [0, np.log(.01), kfix - 1e-7]; hi = list(tcs + .1) + [2.5, np.log(5), kfix + 1e-7]
        if kind == 'occultation': x0 += [depth * rng.uniform(1, 2), uMfix]; lo += [1e-5, uMfix - 1e-7]; hi += [.3, uMfix + 1e-7]
        x0 = np.clip(x0, np.array(lo) + 1e-8, np.array(hi) - 1e-8)
        r = least_squares(lambda th: (f - model(th, kind, t, ev, nev, ld)) / e, x0, bounds=(lo, hi), x_scale='jac', max_nfev=3000)
        if best is None or r.cost < best.cost: best = r
    return best
rows = []
for name in sys.argv[1:] if len(sys.argv) > 1 and sys.argv[1] != 'none' else CASES:
    kic, kn, ld, R1, masses = CASES[name]; k = koi.loc[kn]
    t, f, e, ev, tcs = prepare(kic, k.koi_period, k.koi_time0bk, k.koi_duration); nev = len(tcs)
    for m2 in masses:
        kk = m2 / R1
        for kind, uM in [('occultation', 0.5), ('occultation', 0.7), ('transit_fixedLD', None)]:
            r = fit_fixed(kind, t, f, e, ev, tcs, k.koi_duration, k.koi_depth * 1e-6, ld, kk, uM)
            b, ltau = r.x[nev:nev + 2]
            v = R1 * 6.957e5 / (np.exp(ltau) * 86400)   # tau is in days
            rows.append(dict(target=name, M2=m2, k=round(kk, 3), model=kind + (f' uM={uM}' if uM is not None else ''), chi2=round(2 * r.cost, 1),
                             b=round(b, 3), sky_speed_kms=round(v, 1), F2=round(r.x[nev + 3], 5) if kind == 'occultation' else None))
            print(rows[-1], flush=True)
pd.DataFrame(rows).to_csv('data/shape_test_physical.csv', mode='a', index=False, header=not __import__('os').path.exists('data/shape_test_physical.csv'))
