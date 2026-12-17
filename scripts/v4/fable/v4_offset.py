"""KOI-2677 OCC: how far would APOGEE pull the companion-behind conjunction from the Kepler dip?
The joint model forces offset = 0. Here the APOGEE epochs are shifted by -delta (equivalent to the RV orbit's conjunction
occurring delta days AFTER the dip) and everything is re-optimised on a grid of delta -> profile of max logpost.
Also: per-term chi2, v3 optimum vs v4 optimum. cwd = repo."""
import sys
OUT = 'data/joint_v4/fable'
exec(open('scripts/v4/fable/v4_model.py').read())
from scipy.optimize import minimize
s = System4('KOI-2677'); x0 = np.load(OUT + '/best_KOI-2677_OCC_all.npy'); at0 = s.at.copy(); rows = []
x = x0.copy()
for d in [0, 0.05, 0.1, 0.15, 0.2, 0.3, 0.4, 0.6, 0, -0.05, -0.1, -0.2, -0.3, -0.4, -0.6]:
    s.at = at0 - d   # warm start from the neighbouring delta
    for meth in ('Nelder-Mead', 'Powell', 'Nelder-Mead'):
        r = minimize(lambda z: -s.loglike(z, 'OCC'), x, method=meth, options=dict(maxiter=5000, maxfev=5000))
        if np.isfinite(r.fun) and r.fun <= -s.loglike(x, 'OCC'): x = r.x
    tot, p = s.loglike(x, 'OCC', parts=True)
    rows.append(dict(delta_d=d, logpost=tot, chi_lc=p['chi_lc'], chi_ast=p['chi_ast'], chi_ground=p['chi_ground'], chi_rvsK=p['chi_rvsK'], K=p['K'], M2=x[6], e=x[2]**2 + x[3]**2))
    print(rows[-1], flush=True)
R = pd.DataFrame(rows).sort_values('logpost').drop_duplicates('delta_d', keep='last').sort_values('delta_d'); R.to_csv(OUT + '/joint_v4_conj_offset_profile.csv', index=False)
R2_ = R[R.delta_d.abs() <= 0.4]; c = np.polyfit(R2_.delta_d, R2_.logpost, 2); print('parabola: delta_best', -c[1] / (2 * c[0]), 'sigma', np.sqrt(-1 / (2 * c[0])))
