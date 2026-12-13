"""Re-check of the RVS omega convention on Kepler false-positive EBs with gaiadr4.rvs_two_body_orbit solutions (responds to
review item 5). Scripts 27-28 put the 'other' conjunction at phase 0.5 from the first, which is wrong for eccentric orbits.
Here both conjunctions are computed from the orbit: companion in front at omega + f = 90 deg, primary in front at 270 deg
(omega = published RVS arg_periastron of the primary). A Kepler eclipse is assigned to a conjunction if within `tol` in phase.
Input: data/eb_timing_rvs_only.csv (scripts 27-28)."""
import numpy as np, pandas as pd
REF = 2457936.875
def M_of_f(f, e):
    E = 2 * np.arctan2(np.sqrt(1 - e) * np.sin(f / 2), np.sqrt(1 + e) * np.cos(f / 2)); return E - e * np.sin(E)
d = pd.read_csv('data/eb_timing_rvs_only.csv'); d = d[d.koi_disposition == 'FALSE POSITIVE'].copy()
res = []
for _, r in d.iterrows():
    P, e, w = r.period, r.eccentricity, np.radians(r.arg_periastron); ph = ((r.T0 - (REF + r.t_periastron)) / P) % 1
    dist = [abs((ph - (M_of_f(fc, e) / (2 * np.pi)) % 1 + 0.5) % 1 - 0.5) for fc in (np.pi / 2 - w, 3 * np.pi / 2 - w)]
    res.append(dict(kepoi_name=r.kepoi_name, P=r.koi_period, e=e, d_companion_front=dist[0], d_primary_front=dist[1],
                    terr=r.t_periastron_error / P))
R = pd.DataFrame(res); R.to_csv('data/eb_conjunction_recheck.csv', index=False)
for tol in (0.03, 0.05, 0.08):
    for lab, sub in (('all', R), ('P>100 d', R[R.P > 100])):
        f = (sub.d_companion_front < tol) & (sub.d_companion_front <= sub.d_primary_front)
        b = (sub.d_primary_front < tol) & (sub.d_primary_front < sub.d_companion_front)
        print(f'tol {tol}: {lab:8s} n={len(sub):2d}  companion-in-front {f.sum():2d}  primary-in-front {b.sum():2d}  neither {len(sub) - f.sum() - b.sum():2d}')
