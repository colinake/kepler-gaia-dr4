"""All-sky test of the omega convention: sources with BOTH an astrometric-only DR4 orbit (nss_two_body_orbit, Orbital)
and an RV-only orbit (rvs_two_body_orbit) at the same period. Distribution of omega_astro - omega_RV.
Also: the RVS-only orbits of Kepler false-positive EBs, tested like script 27 (companion in front at omega+f = 90 deg)."""
import sys, numpy as np, pandas as pd
sys.path.insert(0, 'scripts'); from tap import tap_query, GAIA
q = """select a.source_id, a.period as p_a, a.period_error as pe_a, a.eccentricity as e_a, a.arg_periastron as w_a, a.arg_periastron_error as we_a,
 a.t_periastron as tp_a, a.significance as sig_a, r.period as p_r, r.eccentricity as e_r, r.arg_periastron as w_r, r.arg_periastron_error as we_r,
 r.t_periastron as tp_r, r.semi_amplitude_primary as k_r, r.semi_amplitude_primary_error as ke_r
 from gaiadr4.nss_two_body_orbit as a join gaiadr4.rvs_two_body_orbit as r on a.source_id = r.source_id
 where a.solution_type = 'Orbital' and a.significance > 5"""
d = tap_query(GAIA, q); d.columns = d.columns.str.lower(); d['source_id'] = d.source_id.astype(str)
d = d[abs(d.p_a / d.p_r - 1) < 0.02]
d['dw'] = (d.w_a - d.w_r) % 360; d['dw_err'] = np.hypot(d.we_a, d.we_r)
good = d[(d.dw_err < 30) & (d.e_a > 0.1) & (d.e_r > 0.1) & (d.k_r / d.ke_r > 3)]
print('pairs at same period:', len(d), ' well constrained:', len(good))
h, edges = np.histogram(good.dw, bins=np.arange(0, 361, 30)); print('omega_astro - omega_RV histogram (30 deg bins):', dict(zip(edges[:-1].astype(int), h)))
near180 = (abs(good.dw - 180) < 45).mean(); near0 = ((good.dw < 45) | (good.dw > 315)).mean()
print(f'within 45 deg of 180: {near180:.2f}; within 45 deg of 0: {near0:.2f}')
# periastron times should agree if both use the same reference epoch (mod period)
dtp = ((good.tp_a - good.tp_r) / good.p_r + .5) % 1 - .5; print('median |t_periastron difference| in phase:', round(abs(dtp).median(), 3))
good.to_csv('data/omega_convention_allsky.csv.gz', index=False)

# RVS-only orbits (rvs_two_body_orbit, the table used for KOI-2677/5833 in script 18) of Kepler false-positive EBs
sys.argv = ['x']; exec(open('scripts/27_eb_timing_test.py').read().split("REFS =")[0])   # reuse tconj, resid and input table d
ids = pd.DataFrame({'sid': d.source_id.unique().astype('int64')})
r = tap_query(GAIA, 'select r.source_id, r.period, r.eccentricity, r.arg_periastron, r.t_periastron, r.t_periastron_error from gaiadr4.rvs_two_body_orbit as r join tap_upload.ids as u on r.source_id = u.sid',
              upload_df=ids, upload_name='ids')
r.columns = r.columns.str.lower(); r['source_id'] = r.source_id.astype('int64')
m = d.drop_duplicates('kepoi_name')[['kepoi_name', 'koi_disposition', 'koi_period', 'T0', 'source_id']].merge(r, on='source_id')
m = m[(abs(m.period / m.koi_period - 1) < .01) | (abs(m.period / m.koi_period / 2 - 1) < .01)]
m['res'] = resid(tconj(m.t_periastron + 2457936.875, m.period, m.eccentricity, m.arg_periastron), m.T0, m.koi_period)
fp = m[m.koi_disposition == 'FALSE POSITIVE']
print(f'RVS-only orbits of Kepler FP EBs: n={len(fp)}; within 0.05 of companion-in-front: {(abs(fp.res) < .05).mean():.2f}; near the other conjunction: {(abs(abs(fp.res) - .5) < .05).mean():.2f}; median |phase| {abs(fp.res).median():.3f}')
print(m[m.koi_disposition != 'FALSE POSITIVE'][['kepoi_name', 'period', 'eccentricity', 'res']].round(3).to_string(index=False))
m.to_csv('data/eb_timing_rvs_only.csv', index=False)
