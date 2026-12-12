"""Fetch DR4 orbit elements (t_periastron, arg_periastron, errors) for KOIs whose DR4 two-body period equals the KOI period (or 2x).
Used to test the t_periastron reference-epoch and omega conventions on known eclipsing binaries."""
import sys, numpy as np, pandas as pd
sys.path.insert(0, 'scripts'); from tap import tap_query, GAIA
L = lambda f: pd.read_parquet(f).rename(columns=str.lower)
h = L('data/host_flags.parquet'); koi = pd.read_csv('data/koi_cumulative.csv')
o = L('data/dr4_nss_two_body_orbit.parquet')
k = koi.merge(h[['kepid', 'source_id']], on='kepid').merge(o[['source_id', 'solution_type', 'period']], on='source_id')
r = k.period / k.koi_period
k = k[(abs(r - 1) < .01) | (abs(r / 2 - 1) < .01)]
ids = pd.DataFrame({'sid': k.source_id.unique().astype('int64')})
cols = 'source_id, solution_type, period, period_error, t_periastron, t_periastron_error, eccentricity, eccentricity_error, arg_periastron, arg_periastron_error, inclination, semi_amplitude_primary, significance'
d = tap_query(GAIA, f'select {cols} from gaiadr4.nss_two_body_orbit as o join tap_upload.ids as u on o.source_id = u.sid', upload_df=ids, upload_name='ids')
d.columns = d.columns.str.lower(); d['source_id'] = d.source_id.astype('int64')
out = k[['kepid', 'kepoi_name', 'koi_disposition', 'koi_period', 'koi_time0bk', 'koi_depth', 'source_id']].merge(d, on='source_id')
out.to_csv('data/eb_orbit_test_input.csv', index=False); print(len(out), out.solution_type.value_counts().to_dict())
