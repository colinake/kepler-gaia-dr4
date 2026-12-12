"""Gaia DR2 id (from TIC) -> DR3 id (gaiadr3.dr2_neighbourhood) -> DR4 id + gaia_source columns (gaiadr4.dr3_neighbourhood).
Indexed ID joins in batches, to stay under the Gaia archive's 60 s anonymous limit."""
import sys, pandas as pd
sys.path.insert(0, 'scripts'); from tap import tap_query, GAIA
# Gaia source_ids are 19 digits (> 2**53): read them as text, never as float, or the last digits are silently lost.
tic = pd.read_csv('data/tic_for_koi_hosts.csv', dtype={'GAIA': str}).dropna(subset=['GAIA'])
tic['dr2'] = tic.GAIA.map(int).astype('int64')
assert (tic.dr2.astype(str) == tic.GAIA).all(), 'Gaia DR2 id lost precision'
up = tic[['KIC', 'dr2']].rename(columns={'KIC': 'kepid'})
B = int(sys.argv[1]) if len(sys.argv) > 1 else 250

import os
os.makedirs('data/cache', exist_ok=True)
def batched(df, q, name):
    # Each batch is cached so an interrupted run resumes where it stopped.
    out = []
    for i in range(0, len(df), B):
        f = f'data/cache/{name}_{B}_{i:06d}.parquet'
        if not os.path.exists(f):
            tap_query(GAIA, q, df.iloc[i:i+B]).to_parquet(f)
            print(name, min(i + B, len(df)), '/', len(df), flush=True)
        out.append(pd.read_parquet(f))
    return pd.concat(out, ignore_index=True)

q3 = """SELECT u.kepid, u.dr2, n.dr3_source_id AS dr3, n.angular_distance AS sep23_mas, n.magnitude_difference AS dmag23
FROM tap_upload.hosts u JOIN gaiadr3.dr2_neighbourhood n ON n.dr2_source_id = u.dr2"""
m3 = batched(up, q3, 'dr2_dr3'); m3.to_parquet('data/map_dr2_dr3.parquet')

cols = """g.source_id, g.ra, g.dec, g.phot_g_mean_mag, g.bp_rp, g.parallax, g.parallax_error, g.pmra, g.pmdec, g.ruwe,
 g.astrometric_excess_noise, g.ipd_frac_multi_peak, g.ipd_gof_harmonic_amplitude, g.blended, g.unreliable_astrometry,
 g.astrometric_params, g.radial_velocity, g.radial_velocity_error, g.rv_nb_transits, g.rv_renormalised_gof"""
q4 = f"""SELECT u.kepid, u.dr3, n.angular_distance AS sep34_mas, n.magnitude_difference AS dmag34, n.probable_match, {cols}
FROM tap_upload.hosts u JOIN gaiadr4.dr3_neighbourhood n ON n.dr3_source_id = u.dr3
JOIN gaiadr4.gaia_source g ON g.source_id = n.source_id"""
m4 = batched(m3[['kepid', 'dr3']].drop_duplicates(), q4, 'dr3_dr4'); m4.to_parquet('data/dr4_gaia_source_koi_hosts.parquet')
print('dr3 rows', len(m3), 'hosts', m3.kepid.nunique(), '| dr4 rows', len(m4), 'hosts', m4.kepid.nunique())
