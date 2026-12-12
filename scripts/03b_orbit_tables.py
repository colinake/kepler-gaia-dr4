"""nss_two_body_orbit and rvs_two_body_orbit with explicit column lists.
The archive's VOTable for nss_two_body_orbit declares 'original_solution_types' as char '50x', which astropy rejects."""
import os, sys, pandas as pd
sys.path.insert(0, 'scripts'); from tap import tap_query, GAIA
m4 = pd.read_parquet('data/dr4_gaia_source_koi_hosts.parquet').rename(columns=str.lower)
ids = m4[['kepid', 'source_id']].drop_duplicates(); B = 1000
SPEC = {
 'nss_two_body_orbit': """t.source_id, t.solution_type, t.significance, t.gof, t.flags, t.period, t.period_error, t.eccentricity,
   t.eccentricity_error, t.inclination, t.semi_major_axis, t.semi_major_axis_error, t.mass_function, t.semi_amplitude_primary,
   t.semi_amplitude_secondary, t.center_of_mass_velocity, t.astrometric_jitter, t.bootstrap_probability, t.largest_gap_in_phase""",
 'rvs_two_body_orbit': "t.*",
}
for t, cols in SPEC.items():
    out = []
    try:
        for i in range(0, len(ids), B):
            f = f'data/cache/flags_{t}_{B}_{i:06d}.parquet'
            if not os.path.exists(f):
                r = tap_query(GAIA, f"SELECT u.kepid, {cols} FROM tap_upload.hosts u JOIN gaiadr4.{t} t ON t.source_id = u.source_id", ids.iloc[i:i+B])
                for c in r.columns:
                    if r[c].dtype == object: r[c] = r[c].astype(str)
                r.to_parquet(f)
            out.append(pd.read_parquet(f))
        d = pd.concat(out, ignore_index=True); d.to_parquet(f'data/dr4_{t}.parquet'); print(t, len(d), d.kepid.nunique(), flush=True)
    except Exception as e:
        print(t, 'FAIL', str(e)[:1500], flush=True)
