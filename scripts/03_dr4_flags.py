"""For every matched DR4 source, pull the DR4 tables that can say 'this star is not single' or 'this star has a companion'.
One indexed ID join per table, batched. Saves every row returned (SELECT t.*), one parquet per table."""
import os, sys, pandas as pd
sys.path.insert(0, 'scripts'); from tap import tap_query, GAIA
m4 = pd.read_parquet('data/dr4_gaia_source_koi_hosts.parquet').rename(columns=str.lower)
ids = m4[['kepid', 'source_id']].drop_duplicates()
B = 1000
TABLES = ['nss_two_body_orbit', 'nss_acceleration_astro', 'nss_multiplicity', 'nss_masses', 'nss_multiple_orbits',
          'nss_resolved_pair', 'nss_vim_fl', 'nss_non_linear_spectro', 'gaia_exoplanet_candidates',
          'astrometric_satellite_detections', 'rvs_two_body_orbit', 'rv_constrained_multiple_systems',
          'rv_combined_orbital_solutions', 'vari_eclipsing_binary', 'vari_planetary_transit', 'vari_summary',
          'spurious_signal', 'bh_two_body_orbit', 'resolved_pair_orbit', 'optical_pair']
only = sys.argv[1:] or TABLES
summary = {}
for t in only:
    out = []
    try:
        for i in range(0, len(ids), B):
            f = f'data/cache/flags_{t}_{B}_{i:06d}.parquet'
            if not os.path.exists(f):
                r = tap_query(GAIA, f"SELECT u.kepid, t.* FROM tap_upload.hosts u JOIN gaiadr4.{t} t ON t.source_id = u.source_id",
                              ids.iloc[i:i+B])
                for c in r.columns:
                    if r[c].dtype == object: r[c] = r[c].astype(str)
                r.to_parquet(f)
            out.append(pd.read_parquet(f))
        d = pd.concat(out, ignore_index=True)
        for c in d.columns:   # parquet cannot hold mixed object columns from VOTable arrays
            if d[c].dtype == object: d[c] = d[c].astype(str)
        d.to_parquet(f'data/dr4_{t}.parquet'); summary[t] = (len(d), d.kepid.nunique())
    except Exception as e:
        summary[t] = ('FAIL', str(e).strip().splitlines()[-1][:160] if str(e).strip() else repr(e))
    print(t, summary[t], flush=True)
