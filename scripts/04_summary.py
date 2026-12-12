"""One row per KOI host: best DR4 match + every DR4 non-single-star / companion signal.
Then compare flag rates across Kepler dispositions (CONFIRMED / CANDIDATE / FALSE POSITIVE).
False positives and confirmed planets act as controls: a flag only means something if its rate differs between them."""
import os, pandas as pd, numpy as np
L = lambda f: pd.read_parquet(f).rename(columns=str.lower)
koi = pd.read_csv('data/koi_cumulative.csv')
# Host-level disposition: CONFIRMED if any KOI confirmed, else CANDIDATE if any candidate, else FALSE POSITIVE.
rank = {'CONFIRMED': 0, 'CANDIDATE': 1, 'FALSE POSITIVE': 2}
host = (koi.assign(r=koi.koi_disposition.map(rank)).groupby('kepid')
        .agg(disp_rank=('r', 'min'), n_koi=('kepoi_name', 'size'), kepmag=('koi_kepmag', 'first')).reset_index())
host['host_disp'] = host.disp_rank.map({v: k for k, v in rank.items()})

m4 = L('data/dr4_gaia_source_koi_hosts.parquet')
# DR4 sources per host: >1 can mean DR4 resolved what DR3 saw as one source
nsrc = m4.groupby('kepid').source_id.nunique().rename('n_dr4_sources')
best = (m4.assign(pm=~m4.probable_match.astype(bool), ad=m4.dmag34.abs())
          .sort_values(['kepid', 'pm', 'ad', 'sep34_mas']).groupby('kepid').head(1))
best['source_id'] = best.source_id.astype('Int64')   # nullable int: a left join must not turn 19-digit ids into floats
h = host.merge(best, on='kepid', how='left').merge(nsrc, on='kepid', how='left')
assert str(h.source_id.dtype) == 'Int64' and h.source_id.dropna().isin(set(m4.source_id)).all(), 'DR4 id corrupted'

def has(table, col=None):
    f = f'data/dr4_{table}.parquet'
    if not os.path.exists(f): return None
    d = L(f); d = d[d.source_id.isin(h.source_id)]
    return d
flags = {}
for t in ['nss_two_body_orbit', 'nss_acceleration_astro', 'nss_masses', 'nss_multiple_orbits', 'nss_resolved_pair',
          'nss_vim_fl', 'nss_non_linear_spectro', 'gaia_exoplanet_candidates', 'rv_constrained_multiple_systems',
          'rv_combined_orbital_solutions']:
    d = has(t)
    if d is not None:
        h['f_' + t] = h.source_id.isin(d.source_id); flags[t] = d
h['f_ruwe_gt_1p4'] = h.ruwe > 1.4
h['f_multi_peak'] = h.ipd_frac_multi_peak > 5
h['f_dr4_split'] = h.n_dr4_sources > 1
fcols = [c for c in h.columns if c.startswith('f_')]
h['f_any_nss'] = h[[c for c in fcols if c.startswith('f_nss') or c.startswith('f_rv_')]].any(axis=1)
h.to_parquet('data/host_flags.parquet')

matched = h[h.source_id.notna()]
print('hosts', len(h), '| matched to DR4', len(matched))
tab = matched.groupby('host_disp')[fcols + ['f_any_nss']].mean().T * 100
tab['N'] = ''
print((matched.groupby('host_disp').size()).to_string())
print(tab.round(1).drop(columns='N').to_string())
cand = matched[matched.host_disp == 'CANDIDATE']
print('\nCANDIDATE hosts with any NSS solution:', cand.f_any_nss.sum(), '| with gaia_exoplanet_candidates:',
      cand.get('f_gaia_exoplanet_candidates', pd.Series(dtype=bool)).sum())
