"""KOIs whose host has a DR4 two-body orbit with period equal to (or 2x / 0.5x) the Kepler transit period.
Shuffle test: permute Gaia periods across KOI-orbit pairs to get the chance-match rate."""
import pandas as pd, numpy as np
L = lambda f: pd.read_parquet(f).rename(columns=str.lower)
h = L('data/host_flags.parquet'); koi = pd.read_csv('data/koi_cumulative.csv')
o = L('data/dr4_nss_two_body_orbit.parquet'); ms = L('data/dr4_nss_masses.parquet').drop_duplicates('source_id')
assert o.source_id.dtype == 'int64'
k = koi.merge(h[['kepid', 'source_id', 'host_disp', 'ruwe', 'parallax']], on='kepid').merge(
    o[['source_id', 'solution_type', 'period', 'period_error', 'eccentricity', 'significance']], on='source_id')
r = k.period / k.koi_period
k['match'] = np.select([abs(r - 1) < .02, abs(r / 2 - 1) < .02, abs(2 * r - 1) < .02], ['P=Pkoi', 'P=2Pkoi', 'P=Pkoi/2'], '')
print('KOI-orbit pairs:', len(k)); print(pd.crosstab(k.koi_disposition, k.match).to_string())
nf = k[k.koi_disposition != 'FALSE POSITIVE'].reset_index(drop=True)
rng = np.random.default_rng(1)
obs = (abs(nf.period / nf.koi_period - 1) < .02).sum()
null = np.array([(abs(rng.permutation(nf.period.values) / nf.koi_period.values - 1) < .02).sum() for _ in range(20000)])
print(f'non-FP pairs {len(nf)}: observed {obs}, shuffled mean {null.mean():.2f}, P(null>=obs) = {(null >= obs).mean():.5f}')
out = nf[nf.match == 'P=Pkoi'].merge(ms[['source_id', 'm1', 'm2_lower', 'm2_upper', 'fluxratio_upper']], on='source_id', how='left')
cols = ['kepoi_name', 'kepler_name', 'koi_disposition', 'koi_score', 'koi_period', 'period', 'period_error', 'koi_prad',
        'koi_depth', 'koi_duration', 'solution_type', 'eccentricity', 'significance', 'm1', 'm2_lower', 'm2_upper', 'fluxratio_upper']
out[cols].to_csv('data/period_match_nonFP.csv', index=False); print(out[cols].to_string())
