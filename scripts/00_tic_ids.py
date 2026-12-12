"""KIC -> TIC v8.2 -> Gaia DR2 source_id for every KOI host, via MAST. Drops TIC entries flagged SPLIT/ARTIFACT/DUPLICATE."""
import pandas as pd
from astroquery.mast import Catalogs
koi = pd.read_csv('data/koi_cumulative.csv'); ids = sorted(koi.kepid.unique())
out = []
for i in range(0, len(ids), 500):
    r = Catalogs.query_criteria(catalog='Tic', KIC=[str(x) for x in ids[i:i+500]]).to_pandas()
    out.append(r[['ID','KIC','GAIA','disposition','duplicate_id','Tmag','ra','dec','plx','Teff','rad']])
t = pd.concat(out); t['KIC'] = t.KIC.astype('int64')
t.to_csv('data/tic_for_koi_hosts_raw.csv', index=False)
good = t[t.disposition.isna()].copy()
print('raw rows', len(t), '| clean rows', len(good), '| unique KIC clean', good.KIC.nunique(), 'of', len(ids))
print('KIC with >1 clean TIC row:', (good.KIC.value_counts() > 1).sum(), '| missing GAIA id:', good.GAIA.isna().sum())
good.to_csv('data/tic_for_koi_hosts.csv', index=False)
