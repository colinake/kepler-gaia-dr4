"""Kepler difference-image centroids (DR25 and cumulative KOI tables) for the pilot hosts with repeat Roman neighbours."""
import pandas as pd,requests,io,time
from concurrent.futures import ThreadPoolExecutor
d=pd.read_csv('roman/data/pilot_detections.csv'); ids=sorted(set(d[d.tier=='repeat'].kepid))+[6443093]   # + KOI-5284
cols='kepid,kepoi_name,koi_disposition,koi_period,koi_depth,koi_model_snr,koi_fpflag_co,koi_dicco_mra,koi_dicco_mra_err,koi_dicco_mdec,koi_dicco_mdec_err,koi_dicco_msky,koi_dicco_msky_err,koi_dikco_mra,koi_dikco_mra_err,koi_dikco_mdec,koi_dikco_mdec_err,koi_dikco_msky,koi_dikco_msky_err'
def f(t):
    q=f"select {cols} from {t} where kepid in ({','.join(map(str,ids))})"
    for i in range(2):
        t0=time.time()
        try:
            r=requests.get('https://exoplanetarchive.ipac.caltech.edu/TAP/sync',params=dict(query=q,format='csv'),timeout=50)
            if r.ok and r.text.startswith('kepid'): return pd.read_csv(io.StringIO(r.text)).assign(table=t)
            print(t,r.status_code,r.text[:120].replace('\n',' '),round(time.time()-t0))
        except Exception as e: print(t,repr(e)[:80])
with ThreadPoolExecutor(2) as ex: R=[x for x in ex.map(f,['cumulative','q1_q17_dr25_koi']) if x is not None]
if R: a=pd.concat(R); a.to_csv('roman/data/pilot_kepler_centroids.csv',index=False); print(len(ids),a.groupby('table').kepid.nunique()); print(a[a.kepid==6443093].T.to_string())
