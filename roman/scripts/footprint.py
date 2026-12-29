import pandas as pd,numpy as np,time
from concurrent.futures import ThreadPoolExecutor
import os
from caom3 import go
S=os.environ.get('ROMAN_WORK','data/cache/roman')+'/'
from matplotlib.path import Path
pats=[f'%r0108{v}%wfi{d:02d}%' for v in ('701','702') for d in range(1,19)]+['%r01043%','%r01007%']
def f(p):
    for i in range(2):
        try:
            j=go([dict(paramName='obs_id',values=[],freeText=p)],n=20000,t=45); return p,j['status'],pd.DataFrame(j['data'])
        except Exception as e: s=repr(e)[:80]
    return p,s,pd.DataFrame()
t=time.time()
with ThreadPoolExecutor(8) as ex: R=list(ex.map(f,pats))
print('t',time.time()-t); print([(p,s,len(d)) for p,s,d in R if s!='COMPLETE' or len(d)==0]); A=pd.concat([d for *_,d in R]).drop_duplicates('obs_id'); A.to_parquet(S+'frames.parquet'); print(len(A)); print(A.groupby([A.obs_id.str[:8],'filters']).size())
k=pd.read_csv('data/koi_cumulative.csv').set_index('kepoi_name')
p=pd.read_csv('data/period_match_nonFP.csv')
A=A[A.s_region.str.startswith('POLYGON')]
poly=[np.array(s.split()[1:],float).reshape(-1,2) for s in A.s_region.str.replace('POLYGON ICRS','POLYGON')]
rows=[]
for n in dict.fromkeys(p.kepoi_name):
    r=k.loc[n]; hit=[o for o,P in zip(A.obs_id,poly) if abs(P[0,1]-r.dec)<.4 and Path(P).contains_point((r.ra,r.dec))]
    print(n,r.koi_kepmag,r.koi_disposition,hit); rows+=[(n,h) for h in hit]
pd.DataFrame(rows,columns=['koi','obs']).to_csv('roman/data/lead_frames.csv',index=False)
B=A[A.obs_id.str.contains('r0108702030')&A.obs_id.str.contains('wfi05')].sort_values('t_min'); print(B[['obs_id','t_min','s_ra','s_dec']].to_string())
