"""Could each Roman neighbour be the source of a KOI's dip? Compare its position with Kepler's in-transit difference-image offset."""
import os,numpy as np,pandas as pd
S=os.environ.get('ROMAN_WORK','data/cache/roman')+'/'; SYS=.2; CUT=4.0   # arcsec floor added in quadrature; exclusion in sigma
d=pd.read_csv('roman/data/pilot_detections.csv'); d=d[d.tier=='repeat'][['kepid','name','sep','PA','dF146','gaia_dr4','known']]
d=pd.concat([d,pd.DataFrame([[6443093,'KOI-5284',2.13,221,6.51,False,False],[6443093,'KOI-5284',1.21,62,7.5,False,False]],columns=d.columns)])
c=pd.read_csv('roman/data/pilot_kepler_centroids.csv'); c=c[c.koi_disposition!='FALSE POSITIVE']
g=pd.read_csv(S+'pilot_dr4.csv',header=None,names='sid ra dec pmra pmdec g ep'.split(),comment='s'); k=pd.read_csv('data/koi_cumulative.csv').drop_duplicates('kepid').set_index('kepid'); out=[]
for r in d.itertuples():
    h=k.loc[r.kepid]; q=g[np.hypot((g.ra-h.ra)*np.cos(np.radians(h.dec)),g.dec-h.dec)*3600<1.2].sort_values('g'); pm=np.nan_to_num(q.iloc[0][['pmra','pmdec']].astype(float).values)*.0158   # 2011.0 -> 2026.84
    p=np.array([r.sep*np.sin(np.radians(r.PA)),r.sep*np.cos(np.radians(r.PA))])
    for n,t in c[c.kepid==r.kepid].groupby('kepoi_name'):
        dep=t[t.table=='cumulative'].koi_depth.iloc[0]; need=-2.5*np.log10(dep*1e-6)
        def sig(v): return min((np.hypot((a[f'koi_{m}_mra']-v[0])/np.hypot(a[f'koi_{m}_mra_err'],SYS),(a[f'koi_{m}_mdec']-v[1])/np.hypot(a[f'koi_{m}_mdec_err'],SYS)) for _,a in t.iterrows() for m in('dicco','dikco') if np.isfinite(a[f'koi_{m}_mra'])),default=np.nan)
        s=np.nanmin([sig(p),sig(p+pm)])     # co-moving, or stationary background star (offset was p + pm*dt)
        out.append(dict(kepid=r.kepid,koi=n,disposition=t.koi_disposition.iloc[0],star_sep=r.sep,star_PA=r.PA,dF146=r.dF146,gaia_dr4=r.gaia_dr4,depth_ppm=dep,dmag_needed=need,bright_enough=r.dF146<need,sigma_from_star=s,sigma_from_host=sig(np.zeros(2)),excluded=s>CUT))
o=pd.DataFrame(out); o.round(2).to_csv('roman/data/pilot_centroid_test.csv',index=False)
x=o[o.bright_enough&~o.gaia_dr4]; st=lambda t:t[['kepid','star_sep','star_PA']].drop_duplicates().shape[0]
P=x[x.kepid!=6443093]; print('star-planet pairs bright enough:',len(P),'| stars',st(P),'hosts',P.kepid.nunique()); print('excluded pairs',int(P.excluded.sum()),'| surviving pairs',int((~P.excluded).sum()),'stars',st(P[~P.excluded]),'hosts',P[~P.excluded].kepid.nunique())
print('at 3 sigma instead:',int((P.sigma_from_star<=3).sum()),'survive; at 5:',int((P.sigma_from_star<=5).sum())); print('no centroid:',int(P.sigma_from_star.isna().sum()))
print(x[~x.excluded|(x.kepid==6443093)].sort_values('sigma_from_star').round(2).drop(columns=['bright_enough','gaia_dr4','kepid']).to_string(index=False))
