"""Unsaturated isolated star stamps (injection PSF) and wing-to-total flux calibration, from target frame + same-exposure-block frames."""
import sys,pickle,numpy as np,pandas as pd,warnings; warnings.filterwarnings('ignore')
import roman_datamodels as rdm
from gprefetch import near,S
H=50
tgt=sys.argv[1]; out=[]
for o in near(tgt,int(sys.argv[2]))[0]:
    try: g=pd.read_csv(S+f'gaia/{o}.csv'); dm=rdm.open(S+f'raw/{o}_cal.asdf')
    except Exception: continue
    m=dm.meta; dt=m.exposure.start_time.jyear-2016
    ra=(g.ra+np.nan_to_num(g.pmra)*dt/3.6e6/np.cos(np.radians(g.dec))).values; de=(g.dec+np.nan_to_num(g.pmdec)*dt/3.6e6).values
    x,y=[np.asarray(v) for v in m.wcs.invert(ra,de,with_bounding_box=False)]
    d=np.array(dm.data,np.float32)+(np.nan_to_num(np.array(dm.dumo,np.float32)) if o.startswith('r0108701') else 0); q=np.array(dm.dq); b=np.nanmedian(d); G=g.g.values
    for i in np.where((G>15.6)&(G<18.6))[0]:
        X,Y=int(round(x[i])),int(round(y[i]))
        if not(H<=X<4088-H and H<=Y<4088-H): continue
        s=np.hypot(x-x[i],y-y[i]); 
        if ((s>.5)&(s<30)&(G<20.5)).any() or ((s>.5)&(s<150)&(G<G[i]-1.5)).any(): continue
        sl=np.s_[Y-H:Y+H+1,X-H:X+H+1]; c=d[sl]-b; qq=q[sl]
        if ((qq[H-4:H+5,H-4:H+5]&3)>0).any(): continue
        nb=(s>.5)&(s<95); out.append(dict(obs=o,g=G[i],bprp=g.bp_rp[i],x=x[i],y=y[i],X=X,Y=Y,c=c,q=qq,nb=np.c_[x[nb]-X,y[nb]-Y,G[nb]]))
pickle.dump(out,open(S+f'lib/{tgt}_st.pkl','wb'))
yy,xx=np.mgrid[-H:H+1,-H:H+1]
print(tgt,len(out)); 
for s in sorted(out,key=lambda s:s['g'])[:12]:
    r=np.hypot(xx-(s['x']-s['X']),yy-(s['y']-s['Y'])); print(round(s['g'],2),round(s['bprp'],2),s['obs'][-22:-5],'F(r<12px)=%.0f peak=%.0f'%(np.nansum(s['c'][r<12]),np.nanmax(s['c'][H-2:H+3,H-2:H+3])))
