"""Own check of the K01377 binary: first-read (unsaturated) images, elongation vs nearby stars, separate from the binary fit in the blind re-analysis."""
import sys,glob,asdf,numpy as np,pandas as pd,warnings; warnings.filterwarnings('ignore')
import roman_datamodels as rdm
from multiprocessing import Pool
B=__import__('os').environ['ROMAN_WORK']+'/blind/'   # L2 frames in roman/, Gaia tables in gaia_dr3/, L1 *_uncal.asdf in work/
def go(o):
    dm=rdm.open(B+f'roman/{o}_cal.asdf'); g=pd.read_csv(B+f'gaia_dr3/{o}.csv'); dt=2026.84-2016
    x,y=[np.asarray(v) for v in dm.meta.wcs.invert((g.ra+np.nan_to_num(g.pmra)*dt/3.6e6/np.cos(np.radians(g.dec))).values,(g.dec+np.nan_to_num(g.pmdec)*dt/3.6e6).values,with_bounding_box=False)]
    f=[z for z in glob.glob(B+f'work/**/{o}*',recursive=True) if 'uncal' in z][0]; a=rdm.open(f); d=np.asarray(a.data).astype(float); print(o,f.split('/')[-1],d.shape)
    im=d[1]-d[0]; off=(im.shape[-1]-4088)//2 if im.shape[-1]==4096 else (4 if im.shape[0]==4096 else 0); R=[]
    t=int(np.argmin(np.hypot((g.ra-295.05429)*np.cos(np.radians(42.757)),g.dec-42.75684)))
    for i in np.where((g.g<g.g[t]+1.2)&(g.g>g.g[t]-.6))[0]:
        X,Y=int(round(x[i]))+off,int(round(y[i]))+off
        if not(30<X<im.shape[1]-30 and 30<Y<im.shape[0]-30): continue
        s=np.hypot(x-x[i],y-y[i]); 
        if ((s>.5)&(s<12)&(g.g<g.g[i]+3)).any(): continue
        c=im[Y-9:Y+10,X-9:X+10]; bg=np.median(np.r_[c[0],c[-1],c[:,0],c[:,-1]]); c=c-bg; yy,xx=np.mgrid[-9:10,-9:10]; cx=cy=0.
        for _ in range(12):
            w=np.exp(-((xx-cx)**2+(yy-cy)**2)/2/1.8**2)*c; S=w.sum(); cx+=((xx-cx)*w).sum()/S; cy+=((yy-cy)*w).sum()/S
            if not np.isfinite(cx) or np.hypot(cx,cy)>3: break
        else:
            m=[(w*u).sum()/S for u in((xx-cx)**2,(yy-cy)**2,(xx-cx)*(yy-cy))]; e1=(m[0]-m[1]);e2=2*m[2]; R.append((i==t,g.g[i],m[0]+m[1],e1,e2,c.max()))
    R=pd.DataFrame(R,columns='T g size e1 e2 peak'.split()); q=R[~R['T']]; T=R[R['T']].iloc[0]; mad=lambda v:1.48*np.median(abs(v-np.median(v)))
    print(o,'n',len(q),'peak',T.peak,*[f"{k}: target {T[k]:.3f} med {q[k].median():.3f} scatter {mad(q[k]):.3f} = {(T[k]-q[k].median())/mad(q[k]):.1f}sig rank {(q[k]<T[k]).mean():.3f};" for k in('size','e1','e2')])
if __name__=='__main__':
    with Pool(2) as p: p.map(go,['r0108702036001001014_0001_wfi14_f146','r0108702036001001014_0002_wfi14_f146'])
