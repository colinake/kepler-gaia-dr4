"""Null test of the kepler_scene.py estimator: same-depth dip injected on ALL pixels (i.e. on the blended scene, ~on the host) at fake epochs in the same quarter."""
import glob,sys,numpy as np,pandas as pd,warnings; warnings.filterwarnings('ignore')
from astropy.io import fits; from astropy.wcs import WCS; from scipy.optimize import least_squares
from scipy.special import erf
from multiprocessing import Pool
def prf(x0,y0,s,xx,yy):
    f=lambda u,c:.5*(erf((u+.5-c)/s/2**.5)-erf((u-.5-c)/s/2**.5)); return f(xx,x0)*f(yy,y0)
def est(tt,F,tc,dur,W,hx,hy,deg=1,tin=.35,tout=.75,twin=2.5):
    w=abs(tt-tc)<twin*dur; ti=abs(tt-tc)<tin*dur; oo=w&(abs(tt-tc)>tout*dur); good=np.all(np.isfinite(F[w]),0)
    if ti.sum()<8 or oo.sum()<50: return None
    X=np.vander(tt[oo]-tc,deg+1,increasing=True); Xi=np.vander(tt[ti]-tc,deg+1,increasing=True); F=np.where(good,F,0.); co=np.linalg.lstsq(X,F[oo].reshape(oo.sum(),-1),rcond=None)[0]
    pi=(Xi@co).reshape(-1,*F.shape[1:]); res=F[oo].reshape(oo.sum(),-1)-X@co
    diff=np.mean(pi-F[ti],0); err=(res.std(0)/np.sqrt(ti.sum())).reshape(diff.shape)*np.sqrt(1+ti.sum()/oo.sum()); oot=F[oo].mean(0)
    diff[~good]=np.nan; oot=np.where(good,oot,np.nan); ny,nx=diff.shape; yy,xx=np.mgrid[:ny,:nx]
    wo=1/np.sqrt((.02*np.nan_to_num(oot))**2+np.nanmax(oot)**2*1e-5)
    fit=least_squares(lambda p:((p[0]*prf(p[1],p[2],p[3],xx,yy)+p[4]-oot)*wo)[good],[np.nansum(oot),float(hx),float(hy),.7,0],x_scale=[1e4,.1,.1,.1,10]); a,cx,cy,s,b=fit.x
    iv=np.where(good&(err>0),1/err**2,0); D0=np.nan_to_num(diff)
    T=prf(cx,cy,s,xx,yy); am=(T*D0*iv).sum()/(T*T*iv).sum()
    fr=least_squares(lambda p:((p[0]*prf(p[1],p[2],s,xx,yy)-D0)*np.sqrt(iv)).ravel(),[am,cx,cy],x_scale=[100,.1,.1])
    u=W.pixel_to_world_values(fr.x[1],fr.x[2]); v=W.pixel_to_world_values(cx,cy)
    cov=np.linalg.inv(fr.jac.T@fr.jac); e=np.sqrt(np.diag(cov))[1:]*3.98
    return (u[0]-v[0])*np.cos(np.radians(v[1]))*3600,(u[1]-v[1])*3600,e[0],e[1],2*fr.cost/(int((iv>0).sum())-3)
def quarter(a):
    kn,f=a; k=pd.read_csv('data/koi_cumulative.csv').set_index('kepoi_name').loc[kn]; P,t0,dur,dep=k.koi_period,k.koi_time0bk,k.koi_duration/24,k.koi_depth*1e-6; rows=[]
    H=fits.open(f); D=H[1].data; t=D['TIME']; q=np.isfinite(t)&(D['QUALITY']==0); tt,F0=t[q],D['FLUX'][q].astype(float); W=WCS(H[2].header); hx,hy=W.world_to_pixel_values(k.ra,k.dec)
    for n in np.unique(np.round((tt-t0)/P)):
        tc=t0+n*P
        if not(tt.min()<tc-dur and tt.max()>tc+dur and (abs(tt-tc)<.3*dur).sum()>5): continue
        for deg in(1,2):
            kw=dict() if deg==1 else dict(tout=1.0,twin=3.0); rows.append((kn,H[0].header['QUARTER'],deg,'real',0,*est(tt,F0,tc,dur,W,hx,hy,deg=deg,**kw)))
            for sh in np.arange(tt.min()+3*dur,tt.max()-3*dur,1.3*dur):
                if abs(sh-tc)<4*dur: continue
                F=F0.copy(); F[abs(tt-sh)<.5*dur]*=(1-dep); r=est(tt,F,sh,dur,W,hx,hy,deg=deg,**kw)
                if r: rows.append((kn,H[0].header['QUARTER'],deg,'fake',sh,*r))
    return rows
if __name__=='__main__':
    J=[(kn,f) for kn,kic in(('K05833.01','010850327'),('K02677.01','009958387')) for f in sorted(glob.glob(f'data/kepler_tpf/{kic}/*lpd-targ.fits.gz'))]
    with Pool(4) as p: R=pd.DataFrame(sum(p.map(quarter,J,chunksize=1),[]),columns='koi Q deg kind t dE dN eE eN redchi'.split())
    mad=lambda v:1.48*np.median(abs(v-np.median(v))); o=[]
    for (kn,Q,deg),g in R.groupby(['koi','Q','deg']):
        r=g[g.kind=='real'].iloc[0]; n=g[g.kind=='fake']; o.append(dict(koi=kn,quarter=Q,baseline={1:'linear',2:'quadratic'}[deg],dE=r.dE,dN=r.dN,formal_E=r.eE,formal_N=r.eN,n_fake=len(n),fake_sd_E=mad(n.dE),fake_sd_N=mad(n.dN),frac_fake_larger=(np.hypot(n.dE,n.dN)>=np.hypot(r.dE,r.dN)).mean()))
    o=pd.DataFrame(o).round(3); o.to_csv('roman/data/kepler_null_test.csv',index=False); print(o.to_string())
