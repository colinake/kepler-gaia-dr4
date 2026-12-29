"""Kepler pixel test: which star lost the light? Scene = host + Gaia neighbours, Gaussian PRF, real pixel grid."""
import os,glob,numpy as np,pandas as pd,warnings; warnings.filterwarnings('ignore')
from astropy.io import fits; from astropy.wcs import WCS; from scipy.optimize import least_squares
from scipy.special import erf
R=''; S=os.environ.get('ROMAN_WORK','data/cache/roman')+'/'
def prf(x0,y0,s,xx,yy):
    f=lambda u,c:.5*(erf((u+.5-c)/s/2**.5)-erf((u-.5-c)/s/2**.5)); return f(xx,x0)*f(yy,y0)
def g2(p,xx,yy): return p[0]*np.exp(-((xx-p[1])**2+(yy-p[2])**2)/2/p[3]**2)+p[4]
def cen(img,w=None,guess=None):
    ny,nx=img.shape; yy,xx=np.mgrid[:ny,:nx]; m=np.isfinite(img); w=np.ones_like(img) if w is None else w
    if guess is None: j=np.nanargmax(np.where(m,img,-np.inf)); guess=(img.flat[j],j%nx,j//nx)
    r=least_squares(lambda p:((g2(p,xx,yy)-img)*w)[m],[*guess,1,0],bounds=([0,0,0,.4,-np.inf],[np.inf,nx-1,ny-1,3,np.inf])); return r.x[1:3]
def run(kn,kic,frame,A,B):
    k=pd.read_csv(R+'data/koi_cumulative.csv').set_index('kepoi_name').loc[kn]; P,t0,dur=k.koi_period,k.koi_time0bk,k.koi_duration/24
    g=pd.read_csv(S+f'gaia/{frame}.csv'); g=g[np.hypot((g.ra-k.ra)*np.cos(np.radians(k.dec)),g.dec-k.dec)*3600<28]
    dt=-5.0; ra=g.ra+np.nan_to_num(g.pmra)*dt/3.6e6/np.cos(np.radians(g.dec)); de=g.dec+np.nan_to_num(g.pmdec)*dt/3.6e6; fl=10**(-.4*g.g.values)
    d=np.hypot((ra-k.ra)*np.cos(np.radians(k.dec)),de-k.dec).values; h=int(np.argmin(d+(g.g.values>k.koi_kepmag+1)*1)); fl=fl/fl[h]
    ox=((ra-ra.iloc[h])*np.cos(np.radians(k.dec))*3600).values; oy=((de-de.iloc[h])*3600).values
    if A is not None:
        ia,ib=[int(np.argmin(np.hypot(ox-r*np.sin(np.radians(p)),oy-r*np.cos(np.radians(p))))) for r,p in(A,B)]
        for i in(ia,ib): print('neighbour G',g.g.values[i],'sep',round(np.hypot(ox[i],oy[i]),2),'PA',round(np.degrees(np.arctan2(ox[i],oy[i]))%360,1),'flux ratio',round(fl[i],4))
    out=[]
    for f in sorted(glob.glob(R+f'data/kepler_tpf/{kic:09d}/*lpd-targ.fits.gz')):
        H=fits.open(f); D=H[1].data; t=D['TIME']; q=np.isfinite(t)&(D['QUALITY']==0)
        for n in np.unique(np.round((t[q]-t0)/P)):
            tc=t0+n*P
            if not(t[q].min()<tc-dur and t[q].max()>tc+dur and (abs(t[q]-tc)<.3*dur).sum()>5): continue
            tt,F=t[q],D['FLUX'][q]; w=abs(tt-tc)<2.5*dur; ti=abs(tt-tc)<.35*dur; oo=w&(abs(tt-tc)>.75*dur); good=np.all(np.isfinite(F[w]),0)
            X=np.c_[np.ones(oo.sum()),tt[oo]-tc]; F=np.where(good,F,0.); co=np.linalg.lstsq(X,F[oo].reshape(oo.sum(),-1),rcond=None)[0]
            pi=(np.c_[np.ones(ti.sum()),tt[ti]-tc]@co).reshape(-1,*F.shape[1:]); res=F[oo].reshape(oo.sum(),-1)-X@co
            diff=np.mean(pi-F[ti],0); err=(res.std(0)/np.sqrt(ti.sum())).reshape(diff.shape)*np.sqrt(1+ti.sum()/oo.sum()); oot=F[oo].mean(0)
            diff[~good]=np.nan; oot=np.where(good,oot,np.nan); ny,nx=diff.shape; yy,xx=np.mgrid[:ny,:nx]
            W=WCS(H[2].header); hx,hy=W.world_to_pixel_values(ra.iloc[h],de.iloc[h]); sx,sy=W.world_to_pixel_values(ra.values,de.values); sx,sy=sx-hx,sy-hy
            scene=lambda p:p[0]*sum(fl[i]*prf(p[1]+sx[i],p[2]+sy[i],p[3],xx,yy) for i in range(len(fl)))+p[4]
            wo=1/np.sqrt((.02*np.nan_to_num(oot))**2+np.nanmax(oot)**2*1e-5)
            fit=least_squares(lambda p:((scene(p)-oot)*wo)[good],[np.nansum(oot),float(hx),float(hy),.7,0],x_scale=[1e4,.1,.1,.1,10]); a,cx,cy,s,b=fit.x
            iv=np.where(good&(err>0),1/err**2,0); D0=np.nan_to_num(diff)
            def c2(x,y):
                T=prf(x,y,s,xx,yy); am=(T*D0*iv).sum()/(T*T*iv).sum(); return ((D0-am*T)**2*iv).sum(),am/a*1e6
            # free position
            fr=least_squares(lambda p:((p[0]*prf(p[1],p[2],s,xx,yy)-D0)*np.sqrt(iv)).ravel(),[c2(cx,cy)[1]*a/1e6,cx,cy],x_scale=[100,.1,.1])
            sky=lambda x,y,x0,y0:((lambda u,v:((u[0]-v[0])*np.cos(np.radians(v[1]))*3600,(u[1]-v[1])*3600))(W.pixel_to_world_values(x,y),W.pixel_to_world_values(x0,y0)))
            cov=np.linalg.inv(fr.jac.T@fr.jac); e=np.sqrt(np.diag(cov))[1:]*3.98
            fx,fy=sky(fr.x[1],fr.x[2],cx,cy); wx,wy=sky(cx,cy,float(hx),float(hy))
            # estimator bias of script 48: noiseless scene, dip on host
            o1=cen(np.where(good,scene(fit.x),np.nan)); d1=cen(np.where(good,a*7e-4*prf(cx,cy,s,xx,yy),np.nan),guess=(1,cx,cy)); bx,by=sky(d1[0],d1[1],o1[0],o1[1])
            r=dict(Q=H[0].header['QUARTER'],sig=s,host_vs_wcs=f'{wx:+.2f},{wy:+.2f}',free=f'{fx:+.2f},{fy:+.2f}',e=f'{e[0]:.2f},{e[1]:.2f}',old_bias=f'{bx:+.2f},{by:+.2f}',chi_free=2*fr.cost,chi_host=c2(cx,cy)[0],dep_host=c2(cx,cy)[1],npix=int((iv>0).sum()))
            if A is not None:
                for nm,i in(('A',ia),('B',ib)): v=c2(cx+sx[i],cy+sy[i]); r['chi_'+nm]=v[0]; r['reqdepth%_'+nm]=v[1]/1e4/fl[i]
            out.append(r)
    pd.DataFrame(out).round(3).to_csv(f'roman/data/kepler_scene_{kn}.csv',index=False); print(kn); print(pd.DataFrame(out).round(2).to_string())
run('K05833.01',10850327,'r0108702030001001011_0001_wfi05_f146',(7.2,148),(7.0,307))
run('K02677.01',9958387,'r0108701016001001007_0002_wfi17_f146',None,None)
