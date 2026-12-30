"""Local empirical PSF + single / double star fits to Roman WFI first reads (Level 1).
Image = linearised first resultant minus linearised reference read, times gain, over flat (electrons in one 3.16 s frame).
PSF = cubic B-spline surface on a 1/3-pixel grid, varying linearly across the detector, solved from isolated Gaia stars in the same read."""
import os,warnings; warnings.filterwarnings('ignore')
os.environ.setdefault('OPENBLAS_NUM_THREADS','2')
import numpy as np,pandas as pd,asdf,roman_datamodels as rdm
from scipy.linalg import cho_factor,cho_solve
from scipy.ndimage import map_coordinates,gaussian_filter,maximum_filter
from scipy.optimize import least_squares
W=os.environ['K830_WORK']+'/'                     # raw/ (frames), crds/ (reference files), gaia_cone.csv
TARGET=2077956171962729856; EPOCH=2026.84
FR={'0001':'r0108702036001001014_0001_wfi14_f146','0002':'r0108702036001001014_0002_wfi14_f146'}
H=4; OS=3; M=17; NG=2*M+1                   # stamp half width (px), oversampling, spline grid
yy,xx=np.mgrid[-H:H+1,-H:H+1].astype(float)
def load(f,read=0):
    b=W+'raw/'+FR[f]; a=rdm.open(b+'_uncal.asdf'); c=rdm.open(b+'_cal.asdf')
    L=asdf.open(W+'crds/linearity.asdf')['roman']['coeffs']; C=np.asarray(L[:]).astype(np.float32)
    def lin(im):
        im=im.astype(np.float32); o=C[-1].copy()
        for k in range(len(C)-2,-1,-1): o*=im; o+=C[k]
        return o
    d=np.asarray(a.data); hi=d[read]; lo=np.asarray(a.reference_read) if read==0 else d[read-1]
    gain=np.asarray(asdf.open(W+'crds/gain.asdf')['roman']['data']); im=(lin(hi)-lin(lo))*gain
    fl=np.asarray(asdf.open(W+'crds/flat.asdf')['roman']['data']); im[4:-4,4:-4]/=np.where(np.isfinite(fl)&(fl>.3),fl,1)
    bad=(hi>58000)|~np.isfinite(im); q=np.asarray(c.dq); bad[4:-4,4:-4]|=(q&1024)>0   # 1024 = DEAD
    g=pd.read_csv(W+'gaia_cone.csv'); dt=EPOCH-2016; cd=np.cos(np.radians(g.dec)); w=c.meta.wcs
    x,y=[np.asarray(v) for v in w.invert((g.ra+g.pmra.fillna(0)*dt/3.6e6/cd).values,(g.dec+g.pmdec.fillna(0)*dt/3.6e6).values,with_bounding_box=False)]
    g['x'],g['y']=x+4,y+4; g=g[(x>-60)&(x<4148)&(y>-60)&(y<4148)].reset_index(drop=True)
    return im,bad,g,w
def stars(im,bad,g,gmin,gmax):
    """Isolated Gaia stars with a clean stamp. Neighbours judged from Gaia only."""
    S=[]
    for i in np.where((g.g>gmin)&(g.g<gmax))[0]:
        r=np.hypot(g.x-g.x[i],g.y-g.y[i]); n=(r>0)&(((r<14)&(g.g<g.g[i]+4))|(r<9)|((r<60)&(g.g<g.g[i]-3)))
        if n.any() and g.source_id[i]!=TARGET: continue
        X,Y=int(round(g.x[i])),int(round(g.y[i]))
        if not(12<X<4083 and 12<Y<4083): continue
        X,Y=[(X+k,Y+j) for j,k in [np.unravel_index(np.argmax(im[Y-2:Y+3,X-2:X+3]),(5,5))]][0]; X-=2; Y-=2
        s=im[Y-H:Y+H+1,X-H:X+H+1].astype(float); m=~bad[Y-H:Y+H+1,X-H:X+H+1]
        if m[H-3:H+4,H-3:H+4].mean()<.99 and g.source_id[i]!=TARGET: continue
        S.append(dict(i=i,sid=int(g.source_id[i]),g=g.g[i],col=g.bp_rp[i],ruwe=g.ruwe[i],mp=g.ipd_frac_multi_peak[i],X=X,Y=Y,d=s,m=m,x0=g.x[i]-X,y0=g.y[i]-Y))
    return S
def bsp(t): return np.stack([(1-t)**3,3*t**3-6*t**2+4,-3*t**3+3*t**2+3*t+1,t**3],-1)/6
def rows(px,py):
    """Column indices and weights of the 16 spline coefficients that make the PSF value at offsets (px,py) pixels."""
    a,b=px*OS+M,py*OS+M; i,j=np.floor(a).astype(int),np.floor(b).astype(int); wx,wy=bsp(a-i),bsp(b-j); k=np.arange(-1,3)
    ii=np.clip(i[:,None]+k,0,NG-1); jj=np.clip(j[:,None]+k,0,NG-1)
    return (jj[:,:,None]*NG+ii[:,None,:]).reshape(len(px),-1),(wy[:,:,None]*wx[:,None,:]).reshape(len(px),-1)
def ev(P,dx,dy): return map_coordinates(P,[(yy-dy)*OS+M,(xx-dx)*OS+M],order=3,prefilter=False,mode='nearest')
class PSF:
    def __init__(s,S,k=.055,reg=1e-1,nit=6):
        s.S=S; s.k=k; s.uv=np.array([[1,(q['X']-2048)/2048,(q['Y']-2048)/2048] for q in S]); n=NG*NG
        D=np.diff(np.eye(NG),2,axis=0); Dy,Dx=np.kron(D,np.eye(NG)),np.kron(np.eye(NG),D); mid=lambda a:(a[:-2]*a[1:-1]*a[2:])**(1/3)
        r2=(np.mgrid[-M:M+1,-M:M+1]**2).sum(0)/OS**2; P=np.exp(-r2/2/.75**2); P/=P.sum()/OS**2; s.c=np.r_[P.ravel(),np.zeros(2*n)]
        for q in S: q['p']=(0.,0.)
        for it in range(nit):
            s.N=np.zeros((3*n,3*n)); s.B=np.zeros(3*n); s.part=[]
            for q,uv in zip(S,s.uv):
                q['p'],f,bg,mod,_=fit1(q,s.at(q,uv),k); v=var(mod,k); m=q['m'].ravel(); ix,w=rows((xx-q['p'][0]).ravel()[m],(yy-q['p'][1]).ravel()[m])
                w=w*f/np.sqrt(v.ravel()[m])[:,None]; z=((q['d']-bg).ravel()/np.sqrt(v.ravel()))[m]
                A=np.zeros((m.sum(),n)); np.add.at(A,(np.arange(len(ix))[:,None],ix),w); wt=1.
                if it>1: c2=((q['d']-mod)**2/v)[q['m']].mean(); wt=1/(1+(c2/6)**2)
                s.part.append((wt,A,z)); G=wt*A.T@A; h=wt*A.T@z
                for a in range(3):
                    s.B[a*n:(a+1)*n]+=uv[a]*h
                    for b in range(3): s.N[a*n:(a+1)*n,b*n:(b+1)*n]+=uv[a]*uv[b]*G
            dg=np.diag(s.N)[:n].reshape(NG,NG); dg=gaussian_filter(dg,1.5)+1e-3*np.median(dg)   # penalty follows the local data weight
            s.R=np.kron(np.diag([1,3,3]),reg*(Dy.T@(mid(dg).reshape(-1,1)*Dy)+Dx.T@(mid(dg.T).T.reshape(-1,1)*Dx))); s.R[np.diag_indices(3*n)]+=1e-6*np.tile(dg.ravel(),3)
            s.F=cho_factor(s.N+s.R); s.c=cho_solve(s.F,s.B)
    def at(s,q,uv=None,c=None):
        uv=[1,(q['X']-2048)/2048,(q['Y']-2048)/2048] if uv is None else uv; c=s.c if c is None else c
        return np.tensordot(uv,c.reshape(3,NG,NG),1)
    def loo(s,q):
        """PSF at star q with q itself removed from the solution."""
        j=[k for k,z in enumerate(s.S) if z['sid']==q['sid']]
        if not j: return s.at(q)
        wt,A,z=s.part[j[0]]; uv=s.uv[j[0]]; n=NG*NG; U=np.sqrt(wt)*np.kron(uv,A)
        V=cho_solve(s.F,U.T); h=s.c-V@(np.sqrt(wt)*z)
        return s.at(q,uv,h+V@np.linalg.solve(np.eye(len(U))-U@V,U@h))   # Woodbury down-date
def var(mod,k):
    m=np.clip(mod-min(mod.min(),0),0,None); return m+2*(5.4*1.85)**2+(k*maximum_filter(m,3))**2   # photon + read noise + PSF error (fraction k of the brightest adjacent pixel)
def linf(d,m,T,v,pos=True):
    w=1/np.sqrt(v[m]); A=np.stack([t[m]*w for t in T]+[w],1); z=d[m]*w; f=np.linalg.lstsq(A,z,rcond=None)[0]
    if pos and len(T)==2 and f[1]<0: f2=np.linalg.lstsq(A[:,[0,2]],z,rcond=None)[0]; f=np.array([f2[0],0,f2[1]])
    return f,A@f-z
def fit1(q,P,k,v=None):
    d,m=q['d'],q['m']; p=np.array(q.get('p',(0.,0.))); fix=v is not None; v=var(d,k) if v is None else v
    for r in range(1 if fix else 2):
        o=least_squares(lambda t:linf(d,m,[ev(P,*t)],v)[1],p,method='lm',max_nfev=60); p=np.clip(o.x,-2,2); f,_=linf(d,m,[ev(P,*p)],v); mod=f[0]*ev(P,*p)+f[1]
        if not fix: v=var(mod,k)
    return tuple(p),f[0],f[1],mod,float(((d-mod)**2/v)[m].sum())
def fit2(q,P,k,sep=(.8,1.4,2.2),npa=8):
    """Two stars. Same variance for both hypotheses (from the data-smoothed double model), returns chi2 of each."""
    d,m=q['d'],q['m']; p1,f1,b1,mod,_=fit1(q,P,k); v=var(mod,k); best=None
    fun=lambda t:linf(d,m,[ev(P,t[0],t[1]),ev(P,t[0]+t[2],t[1]+t[3])],v)[1]
    def run(v):
        G=[]
        for s in sep:
            for a in np.arange(npa)*2*np.pi/npa:
                u=np.array([s*np.cos(a),s*np.sin(a)]); t=np.r_[np.array(p1)-.33*u,u]; r=linf(d,m,[ev(P,t[0],t[1]),ev(P,t[0]+t[2],t[1]+t[3])],v)[1]; G.append((r@r,t))
        G.sort(key=lambda z:z[0]); return min((least_squares(fun,t,method='trf',bounds=([-3]*4,[3,3,3.5,3.5]),max_nfev=60) for _,t in G[:4]),key=lambda o:o.cost)
    o=run(v)
    for _ in range(2):
        t=o.x; T=[ev(P,t[0],t[1]),ev(P,t[0]+t[2],t[1]+t[3])]; f,_r=linf(d,m,T,v); mod=f[0]*T[0]+f[1]*T[1]+f[2]; v=var(mod,k)
        fun=lambda t:linf(d,m,[ev(P,t[0],t[1]),ev(P,t[0]+t[2],t[1]+t[3])],v)[1]; o=least_squares(fun,t,method='trf',bounds=([-3]*4,[3,3,3.5,3.5]),max_nfev=60)
    t=o.x; T=[ev(P,t[0],t[1]),ev(P,t[0]+t[2],t[1]+t[3])]; f,_r=linf(d,m,T,v); c2=float(2*o.cost); p,fs,_,ms,c1=fit1(q,P,k,v)
    x,y,dx,dy=t; F1,F2=f[0],f[1]
    if F2>F1: x,y,dx,dy,F1,F2=x+dx,y+dy,-dx,-dy,F2,F1
    J=o.jac; C=np.linalg.pinv(J.T@J)
    return dict(c1=c1,c2=c2,n=int(m.sum()),x=x,y=y,dx=dx,dy=dy,f1=F1,f2=F2,dm=-2.5*np.log10(max(F2,1e-9)/F1),sep_px=np.hypot(dx,dy),e_dx=C[2,2]**.5,e_dy=C[3,3]**.5,mod2=f[0]*T[0]+f[1]*T[1]+f[2],mod1=ms,v=v)
def sky(w,q,r):
    """Pixel offset to sky offset: separation (arcsec), PA (deg east of north), through the frame WCS."""
    a=w(q['X']+r['x']-4,q['Y']+r['y']-4); b=w(q['X']+r['x']+r['dx']-4,q['Y']+r['y']+r['dy']-4)
    e=(b[0]-a[0])*np.cos(np.radians(a[1]))*3600; n=(b[1]-a[1])*3600; return float(np.hypot(e,n)),float(np.degrees(np.arctan2(e,n))%360),float(e),float(n)
