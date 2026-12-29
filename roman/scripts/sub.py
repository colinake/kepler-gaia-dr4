import os
os.environ['OMP_NUM_THREADS']='1'
import sys,pickle,json,numpy as np,pandas as pd,warnings; warnings.filterwarnings('ignore')
from scipy.ndimage import shift as nshift, spline_filter
from multiprocessing import Pool
S=os.environ.get('ROMAN_WORK','data/cache/roman')+'/'; H=50; PX=0.11
yy,xx=np.mgrid[-H:H+1,-H:H+1].astype(float)
ZONES=[(.45,1.1),(.9,1.6),(1.3,2.1),(1.8,2.9),(2.6,4.0)]   # arcsec
def clean(s):
    c=s['c'].astype(float).copy(); bad=~np.isfinite(c)|((s['q']&1)>0)
    for X,Y,G in s['nb']:
        dg=G-s['g']; r=2.5 if G>19.5 else 4 if G>18 else 6 if G>16.5 else 10
        bad|=(xx-X)**2+(yy-Y)**2<r*r
    return c,bad
def flux_model(st):
    G=np.array([s['g'] for s in st]); B=np.array([s['bprp'] for s in st]); F=[]
    for s in st:
        c,b=clean(s); r=np.hypot(xx-(s['x']-s['X']),yy-(s['y']-s['Y'])); ann=np.nanmedian(c[(r>16)&(r<24)&~b]); F.append(np.nansum(np.where(b,0,c-ann)[r<10])/.93) # ~7% outside 1.1"
    y=np.log10(np.clip(F,1,None))+.4*G; ok=np.isfinite(y)&np.isfinite(B)&(G<18)
    for _ in range(5):
        p=np.polyfit(B[ok],y[ok],2); r=y-np.polyval(p,B); ok&=abs(r)<3*1.48*np.median(abs(r[ok])+1e-9)
    return p,r[ok].std()*2.5
def align(ref,dx,dy):
    c,b=ref; f=c.copy(); f[b]=0
    w=nshift((~b).astype(float),(dy,dx),order=1,cval=0); 
    med=f; # fill bad by symmetric neighbours is unsafe; mask instead
    return nshift(f,(dy,dx),order=3,cval=0), w<.98
def solve(A,b):
    try: return np.linalg.solve(A,b)
    except np.linalg.LinAlgError: return np.linalg.lstsq(A,b,rcond=None)[0]
def reduce(t,refs,K=25,inject=None):
    """returns residual image, using refs; inject=(stamp-image already in t frame) added before reduction"""
    c,b=clean(t); 
    if inject is not None: c=c+inject
    fx,fy=t['x']-t['X'],t['y']-t['Y']; R=np.hypot(xx-fx,yy-fy)*PX
    ann=(R>.8)&(R<4.0)
    P=[];M=[]
    for r in refs:
        im,m=align(r['cl'],fx-(r['x']-r['X']),fy-(r['y']-r['Y'])); P.append(im); M.append(m)
    P=np.array(P); M=np.array(M)
    # scale each to target, robustly
    med=None; keep=[]
    for i in range(len(P)):
        g=ann&~b&~M[i]; w=1/np.clip(c[g],2,None); a=(P[i][g]*c[g]*w).sum()/(P[i][g]**2*w).sum(); P[i]*=a; keep.append(a)
    P[M]=np.nan; med=np.nanmedian(P,0)
    # reject outlier refs / their unknown companions
    for i in range(len(P)):
        d=P[i]-med; sc=1.48*np.nanmedian(abs(d[ann])); loc=np.abs(d)>8*np.maximum(sc,.05*np.abs(med)+1); P[i][loc]=np.nan
    P=np.where(np.isfinite(P),P,med); P=np.nan_to_num(P)
    sig=np.sqrt(np.clip(med,0,None)/28*1.0+0.25+(.03*np.clip(med,0,None))**2)
    gy,gx=np.gradient(np.nan_to_num(med)); res=np.full_like(c,np.nan); rk=np.full_like(c,9e9)
    for lo,hi in ZONES:
        z=(R>=lo-.25)&(R<hi+.25); g=z&~b
        if g.sum()<60: continue
        tru=(R>=lo)&(R<hi)
        # rank refs by closeness in zone
        q=np.nanmean(((P-c)[:,g]/sig[g])**2,1); idx=np.argsort(q)[:K]
        A=np.vstack([P[idx].reshape(len(idx),-1),gx.ravel(),gy.ravel(),np.ones(gx.size)]); A=np.nan_to_num(A)
        W=1/sig[g]; Ag=A[:,g.ravel()]*W; yv=c[g]*W; nr=np.sqrt((Ag**2).mean(1)); nr[nr==0]=1; Ag/=nr[:,None]
        ok=np.ones(yv.size,bool)
        for _ in range(4):
            co=solve(Ag[:,ok]@Ag[:,ok].T+np.eye(len(Ag))*3e-3*ok.sum()*.1,Ag[:,ok]@yv[ok]); rr=yv-co@Ag; s=1.48*np.median(abs(rr)); ok=abs(rr)<4*s
        mod=(co/nr)@A; mod=mod.reshape(c.shape)
        d=np.abs(R-(lo+hi)/2); u=tru&(d<rk); res[u]=(c-mod)[u]; rk[u]=d[u]
    res[b]=np.nan
    return res,R
def stamp_kernel(st):
    """phase-binned empirical unsaturated PSF, 4x4 subpixel phases, 13x13, unit total flux"""
    ps={}
    for s in st:
        if s['g']>18: continue
        c,b=clean(s); fx,fy=s['x']-s['X'],s['y']-s['Y']; r=np.hypot(xx-fx,yy-fy); a=np.nanmedian(c[(r>16)&(r<24)&~b]); f=np.nansum(np.where(b,0,c-a)[r<10])/.93
        ps.setdefault((int((fx+.5)*3)%3,int((fy+.5)*3)%3),[]).append(((c-a)/f)[H-7:H+8,H-7:H+8])
    return {k:np.nan_to_num(np.nanmedian(v,0)) for k,v in ps.items()},{k:len(v) for k,v in ps.items()}
def put(ker,x,y,F):
    im=np.zeros((2*H+1,)*2); X,Y=int(round(x)),int(round(y)); k=ker[(int((x-X+.5)*3)%3,int((y-Y+.5)*3)%3)]
    im[H+Y-7:H+Y+8,H+X-7:H+X+8]=k*F; return im
def mfilter(res,R,ker):
    """flux estimate at every pixel by matched filter with local-annulus noise; S/N map"""
    k=np.mean([v for v in ker.values()],0)[4:11,4:11]; from scipy.signal import fftconvolve as fc
    g=np.isfinite(res); s=np.full(res.shape,np.nan)
    rb=np.arange(.4,4.1,.1)
    for r in rb:
        a=(abs(R-r)<.12)&g
        if a.sum()>8: s[(abs(R-r)<=.051)]=1.48*np.median(abs(res[a]-np.median(res[a])))
    iv=np.where(g&np.isfinite(s),1/np.nan_to_num(s,nan=1e9)**2,0); num=fc(np.nan_to_num(res)*iv,k[::-1,::-1],mode='same'); den=fc(iv,(k**2)[::-1,::-1],mode='same')
    full=fc(np.where(g,1.,0),(k**2)[::-1,::-1],mode='same')/(k**2).sum(); F=num/np.clip(den,1e-30,None); sn=num/np.sqrt(np.clip(den,1e-30,None)); F[full<.6]=np.nan; sn[full<.6]=np.nan
    # empirical renormalisation: scatter of sn in annulus
    for r in rb:
        a=(abs(R-r)<.15)&np.isfinite(sn); 
        if a.sum()>8: sc=max(1.48*np.median(abs(sn[a]-np.median(sn[a]))),1e-9); u=(abs(R-r)<=.051); sn[u]=(sn[u])/sc
    return F,sn
def load(tgt,koi):
    L=pickle.load(open(S+f'lib/{tgt}.pkl','rb')); st=pickle.load(open(S+f'lib/{tgt}_st.pkl','rb'))
    k=pd.read_csv('data/koi_cumulative.csv').set_index('kepoi_name').loc[koi]
    d=[np.hypot((s['ra']-k.ra)*np.cos(np.radians(k.dec)),s['dec']-k.dec)*3600 if s['obs']==tgt else 99 for s in L]; i=int(np.argmin(d)); T=L.pop(i); assert d[i]<1.5,d[i]
    # drop refs with a bright Gaia neighbour within 3.3" 
    ok=[]
    for s in L:
        n=s['nb']; r=np.hypot(n[:,0],n[:,1]); 
        if ((r<35)&(n[:,2]<s['g']+3)).any(): continue
        s['cl']=clean(s); ok.append(s)
    return T,ok,st
