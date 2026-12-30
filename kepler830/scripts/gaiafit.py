"""Pair fit to Gaia DR4 epoch images (AF2-AF9, along-scan profiles). Line spread function from nearby single stars of similar G and colour, one per CCD strip, telescope and CCD row.
Each window has a free centre and flux, so only the image shape carries the signal. Usage: gaiafit.py <dir with target.csv and lsf/>"""
import sys,csv,glob,pickle,numpy as np,pandas as pd; from scipy.optimize import least_squares,minimize_scalar; from multiprocessing import Pool
csv.field_size_limit(10**9); D=sys.argv[1]+'/'; PX=58.93; FAC=1
def arr(s,t=float): return np.array([t(x) if x.strip() not in('','NaN') else np.nan for x in s.strip().strip('()').split(',')])
def read(f):
    out=[]
    for r in csv.DictReader(l for l in open(f) if not l.startswith('#')):
        na,nc=arr(r['n_samp_al']),arr(r['n_samp_ac']); s=arr(r['af19_samples']); th=arr(r['scan_pos_angle']); g=arr(r['gates']); bg=arr(r['background']); o=0; sp,sz=arr(r['sample_pos_al']),arr(r['sample_size_al']); pfa=float(r['parallax_factor_al'] or 'nan'); t=int(r['transit_id'])/2**17
        if len(s)!=int((na*nc)[1:].sum()): continue      # af19_samples starts at AF1; element 0 of the per-CCD arrays is the sky mapper
        for k in range(1,len(na)):
            n=int(na[k]*nc[k]); w=s[o:o+n]; o+=n
            if k==1 or nc[k]!=1 or len(w)<n or not np.isfinite(w).all(): continue
            p=int(np.argmax(w))
            if g[k]!=0 or p<4 or p>n-5: continue
            fov=(int(r['transit_id'])>>15)&1; out.append(dict(k=(k-2)*14+fov*7+int(r['ccd_row'])-1,row=int(r['ccd_row']),tr=r['transit_id'],al=sp[k]+(p-0)*sz[k],sz=sz[k],pf=pfa,w=w[p-4:p+5],th=np.radians(th[k]) if len(th)>k else np.nan))
    return out
KN=np.arange(-9,9.01,.5)                          # LSF spline knots, samples
def B(u):                                          # cubic B-spline basis at offsets u (samples)
    a=(np.asarray(u,float)-KN[0])/.5; i=np.floor(a).astype(int); t=a-i; W=np.stack([(1-t)**3,3*t**3-6*t**2+4,-3*t**3+3*t**2+3*t+1,t**3],-1)/6
    M=np.zeros(a.shape+(len(KN),)); 
    for j in range(4): np.put_along_axis(M,np.clip(i-1+j,0,len(KN)-1)[...,None],np.take_along_axis(M,np.clip(i-1+j,0,len(KN)-1)[...,None],-1)+W[...,j][...,None],-1)
    return M
x=np.arange(-4,5.)
def var(w,e): m=np.clip(w,10,None); return m*1.+16+(e*np.maximum(np.maximum(m,np.r_[m[1:],0]),np.r_[0,m[:-1]]))**2
E0=.02
def fitw(z,c,w,f):
    """One window: free centre, flux, background, for a pair with along-scan offset z (samples) and flux ratio f. Returns chi2."""
    v=var(w,E0); q=1/np.sqrt(v)
    def go(c0):
        m=(B(x-c0)@c+(f*(B(x-c0-z)@c) if f>0 else 0)); A=np.stack([m*q,q],1); s,_,_,_=np.linalg.lstsq(A,w*q,rcond=None); return ((A@s-w*q)**2).sum(),s
    cm=(w*x).sum()/w.sum(); cs=np.linspace(cm-1.6,cm+1.6,9); i=int(np.argmin([go(t)[0] for t in cs])); o=minimize_scalar(lambda t:go(t)[0],bounds=(cs[max(i-1,0)],cs[min(i+1,8)]),method='bounded',options=dict(xatol=2e-3)); return o.fun,o.x,go(o.x)[1]
def lsf(stars,k,nit=6):
    """Least-squares spline LSF from all windows with key k; centres and fluxes re-solved each pass."""
    W=[z for s in stars for z in s if z['k']==k]; Dm=np.diff(np.eye(len(KN)),2,axis=0); c=np.exp(-KN**2/2/.9**2); c/=c.sum()*.5
    if len(W)<8: return c*np.nan
    for it in range(nit):
        F=Fast(W,{j:c for j in range(112)}); X,cc,fl,bg=F.chi2(0,0,0,True); N=np.zeros((len(KN),)*2); b=np.zeros(len(KN)); wt=F.q**2*(fl**2/(1+(X/40)**2))[:,None]
        for i in range(len(W)): A=B(x-cc[i]); N+=A.T@(wt[i][:,None]*A); b+=A.T@(wt[i]*(F.w[i]-bg[i])/fl[i])
        c=np.linalg.solve(N+3e-3*np.median(np.diag(N))*Dm.T@Dm+1e-9*np.eye(len(KN))*N.max(),b); c/=c.sum()*.5
    return c
FG=np.arange(-9,9,.01)
class Fast:
    """All windows of a star at once: same model as fitw, free centre found on two nested grids plus a parabola."""
    def __init__(s,S,L):
        s.w=np.array([z['w'] for z in S]); s.q=1/np.sqrt(np.array([var(w,E0) for w in s.w])); s.th=np.array([z['th'] for z in S]); s.k=np.array([z['k'] for z in S])
        s.T=np.array([B(FG)@L[k] for k in range(112)]); s.cm=(s.w*x).sum(1)/s.w.sum(1)
    def prof(s,u): i=(u-FG[0])/.01; j=np.clip(i.astype(int),0,len(FG)-2); t=i-j; K=s.k.reshape((-1,)+(1,)*(u.ndim-1)); return s.T[K,j]*(1-t)+s.T[K,j+1]*t
    def at(s,c,z,f):                               # c: windows x centres
        u=x-c[:,:,None]; m=s.prof(u)+(f*s.prof(u-z[:,None,None]) if f>0 else 0); q=s.q[:,None,:]; w=s.w[:,None,:]
        a=(m*m*q*q).sum(2); b=(m*q*q).sum(2); d=(q*q).sum(2)*np.ones_like(a); e=(m*w*q*q).sum(2); g=(w*q*q).sum(2)*np.ones_like(a); D_=a*d-b*b
        fl=(e*d-b*g)/D_; bg=(a*g-b*e)/D_; X=((w-fl[:,:,None]*m-bg[:,:,None])**2*q*q).sum(2); ok=(D_>1e-6*a*d)&(fl>0); s.fb=fl,bg; return np.where(ok,X,1e6)   # refuse degenerate or negative-flux solutions
    def chi2(s,E,N,f,full=False):
        z=(E*np.sin(s.th)+N*np.cos(s.th))/PX; c0=s.cm
        for h,n in((.4,4),(.1,3),(.02,4)):
            g=c0[:,None]+h*np.arange(-n,n+1); X=s.at(g,z,f); i=np.argmin(X,1); c0=g[np.arange(len(g)),i]
        if full: j=np.arange(len(g)); return X[j,i],c0,s.fb[0][j,i],s.fb[1][j,i]
        i=np.clip(i,1,X.shape[1]-2); r=np.arange(len(g)); y0,y1,y2=X[r,i-1],X[r,i],X[r,i+1]; den=y0-2*y1+y2
        good=(den>0)&(np.maximum(y0,y2)<1e5); return np.where(good,np.maximum(y1-(y0-y2)**2/8/np.where(good,den,1),0),X.min(1))
def star(a):
    n,S,L=a; S=[z for z in S if np.isfinite(z['th']) and np.isfinite(L[z['k']]).all()]; F=Fast(S,L); one=F.chi2(0,0,0); cap=lambda p:np.minimum(F.chi2(*p),400).sum(); G=[]
    for r in(60,90,120,160):
        for pa in range(0,360,20):
            for f in(.1,.3,.6): p=(r*np.sin(np.radians(pa)),r*np.cos(np.radians(pa)),f); G.append((cap(p),p))
    G.sort(); from scipy.optimize import minimize; sols=[]
    fun=lambda q:cap((q[0]*100,q[1]*100,np.clip(q[2],0,1)))+1e4*max(0,q[2]-1)**2+1e4*max(0,-q[2])**2
    top=[G[0][1]]; opp=[p for _,p in G if (p[0]*top[0][0]+p[1]*top[0][1])<0]; top+=[G[1][1],opp[0]]
    for p in top:
        i=np.array([p[0]/100,p[1]/100,p[2]]); sols.append(minimize(fun,i,method='Nelder-Mead',options=dict(xatol=5e-4,fatol=.05,maxfev=300,initial_simplex=np.array([i,i+[.15,0,0],i+[0,.15,0],i+[0,0,.12]]))))
    o=min(sols,key=lambda o:o.fun); E,N,f=o.x[0]*100,o.x[1]*100,np.clip(o.x[2],1e-3,1); tr=np.array([z['tr'] for z in S]); X1=np.minimum(one,400); X2=np.minimum(F.chi2(E,N,f),400)
    r=dict(star=n,nwin=len(S),ntr=len(set(tr)),chi1=X1.sum(),med1=np.median(one),med2=np.median(X2),chi2=X2.sum(),sep_mas=np.hypot(E,N),pa=np.degrees(np.arctan2(E,N))%360,f=f,dG=-2.5*np.log10(f),E=E,N=N,opp_dchi2=sols[2].fun-o.fun,opp_pa=np.degrees(np.arctan2(sols[2].x[0],sols[2].x[1]))%360,opp_f=sols[2].x[2])
    if 'target' in n:                                # transit bootstrap
        rng=np.random.default_rng(3); u=sorted(set(tr)); ix={t:np.where(tr==t)[0] for t in u}; bs=[]
        for _ in range(25):
            s=np.concatenate([ix[t] for t in rng.choice(u,len(u))]); H=Fast([S[i] for i in s],L); m=minimize(lambda q:np.minimum(H.chi2(q[0]*100,q[1]*100,np.clip(q[2],0,1)),400).sum()+1e4*max(0,q[2]-1)**2,o.x,method='Nelder-Mead',options=dict(xatol=1e-3,fatol=.2,maxfev=120)); bs.append(m.x)
        bs=np.array(bs); r.update(e_sep=np.std(np.hypot(bs[:,0],bs[:,1])*100),e_pa=np.std(np.degrees(np.arctan2(bs[:,0],bs[:,1]))),e_dG=np.std(-2.5*np.log10(np.clip(bs[:,2],1e-3,1))))
    return r
if __name__=='__main__':
    T=read(D+'target.csv'); R={f.split('/')[-1][:-4]:read(f) for f in sorted(glob.glob(D+'lsf/*.csv'))}; R={a:b for a,b in R.items() if len(b)>100}; print('target windows',len(T),'single stars',len(R),flush=True)
    n=list(R); half=[n[::2],n[1::2]]                     # half-split: a control star is never fitted with an LSF it helped to build
    with Pool(4) as p:
        J=[([R[s] for s in h],k) for h in half for k in range(112)]; o=p.starmap(lsf,J); L=[{k:o[i*112+k] for k in range(112)} for i in(0,1)]
        A=[('target_A',T,L[0]),('target_B',T,L[1])]+[(s,R[s],L[1]) for s in half[0]]+[(s,R[s],L[0]) for s in half[1]]; print('lsf done',flush=True); pickle.dump((T,L),open(D+'lsf.pkl','wb')); Q=pd.DataFrame(p.map(star,A,chunksize=1))
    Q.to_csv(D+'gaiafit.csv',index=False); print(Q.round(3).to_string())
