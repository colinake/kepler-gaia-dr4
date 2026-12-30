"""How often would real Kepler noise make a transit look like an occultation (KOI-5833)?
Inject each best-fit model into dip-free Kepler data from the same quarters as the three dips, detrend as in the original analysis, refit BOTH
models with all 12 parameters (light curve + Gaia astrometry + priors), and record D = lnL(OCC) - lnL(TR). Real data: D = 13.7-13.9.
Usage: python roman/scripts/noise_test.py N_PER_TRUTH [seed]"""
import sys; sys.path.insert(0,'roman/scripts'); ARG=list(sys.argv)
exec(open('roman/scripts/noise_core.py').read())
from multiprocessing import Pool
LO=np.array([SY.P0-.05,SY.T00-.3,-.97,-.97,0,.55,.055,.9,.0205,-13.99,.201,.21]); HI=np.array([SY.P0+.05,SY.T00+.3,.97,.97,.199,1.9,.99,2.9,3.99,-2.31,.899,2.9])
XS=np.array([2e-3,5e-3,.05,.05,2e-3,.05,.02,.05,.1,.2,.2,.02]); STEP=np.array([2e-4,4e-4,2e-3,2e-3,3e-4,3e-3,1e-3,4e-3,1e-2,2e-2,2e-2,1e-3])
def resid(x,q,t,f,e,W=None):
    P,Td,ec,w,i,M1,M2,R1,R2,F2,uM,a=SY.geometry(x[:11]); m,Tp=SY.flux(x[:11],q,t); plx=x[11]; rl=(f-m)/e
    T2=Tm(M2); F2G=F2*(bbG(T2)/bbG(SY.s['T1']))/(bb(T2)/bb(SY.s['T1'])); a0=a*Rsun/AU*(M2/(M1+M2)-F2G/(1+F2G))*plx; wd,idg=np.degrees(w),np.degrees(i); o=SY.obs; R=[]
    for dw in(0,180):
        for ii in(idg,180-idg):
            r=np.array([plx-o[0],a0-o[1],(wd+dw-o[2]+180)%360-180,ii-o[3],ec-o[4],P-o[5],wrap(Tp-REF-o[6],P)]); R.append(CH@r)
    ra=min(R,key=lambda v:v@v); (m1,s1),(r1,s2)=SY.pr['M1'],SY.pr['R1']
    return np.r_[rl if W is None else W@rl,ra,(M1-m1)/s1,(R1-r1)/s2]
CH=np.linalg.cholesky(SY.Ci).T
def refit(q,t,f,e,starts,W=None):
    best=None
    for x0 in starts:
        x=np.clip(x0,LO+1e-9,HI-1e-9)
        fun=lambda z:resid(z,q,t,f,e,W)
        def jac(z):
            b=fun(z); J=np.empty((len(b),12))
            for k in range(12):
                u=z.copy(); v=z.copy(); u[k]=min(z[k]+STEP[k],HI[k]); v[k]=max(z[k]-STEP[k],LO[k]); J[:,k]=(fun(u)-fun(v))/(u[k]-v[k])
            return J
        r=least_squares(fun,x,jac=jac,bounds=(LO,HI),x_scale=XS,max_nfev=25,ftol=1e-5,xtol=1e-7)
        if best is None or r.cost<best.cost: best=r
    return best
def starts(q,rng=None):
    x=TH[q].copy(); S=[x]
    if q=='TR':
        for r2,ci in((.12,.0035),(.5,.0085),(1.0,.0095)): y=x.copy(); y[8]=r2; y[4]=ci; S.append(y)      # small central, larger grazing bodies
    else:
        for r2,F in((.8,-7.2),(1.3,-7.1)): y=x.copy(); y[8]=r2; y[9]=F; S.append(y)
    return S
half=max(1.0,2.5*DUR); QUIET={}
for n in EVS:                                                   # dip-free centres in the same continuous stretch of data as each dip
    tc=SY.T00+n*SY.P0; seg=LT[abs(LT-tc)<95]; g=np.where(np.diff(seg)>3)[0]; lo=seg[0]; hi=seg[-1]
    for k in g: lo,hi=(max(lo,seg[k+1]),hi) if seg[k+1]<tc else (lo,min(hi,seg[k]))
    QUIET[n]=[u for u in np.arange(lo+half,hi-half,.35) if abs(u-tc)>half+DUR and (abs(LT-u)<half).sum()>=.8*(EV==n).sum() and (abs(LT-u)<.4*DUR).sum()>=.7*(abs(LT-tc)<.4*DUR).sum()]
def window(n,u,x,q):
    tc=SY.T00+n*SY.P0; m=abs(LT-u)<half; t=LT[m]-u+tc; f=LF[m]*(SY.flux(x[:11],q,t)[0] if q else 1); d=t-tc; oot=abs(d)>.75*DUR
    c=np.polyfit(d[oot],f[oot],2); f=f/np.polyval(c,d); return t,f,np.full(len(t),np.std(f[oot]))
def acf(n):
    A=np.zeros(25); N=0
    for u in QUIET[n][::3]:
        t,f,e=window(n,u,None,None); z=(f-1)/e; k=np.round((t-t[0])/.020434).astype(int); g=np.full(k.max()+1,np.nan); g[k]=z
        A+=[np.nanmean(g[l:]*g[:len(g)-l]) for l in range(25)]; N+=1
    return A/N
def whiten(t,ev,AC):
    n=len(t); C=np.zeros((n,n))
    for v in np.unique(ev):
        ix=np.where(ev==v)[0]; L=np.round(abs(t[ix][:,None]-t[ix][None])/.020434).astype(int); a=AC[v]*np.clip(1-np.arange(25)/25,0,1); C[np.ix_(ix,ix)]=np.where(L<25,a[np.minimum(L,24)],0)
    w,V=np.linalg.eigh(C); w=np.clip(w,.05,None); return (V/np.sqrt(w)).T,-.5*np.log(w).sum()
def both(t,f,e,ev,AC):
    r={q:refit(q,t,f,e,starts(q)) for q in('OCC','TR')}; W,_=whiten(t,ev,AC); g={q:refit(q,t,f,e,[r[q].x],W) for q in r}
    return r['TR'].cost-r['OCC'].cost,g['TR'].cost-g['OCC'].cost,2*r['OCC'].cost,2*r['TR'].cost
def one(a):
    q,seed=a; rng=np.random.default_rng(seed); us=[rng.choice(QUIET[n]) for n in EVS]; w=[window(n,u,TH[q],q) for n,u in zip(EVS,us)]
    t,f,e=[np.concatenate([z[k] for z in w]) for k in range(3)]; ev=np.concatenate([np.full(len(z[0]),n) for z,n in zip(w,EVS)]); return (q,seed,*both(t,f,e,ev,AC))
AC={n:acf(n) for n in EVS}
if __name__=='__main__':
    N=int(ARG[1]); s0=int(ARG[2]) if len(ARG)>2 else 1; tt0=time.time()
    print('quiet windows',{int(n):len(v) for n,v in QUIET.items()},'acf lags 1-6',{int(n):np.round(v[1:7],2).tolist() for n,v in AC.items()})
    r=both(SY.t,SY.f,SY.e,EV,AC); print('REAL D white %.2f, correlated-noise %.2f, chi2 OCC %.1f TR %.1f, %.1fs'%(*r,time.time()-tt0),flush=True)
    with Pool(4) as p: RES=pd.DataFrame(p.imap_unordered(one,[(q,s0*100000+k) for k in range(N) for q in('TR','OCC')]),columns='truth seed D_white D_corr chi_OCC chi_TR'.split())
    RES.round(3).to_csv(f'roman/data/koi5833_noise_test_s{s0}.csv',index=False)
    for q,g in RES.groupby('truth'):
        for c,real in(('D_white',r[0]),('D_corr',r[1])): print(q,c,'n',len(g),'median %.1f sd %.1f range %.1f to %.1f | frac >=real(%.1f): %.3f | frac wrong sign %.3f'%(g[c].median(),g[c].std(),g[c].min(),g[c].max(),real,(g[c]>=real).mean(),((g[c]>0) if q=='TR' else (g[c]<0)).mean()))
    print('%.0fs'%(time.time()-tt0))
