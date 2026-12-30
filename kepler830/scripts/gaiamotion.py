"""Follows gaiafit.py (needs lsf.pkl): relative proper motion of the pair, and injected pairs in the single stars. Usage: gaiamotion.py <dir>"""
from gaiafit import *; from scipy.optimize import minimize
year=lambda tr:2014.5624+((int(tr)>>17)*204.8e-6/21600-1078.3795)/1461; T0=2017.5
def fit(S,L,p0,move=True,cap=400,nf=600):
    F=Fast(S,L); t=np.array([year(z['tr']) for z in S])-T0
    fun=lambda q:np.minimum(F.chi2((q[0]+(q[3]*t/10 if move else 0))*100,(q[1]+(q[4]*t/10 if move else 0))*100,min(max(q[2],0),1)),cap).sum()+1e4*max(0,q[2]-1)**2+1e4*max(0,-q[2])**2
    i=np.r_[p0[0]/100,p0[1]/100,p0[2],[0,0]][:5 if move else 3]; st=np.r_[.05,.05,.08,.05,.05][:len(i)]; o=minimize(fun,i,method='Nelder-Mead',options=dict(xatol=1e-4,fatol=.05,maxfev=nf,initial_simplex=np.vstack([i]+[i+st*(np.arange(len(i))==k) for k in range(len(i))]))); q=o.x
    return np.r_[q[0]*100,q[1]*100,q[2],(q[3:]*10 if move else [np.nan]*2)],o.fun
def boot(a):
    S,L,p,s=a; rng=np.random.default_rng(s); tr=np.array([z['tr'] for z in S]); u=np.unique(tr); pick=np.concatenate([np.where(tr==t)[0] for t in rng.choice(u,len(u))]); return fit([S[i] for i in pick],L,p,nf=260)[0]
def inj(a):
    n,S,L,sep,pa,dm,s=a; rng=np.random.default_rng(s); S=[z for z in S if np.isfinite(z['th']) and np.isfinite(L[z['k']]).all()]; F=Fast(S,L); X,c,fl,bg=F.chi2(0,0,0,True); f=10**(-.4*dm); E,N=sep*np.sin(np.radians(pa)),sep*np.cos(np.radians(pa)); z_=(E*np.sin(F.th)+N*np.cos(F.th))/PX
    add=np.clip(f*fl[:,None]*F.prof(x-c[:,None]-z_[:,None]),0,None); S2=[dict(z,w=z['w']+rng.poisson(q)) for z,q in zip(S,add)]; r=star((n,S2,L)); return dict(star=n,in_sep=sep,in_pa=pa,in_dm=dm,**{k:r[k] for k in('sep_mas','pa','dG','chi1','chi2','opp_dchi2')})
if __name__=='__main__':
    T,L=pickle.load(open(D+'lsf.pkl','rb')); R={f.split('/')[-1][:-4]:read(f) for f in sorted(glob.glob(D+'lsf/*.csv'))}; R={a:b for a,b in R.items() if len(b)>100}; n=list(R); rng=np.random.default_rng(5); p0=(137.3,36.9,.46)
    with Pool(4) as p:
        for h in(0,1):
            S=[z for z in T if np.isfinite(z['th']) and np.isfinite(L[h][z['k']]).all()]; b,c=fit(S,L[h],p0); _,c0=fit(S,L[h],p0,False); B_=np.array(p.map(boot,[(S,L[h],b,s) for s in range(24)])); t=[year(z['tr']) for z in S]
            print('LSF set',h,'epochs %.2f-%.2f'%(min(t),max(t)),'E %.1f N %.1f mas f %.3f, motion E %.2f N %.2f mas/yr'%tuple(b),'| bootstrap sd',B_.std(0).round(3),'| dchi2 for motion %.0f of %.0f'%(c0-c,c),flush=True)
        A=[(s,R[s],L[1-i%2],sp,rng.uniform(0,360),dm,int(rng.integers(1e9))) for i,s in enumerate(n) for sp,dm in((142,.84),(float(rng.uniform(60,220)),float(rng.uniform(.2,3))))]; Q=pd.DataFrame(p.map(inj,A,chunksize=1))
    Q.to_csv(D+'gaiainject.csv',index=False); Q['dsep']=Q.sep_mas-Q.in_sep; Q['dpa']=(Q.pa-Q.in_pa+180)%360-180; Q['ddm']=Q.dG-Q.in_dm; a=Q[Q.in_sep==142]; print('at 142 mas, 0.84 mag:',a[['dsep','dpa','ddm']].describe().loc[['mean','std','min','max']].round(3).to_string()); print(Q[Q.in_sep!=142].round(2).drop(columns=['star']).to_string())
