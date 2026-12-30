"""Joint fit of both Roman frames (shared sky offset and flux ratio), same fit on every comparison star seen in both frames, and injected pairs.
Usage: joint.py real | joint.py inject <seed>"""
import sys,pickle; from functools import lru_cache; from pairlib import *; from multiprocessing import Pool
def jac(w,q):
    X,Y=q['X']-4,q['Y']-4; a,b,c=[np.array(w(X+i,Y+j)) for i,j in((0,0),(1,0),(0,1))]; cd=np.cos(np.radians(a[1])); return np.linalg.inv(np.array([[(b[0]-a[0])*cd,(c[0]-a[0])*cd],[b[1]-a[1],c[1]-a[1]]])*3600)
def jfit(Q,P,J,k,starts=8):
    V=[]; p0=[]; c1=0
    for q,p in zip(Q,P): z=fit1(q,p,k); V.append(var(z[3],k)); p0.append(z[0])
    def res(t,V,full=False):
        o=[]; F=[]
        for i,(q,p,j,v) in enumerate(zip(Q,P,J,V)):
            d=j@t[:2]; x0,y0=t[3+2*i],t[4+2*i]; T=ev(p,x0,y0)+t[2]*ev(p,x0+d[0],y0+d[1]); f,r=linf(q['d'],q['m'],[T],v); o.append(r); F.append(f[0]*T+f[1])
        return (np.concatenate(o),F) if full else np.concatenate(o)
    B=([-.35,-.35,0]+[-3]*2*len(Q),[.35,.35,1.]+[3]*2*len(Q)); G=[]
    for s in(.09,.17):
        for a in np.arange(starts)*2*np.pi/starts:
            e,n=s*np.sin(a),s*np.cos(a); t=[e,n,.5]; 
            for i in range(len(Q)): t+=list(np.array(p0[i])-.33*(J[i]@[e,n]))
            r=res(np.array(t),V); G.append((r@r,t))
    G.sort(key=lambda z:z[0]); run=lambda t,V:least_squares(res,np.clip(t,np.array(B[0])+1e-6,np.array(B[1])-1e-6),args=(V,),bounds=B,max_nfev=40)
    o=min((run(t,V) for _,t in G[:3]),key=lambda o:o.cost)
    for _ in range(2): V=[var(m,k) for m in res(o.x,V,True)[1]]; o=run(o.x,V)
    c1=sum(fit1(q,p,k,v)[4] for q,p,v in zip(Q,P,V)); E,N,f=o.x[:3]; C=np.linalg.pinv(o.jac.T@o.jac)*max(1,2*o.cost/(len(o.fun)-3-4*len(Q)))
    return dict(chi1=c1,chi2=2*o.cost,n=len(o.fun),E=E,N=N,f=f,dm=-2.5*np.log10(max(f,1e-4)),sep=np.hypot(E,N),pa=np.degrees(np.arctan2(E,N))%360,eE=C[0,0]**.5,eN=C[1,1]**.5,ef=C[2,2]**.5)
def real(s):
    Q=[D[f][1][s] for f in D]; P=[D[f][0].loo(q) for f,q in zip(D,Q)]; J=[jac(WC[f],q) for f,q in zip(D,Q)]; k=.055; r=jfit(Q,P,J,k); r.update(sid=s,g=Q[0]['g'],ruwe=Q[0]['ruwe'],mp=Q[0]['mp'],target=s==TARGET)
    for i,f in enumerate(D): z=jfit([Q[i]],[P[i]],[J[i]],k); r.update({f'{a}_{f}':z[a] for a in('chi1','chi2','sep','pa','dm')})
    return r
def inject(a):
    s,sep,pa,dm,seed=a; rng=np.random.default_rng(seed); Q=[dict(D[f][1][s]) for f in D]; P=[psfloo(f,s) for f in D]; J=[jac(WC[f],q) for f,q in zip(D,Q)]; f=10**(-.4*dm); en=sep*np.array([np.sin(np.radians(pa)),np.cos(np.radians(pa))])
    for q,p,j in zip(Q,P,J):
        z=fit1(q,p,.055); d=j@en; add=np.clip(f*z[1]*ev(p,z[0][0]+d[0],z[0][1]+d[1]),0,None); q['d']=q['d']+rng.poisson(add); q['p']=tuple(np.array(z[0])+d*f/(1+f))
    r=jfit(Q,P,J,.055); return dict(sid=s,g=Q[0]['g'],in_sep=sep,in_pa=pa,in_dm=dm,**r)
@lru_cache(maxsize=8)
def psfloo(f,s): return D[f][0].loo(D[f][1][s])
def profile():
    """chi2 of the target against signed separation along the best axis, and against flux ratio, everything else free."""
    Q=[D[f][1][TARGET] for f in D]; P=[D[f][0].at(q) for f,q in zip(D,Q)]; J=[jac(WC[f],q) for f,q in zip(D,Q)]; b=jfit(Q,P,J,.055); V=[]
    for q,p,j in zip(Q,P,J): z=fit2(q,p,.055); V.append(z['v'])
    def chi(sg,pa,f):
        e=sg*np.array([np.sin(np.radians(pa)),np.cos(np.radians(pa))]); c=0
        for q,p,j,v in zip(Q,P,J,V):
            d=j@e; g=lambda t:linf(q['d'],q['m'],[ev(p,t[0],t[1])+f*ev(p,t[0]+d[0],t[1]+d[1])],v)[1]; z=fit1(q,p,.055)[0]; c+=2*least_squares(g,np.array(z)-d*f/(1+f),method='lm',max_nfev=40).cost
        return c
    R=[(sg,pa,dm,chi(sg,pa,10**(-.4*dm))) for sg in np.r_[-.2:-.05:.0125,.0625:.2125:.0125] for pa in (66,76,86) for dm in(0,.25,.5,.75,1,1.5,2)]
    pd.DataFrame(R,columns=['sep','pa','dm','chi2']).to_csv(W+'profile.csv',index=False)
D={}; WC={}
for f in FR:
    p,S=pickle.load(open(W+f'psf_{f}_0.pkl','rb')); D[f]=(p,{q['sid']:q for q in S}); WC[f]=rdm.open(W+'raw/'+FR[f]+'_cal.asdf').meta.wcs
if __name__=='__main__':
    both=[s for s in D['0001'][1] if s in D['0002'][1]]; both=[s for s in both if D['0001'][1][s]['g']<16.8 or s==TARGET]
    if sys.argv[1]=='profile': profile()
    elif sys.argv[1]=='real':
        both.sort(key=lambda s:s!=TARGET)
        with Pool(2) as p: R=pd.DataFrame(p.map(real,both,chunksize=1))
        R['d']=R.chi1-R.chi2; R.to_csv(W+'joint_real.csv',index=False); print(len(R)); print(R[R.target].T.to_string()); print(R[~R.target].sort_values('d',ascending=False).head(10)[['sid','g','ruwe','mp','chi1','chi2','d','sep','pa','dm','sep_0001','sep_0002','pa_0001','pa_0002']].round(3).to_string()); print(np.percentile(R[~R.target].d,[50,75,90,95,100]))
    else:
        seed=int(sys.argv[2]); rng=np.random.default_rng(seed); ok=[s for s in both if s!=TARGET and D['0001'][1][s]['ruwe']<1.2 and D['0001'][1][s]['mp']<=1 and D['0001'][1][s]['g']<16.4]
        A=[(s,sep,rng.uniform(0,360),dm,int(rng.integers(1e9))) for s in ok for sep,dm in [((.06,.10,.145,.20)[int(rng.integers(4))],(.3,.75,1.5,2.5)[int(rng.integers(4))]) for _ in range(3)]]
        A+= [(s,.145,76.+180*int(rng.integers(2)),.75,int(rng.integers(1e9))) for s in ok]
        A.sort(key=lambda a:a[0]); R=pd.DataFrame([inject(a) for a in A])
        R.to_csv(W+f'inject_{seed}.csv',index=False); print(len(R))
