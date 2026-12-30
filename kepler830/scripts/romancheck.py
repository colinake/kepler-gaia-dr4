"""Do the Roman frames tolerate the Gaia pair? Chi2 with the pair fixed at the Gaia offset (contrast free), minus the free best fit: target against pairs injected at the same offset.
Usage: romancheck.py <E mas> <N mas> <dm> <part of 3>"""
import sys; E0,N0,DM,PART=float(sys.argv[1])/1e3,float(sys.argv[2])/1e3,float(sys.argv[3]),int(sys.argv[4]); sys.argv=[sys.argv[0],'x']
from joint import *
def fixed(Q,P,J,s=1):
    e=s*np.array([E0,N0]); V=[var(fit2(q,p,.055)['mod2'],.055) for q,p in zip(Q,P)]; best=None
    def tot(f):
        c=0
        for q,p,j,v in zip(Q,P,J,V):
            d=j@e; z=np.array(fit1(q,p,.055)[0])-d*f/(1+f); c+=2*least_squares(lambda t:linf(q['d'],q['m'],[ev(p,t[0],t[1])+f*ev(p,t[0]+d[0],t[1]+d[1])],v)[1],z,method='lm',max_nfev=40).cost
        return c
    g=np.arange(0,2.6,.2); c=[tot(10**(-.4*m)) for m in g]; i=int(np.argmin(c)); return c[i],g[i]
def go(s,injected):
    Q=[dict(D[f][1][s]) for f in D]; P=[psfloo(f,s) for f in D]; J=[jac(WC[f],q) for f,q in zip(D,Q)]; rng=np.random.default_rng(int(s%99991)); f=10**(-.4*DM)
    if injected:
        for q,p,j in zip(Q,P,J): z=fit1(q,p,.055); d=j@np.array([E0,N0]); q['d']=q['d']+rng.poisson(np.clip(f*z[1]*ev(p,z[0][0]+d[0],z[0][1]+d[1]),0,None)); q['p']=tuple(np.array(z[0])+d*f/(1+f))
    b=jfit(Q,P,J,.055); a,m=fixed(Q,P,J); o,mo=fixed(Q,P,J,-1); return dict(sid=s,g=Q[0]['g'],target=s==TARGET,best=b['chi2'],sep=b['sep'],pa=b['pa'],dm=b['dm'],fix=a-b['chi2'],fix_dm=m,opp=o-b['chi2'],opp_dm=mo,single=b['chi1']-b['chi2'])
r=pd.read_csv(W+'joint_real.csv'); ok=list(r[(~r.target)&(r.chi2/162<3)&(r.g<16.8)].sid); ok=[TARGET]+ok; R=pd.DataFrame([go(s,s!=TARGET) for s in ok[PART::3]]); R.to_csv(W+f'romancheck_{PART}.csv',index=False)
