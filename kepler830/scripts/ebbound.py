"""Best chi2 any eclipsing binary can reach on star A or B, scanned over companion mass, impact parameter, star density and orbit speed. Usage: ebbound.py <work dir>"""
from fpp import *; from scipy.optimize import brentq
def best(a):
    h,seed=a; rng=np.random.default_rng(seed); M,R,Te,fr,_=hosts(h,rng,60); O=[]
    for i in range(60):
        for q in(.08,.1,.15,.25,.4,.6,.85):
            k=min(max(R_ms(q*M[i]),.1)/R[i],.99)
            for v in(.6,.8,1,1.3,1.7,2.3):           # slows or speeds the crossing: eccentric orbit
                aR=4.2084*P**(2/3)*(M[i]*(1+q)/R[i]**3)**(1/3)/v; u=ldc(6000,np.random.default_rng(0)); f=lambda b:fr[i]*model(aR,b,k,u).min()
                try: b0=brentq(lambda b:f(b)+230,max(0,1-k),1+k-1e-4,xtol=1e-4)
                except ValueError: continue
                m=np.interp(BIN,X,model(aR,b0,k,u))*fr[i]; s=(m@Ci@d)/(m@Ci@m); r=d-s*m; O.append((r@Ci@r,q,v,b0))
    return min(O)
with Pool(4) as p: r=p.map(best,[(h,s) for h in 'AB' for s in(1,2)])
z=[evid(d,Ci,shapes((h,'stars_base.pkl',.2,5,4000)))[3] for h in 'AB']; print('best planet total chi2: A %.1f B %.1f (flat %.1f)'%(np.nanmin(z[0])+CH,np.nanmin(z[1])+CH,CH))
for h,x in zip('AABB',r): print('eclipsing binary on',h,'best chi2 %.1f (mass ratio %.2f, speed factor %.1f, b %.3f)'%x)
