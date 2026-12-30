"""Transit of KOI-1377.01 fitted on star A and on star B, with the star's own Kepler noise. Usage: transit.py <work dir with lc.npy, stars_base.pkl, stars_logg.pkl, ldc_kepler.csv>"""
import sys,numpy as np,pandas as pd,batman; from multiprocessing import Pool
D=sys.argv[1]+'/'; P,T0,DUR=11.29689442,134.57233,4.623/24; HW,BW=.50,.025; BIN=np.arange(-HW+BW/2,HW,BW); EXP=.0204
LC=np.load(D+'lc.npy'); t,y=LC[:,0],LC[:,1]; ld=pd.read_csv(D+'ldc_kepler.csv')
def event(c):
    """One window: quadratic baseline from |x| 0.13-0.75 d, then binned residuals (ppm)."""
    s=np.arange(np.searchsorted(t,c-.75),np.searchsorted(t,c+.75)); x=t[s]-c; o=abs(x)>.13
    if len(s)<65 or (x<-.13).sum()<22 or (x>.13).sum()<22: return None
    A=np.stack([np.ones(len(x)),x,x*x],1); w=o.copy()
    for _ in range(3): r=y[s]-A@np.linalg.lstsq(A[w],y[s][w],rcond=None)[0]; sg=1.48*np.median(abs(r[w])); w=o&(abs(r)<4*sg)
    r=np.where(abs(r)<5*sg,r,np.nan)*1e6; b=np.floor((x+HW)/BW).astype(int); return np.array([np.nanmean(r[b==k]) if (b==k).any() and np.isfinite(r[b==k]).any() else np.nan for k in range(len(BIN))])
def fold(E): return np.nanmean(E,0)
def null(seed,n=900):
    """Folds of the same number of windows at random times away from the transits."""
    rng=np.random.default_rng(seed); W=[]
    while len(W)<1500:
        c=rng.uniform(t[0]+1,t[-1]-1); x=(c-T0+P/2)%P-P/2
        if abs(x)>.95 and (e:=event(c)) is not None: W.append(e)
    W=np.array(W); return np.array([fold(W[rng.integers(0,len(W),NE)]) for _ in range(n)])
def model(aR,b,k,u,e=0,w=90,P_=P):
    m=batman.TransitParams(); m.t0=0; m.per=P_; m.rp=k; m.a=aR; m.ecc=e; m.w=w; m.inc=np.degrees(np.arccos(np.clip(b/aR*(1+e*np.sin(np.radians(w)))/(1-e*e),0,1))); m.u=u; m.limb_dark='quadratic'
    return 1e6*(batman.TransitModel(m,X-0,supersample_factor=5,exp_time=np.hypot(EXP,BW)).light_curve(m)-1)
X=np.linspace(-HW,HW,81)
def ldc(T,rng): T=np.clip(T,4000,7500); q=LDT; return np.clip(np.interp(T,q[:,0],q[:,1])+rng.normal(0,.06),0,1),np.clip(np.interp(T,q[:,0],q[:,2])+rng.normal(0,.06),0,1)
ld.columns=[c.strip() for c in ld.columns]; LDT=ld[(abs(ld.logg-4.5)<.1)&(abs(ld.Z)<.05)&(ld.Met.str.strip()=='L')].groupby('Teff')[['a','b']].median().reset_index().values.astype(float)
EV=[event(T0+n*P) for n in range(-2,140)]; EV=np.array([e for e in EV if e is not None]); NE=len(EV); DAT=fold(EV)
def shapes(a):
    """Prior draws for one host: unit-amplitude shapes on the bins, plus weights (transit probability)."""
    host,pk,esig,seed,N=a; rng=np.random.default_rng(seed); S=pd.read_pickle(D+pk).sample(N,replace=True,random_state=seed); n='1' if host=='A' else '2'; R,rho,Te=[S[k+n].values for k in('R','rho','T')]; r=10**(-.4*S.dKp.values); frac=1/(1+r) if host=='A' else r/(1+r)
    aR=4.2084*P**(2/3)*(rho/1.41)**(1/3); e=np.clip(abs(rng.normal(0,esig,N)) if esig else np.zeros(N),0,.8); w=rng.uniform(0,360,N); b=rng.uniform(0,1.02,N); k0=np.sqrt(190e-6/frac/1.15); t0=rng.normal(0,.006,N); H=[]
    for i in range(N): m=model(aR[i],b[i],k0[i],ldc(Te[i],rng),e[i],w[i]); H.append(np.interp(BIN-t0[i],X,m)/k0[i]**2)
    return dict(H=np.array(H)*frac[:,None],wt=(1+e*np.sin(np.radians(w)))/(1-e*e)/aR,R=R,b=b,e=e,k0=k0,aR=aR,t0=t0)
np.seterr(divide='ignore',invalid='ignore')
def evid(d,Ci,h):
    """Amplitude (k^2) integrated out analytically with a flat prior in ln(radius)."""
    HC=h['H']@Ci; s2=1/np.einsum('ij,ij->i',HC,h['H']); A=s2*(HC@d); chi=-(A*A/s2); A1=np.maximum(A,1e-9); L=np.where(A/np.sqrt(s2)>3,np.exp(-.5*(chi-CH0))*np.sqrt(2*np.pi*s2)/(2*A1),0); return L*h['wt'],A,np.sqrt(s2),chi
if __name__=='__main__':
    with Pool(4) as p:
        NL=np.concatenate(p.map(null,range(4))); mu=NL.mean(0); d=DAT-mu; C=np.cov(NL.T); C=.95*C+.05*np.diag(np.diag(C)); Ci=np.linalg.inv(C); np.savez(D+'fold.npz',d=d,C=C,bins=BIN,null=NL-mu)
        white=np.sqrt(np.diag(C)).mean(); print('events used',NE,'| error per %.0f min bin %.1f ppm, mean neighbour correlation %.2f'%(BW*1440,white,np.mean([C[i,i+1]/np.sqrt(C[i,i]*C[i+1,i+1]) for i in range(len(C)-1)])),'| chi2 flat %.1f (%d bins)'%(d@Ci@d,len(d)))
        for pk,es in(('stars_base.pkl',.2),('stars_base.pkl',.05),('stars_base.pkl',.32),('stars_logg.pkl',.2)):
            Z={}
            for host in 'AB':
                parts=p.map(shapes,[(host,pk,es,100*j+ord(host),6000) for j in range(4)]); h={k:np.concatenate([q[k] for q in parts]) for k in parts[0]}; globals()['CH0']=-(d@Ci@d); L,A,sA,chi=evid(d,Ci,h); Z[host]=L.mean(); rng=np.random.default_rng(1); i=rng.choice(len(L),8000,p=L/L.sum()); k=np.sqrt(np.clip(rng.normal(A[i],sA[i]),1e-9,None)); q=lambda v:'%.3f (%.3f-%.3f)'%tuple(np.percentile(v,[50,16,84]))
                print(pk,'e sigma %.2f'%es,'planet on',host,'| Rp',q(k*h['R'][i]*109.1),'| Rp/R*',q(k),'| b',q(h['b'][i]),'| e',q(h['e'][i]),'| ESS %d best chi2 %.1f'%(L.sum()**2/(L**2).sum(),d@Ci@d+np.nanmin(chi)))
                if es==.2 and pk=='stars_base.pkl':
                    globals().setdefault('KEEP',{})[host]=(h,np.median(i)); pd.DataFrame(dict(Rp=k*h['R'][i]*109.1,ror=k,b=h['b'][i],e=h['e'][i],Rstar=h['R'][i])).sample(2000,random_state=1).round(4).to_csv(D+f'planet_{host}.csv',index=False); BEST=globals().setdefault('BEST',{}); BEST[host]=(L,A)
            print('   light curve + geometry, A:B = %.2f'%(Z['A']/Z['B']),flush=True)
        # can this light curve ever tell? plant planets drawn from each posterior into real-noise folds
        rng=np.random.default_rng(9); NN=NL-mu
        for true in 'AB':
            h,_=KEEP[true]; L,A=BEST[true]; O=[]
            for j in range(150):
                i=rng.choice(len(L),p=L/L.sum()); dd=h['H'][i]*A[i]+NN[rng.integers(len(NN))]; globals()['CH0']=-(dd@Ci@dd); O.append(np.log10(evid(dd,Ci,KEEP['A'][0])[0].mean()/evid(dd,Ci,KEEP['B'][0])[0].mean()))
            print('planted on',true,': log10 odds A:B median %.2f, 5-95%% %.2f to %.2f'%tuple(np.percentile(O,[50,5,95])))
