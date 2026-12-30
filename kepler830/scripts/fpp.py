"""False-positive check with the close companion known. Expected number of systems of each kind that would give this folded light curve, from stated rates.
Usage: fpp.py <work dir after stars.py and transit.py; also needs counts.csv>"""
import transit as T; from transit import *; from stars import star,absm
F=np.load(D+'fold.npz'); d,Ci=F['d'],np.linalg.inv(F['C']); CH=d@Ci@d; T.CH0=-CH; PO=pd.read_pickle(D+'stars_base.pkl'); N=40000
F_PL=.10      # planets per star per unit ln(radius), P 8-16 d, about 1.7-4 Earth radii (Kepler occurrence studies; good to a factor 2)
F_EB=.006     # close stellar companions with P 8-16 d per star, mass ratio uniform 0.08-1 (Raghavan 2010 log-normal; good to a factor 3)
F_3=.15       # chance of a third, unseen bound star C, mass ratio uniform 0.1-0.9 of A
SEC,OE=13.4,23.7   # ppm: noise of a depth at another phase, and of the odd-even difference (measured by the same estimator at other phases)
OEO=-24.6; SEED=int(sys.argv[2]) if len(sys.argv)>2 else 0
R_ms=lambda m:np.where(m<.6,m*1.0,m**.9); Tms=lambda m:np.interp(m,[.08,.1,.2,.4,.6,.8,1.,1.2,1.4],[2400,2800,3200,3500,4050,5100,5780,6250,6700]); J=lambda a,b:(np.exp(14388/.63/b)-1)/(np.exp(14388/.63/a)-1)   # surface-brightness ratio at 0.63 micron
def hosts(kind,rng,n):
    S=PO.sample(n,replace=True,random_state=int(rng.integers(1e9))).reset_index(drop=True); r=10**(-.4*S.dKp.values); w=np.ones(n)
    if kind=='A': return S.M1.values,S.R1.values,S['T1'].values,1/(1+r),w
    if kind=='B': return S.M2.values,S.R2.values,S['T2'].values,r/(1+r),w
    if kind=='C': m=S.M1.values*rng.uniform(.1,.9,n); dm=np.interp(m,[.1,.2,.3,.45,.6,.72,.82,.92,1.02,1.12,1.22,1.32],[15,12,10.5,8.8,7.6,6.54,5.66,4.95,4.39,3.95,3.6,3.28])-np.interp(S.M1,[.82,.92,1.02,1.12,1.22,1.32,1.55],[5.66,4.95,4.39,3.95,3.6,3.28,2.8]); f=10**(-.4*dm); return m,R_ms(m),Tms(m),f/(1+r+f),np.full(n,F_3)
    c=pd.read_csv(D+'counts.csv'); c=c[c.gb>=13.5]; g=c.gb.values+.125; k=c.n.values.astype(float); ex=np.arange(20.125,23.6,.25); g=np.r_[g,ex]; k=np.r_[k,k[-1]*1.43**(ex-g[len(c)-1])]/(np.pi*.25*3600**2)   # per square arcsec per bin, extrapolated beyond G 20
    q=rng.choice(len(g),n); DM=g[q]-14.774; rad=np.interp(DM,[0,5.9,6,7,7.01,8,8.01,8.8],[.3,.6,.6,.8,.8,1.,1.5,1.5]); f=10**(-.4*DM); m=rng.uniform(.5,1.2,n); return m,R_ms(m),Tms(m),f/(1+f),k[q]*len(g)*np.pi*rad**2     # area not already excluded by Roman images (contrast) or the Kepler centroid (1.5")
def job(a):
    sc,h,seed=a; rng=np.random.default_rng(seed); M,R,Te,fr,w=hosts(h,rng,N); e=np.clip(abs(rng.normal(0,.2,N)),0,.8); om=rng.uniform(0,360,N); t0=rng.normal(0,.006,N); Z=np.zeros(N)
    if sc=='PL':
        aR=4.2084*P**(2/3)*(M/R**3)**(1/3); b=rng.uniform(0,1.02,N); kk=np.sqrt(190e-6/fr/1.15); kk=np.clip(kk,.003,.4); H=[]
        for i in range(N): H.append(np.interp(BIN-t0[i],X,model(aR[i],b[i],kk[i],ldc(Te[i],rng),e[i],om[i]))/kk[i]**2)
        L,A,sA,_=evid(d,Ci,dict(H=np.array(H)*fr[:,None],wt=(1+e*np.sin(np.radians(om)))/(1-e*e)/aR)); rp=np.sqrt(np.clip(A,0,None))*R*109.1; L=np.where(np.isfinite(L)&(rp<22),L,0)*1.02; occ=np.where(rp<4,F_PL,np.where(rp<8,.02,.006)); return L*w*occ
    two=sc=='EB2P'; q=rng.uniform(.8,1,N) if two else rng.uniform(.08,1,N); ms=np.maximum(q*M,.08); Rs=np.maximum(R_ms(ms),.1)*(R/R_ms(M) if two else 1); k=Rs/R; Pp=2*P if two else P; aR=4.2084*Pp**(2/3)*((M+ms)/R**3)**(1/3); b=rng.uniform(0,1,N)*(1+k); e=np.where(two,e*.25,e); j=J(Tms(ms),Te); fs=j*k*k; out=fr/(1+0*fs)
    # quick cut on depth before the full model
    ok=np.where((b>1-k)|(k*k*fr<6e-4))[0]
    for i in ok:
        if k[i]>.99: k[i]=.99
        m=model(aR[i],b[i],k[i],ldc(Te[i],rng),e[i],om[i],Pp)*out[i]/(1+fs[i]); m0=-m.min()
        if not 40<m0<900: continue
        if two: m2=m*j[i]; h_=.5*(m+m2); pen=((m0*(1-j[i])-abs(OEO))/OE)**2
        else: h_=m; pen=(m0*j[i]/SEC)**2
        r=d-np.interp(BIN-t0[i],X,h_); Z[i]=np.exp(-.5*(r@Ci@r+pen))   # total chi2, the same scale as evid()
    wt=(1+e*np.sin(np.radians(om)))/(1-e*e)/aR*(1+k); fq=F_EB*(.2/.92*1.2 if two else 1); return Z*wt*w*fq
if __name__=='__main__':
    SC=[(s,h) for h in('A','B','C','bg') for s in('PL','EB','EB2P')]; R={}
    with Pool(4) as p:
        for (s,h),o in zip(SC,np.array_split(p.map(job,[(s,h,1000*SEED+17*i+g) for i,(s,h) in enumerate(SC) for g in range(4)],chunksize=1),len(SC))): L=np.concatenate(list(o)); R[s,h]=(L.mean(),L.sum()**2/max((L**2).sum(),1e-300))
    tot=sum(v[0] for v in R.values()); nm=dict(PL='planet',EB='eclipsing binary',EB2P='equal-mass eclipsing binary at twice the period'); hn=dict(A='star A',B='star B',C='unseen bound star C',bg='background star'); rows=[(nm[s]+' on '+hn[h],v[0]/tot,v[1]) for (s,h),v in R.items()]; O=pd.DataFrame(rows,columns=['scenario','probability','ESS']); O.to_csv(D+'fpp.csv',index=False); print(O.to_string(float_format=lambda v:'%.3g'%v))
    ab=R['PL','A'][0]+R['PL','B'][0]; fp=sum(v[0] for (s,h),v in R.items() if s!='PL'); print('planet on A or B %.6f; any eclipsing binary %.2e; planet on C or a background star %.2e; A:B %.2f'%(ab/tot,fp/tot,(tot-ab-fp)/tot,R['PL','A'][0]/R['PL','B'][0]))
    print('eclipsing-binary total if its rate is 10x higher and planets 3x rarer: %.2e'%(fp*30/(fp*30+tot-fp)))
