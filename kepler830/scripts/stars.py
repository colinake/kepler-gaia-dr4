"""Two coeval stars fitted to the blended photometry, the blended spectroscopic temperature and the resolved G contrast.
Tracks: SSE (Hurley et al. 2000, through COSMIC). Colours: empirical, Kepler-field dwarfs with good parallax (bc.csv). Usage: stars.py <work dir>"""
import sys,numpy as np,pandas as pd; from scipy.ndimage import map_coordinates
D=sys.argv[1]+'/'; rng=np.random.default_rng(11); g=pd.read_pickle(D+'sse.pkl'); Ms=np.sort(g.m0.unique()); Fe=np.sort(g.feh.unique()); Ag=np.arange(0,13501,100.)
g=g[(g.tphys%100==0)]; G={c:np.full((len(Ms),len(Fe),len(Ag)),np.nan) for c in('lum_1','rad_1','teff_1','kstar_1')}
ix=(np.searchsorted(Ms,g.m0),np.searchsorted(Fe,g.feh),(g.tphys/100).astype(int))
for c in G: G[c][ix]=g[c]
for c in('lum_1','rad_1'): G[c]=np.log10(G[c])
def star(m,fe,a):
    p=[(m-Ms[0])/.03,np.interp(fe,Fe,np.arange(len(Fe))),a*10]; L,R=[map_coordinates(G[c],p,order=1,cval=np.nan) for c in('lum_1','rad_1')]; ok=map_coordinates(G['kstar_1'],p,order=1,cval=np.nan)<2.5
    L=np.where(ok,L,np.nan); return L,10**R,5772*10**(L/4-R/2)
BC=pd.read_csv(D+'bc.csv'); BA=['G_bp','kepmag','G_g','G_rp','jmag','hmag','kmag']; AV=dict(G_bp=1.06,kepmag=.86,G_g=.84,G_rp=.63,jmag=.29,hmag=.18,kmag=.12)
OBS=dict(G_bp=15.109,kepmag=14.788,G_g=14.774,G_rp=14.236,jmag=13.662,hmag=13.340,kmag=13.269); ER=dict(G_bp=.03,kepmag=.04,G_g=.03,G_rp=.03,jmag=.035,hmag=.035,kmag=.04)   # includes 0.03 mag calibration floor
def absm(L,T,R,m,fe):
    x=(T-5800)/1000; lg=4.438+np.log10(m)-2*np.log10(R); X=np.stack([np.ones_like(x),x,x**2,x**3,x**4,fe,x*fe,lg-4.4],1); return {b:4.74-2.5*L-X@BC[b].values for b in BA}
def run(name,dG=(.80,.05),teff=(6097,125),feh=(-.05,.15),av=(.385,.10),plx=None,logg=None,N=3000000,single=False,ks=True):
    m1=rng.uniform(.75,1.55,N); m2=rng.uniform(.57,1,N)*m1; w0=m1**-2.35; a=rng.uniform(.2,13,N); fe=np.clip(rng.normal(*feh,N),-.6,.35); Av=np.clip(rng.normal(*av,N),0,None); k=m2>.57; m1,m2,w0,a,fe,Av=[v[k] for v in(m1,m2,w0,a,fe,Av)]
    L1,R1,T1=star(m1,fe,a); L2,R2,T2=star(m2,fe,a); M1,M2=absm(L1,T1,R1,m1,fe),absm(L2,T2,R2,m2,fe); s=0. if single else 1.
    tot={b:-2.5*np.log10(10**(-.4*M1[b])+s*10**(-.4*M2[b])) for b in BA}; r=np.stack([OBS[b]-tot[b]-AV[b]*Av for b in BA],1); iv=1/np.array([ER[b] for b in BA])**2; mu=(r*iv).sum(1)/iv.sum(); c2=((r-mu[:,None])**2*iv).sum(1)
    fb=s*10**(-.4*(1.12*(M2['G_bp']-M1['G_bp']))); Tb=(T1+fb*T2)/(1+fb); dg=M2['G_g']-M1['G_g']; cT=((Tb-teff[0])/teff[1])**2; cG=0 if single else ((dg-dG[0])/dG[1])**2
    d=10**(mu/5+1); lp=-.5*(c2+cT+cG)+np.log(w0)+3*np.log(d/1000)-d*np.sin(np.radians(9.9))/300
    if plx: lp=lp-.5*((1000/d-plx[0])/plx[1])**2
    if logg: lp=lp-.5*(((4.438+np.log10(m1)-2*np.log10(R1)+fb*(4.438+np.log10(m2)-2*np.log10(R2)))/(1+fb)-logg[0])/logg[1])**2
    lp=np.where(np.isfinite(lp),lp,-np.inf); w=np.exp(lp-lp.max()); i=rng.choice(len(w),20000,p=w/w.sum()); ess=w.sum()**2/(w**2).sum(); lg1=4.438+np.log10(m1)-2*np.log10(R1)
    P=pd.DataFrame({k:v[i] for k,v in dict(M1=m1,R1=R1,T1=T1,rho1=1.41*m1/R1**3,logg1=lg1,M2=m2,R2=R2,T2=T2,rho2=1.41*m2/R2**3,d=d,age=a,feh=fe,Av=Av,dKp=M2['kepmag']-M1['kepmag'],dJ=M2['jmag']-M1['jmag'],dK=M2['kmag']-M1['kmag'],c2=c2,cT=cT*np.ones_like(d)).items()})
    q=P.quantile([.16,.5,.84]); print('##',name,'ESS',int(ess),'min chi2 (colours, 7 bands)',round(c2[i].min(),1),'median',round(np.median(c2[i]),1)); print(q[['M1','R1','T1','rho1','d','age','feh']+([] if single else ['M2','R2','T2','rho2','dKp','dJ','dK'])].round(3).to_string()); return P
if __name__=='__main__':
    PX=(.54,.13)                                     # own primary parallax 0.47 (gaiaplx.py) + zero point 0.07; error from bootstrap and the single-star test
    B=run('BASE two stars, own parallax 0.54+/-0.13',plx=PX); B.to_pickle(D+'stars_base.pkl')
    run('two stars, no parallax'); run('two stars, catalogue parallax 1.05+/-0.38',plx=(1.05,.38)); run('two stars, own parallax and spectroscopic logg 4.36+/-0.20',plx=PX,logg=(4.36,.2)).to_pickle(D+'stars_logg.pkl')
    run('two stars, own parallax, spectroscopic Teff ignored',plx=PX,teff=(6097,1500)); run('two stars, own parallax, [Fe/H] 0.14+/-0.15',plx=PX,feh=(.14,.15)); run('single star, own parallax',single=True,plx=PX)
    B.sample(2000,random_state=1).round(4).to_csv(D+'stars_posterior.csv',index=False); print('mass-age corr',B[['M1','R1','R2','age','d']].corr().round(2).to_string()); s=.144*B.d; print('separation au',s.quantile([.16,.5,.84]).round(0).tolist())
