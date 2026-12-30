"""Chance alignment, separation in au, planet radius on either star, and transit duration test.
Usage: planet.py <dir with counts.csv, gaia_cone.csv, ks.csv (Kepler stellar table), berger.txt (Berger+2020 table 2)> <sep_arcsec> <e_sep> <dm_F146> <e_dm> <dG> <e_dG>"""
import sys,numpy as np,pandas as pd; from scipy.stats import norm
D=sys.argv[1]+'/'; sep,esep,dmR,edR,dG,edG=map(float,sys.argv[2:8]); rng=np.random.default_rng(830); N=200000
q=lambda v,p=(16,50,84):np.round(np.nanpercentile(v,p),3)
# 1. chance alignment
c=pd.read_csv(D+'counts.csv').set_index('gb').n; A=np.pi*.5**2*3600**2; f=lambda a,b:c[(c.index>=a-1e-6)&(c.index<b-1e-6)].sum()/A*np.pi*.25**2
Pch=f(14.75,16.75); print('stars with G 14.75-16.75 per sq arcsec: %.2e; chance within 0.25": %.1e; any G<20 star: %.1e'%(Pch/np.pi/.25**2,Pch,f(0,20)))
Nq=.44; a1,a2=.05*1300,.25*1300; Pd=lambda a:np.log10(np.sqrt(a**3/1.8)*365.25); fr=norm.cdf((Pd(a2)-5.03)/2.28)-norm.cdf((Pd(a1)-5.03)/2.28); Pb=Nq*fr*.2
print('bound prior: %.2f (companion fraction) x %.2f (0.05-0.25" at 1300 pc) x 0.2 (mass ratio above about 0.8) = %.3f; bound:chance = %.0f:1'%(Nq,fr,Pb,Pb/Pch))
v=42.1*np.sqrt(2.05/200)/(4.74*1.35); g3=pd.read_csv(D+'gaia_cone.csv'); g3=g3[g3.g.between(14.75,16.75)&(g3.ruwe<1.4)]
pf=[(np.hypot(g3.pmra-a,g3.pmdec-b)<.7).mean() for a,b in((-2.73,.32),(g3.pmra.median(),g3.pmdec.median()))]
print('escape speed at 200 au and 1350 pc: %.2f mas/yr; field stars within 0.7 mas/yr of the pair: %.3f, of the field median: %.3f; bound:chance with the larger value = %.0f:1'%(v,*pf,Pb/Pch/max(pf)))
# 2. main-sequence relation: Kepler magnitude vs near-infrared (J+H)/2 as a stand-in for F146 (0.93-2.0 micron)
b=pd.read_csv(D+'berger.txt',sep='&',skiprows=[0],header=None); h=open(D+'berger.txt').readline().strip().strip('\\').split('&'); b.columns=h[:b.shape[1]]
k=pd.read_csv(D+'ks.csv').merge(b[['KIC','iso_mass','iso_teff','iso_logg','iso_feh','iso_rad','iso_dis','iso_avs','iso_dis_err1','iso_age']],left_on='kepid',right_on='KIC')
k=k.apply(pd.to_numeric,errors='coerce'); k=k[(k.iso_logg>4.1)&(abs(k.iso_feh)<.15)&(k.iso_dis_err1/k.iso_dis<.05)&(k.iso_mass.between(.6,1.4))]
mu=5*np.log10(k.iso_dis/10); k['MK']=k.kepmag-mu-.85*k.iso_avs; k['MN']=(k.jmag+k.hmag)/2-mu-.23*k.iso_avs
g=np.arange(.62,1.36,.02); T=pd.DataFrame([k[abs(k.iso_mass-m)<.015][['MK','MN','iso_rad','iso_teff']].median() for m in g],index=g); T=T.rolling(3,center=True,min_periods=1).mean(); print('MS relation stars',len(k)); print(T.iloc[::5].round(2).to_string())
I=lambda m,c:np.interp(m,g,T[c])
# secondary mass for a bound coeval pair, from each contrast; colour scatter 0.05 mag, primary mass 1.12 +/- 0.09
M1=np.clip(rng.normal(1.12,.09,N),.8,1.34); mg=g[::-1]
def sec(d,col): return np.interp(I(M1,col)+d,np.sort(T[col].values),mg)
out={}
for nm,d,e,col in(('Roman F146',dmR,edR,'MN'),('Gaia G',dG,edG,'MK')):
    dd=np.clip(rng.normal(d,np.hypot(e,.05),N),0,4); M2=np.minimum(sec(dd,col),M1); dK=I(M2,'MK')-I(M1,'MK'); out[nm]=(M2,dK); print(nm,'contrast %.2f+/-%.2f -> dKp'%(d,e),q(dK),'M2',q(M2),'dF146',q(I(M2,'MN')-I(M1,'MN')))
# 3. planet: observed depth is diluted by the total light. Catalogue: Rp 1.74, Rp/Rs 0.013526
for nm,(M2,dK) in out.items():
    r=10**(-.4*dK); f1=np.sqrt(1+r); Rs=I(M2,'iso_rad')/I(M1,'iso_rad'); f2=Rs*np.sqrt(1+1/r)
    k0=.013526*np.where(rng.random(N)<.5,1+abs(rng.normal(0,.10,N)),1-abs(rng.normal(0,.053,N))); R1=rng.normal(1.15,.13,N)
    print(nm,'primary: factor',q(f1),'Rp',q(f1*k0*R1*109.1),'at fixed catalogue 1.74:',q(1.74*f1),'| secondary: factor',q(f2),'Rp',q(f2*k0*R1*109.1),'at fixed 1.74:',q(1.74*f2),'P(Rp>2 | sec) %.2f P(Rp>2 | pri) %.2f'%((f2*k0*R1*109.1>2).mean(),(f1*k0*R1*109.1>2).mean()))
# 4. distance from the primary's luminosity, separation in au
M2,dK=out['Gaia G']; Gt=14.774; G1=Gt+2.5*np.log10(1+10**(-.4*dK)); R1=rng.normal(1.15,.13,N); Te=rng.normal(6130,120,N); Mb=4.74-2.5*np.log10(R1**2*(Te/5772)**4); d=10**((G1-rng.normal(.33,.08,N)-(Mb-.05)+5)/5); s=np.clip(rng.normal(sep,esep,N),0,1)
print('distance pc (primary radius 1.15+/-0.13, Teff 6130+/-120, AG 0.33)',q(d),'projected separation au',q(d*s),'| at Berger+2020 1115 pc: %.0f, at Gaia DR4 1/plx 1002 pc (range 724-1621): %.0f (%.0f-%.0f)'%(1115*sep,1002*sep,724*sep,1621*sep),'period yr (a=sep)',q(np.sqrt((d*s)**3/(M1+M2))))
for nm in out: rr=10**(-.4*out[nm][1]); print(nm,'undiluted depth ppm: primary',q(198.5*(1+rr)),'secondary',q(198.5*(1+1/rr)))
# 5. transit duration (4.623 +/- 0.149 h) on each star, transit-weighted uniform b, eccentricity Rayleigh
P=11.29689442; ob,eo=4.623,.149
for se in(.03,.1,.2):
    L={}
    for nm,M,R in(('primary',M1,None),('secondary',M2,None)):
        Rr=I(M,'iso_rad') if nm=='secondary' else np.clip(R1,.9,1.6); kr=.0135*(1.2 if nm=='primary' else 1.8); e=np.clip(rng.rayleigh(se,N),0,.9); w=rng.uniform(0,2*np.pi,N); aR=4.2084*P**(2/3)*M**(1/3)/Rr; b_=rng.uniform(0,1,N); g_=np.sqrt(1-e**2)/(1+e*np.sin(w))
        t=P*24/np.pi/aR*np.sqrt(np.clip((1+kr)**2-b_**2,0,None))*g_; wt=(1+e*np.sin(w))/(1-e**2)/aR; L[nm]=(wt*norm.pdf(ob,t,eo)).sum()/wt.sum()
        if se==.03: print(nm,'central circular duration h',q(P*24/np.pi/aR*(1+kr)),'density g/cc',q(1.41*M/Rr**3))
    print('eccentricity scale %.2f: duration likelihood ratio primary:secondary = %.1f'%(se,L['primary']/L['secondary']))
