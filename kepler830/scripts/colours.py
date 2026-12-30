"""Empirical colours of Kepler-field dwarfs. Usage: colours.py <work dir with kep_near.csv, gaia_field.csv, berger.txt>; writes bc.csv"""
# colour and bolometric relations for Kepler-field dwarfs with good parallax: M_band + k*Av = Mbol(L) - BC(Teff, feh)
import sys,pandas as pd,numpy as np; W=sys.argv[1]+'/'
from scipy.spatial import cKDTree
k=pd.read_csv(W+'kep_near.csv'); g=pd.read_csv(W+'gaia_field.csv'); cd=np.cos(np.radians(42.8)); T=cKDTree(np.c_[g.ra*cd,g.dec]); d,i=T.query(np.c_[k.ra*cd,k.dec]); k=k[d<1.0/3600].join(g.iloc[i[d<1/3600]].reset_index(drop=True).set_axis(k.index[d<1/3600])[['g','bp','rp','parallax']].add_prefix('G_'))
b=pd.read_csv(W+'berger.txt',sep='&',skiprows=[0],header=None); h=open(W+'berger.txt').readline().strip().strip('\\').split('&'); b.columns=h[:b.shape[1]]; k=k.merge(b[['KIC','iso_teff','iso_lum','iso_logg','iso_feh','iso_rad','iso_mass','iso_avs']],left_on='kepid',right_on='KIC').apply(pd.to_numeric,errors='coerce').dropna(subset=['iso_lum','G_bp'])
A=dict(G_bp=1.06,kepmag=.86,G_g=.84,G_rp=.63,jmag=.29,hmag=.18,kmag=.12)
k=k[(k.iso_teff.between(4200,6900))&(k.iso_logg>3.8)]; mu=5*np.log10(1000/(k.G_parallax+.03))-5; x=(k.iso_teff-5800)/1000; Mb=4.74-2.5*np.log10(k.iso_rad**2*(k.iso_teff/5772)**4)
X=np.stack([np.ones(len(k)),x,x**2,x**3,x**4,k.iso_feh,x*k.iso_feh,k.iso_logg-4.4],1); C={}
for m,a in A.items():
    y=(Mb-(k[m]-mu-a*k.iso_avs)).values; w=np.isfinite(y)
    for _ in range(6): c,*_=np.linalg.lstsq(X[w],y[w],rcond=None); r=y-X@c; s=1.48*np.nanmedian(abs(r[w])); w=abs(r)<3*s
    C[m]=c; print(m,w.sum(),'rms',round(s,3),'BC at sun',round(c[0]-.028*c[1],3))
pd.DataFrame(C).to_csv(W+'bc.csv',index=False)
