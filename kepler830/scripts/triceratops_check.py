"""Cross-check with TRICERATOPS 1.1, star B entered as a known bound star. Run in its own environment: triceratops_check.py <work dir>"""
import sys; W=sys.argv[1]+'/'
import triceratops.triceratops as t, numpy as np, pickle
from astropy.coordinates import SkyCoord; o=t.Catalogs
class C:
    def query_region(s,*a,**k): return o.query_region(*a,**k)
    def query_object(s,n,radius,catalog): return o.query_region(SkyCoord(295.05429,42.75684,unit='deg'),radius=radius,catalog=catalog)
t.Catalogs=C()
q=t.target(ID=7211469,sectors=np.array([5]),mission='Kepler',ra=295.05429,dec=42.75684,search_radius=5)
print(q.stars.iloc[:8].to_string()); print(q.trilegal_fname,len(q.pix_coords),q.col0s,q.row0s)
F=np.load(W+'fold.npz'); d,C,b=F['d'],F['C'],F['bins']; s=q.stars; tgt=s.ID.values[0]
def up(i,**k):
    for a,v in k.items(): q.update_star(i,a,v)
q.add_star(1,14.334+1.30,True); q.stars.loc[q.stars.ID=='1',['ra','dec','sep']]=[295.05429,42.75684,.144]
tmA=14.334+2.5*np.log10(1+10**(-.4*.78)); print('A Tmag',tmA)
q.update_star(1,'Tmag',tmA+.78); q.update_star(int(tgt),'Tmag',tmA)
for i,(m,r,T,dj) in ((int(tgt),(1.20,1.41,6140,0)),(1,(1.05,1.05,5930,.72))): up(i,mass=m,rad=r,Teff=T,plx=.57,logg=4.438+np.log10(m)-2*np.log10(r),Jmag=13.662+2.5*np.log10(1+10**(-.4*.72))+dj,Hmag=13.34+2.5*np.log10(1+10**(-.4*.69))+(.69 if dj else 0),Kmag=13.269+2.5*np.log10(1+10**(-.4*.68))+(.68 if dj else 0))
im=q.TESS_images[0]; y,x=np.unravel_index(np.nanargmax(im),im.shape); ap=[np.array([[q.col0s[0]+x+i,q.row0s[0]+y+j] for i in(-1,0,1) for j in(-1,0,1)])]
q.calc_depths(tdepth=190e-6,all_ap_pixels=ap,dilution_corrected=False); print(q.stars[['ID','Tmag','mass','rad','fluxratio','tdepth']].to_string())
for k in range(3):
    np.random.seed(k); q.calc_probs(time=b,flux_0=1+d*1e-6,flux_err_0=float(np.sqrt(np.diag(C)).mean()*1e-6),P_orb=11.29689442,exptime=.032,nsamples=10,N=200000,parallel=True,verbose=0,dilution_corrected=False); print('RUN',k,'FPP',q.FPP,'NFPP',q.NFPP)
print(q.probs[['ID','scenario','R_p','R_EB','prob']].sort_values('prob',ascending=False).head(14).to_string())
