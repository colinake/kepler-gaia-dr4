"""Kepler light curves to one array; depth, odd/even and other-phase checks. Usage: lightcurve.py <work dir with lc/*_llc.fits>"""
from astropy.io import fits; import sys,numpy as np,glob; W=sys.argv[1]+'/'
P,T0,D=11.29689442,134.57233,4.623/24; R=[]
for f in sorted(glob.glob(W+'lc/*_llc.fits')):
    h=fits.open(f); d=h[1].data; q=h[0].header['QUARTER']; ok=(d['SAP_QUALITY']==0)&np.isfinite(d['PDCSAP_FLUX']); t,y,e,b=d['TIME'][ok].astype(float),d['PDCSAP_FLUX'][ok].astype(float),d['PDCSAP_FLUX_ERR'][ok].astype(float),d['SAP_BKG'][ok].astype(float); m=np.median(y)
    R.append(np.c_[t,y/m,e/m,np.full(len(t),q)]); print(q,len(t),'crowd',h[1].header['CROWDSAP'],'flfrc',h[1].header['FLFRCSAP'],'cdpp6',h[1].header['CDPP6_0'],'scatter ppm',round(1.48e6*np.median(abs(np.diff(y/m)))/2**.5))
np.save(W+'lc.npy',np.concatenate(R)); R=np.concatenate(R); x=(R[:,0]-T0+P/2)%P-P/2; print(len(R),'transits',len(set(np.round((R[:,0]-T0)/P)[abs(x)<D/2])))
# whitened light curve per transit; odd/even; secondary scan; real-noise calibration by planting at other phases
L=np.load(W+'lc.npy'); P,T0,D=11.29689442,134.57233,4.623/24; t,y,e,q=L.T
def folds(T0x,P=P,half=.75):
    """local linear fits: depth of a box-like trapezoid in each event; returns epoch, depth, err"""
    R=[]
    for n in range(int((t[0]-T0x)/P)-1,int((t[-1]-T0x)/P)+2):
        c=T0x+n*P; s=np.where(abs(t-c)<half)[0]; x=t[s]-c; inn=abs(x)<D/2-.012; tr=abs(abs(x)-D/2)<=.02
        if inn.sum()<6 or ((x<-D/2-.02).sum()<10) or ((x>D/2+.02).sum()<10): continue
        k=~tr; X=np.stack([np.ones(k.sum()),x[k],x[k]**2,-inn[k].astype(float)],1); Y=y[s][k]
        w=np.ones(len(Y),bool)
        for _ in range(3): c_,*_r=np.linalg.lstsq(X[w],Y[w],rcond=None); r=Y-X@c_; sg=1.48*np.median(abs(r[w])); w=abs(r)<4*sg
        R.append((n,c_[3]*1e6,sg*1e6*np.sqrt(np.linalg.inv(X[w].T@X[w])[3,3])))
    return np.array(R)
R=folds(T0); md=lambda R:(np.average(R[:,1],weights=1/R[:,2]**2),len(R),R[:,1].std()/np.sqrt(len(R)))
print('all',md(R),'odd',md(R[R[:,0]%2==1]),'even',md(R[R[:,0]%2==0]))
# noise: same estimator at phase offsets
ph=[f for f in np.linspace(0,1,81)[1:-1] if min(f,1-f)*P>.9]; N=[folds(T0+f*P) for f in ph]; dd=np.array([md(r)[0] for r in N]); oe=np.array([md(r[r[:,0]%2==1])[0]-md(r[r[:,0]%2==0])[0] for r in N]); o=md(R[R[:,0]%2==1])[0]-md(R[R[:,0]%2==0])[0]
print('null depth scatter ppm',dd.std(),'max',dd.max(),'odd-even diff',o,'null sd',oe.std(),'frac larger',(abs(oe)>=abs(o)).mean(),len(oe)); i=np.argmax(dd); print('deepest other phase',ph[i],dd[i],'phase .5:',[(round(f,3),round(d)) for f,d in zip(ph,dd) if abs(f-.5)<.03])
for a in range(0,4): s=R[(q[np.searchsorted(t,T0+R[:,0]*P).clip(0,len(q)-1)]%4)==a]; print('season',a,md(s))
