"""Gaia DR4 epoch G photometry against scan angle: position angle of the pair, and a rough G contrast from the along-axis level.
Usage: gaiaphot.py <dir with EPOCH_PHOTOMETRY.bin, EPOCH_IMAGE.bin>"""
import sys,csv,numpy as np; csv.field_size_limit(10**9); D=sys.argv[1]+'/'
R=lambda n:list(csv.DictReader(l for l in open(D+n+'.bin') if not l.startswith('#')))
A={r['transit_id']:float(r['scan_pos_angle'].strip('()').split(',')[4]) for r in R('EPOCH_IMAGE')}
P=np.array([(A.get(r['transit_id'],np.nan),*[float(r[k] or 'nan') for k in('g_flux','bp_flux','rp_flux')]) for r in R('EPOCH_PHOTOMETRY')]); P=P[np.isfinite(P).all(1)]
def model(pa,w):                                   # step-like drop when the scan is within w deg of the pair axis
    d=abs((P[:,0]-pa+90)%180-90); s=1/(1+np.exp((d-w)/4)); X=np.stack([np.ones(len(d)),s],1); c,*_=np.linalg.lstsq(X,P[:,1],rcond=None); r=P[:,1]-X@c; return abs(r).sum(),c,r
g=[(model(pa,w)[0],pa,w) for pa in np.arange(0,180,1) for w in np.arange(8,50,2)]; b=min(g); print('best PA %d half-width %d mean|res| %.0f vs %.0f constant'%(b[1],b[2],b[0]/len(P),abs(P[:,1]-np.median(P[:,1])).mean()))
rng=np.random.default_rng(1); P0=P; pas=[]
for _ in range(60): P=P0[rng.integers(0,len(P0),len(P0))]; pas.append(min((model(pa,b[2])[0],pa) for pa in range(b[1]-25,b[1]+26))[1])
P=P0; print('bootstrap PA %.1f +/- %.1f'%(np.mean(pas),np.std(pas)))
d=abs((P[:,0]-b[1]+90)%180-90)
print('scatter/median: BP %.4f RP %.4f G %.4f'%tuple(np.std(P[:,k])/np.median(P[:,k]) for k in(2,3,1)))
hi=np.median(P[d>65,1]); lo=P[(d<25)&(P[:,1]<16500),1]; lo_=np.median(lo); print('across-axis level %.0f, along-axis low level %.0f (n=%d of %d within 25 deg), ratio %.3f, implied secondary/primary %.2f = %.2f mag if the low level is the primary alone'%(hi,lo_,len(lo),(d<25).sum(),lo_/hi,hi/lo_-1,-2.5*np.log10(hi/lo_-1)))
