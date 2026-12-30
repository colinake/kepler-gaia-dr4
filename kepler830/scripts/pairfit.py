"""Usage: pairfit.py <frame 0001|0002> [read] : target fit, leave-one-out comparison stars."""
import sys,time,pickle; from pairlib import *
from multiprocessing import Pool
def one(q):
    P=psf.loo(q); r=fit2(q,P,psf.k); s=sky(w,q,r); return dict(sid=q['sid'],g=q['g'],col=q['col'],ruwe=q['ruwe'],mp=q['mp'],X=q['X'],Y=q['Y'],peak=float(q['d'].max()),**{a:r[a] for a in('c1','c2','n','x','y','dx','dy','f1','f2','dm','sep_px')},sep=s[0],pa=s[1],e=s[2],nn=s[3])
if __name__=='__main__':
    t0=time.time(); f=sys.argv[1]; rd=int(sys.argv[2]) if len(sys.argv)>2 else 0; im,bad,g,w=load(f,rd); S=stars(im,bad,g,14.2,17.6)
    clean=[q for q in S if q['sid']!=TARGET and (q['ruwe']<1.25) and q['mp']<=1 and q['g']>14.7]; print(f,'stars',len(S),'psf stars',len(clean),'load',round(time.time()-t0),flush=True)
    psf=PSF(clean); pickle.dump((psf,S),open(W+f'psf_{f}_{rd}.pkl','wb'))   # reused by inject.py
    T=[q for q in S if q['g']<16.3 and q['sid']!=TARGET]; tq=[q for q in S if q['sid']==TARGET]; print('comparison',len(T),'psf',round(time.time()-t0),flush=True)
    with Pool(2) as p: R=pd.DataFrame(p.map(one,tq+T,chunksize=2))
    R['target']=R.sid==TARGET; R['frame']=f; R['read']=rd; R.to_csv(W+f'fit_{f}_{rd}.csv',index=False)
    t=R[R.target]; q=R[~R.target]; print(t.T.to_string()); d=(q.c1-q.c2); print('comp red chi2 single median',(q.c1/q.n).median(),'dchi2 pct 50/90/95/100',np.percentile(d,[50,90,95,100]).round(1)); print(q.assign(d=d).sort_values('d',ascending=False).head(8)[['sid','g','ruwe','mp','c1','c2','sep','pa','dm','X','Y']].to_string()); print(round(time.time()-t0))
