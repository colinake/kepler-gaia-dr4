"""Pilot: for each host and each frame containing it: subtract PSF, list detections, injection limits, leave-one-out controls."""
import os; os.environ['OMP_NUM_THREADS']='1'
from sub import *
from pilot_grab import near
from multiprocessing import Pool as MP
SEPS=[.6,.8,1.0,1.5,2.2,3.2]; DM=[3,4,5,6,7,8]
_p=pd.read_csv(S+'pilot.csv'); VAL=set(_p[_p.set=='validation'].kepid)
def task(a):
    kid,koi,ra,dec,o=a; fo=S+f'pr/{kid}_{o}.pkl'
    if os.path.exists(fo): return kid,'cached'
    L=[];st=[]
    for f in near(o,4):
        try: l,s=pickle.load(open(S+f'pl/{f}.pkl','rb')); L+=l; st+=s
        except FileNotFoundError: pass
    d=[np.hypot((s['ra']-ra)*np.cos(np.radians(dec)),s['dec']-dec)*3600 if s['obs']==o else 99 for s in L]
    if not d or min(d)>1.5: return kid,'host not usable'
    T=L.pop(int(np.argmin(d))); ok=[]
    if kid in VAL: T['nb']=T['nb'][np.hypot(T['nb'][:,0],T['nb'][:,1])*PX>3.9]   # blind test: hide Gaia's own companions
    for s in L:
        n=s['nb']; r=np.hypot(n[:,0],n[:,1])
        if s['sid']==T['sid'] or ((r<35)&(n[:,2]<s['g']+3)).any(): continue
        s['cl']=clean(s); ok.append(s)
    refs=sorted([s for s in ok if s['g']<max(T['g']+1.8,13.5)],key=lambda s:abs(s['g']-T['g']-.4)+(0 if s['obs']==o else .5))[:70]
    try:
        p,sc=flux_model(st); ker,_=stamp_kernel(st); b=T['bprp'] if np.isfinite(T['bprp']) else .9; F0=10**(np.polyval(p,b)-.4*T['g'])
        res,R=reduce(T,refs); F,sn=mfilter(res,R,ker); inj=[]
        for r in SEPS:
            for th in np.arange(6)*np.pi/3+.2:
                x=T['x']-T['X']+r/PX*np.cos(th); y=T['y']-T['Y']+r/PX*np.sin(th); X,Y=int(round(x))+H,int(round(y))+H; w=np.s_[Y-1:Y+2,X-1:X+2]
                for dm in DM[::-1]:   # brightest last; stop once two in a row are recovered
                    rr,_=reduce(T,refs,inject=put(ker,x,y,F0*10**(-.4*dm))); _,s2=mfilter(rr,R,ker); v=np.nanmax(s2[w]) if np.isfinite(s2[w]).any() else np.nan; inj.append((r,th,dm,v))
                    if len(inj)>1 and v>5 and inj[-2][:2]==(r,th) and inj[-2][3]>5: break
        C=[]
        for i,s in enumerate(refs[:15]):
            try:
                r2,R2=reduce(s,[q for q in refs if q['sid']!=s['sid']]); _,s2=mfilter(r2,R2,ker); C.append([np.nanmax(np.where((R2>=u)&(R2<v),s2,np.nan)) for u,v in((.5,1),(1,1.8),(1.8,3.8))])
            except Exception: pass
        pickle.dump(dict(kid=kid,koi=koi,frame=o,g=T['g'],bprp=T['bprp'],F0=F0,colscat=sc,nref=len(refs),res=res.astype('f4'),sn=sn.astype('f4'),F=F.astype('f4'),R=R.astype('f4'),inj=inj,C=np.array(C),nb=T['nb'],fx=T['x']-T['X'],fy=T['y']-T['Y'],sky=T['sky']),open(fo,'wb'))
        return kid,'ok'
    except Exception as e: return kid,'ERR '+repr(e)[:80]
if __name__=='__main__':
    p=pd.read_csv(S+'pilot.csv').set_index('kepid'); f=pd.read_csv(S+'pilot_frames.csv'); f=f[f.kepid.isin(p.index)]
    jobs=[(r.kepid,p.loc[r.kepid].koi,p.loc[r.kepid].ra,p.loc[r.kepid].dec,r.frame) for r in f.itertuples()]; import collections
    with MP(4) as P: R=list(P.imap_unordered(task,jobs)); print(len(jobs),collections.Counter(x[1] for x in R))
