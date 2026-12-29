"""contrast curve by injection/recovery + leave-one-out controls. usage run2.py KOI frame"""
from sub import *
koi,t=sys.argv[1:3]; T,L,st=load(t,koi); p,sc=flux_model(st); ker,_=stamp_kernel(st)
def flux(s): b=s['bprp'] if np.isfinite(s['bprp']) else .9; return 10**(np.polyval(p,b)-.4*s['g'])
F0=flux(T); refs=[s for s in L if s['g']<max(T['g']+1.8,13.5)]
if len(refs)>90: refs=sorted(refs,key=lambda s:abs(s['g']-T['g']-.4)+(0 if s['obs']==t else .5))[:90]
SEPS=[.6,.8,1.0,1.25,1.5,1.75,2.2,3.2]; DM=[3,4,5,6,7,8,9]
def one(a):
    r,th,dm=a; x=T['x']-T['X']+r/PX*np.cos(th); y=T['y']-T['Y']+r/PX*np.sin(th)
    F=F0*10**(-.4*dm); res,R=reduce(T,refs,inject=put(ker,x,y,F)); f,sn=mfilter(res,R,ker); X,Y=int(round(x))+H,int(round(y))+H
    w=np.s_[Y-1:Y+2,X-1:X+2]; return r,dm,np.nanmax(sn[w]) if np.isfinite(sn[w]).any() else np.nan,np.nanmax(f[w])/F if np.isfinite(f[w]).any() else np.nan
def ctl(i):
    s=refs[i]
    try: return ctl0(i)
    except Exception: return (np.nan,)*6
def ctl0(i):
    s=refs[i]; o=[r for j,r in enumerate(refs) if j!=i and not(r['sid']==s['sid'])]; res,R=reduce(s,o); f,sn=mfilter(res,R,ker)
    v=lambda a,b:(np.nanmax(np.where((R>=a)&(R<b),sn,np.nan)))
    return s['g'],s['obs']==t,v(.5,1),v(1,1.3),v(1.3,1.8),v(1.8,3.5)
if __name__=='__main__':
    res,R=reduce(T,refs); f,sn=mfilter(res,R,ker)
    v=lambda a,b:(np.nanmax(np.where((R>=a)&(R<b),sn,np.nan)))
    h=dict(koi=koi,frame=t,G=T['g'],F0=F0,refs=len(refs),host=[round(float(x),1) for x in (v(.5,1),v(1,1.3),v(1.3,1.8),v(1.8,3.5))])
    ph=np.arange(8)*np.pi/4+.13; job=[(r,q,d) for r in SEPS for d in DM for q in ph]
    ci=[i for i in np.argsort([abs(s['g']-T['g'])+(0 if s['obs']==t else .4) for s in refs])[:40]]
    with Pool(1) as P: A=pd.DataFrame(P.map(one,job,chunksize=20),columns=['sep','dm','sn','thru']); C=np.array(P.map(ctl,ci)); C=C[np.isfinite(C[:,0])]
    comp=A.assign(d=A.sn>5).pivot_table(index='sep',columns='dm',values='d',aggfunc='mean'); th=A[A.dm==7].groupby('sep').thru.median()
    lim={}
    for r in SEPS:
        c=comp.loc[r].values; ok=[d for d,x in zip(DM,c) if x>=.9]; lim[r]=max([d for i,d in enumerate(DM) if (c[:i+1]>=.9).all()],default=0)
    print(json.dumps(h)); print('PA-averaged completeness at S/N>5\n',comp.round(2).to_string()); print('90% limit',lim); print('throughput dm7',th.round(2).to_dict())
    print('controls max S/N per zone (.5-1,1-1.3,1.3-1.8,1.8-3.5) median',np.nanmedian(C[:,2:],0).round(1),'90%',np.nanpercentile(C[:,2:],90,axis=0).round(1),'frac>5',(C[:,2:]>5).mean(0).round(2),'n',len(C))
    pickle.dump(dict(h=h,A=A,C=C,lim=lim,res=res,sn=sn,F=f,R=R),open(S+f'out_{koi}_{t}.pkl','wb'))
