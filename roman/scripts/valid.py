from sub import *
rows=[]
for t,koi in(('r0108702030001001011_0001_wfi05_f146','K05833.01'),('r0108701016001001007_0002_wfi17_f146','K02677.01')):
    T,L,st=load(t,koi); p,_=flux_model(st); ker,_=stamp_kernel(st); allL=pickle.load(open(S+f'lib/{t}.pkl','rb')); seen=set()
    for s in allL:
        fx,fy=s['x']-s['X'],s['y']-s['Y']; n=s['nb']; d=np.hypot(n[:,0]-fx,n[:,1]-fy)*PX; w=np.where((d>.7)&(d<3.7))[0]
        if s['g']<11 or len(w)!=1 or not 1.5<n[w[0],2]-s['g']<8.5 or s['sid'] in seen: continue
        seen.add(s['sid']); s=dict(s); X,Y,G=n[w[0]]; s['nb']=np.delete(n,w[0],0)
        try: res,R=reduce(s,[r for r in L if r['sid']!=s['sid'] and r['g']<s['g']+1.8]); F,sn=mfilter(res,R,ker)
        except Exception as e: continue
        x,y=int(round(X))+H,int(round(Y))+H; W=np.s_[y-1:y+2,x-1:x+2]
        if not np.isfinite(sn[W]).any(): rows.append((koi,s['g'],d[w[0]],G-s['g'],np.nan,np.nan)); continue
        F0=10**(np.polyval(p,s['bprp'])-.4*s['g']); rows.append((koi,s['g'],d[w[0]],G-s['g'],np.nanmax(sn[W]),-2.5*np.log10(max(np.nanmax(F[W]),1e-3)/F0)))
D=pd.DataFrame(rows,columns=['field','G','sep','dG','sn','dF146']).sort_values(['field','sep']); D.to_csv('roman/data/gaia_companion_recovery.csv',index=False)
print(D.round(2).to_string()); print(D.groupby('field').sn.agg(n='size',rec=lambda v:(v>5).sum(),masked=lambda v:v.isna().sum()))
