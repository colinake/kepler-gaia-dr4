"""Pilot tables: detections (grouped across frames), limits, comparison with ExoFOP/Furlan companions and Gaia DR3."""
from sub import *
import glob
p=pd.read_csv(S+'pilot.csv').set_index('kepid'); det=[]; lim=[]
for f in sorted(glob.glob(S+'pr/*.pkl')):
    o=pickle.load(open(f,'rb')); k=o['sky']; r0,d0=k[0][0],k[1][0]; cd=np.cos(np.radians(d0))
    J=np.array([[(k[0][1]-r0)*cd,(k[0][2]-r0)*cd],[k[1][1]-d0,k[1][2]-d0]])*360; sn=o['sn'].astype(float).copy(); h=p.loc[o['kid']]
    for _ in range(8):
        if not np.nanmax(sn)>5: break
        y,x=np.unravel_index(np.nanargmax(sn),sn.shape); v=J@np.array([x-H-o['fx'],y-H-o['fy']]); s=np.hypot(*v); z=0 if s<1 else 1 if s<1.8 else 2
        det.append(dict(kepid=o['kid'],koi=o['koi'],set=h.set,frame=o['frame'],sep=s,PA=np.degrees(np.arctan2(v[0],v[1]))%360,dx=v[0],dy=v[1],SN=sn[y,x],dF146=-2.5*np.log10(max(o['F'][y,x],1e-9)/o['F0']),ctl_higher=(o['C'][:,z]>sn[y,x]).mean()))
        sn[max(0,y-4):y+5,max(0,x-4):x+5]=np.nan
    I=pd.DataFrame(o['inj'],columns=['sep','th','dm','sn']); row=dict(kepid=o['kid'],koi=o['koi'],set=h.set,frame=o['frame'],G=o['g'],colour_scatter=o['colscat'],n_refs=o['nref'])
    for r,g in I.groupby('sep'):   # per angle: faintest dm recovered with everything brighter tested also recovered; limit = the 2nd-lowest of 6 angles
        a=sorted(max([d for d in t[t.sn>5].dm],default=0) for _,t in g.groupby('th')); row[f'lim_{r}']=a[1]
    nb=o['nb']; row['gaia_dr3_within_4']=json.dumps([(round(float(np.hypot(a-o['fx'],b-o['fy'])*PX),2),round(float(m-o['g']),1)) for a,b,m in nb if np.hypot(a-o['fx'],b-o['fy'])*PX<4]); lim.append(row)
D=pd.DataFrame(det); Lm=pd.DataFrame(lim); nf=Lm.groupby('kepid').frame.nunique(); G=[]
for kid,g in D.groupby('kepid'):
    g=g.sort_values('SN',ascending=False); used=set()
    for i,a in g.iterrows():
        if i in used: continue
        m=g[(np.hypot(g.dx-a.dx,g.dy-a.dy)<.25)&((g.dF146-a.dF146).abs()<.7)]; m=m[~m.index.isin(used)].drop_duplicates('frame'); used|=set(m.index)
        G.append(dict(kepid=kid,koi=a.koi,name=p.loc[kid,'name'],set=a.set,sep=np.hypot(m.dx.mean(),m.dy.mean()),PA=np.degrees(np.arctan2(m.dx.mean(),m.dy.mean()))%360,dF146=m.dF146.mean(),SN=a.SN,n_seen=len(m),n_frames=nf[kid],ctl_higher=m.ctl_higher.min(),rmin=p.loc[kid,'rmin'],kp=p.loc[kid,'kp']))
G=pd.DataFrame(G); q='roman/data/pilot_'; G.round(3).to_csv(q+'detections.csv',index=False); Lm.round(3).to_csv(q+'limits.csv',index=False)
p.reset_index()[['kepid','tic','koi','name','set','kp','rmin','n_ao','known']].to_csv(q+'sample.csv',index=False)
print('hosts done',Lm.groupby('set').kepid.nunique().to_dict()); print(Lm.groupby('set')[[c for c in Lm if c.startswith('lim_')]].median().to_string())
print('\nVALIDATION (Furlan/ExoFOP companions 0.6-3.8")'); n=0;rec=0
for kid,h in p[(p.set=='validation')&p.index.isin(Lm.kepid)].iterrows():
    done=[]
    for s,pa,fl,dm,fu in sorted(json.loads(h.known)):
        if not .6<s<3.8 or not pa: continue
        x,y=s*np.sin(np.radians(float(pa))),s*np.cos(np.radians(float(pa)))
        if any(np.hypot(x-a,y-b)<.3 for a,b in done): continue
        done.append((x,y)); g=G[G.kepid==kid]; d=np.hypot(g.sep*np.sin(np.radians(g.PA))-x,g.sep*np.cos(np.radians(g.PA))-y); ok=len(d) and d.min()<.3; n+=1; rec+=bool(ok)
        print(h.koi,round(s,2),round(float(pa)),fl,dm,'->',('sep %.2f PA %.0f dF146 %.2f SN %.0f seen %d/%d'%tuple(g.loc[d.idxmin(),['sep','PA','dF146','SN','n_seen','n_frames']])) if ok else 'NOT RECOVERED')
print('recovered',rec,'of',n)
P=G[(G.set=='pilot')]; print('\nPILOT detections: total',len(P),'seen in 2+ frames',(P.n_seen>1).sum()); print(P[(P.dF146<8)&((P.n_seen>1)|(P.n_frames==1))].sort_values('dF146').round(2).drop(columns=['set','kepid']).to_string())
