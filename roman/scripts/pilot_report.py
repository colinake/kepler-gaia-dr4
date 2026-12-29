"""Pilot tables: detections (grouped across frames), limits, comparison with ExoFOP/Furlan companions and Gaia DR3."""
from sub import *
import glob
HR=np.array([.3,.6,.8,1.0,1.3,1.5,1.8,2.2,3.0,3.8,12]); HM=np.array([3.5,5.1,5.8,6.4,7.2,7.6,8.2,9.2,10.4,11.1,13])
# HR/HM: brightness of the Roman F146 halo in matched-filter magnitudes below the star, from the host profiles
halo=lambda r: 10**(-.4*np.interp(r,HR,HM))
g4=pd.concat([pd.read_csv(S+'pilot_dr4.csv',header=None,names='source_id ra dec pmra pmdec g ref_epoch'.split(),comment='s')])
def refine(F,x,y):
    """sub-pixel peak of the matched-filter flux map (parabola in each axis)"""
    out=[]
    for ax in (0,1):
        v=[F[y,x+d] if ax==0 else F[y+d,x] for d in(-1,0,1)] if 0<x<F.shape[1]-1 and 0<y<F.shape[0]-1 else [np.nan]*3; den=v[0]-2*v[1]+v[2]
        out.append(float(np.clip(.5*(v[0]-v[2])/den,-.6,.6)) if np.isfinite(den) and den<0 else 0.)
    return x+out[0],y+out[1]
p=pd.read_csv(S+'pilot.csv').set_index('kepid'); det=[]; lim=[]
for f in sorted(glob.glob(S+'pr/*.pkl')):
    o=pickle.load(open(f,'rb')); k=o['sky']; r0,d0=k[0][0],k[1][0]; cd=np.cos(np.radians(d0))
    J=np.array([[(k[0][1]-r0)*cd,(k[0][2]-r0)*cd],[k[1][1]-d0,k[1][2]-d0]])*360; sn=o['sn'].astype(float).copy(); h=p.loc[o['kid']]
    src=[(a,b,o['F0']*10**(-.4*(m-o['g']-.7))) for a,b,m in o['nb']]   # Gaia neighbours; assume 0.7 mag redder than the host
    for _ in range(25):
        if not np.nanmax(sn)>5: break
        y,x=np.unravel_index(np.nanargmax(sn),sn.shape); rx,ry=refine(o['F'].astype(float),x,y); v=J@np.array([rx-H-o['fx'],ry-H-o['fy']]); s=np.hypot(*v); z=0 if s<1 else 1 if s<1.8 else 2
        fl=o['F'][y,x]; hal=sum(f*halo(np.hypot(a+H-x,b+H-y)*PX) for a,b,f in src); real=fl>3*hal
        if real: src.append((rx-H,ry-H,fl))
        if real: det.append(dict(kepid=o['kid'],koi=o['koi'],set=h.set,frame=o['frame'],sep=s,PA=np.degrees(np.arctan2(v[0],v[1]))%360,dx=v[0],dy=v[1],SN=sn[y,x],dF146=-2.5*np.log10(max(o['F'][y,x],1e-9)/o['F0']),ctl_higher=(o['C'][:,z]>sn[y,x]).mean()))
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
G=pd.DataFrame(G); q='roman/data/pilot_'; G[G.set=='validation'].round(3).to_csv(q+'validation_detections.csv',index=False); Lm.round(3).to_csv(q+'limits.csv',index=False)
p.reset_index()[['kepid','tic','koi','name','set','kp','rmin','n_ao','known']].to_csv(q+'sample.csv',index=False)
print('hosts done',Lm.groupby('set').kepid.nunique().to_dict()); print(Lm.groupby('set')[[c for c in Lm if c.startswith('lim_')]].median().to_string())
print('\nVALIDATION (Furlan/ExoFOP companions 0.6-3.8")'); n=0;rec=0
for kid,h in p[(p.set=='validation')&p.index.isin(Lm.kepid)].iterrows():
    done=[]
    for s,pa,fl,dm,fu in sorted(json.loads(h.known)):
        if not .6<s<3.8 or not pa: continue
        x,y=s*np.sin(np.radians(float(pa))),s*np.cos(np.radians(float(pa)))
        if any(np.hypot(x-a,y-b)<.3 for a,b in done): continue
        done.append((x,y)); hp=g4[np.hypot((g4.ra-h.ra)*np.cos(np.radians(h.dec)),g4.dec-h.dec)*3600<1.5].sort_values('g').iloc[0]; bx,by=x-hp.pmra*14.3e-3,y-hp.pmdec*14.3e-3; g=G[G.kepid==kid]; gx,gy=g.sep*np.sin(np.radians(g.PA)),g.sep*np.cos(np.radians(g.PA)); db=np.hypot(gx-bx,gy-by); dc=np.hypot(gx-x,gy-y); d=np.fmin(db,dc); ok=len(d) and d.min()<.3; d=d if not ok else d.where(d<.3).where(g.dF146==g.dF146[d<.3].min()); n+=1; rec+=bool(ok)
        print(h.koi,round(s,2),round(float(pa)),fl,dm,'->',('sep %.2f PA %.0f dF146 %.2f SN %.0f seen %d/%d'%tuple(g.loc[d.idxmin(),['sep','PA','dF146','SN','n_seen','n_frames']])) +' | miss if co-moving %.2f, if background %.2f'%(dc[d.idxmin()],db[d.idxmin()]) if ok else 'NOT RECOVERED')
print('recovered',rec,'of',n)
c=pd.read_csv('data/koi_cumulative.csv').set_index('kepid')
def extra(r):
    h=p.loc[r.kepid]; q=c.loc[[r.kepid]]; q=q[q.koi_disposition=='CONFIRMED']; dep=q.koi_depth.min()
    x,y=r.sep*np.sin(np.radians(r.PA)),r.sep*np.cos(np.radians(r.PA)); cd=np.cos(np.radians(h.dec)); dd=np.hypot((g4.ra-h.ra)*cd,g4.dec-h.dec)*3600; near=g4[dd<6.4]
    hs=near.sort_values('g').assign(d=dd)[lambda t:t.d<1.2].iloc[0]; m=np.hypot((near.ra-hs.ra)*cd*3600-x,(near.dec-hs.dec)*3600-y)<.4
    sh=(np.nan_to_num(hs.pmra)*14.3e-3,np.nan_to_num(hs.pmdec)*14.3e-3); kn=[(a[0]*np.sin(np.radians(float(a[1]))),a[0]*np.cos(np.radians(float(a[1])))) for a in json.loads(h.known) if a[1]]
    return pd.Series(dict(gaia_dr4=bool(m.any()),min_depth_ppm=dep,dmag_needed=-2.5*np.log10(dep*1e-6),known=any(min(np.hypot(a-x,b-y),np.hypot(a-sh[0]-x,b-sh[1]-y))<.4 for a,b in kn)))
P=G[G.set=='pilot'].copy(); P=pd.concat([P,P.apply(extra,axis=1)],axis=1)
P['tier']=np.where(P.sep<.7,'inner',np.where(P.n_seen>1,'repeat',np.where((P.n_frames==1)&(P.SN>10),'single','weak'))); P.round(3).to_csv(q+'detections.csv',index=False)
print('\nPILOT by tier',P.tier.value_counts().to_dict()); K=P[P.tier.isin(['repeat','single'])]; new=K[~K.gaia_dr4&~K.known]; print('not in Gaia DR4 or ExoFOP:',len(new),'around',new.kepid.nunique(),'hosts; repeat only:',(new.tier=='repeat').sum(),'; largest flux dilution of any good detection %.1f%% -> radius %.1f%%'%(100*10**(-.4*K.dF146.min()),50*10**(-.4*K.dF146.min())),'; new with dF146<needed: hosts',new[new.dF146<new.dmag_needed].kepid.nunique())
print('good detections',len(K),'around',K.kepid.nunique(),'of 50 hosts; already in Gaia DR4',int(K.gaia_dr4.sum()),'; in ExoFOP',int(K.known.sum()))
for lo,hi in((.7,1.5),(1.5,2.5),(2.5,3.3),(3.3,3.8)): n=K[(K.sep>=lo)&(K.sep<hi)&(K.dF146<8)]; print(f'density {lo}-{hi}" dmag<8: {len(n)} -> {len(n)/50/np.pi/(hi*hi-lo*lo):.4f} per arcsec2 per host')
print('could make the shallowest dip (dF146<needed):',int((K.dF146<K.dmag_needed).sum()),'stars,',K[K.dF146<K.dmag_needed].kepid.nunique(),'hosts')
print(K[(K.dF146<7.3)&~K.gaia_dr4&~K.known].sort_values('dF146').round(2)[['koi','name','sep','PA','dF146','SN','n_seen','n_frames','ctl_higher','tier','gaia_dr4','known','dmag_needed','kp']].to_string(index=False))
