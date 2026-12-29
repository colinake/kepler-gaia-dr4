"""Pilot: stream L2 frames, keep reference/injection cutouts (G<15.8 and unsaturated isolated stars), delete the raw file.
Needs $ROMAN_WORK/pilot.csv and pilot_frames.csv."""
import os,sys,time,pickle,io,re,requests,numpy as np,pandas as pd,warnings; warnings.filterwarnings('ignore')
import roman_datamodels as rdm
from concurrent.futures import ThreadPoolExecutor,ProcessPoolExecutor
from lib import S,H,fetch
A=pd.read_parquet(S+'frames.parquet').set_index('obs_id')
def near(o,n):
    B=A[A.index.str.startswith(o[:8])&A.index.str.contains(o[-10:-5])]; return list((B.t_min-B.loc[o].t_min).abs().sort_values().index[:n])
def grab(o):
    fo=S+f'pl/{o}.pkl'
    if os.path.exists(fo): return 0
    if not os.path.exists(S+f'gaia/{o}.csv'): return -1
    fn=fetch(o)
    if fn is None: return -2
    g=pd.read_csv(S+f'gaia/{o}.csv'); dm=rdm.open(fn); m=dm.meta; dt=m.exposure.start_time.jyear-2016
    ra=(g.ra+np.nan_to_num(g.pmra)*dt/3.6e6/np.cos(np.radians(g.dec))).values; de=(g.dec+np.nan_to_num(g.pmdec)*dt/3.6e6).values
    x,y=[np.asarray(v) for v in m.wcs.invert(ra,de,with_bounding_box=False)]; G=g.g.values
    d=np.array(dm.data,np.float32); q=np.array(dm.dq); b=np.nanmedian(d); L=[]; st=[]
    for i in np.where(G<18.6)[0]:
        X,Y=int(round(x[i])),int(round(y[i]))
        if not(H<=X<4088-H and H<=Y<4088-H): continue
        s=np.hypot(x-x[i],y-y[i]); sl=np.s_[Y-H:Y+H+1,X-H:X+H+1]; r=None
        def rec():
            nb=(s>.5)&(s<95); return dict(obs=o,sid=int(g.source_id[i]),g=G[i],bprp=g.bp_rp[i],ra=ra[i],dec=de[i],x=x[i],y=y[i],X=X,Y=Y,c=d[sl]-b,q=q[sl],nb=np.c_[x[nb]-X,y[nb]-Y,G[nb]])
        if G[i]<15.8: r=rec(); r['sky']=np.array(m.wcs(X+np.array([0,10,0]),Y+np.array([0,0,10]),with_bounding_box=False)); L.append(r)
        if G[i]>15.6 and not(((s>.5)&(s<30)&(G<20.5)).any() or ((s>.5)&(s<150)&(G<G[i]-1.5)).any()) and not((q[sl][H-4:H+5,H-4:H+5]&3)>0).any(): st.append(r or rec())
    pickle.dump((L,st),open(fo,'wb')); dm.close(); os.remove(fn); return len(L)
if __name__=='__main__':
    p=pd.read_csv(S+'pilot.csv'); f=pd.read_csv(S+'pilot_frames.csv'); f=f[f.kepid.isin(p.kepid)]
    need=list(dict.fromkeys(o for h in f.frame for o in near(h,4))); open(S+'pilot_need.txt','w').write('\n'.join(need)); print('host frames',f.frame.nunique(),'frames needed',len(need),flush=True)
    U='https://gea.esac.esa.int/tap-server/tap/async'; jobs=[]; todo=[o for o in need if not os.path.exists(S+f'gaia/{o}.csv')]
    def job(c):
        for _ in range(4):
            w=' or '.join(f"1=contains(point('',ra,dec),circle('',{A.loc[o].s_ra:.5f},{A.loc[o].s_dec:.5f},0.095))" for o in c)
            q="select source_id,ra,dec,pmra,pmdec,parallax,phot_g_mean_mag as g,bp_rp from gaiadr3.gaia_source where phot_g_mean_mag<20.5 and ("+w+")"
            try:
                r=requests.post(U,data=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q,PHASE='RUN'),timeout=60,allow_redirects=False); j=r.headers['Location'].replace('http://','https://')
                for _ in range(60):
                    ph=requests.get(j+'/phase',timeout=30).text.strip()
                    if ph=='COMPLETED':
                        d=pd.read_csv(io.StringIO(requests.get(j+'/results/result',timeout=90).text))
                        for o in c: a=A.loc[o]; d[np.hypot((d.ra-a.s_ra)*np.cos(np.radians(a.s_dec)),d.dec-a.s_dec)<.095].to_csv(S+f'gaia/{o}.csv',index=False)
                        return len(d)
                    if ph in('ERROR','ABORTED'): break
                    time.sleep(3)
            except Exception: time.sleep(5)
        return -1
    with ThreadPoolExecutor(3) as ex: print('gaia',list(ex.map(job,[todo[i:i+8] for i in range(0,len(todo),8)])),flush=True)
    t=time.time()
    with ProcessPoolExecutor(4) as ex:
        for i,(o,r) in enumerate(zip(need,ex.map(grab,need))):
            if r<0 or i%25==0: print(i,o,r,round(time.time()-t),flush=True)
    print('GRABBED',round(time.time()-t))
