"""Build a cutout library: host + bright Gaia stars from the same detector in frames taken close in time."""
import sys,os,time,io,requests,numpy as np,pandas as pd,warnings; warnings.filterwarnings('ignore')
import roman_datamodels as rdm
from concurrent.futures import ThreadPoolExecutor
S=os.environ.get('ROMAN_WORK','data/cache/roman')+'/'
H=50
def fetch(o):
    fn=S+f'raw/{o}_cal.asdf'
    if os.path.exists(fn) and os.path.getsize(fn)>1e8: return fn
    for i in range(3):
        try:
            r=requests.get('https://mast.stsci.edu/search/roman/api/v0.1/retrieve_product',params=dict(product_name=o+'_cal.asdf'),timeout=100)
            if r.ok and len(r.content)>1e8: open(fn,'wb').write(r.content); return fn
        except Exception as e: pass
    return None
def gaia(o,ra,dec):
    fn=S+f"gaia/{o}.csv"
    return pd.read_csv(fn) if os.path.exists(fn) else None
def gaia_old(o,ra,dec):
    fn=S+f'gaia/{o}.csv'
    if os.path.exists(fn): return pd.read_csv(fn)
    p={'-source':'I/355/gaiadr3','-c':f'{ra} {dec}','-c.r':'0.095','-c.u':'deg','-out':'Source,RA_ICRS,DE_ICRS,pmRA,pmDE,Plx,Gmag,BP-RP','Gmag':'<20.5','-out.max':'50000'}
    for i in range(4):
        try:
            r=requests.get('https://vizier.cds.unistra.fr/viz-bin/asu-tsv',params=p,timeout=40)
            L=[l for l in r.text.split('\n') if l and l[0]!='#']
            if len(L)>50:
                d=pd.DataFrame([l.split('\t') for l in L[3:]],columns=['source_id','ra','dec','pmra','pmdec','parallax','g','bp_rp']).apply(lambda c:pd.to_numeric(c.str.strip(),errors='coerce'))
                d=d.dropna(subset=['ra','dec','g']); d['source_id']=d.source_id.astype('int64'); d.to_csv(fn,index=False); return d
        except Exception: pass
        time.sleep(2)
    return None
def proc(o,host,fr):
    r=fr.loc[o]; fn=fetch(o)
    if fn is None: return o,'nofile',[]
    g=gaia(o,r.s_ra,r.s_dec)
    if g is None: return o,"nogaia",[]
    dm=rdm.open(fn); m=dm.meta
    yr=m.exposure.start_time.jyear; dt=yr-2016.0
    ra=g.ra+np.nan_to_num(g.pmra)*dt/3.6e6/np.cos(np.radians(g.dec)); de=g.dec+np.nan_to_num(g.pmdec)*dt/3.6e6
    x,y=[np.asarray(v) for v in m.wcs.invert(ra.values,de.values,with_bounding_box=False)]
    d=np.array(dm.data,np.float32)+(np.nan_to_num(np.array(dm.dumo,np.float32)) if o.startswith('r0108701') else 0); q=np.array(dm.dq); e=np.array(dm.err,np.float32); bkg=np.nanmedian(d)
    out=[]
    for i in np.where(g.g.values<15.3)[0]:
        X,Y=int(round(x[i])),int(round(y[i]))
        if not(H<=X<4088-H and H<=Y<4088-H): continue
        sl=np.s_[Y-H:Y+H+1,X-H:X+H+1]
        sep=np.hypot(x-x[i],y-y[i]); nb=(sep>0.5)&(sep<95)
        out.append(dict(obs=o,sid=int(g.source_id[i]),g=g.g[i],bprp=g.bp_rp[i],ra=ra[i],dec=de[i],x=x[i],y=y[i],X=X,Y=Y,c=d[sl]-bkg,q=q[sl],e=e[sl],nb=np.c_[x[nb]-X,y[nb]-Y,g.g.values[nb]],
          sky=np.array(m.wcs(X+np.array([0,10,0]),Y+np.array([0,0,10]),with_bounding_box=False))))
    return o,'ok',out
if __name__=='__main__':
    os.makedirs(S+'gaia',exist_ok=True); os.makedirs(S+'lib',exist_ok=True)
    tgt=sys.argv[1]; n=int(sys.argv[2]); t=time.time()
    A=pd.read_parquet(S+'frames.parquet'); det=tgt[-10:-5]; A=A[A.obs_id.str.startswith(tgt[:8])&A.obs_id.str.contains(det)].sort_values('t_min').set_index('obs_id')
    t0=A.loc[tgt].t_min; near=(A.t_min-t0).abs().sort_values().index[:n]
    with ThreadPoolExecutor(3) as ex: R=list(ex.map(lambda o:proc(o,None,A),near))
    L=sum([r[2] for r in R],[]); import pickle; pickle.dump(L,open(S+f'lib/{tgt}.pkl','wb'))
    print(tgt,[(r[0][8:24],r[1],len(r[2])) for r in R],len(L),round(time.time()-t))
