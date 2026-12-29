import sys,os,io,time,requests,pandas as pd
S=os.environ.get('ROMAN_WORK','data/cache/roman')+'/'; A=pd.read_parquet(S+'frames.parquet'); t=time.time()
def near(tgt,n):
    det=tgt[-10:-5]; B=A[A.obs_id.str.startswith(tgt[:8])&A.obs_id.str.contains(det)].set_index('obs_id'); return list((B.t_min-B.loc[tgt].t_min).abs().sort_values().index[:n]),B
if __name__=='__main__':
    todo=[]
    for a in sys.argv[2:]: l,B=near(a,int(sys.argv[1])); todo+=[(o,B.loc[o].s_ra,B.loc[o].s_dec) for o in l if not os.path.exists(S+f'gaia/{o}.csv')]
    w=2
    while todo and time.time()-t<95:
        o,ra,de=todo[0]
        q=f"select source_id,ra,dec,pmra,pmdec,parallax,phot_g_mean_mag as g,bp_rp from gaiadr3.gaia_source where 1=contains(point('',ra,dec),circle('',{ra},{de},0.095)) and phot_g_mean_mag<20.5"
        try:
            r=requests.post('https://gea.esac.esa.int/tap-server/tap/sync',data=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q),timeout=30)
            if r.ok and r.text.startswith('source_id'): open(S+f'gaia/{o}.csv','w').write(r.text); todo.pop(0); w=2; continue
        except Exception: pass
        time.sleep(w); w=min(w*1.5,15)
    print('left',len(todo),round(time.time()-t))
