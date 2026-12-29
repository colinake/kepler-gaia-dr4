import sys,os,io,time,requests,pandas as pd,numpy as np,re
from gprefetch import near,S
U='https://gea.esac.esa.int/tap-server/tap/async'; t=time.time()
def submit(k,todo):
    c=' or '.join(f"1=contains(point('',ra,dec),circle('',{ra:.5f},{de:.5f},0.095))" for _,ra,de in todo)
    q=f"select source_id,ra,dec,pmra,pmdec,parallax,phot_g_mean_mag as g,bp_rp from gaiadr3.gaia_source where phot_g_mean_mag<20.5 and ({c})"
    for i in range(8):
        r=requests.post(U,data=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q,PHASE='RUN'),timeout=40,allow_redirects=False)
        if r.status_code in(302,303): return r.headers['Location'].replace('http://','https://')
        print(k,r.status_code,re.sub('<[^>]+>|\s+',' ',r.text)[-200:]); time.sleep(4)
leads=pd.read_csv('data/roman/lead_frames.csv').obs.tolist(); todo={}
for a in leads:
    l,B=near(a,9)
    for o in l:
        if not os.path.exists(S+f'gaia/{o}.csv'): todo[o]=(o,B.loc[o].s_ra,B.loc[o].s_dec)
todo=list(todo.values()); print(len(todo)); ch=[todo[i:i+8] for i in range(0,len(todo),8)]
jobs=[(c,submit(i,c)) for i,c in enumerate(ch)]; print(jobs[0][1])
while jobs and time.time()-t<105:
    for c,j in list(jobs):
        if j is None: jobs.remove((c,j)); continue
        try: p=requests.get(j+'/phase',timeout=20).text.strip()
        except Exception: continue
        if p=='COMPLETED':
            d=pd.read_csv(io.StringIO(requests.get(j+'/results/result',timeout=60).text))
            for o,ra,de in c:
                s=np.hypot((d.ra-ra)*np.cos(np.radians(de)),d.dec-de)<.095; d[s].to_csv(S+f'gaia/{o}.csv',index=False)
            jobs.remove((c,j)); print('done',len(d),round(time.time()-t))
        elif p in('ERROR','ABORTED'): print(p); jobs.remove((c,j))
    time.sleep(3)
print('left',len(jobs),round(time.time()-t),[j for _,j in jobs])
