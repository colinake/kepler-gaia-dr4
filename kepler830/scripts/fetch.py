"""Download the inputs into $K830_WORK (outside git, about 2.3 GB). Usage: fetch.py roman | gaia | tables | kepler"""
import os,sys,time,requests
from concurrent.futures import ThreadPoolExecutor
W=os.environ['K830_WORK']+'/'; POS="1=contains(point('',ra,dec),circle('',295.05429,42.75684,%s))"; T4='2077956171965293952'
def save(url,path,**p):
    os.makedirs(os.path.dirname(path),exist_ok=True); r=requests.get(url,params=p,timeout=300); r.raise_for_status(); open(path,'wb').write(r.content); print(path,len(r.content),flush=True)
def tap(q,path):
    r=requests.post('https://gea.esac.esa.int/tap-server/tap/async',data=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q,PHASE='RUN'),timeout=60,allow_redirects=False); j=r.headers['Location'].replace('http://','https://')
    while (s:=requests.get(j+'/phase',timeout=60).text.strip()) not in('COMPLETED','ERROR','ABORTED'): time.sleep(3)
    if s!='COMPLETED': raise SystemExit(s)
    save(j+'/results/result',path)
def epoch(kind,sid,path): save('https://gea.esac.esa.int/data-server/data',path,RETRIEVAL_TYPE=kind,ID=sid,RELEASE='Gaia DR4',DATA_STRUCTURE='DATAMODEL_STANDARD',FORMAT='csv')
if sys.argv[1]=='roman':
    J=[('https://mast.stsci.edu/search/roman/api/v0.1/retrieve_product?product_name='+n,W+'raw/'+n) for f in('0001','0002') for l in('cal','uncal') for n in[f'r0108702036001001014_{f}_wfi14_f146_{l}.asdf']]
    J+=[(f'https://roman-crds.stsci.edu/unchecked_get/references/roman/roman_wfi_{a}_{b}.asdf',W+f'crds/{a}.asdf') for a,b in(('linearity','0084'),('gain','0060'),('flat','1243'))]
    with ThreadPoolExecutor(4) as ex: list(ex.map(lambda j:save(*j),J))
elif sys.argv[1]=='gaia':
    for k in('EPOCH_IMAGE','EPOCH_PHOTOMETRY'): epoch(k,T4,W+f'gaia/{k}.bin')
    save_=open(W+'gaia/EPOCH_IMAGE.bin','rb').read(); open(W+'gaia/target.csv','wb').write(save_)
    ids=[l.split(',')[0] for l in open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'../data/gaia_image_fit.csv')).read().splitlines()[1:] if l[0].isdigit()]
    with ThreadPoolExecutor(3) as ex: list(ex.map(lambda s:epoch('EPOCH_IMAGE',s,W+f'gaia/lsf/{s}.csv'),ids))
elif sys.argv[1]=='kepler':
    import re; U='https://archive.stsci.edu/missions/kepler/lightcurves/0072/007211469/'; n=sorted(set(re.findall(r'kplr\d+-\d+_llc\.fits',requests.get(U,timeout=60).text)))
    with ThreadPoolExecutor(6) as ex: list(ex.map(lambda f:save(U+f,W+'lc/'+f),n))
else:
    tap("select source_id,ra,dec,pmra,pmdec,parallax,ruwe,ipd_frac_multi_peak,phot_g_mean_mag as g,bp_rp from gaiadr3.gaia_source where phot_g_mean_mag<20.5 and "+POS%.25,W+'gaia_cone.csv')
    tap("select floor(phot_g_mean_mag*4)/4 as gb,count(*) as n from gaiadr3.gaia_source where phot_g_mean_mag<20 and "+POS%.5+" group by gb",W+'counts.csv')
    save('https://exoplanetarchive.ipac.caltech.edu/TAP/sync',W+'ks.csv',query="select kepid,kepmag,jmag,hmag,kmag,teff,logg,av from keplerstellar where st_delivname='q1_q17_dr25_stellar' and logg>4.1 and teff between 4000 and 6700 and kepmag<15.5",format='csv')
    tap("select source_id,ra,dec,phot_g_mean_mag as g,phot_bp_mean_mag as bp,phot_rp_mean_mag as rp,parallax,parallax_error,ruwe from gaiadr3.gaia_source where phot_g_mean_mag<15.5 and parallax>0.4 and parallax/parallax_error>20 and ruwe<1.2 and "+POS%1.5,W+'gaia_field.csv')
    ids=','.join(l.split(',')[0] for l in open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'../data/gaia_image_fit.csv')).read().splitlines()[1:] if l[0].isdigit())
    tap('select source_id,parallax,parallax_error from gaiadr4.gaia_source where source_id in (%s)'%ids,W+'gaia/catalogue.csv')
    save('https://exoplanetarchive.ipac.caltech.edu/TAP/sync',W+'kep_near.csv',query="select kepid,ra,dec,kepmag,jmag,hmag,kmag from keplerstellar where st_delivname='q1_q17_dr25_stellar' and logg>3.9 and teff between 4300 and 7000 and kepmag<15.5 and ra between 293 and 297.1 and dec between 41.2 and 44.3",format='csv')
    print('ldc_kepler.csv: from the triceratops 1.1.0 package, triceratops/data/'); print('berger.txt: GKSPCPapTable2_Final.txt from the arXiv source of 2001.07737 (anc/), with the trailing \\\\ removed from each line')
