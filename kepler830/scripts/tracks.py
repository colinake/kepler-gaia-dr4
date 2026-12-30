"""SSE single-star tracks (Hurley et al. 2000) through COSMIC. Usage: tracks.py <work dir>; writes sse.pkl"""
import sys,json,cosmic,os,numpy as np,pandas as pd,warnings; warnings.filterwarnings('ignore')
from cosmic.sample.initialbinarytable import InitialBinaryTable; from cosmic.evolve import Evolve
J=json.load(open(os.path.dirname(cosmic.__file__)+'/data/cosmic-settings.json')); BD={}
def lit(s):
    try: return json.loads(s) if isinstance(s,str) else s
    except Exception: return s
for c in J:
    if c['category']!='bse': continue
    for s in c['settings']:
        d=next((o['name'] for o in s.get('options',[]) if o.get('default')),s.get('default')); BD[s['name']]=lit(d)
BD['fprimc_array']=[2/21]*16; BD['qcrit_array']=[0.0]*16; BD['natal_kick_array']=[[-100.0]*5]*2
SD=dict(stellar_engine='sse')
Ms=np.arange(.56,1.62,.03); F=np.array([-.6,-.4,-.2,0,.2,.35]); g=[(m,f) for m in Ms for f in F]; n=len(g)
T=InitialBinaryTable.InitialBinaries(m1=np.array([a for a,_ in g]),m2=np.full(n,.1),porb=np.full(n,1e9),ecc=np.zeros(n),tphysf=np.full(n,13500.),kstar1=np.ones(n),kstar2=np.zeros(n),metallicity=np.array([.0142*10**f for _,f in g]))
bpp,bcm,ic,kick=Evolve.evolve(initialbinarytable=T,BSEDict=BD,SSEDict=SD,dtp=100.,nproc=4)
b=bcm[['tphys','kstar_1','mass_1','lum_1','rad_1','teff_1','bin_num']]; b=b.merge(pd.DataFrame(dict(bin_num=range(n),m0=[a for a,_ in g],feh=[f for _,f in g])),on='bin_num'); b=b[b.kstar_1<=3]; b.to_pickle(sys.argv[1]+'/sse.pkl')
s=b[(abs(b.m0-1.01)<.001)&(b.feh==0)]; print(s.iloc[np.argmin(abs(s.tphys-4570))].to_dict()); print(len(b),b.tphys.nunique())
