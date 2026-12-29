from sub import *
import glob,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
D=pd.read_csv('roman/data/pilot_detections.csv'); D=D[(D.tier=='repeat')&~D.gaia_dr4&~D.known].sort_values('dF146').drop_duplicates('kepid').head(8)
fig,ax=plt.subplots(2,4,figsize=(15,8.6))
for a,r in zip(ax.ravel(),D.rename(columns={"name":"planet"}).itertuples()):
    o=pickle.load(open(sorted(glob.glob(S+f'pr/{r.kepid}_*.pkl'))[0],'rb')); a.imshow(np.arcsinh(o['res']/2),origin='lower',extent=[-5.5,5.5]*2,vmin=-3,vmax=3,cmap='RdBu_r')
    a.set(xlim=(-4.2,4.2),ylim=(-4.2,4.2),title=f'{r.planet}: {r.sep:.2f}", {r.dF146:.1f} mag fainter',xlabel='arcsec (detector frame)')
plt.tight_layout(); plt.savefig('roman/fig_pilot.png',dpi=90)
