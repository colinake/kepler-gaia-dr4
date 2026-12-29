from sub import *
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
fig,ax=plt.subplots(2,3,figsize=(15,9.6)); e=[-5.5,5.5]*2
for i,(koi,t,ttl,need) in enumerate([('K05833.01','r0108702030001001011_0001_wfi05_f146','KOI-5833',7.77),('K05284.01','r0108702033001001015_0001_wfi15_f146','KOI-5284',6.46)]):
    T,_,_=load(t,koi); o=pickle.load(open(S+f'out_{koi}_{t}.pkl','rb')); c,_=clean(T)
    ax[i,0].imshow(np.log10(np.clip(c,.3,None)),origin='lower',extent=e,cmap='magma'); ax[i,0].set_title(f'{ttl}: Roman F146, 28 s (log)')
    m=ax[i,1].imshow(o['sn'],origin='lower',extent=e,vmin=-10,vmax=10,cmap='RdBu_r'); ax[i,1].set_title('After PSF subtraction: matched-filter S/N'); plt.colorbar(m,ax=ax[i,1],shrink=.75)
    for a in ax[i,:2]: a.set_xlabel('arcsec (detector frame)')
    if i==0:
        for r in(1.3,1.8): ax[i,1].add_patch(plt.Circle((0,0),r,fill=False,ls='--',color='k',lw=1))
    L=o['lim']; a=ax[i,2]; a.plot(list(L),list(L.values()),'o-',color='#20639b',label='90% of injected stars recovered (S/N > 5)'); a.axhline(need,color='#b3392f',ls='--',label='faintest neighbour that could make the dip')
    if i==0: a.axvspan(1.3,1.8,color='#ddd',label='Kepler centroid offset')
    a.set(xlabel='separation (arcsec)',ylabel='contrast (F146 mag)',ylim=(11,3),xlim=(.4,3.8)); a.legend(fontsize=8,loc='upper right'); a.set_title('Detection limit (curve is capped by the grid)')
plt.tight_layout(); plt.savefig('roman/fig_roman.png',dpi=110)
