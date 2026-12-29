from sub import *
import glob
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
fs=sorted(glob.glob(S+'out_*.pkl')); rows=[]; fig,ax=plt.subplots(3,5,figsize=(25,15)); ax=ax.ravel()
for i,f in enumerate(fs):
    o=pickle.load(open(f,'rb')); h=o['h']; T,_,_=load(h['frame'],h['koi']); sky=T['sky']; r0,d0=sky[0][0],sky[1][0]; cd=np.cos(np.radians(d0))
    J=np.array([[(sky[0][1]-r0)*cd,(sky[0][2]-r0)*cd],[sky[1][1]-d0,sky[1][2]-d0]])*360  # arcsec/px (10 px step)
    sn=o['sn'].copy(); fx,fy=T['x']-T['X'],T['y']-T['Y']
    ax[i].imshow(sn,origin='lower',extent=[-5.5,5.5,-5.5,5.5],vmin=-8,vmax=8,cmap='RdBu'); ax[i].set_title(h['koi']+h['frame'][15:30])
    C=o['C']; p90=np.nanpercentile(C[:,2:],90,axis=0)
    for _ in range(4):
        if not np.nanmax(sn)>5: break
        y,x=np.unravel_index(np.nanargmax(sn),sn.shape); v=J@np.array([x-H-fx,y-H-fy]); s=np.hypot(*v)
        dm=-2.5*np.log10(max(o['F'][y,x],1e-9)/h['F0']); b=0 if s<1 else 1 if s<1.3 else 2 if s<1.8 else 3
        rows.append((h['koi'],h['frame'],s,np.degrees(np.arctan2(v[0],v[1]))%360,sn[y,x],dm,(C[:,2+b]>sn[y,x]).mean())); sn[max(0,y-4):y+5,max(0,x-4):x+5]=np.nan
    n=T['nb']; dd=np.hypot(n[:,0]-fx,n[:,1]-fy)*PX
    print(h['koi'],h['frame'],'F0 %.0f'%h['F0'],'host max',h['host'],'Gaia within 5.5"',[(round(a,2),round(m-T['g'],1)) for a,m in zip(dd,n[:,2]) if a<5.5],{k:v for k,v in o['lim'].items()})
D=pd.DataFrame(rows,columns=['koi','frame','sep','PA','SN','dF146','frac_controls_higher']); print(D.round(2).to_string()); D.to_csv('roman/data/detections.csv',index=False)
plt.tight_layout(); plt.savefig(S+'peaks.png',dpi=40)
