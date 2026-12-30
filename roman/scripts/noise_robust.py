"""KOI-5833: does D = lnL(OCC) - lnL(TR) depend on detrending, on one dip, or on limb darkening? Real data only."""
import sys; ARG0=list(sys.argv); src=open('roman/scripts/noise_test.py').read().split("AC={n:acf(n)")[0]; exec(src)
def real(order=2,hw=None,gap=.75,evs=None):
    hw=hw or half; T=[];Fz=[];Ez=[];V=[]
    for n in (EVS if evs is None else evs):
        tc=SY.T00+n*SY.P0; m=abs(LT-tc)<hw; t,f=LT[m],LF[m]; d=t-tc; o=abs(d)>gap*DUR; p=np.polyfit(d[o],f[o],order); f=f/np.polyval(p,d)
        T.append(t);Fz.append(f);Ez.append(np.full(len(t),np.std(f[o])));V.append(np.full(len(t),n))
    return [np.concatenate(z) for z in(T,Fz,Ez,V)]
def D(lab,ld=None,**k):
    if ld: SY.s['ld']=ld
    t,f,e,v=real(**k); r={q:refit(q,t,f,e,starts(q)) for q in('OCC','TR')}; x=r['TR'].x; SY.s['ld']=(.32,.29); return dict(case=lab,n=len(t),D=round(r['TR'].cost-r['OCC'].cost,2),chi_OCC=round(2*r['OCC'].cost,1),chi_TR=round(2*r['TR'].cost,1),TR_R2=round(x[8]*x[6],3),TR_b_cosi=round(x[4],4))
J=[('baseline',{})]+[(f'polynomial order {o}, +-{h:.2f} d',dict(order=o,hw=h)) for o in(1,2,3) for h in(half,1.8)]+[('out-of-dip from 0.65 T14',dict(gap=.65)),('out-of-dip from 1.0 T14',dict(gap=1.0,hw=1.8))]+[(f'without event {n}',dict(evs=[k for k in EVS if k!=n])) for n in EVS]+[(f'limb darkening {l}',dict(ld=l)) for l in((.22,.29),(.42,.25),(.6,.1),(.1,.1))]
if __name__=='__main__':
    with Pool(3) as p: o=pd.DataFrame(p.starmap(D,[(a,b.pop('ld',None)) if not b else (a,b.pop('ld',None)) for a,b in J if not (set(b)-{'ld'})])+[D(a,**b) for a,b in J if b and 'ld' not in b])
    o.to_csv('roman/data/koi5833_noise_robustness.csv',index=False); print(o.to_string())
