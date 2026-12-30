"""Parallax of the primary star itself. In every Gaia window the pair model gives the primary's along-scan position; those go into an ordinary five-parameter astrometric fit.
Position zero points per CCD strip, row and telescope come from the single stars, which also test the method against their catalogue parallaxes.
Needs lsf.pkl from gaiafit.py. Usage: gaiaplx.py <dir> <catalogue csv with source_id, parallax, parallax_error>"""
from gaiafit import *; from gaiamotion import year
CAT=pd.read_csv(sys.argv[2]).set_index('source_id'); T,L=pickle.load(open(D+'lsf.pkl','rb')); PAIR=(139.,37.4,.479)      # bias-corrected image fit: E, N (mas), flux ratio
def pos(S,L,p):
    S=[z for z in S if np.isfinite(z['th']) and np.isfinite(z['pf']) and np.isfinite(L[z['k']]).all()]; F=Fast(S,L); X,c,_,_=F.chi2(*p,True); g=lambda k:np.array([z[k] for z in S])
    return dict(w=g('al')+c*g('sz'),t=np.array([year(z['tr']) for z in S])-2017.5,th=g('th'),pf=g('pf'),k=g('k'),tr=np.array([int(z['tr']) for z in S]),X=X)
def ast(q,off,v=None):
    s,c=np.sin(q['th']),np.cos(q['th']); A=np.stack([s,c,s*q['t'],c*q['t'],q['pf']],1); y=q['w']-off[q['k']]; ok=np.isfinite(y); A,y=A[ok],y[ok]; v=np.ones(len(y))
    for _ in range(15): p=np.linalg.lstsq(A*v[:,None]**.5,y*v**.5,rcond=None)[0]; r=y-A@p; sg=1.48*np.median(abs(r)); v=np.minimum(1,2.5*sg/np.maximum(abs(r),1e-9))
    o=np.full(len(ok),np.nan); o[ok]=r; return p,o,sg
def boot(q,off,n=150):
    rng=np.random.default_rng(4); u=np.unique(q['tr']); ix={a:np.where(q['tr']==a)[0] for a in u}; return np.std([ast({k:v[i] for k,v in q.items()},off)[0] for i in (np.concatenate([ix[a] for a in rng.choice(u,len(u))]) for _ in range(n))],0)
R={f.split('/')[-1][:-4]:read(f) for f in sorted(glob.glob(D+'lsf/*.csv'))}; R={a:b for a,b in R.items() if len(b)>100}; n=list(R); half=[n[::2],n[1::2]]
for h in(0,1):                                     # LSF set h was built from half h; zero points from the same half, tests on the other half
    Q={s:pos(R[s],L[h],(0,0,0)) for s in n}; off=np.zeros(112)
    for _ in range(12):
        rr=[];kk=[]
        for s in half[h]: rr.append(ast(Q[s],off)[1]); kk.append(Q[s]['k'])
        rr,kk=np.concatenate(rr),np.concatenate(kk)
        off=off+np.array([np.nanmedian(rr[kk==k]) if (kk==k).sum()>5 else np.nan for k in range(112)])
    O=[]
    for s in half[1-h]: p,_,sg=ast(Q[s],off); e=boot(Q[s],off,60); c=CAT.loc[int(s)]; O.append((p[4],e[4],c.parallax,sg))
    O=np.array(O); d=O[:,0]-O[:,2]; print('set',h,'test stars',len(O),'parallax minus catalogue: mean %.3f sd %.3f mas, typical bootstrap error %.3f, residual %.2f mas'%(d.mean(),d.std(ddof=1),np.median(O[:,1]),np.median(O[:,3])))
    for nm,pr in(('pair model',PAIR),('single model',(0,0,0)),('pair, separation +2 mas',(140.9,37.9,.479)),('pair, contrast 0.75',(139.,37.4,.501))):
        q=pos(T,L[h],pr); p,r,sg=ast(q,off); e=boot(q,off); print('  target, %-24s parallax %.3f +/- %.3f, pm (%.2f, %.2f) +/- (%.2f, %.2f), residual %.2f mas'%(nm,p[4],e[4],p[2],p[3],e[2],e[3],sg))
