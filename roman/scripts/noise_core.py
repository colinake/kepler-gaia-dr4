"""Shared setup for the KOI-5833 occultation/transit noise test: joint model v4 plus dip-free Kepler windows. Run from the repo root."""
import sys,types; sys.modules.setdefault('emcee',types.ModuleType('emcee'))   # only the likelihood is used, no MCMC
exec(open('scripts/v4/fable/v4_model.py').read())
from scipy.optimize import least_squares
SY=System4('KOI-5833'); USE=VAR['lc_ast']; TH={q:np.asarray(np.load(f'data/joint_v4/fable/best_KOI-5833_{q}_lc_ast.npy',allow_pickle=True),float).ravel()[:12] for q in('OCC','TR')}
EV=np.round((SY.t-SY.T00)/SY.P0).astype(int); EVS=np.unique(EV); DUR=koi.loc['K05833.01'].koi_duration/24
LT,LF=load(10850327); LT=LT+2454833
