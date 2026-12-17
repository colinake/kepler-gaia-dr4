"""Joint model v4 (independent Opus implementation of v4_brief.md). Builds on System3 (repo scripts/42).
Changes vs v3:
  KOI-2677: chi_arch (McDonald-HIRES dRV) dropped; new chi_ground = APOGEE DR17 21 visits, err = sqrt(vrelerr^2+0.08^2),
            gamma profiled analytically (weighted mean residual). Visit times converted JD(UTC) -> BJD_TDB (astropy, geocentre).
  KOI-5833: chi_arch (absolute RV vs Gaia gamma) replaced by chi_ground = v(2456710.142) - v(2456864.745) = +3.5 +- 1.3 km/s.
Everything else (priors, bounds, lc, ast, rvsK, other) as System3. Must be exec'd with cwd = repo."""
import sys, numpy as np, pandas as pd
_A = list(sys.argv); sys.argv = ['x']
exec(open('scripts/42_joint_model_v3.py').read().split("\nif __name__ == '__main__':")[0])
sys.argv = _A
from astropy.time import Time
from astropy.coordinates import SkyCoord, EarthLocation
import astropy.units as _au

def _apogee():
    d = pd.read_csv('data/apogee_dr17_koi2677_visits.csv')
    c = SkyCoord('19:39:01.85 +46:49:51.8', unit=(_au.hourangle, _au.deg))
    t = Time(d.jd.values, format='jd', scale='utc', location=EarthLocation.from_geodetic(-105.8203 * _au.deg, 32.7803 * _au.deg, 2788 * _au.m))  # APO 2.5 m
    bjd = (t.tdb + t.light_travel_time(c, kind='barycentric')).jd     
    return bjd, d.jd.values, d.vhelio_kms.values, np.sqrt(d.vrelerr_kms.values**2 + 0.08**2)
APO_BJD, APO_JD, APO_V, APO_S = _apogee()
REL5833 = dict(t1=2456710.142, t2=2456864.745, obs=3.5, sig=1.3)
USE4 = ('chi_lc', 'chi_ast', 'chi_rvsK', 'chi_ground', 'chi_other')

class System4(System3):
    def terms(self, th, hyp):
        out = System3.terms(self, th, hyp)
        out['chi_arch_v3'] = out.pop('chi_arch')   # kept only for diagnostics, never in USE4
        th11, plx = self.unpack(th)
        P, Td, e, w, i, M1, M2, R1, R2, F2, uM, a = self.geometry(th11)
        fc = (1.5 * np.pi if hyp == 'OCC' else 0.5 * np.pi) - w
        Tp = Td - M_of_f(fc, e) / (2 * np.pi) * P          # identical to System.flux
        K = out['K']
        if self.name == 'KOI-2677':
            r = APO_V - rv_model(APO_BJD, P, Tp, e, w, K); wt = 1 / APO_S**2
            g = np.sum(r * wt) / np.sum(wt)
            out['chi_ground'] = np.sum(((r - g) / APO_S)**2); out['gamma_apo'] = g
        else:
            v = rv_model(np.array([REL5833['t1'], REL5833['t2']]), P, Tp, e, w, K)
            out['dv_rel'] = v[0] - v[1]
            out['chi_ground'] = ((v[0] - v[1] - REL5833['obs']) / REL5833['sig'])**2
        out['Tp'] = Tp
        return out

    def loglike(self, th, hyp, parts=False, use=USE4, blob=False):
        return System3.loglike(self, th, hyp, parts=parts, use=use, blob=blob)
