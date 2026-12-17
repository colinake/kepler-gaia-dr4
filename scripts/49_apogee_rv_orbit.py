"""KOI-2677: Keplerian orbit from the 21 public APOGEE DR17 visit velocities alone (no Kepler or Gaia input).

Data: SDSS DR17 apogeeVisit, star 2M19390184+4649520 (data/apogee_dr17_koi2677_visits.csv; jd, vhelio_kms, vrelerr_kms).
Model: same RV convention as scripts/39 (rv_model: K(cos(w+f) + e cos w), w = argument of periastron of the primary).
A jitter term is set so that chi2 = dof, then emcee samples P, Tp, sqrt(e)cos w, sqrt(e)sin w, K, gamma.
Conjunctions: companion in front of the primary at w + f = 90 deg, companion behind (occultation) at w + f = 270 deg
(same convention as scripts/44). Both are compared with the Kepler DR25 dip times inside the APOGEE time span.
Output: data/apogee_koi2677_orbit.csv (summary) and printed predictions for the 2012/2013 archival spectra."""
import numpy as np, pandas as pd, emcee
from scipy.optimize import least_squares, brentq
d = pd.read_csv('data/apogee_dr17_koi2677_visits.csv'); t = d.jd.values; y = d.vhelio_kms.values; s0 = d.vrelerr_kms.values

def E_(M, e):
    E = M.copy()
    for _ in range(60): E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    return E

def model(p, t):
    P, Tp, sc, ss, K, g = p; e = sc**2 + ss**2; w = np.arctan2(ss, sc)
    E = E_(2 * np.pi * (t - Tp) / P, e); f = 2 * np.arctan2(np.sqrt(1 + e) * np.sin(E / 2), np.sqrt(1 - e) * np.cos(E / 2))
    return K * (np.cos(w + f) + e * np.cos(w)) + g

best = None
for P0 in [237.0, 237.8]:
    for Tp0 in np.linspace(t[0], t[0] + 237, 24):
        for w0 in np.radians([0, 90, 180, 270, 330]):
            r = least_squares(lambda p: (model(p, t) - y) / s0, [P0, Tp0, .67 * np.cos(w0), .67 * np.sin(w0), 10, 7])
            if best is None or r.cost < best.cost: best = r
dof = len(t) - 6; p = best.x
jit = next(j for j in np.linspace(0, 0.3, 301) if 2 * least_squares(lambda q: (model(q, t) - y) / np.sqrt(s0**2 + j**2), p).cost <= dof)
s = np.sqrt(s0**2 + jit**2); p = least_squares(lambda q: (model(q, t) - y) / s, p).x

def lnp(q):
    if q[2]**2 + q[3]**2 >= 0.95 or q[4] <= 0: return -np.inf
    return -0.5 * np.sum(((model(q, t) - y) / s)**2)
np.random.seed(42); sm = emcee.EnsembleSampler(32, 6, lnp); sm.run_mcmc(p + 1e-5 * np.random.randn(32, 6), 6000, progress=False)
ch = sm.get_chain(discard=2000, thin=10, flat=True)
P, Tp, e, K, g = ch[:, 0], ch[:, 1], ch[:, 2]**2 + ch[:, 3]**2, ch[:, 4], ch[:, 5]; w = np.degrees(np.arctan2(ch[:, 3], ch[:, 2])) % 360
q = lambda a: np.percentile(a, [16, 50, 84])
rows = [dict(quantity=n, p16=a[0], p50=a[1], p84=a[2]) for n, a in [('P_d', q(P)), ('e', q(e)), ('omega_star_deg', q(w)), ('K_kms', q(K)), ('gamma_kms', q(g))]]
rows.append(dict(quantity='jitter_kms', p50=jit))

T0, Pk = 196.97103 + 2454833.0, 237.787237     # Kepler DR25 ephemeris (BKJD -> BJD)
def tconj(target):
    f = np.radians(target - w); Ecc = 2 * np.arctan(np.sqrt((1 - e) / (1 + e)) * np.tan(f / 2)); return Tp + (Ecc - e * np.sin(Ecc)) / (2 * np.pi) * P
for lab, tg in [('companion_behind', 270), ('companion_in_front', 90)]:
    tc = tconj(tg)
    for n in [9, 10, 11]:                       # Kepler cycles inside the APOGEE span
        tk = T0 + n * Pk; dt = tc + np.round((tk - tc) / P) * P - tk; a = q(dt)
        rows.append(dict(quantity=f'{lab}_minus_dip_cycle{n}_d', p16=a[0], p50=a[1], p84=a[2]))
G, Ms = 6.674e-11, 1.989e30
fm = (P * 86400) * (K * 1e3)**3 * (1 - e**2)**1.5 / (2 * np.pi * G) / Ms
for M1 in [1.0, 1.11, 1.16, 1.3]:
    a = q(np.array([brentq(lambda m: m**3 / (M1 + m)**2 - x, 1e-3, 5) for x in fm[::20]]))
    rows.append(dict(quantity=f'M2sini_Msun_M1={M1}', p16=a[0], p50=a[1], p84=a[2]))
for lab, tt in [('v_HIRES_2012-10-07', 2456207.865), ('v_McDonald_2013-07-25', 2456498.852), ('v_HIRES_2013-08-20', 2456524.929)]:
    a = q(np.array([model(c, np.array([tt]))[0] for c in ch[::20]])); rows.append(dict(quantity=lab, p16=a[0], p50=a[1], p84=a[2]))
R = pd.DataFrame(rows); print(R.round(3).to_string(index=False)); R.to_csv('data/apogee_koi2677_orbit.csv', index=False)
