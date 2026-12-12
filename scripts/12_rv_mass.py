"""Companion mass from the Gaia DR4 spectroscopic orbit (rvs_two_body_orbit): mass function -> m2 (sin i from the same solution).
Monte Carlo over K, e, P errors (Gaussian, K truncated at 0)."""
import numpy as np, pandas as pd
from scipy.optimize import brentq
G, Msun, day = 6.674e-11, 1.989e30, 86400
d = pd.read_csv('data/other_obs/gaia_dr4_rvs_two_body_orbit.csv', dtype={'SOURCE_ID': str})
M1 = {'2128520920714120192': ('KOI-2677', 1.161, 237.787), '2131133948754549376': ('KOI-5833', 1.072, 440.17)}
rng = np.random.default_rng(1); rows = []
for r in d.itertuples():
    name, m1, Pk = M1[r.SOURCE_ID]
    K = rng.normal(r.semi_amplitude_primary, r.semi_amplitude_primary_error, 20000); K = K[K > 0][:10000]
    e = np.clip(rng.normal(r.eccentricity, r.eccentricity_error, K.size), 0, .95); P = rng.normal(r.period, r.period_error, K.size)
    si = np.sin(np.radians(r.inclination))
    f = P * day * (K * 1e3)**3 * (1 - e**2)**1.5 / (2 * np.pi * G) / Msun
    m2 = np.array([brentq(lambda m: (m * si)**3 / (m1 + m)**2 - fi, 1e-6, 50) for fi in f])
    q = np.percentile(m2, [2.5, 16, 50, 84])
    # a planet: K for 1 Jupiter mass at this period
    Kj = (2 * np.pi * G / (r.period * day))**(1 / 3) * 1.898e27 / ((m1 * Msun)**(2 / 3)) / np.sqrt(1 - r.eccentricity**2) / 1e3
    rows.append(dict(koi=name, P_rv=f'{r.period:.1f}±{r.period_error:.1f}', P_kepler=Pk, K_kms=f'{r.semi_amplitude_primary:.2f}±{r.semi_amplitude_primary_error:.2f}',
                     K_signif=round(r.semi_amplitude_primary / r.semi_amplitude_primary_error, 1), e=f'{r.eccentricity:.2f}±{r.eccentricity_error:.2f}',
                     m2_median=round(q[2], 2), m2_68=f'{q[1]:.2f}-{q[3]:.2f}', m2_95_lower=round(q[0], 3), K_if_1_jupiter_kms=round(Kj, 4)))
R = pd.DataFrame(rows); R.to_csv('data/rv_mass.csv', index=False); print(R.to_string(index=False))
