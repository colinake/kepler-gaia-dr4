"""Order-of-magnitude physics for the three systems, using the Gaia DR4 orbit and Kepler stellar radius.
 - a from Kepler's 3rd law (M1 from Gaia nss_masses, M2 = Gaia lower bound or a 0.6 Msun white dwarf)
 - separation at the eclipsing conjunction: r = a(1-e^2)/(1+e cos f)
 - full central-transit duration vs observed T14 (short observed => grazing)
 - self-lensing peak for a white-dwarf companion: 2 (R_E/R*)^2, vs occultation (R_WD/R*)^2"""
import numpy as np, pandas as pd
G, c, Msun, Rsun, AU, day = 6.674e-11, 2.998e8, 1.989e30, 6.957e8, 1.496e11, 86400
koi = pd.read_csv('data/koi_cumulative.csv'); orb = pd.read_csv('data/three_orbits.csv', dtype={'source_id': str})
ev = pd.read_csv('data/event_fits.csv')
S = {9958387: ('2128520920714120192', 1.161, 0.345), 10850327: ('2131133948754549376', 1.072, 0.198), 10991389: ('2086549886125285504', 0.926, 0.416)}
rows = []
for kic, (sid, m1, m2lo) in S.items():
    k = koi[koi.kepid == kic].iloc[0]; o = orb[orb.source_id == sid].iloc[0]
    P = k.koi_period * day; Rs = k.koi_srad * Rsun; e, w = o.eccentricity, np.radians(o.arg_periastron)
    T14_obs = ev[ev.kic == kic].T14_h.median() if (ev.kic == kic).any() else k.koi_duration
    for label, m2 in (('M dwarf at Gaia lower bound', m2lo), ('0.6 Msun white dwarf', 0.6)):
        a = (G * (m1 + m2) * Msun * P**2 / (4 * np.pi**2))**(1 / 3)
        out = {}
        for nm, f in (('conj A', np.pi / 2 - w), ('conj B', 3 * np.pi / 2 - w)):
            r = a * (1 - e**2) / (1 + e * np.cos(f))
            v = 2 * np.pi * a / P * np.sqrt((1 + 2 * e * np.cos(f) + e**2)) / np.sqrt(1 - e**2)   # orbital speed
            Rc = 0.013 * Rsun if 'white' in label else (0.1 + 0.8 * m2) * Rsun * 0.95               # rough MS radius
            T_central = 2 * (Rs + Rc) / v / 3600
            RE = np.sqrt(4 * G * m2 * Msun * r) / c
            out[nm] = (r / AU, T_central, 2 * (RE / Rs)**2 * 1e6, (0.013 * Rsun / Rs)**2 * 1e6)
        rows.append(dict(koi=k.kepoi_name, model=label, a_AU=round(a / AU, 2), R_star=k.koi_srad, T14_obs_h=round(T14_obs, 1),
                         sep_AU_A_B=f"{out['conj A'][0]:.2f} / {out['conj B'][0]:.2f}",
                         T_central_h_A_B=f"{out['conj A'][1]:.1f} / {out['conj B'][1]:.1f}",
                         WD_selflens_ppm_A_B=f"{out['conj A'][2]:.0f} / {out['conj B'][2]:.0f}" if 'white' in label else '',
                         WD_occultation_ppm=round(out['conj A'][3]) if 'white' in label else ''))
R = pd.DataFrame(rows); R.to_csv('data/physics_checks.csv', index=False); print(R.to_string(index=False))
