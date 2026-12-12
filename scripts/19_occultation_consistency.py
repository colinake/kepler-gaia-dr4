"""Occultation picture: the dip is the red dwarf passing BEHIND the primary. Check
 (1) depth = red dwarf's share of Kepler-band light (blackbody estimate, integrated over 430-890 nm),
 (2) impact parameter b_occ that reproduces the observed duration,
 (3) whether the transit at the other conjunction (red dwarf in front) then misses the star: b_tr = b_occ * r_tr / r_occ > 1 + k.
Rough: blackbodies, M-dwarf R ~ M, Teff from a simple M-dwarf relation."""
import numpy as np, pandas as pd
h, c, kB = 6.626e-34, 2.998e8, 1.381e-23; G, Msun, Rsun, day = 6.674e-11, 1.989e30, 6.957e8, 86400
lam = np.linspace(430e-9, 890e-9, 300)
B = lambda T: 1 / (lam**5 * (np.exp(h * c / (lam * kB * T)) - 1))
Tm = lambda m: 3000 + 1500 * (m - 0.1) / 0.5               # rough: 0.1 Msun ~3000 K, 0.6 Msun ~4500 K
S = {'KOI-2677': dict(R1=1.85, T1=6150, M1=1.16, M2=[0.21, 0.35, 0.50], depth=1600, T14=10.2,
                      orb={'RV': (237.7, 0.26, 307.9), 'astrometric (w+180)': (237.3, 0.55, 145.2 + 180)}),
     'KOI-5833': dict(R1=1.68, T1=6090, M1=1.07, M2=[0.09, 0.17, 0.26], depth=775, T14=12.3,
                      orb={'RV': (440.8, 0.51, 221.7), 'astrometric (w+180)': (441.2, 0.38, 22.8 + 180)}),
     'KOI-5850': dict(R1=0.955, T1=5680, M1=0.93, M2=[0.42, 0.6, 0.9], depth=1350, T14=1.8, orb={'astrometric (w+180)': (304.8, 0.46, 136 + 180)})}
rows = []
for name, s in S.items():
    for m2 in s['M2']:
        R2 = m2; k = R2 / s['R1']
        fr = (np.trapezoid(B(Tm(m2)), lam) * R2**2) / (np.trapezoid(B(s['T1']), lam) * s['R1']**2) * 1e6
        for lab, (P, e, w) in s['orb'].items():
            w = np.radians(w); a = (G * (s['M1'] + m2) * Msun * (P * day)**2 / (4 * np.pi**2))**(1 / 3)
            f_occ, f_tr = 1.5 * np.pi - w, 0.5 * np.pi - w
            r = lambda f: a * (1 - e**2) / (1 + e * np.cos(f))
            vt = lambda f: 2 * np.pi * a / (P * day * np.sqrt(1 - e**2)) * (1 + e * np.cos(f))
            # duration -> chord -> b_occ (total occultation geometry, first-to-last contact)
            chord = s['T14'] * 3600 * vt(f_occ) / (s['R1'] * Rsun)
            b_occ2 = (1 + k)**2 - (chord / 2)**2
            b_occ = np.sqrt(b_occ2) if b_occ2 > 0 else np.nan
            b_tr = b_occ * r(f_tr) / r(f_occ)
            rows.append(dict(star=name, M2=m2, k=round(k, 3), occ_depth_ppm_pred=round(fr), depth_obs=s['depth'], orbit=lab,
                             b_occ=round(b_occ, 2), total_occ=bool(b_occ < 1 - k) if np.isfinite(b_occ) else None,
                             b_transit=round(b_tr, 2), transit_misses=bool(b_tr > 1 + k) if np.isfinite(b_tr) else None))
R = pd.DataFrame(rows); pd.set_option('display.width', 250); print(R.to_string(index=False)); R.to_csv('data/occultation_consistency.csv', index=False)
