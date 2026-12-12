"""Predicted dip depth by band if the Kepler dip is an occultation of the red dwarf, scaled to the observed
Kepler depth. Blackbodies with top-hat bands; rough M-dwarf Teff(M) as in script 19. A transit would be ~grey
(same depth in every band, to within limb darkening)."""
import numpy as np, pandas as pd
h, c, kB = 6.626e-34, 2.998e8, 1.381e-23
Tm = lambda m: 3000 + 1500 * (m - 0.1) / 0.5
bands = {'V': (500, 600), 'Kepler': (430, 890), 'TESS': (600, 1000), 'J': (1100, 1400), 'H': (1500, 1800), 'Ks': (2000, 2300)}
def flux(T, lo, hi):
    l = np.linspace(lo, hi, 400) * 1e-9
    return np.trapezoid(1 / (l**5 * (np.exp(h * c / (l * kB * T)) - 1)), l)
# Primary Teff differs between catalogs: KOI-2677 5185 K (KOI DR25, KIC-based) vs 6140 K (TIC v8.2); KOI-5833 6261 vs 5974 K.
S = {('KOI-2677', 6150): dict(R1=1.85, M2=[0.21, 0.35, 0.50], depth=1600), ('KOI-2677', 5185): dict(R1=1.85, M2=[0.21, 0.35, 0.50], depth=1600),
     ('KOI-5833', 6090): dict(R1=1.68, M2=[0.09, 0.17, 0.26], depth=775), ('KOI-5833', 5974): dict(R1=1.68, M2=[0.09, 0.17, 0.26], depth=775)}
rows = []
for (name, T1), s in S.items():
    s['T1'] = T1
    for m2 in s['M2']:
        r = {}
        for b, (lo, hi) in bands.items():
            r[b] = flux(Tm(m2), lo, hi) * m2**2 / (flux(s['T1'], lo, hi) * s['R1']**2)
        for b in bands:   # scale to observed Kepler depth
            rows.append(dict(star=name, T1=T1, M2=m2, band=b, ratio_to_kepler=round(r[b] / r['Kepler'], 2),
                             depth_ppm_scaled=round(s['depth'] * r[b] / r['Kepler']), depth_ppm_blackbody=round(r[b] * 1e6)))
R = pd.DataFrame(rows); R.to_csv('data/band_depths.csv', index=False)
print(R.pivot_table(index=['star', 'T1', 'M2'], columns='band', values='depth_ppm_scaled')[list(bands)].to_string())
print(R.pivot_table(index=['star', 'T1', 'M2'], columns='band', values='ratio_to_kepler')[list(bands)].to_string())
