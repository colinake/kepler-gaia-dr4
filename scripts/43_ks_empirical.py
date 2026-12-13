"""Ks/Kepler occultation-depth amplification from empirical dwarf colours instead of blackbodies (responds to review item 6).

Table: Pecaut & Mamajek (2013, ApJS 208, 9), 'A Modern Mean Dwarf Stellar Color and Effective Temperature Sequence',
version 2018.08.02 (data/EEM_dwarf_UBVIJHK_colors_Teff_2018.08.02.txt, copied from github.com/keflavich/imf).
The companion's flux ratio scales with band as 10^(-0.4 dM). For a small companion share F2 the occultation depth is ~F2, so
depth_Ks / depth_Kp = 10^(0.4 [ (V-Ks)_2 - (V-Ks)_1 - ((V-Kp)_2 - (V-Kp)_1) ]).
The Kepler band (430-890 nm) has no column in the table; two bracketing proxies are used: Kp ~ Rc and Kp ~ (Rc + Ic)/2.
Companion row interpolated in mass (M2 from the joint model); primary row interpolated in Teff over the catalogue range."""
import numpy as np, pandas as pd
rows = []
for line in open('data/EEM_dwarf_UBVIJHK_colors_Teff_2018.08.02.txt'):
    p = line.split()
    if len(p) > 25 and p[0][-1] == 'V' and p[0][0] in 'FGKM' and not line.startswith('#'):
        try: rows.append(dict(spt=p[0], teff=float(p[1]), vks=float(p[12]), vrc=float(p[10]), vic=float(p[11]), msun=float(p[19])))
        except ValueError: pass
T = pd.DataFrame(rows).drop_duplicates('spt')
def interp(col, key, x):
    d = T.sort_values(key); return np.interp(x, d[key], d[col])
def amp(T1, M2, proxy):
    c1 = {k: interp(k, 'teff', T1) for k in ('vks', 'vrc', 'vic')}; c2 = {k: interp(k, 'msun', M2) for k in ('vks', 'vrc', 'vic')}
    vkp = (lambda c: c['vrc']) if proxy == 'Rc' else (lambda c: 0.5 * (c['vrc'] + c['vic']))
    return 10**(0.4 * ((c2['vks'] - c1['vks']) - (vkp(c2) - vkp(c1))))
out = []
for name, depth, M2s, T1s in [('KOI-2677', 1690, (0.361, 0.408, 0.456), (5185, 5700, 6140)), ('KOI-5833', 772, (0.211, 0.225, 0.238), (5815, 5975, 6261))]:
    a = [amp(t, m, p) for t in T1s for m in M2s for p in ('Rc', 'RcIc')]
    out.append(dict(system=name, kepler_depth_ppm=depth, T1_range=f'{T1s[0]}-{T1s[-1]}', M2_range=f'{M2s[0]}-{M2s[-1]}',
                    amp_min=round(min(a), 2), amp_mid=round(amp(T1s[1], M2s[1], 'Rc') ** 0.5 * amp(T1s[1], M2s[1], 'RcIc') ** 0.5, 2), amp_max=round(max(a), 2),
                    Ks_depth_ppm_min=round(depth * min(a)), Ks_depth_ppm_max=round(depth * max(a))))
R = pd.DataFrame(out); print(R.to_string(index=False)); R.to_csv('data/ks_depth_empirical.csv', index=False)

# Expected Kepler-band flux share of the companion (main-sequence M dwarf of mass M2) next to the primary (dwarf row at T1,
# V magnitude scaled by (R1 / R_row)^2), compared with the occultation depth fitted in joint model v3. Added after review.
T2 = pd.DataFrame([dict(teff=float(p[1]), Mv=float(p[4]), vrc=float(p[10]), vic=float(p[11]), msun=float(p[19]), R=float(p[-2]))
                   for p in (l.split() for l in open('data/EEM_dwarf_UBVIJHK_colors_Teff_2018.08.02.txt'))
                   if len(p) > 25 and p[0][-1] == 'V' and p[0][0] in 'FGKM' and all(x != '...' for x in (p[4], p[10], p[11], p[19], p[-2]))])
def row(key, x):
    d = T2.sort_values(key); return {c: np.interp(x, d[key], d[c]) for c in ('Mv', 'vrc', 'vic', 'R')}
sh = []
for name, depth, R1, M2s, T1s in [('KOI-2677', 1690, 1.75, (0.361, 0.408, 0.456), (5185, 5700, 6140)), ('KOI-5833', 772, 1.55, (0.211, 0.225, 0.238), (5815, 5975, 6261))]:
    v = []
    for T1 in T1s:
        for M2 in M2s:
            a, b = row('teff', T1), row('msun', M2); Mv1 = a['Mv'] - 5 * np.log10(R1 / a['R'])
            for kp in (lambda r: r['vrc'], lambda r: 0.5 * (r['vrc'] + r['vic'])):
                v.append(10**(-0.4 * ((b['Mv'] - kp(b)) - (Mv1 - kp(a)))) * 1e6)
    sh.append(dict(system=name, observed_ppm=depth, expected_ppm_min=round(min(v)), expected_ppm_max=round(max(v)),
                   ratio_expected_over_observed=f'{min(v) / depth:.1f}-{max(v) / depth:.1f}'))
S2 = pd.DataFrame(sh); print(S2.to_string(index=False)); S2.to_csv('data/kepler_flux_share_expected.csv', index=False)
