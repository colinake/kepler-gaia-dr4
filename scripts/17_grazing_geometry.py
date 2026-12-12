"""Does a grazing red-dwarf eclipse reproduce the observed depth AND duration?
For each star: companion radius R2 ~ M2 (M-dwarf mass-radius, Rsun ~ Msun for 0.1-0.6 Msun); quadratic limb darkening.
Find impact parameter b that gives the observed depth (companion light ignored, <1%); chord length -> first-to-last contact
distance; divide by the sky-plane (tangential) relative speed at each of the two conjunctions of the Gaia orbit.
Monte Carlo over e, omega, P from (a) the astrometric orbit and (b) the RV orbit where available."""
import numpy as np, pandas as pd
G, Msun, Rsun, day = 6.674e-11, 1.989e30, 6.957e8, 86400
u1, u2 = 0.40, 0.25
yy, xx = np.mgrid[-1:1:600j, -1:1:600j]; rr = np.hypot(xx, yy); disk = rr <= 1
I = np.where(disk, 1 - u1 * (1 - np.sqrt(np.clip(1 - rr**2, 0, 1))) - u2 * (1 - np.sqrt(np.clip(1 - rr**2, 0, 1)))**2, 0); I /= I.sum()
def depth(b, k):   # fraction of stellar flux blocked by a disk of radius k (stellar radii) at separation b
    return I[(xx - b)**2 + yy**2 <= k**2].sum()
def b_for_depth(d, k):
    bs = np.linspace(1 + k, max(0, 1 - k) - 0.3, 400); ds = np.array([depth(b, k) for b in bs])
    i = np.argmax(ds >= d); return bs[i] if ds[i] >= d else np.nan
S = {'KOI-2677': dict(R1=1.85, R1alt=1.69, M1=1.16, M2=0.35, depth=1600e-6, T14=10.2, sid='2128520920714120192'),
     'KOI-5833': dict(R1=1.68, R1alt=1.68, M1=1.07, M2=0.20, depth=775e-6, T14=12.3, sid='2131133948754549376'),
     'KOI-5850': dict(R1=0.955, R1alt=0.955, M1=0.93, M2=0.42, depth=1350e-6, T14=1.8, sid='2086549886125285504')}
ao = pd.read_csv('data/three_orbits.csv', dtype={'source_id': str}).set_index('source_id')
rv = pd.read_csv('data/other_obs/gaia_dr4_rvs_two_body_orbit.csv', dtype={'SOURCE_ID': str}).set_index('SOURCE_ID')
rng = np.random.default_rng(3); rows = []
for name, s in S.items():
    for R1 in sorted({s['R1'], s['R1alt']}):
        k = s['M2'] / R1; b = b_for_depth(s['depth'], k)
        chord = 2 * np.sqrt(max((1 + k)**2 - b**2, 0)) * R1 * Rsun           # first-to-last contact path length (m)
        for src, tab in [('astrometric', ao), ('RV', rv)]:
            key = s['sid']
            if key not in tab.index: continue
            r = tab.loc[key]; n = 4000
            P = rng.normal(r.period, r.period_error, n) * day; e = np.clip(rng.normal(r.eccentricity, r.eccentricity_error, n), 0, .9)
            w = np.radians(rng.normal(r.arg_periastron, r.arg_periastron_error, n))
            a = (G * (s['M1'] + s['M2']) * Msun * P**2 / (4 * np.pi**2))**(1 / 3)
            out = []
            for f in (np.pi / 2 - w, 3 * np.pi / 2 - w):
                vt = 2 * np.pi * a / (P * np.sqrt(1 - e**2)) * (1 + e * np.cos(f))  # tangential relative speed at conjunction
                out.append(chord / vt / 3600)
            rows.append(dict(star=name, R1=R1, k=round(k, 3), b=round(b, 3), grazing=bool(b > 1 - k), orbit=src,
                             T14_pred_conjA=f'{np.median(out[0]):.1f} [{np.percentile(out[0],16):.1f}-{np.percentile(out[0],84):.1f}]',
                             T14_pred_conjB=f'{np.median(out[1]):.1f} [{np.percentile(out[1],16):.1f}-{np.percentile(out[1],84):.1f}]', T14_obs=s['T14']))
R = pd.DataFrame(rows); pd.set_option('display.width', 250); print(R.to_string(index=False)); R.to_csv('data/grazing_geometry.csv', index=False)
