"""Compare RVs measured from the ExoFOP spectra (scripts/14) with what the Gaia DR4 orbits predict at those dates.
 - 'RV orbit': gaiadr4.rvs_two_body_orbit (KOI-2677, KOI-5833).
 - 'astrometric orbit': nss_two_body_orbit, with K derived from the photocentre semi-major axis a0 / parallax (assumes
   the companion is dark so the photocentre follows the primary) and omega as published (also tried omega+180).
 Gaia t_periastron is taken relative to JD 2457936.875 (DR4 reference epoch J2017.5; same assumption as scripts/06).
 Monte Carlo over published 1-sigma errors, parameters treated as independent."""
import numpy as np, pandas as pd
REF = 2457936.875; rng = np.random.default_rng(2); N = 20000
ab = pd.read_csv('data/spectra_rv_abs.csv'); rel = pd.read_csv('data/spectra_rv_rel.csv')
rv = pd.read_csv('data/other_obs/gaia_dr4_rvs_two_body_orbit.csv', dtype={'SOURCE_ID': str}).set_index('SOURCE_ID')
ao = pd.read_csv('data/three_orbits.csv', dtype={'source_id': str}).set_index('source_id')
SID = {'KOI-2677': '2128520920714120192', 'KOI-5833': '2131133948754549376', 'KOI-5850': '2086549886125285504'}
PLX = {'KOI-2677': 0.909, 'KOI-5833': 1.310, 'KOI-5850': 1.047}

def kep(M, e):
    E = M.copy()
    for _ in range(50): E -= (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    return E

def rv_curve(t, P, Tp, e, w, K):
    M = 2 * np.pi * (t - Tp) / P; E = kep(np.mod(M, 2 * np.pi), e)
    nu = 2 * np.arctan2(np.sqrt(1 + e) * np.sin(E / 2), np.sqrt(1 - e) * np.cos(E / 2))
    return K * (np.cos(w + nu) + e * np.cos(w))

def draw(src, star, flip=False):
    s = SID[star]
    if src == 'RV orbit':
        r = rv.loc[s]; g = lambda c: rng.normal(r[c], r[c + '_error'], N)
        return g('period'), REF + g('t_periastron'), np.clip(g('eccentricity'), 0, .95), np.radians(g('arg_periastron')), np.abs(g('semi_amplitude_primary'))
    r = ao.loc[s]; g = lambda c: rng.normal(r[c], r[c + '_error'], N)
    P = g('period'); e = np.clip(g('eccentricity'), 0, .95); inc = np.radians(g('inclination'))
    a1 = np.abs(g('semi_major_axis')) / r.parallax * 1.496e8                      # km (photocentre ~ primary)
    K = 2 * np.pi * a1 * np.abs(np.sin(inc)) / (P * 86400) / np.sqrt(1 - e**2)
    return P, REF + g('t_periastron'), e, np.radians(g('arg_periastron') + (180 if flip else 0)), K

rows = []
for star in ['KOI-2677', 'KOI-5833', 'KOI-5850']:
    a = ab[ab.star == star].sort_values('bjd')
    for src, flip in [('RV orbit', False), ('astrometric orbit', False), ('astrometric orbit', True)]:
        if src == 'RV orbit' and SID[star] not in rv.index: continue
        P, Tp, e, w, K = draw(src, star, flip)
        pred = np.array([rv_curve(t, P, Tp, e, w, K) for t in a.bjd])            # orbital part only (no systemic)
        row = dict(star=star, model=src + (' (omega+180)' if flip else ''), K_kms=f'{np.median(K):.1f}')
        for (t, ins), pr in zip(zip(a.bjd, a.instrument), pred):
            row[f'{ins} {t - 2400000:.0f}'] = f'{np.median(pr):+.1f} [{np.percentile(pr, 16):+.1f},{np.percentile(pr, 84):+.1f}]'
        if len(a) == 2:
            d = pred[0] - pred[1]                                                  # earlier minus later (same as rel table: other minus Keck)
            obs_d = rel[rel.star == star].dRV_kms.iloc[0]
            if a.bjd.iloc[0] != rel[rel.star == star].bjd_other.iloc[0]: d = -d
            z = (obs_d - np.median(d)) / np.sqrt(np.std(d)**2 + 1.0**2)          # 1 km/s measurement/systematic allowance
            row.update(pred_dRV=f'{np.median(d):+.1f} +- {np.std(d):.1f}', obs_dRV=f'{obs_d:+.1f}', tension_sigma=round(z, 2),
                       frac_MC_within_2kms=round(np.mean(np.abs(d - obs_d) < 2), 3))
        else:
            gam = -42.12; obs_d = a.rv_abs_kms.iloc[0] - gam
            row.update(obs_minus_gaia_mean=f'{obs_d:+.1f} (Gaia mean RV -42.1 +- 2.8)')
        rows.append(row)
R = pd.DataFrame(rows); pd.set_option('display.width', 300); pd.set_option('display.max_colwidth', 60)
print(R.T.to_string()); R.to_csv('data/rv_vs_gaia.csv', index=False)

# chance check for KOI-2677: how often does a random pair of dates 26 d apart show a |dRV| this large under the RV orbit?
P, Tp, e, w, K = draw('RV orbit', 'KOI-2677')
t1 = rng.uniform(0, 1, N) * P; dd = rv_curve(t1, P, Tp, e, w, K) - rv_curve(t1 + 26.08, P, Tp, e, w, K)
print('KOI-2677: fraction of random 26-day pairs with |dRV| >= 7 km/s under the Gaia RV orbit:', round(np.mean(np.abs(dd) >= 7), 3))
