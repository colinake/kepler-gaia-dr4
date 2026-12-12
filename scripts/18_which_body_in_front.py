"""Which body is in front during the Kepler dips? Uses the Gaia DR4 spectroscopic (RV) orbit of the primary.
At a conjunction the primary's RV passes through gamma + K e cos(omega). Its acceleration always points toward the
centre of mass: if the primary is IN FRONT (companion hidden behind it = occultation of the companion), the primary
accelerates away from us -> RV increasing; if the companion is in front (companion transits the primary), RV decreasing.
With omega = primary's argument of periastron: omega+f = 270 deg -> RV increasing (primary in front);
omega+f = 90 deg -> RV decreasing (companion in front).
We predict both conjunction times from the RV orbit and compare with the observed Kepler dip times.
t_periastron relative to JD 2457936.875 (same assumption as before)."""
import numpy as np, pandas as pd
REF = 2457936.875; BKJD = 2454833.0; rng = np.random.default_rng(4); N = 20000
rv = pd.read_csv('data/other_obs/gaia_dr4_rvs_two_body_orbit.csv', dtype={'SOURCE_ID': str}).set_index('SOURCE_ID')
ev = pd.read_csv('data/event_fits.csv')
S = {'KOI-2677': ('2128520920714120192', 9958387), 'KOI-5833': ('2131133948754549376', 10850327)}
def t_of_f(f, P, Tp, e):
    E = 2 * np.arctan2(np.sqrt(1 - e) * np.sin(f / 2), np.sqrt(1 + e) * np.cos(f / 2)); M = E - e * np.sin(E)
    return Tp + P * np.mod(M, 2 * np.pi) / (2 * np.pi)
for name, (sid, kic) in S.items():
    r = rv.loc[sid]; g = lambda c: rng.normal(r[c], r[c + '_error'], N)
    P, Tp, e, w = g('period'), REF + g('t_periastron'), np.clip(g('eccentricity'), 0, .95), np.radians(g('arg_periastron'))
    e_ = ev[ev.kic == kic]; tdip = e_.tc.values + BKJD
    # Kepler ephemeris at the epoch closest to Gaia (transfer the RV-orbit conjunction to the Kepler epoch range)
    res = {}
    for lab, ang in [('primary in front (occultation of companion), RV rising', 1.5 * np.pi), ('companion in front (transit), RV falling', 0.5 * np.pi)]:
        tc = t_of_f(np.mod(ang - w, 2 * np.pi), P, Tp, e)
        # phase offset of the predicted conjunction relative to the Kepler dip ephemeris (days, wrapped to +-P/2)
        Pk = np.polyfit(e_.epoch, tdip, 1)[0]; t0 = tdip[-1]
        d = np.mod(tc - t0 + Pk / 2, Pk) - Pk / 2
        res[lab] = d
        print(f'{name}: {lab:58s} predicted minus observed dip = {np.median(d):+6.1f} d  (68%: {np.percentile(d,16):+.1f} to {np.percentile(d,84):+.1f}), '
              f'|offset| < 10 d in {np.mean(np.abs(d) < 10):.0%} of draws')
    a, b = list(res.values()); ra = np.abs(a); rb = np.abs(b)
    print(f'   fraction of draws where the "primary in front" conjunction is the closer one to the dips: {np.mean(ra < rb):.2f}\n')
