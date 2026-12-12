"""Kepler-509 (KOI-276, KIC 11133306): do the archival TRES and Keck spectra show the 2.44-day, K = 2.9 km/s orbit in Gaia DR4 (SB1)?
Relative RVs between the four TRES epochs (stellar CCF vs the first TRES epoch, telluric O2 zero point, barycentric correction),
plus the Keck epoch, compared with the Gaia orbit prediction propagated back from 2017.5."""
import numpy as np, pandas as pd, glob
from astropy.io import fits
from astropy.time import Time
from astropy.coordinates import SkyCoord
import astropy.units as u
exec(open('scripts/14_spectra_rv.py').read().split('obs = []')[0])
koi = pd.read_csv('data/koi_cumulative.csv'); r = koi[koi.kepid == 11133306].iloc[0]
coord = SkyCoord(r.ra * u.deg, r.dec * u.deg)
obs = []
for f in sorted(glob.glob('data/exofop/416283848/files/**/276Sc-ab*.fits', recursive=True)):
    o, h = multispec(f); obs.append(('TRES', normalize(o), Time(float(h['MJD']) + h['EXPTIME'] / 2 / 86400, format='mjd'), 'flwo', h['DATE-OBS'][:10]))
o, h = hires('276S-hi55664.12667'); obs.append(('Keck/HIRES', normalize(o), Time(float(h['MJD']) + h['EXPTIME'] / 2 / 86400, format='mjd'), 'keck', '2011-04-12'))
REF = obs[0][1]; rows = []
for ins, o, t, site, date in obs:
    v_tell, _ = ccf_shift(o, REF, TELL)
    v_star, _ = ccf_shift(o, REF, STAR, exclude=NAD)
    v_a, _ = ccf_shift(o, REF, [STAR[0]], exclude=NAD); v_b, _ = ccf_shift(o, REF, [STAR[1]], exclude=NAD)
    bc = bary(coord, t, site)
    rows.append(dict(instrument=ins, date=date, bjd=t.jd, v_star=v_star, v_tell=v_tell, bc=bc, split_a=v_a - v_tell, split_b=v_b - v_tell))
R = pd.DataFrame(rows)
R['rv_rel'] = (R.v_star - R.v_tell) + (R.bc - R.bc[0])
R['abs_mask'] = [mask_rv(o) for _, o, _, _, _ in obs]
R['rv_abs'] = R.abs_mask - R.v_tell + R.bc
# Gaia DR4 SB1 orbit
P, Pe, e, w, tp, K, gam = 2.438472, 0.000152, 0.539865, 326.746315, -0.48872, 2.938381, -19.301417
def rv(t, P=P, e=e, w=w, tp=tp, K=K):
    M = 2 * np.pi * (t - (tp + 2457936.875)) / P; E = M.copy()
    for _ in range(50): E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    f = 2 * np.arctan2(np.sqrt(1 + e) * np.sin(E / 2), np.sqrt(1 - e) * np.cos(E / 2))
    return K * (np.cos(np.radians(w) + f) + e * np.cos(np.radians(w)))
R['cycles_from_gaia_epoch'] = (R.bjd - 2457936.875) / P
R['phase_uncert_from_P'] = Pe * abs(R.cycles_from_gaia_epoch) / P
rng = np.random.default_rng(2); draws = np.array([rv(R.bjd.values, P=rng.normal(P, Pe)) for _ in range(4000)])
R['gaia_pred_mean'] = draws.mean(0); R['gaia_pred_sd'] = draws.std(0)
pd.set_option('display.width', 250); print(R.drop(columns=['v_star']).round(3).to_string(index=False))
obs_spread = R[R.instrument == 'TRES'].rv_rel.std(); pred_spread = draws[:, :4].std(1)
print(f'TRES RV scatter: {obs_spread:.3f} km/s; Gaia orbit predicts scatter among these 4 dates: median {np.median(pred_spread):.2f}, 2.5th pct {np.percentile(pred_spread, 2.5):.2f} km/s')
print('predicted 2013-05-21 -> 05-22 change: %.2f +- %.2f; observed %.3f' % ((draws[:, 3] - draws[:, 2]).mean(), (draws[:, 3] - draws[:, 2]).std(), R.rv_rel[3] - R.rv_rel[2]))
R.to_csv('data/kepler509_rv.csv', index=False)
