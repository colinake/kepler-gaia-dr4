"""Relative RVs from two Keck/HIRES spectra not on ExoFOP (Keck Observatory Archive, MAKEE lev1 extractions, no iodine):
  KOI-2677  HI.20121007.31063 (900 s, PI Muirhead)   vs ExoFOP HIRES 2013-08-20
  KOI-5833  HI.20140221.55018 (900 s, PI Marcy)      vs ExoFOP HIRES 2019-05-20
The KOA lev1 files cover only the blue (3600-4860 A) and red (6545-7990 A) chips. Wavelengths are vacuum (converted to air
here); KOA applies a heliocentric shift to the wavelengths, which the telluric (O2) alignment removes (script 14 method).
dRV = stellar CCF shift (same star, same instrument) - telluric shift + barycentric difference, measured in 100-A chunks
(blue 4200-4900, red 6590-6860 and 7400-7590). Reported: median of chunks within 5 km/s of the median, and the chunk SEM.
KOI-2677 is the calibration case: its APOGEE orbit (script 49) predicts the same difference independently.
Predictions for each hypothesis come from the joint model v3 chains (OCC / TR).
Usage: KOA_DIR=/path/to/spectra python scripts/50_hires_koa_rv.py   (KOA_DIR holds KOI-2677_HI.20121007.31063/ etc.)
Output: data/hires_koa_rv_rel.csv"""
import os, glob, numpy as np, pandas as pd
src = open('scripts/14_spectra_rv.py').read().split('\nobs = []')[0]; exec(src)
from astropy.io import fits
KOA = os.environ.get('KOA_DIR', 'data/koa_spectra')

def vac2air(w):
    s2 = (1e4 / w)**2; return w / (1 + 0.0000834254 + 0.02406147 / (130 - s2) + 0.00015998 / (38.9 - s2))

def koa(d):
    out = []
    for f in sorted(glob.glob(f'{KOA}/{d}/lev1/binaryfits/ccd[13]/flux/*')):
        x = fits.open(f)[1].data
        if np.nanmedian(x['Sig_to_Noise']) < 5: continue
        out.append((vac2air(np.array(x['wave'], float)), np.array(x['Flux'], float)))
    return out

tm = lambda mjd0, exp: Time(mjd0 + exp / 2 / 86400, format='mjd')
SETS = {'KOI-2677': (hires('2677S-hi56524.93167')[0], tm(56524.427434, 346.27), koa('KOI-2677_HI.20121007.31063'), tm(56207.359542, 900.16)),
        'KOI-5833': (hires('5833S-hi58623.92130')[0], tm(58623.419617, 143.48), koa('KOI-5833_HI.20140221.55018'), tm(56709.636800, 900.13))}
CHUNKS = [(a, a + 100) for a in range(4200, 4850, 100)] + [(6590, 6700), (6700, 6860), (7400, 7500), (7500, 7590)]

# predictions from joint model v3 chains
import sys; _a = sys.argv; sys.argv = ['x']
exec(open('scripts/42_joint_model_v3.py').read().split("\nif __name__ == '__main__':")[0]); sys.argv = _a
def predict(name, hyp, t_new, t_old, n=1500):
    s = System3(name); zs = [np.load(f) for f in sorted(glob.glob(f'data/joint_v3_{name}_{hyp}_s*.npz'))]
    ch = np.concatenate([z['chain'][1500:].reshape(-1, 12) for z in zs]); ch = ch[np.random.default_rng(1).choice(len(ch), n, replace=False)]
    dv = []
    for th in ch:
        th11, plx = s.unpack(th); P, Td, e, w, i, *_ = s.geometry(th11); m, Tp = s.flux(th11, hyp, s.t[:1]); K = System2.terms(s, th, hyp)['K']
        v = rv_model(np.array([t_new, t_old]), P, Tp, e, w, K); dv.append(v[0] - v[1])
    return np.percentile(dv, [16, 50, 84])

rows = []
for star, (o_old, t_old, o_new, t_new) in SETS.items():
    o_old, o_new = normalize(o_old), normalize(o_new); coord = SkyCoord(STARS[star][1], unit=(u.hourangle, u.deg))
    vt, _ = ccf_shift(o_new, o_old, TELL); bn, bo = bary(coord, t_new, 'keck'), bary(coord, t_old, 'keck')
    v = []
    for chunk in CHUNKS:
        try: v.append(ccf_shift(o_new, o_old, [chunk])[0] - vt + bn - bo)
        except Exception: v.append(np.nan)
    v = np.array(v); ok = np.isfinite(v) & (np.abs(v - np.nanmedian(v)) < 5)
    row = dict(star=star, bjd_new=t_new.jd, bjd_old=t_old.jd, dRV_kms=np.median(v[ok]), chunk_sem_kms=v[ok].std(ddof=1) / np.sqrt(ok.sum()),
               n_chunks=int(ok.sum()), v_tell_kms=vt, bc_new=bn, bc_old=bo, chunks=np.round(v, 2).tolist())
    for hyp in ['OCC', 'TR']:
        a = predict(star, hyp, t_new.jd, t_old.jd); row[f'pred_{hyp}'] = f'{a[1]:.2f} [{a[0]:.2f}, {a[2]:.2f}]'
    rows.append(row)
R = pd.DataFrame(rows); pd.set_option('display.width', 250); print(R.drop(columns='chunks').round(3).to_string(index=False))
for r in rows: print(r['star'], r['chunks'])
R.to_csv('data/hires_koa_rv_rel.csv', index=False)
