"""Per-dip sub-pixel centroids from Kepler target pixel files (KOI-2677 as control, KOI-5833 the case in question).

For each dip, two independent estimates of where the missing light sits relative to the target:
  1. Difference image (out-of-dip model minus in-dip mean): fit a 2D Gaussian (PRF proxy) to the difference image
     and to the out-of-dip mean image; offset = difference-image centre minus out-of-dip centre.
  2. Flux-weighted centroid shift during the dip, divided by the dip depth (the classic centroid-shift estimate of
     the source offset, scaled by the aperture's dilution).
Uncertainties: Monte Carlo over per-pixel noise estimated from out-of-dip residuals.
Offsets reported in arcsec on the sky (RA*cos(dec), Dec) using the TPF WCS. Writes data/kepler_dip_centroids.csv.
Question asked: do the three KOI-5833 dips put the missing light in a consistent direction ~1" off the target
(DR25: 1.0 +- 0.4"), or do they scatter as noise would?"""
import re, glob, numpy as np, pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from scipy.optimize import least_squares

rng = np.random.default_rng(48)

def gauss2d(p, yy, xx):
    a, x0, y0, s, b = p
    return a * np.exp(-((xx - x0) ** 2 + (yy - y0) ** 2) / (2 * s ** 2)) + b

def fit_centre(img, w=None, guess=None):
    ny, nx = img.shape; yy, xx = np.mgrid[:ny, :nx]
    m = np.isfinite(img)
    if w is None: w = np.ones_like(img)
    if guess is None:
        j = np.nanargmax(np.where(m, img, -np.inf)); guess = (img.flat[j], j % nx, j // nx)
    p0 = [guess[0], guess[1], guess[2], 1.0, 0.0]
    r = least_squares(lambda p: ((gauss2d(p, yy, xx) - img) * w)[m], p0,
                      bounds=([0, 0, 0, 0.4, -np.inf], [np.inf, nx - 1, ny - 1, 3.0, np.inf]))
    return r.x[1], r.x[2]

def pix_to_sky_offset(wcs, x1, y1, x0, y0):
    (ra1, de1), (ra0, de0) = wcs.pixel_to_world_values(x1, y1), wcs.pixel_to_world_values(x0, y0)
    return (ra1 - ra0) * np.cos(np.radians(de0)) * 3600, (de1 - de0) * 3600

def events(kn, kic, nmc=300):
    k = pd.read_csv('data/koi_cumulative.csv').set_index('kepoi_name').loc[kn]
    P, t0, dur = k.koi_period, k.koi_time0bk, k.koi_duration / 24
    rows = []
    for f in sorted(glob.glob(f'data/kepler_tpf/{kic:09d}/*lpd-targ.fits.gz')):
        h = fits.open(f); d = h[1].data; t = d['TIME']; q = np.isfinite(t) & (d['QUALITY'] == 0)
        for n in np.unique(np.round((t[q] - t0) / P)):
            tc = t0 + n * P
            if not (t[q].min() < tc - dur and t[q].max() > tc + dur and (np.abs(t[q] - tc) < 0.3 * dur).sum() > 5): continue
            tt, fl, ap = t[q], d['FLUX'][q], h[2].data
            w = np.abs(tt - tc) < 2.5 * dur; tin = np.abs(tt - tc) < 0.35 * dur; oot = w & (np.abs(tt - tc) > 0.75 * dur)
            good = np.all(np.isfinite(fl[w]), 0)
            X = np.vstack([np.ones(oot.sum()), tt[oot] - tc]).T
            F = np.where(good, fl, 0.0)
            coef = np.linalg.lstsq(X, F[oot].reshape(oot.sum(), -1), rcond=None)[0]
            pred_in = (np.vstack([np.ones(tin.sum()), tt[tin] - tc]).T @ coef).reshape(-1, *fl.shape[1:])
            resid = F[oot].reshape(oot.sum(), -1) - X @ coef
            diff = np.mean(pred_in - F[tin], 0); diff[~good] = np.nan
            err = (resid.std(0) / np.sqrt(tin.sum())).reshape(fl.shape[1:]); err[~good] = np.nan
            mean_oot = np.mean(F[oot], 0); mean_oot[~good] = np.nan
            wcs = WCS(h[2].header)
            # 1. difference-image vs out-of-dip Gaussian centres
            xo, yo = fit_centre(mean_oot)
            xd, yd = fit_centre(diff, w=1 / np.where(np.isfinite(err) & (err > 0), err, np.inf), guess=(np.nanmax(diff), xo, yo))
            mc = []
            for _ in range(nmc):
                dd = diff + rng.normal(0, np.nan_to_num(err))
                try: mc.append(fit_centre(dd, w=1 / np.where(np.isfinite(err) & (err > 0), err, np.inf), guess=(np.nanmax(diff), xo, yo)))
                except Exception: pass
            mc = np.array(mc)
            dra, dde = pix_to_sky_offset(wcs, xd, yd, xo, yo)
            sky = np.array([pix_to_sky_offset(wcs, a, b, xo, yo) for a, b in mc])
            # 2. flux-weighted centroid shift / depth, inside the optimal aperture
            A = (ap & 2) > 0; ny, nx = A.shape; yy, xx = np.mgrid[:ny, :nx]
            def fwc(img): s = np.nansum(img[A]); return np.nansum((img * xx)[A]) / s, np.nansum((img * yy)[A]) / s
            in_img = np.mean(F[tin], 0)
            cxo, cyo = fwc(pred_in.mean(0)); cxi, cyi = fwc(in_img)
            depth = 1 - np.nansum(in_img[A]) / np.nansum(pred_in.mean(0)[A])
            # source offset estimate: -(centroid shift)/depth (light lost at the source position pulls centroid away)
            sx, sy = -(cxi - cxo) / depth, -(cyi - cyo) / depth
            fra, fde = pix_to_sky_offset(wcs, cxo + sx, cyo + sy, cxo, cyo)
            # noise on the centroid shift: per-cadence oot centroid scatter / sqrt(n_in), scaled the same way
            cx_oot = np.array([fwc(F[i])[0] for i in np.where(oot)[0]]); cy_oot = np.array([fwc(F[i])[1] for i in np.where(oot)[0]])
            ex, ey = (cx_oot - np.polyval(np.polyfit(tt[oot] - tc, cx_oot, 1), tt[oot] - tc)).std() / np.sqrt(tin.sum()) / depth, \
                     (cy_oot - np.polyval(np.polyfit(tt[oot] - tc, cy_oot, 1), tt[oot] - tc)).std() / np.sqrt(tin.sum()) / depth
            efra, efde = [abs(v) for v in pix_to_sky_offset(wcs, cxo + ex, cyo + ey, cxo, cyo)]
            rows.append(dict(koi=kn, quarter=h[0].header['QUARTER'], epoch=int(n), depth_ppm=depth * 1e6,
                             diff_dRA=dra, diff_dDec=dde, diff_eRA=sky[:, 0].std(), diff_eDec=sky[:, 1].std(),
                             fwc_dRA=fra, fwc_dDec=fde, fwc_eRA=efra, fwc_eDec=efde))
    return rows

df = pd.DataFrame(events('K02677.01', 9958387) + events('K05833.01', 10850327))
df.to_csv('data/kepler_dip_centroids.csv', index=False)
pd.set_option('display.width', 200)
print(df.round(2).to_string(index=False))
for kn, g in df.groupby('koi'):
    for m in ('diff', 'fwc'):
        wra, wde = 1 / g[f'{m}_eRA'] ** 2, 1 / g[f'{m}_eDec'] ** 2
        mra, mde = (g[f'{m}_dRA'] * wra).sum() / wra.sum(), (g[f'{m}_dDec'] * wde).sum() / wde.sum()
        era, ede = wra.sum() ** -0.5, wde.sum() ** -0.5
        chi2 = (((g[f'{m}_dRA'] - mra) ** 2 * wra).sum() + ((g[f'{m}_dDec'] - mde) ** 2 * wde).sum())
        print(f'{kn} {m}: mean offset dRA={mra:+.2f}±{era:.2f}" dDec={mde:+.2f}±{ede:.2f}" |r|={np.hypot(mra, mde):.2f}" '
              f'({np.hypot(mra / era, mde / ede):.1f} sigma combined); scatter chi2={chi2:.1f} for {2 * (len(g) - 1)} dof')
