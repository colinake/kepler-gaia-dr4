"""Radial velocities from the ExoFOP spectra (Keck/HIRES, McDonald 2.7m, TRES) of the three KOI hosts.

Method
 1. Each spectrum is put on a common telluric (Earth-atmosphere O2) frame: the O2 bands at 6276-6310, 6867-6910 and
    7594-7700 A are cross-correlated against the same bands in a reference spectrum (KOI-2677 Keck/HIRES).
    Telluric lines do not move with the star, so this removes instrument wavelength-zero-point differences.
 2. The stellar spectrum (5000-6250 A, Na D excluded) of each epoch is cross-correlated against the Keck spectrum of
    the same star -> relative RV between epochs (same star, so no template mismatch).
 3. Absolute RV: cross-correlation with a binary mask of strong, well-known optical lines (air wavelengths).
    This zero point inherits the reference spectrum's wavelength scale: treat absolute values as +-1 km/s (rough).
 4. Barycentric corrections from astropy for each observatory and mid-exposure time.
"""
import glob, re, numpy as np, pandas as pd
from astropy.io import fits
from astropy.time import Time
from astropy.coordinates import SkyCoord, EarthLocation
import astropy.units as u
from numpy.polynomial import chebyshev as C, legendre as L

C_KMS = 299792.458
SITES = {'keck': EarthLocation.from_geodetic(-155.4747 * u.deg, 19.8263 * u.deg, 4145 * u.m),
         'mcdonald': EarthLocation.from_geodetic(-104.0225 * u.deg, 30.6714 * u.deg, 2075 * u.m),
         'flwo': EarthLocation.from_geodetic(-110.8775 * u.deg, 31.6809 * u.deg, 2345 * u.m)}
STARS = {'KOI-2677': ('271253611', '19:39:01.85 +46:49:51.8'), 'KOI-5833': ('399827109', '19:06:21.90 +48:13:12.9'),
         'KOI-5850': ('28449691', '19:53:10.04 +48:27:56.3')}

def F(pat):
    g = glob.glob(f'data/exofop/*/files/**/{pat}', recursive=True); assert len(g) == 1, (pat, g); return g[0]

def multispec(fn):
    """IRAF multispec (dtype 2: chebyshev ftype 1 / legendre ftype 2) -> list of (wave, flux)."""
    h = fits.open(fn)[0]; d = h.data; hd = h.header
    wat = ''.join(str(hd[k]).ljust(68) for k in sorted([k for k in hd if k.startswith('WAT2_')], key=lambda k: int(k[5:])))
    specs = re.findall(r'spec\d+\s*=\s*"([^"]*)"', wat)
    out = []
    for i, s in enumerate(specs):
        p = [float(x) for x in s.split()]
        z = p[6]; rest = p[9:]; w0 = rest[1]; ftype = int(rest[2]); order = int(rest[3]); pmin, pmax = rest[4], rest[5]; c = rest[6:6 + order]
        pix = np.arange(1, d.shape[-1] + 1); x = (2 * pix - (pmax + pmin)) / (pmax - pmin)
        w = (w0 + (C.chebval(x, c) if ftype == 1 else L.legval(x, c))) / (1 + z)
        flux = d[i] if d.ndim == 2 else d[0, i]
        out.append((w, flux.astype(float)))
    return out, hd

def hires(prefix):
    out = []
    for ch in 'bri':
        h = fits.open(F(f'{prefix}{ch}.fits'))
        for w, f in zip(h[2].data, h[0].data): out.append((w.astype(float), f.astype(float)))
    return out, h[0].header

def normalize(orders):
    res = []
    for w, f in orders:
        good = np.isfinite(f) & (f > 0)
        if good.sum() < 200: continue
        w, f = w[good], f[good]
        n = len(f); k = max(51, n // 20) | 1
        top = pd.Series(f).rolling(k, center=True, min_periods=5).quantile(0.95).bfill().ffill().values
        cont = np.polyval(np.polyfit(w - w.mean(), top, 3), w - w.mean())
        trim = slice(int(.05 * n), int(.95 * n))
        res.append((w[trim], (f / cont)[trim]))
    return res

def resample(orders, lo, hi, dv=0.5, exclude=()):
    """Merge orders onto a log-lambda grid [lo,hi] with step dv km/s; returns grid, flux-1 (nan where no data)."""
    grid = lo * np.exp(np.arange(0, np.log(hi / lo), dv / C_KMS))
    acc, n = np.zeros_like(grid), np.zeros_like(grid)
    for w, f in orders:
        m = (grid > w.min()) & (grid < w.max())
        if m.sum() < 50: continue
        acc[m] += np.interp(grid[m], w, f); n[m] += 1
    flux = np.where(n > 0, acc / np.maximum(n, 1), np.nan) - 1
    for a, b in exclude: flux[(grid > a) & (grid < b)] = np.nan
    return grid, flux

def ccf_shift(orders_s, orders_r, regions, exclude=(), vmax=120, dv=0.25):
    """Velocity shift of s relative to r (km/s) over the given wavelength regions; parabola-refined CCF peak."""
    num = np.zeros(int(2 * vmax / dv) + 1); lags = np.arange(-vmax, vmax + dv / 2, dv)
    for lo, hi in regions:
        g, fs = resample(orders_s, lo, hi, dv, exclude); _, fr = resample(orders_r, lo, hi, dv, exclude)
        ok_r = np.isfinite(fr)
        for j, L_ in enumerate(np.round(lags / dv).astype(int)):
            a = np.roll(fr, L_); ok = np.isfinite(fs) & np.roll(ok_r, L_)
            if L_ > 0: ok[:L_] = False
            elif L_ < 0: ok[L_:] = False
            if ok.sum() > 100: num[j] += np.sum(fs[ok] * a[ok]) / np.sqrt(np.sum(fs[ok]**2) * np.sum(a[ok]**2)) * ok.sum()
    j = np.argmax(num); y0, y1, y2 = num[j - 1], num[j], num[j + 1]
    off = 0.5 * (y0 - y2) / (y0 - 2 * y1 + y2)
    # shift of s relative to r: s(lambda) = r(lambda / (1+v/c)) -> correlation peak at lag where r rolled by +v matches s
    return (lags[j] + off * dv), num

TELL = [(6277, 6310), (6867, 6912), (7594, 7700)]
STAR = [(5000, 5860), (5905, 6250)]
NAD = [(5885, 5900)]
# strong, well-isolated lines (air, Angstrom) for an absolute mask
MASK = [5167.322, 5172.684, 5183.604, 5889.951, 5895.924, 6122.217, 6162.173, 6439.075, 6102.723, 5270.270, 5328.039,
        5371.490, 5397.128, 5405.775, 5429.697, 5434.524, 5446.917, 5455.609, 6141.713, 6496.897, 6494.980, 6230.722]

def mask_rv(orders, vmax=150, dv=0.25):
    vs = np.arange(-vmax, vmax + dv / 2, dv); depth = np.zeros_like(vs)
    for v in range(len(vs)):
        s = 0.0
        for l0 in MASK:
            lc = l0 * (1 + vs[v] / C_KMS)
            for w, f in orders:
                if w.min() + 1 < lc < w.max() - 1:
                    m = np.abs(w - lc) < lc * 4 / C_KMS          # +-4 km/s window
                    if m.sum(): s += 1 - np.mean(f[m]); break
        depth[v] = s
    j = np.argmax(depth); y0, y1, y2 = depth[j - 1], depth[j], depth[j + 1]
    return vs[j] + 0.5 * (y0 - y2) / (y0 - 2 * y1 + y2) * dv

def bary(coord, t, site):
    return coord.radial_velocity_correction(kind='barycentric', obstime=t, location=SITES[site]).to(u.km / u.s).value

obs = []
o, h = hires('2677S-hi56524.93167'); obs.append(('KOI-2677', 'Keck/HIRES', o, Time(56524.427434 + 346.27 / 2 / 86400, format='mjd'), 'keck'))
o, h = multispec(F('2677Sr-MJ56498.84444a.fits')); obs.append(('KOI-2677', 'McDonald 2.7m', o, Time(2456498.84444942 + 1315.178 / 2 / 86400, format='jd'), 'mcdonald'))
o, h = hires('5833S-hi58623.92130'); obs.append(('KOI-5833', 'Keck/HIRES', o, Time(58623.419617 + 143.48 / 2 / 86400, format='mjd'), 'keck'))
o, h = multispec(F('5833Si-ab20140726.fits')); obs.append(('KOI-5833', 'TRES', o, Time(56864.234549 + 900 / 86400, format='mjd'), 'flwo'))
o, h = hires('5850S-hi56895.05112'); obs.append(('KOI-5850', 'Keck/HIRES', o, Time(56894.546557 + 414.3 / 2 / 86400, format='mjd'), 'keck'))
obs = [(s, ins, normalize(o), t, site) for s, ins, o, t, site in obs]
REF = obs[0][2]
rows = []
for s, ins, o, t, site in obs:
    coord = SkyCoord(STARS[s][1], unit=(u.hourangle, u.deg))
    v_tell, _ = ccf_shift(o, REF, TELL)
    v_abs_raw = mask_rv(o)
    bc = bary(coord, t, site)
    rows.append(dict(star=s, instrument=ins, bjd=t.jd, v_tell_kms=v_tell, v_mask_topo_kms=v_abs_raw, bc_kms=bc,
                     rv_abs_kms=v_abs_raw - v_tell + bc + v_abs_raw * bc / C_KMS))
R = pd.DataFrame(rows)
# relative RV between the two epochs of the same star, by direct cross-correlation of stellar lines
rel = []
for s in ['KOI-2677', 'KOI-5833']:
    i_k = [i for i, x in enumerate(obs) if x[0] == s and x[1] == 'Keck/HIRES'][0]; i_o = [i for i, x in enumerate(obs) if x[0] == s and x[1] != 'Keck/HIRES'][0]
    v_star, _ = ccf_shift(obs[i_o][2], obs[i_k][2], STAR, exclude=NAD)
    dv = (v_star - (R.v_tell_kms[i_o] - R.v_tell_kms[i_k])) + (R.bc_kms[i_o] - R.bc_kms[i_k])
    # split-region check: same measurement on two halves of the stellar region
    halves = [ccf_shift(obs[i_o][2], obs[i_k][2], [r], exclude=NAD)[0] for r in [(5000, 5600), (5600, 6250)]]
    rel.append(dict(star=s, pair=f'{obs[i_o][1]} minus Keck', dRV_kms=dv, halves_raw=[round(x, 2) for x in halves], v_star_raw=v_star,
                    v_tell_diff=R.v_tell_kms[i_o] - R.v_tell_kms[i_k], bc_diff=R.bc_kms[i_o] - R.bc_kms[i_k], bjd_other=obs[i_o][3].jd, bjd_keck=obs[i_k][3].jd))
pd.set_option('display.width', 250)
print(R.round(3).to_string(index=False)); print(pd.DataFrame(rel).round(3).to_string(index=False))
R.to_csv('data/spectra_rv_abs.csv', index=False); pd.DataFrame(rel).to_csv('data/spectra_rv_rel.csv', index=False)
