"""Data-driven social cards from Kepler's own pixels (1600x900, dark palette):
  x/tweet5b.png : KOI-2677 Kepler pixel stamp, the difference image (where the light went missing), and the
                      depth measured in raw pixels at each of the six dips
  x/tweet2b.png   : every individual Kepler dip of KOI-2677 (6) and KOI-5833 (3), raw aperture photometry
Target pixel files: python scripts/fetch_raw_data.py does not fetch these; this script downloads them (about 70 MB)."""
import os, re, glob, requests, numpy as np, pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

BG, INK, MUT, GRID = '#191919', '#efefef', '#a3a3a3', '#333333'
STAR, RD, BLUE = '#d28e05', '#eb6263', '#338ced'
plt.rcParams.update({'font.family': 'Inter', 'text.color': INK, 'axes.labelcolor': MUT, 'xtick.color': MUT, 'ytick.color': MUT,
                     'axes.edgecolor': GRID, 'figure.facecolor': BG, 'axes.facecolor': BG, 'font.size': 15})
S3 = 'https://stpubdata.s3.amazonaws.com/'

def fetch(kic):
    d = f'data/kepler_tpf/{kic:09d}'; os.makedirs(d, exist_ok=True)
    k9 = f'{kic:09d}'
    keys = re.findall(r'<Key>([^<]*lpd-targ\.fits\.gz)</Key>', requests.get(S3, params={
        'list-type': 2, 'prefix': f'kepler/public/target_pixel_files/{k9[:4]}/{k9}/'}, timeout=120).text)
    for k in keys:
        p = f'{d}/{os.path.basename(k)}'
        if not os.path.exists(p): open(p, 'wb').write(requests.get(S3 + k, timeout=300).content)
    return sorted(glob.glob(f'{d}/*lpd-targ.fits.gz'))

def events(kn, kic):
    k = pd.read_csv('data/koi_cumulative.csv').set_index('kepoi_name').loc[kn]
    P, t0, dur = k.koi_period, k.koi_time0bk, k.koi_duration / 24
    out = []
    for f in fetch(kic):
        h = fits.open(f); d = h[1].data; t = d['TIME']; q = np.isfinite(t) & (d['QUALITY'] == 0)
        for n in np.unique(np.round((t[q] - t0) / P)):
            tc = t0 + n * P
            if not (t[q].min() < tc - dur and t[q].max() > tc + dur and (np.abs(t[q] - tc) < 0.3 * dur).sum() > 5): continue
            tt, fl, ap = t[q], d['FLUX'][q], h[2].data
            w = np.abs(tt - tc) < 2.5 * dur; tin = np.abs(tt - tc) < 0.35 * dur; oot = w & (np.abs(tt - tc) > 0.75 * dur)
            lc = np.nansum(fl[:, (ap & 2) > 0], 1)
            c = np.polyfit(tt[oot] - tc, lc[oot], 1); base = np.polyval(c, tt - tc)
            # pixel-level baseline: per-pixel linear fit to out-of-dip cadences, so slow drifts cancel
            X = np.vstack([np.ones(oot.sum()), tt[oot] - tc]).T
            coef = np.linalg.lstsq(X, fl[oot].reshape(oot.sum(), -1), rcond=None)[0]
            pred_in = (np.vstack([np.ones(tin.sum()), tt[tin] - tc]).T @ coef).reshape(-1, *fl.shape[1:])
            resid_oot = fl[oot].reshape(oot.sum(), -1) - X @ coef
            diff = np.nanmean(pred_in - fl[tin], 0)                       # light missing during the dip, per pixel
            err = np.nanstd(resid_oot, 0).reshape(fl.shape[1:]) / np.sqrt(tin.sum())
            out.append(dict(file=f, quarter=h[0].header['QUARTER'], epoch=int(n), tc=tc, t=(tt[w] - tc) * 24,
                            f=(lc / base)[w] - 1, depth=1 - np.mean((lc / base)[tin]), depth_err=np.std((lc / base)[oot]) / np.sqrt(tin.sum()),
                            mean_img=np.nanmean(fl[oot], 0), diff=diff, err=err, ap=ap, wcs=WCS(h[2].header),
                            ra=h[0].header['RA_OBJ'], dec=h[0].header['DEC_OBJ'], dur=dur * 24))
    return out

E2677 = events('K02677.01', 9958387); E5833 = events('K05833.01', 10850327)
pd.DataFrame([{k: e[k] for k in ('quarter', 'epoch', 'tc', 'depth', 'depth_err')} for e in E2677 + E5833]).assign(
    koi=['KOI-2677'] * len(E2677) + ['KOI-5833'] * len(E5833)).to_csv('data/kepler_pixel_dips.csv', index=False)

# ---------- card 1: pixels ----------
os.makedirs('x', exist_ok=True)
fig = plt.figure(figsize=(16, 9), dpi=100)
fig.text(0.056, 0.90, "KEPLER'S OWN PIXELS  ·  KOI-2677", color=STAR, fontsize=17, fontweight='bold')
fig.text(0.056, 0.80, 'The missing light comes from the target star, every time', fontsize=38, fontweight='bold', fontfamily='Inter Display')
e = max(E2677, key=lambda e: e['diff'][(e['ap'] & 2) > 0].sum() / np.sqrt((e['err'][(e['ap'] & 2) > 0]**2).sum()))
xs, ys = e['wcs'].world_to_pixel_values(e['ra'], e['dec'])
warm = LinearSegmentedColormap.from_list('w', [BG, '#5a3a00', STAR, '#ffe0a0'])
red = LinearSegmentedColormap.from_list('r', [BG, '#6b2522', RD, '#ffc2bd'])
for i, (img, cm, title, sub) in enumerate([(e['mean_img'], warm, 'What Kepler saw', f'pixel stamp, quarter {e["quarter"]}; each square is 4″'),
                                             (np.clip(e['diff'] / e['err'], 0, None), red, 'Where light went missing', 'during the dip, in units of the noise')]):
    ax = fig.add_axes([0.056 + i * 0.25, 0.14, 0.22, 0.52])
    ax.imshow(img, origin='lower', cmap=cm, interpolation='nearest')
    ny, nx = img.shape
    for (yy, xx) in zip(*np.where((e['ap'] & 2) > 0)):
        ax.add_patch(plt.Rectangle((xx - .5, yy - .5), 1, 1, fill=False, ec='#ffffff', lw=1, alpha=.35))
    ax.plot(xs, ys, marker='+', ms=26, mew=2.5, color=BLUE)
    ax.set_xticks([]); ax.set_yticks([]); [s.set_visible(False) for s in ax.spines.values()]
    ax.set_title(title, fontsize=22, fontweight='bold', color=INK, loc='left', pad=34)
    ax.text(0, 1.03, sub, transform=ax.transAxes, fontsize=14, color=MUT)
fig.text(0.056, 0.08, '+  Gaia position of KOI-2677        outlined squares: pixels Kepler summed into its light curve', fontsize=14, color=MUT)
ax = fig.add_axes([0.62, 0.20, 0.34, 0.46])
d = np.array([x['depth'] for x in E2677]) * 1e6; de = np.array([x['depth_err'] for x in E2677]) * 1e6
lab = [f'{int(2009 + (x["tc"] + 54833 - 54832.5) / 365.25)}' for x in E2677]
ax.errorbar(range(1, 7), d, de, fmt='o', color=RD, ms=12, mec=BG, mew=2, elinewidth=2.5, capsize=0)
ax.axhline(np.average(d, weights=1 / de**2), color=MUT, ls='--', lw=1.2)
ax.set_ylim(0, 2000); ax.set_xlim(.5, 6.5); ax.set_xticks(range(1, 7)); ax.set_xticklabels([f'#{i}\n{l}' for i, l in enumerate(lab, 1)])
ax.set_ylabel('dip depth (ppm), raw pixels'); ax.grid(axis='y', color=GRID); [ax.spines[s].set_visible(False) for s in ('top', 'right')]
ax.set_title('Same depth at all six dips', fontsize=22, fontweight='bold', color=INK, loc='left', pad=34)
ax.text(0, 1.03, 'raw pixels, not corrected for neighbours (catalog: 1,628 ppm)', transform=ax.transAxes, fontsize=14, color=MUT)
fig.savefig('x/tweet5b.png', facecolor=BG); plt.close(fig)

# ---------- card 2: every dip ----------
fig = plt.figure(figsize=(16, 9), dpi=100)
fig.text(0.056, 0.90, 'EVERY DIP KEPLER CAUGHT', color=STAR, fontsize=17, fontweight='bold')
fig.text(0.056, 0.81, 'Nine dips, years apart, all the same', fontsize=38, fontweight='bold', fontfamily='Inter Display')
allE = [('KOI-2677', x) for x in E2677] + [('KOI-5833', x) for x in E5833]
for i, (name, x) in enumerate(allE):
    r, c = divmod(i, 5)
    ax = fig.add_axes([0.056 + c * 0.185, 0.45 - r * 0.36, 0.165, 0.24])
    t, f = x['t'], x['f'] * 1e6
    ax.plot(t, f, '.', color='#5a5a5a', ms=4)
    b = np.arange(-30, 30.1, 1.5); j = np.digitize(t, b)
    ax.plot(0.5 * (b[1:] + b[:-1]), [np.mean(f[j == k]) if (j == k).sum() > 1 else np.nan for k in range(1, len(b))],
            color=BLUE if name == 'KOI-2677' else STAR, lw=2.5)
    ax.set_xlim(-30, 30); ax.set_ylim(-3000 if name == 'KOI-2677' else -2000, 1500 if name == 'KOI-2677' else 1000)
    ax.set_xticks([-24, 0, 24]); ax.set_xticklabels(['−24 h', '0', '+24 h'], fontsize=11)
    ax.set_yticks([]); [s.set_visible(False) for s in ('top', 'right', 'left') for s in [ax.spines[s]]]
    yr = int(2009 + (x['tc'] + 54833 - 54832.5) / 365.25)
    ax.set_title(f'{name}  ·  {yr}', fontsize=14, color=INK, loc='left', pad=4)
fig.text(0.056 + 4 * 0.185, 0.10, 'Grey: each 30-min reading.\nLine: 1.5-hour average.\nBlue: KOI-2677 (0.14% deep)\nGold: KOI-5833 (0.07% deep)', fontsize=14, color=MUT, va='bottom')
fig.savefig('x/tweet2b.png', facecolor=BG); plt.close(fig)
print(pd.read_csv('data/kepler_pixel_dips.csv').round(6).to_string(index=False))

# ---------- Instagram story panel (900 px wide, sits inside instagram/story.html) ----------
fig = plt.figure(figsize=(9, 8.4), dpi=100)
for i, (name, x) in enumerate(allE):
    r, c = divmod(i, 3)
    ax = fig.add_axes([0.01 + c * 0.335, 0.70 - r * 0.33, 0.31, 0.22])
    t, f = x['t'], x['f'] * 1e6
    ax.plot(t, f, '.', color='#5a5a5a', ms=4)
    b = np.arange(-30, 30.1, 1.5); j = np.digitize(t, b)
    ax.plot(0.5 * (b[1:] + b[:-1]), [np.mean(f[j == k]) if (j == k).sum() > 1 else np.nan for k in range(1, len(b))],
            color=BLUE if name == 'KOI-2677' else STAR, lw=3)
    ax.set_xlim(-30, 30); ax.set_ylim(-3000 if name == 'KOI-2677' else -2000, 1500 if name == 'KOI-2677' else 1000)
    ax.set_xticks([]); ax.set_yticks([]); [ax.spines[s].set_visible(False) for s in ('top', 'right', 'left')]
    yr = int(2009 + (x['tc'] + 54833 - 54832.5) / 365.25)
    ax.set_title(f'{yr}', fontsize=24, color=INK, loc='left', pad=2, fontweight='bold')
    ax.text(1, 1.04, name, transform=ax.transAxes, ha='right', va='bottom', fontsize=17, color=BLUE if name == 'KOI-2677' else STAR)
fig.savefig('instagram/img/story_dips.png', transparent=True); plt.close(fig)
