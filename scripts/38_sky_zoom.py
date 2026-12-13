"""Zoom card for KOI-5833: archival follow-up images from ExoFOP, from a 1-arcminute field down to the scale of the Gaia orbit.
Inputs (downloaded by fetch_raw_data.py into data/exofop/399827109/):
  5833Ic-dc20140206UKJ.fits             UKIRT J band, 1x1 arcmin, 0.2"/px (Ciardi)
  5833Ic-dc20140807K.fits               Palomar 5 m PHARO adaptive optics, K_short, 0.025"/px (Ciardi)
  TIC399827109I-ef20200610-716.fits     Gemini North speckle reconstruction, PIXSCL 0.01095"/px (Furlan; PI Kraus)
Companion separation: a_rel = 1.23 AU (data/physics_checks.csv, M-dwarf model) x parallax 1.310 mas = 1.6 mas.
Output: x/tweet4c.png"""
import glob, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, ConnectionPatch, Circle
from astropy.io import fits
D = glob.glob('data/exofop/399827109/files/*/')[0]
def load(f):
    h = fits.open(D + f)[0]; d = np.nan_to_num(h.data.astype(float))
    while d.ndim > 2: d = d[0]
    return d
def stretch(d, lo=50, hi=99.95, soft=30):
    v = np.percentile(d, [lo, hi]); x = np.clip((d - v[0]) / (v[1] - v[0]), 0, None)
    return np.arcsinh(x * soft) / np.arcsinh(soft)
def crop(d, size_px):
    cy, cx = np.unravel_index(np.argmax(d), d.shape); h = int(size_px // 2)
    return d[cy - h:cy + h + 1, cx - h:cx + h + 1]
ukj = load('5833Ic-dc20140206UKJ.fits'); pal = load('5833Ic-dc20140807K.fits'); spk = load('TIC399827109I-ef20200610-716.fits')
pc = pd.read_csv('data/physics_checks.csv'); a_rel = pc[(pc.koi == 'K05833.01') & pc.model.str.startswith('M dwarf')].a_AU.iloc[0]
sep_mas = a_rel * 1.310354                                  # Gaia DR4 parallax (mas) x AU = mas
print(f'a_rel = {a_rel} AU -> {sep_mas:.2f} mas')
panels = [  # (image, pixel scale arcsec, field arcsec, title, subtitle)
    (crop(ukj, 60 / 0.2), 0.2, 60, 'UKIRT telescope', '2014 · infrared · 1 arcminute'),
    (crop(pal, 8 / 0.025), 0.025, 8, 'Palomar 5 m, adaptive optics', '2014 · infrared · 8 arcseconds'),
    (crop(spk, 1.4 / 0.01095), 0.01095, 1.4, 'Gemini 8 m, speckle', '2020 · red light · 1.4 arcseconds'),
]
BG, INK, MUT, GRID = '#191919', '#efefef', '#a3a3a3', '#333333'
STAR, RD, BLUE = '#d28e05', '#eb6263', '#338ced'
plt.rcParams.update({'font.family': 'Inter', 'text.color': INK, 'figure.facecolor': BG, 'axes.facecolor': BG, 'font.size': 15})
fig = plt.figure(figsize=(16, 9), dpi=100)
fig.text(0.056, 0.90, 'ZOOMING IN ON KOI-5833  ·  REAL ARCHIVE IMAGES', color=STAR, fontsize=17, fontweight='bold')
fig.text(0.056, 0.80, "Even the sharpest telescopes see one star", fontsize=38, fontweight='bold', fontfamily='Inter Display')
fig.text(0.056, 0.745, 'The red dwarf Gaia found sits far too close to separate. Only the wobble gives it away.', fontsize=15, color=MUT)
W, Y0, H = 0.205, 0.20, 0.205 * 16 / 9
axs = []
for i, (img, scl, fov, t, s) in enumerate(panels):
    ax = fig.add_axes([0.056 + i * 0.235, Y0, W, H]); axs.append(ax)
    ext = [-fov / 2, fov / 2, -fov / 2, fov / 2]
    ax.imshow(stretch(img), origin='lower', cmap='magma', extent=ext, interpolation='nearest' if i < 2 else 'bilinear', vmin=0, vmax=1)
    ax.set_xticks([]); ax.set_yticks([])
    for sp in ax.spines.values(): sp.set_color(GRID)
    ax.set_title(t, fontsize=17, fontweight='bold', color=INK, loc='left', pad=30)
    ax.text(0, 1.035, s, transform=ax.transAxes, fontsize=13, color=MUT)
# one Kepler pixel (3.98") on the first two panels
axs[1].add_patch(Rectangle((-1.99, -1.99), 3.98, 3.98, fill=False, ec=BLUE, lw=2, ls=(0, (4, 3))))
axs[1].text(0, -2.3, 'one Kepler pixel', color=BLUE, fontsize=12, ha='center', va='top')
# zoom boxes and connectors
for a, b in zip(axs[:-1], axs[1:]):
    f = b.get_xlim()[1]; a.add_patch(Rectangle((-f, -f), 2 * f, 2 * f, fill=False, ec=INK, lw=1.2))
    for y in (f, -f):
        fig.add_artist(ConnectionPatch((f, y), (b.get_xlim()[0], b.get_ylim()[0] if y < 0 else b.get_ylim()[1]), 'data', 'data', axesA=a, axesB=b, color=GRID, lw=1))
# last panel: the system to scale at the Gaia orbit size
ax = fig.add_axes([0.056 + 3 * 0.235, Y0, W, H]); ax.set_facecolor('#0e0e0e')
fov = 6.0                                                  # mas
ax.set_xlim(-fov / 2, fov / 2); ax.set_ylim(-fov / 2, fov / 2); ax.set_xticks([]); ax.set_yticks([])
for sp in ax.spines.values(): sp.set_color(GRID)
q = 0.17 / (1.0 + 0.17)                                    # companion mass fraction (m2 ~ 0.17 Msun, m1 ~ 1.0)
ax.add_patch(Circle((-sep_mas * q, 0), 0.10, color='#ffd27a')); ax.add_patch(Circle((sep_mas * (1 - q), 0), 0.05, color=RD))
ax.plot([-sep_mas * q, sep_mas * (1 - q)], [-.5, -.5], color=MUT, lw=1)
ax.text(sep_mas * (0.5 - q), -.85, f'{sep_mas/1000:.4f} arcseconds apart', ha='center', va='top', fontsize=12, color=MUT)
ax.text(-sep_mas * q, .35, 'star', ha='center', fontsize=12, color='#ffd27a'); ax.text(sep_mas * (1 - q), .35, 'red dwarf', ha='center', fontsize=12, color=RD)
ax.set_title('What Gaia measured', fontsize=17, fontweight='bold', color=INK, loc='left', pad=30)
ax.text(0, 1.035, 'drawn to scale · 0.006 arcseconds', transform=ax.transAxes, fontsize=13, color=MUT)
ax.text(0.5, 0.12, f'This whole box is {1400 / fov:.0f}× smaller\nthan the Gemini image', transform=ax.transAxes, ha='center', fontsize=12, color=MUT)
fig.text(0.056, 0.07, 'Images: ExoFOP (UKIRT and Palomar: D. Ciardi; Gemini speckle: E. Furlan, PI A. Kraus). '
         'Separation: ~1.2 AU orbit at Gaia\'s distance of ~760 parsecs. Dot sizes not to scale.', fontsize=12, color=MUT)
fig.savefig('x/tweet4c.png', facecolor=BG); print('wrote x/tweet4c.png')

# ---------- Instagram story panel (900 px wide, sits inside instagram/story.html) ----------
plt.close(fig); fig = plt.figure(figsize=(9, 9.6), dpi=100)
labels = [('UKIRT telescope', '1 arcminute'), ('Palomar 5 m, adaptive optics', '8 arcseconds'), ('Gemini 8 m, speckle', '1.4 arcseconds')]
for i, ((img, scl, fov, t, s), (lt, ls)) in enumerate(zip(panels, labels)):
    r, c = divmod(i, 2)
    ax = fig.add_axes([0.01 + c * 0.505, 0.505 - r * 0.475, 0.475, 0.475 * 9 / 9.6])
    ax.imshow(stretch(img), origin='lower', cmap='magma', extent=[-fov / 2, fov / 2, -fov / 2, fov / 2], interpolation='nearest' if i < 2 else 'bilinear', vmin=0, vmax=1)
    ax.set_xticks([]); ax.set_yticks([]); [sp.set_color(GRID) for sp in ax.spines.values()]
    ax.text(0.04, 0.95, lt, transform=ax.transAxes, fontsize=19, fontweight='bold', color=INK, va='top')
    ax.text(0.04, 0.87, ls + ' across', transform=ax.transAxes, fontsize=17, color=MUT, va='top')
    if i == 1:
        ax.add_patch(Rectangle((-1.99, -1.99), 3.98, 3.98, fill=False, ec=BLUE, lw=2.5, ls=(0, (4, 3))))
        ax.text(0, -2.3, 'one Kepler pixel', color=BLUE, fontsize=17, ha='center', va='top')
ax = fig.add_axes([0.515, 0.03, 0.475, 0.475 * 9 / 9.6]); ax.set_facecolor('#0e0e0e')
ax.set_xlim(-3, 3); ax.set_ylim(-3, 3); ax.set_xticks([]); ax.set_yticks([]); [sp.set_color(GRID) for sp in ax.spines.values()]
ax.add_patch(Circle((-sep_mas * q, 0), 0.12, color='#ffd27a')); ax.add_patch(Circle((sep_mas * (1 - q), 0), 0.07, color=RD))
ax.text(-sep_mas * q, .4, 'star', ha='center', fontsize=17, color='#ffd27a'); ax.text(sep_mas * (1 - q), .4, 'red dwarf', ha='center', fontsize=17, color=RD)
ax.text(0.04, 0.95, 'What Gaia measured', transform=ax.transAxes, fontsize=19, fontweight='bold', color=INK, va='top')
ax.text(0.04, 0.87, '0.006 arcseconds across', transform=ax.transAxes, fontsize=17, color=MUT, va='top')
ax.text(0.5, 0.1, f'{1400 / 6:.0f}× smaller than\nthe Gemini image', transform=ax.transAxes, ha='center', fontsize=17, color=MUT)
fig.savefig('instagram/img/story_zoom.png', transparent=True); plt.close(fig); print('wrote instagram/img/story_zoom.png')
