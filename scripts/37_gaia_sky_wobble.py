"""Gaia DR4 astrometric orbits of KOI-2677 and KOI-5833 drawn as the star's wobble on the sky, with Kepler dip times.
Both orbits are edge-on (i ~ 90 deg), so the photocentre moves back and forth along the line of nodes:
    offset along nodes = a0 * (r/a) * cos(omega + f),  r/a = (1 - e^2) / (1 + e cos f)
At either conjunction (omega + f = 90 or 270 deg) the offset is zero, whatever the 180-deg omega ambiguity.
So if the Kepler dips are eclipses of this pair, every dip must fall where the wobble crosses zero.
t_periastron is relative to JD 2457936.875 (DR4 reference epoch J2017.5, same as scripts 18 and 28).
Inputs: data/gaia_astrometric_orbits_2677_5833.csv (from the Gaia TAP query below), data/event_fits.csv.
Output: x/tweet4b.png, data/gaia_wobble_dip_offsets.csv"""
import os, sys, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
sys.path.insert(0, 'scripts')
REF, BKJD = 2457936.875, 2454833.0
GAIA_START, GAIA_END = 2456863.5, 2458868.5          # DR4 data span: 25 Jul 2014 - 20 Jan 2020
F = 'data/gaia_astrometric_orbits_2677_5833.csv'
if not os.path.exists(F):
    from tap import tap_query, GAIA
    d = tap_query(GAIA, '''select source_id, solution_type, significance, period, period_error, eccentricity, eccentricity_error,
      t_periastron, t_periastron_error, arg_periastron, arg_periastron_error, inclination, inclination_error,
      pos_ascending_node, pos_ascending_node_error, semi_major_axis, semi_major_axis_error
      from gaiadr4.nss_two_body_orbit where source_id in (2128520920714120192, 2131133948754549376)''')
    d.columns = d.columns.str.lower(); d.to_csv(F, index=False)
orb = pd.read_csv(F, dtype={'source_id': str}).set_index('source_id')
ev = pd.read_csv('data/event_fits.csv')
S = [('KOI-2677', '2128520920714120192', 9958387), ('KOI-5833', '2131133948754549376', 10850327)]

def wobble(t, P, Tp, e, w, a0):
    M = 2 * np.pi * (t - Tp) / P
    E = M.copy()
    for _ in range(60): E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    f = 2 * np.arctan2(np.sqrt(1 + e) * np.sin(E / 2), np.sqrt(1 - e) * np.cos(E / 2))
    return a0 * (1 - e**2) / (1 + e * np.cos(f)) * np.cos(w + f)

rng = np.random.default_rng(37); N = 4000
rows, curves = [], {}
for name, sid, kic in S:
    o = orb.loc[sid]; e_ = ev[ev.kic == kic]
    Pk, t0k = np.polyfit(e_.epoch, e_.tc + BKJD, 1)
    n0, n1 = np.ceil((GAIA_START - t0k) / Pk), np.floor((GAIA_END - t0k) / Pk)
    tdips = t0k + Pk * np.arange(n0, n1 + 1)                     # Kepler ephemeris carried into the Gaia window
    g = lambda c: rng.normal(o[c], o[c + '_error'], N)
    P, Tp, e, w, a0 = g('period'), REF + g('t_periastron'), np.clip(g('eccentricity'), 0, .95), np.radians(g('arg_periastron')), g('semi_major_axis')
    t = np.linspace(GAIA_START - 60, GAIA_END + 60, 1500)
    W = np.array([wobble(t, P[i], Tp[i], e[i], w[i], a0[i]) for i in range(400)])
    best = wobble(t, o.period, REF + o.t_periastron, o.eccentricity, np.radians(o.arg_periastron), o.semi_major_axis)
    curves[name] = (t, best, np.percentile(W, 16, 0), np.percentile(W, 84, 0), tdips, o)
    # offset of the star at each predicted dip, and the time from each dip to the nearest zero crossing (median draw)
    at = np.array([wobble(np.full(N, td), P, Tp, e, w, a0) for td in tdips])          # (ndips, N)
    tt = np.linspace(tdips[0] - o.period / 2, tdips[-1] + o.period / 2, 40000)
    bt = wobble(tt, o.period, REF + o.t_periastron, o.eccentricity, np.radians(o.arg_periastron), o.semi_major_axis)
    zc = tt[:-1][np.diff(np.sign(bt)) != 0]
    for k, td in enumerate(tdips):
        rows.append(dict(koi=name, dip_jd=td, offset_mas_med=np.median(at[k]), offset_mas_16=np.percentile(at[k], 16),
                         offset_mas_84=np.percentile(at[k], 84), a0_mas=o.semi_major_axis,
                         days_to_nearest_zero_crossing=(zc - td)[np.argmin(abs(zc - td))]))
res = pd.DataFrame(rows); res.to_csv('data/gaia_wobble_dip_offsets.csv', index=False)
print(res.round(3).to_string(index=False))
# chance comparison: fraction of a random time spent within the observed |offset| of zero
for name, *_ in S:
    t, best, lo, hi, tdips, o = curves[name]; r = res[res.koi == name]
    thr = np.median(abs(r.offset_mas_med))
    print(f'{name}: median |offset at dip| = {thr:.3f} mas of a0 = {o.semi_major_axis:.3f}; random times within that of zero: {np.mean(abs(best) < thr):.2f}')

# ---------- figure ----------
BG, INK, MUT, GRID = '#191919', '#efefef', '#a3a3a3', '#333333'
STAR, RD, BLUE = '#d28e05', '#eb6263', '#338ced'
plt.rcParams.update({'font.family': 'Inter', 'text.color': INK, 'axes.labelcolor': MUT, 'xtick.color': MUT, 'ytick.color': MUT,
                     'axes.edgecolor': GRID, 'figure.facecolor': BG, 'axes.facecolor': BG, 'font.size': 15})
fig = plt.figure(figsize=(16, 9), dpi=100)
fig.text(0.056, 0.90, "GAIA'S MEASUREMENT  ·  THE STAR'S WOBBLE", color=STAR, fontsize=17, fontweight='bold')
fig.text(0.056, 0.80, 'Every predicted dip lands mid-swing', fontsize=38, fontweight='bold', fontfamily='Inter Display')
fig.text(0.056, 0.745, "Gaia sees both orbits edge-on, so each star just slides back and forth on the sky. "
         "If the dips are eclipses, they must happen as it passes the middle.", fontsize=15, color=MUT)
from astropy.time import Time
for j, (name, col) in enumerate([('KOI-2677', BLUE), ('KOI-5833', STAR)]):
    t, best, lo, hi, tdips, o = curves[name]
    ax = fig.add_axes([0.075, 0.42 - j * 0.30, 0.86, 0.22])
    yr = Time(t, format='jd').decimalyear
    uas = 1000                                                    # plot in micro-arcseconds
    ax.fill_between(yr, lo * uas, hi * uas, color=col, alpha=.18, lw=0)
    ax.plot(yr, best * uas, color=col, lw=2)
    ax.axhline(0, color=MUT, lw=1, ls=(0, (3, 3)))
    for td in tdips:
        ax.axvline(Time(td, format='jd').decimalyear, color=RD, lw=2, alpha=.9, ymin=.05, ymax=.95)
    ax.axvspan(Time(GAIA_START - 60, format='jd').decimalyear, 2014.56, color=BG, alpha=.7, lw=0)
    ax.set_xlim(Time(GAIA_START - 60, format='jd').decimalyear, Time(GAIA_END + 60, format='jd').decimalyear)
    lim = 1.15 * max(abs(lo).max(), abs(hi).max()) * uas; ax.set_ylim(-lim, lim)
    for s in ['top', 'right', 'left']: ax.spines[s].set_visible(False)
    ax.tick_params(length=0); ax.grid(axis='y', color=GRID, lw=.8)
    ax.set_ylabel('µas', fontsize=13)
    tt = f'{name}   ·   {o.period:.0f}-day orbit   ·   tilt {o.inclination:.1f}° ± {o.inclination_error:.1f}° (90° = edge-on)'
    ax.set_title(tt, fontsize=16, color=INK, loc='left', pad=8)
    if j == 0: ax.set_xticklabels([])
sw = [np.ptp(curves[k][1]) for k in ('KOI-2677', 'KOI-5833')]          # peak-to-peak, mas
moon = [x / 3.6e6 * np.pi / 180 * 384400e3 for x in sw]                  # metres at the Moon's distance
print('peak-to-peak mas:', np.round(sw, 3), ' equivalent size at the Moon (m):', np.round(moon, 2))
fig.text(0.056, 0.045, f"Line: Gaia DR4 orbit (shaded: 1σ range).   Red: dips predicted from Kepler's 2009-2013 timing.   "
         f"Full swing: {sw[0]*1000:.0f} and {sw[1]*1000:.0f} µas, like spotting a {moon[0]:.1f}-{moon[1]:.1f} m object on the Moon.", fontsize=13, color=MUT)
fig.savefig('x/tweet4b.png', facecolor=BG); print('wrote x/tweet4b.png')

# ---------- Instagram story panel (900 px wide, sits inside instagram/story.html) ----------
fig = plt.figure(figsize=(9, 7.4), dpi=100)
for j, (name, col) in enumerate([('KOI-2677', BLUE), ('KOI-5833', STAR)]):
    t, best, lo, hi, tdips, o = curves[name]
    ax = fig.add_axes([0.02, 0.57 - j * 0.50, 0.96, 0.34])
    yr = Time(t, format='jd').decimalyear
    ax.fill_between(yr, lo * 1000, hi * 1000, color=col, alpha=.18, lw=0)
    ax.plot(yr, best * 1000, color=col, lw=3.5)
    ax.axhline(0, color=MUT, lw=1.5, ls=(0, (4, 4)))
    for td in tdips: ax.axvline(Time(td, format='jd').decimalyear, color=RD, lw=3, ymin=.03, ymax=.97)
    ax.set_xlim(2014.6, 2020.05); lim = 1.15 * max(abs(lo).max(), abs(hi).max()) * 1000; ax.set_ylim(-lim, lim)
    ax.set_yticks([]); [ax.spines[s].set_visible(False) for s in ('top', 'right', 'left')]
    ax.tick_params(length=0, labelsize=20); ax.set_xticks([2015, 2016, 2017, 2018, 2019])
    ax.set_xticklabels(['2015', '2016', '2017', '2018', '2019'] if j else [])
    ax.set_title(f'{name}  ·  seen edge-on ({o.inclination:.0f}° ± {o.inclination_error:.0f}°)', fontsize=24, color=INK, loc='left', pad=10, fontweight='bold')
fig.savefig('instagram/img/story_wobble.png', transparent=True); plt.close(fig)
