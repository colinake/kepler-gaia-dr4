"""Folded, detrended, binned Kepler data for KOI-2677 (all six dips), for the Instagram slide. Writes instagram/dip_2677.json."""
import json, glob, numpy as np, pandas as pd
from astropy.io import fits
ev = pd.read_csv('data/event_fits.csv'); ev = ev[ev.kic == 9958387]
t, f = [], []
for fn in sorted(glob.glob('data/kepler_lc/009958387/*llc.fits')):
    d = fits.getdata(fn, 1); q = (d['SAP_QUALITY'] == 0) & np.isfinite(d['PDCSAP_FLUX']) & np.isfinite(d['TIME'])
    t.append(d['TIME'][q]); f.append(d['PDCSAP_FLUX'][q] / np.nanmedian(d['PDCSAP_FLUX'][q]))
t, f = np.concatenate(t), np.concatenate(f)
X, Y = [], []
for tc in ev.tc:
    m = abs(t - tc) < 1.0; dt = t[m] - tc; oot = abs(dt) > 0.32
    if oot.sum() < 10: continue
    c = np.polyfit(dt[oot], f[m][oot], 2); X += list(dt * 24); Y += list((f[m] / np.polyval(c, dt) - 1) * 1e6)
X, Y = np.array(X), np.array(Y); edges = np.arange(-20, 20.01, 1.0); out = []
for a, b in zip(edges[:-1], edges[1:]):
    s = (X >= a) & (X < b)
    if s.sum() > 3: out.append([round((a + b) / 2, 2), round(float(np.mean(Y[s])), 1), round(float(np.std(Y[s]) / np.sqrt(s.sum())), 1)])
import os; os.makedirs('instagram', exist_ok=True)
json.dump(dict(bins=out, n_events=len(ev)), open('instagram/dip_2677.json', 'w'))
print(len(out), min(o[1] for o in out), out[:3])
