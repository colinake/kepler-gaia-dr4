"""Schematic of the occultation explanation, seen from Earth (not to scale in time; sizes roughly KOI-2677:
red dwarf radius ~0.19 of the primary, b_occ ~0.8, b_transit ~1.45 from data/occultation_consistency.csv)."""
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyArrowPatch
import numpy as np, sys
dark = len(sys.argv) > 1 and sys.argv[1] == 'dark'
bg, ink, muted = ('#191919', '#efefef', '#9c9c9c') if dark else ('#ffffff', '#191919', '#666666')
STAR, RD = ('#d28e05', '#eb6263') if dark else ('#f2a600', '#ec4647')
k, b_occ, b_tr = 0.19, -0.80, 1.45
fig, ax = plt.subplots(figsize=(7, 4.6), facecolor=bg); ax.set_facecolor(bg)
# paths
x = np.linspace(-2.6, 2.6, 2)
ax.plot(x, [b_tr] * 2, color=muted, lw=1.5, zorder=0)
ax.plot(x, [b_occ] * 2, color=muted, lw=1.5, ls=(0, (4, 3)), zorder=0)
# red dwarf positions on the behind path (drawn first so the star covers them)
for xc, a in [(-1.7, 1), (-0.45, 1), (0.9, 1)]:
    ax.add_patch(Circle((xc, b_occ), k, color=RD, alpha=a, zorder=1))
ax.add_patch(Circle((0, 0), 1, color=STAR, zorder=2))
for xc in [-1.2, 0.0, 1.2]:
    ax.add_patch(Circle((xc, b_tr), k, color=RD, zorder=3))
kw = dict(arrowstyle='-|>', mutation_scale=14, color=muted, lw=1.5, zorder=0)
ax.add_patch(FancyArrowPatch((1.75, b_tr), (2.45, b_tr), **kw))
ax.add_patch(FancyArrowPatch((2.5, b_occ), (2.0, b_occ), **kw))
ax.text(0, 0.02, 'Bright star\n(Sun-like)', ha='center', va='center', color='#191919', fontsize=11, zorder=4)
ax.text(-2.6, b_tr + 0.3, 'Near side of the orbit: red dwarf passes in front,\nbut too far out to cross the star.  No dip.', color=ink, fontsize=10, va='bottom')
ax.text(-2.6, b_occ - 0.3, 'Far side of the orbit: red dwarf goes behind the star.\nIts light is blocked for ~10 hours.  This is the Kepler "planet" dip.', color=ink, fontsize=10, va='top')
ax.set_xlim(-2.7, 2.7); ax.set_ylim(-2.05, 2.25); ax.set_aspect('equal'); ax.axis('off')
ax.text(2.6, -2.0, 'View from Earth. Sizes roughly to scale for KOI-2677.', color=muted, fontsize=8, ha='right')
fig.savefig('fig_schematic%s.png' % ('_dark' if dark else ''), dpi=200, bbox_inches='tight', facecolor=bg)
