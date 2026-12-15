"""Figure for the plain-language explainer: the 'size test'.
Kepler data around the dips (all events stacked, binned), with the best occultation model and the best transit model from
joint model v3 (script 42), each fitted with the companion's size free. Output: fig_size_test.png"""
import sys, glob, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
sys.argv = ['x']; exec(open('scripts/42_joint_model_v3.py').read().split("\nif __name__ == '__main__':")[0])
OCC_C, TR_C, DATA_C, INK, INK2 = '#257de0', '#f47230', '#9c9c9c', '#1f1f1f', '#6b6b6b'

def best(name, hyp):
    out = (-np.inf, None)
    for f in glob.glob(f'data/joint_v3_{name}_{hyp}_s*.npz'):
        z = np.load(f); lp = z['logp']; k = np.unravel_index(np.argmax(lp), lp.shape)
        if lp[k] > out[0]: out = (lp[k], z['chain'][k])
    return out[1]

fig, axes = plt.subplots(1, 2, figsize=(10, 4.1))
for ax, name in zip(axes, ['KOI-2677', 'KOI-5833']):
    s = System3(name)
    tho, tht = best(name, 'OCC'), best(name, 'TR')
    P, Td = tho[0], tho[1]
    x = ((s.t - Td + P / 2) % P - P / 2) * 24
    m = np.abs(x) < 16
    bins = np.arange(-16, 16.01, 0.5); c = 0.5 * (bins[1:] + bins[:-1]); idx = np.digitize(x[m], bins) - 1
    fb = np.array([np.mean(s.f[m][idx == i]) if np.any(idx == i) else np.nan for i in range(len(c))])
    eb = np.array([np.std(s.f[m][idx == i]) / np.sqrt(max(1, np.sum(idx == i))) if np.sum(idx == i) > 1 else np.nan for i in range(len(c))])
    tt = Td + np.linspace(-16, 16, 600) / 24
    for th, hyp, col, ls, lab in ((tho, 'OCC', OCC_C, '-', 'Red dwarf hidden behind the star'), (tht, 'TR', TR_C, '--', 'Small dark body in front of the star')):
        mod, _ = s.flux(th[:11], hyp, tt)
        ax.plot((tt - Td) * 24, (mod - 1) * 1e6, color=col, lw=2, ls=ls, label=lab, zorder=3)
    ax.errorbar(c, (fb - 1) * 1e6, yerr=eb * 1e6, fmt='o', ms=4, color=DATA_C, ecolor='#c8c8c8', elinewidth=1, zorder=2, label='Kepler data (all dips stacked, 30-min bins)')
    ax.set_title(name, loc='left', fontsize=12, color=INK, fontweight='bold')
    ax.set_xlabel('Hours from middle of dip', color=INK2); ax.set_xlim(-16, 16)
    ax.grid(axis='y', color='#ececec', lw=0.8); ax.set_axisbelow(True)
    for sp in ('top', 'right'): ax.spines[sp].set_visible(False)
    for sp in ('left', 'bottom'): ax.spines[sp].set_color('#bdbdbd')
    ax.tick_params(colors=INK2)
axes[0].set_ylabel('Change in brightness (parts per million)', color=INK2)
h, l = axes[0].get_legend_handles_labels()
fig.legend(h[::-1] if False else [h[2], h[0], h[1]], [l[2], l[0], l[1]], loc='lower center', ncol=3, frameon=False, fontsize=9, bbox_to_anchor=(0.5, -0.02))
fig.tight_layout(rect=(0, 0.08, 1, 1))
fig.savefig('fig_size_test.png', dpi=200, facecolor='white')
print('saved')
