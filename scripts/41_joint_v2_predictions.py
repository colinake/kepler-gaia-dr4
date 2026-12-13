"""Joint model v2 (script 39), hypothesis OCC: band-by-band dip depth predictions and duration from the posterior."""
import sys, numpy as np, pandas as pd
sys.argv = ['x']; exec(open('scripts/39_joint_model_v2.py').read().split("\nif __name__ == '__main__':")[0])
bands = {'Kepler': (430e-9, 890e-9), 'TESS': (600e-9, 1000e-9), 'J': (1100e-9, 1400e-9), 'H': (1500e-9, 1800e-9), 'Ks': (2000e-9, 2300e-9)}
def bflux(T, lo, hi):
    l = np.linspace(lo, hi, 200); return np.trapezoid(1 / (l**5 * (np.exp(h * c / (l * kB * T)) - 1)), l)
q = lambda x: f'{np.median(x):.4g} [{np.percentile(x, 16):.4g}, {np.percentile(x, 84):.4g}]'
rows = []
for name in ['KOI-2677', 'KOI-5833']:
    ch = np.load(f'data/joint_v2_{name}_OCC_s11.npz')['chain'][1500:].reshape(-1, 12)
    P, Td, sc, ss, ci, M1, M2, R1, r2, lnF2, uM, plx = ch.T
    F2 = np.exp(lnF2); T1 = S[name]['T1']; out = dict(system=name)
    for bnd, (lo, hi) in bands.items():
        ratio = np.array([bflux(Tm(m), lo, hi) / bflux(T1, lo, hi) / (bflux(Tm(m), *bands['Kepler']) / bflux(T1, *bands['Kepler'])) for m in M2[::50]])
        f2b = F2[::50] * ratio; out[f'depth_{bnd}_ppm'] = q(f2b / (1 + f2b) * 1e6)
    out['ratio_Ks_over_Kepler'] = q(np.array([bflux(Tm(m), *bands['Ks']) / bflux(T1, *bands['Ks']) / (bflux(Tm(m), *bands['Kepler']) / bflux(T1, *bands['Kepler'])) for m in M2[::50]]))
    out['P_d'] = q(P); out['Tdip_BJD'] = q(Td)
    rows.append(out)
R = pd.DataFrame(rows).T; print(R.to_string()); R.to_csv('data/joint_v2_predictions.csv')
