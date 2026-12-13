"""Posterior summaries of the joint model (script 32), hypothesis OCC: companion parameters and predicted dip depths by band."""
import sys, numpy as np, pandas as pd
sys.argv = ['x']; exec(open('scripts/32_joint_model.py').read().split("if __name__")[0])
bands = {'V': (500e-9, 600e-9), 'Kepler': (430e-9, 890e-9), 'TESS': (600e-9, 1000e-9), 'J': (1100e-9, 1400e-9), 'H': (1500e-9, 1800e-9), 'Ks': (2000e-9, 2300e-9)}
def bflux(T, lo, hi):
    l = np.linspace(lo, hi, 200); return np.trapezoid(1 / (l**5 * (np.exp(h * c / (l * kB * T)) - 1)), l)
rows = []
q = lambda x: f'{np.median(x):.3g} [{np.percentile(x, 16):.3g}, {np.percentile(x, 84):.3g}]'
for name in ['KOI-2677', 'KOI-5833']:
    ch = np.load(f'data/joint_model_{name}_OCC_s11.npz')['chain'][1500:].reshape(-1, 11)
    P, Td, sc, ss, ci, M1, M2, R1, r2, lnF2, uM = ch.T
    e = sc**2 + ss**2; w = np.degrees(np.arctan2(ss, sc)) % 360; inc = np.degrees(np.arccos(ci)); R2 = r2 * M2; F2 = np.exp(lnF2)
    T1 = S[name]['T1']
    out = dict(system=name, n_samples=len(ch), P_d=q(P), e=q(e), omega_deg=q(w), incl_deg=q(inc), M1=q(M1), M2_Msun=q(M2), M2_MJ=q(M2 * 1047.6),
               R1=q(R1), R2_Rsun=q(R2), F2_kepler_ppm=q(F2 * 1e6))
    sysm = System(name); sub = ch[np.random.default_rng(0).choice(len(ch), 400, replace=False)]
    b_occ = []; Ks = []
    for th in sub:
        Pp, Tdd, ee, ww, ii, m1, m2, r1, rr2, f2, um, a = sysm.geometry(th)
        fc = 1.5 * np.pi - ww; r = a * (1 - ee**2) / (1 + ee * np.cos(fc)); b_occ.append(r * np.cos(ii) / r1)
    out['b_occultation'] = q(np.array(b_occ))
    for bnd, (lo, hi) in bands.items():
        ratio = np.array([bflux(Tm(m), lo, hi) / bflux(T1, lo, hi) / (bflux(Tm(m), *bands['Kepler']) / bflux(T1, *bands['Kepler'])) for m in M2[::50]])
        f2b = F2[::50] * ratio; out[f'depth_{bnd}_ppm'] = q(f2b / (1 + f2b) * 1e6)
    rows.append(out)
R = pd.DataFrame(rows).T; print(R.to_string()); R.to_csv('data/joint_model_summary.csv')
