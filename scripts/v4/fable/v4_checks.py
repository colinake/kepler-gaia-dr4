import sys
OUT = 'data/joint_v4/fable'
exec(open('scripts/v4/fable/v4_model.py').read())
q = lambda x: f'{np.median(x):.4g} [{np.percentile(x, 16):.4g}, {np.percentile(x, 84):.4g}]'
def Kof(ch):
    P, Td, sc, ss, ci, M1, M2, R1, r2, lnF2, uM, plx = ch.T; e = sc**2 + ss**2; i = np.arccos(ci)
    return (2 * np.pi * G * Msun / (P * day))**(1 / 3) * M2 * np.sin(i) / (M1 + M2)**(2 / 3) / np.sqrt(1 - e**2) / 1e3
for name in ['KOI-2677', 'KOI-5833']:
    s = System4(name)
    c3 = np.load(f'data/joint_v3_{name}_OCC_s11.npz')['chain'][1500:].reshape(-1, 12)
    c4 = np.concatenate([np.load(f)['chain'][1500:].reshape(-1, 12) for f in sorted(glob.glob(f'{OUT}/joint_v4_{name}_OCC_s*.npz'))])
    print(name, 'OCC K v3', q(Kof(c3)), ' K v4', q(Kof(c4)))
    print('  Td v3', np.percentile(c3[:, 1], [16, 50, 84]).round(4), 'v4', np.percentile(c4[:, 1], [16, 50, 84]).round(4), 'shift min', (np.median(c4[:, 1]) - np.median(c3[:, 1])) * 1440)
    for lab, cc in (('v3', c3), ('v4', c4)):
        rng = np.random.default_rng(1); idx = rng.choice(len(cc), 300, replace=False)
        T = [s.terms(cc[k], 'OCC') for k in idx]
        print('  posterior-mean chi2', lab, {k: round(float(np.mean([t[k] for t in T])), 2) for k in ['chi_lc', 'chi_ast', 'chi_rvsK', 'chi_ground', 'chi_other', 'chi_arch_v3']},
              'Keff', q(np.array([t['Keff'] for t in T])), ('gamma ' + q(np.array([t['gamma'] for t in T]))) if name == 'KOI-2677' else ('dRV ' + q(np.array([t['dRV'] for t in T]))))
    if name == 'KOI-5833':
        c4t = np.concatenate([np.load(f)['chain'][1500:].reshape(-1, 12) for f in sorted(glob.glob(f'{OUT}/joint_v4_{name}_TR_s*.npz'))])
        idx = np.random.default_rng(2).choice(len(c4t), 300, replace=False)
        print('  TR dRV', q(np.array([s.terms(c4t[k], 'TR')['dRV'] for k in idx])))
    print('  RVS K obs', s.rv.semi_amplitude_primary, s.rv.semi_amplitude_primary_error, 'ast obs', dict(zip(USE, s.obs.round(4))), 'sig', np.sqrt(np.diag(s.C)).round(4))
    for hyp in ['OCC', 'TR']:
        for f in sorted(glob.glob(f'{OUT}/start_{name}_{hyp}_s*.npy')):
            a = np.load(f); print('  starts', hyp, f[-7:-4], a[:, 12].round(1), 'e', (a[:, 2]**2 + a[:, 3]**2).round(2), 'w', (np.degrees(np.arctan2(a[:, 3], a[:, 2])) % 360).round(0))
    # residuals of APOGEE at v4 best
    if name == 'KOI-2677':
        x = np.load(OUT + '/best_KOI-2677_OCC_all.npy'); t = s.terms(x, 'OCC'); P, Td, e, w, i, M1, M2, R1, R2, F2, uM, a = s.geometry(x[:11])
        r = s.av - rv_model(s.at, P, t['Tp'], e, w, t['K']) - t['gamma']
        print('  APOGEE resid (km/s)', r.round(2), 'rms', r.std().round(3), 'norm', (r * np.sqrt(s.aw)).round(1))
        print('  best all:', {k: round(float(v), 4) for k, v in t.items()})
        x3 = np.load(OUT + '/best_KOI-2677_OCC_lc_ast.npy'); t3 = s.terms(x3, 'OCC'); print('  best lc_ast:', {k: round(float(v), 4) for k, v in t3.items()})
        # astrometric residual vector at both
        for lab, xx, tt in (('lc_ast', x3, t3), ('all', x, t)):
            Pq, Tdq, eq, wq, iq = xx[0], xx[1], xx[2]**2 + xx[3]**2, np.degrees(np.arctan2(xx[3], xx[2])) % 360, np.degrees(np.arccos(xx[4]))
            print('  ', lab, 'plx', round(xx[11], 4), 'a0', round(tt['a0'], 4), 'w', round(wq, 1), 'i', round(iq, 2), 'e', round(eq, 3), 'Tp-REF mod P', round(wrap(tt['Tp'] - REF - s.obs[6], Pq), 2))
