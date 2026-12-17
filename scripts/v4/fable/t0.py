import sys, time, numpy as np
sys.path.insert(0, 'data/joint_v4/fable')
exec(open('scripts/v4/fable/v4_model.py').read())
for name in ['KOI-2677', 'KOI-5833']:
    s = System4(name); s3 = System3(name)
    for hyp in ['OCC', 'TR']:
        for f in sorted(glob.glob(f'data/joint_v3_{name}_{hyp}_s*.npz'))[:1]:
            z = np.load(f); ch = z['chain'].reshape(-1, 12); x = ch[np.argmax(z['logp'].ravel())]
            print(f, z['chain'].shape)
            t0 = time.time()
            for _ in range(20): s.loglike(x, hyp)
            print('ms/eval', (time.time() - t0) / 20 * 1e3)
            tot, p = s.loglike(x, hyp, parts=True); tot3, p3 = s3.loglike(x, hyp, parts=True)
            print(name, hyp, 'v4', round(tot, 2), 'v3', round(tot3, 2), z['logp'].max())
            print({k: round(float(v), 3) for k, v in p.items()})
