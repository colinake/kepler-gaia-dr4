"""Kepler-94 c: Gaia DR4 astrometric orbit vs the Keck RV orbit (Weiss et al. 2024, Kepler Giant Planet Search).
(1) consistency: RV semi-amplitude implied by the Gaia astrometry (dark companion) vs the measured K;
(2) true mass from M sin i (RV) and the Gaia inclination; compare with the Gaia-only mass (Gaia Collaboration 2026, arXiv 2612.06171, Table 7)."""
import numpy as np, pandas as pd
g = pd.read_csv('data/kepler94_gaia_orbit.csv'); g = g[g.solution_type == 'Orbital'].iloc[0]
AU, day = 1.495978707e11, 86400.0
rng = np.random.default_rng(4); N = 200000
a0 = rng.normal(g.semi_major_axis, g.semi_major_axis_error, N); plx = rng.normal(g.parallax, g.parallax_error, N)
i = np.radians(rng.normal(g.inclination, g.inclination_error, N)); P = rng.normal(g.period, g.period_error, N)
e_g = np.clip(rng.normal(g.eccentricity, g.eccentricity_error, N), 0, .95)
a1 = a0 / plx * AU                                            # m (photocentre = primary for a dark companion)
for lab, e in [('Gaia e', e_g), ('RV e = 0.346', np.full(N, 0.346))]:
    K = 2 * np.pi * a1 * np.abs(np.sin(i)) / (P * day * np.sqrt(1 - e**2))
    print(f'K implied by Gaia astrometry ({lab}): {np.median(K):.0f} m/s [{np.percentile(K, 16):.0f}, {np.percentile(K, 84):.0f}]; measured (Weiss 2024) 236.0 +- 3.1')
msini = rng.normal(8.885, 0.117, N); Mtrue = msini / np.abs(np.sin(i))
print(f'True mass = M sin i / sin i: {np.median(Mtrue):.2f} M_J [{np.percentile(Mtrue, 16):.2f}, {np.percentile(Mtrue, 84):.2f}]; 95% upper {np.percentile(Mtrue, 97.5):.2f}; P(>13 M_J) = {(Mtrue > 13).mean():.4f}')
print(f'sin i = {np.median(np.abs(np.sin(i))):.3f}; Gaia-only M2 (paper Table 7): 11.1 M_J; Gaia nss_masses: 11.0 [9.7, 12.3] M_J')
print(f'Period: Gaia {g.period:.0f} +- {g.period_error:.0f} d vs RV 816.38 +- 0.70 d ({(816.38 - g.period) / g.period_error:.1f} sigma); e: Gaia {g.eccentricity:.2f} +- {g.eccentricity_error:.2f} vs RV 0.346 ({(g.eccentricity - .346) / g.eccentricity_error:.1f} sigma)')
