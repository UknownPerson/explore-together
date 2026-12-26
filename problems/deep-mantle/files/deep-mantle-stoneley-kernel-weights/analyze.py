"""Post-process kernels_out.json: layer weights, layered-profile signals, resolvability.

Usage: python analyze.py kernels_out.json
All numbers are delta f in microHz for the stated relative anomaly (s=2 kernel unless noted).
"""
import json
import sys

import numpy as np

d = json.load(open(sys.argv[1]))
modes = d['modes']
HS = [50, 100, 150, 200, 250, 300]
RK = 'rho_gen_mean'   # degree-2 density kernel with degree-2 hydrostatic-gravity terms


def I(m, tag, kn, name):
    return m['shell_integrals_uHz_per_unit_dlnm'][tag][kn][name]


def prof_int(m, key, h1, h2):
    """Integral of a kernel profile (per km) between heights h1, h2 (trapezoid on quad points)."""
    p = m['profile']
    h = np.array(p['h_km']); k = np.array(p[key])
    sel = (h >= h1) & (h <= h2)
    return np.trapz(k[sel], h[sel])


print('A. Frequencies (isotropic PREM, own solver) vs KDR13 Table 2 PREM column')
for m in modes:
    print(f"  {m['mode']:5s} this {m['f_this_uHz']:9.3f}  KDR13 {m['f_prem_kdr13_uHz']:8.2f}  rel {m['rel_diff']:+.1e}"
          f"  fine-mesh {m['f_fine_mesh_uHz']:9.3f}  KE frac |h|<400 km {m['cmb_energy_frac_400km']:.2f}")

print('\nB. Finite-difference check of degree-0 kernels (eps = 1e-3, central difference)')
worst = 0
for m in modes:
    for c in m['fd_check']:
        rel = abs(c['fd_uHz'] - c['kernel_uHz']) / abs(c['kernel_uHz'])
        worst = max(worst, rel)
print(f"  48 shell tests, max relative difference FD vs kernel = {worst:.1e}")

print('\nC. Degree-2 density kernel (fixed Vs, Vp), mantle side: shell integrals [uHz per 100 % dln rho]')
print('  mode   0-100   100-391   0-391   >391 km   core 0-100 km below CMB   w100=I(0-100)/I(0-391)')
W = {}
for m in modes:
    a = I(m, 'K2', RK, 'h0_100'); t = I(m, 'K2', RK, 'h0_391')
    W[m['mode']] = {h: I(m, 'K2', RK, f'h0_{h}') / t for h in HS}
    print(f"  {m['mode']:5s} {a:7.2f} {t - a:9.2f} {t:8.2f} {I(m, 'K2', RK, 'h391_top'):9.2f}"
          f" {I(m, 'K2', RK, 'core_100'):10.2f}     {a / t:.3f}")

print('\nD. Bottom-layer weight w(d) = I(0-d)/I(0-391) for the degree-2 density kernel, and')
print('   bottom anomaly b*(d) that makes a profile (-0.2 % on d-391 km, b on 0-d km) give zero signal')
print('  mode  ' + '  '.join(f'w({h})' for h in HS) + '   ' + '  '.join(f'b*({h})' for h in HS))
for m in modes:
    w = W[m['mode']]
    bs = [0.2 * (1 - w[h]) / w[h] for h in HS]
    print(f"  {m['mode']:5s} " + ' '.join(f'{w[h]:6.3f}' for h in HS) + '  ' + ' '.join(f'{b:6.2f}%' for b in bs))
print('  geometric thickness fraction d/391: ' + ' '.join(f'{h / 391:6.3f}' for h in HS))

print('\nE. Topic profiles, column 0-391 km, bottom layer 100 km (degree-2 kernel, delta c in uHz')
print('   for a unit-amplitude degree-2 pattern with this radial profile; sign is what matters)')
cases = [('uniform light  -0.2 %', -0.2, -0.2), ('uniform dense  +0.2 %', 0.2, 0.2),
         ('layered -0.2 % / +0.6 %', -0.2, 0.6), ('layered -0.2 % / +1.8 %', -0.2, 1.8)]
print('  ' + ' ' * 26 + ' '.join(f'{m["mode"]:>7s}' for m in modes))
for name, up, bot in cases:
    vals = []
    for m in modes:
        a = I(m, 'K2', RK, 'h0_100'); t = I(m, 'K2', RK, 'h0_391')
        vals.append((bot * a + up * (t - a)) / 100)
    print(f"  {name:26s}" + ' '.join(f'{v:7.3f}' for v in vals))

print('\nF. Can the 8 modes separate the two layers? Matrix G[i] = [I_i(100-391), I_i(0-100)]')
for h in (50, 100, 200):
    G = np.array([[I(m, 'K2', RK, 'h0_391') - I(m, 'K2', RK, f'h0_{h}'), I(m, 'K2', RK, f'h0_{h}')]
                  for m in modes]) / 100.0      # uHz per 1 % anomaly
    U, s, Vt = np.linalg.svd(G, full_matrices=False)
    ratio = G[:, 1] / G[:, 0]
    print(f"  d = {h} km: I(0-d)/I(d-391) across modes min {ratio.min():.3f} max {ratio.max():.3f};"
          f" singular values {s[0]:.3f}, {s[1]:.4f} uHz per 1 %; condition {s[0] / s[1]:.0f}")
    print(f"     weakly constrained combination (upper, bottom) = ({Vt[1, 0]:+.3f}, {Vt[1, 1]:+.3f});"
          f" its RMS signal over 8 modes per 1 % = {s[1] / np.sqrt(len(modes)):.4f} uHz")

print('\nG. Same with relative weights only (each mode normalised by its own I(0-391)), d = 100 km')
G = np.array([[1 - W[m['mode']][100], W[m['mode']][100]] for m in modes])
s = np.linalg.svd(G, compute_uv=False)
print(f"  singular values {s[0]:.3f}, {s[1]:.4f}; condition {s[0] / s[1]:.1f}")

print('\nH. Shape similarity of degree-2 Vs and density kernels in 0-391 km (velocity trade-off)')
for m in modes:
    p = m['profile']
    h = np.array(p['h_km']); kr = np.array(p['K2_' + RK]); ks = np.array(p['K2_vs']); kp = np.array(p['K2_vp'])
    sel = (h >= 0) & (h <= 391)
    c = np.dot(kr[sel], ks[sel]) / np.sqrt(np.dot(kr[sel], kr[sel]) * np.dot(ks[sel], ks[sel]))
    cp = np.dot(kr[sel], kp[sel]) / np.sqrt(np.dot(kr[sel], kr[sel]) * np.dot(kp[sel], kp[sel]))
    wv = I(m, 'K2', 'vs', 'h0_100') / I(m, 'K2', 'vs', 'h0_391')
    wp = I(m, 'K2', 'vp', 'h0_100') / I(m, 'K2', 'vp', 'h0_391')
    # sign changes of the density kernel inside 0-391 km
    kk = kr[sel]
    nchg = int(np.sum(np.sign(kk[1:]) != np.sign(kk[:-1])))
    hmax = h[sel][np.argmax(np.abs(kk))]
    print(f"  {m['mode']:5s} w100: rho {W[m['mode']][100]:.3f}, vs {wv:.3f}, vp {wp:.3f};"
          f" shape corr(rho,vs) {c:.3f}, (rho,vp) {cp:.3f}; rho-kernel sign changes {nchg}, |K| peak at h = {hmax:.0f} km")

print('\nI. Robustness of w100 to the treatment of the hydrostatic-gravity terms')
print('   s=0 check: degree-0 kernel from the general formula vs the FD-checked degree-0 kernel (0-100, 100-391 km)')
dev = 0
for m in modes:
    for nm in ('h0_100', 'h0_391', 'core_100'):
        a = I(m, 'K0', 'rho_gen_solid', nm); b = I(m, 'K0', 'rho', nm)
        dev = max(dev, abs(a - b) / abs(b))
print(f"   max relative difference = {dev:.1e}")
print('  mode   w100: deg-2 grav (V solid / fluid / mean)   deg-0 grav form   no hydrostatic-grav terms   grav share of I(0-100)')
for m in modes:
    def w(key, nog=False):
        a = I(m, 'K2', key, 'h0_100'); t = I(m, 'K2', key, 'h0_391')
        return a / t
    a_ng = I(m, 'K2', 'rho', 'h0_100') - I(m, 'K2', 'rho_hydgrav', 'h0_100')
    t_ng = I(m, 'K2', 'rho', 'h0_391') - I(m, 'K2', 'rho_hydgrav', 'h0_391')
    share = I(m, 'K2', 'rho_hydgrav_gen_mean', 'h0_100') / I(m, 'K2', RK, 'h0_100')
    print(f"  {m['mode']:5s}   {w('rho_gen_solid'):.3f} / {w('rho_gen_fluid'):.3f} / {w('rho_gen_mean'):.3f}"
          f"                 {w('rho'):.3f}             {a_ng / t_ng:.3f}                   {share:+.3f}")
print('  K2/K0 ratio of I(0-391): ' + ', '.join(f"{m['mode']} {I(m, 'K2', RK, 'h0_391') / I(m, 'K0', 'rho', 'h0_391'):.3f}" for m in modes))
