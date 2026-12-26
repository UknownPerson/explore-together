"""External amplitude check of own kernels: KDR17 light (R_LL=+4) minus dense (R_LL=-4) prediction maps
should equal 8 * L_st * int_0^391 K_rho,s dh (no fitted scale).  Readings are this verification's own."""
import json, sys
import numpy as np
import sp12, digit
SUBS4 = 4  # first four sub-layers cover 0-391 km
sph = sys.argv[1]
M = json.load(open('modes.json'))
sup = json.load(open('supp_readings.json'))
f2 = json.load(open('fig2_readings.json'))
lmax, a = sp12.coeffs_at(sph, 2850.)
LAT, LON, area = sp12.grid(2.0)
v = sp12.field(lmax, a, LAT, LON)
Lf = np.where(v < -0.001, v, 0.0)
Ls = {s: sp12.realvec(sp12.project(Lf, LAT, LON, area, s)) for s in (2, 4, 6)}
dec = lambda d: {tuple(int(z) if z.lstrip('-').isdigit() else z for z in k.split(',')): q for k, q in d.items()}
cases = [('1S12', [2, 4], sup['1S12_light'], sup['1S12_dense']), ('2S17', [2], sup['2S17_light'], sup['2S17_dense']),
         ('2S25', [2, 4, 6], sup['2S25_light'], sup['2S25_dense']), ('2S16', [2, 4, 6], sup['2S16_light'], sup['2S16_dense']),
         ('3S26', [2, 4], f2['3S26 light'], f2['3S26 dense'])]
for m, degs, li, de in cases:
    li, de = dec(li), dec(de)
    obs = np.concatenate([digit.vec(li, s) - digit.vec(de, s) for s in degs])
    pred = np.concatenate([8 * Ls[s] * 100 * sum(M[m][f'B{s}_mine'][:SUBS4]) for s in degs])
    pred2 = np.concatenate([8 * Ls[s] * 100 * sum(M[m][f'B{s}_mine'][:SUBS4]) for s in degs[:1]])
    obs2 = obs[:5]
    rel = np.linalg.norm(obs - pred) / np.linalg.norm(obs)
    rel2 = np.linalg.norm(obs2 - pred2) / np.linalg.norm(obs2)
    print(f'{m}: all-degree relative L2 diff {100*rel:.2f}%  degree-2 only {100*rel2:.2f}%  '
          f'(|light-dense| L2 {np.linalg.norm(obs):.3f} uHz); best scale {float(obs@pred/(pred@pred)):.4f}')
# negative control: wrong sign / wrong thickness must fail
m = '2S16'; li, de = dec(sup['2S16_light']), dec(sup['2S16_dense'])
obs = np.concatenate([digit.vec(li, s) - digit.vec(de, s) for s in [2, 4, 6]])
for lab, sub in [('0-200 km only', 3), ('0-591 km', 7)]:
    pred = np.concatenate([8 * Ls[s] * 100 * sum(M[m][f'B{s}_mine'][:sub]) for s in [2, 4, 6]])
    print(f'negative control 2S16 with layer {lab}: rel diff {100*np.linalg.norm(obs-pred)/np.linalg.norm(obs):.1f}%')
# demeaned-before-mask variant must fail too
Ld = np.where(v - a[0] / np.sqrt(4 * np.pi) < -0.001, v - a[0] / np.sqrt(4 * np.pi), 0.0)
pred = np.concatenate([8 * sp12.realvec(sp12.project(Ld, LAT, LON, area, s)) * 100 * sum(M[m][f'B{s}_mine'][:4]) for s in [2, 4, 6]])
print(f'negative control 2S16 with demean-before-mask L: rel diff {100*np.linalg.norm(obs-pred)/np.linalg.norm(obs):.1f}%')
