"""Degree-2 hold-out under equal and spherical-power weights (1,2,2,2,2 for c_s0, Re/Im c_s1, Re/Im c_s2),
the weights applied to the training fit, the test residuals and each mode's observation denominator."""
import sys
import numpy as np
import holdout_v as H

M, A, C, E, L2 = H.load('modes.json', sys.argv[1])
for lab, wv in [('equal', np.ones(5)), ('power', np.array([1., 2, 2, 2, 2]))]:
    for d, uf, ul in [(200, 391, 591), (191, 391, 582), (100, 391, 491)]:
        out = []
        for u in (uf, ul):
            Js = []
            for Rl in (0.3, -2.0):
                x = {m: 100 * L2 * H.bint(M[m]['B2_mine'], d, u) for m in H.MOD}
                z = {m: (Rl - 0.3) * 100 * L2 * H.bint(M[m]['B2_mine'], 0, d) for m in H.MOD}
                W = {m: 1 / float(np.sum(wv * C[m] ** 2)) for m in H.MOD}
                beta = sum(W[m] * np.sum(wv * x[m] * (C[m] - A[m] - z[m])) for m in H.TRAIN) / \
                    sum(W[m] * np.sum(wv * x[m] ** 2) for m in H.TRAIN)
                Js.append({m: W[m] * float(np.sum(wv * (A[m] + z[m] + beta * x[m] - C[m]) ** 2)) for m in H.TEST})
            per = {m: Js[1][m] - Js[0][m] for m in H.TEST}
            out.append((sum(per.values()) / 2, per))
        f = lambda p: ', '.join(f'{m} {v:+.6f}' for m, v in p.items())
        print(f'{lab} d={d}: Delta_fixed {out[0][0]:+.6f} ({f(out[0][1])}); '
              f'Delta_lifted {out[1][0]:+.6f} ({f(out[1][1])}); Q {out[1][0] - out[0][0]:+.6f}')
