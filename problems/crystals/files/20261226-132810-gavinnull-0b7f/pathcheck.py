"""Empirical check of the tail path bound (proof.md sec. 2, infinite part) for 12 < r <= 20:
0.972 * L / r should stay below sqrt((0.972/0.78)^2 + 4/3) + 2*0.98/(3*12) = 1.7533."""
import numpy as np

import qcheck

qcheck.R = 20
for name in ["hcp", "fcc", "dhcp", "hhcc"]:
    P, X, h = qcheck.build(name)
    Pf = np.array([[qcheck.fl(v) for v in r] for r in P])
    Xf = np.array([[qcheck.fl(v) for v in r] for r in X])
    paths = qcheck.bonds_and_paths(P, X)
    worst = 0
    for al, lst in paths.items():
        for be, n, L in lst:
            r = np.linalg.norm(Xf[be] - Xf[al] + np.array(n) @ Pf)
            if r > 12:
                worst = max(worst, 0.972 * L / r)
    print(name, "max 0.972*L/r over 12<r<=20: %.4f (bound 1.7533)" % worst)
