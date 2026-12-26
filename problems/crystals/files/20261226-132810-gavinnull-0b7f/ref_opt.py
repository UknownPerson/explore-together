"""Optimise layer spacings of the four stackings with the independent Ewald code."""
import json
import sys
from math import sqrt

import numpy as np
from scipy.optimize import minimize

sys.path.insert(0, ".")
from ljv_ewald import best_scale, stack, sums, STRUCT  # noqa: E402

# controls: FCC at nn distance 1 (known C6=14.45392..., C12=12.13188...)
c, X = stack("fcc", 1.0, [sqrt(2 / 3)])
print("fcc nn=1 C6,C12", sums(c, X))
res = {}
for name in STRUCT:
    p = len(STRUCT[name][0])

    def f(t):
        c, X = stack(name, 1.0, t)
        return best_scale(c, X)[0]

    t0 = np.full(p, sqrt(2 / 3))
    if name == "fcc":
        t = t0
    else:
        r = minimize(f, t0, method="BFGS", options={"gtol": 1e-12, "eps": 1e-7})
        t = r.x
        # a few Newton steps with finite-difference Hessian
        for _ in range(3):
            h = 1e-5
            g = np.zeros(p)
            H = np.zeros((p, p))
            for i in range(p):
                ei = np.eye(p)[i] * h
                g[i] = (f(t + ei) - f(t - ei)) / (2 * h)
                for j in range(p):
                    ej = np.eye(p)[j] * h
                    H[i, j] = (f(t + ei + ej) - f(t + ei - ej) - f(t - ei + ej) + f(t - ei - ej)) / (4 * h * h)
            t = t - np.linalg.solve(H, g)
    c, X = stack(name, 1.0, t)
    E, lam = best_scale(c, X)
    res[name] = {"t": list(t), "a": lam, "E": E}
    print(name, "E*=%.15f a=%.15f t=" % (E, lam), np.array2string(t, precision=12))
json.dump(res, open("refs.json", "w"), indent=1)
