"""Numerical exploration only (not a proof): for a near-graph, maximise the
minimum slack of the window constraints (in dot units) over 10 unit vectors."""
import sys
import numpy as np
from scipy.optimize import minimize
A, B, C = 0.469, 0.530, -0.104
L = open(sys.argv[1]).read().splitlines()
for k in map(int, sys.argv[2:]):
    rng = np.random.default_rng(k)   # per-graph seed: result does not depend on argument order
    E = {tuple(sorted(map(int, e.split('-')))) for e in L[k].split()}
    pairs = [(i, j) for i in range(10) for j in range(i + 1, 10)]
    def slacks(x):
        v = x[:30].reshape(10, 3)
        v = v / np.linalg.norm(v, axis=1)[:, None]
        out = []
        for i, j in pairs:
            d = v[i] @ v[j]
            if (i, j) in E:
                out += [d - A, B - d]
            else:
                out.append(C - d)
        return np.array(out)
    best = -9
    for trial in range(300):
        x0 = np.append(rng.normal(size=30), -1.0)
        cons = {'type': 'ineq', 'fun': lambda x: slacks(x) - x[30]}
        r = minimize(lambda x: -x[30], x0, constraints=[cons], method='SLSQP', options={'maxiter': 400})
        if r.success:
            best = max(best, slacks(r.x).min())
    print("graph", k, "best min-slack (dot units) over 300 starts: %.5f" % best)
