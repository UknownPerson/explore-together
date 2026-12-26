"""Write the k-point lists used by kscan.py (theta = pi * k)."""
import json
import numpy as np


def wedge(N):     # irreducible wedge of the cubic Brillouin zone, step 1/N
    return [[a / N, b / N, c / N] for a in range(N + 1) for b in range(a + 1) for c in range(b + 1)]


dirs = [(1, 0, 0), (1, 1, 0), (1, 1, 1), (2, 1, 0), (2, 1, 1), (3, 2, 1), (3, 1, 0), (2, 2, 1), (4, 1, 1), (3, 3, 1)]
small = []
for d in dirs:
    d = np.array(d, float) / np.linalg.norm(d)
    for r in (1 / 8, 1 / 16, 1 / 32, 1 / 64):
        small.append([float(x) for x in np.round(d * r, 12)])
sym = []
for b in [(0.375, 0.25, 0.125), (0.75, 0.5, 0.25)]:      # images under the cubic group
    sym.append(list(b))
    for perm in [(1, 0, 2), (2, 1, 0), (1, 2, 0)]:
        sym.append([b[i] for i in perm])
    sym += [[-b[0], b[1], b[2]], [b[0], -b[1], -b[2]], [-b[2], b[0], -b[1]]]
json.dump(wedge(8) + small + sym, open('k_all8.json', 'w'))
json.dump(wedge(4) + small, open('k_all16.json', 'w'))