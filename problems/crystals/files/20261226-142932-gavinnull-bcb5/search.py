"""Floating-point adversarial search (not a proof): minimise the per-atom energy difference
(original minus alternating reference, same heights) over step heights h_i >= hmin for every
sign word of period N <= NMAX (up to global sign flip), several edge lengths a.
F_p via the same reciprocal-space Bessel series as ljf.py, in double precision (scipy).
Usage: python search.py hmin NMAX seed
"""
import sys
import itertools
import numpy as np
from scipy.special import kv
from scipy.optimize import minimize
from math import factorial, pi, sqrt

hmin = float(sys.argv[1])
NMAX = int(sys.argv[2])
rng = np.random.default_rng(int(sys.argv[3]))

Qs, mult = [], []
for m1 in range(-14, 15):
    for m2 in range(-14, 15):
        q = m1 * m1 - m1 * m2 + m2 * m2
        if 0 < q <= 120 and (m1 + m2) % 3:
            Qs.append(q)
Qs = np.array(sorted(set(Qs)), float)
mult = np.array([sum(1 for m1 in range(-14, 15) for m2 in range(-14, 15)
                     if m1 * m1 - m1 * m2 + m2 * m2 == q and (m1 + m2) % 3) for q in Qs], float)


def Fp(p, z, a):
    z = np.asarray(z, float)[..., None]
    A = sqrt(3) / 2 * a * a
    g = 4 * pi / (sqrt(3) * a) * np.sqrt(Qs)
    return 3 * pi / (A * factorial(p - 1)) * np.sum(mult * (g / (2 * z)) ** (p - 1) * kv(p - 1, g * z), axis=-1)


def Gf(z, a):
    return 2 * Fp(3, z, a) - Fp(6, z, a)


K = 20


def delta(h, eps, a):
    N = len(h)
    hh = np.tile(h, K // N + 2)
    ee = np.tile(eps, K // N + 2)
    zs, cs = [], []
    for i in range(N):
        z = hh[i]
        s = ee[i]
        for k in range(2, K + 1):
            z += hh[i + k - 1]
            s += ee[i + k - 1]
            c = (1 if k % 2 == 0 else 0) - (1 if s % 3 == 0 else 0)
            if c:
                zs.append(z)
                cs.append(c)
    if not zs:
        return 0.0
    # normalise by the defect scale sum_i T(z_i) over two-step defects, so that the
    # trivial infimum 0 at very large heights is not rewarded
    dz = [hh[i] + hh[i + 1] for i in range(N) if ee[i] == ee[i + 1]]
    D = float(np.sum(2 * Fp(3, np.array(dz), a))) if dz else 1.0
    return float(np.dot(cs, Gf(np.array(zs), a))) / D


def words(N):
    seen = set()
    for w in itertools.product([1, -1], repeat=N):
        if w[0] != 1:
            continue
        # skip words that are rotations of seen ones or purely alternating
        rots = {w[r:] + w[:r] for r in range(N)}
        rots |= {tuple(-x for x in r) for r in rots}
        key = min(rots)
        if key in seen:
            continue
        seen.add(key)
        if all(w[i] != w[(i + 1) % N] for i in range(N)) and N % 2 == 0:
            continue
        yield w


best = (np.inf, None)
for a in (0.96, 0.975, 0.99):
    for N in range(1, NMAX + 1):
        for w in words(N):
            eps = np.array(w)
            for trial in range(6):
                if trial == 0:
                    x0 = np.full(N, hmin)
                else:
                    x0 = hmin + rng.exponential(0.05 if trial < 4 else 0.4, N)
                f = lambda h: delta(h, eps, a) * 1e3
                r = minimize(f, x0, method="L-BFGS-B", bounds=[(hmin, hmin + 1.0)] * N)
                if r.fun < best[0]:
                    best = (r.fun, (a, w, np.round(r.x, 6).tolist()))
    print(f"a={a} running min ratio*1e3 = {best[0]:.6e} at {best[1]}", flush=True)
print("FINAL min delta/sum T(defects) =", best[0] * 1e-3, best[1])
