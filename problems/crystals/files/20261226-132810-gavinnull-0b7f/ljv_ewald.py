"""Independent float64 Ewald sums for V(r)=r^-12-2r^-6 (written for the lj-four check).

Splitting r^-2s = Gamma(s)^-1 [int_alpha^inf + int_0^alpha] t^(s-1) exp(-t r^2) dt,
Poisson summation of the small-t part with 2*pi reciprocal vectors.
"""
from math import factorial, pi, sqrt

import numpy as np
from scipy.special import erfc

ALPHA = 1.6
CUT = 40.0
E1 = np.array([1.0, 0.0, 0.0])
E2 = np.array([0.5, sqrt(3) / 2, 0.0])
BV = (E1 + E2) / 3
STRUCT = {"hcp": ((0, 1), 0), "hhcc": ((0, 1, 2, 0), -1),
          "dhcp": ((0, 1, 0, 2), 0), "fcc": ((0,), 1)}


def _gneg(m, x):
    """Upper incomplete Gamma(1/2-m, x), downward recurrence from Gamma(1/2,x)."""
    g = sqrt(pi) * erfc(np.sqrt(x))
    a = 0.5
    for _ in range(m):
        g = (g - x ** (a - 1.0) * np.exp(-x)) / (a - 1.0)
        a -= 1.0
    return g


def sums(cell, X, alpha=ALPHA):
    """Per-atom directed sums C6, C12 for cartesian atoms X in cell (rows)."""
    B = np.asarray(cell, float)
    X = np.asarray(X, float)
    n = len(X)
    V = abs(np.linalg.det(B))
    Binv = np.linalg.inv(B)
    # wrap atoms into the cell to keep offsets small
    f = X @ Binv
    X = (f - np.floor(f)) @ B
    D = (X[None, :, :] - X[:, None, :]).reshape(-1, 3)
    rc = sqrt(CUT / alpha)
    dmax = np.max(np.linalg.norm(D, axis=1))
    lim = np.ceil((rc + dmax) * np.linalg.norm(Binv, axis=0)).astype(int)
    N = np.array(np.meshgrid(*[np.arange(-l, l + 1) for l in lim], indexing="ij")).reshape(3, -1).T
    T = N @ B
    out = {}
    r2 = []
    for d in D:
        R = T + d
        q = np.einsum("ij,ij->i", R, R)
        r2.append(q[(q < rc * rc) & (q > 1e-18)])
    r2 = np.concatenate(r2)
    y = alpha * r2
    ey = np.exp(-y)
    Gm = 2 * pi * Binv.T
    gc = 2 * sqrt(alpha * CUT)
    glim = np.ceil(gc * np.linalg.norm(B, axis=1) / (2 * pi)).astype(int)
    M = np.array(np.meshgrid(*[np.arange(-l, l + 1) for l in glim], indexing="ij")).reshape(3, -1).T
    G = M @ Gm
    g2 = np.einsum("ij,ij->i", G, G)
    keep = (g2 < gc * gc) & (g2 > 1e-18)
    G, g2 = G[keep], g2[keep]
    ph = G @ X.T
    SF = np.cos(ph).sum(1) ** 2 + np.sin(ph).sum(1) ** 2
    x = g2 / (4 * alpha)
    for s in (3, 6):
        poly = sum(y ** k / factorial(k) for k in range(s))
        real = np.sum(ey * poly / r2 ** s)
        rec = pi ** 1.5 / V * (np.sum(SF * (g2 / 4) ** (s - 1.5) * _gneg(s - 1, x))
                               + n * n * alpha ** (s - 1.5) / (s - 1.5))
        self_ = n * alpha ** s / s
        out[2 * s] = (real + (rec - self_) / factorial(s - 1)) / n
    return out[6], out[12]


def energy(cell, X):
    c6, c12 = sums(cell, X)
    return 0.5 * c12 - c6


def best_scale(cell, X):
    c6, c12 = sums(cell, X)
    return -c6 * c6 / (2 * c12), (c12 / c6) ** (1 / 6)


def stack(name, a, h):
    s, tau = STRUCT[name]
    T = float(np.sum(h))
    cell = np.array([a * E1, a * E2, a * tau * BV + np.array([0, 0, T])])
    z = np.concatenate([[0.0], np.cumsum(h)[:-1]])
    X = np.array([a * si * BV + np.array([0, 0, zi]) for si, zi in zip(s, z)])
    return cell, X


def hnfs(d):
    out = []
    for x in range(1, d + 1):
        for y in range(1, d + 1):
            if d % (x * y):
                continue
            z = d // (x * y)
            for i in range(y):
                for j in range(z):
                    for k in range(z):
                        out.append(np.array([[x, i, j], [0, y, k], [0, 0, z]]))
    return out


def cosets(M):
    x, y, z = M[0, 0], M[1, 1], M[2, 2]
    return [np.array([a, b, c]) for a in range(x) for b in range(y) for c in range(z)]


def reduce_mod(n, M):
    n = np.array(n, dtype=np.int64).copy()
    for r in range(3):
        q = n[r] // M[r, r]
        n = n - q * M[r]
    return tuple(int(v) for v in n)


def supercell(cell, X, M):
    """4-atom (or p*d atom) representation: labels = (atom, coset)."""
    C = M @ cell
    reps = cosets(M)
    atoms, labels = [], []
    for r in reps:
        for al in range(len(X)):
            atoms.append(X[al] + r @ cell)
            labels.append((al, tuple(int(v) for v in r)))
    return C, np.array(atoms), labels
