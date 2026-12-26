"""(1) all-degree / up-to-s4 variants of Q; (2) falsification search: minimise Q over |dc|<=e with
per-mode denominators recomputed from perturbed data and R_LL clipped to [-4,4] (local optimiser, not a proof);
(3) 2S16 hit-fraction enumeration in exact rationals."""
import json, sys, itertools
from fractions import Fraction as Fr
import numpy as np
from scipy.optimize import minimize
import cst, sp12, digit
import holdout_v as H

sph = sys.argv[1]
M, A2, C2, E2, L2 = H.load('modes.json', sph)
obs = cst.parse('data/cst-coef.dat')
sup = json.load(open('supp_readings.json')); f2 = json.load(open('fig2_readings.json'))
dec = lambda d: {tuple(int(z) if z.lstrip('-').isdigit() else z for z in k.split(',')): q for k, q in d.items()}
lmax, a = sp12.coeffs_at(sph, 2850.)
LAT, LON, area = sp12.grid(2.0)
v = sp12.field(lmax, a, LAT, LON)
Lf = np.where(v < -0.001, v, 0.0)
Ls = {s: sp12.realvec(sp12.project(Lf, LAT, LON, area, s)) for s in (2, 4, 6)}


def build(maxdeg):
    X = {}
    for m, md in H.MOD.items():
        degs = [s for s in sorted(obs[md]) if s <= maxdeg]
        rd = dec(f2['3S26 pred']) if m == '3S26' else dec(sup[m + '_pred'])
        A = np.concatenate([digit.vec(rd, s) for s in degs])
        C = np.concatenate([[float(q) for q in obs[md][s][0]] for s in degs])
        E = np.concatenate([[float(q) for q in obs[md][s][1]] for s in degs])
        Lv = {s: Ls[s] for s in degs}
        X[m] = (degs, A, C, E, Lv)
    return X


def Q_of(X, d, uf, ul, Cpert=None, clip=False):
    out = []
    for u in (uf, ul):
        Js = []
        for Rl in (0.3, -2.0):
            x, z, W = {}, {}, {}
            for m, (degs, A, C, E, Lv) in X.items():
                Cm = C if Cpert is None else Cpert[m]
                x[m] = np.concatenate([100 * Lv[s] * H.bint(M[m][f'B{s}_mine'], d, u) for s in degs])
                z[m] = np.concatenate([(Rl - 0.3) * 100 * Lv[s] * H.bint(M[m][f'B{s}_mine'], 0, d) for s in degs])
                W[m] = 1 / float(Cm @ Cm)
            Cg = {m: (X[m][2] if Cpert is None else Cpert[m]) for m in X}
            beta = sum(W[m] * x[m] @ (Cg[m] - X[m][1] - z[m]) for m in H.TRAIN) / sum(W[m] * x[m] @ x[m] for m in H.TRAIN)
            if clip:
                beta = min(max(beta, -4.3), 3.7)
            Js.append(sum(W[m] * np.sum((X[m][1] + z[m] + beta * x[m] - Cg[m]) ** 2) for m in H.TEST) / 2)
        out.append(Js[1] - Js[0])
    return out[0], out[1], out[1] - out[0]


for lab, md in [('degree 2', 2), ('up to degree 4', 4), ('all reported degrees', 99)]:
    X = build(md)
    n = sum(len(X[m][2]) for m in X)
    print(f'{lab} (n={n}): Delta_fixed, Delta_lifted, Q =', np.round(Q_of(X, 200, 391, 591), 6).tolist())

# falsification search on degree 2, d=200 and d=191, re-normalised W, clipped R_LL
for d, uf, ul in [(200, 391, 591), (191, 391, 582)]:
    X = build(2)
    keys = [(m, i) for m in H.TRAIN + H.TEST for i in range(5)]
    Ev = np.array([X[m][3][i] for m, i in keys])
    def f(t):
        Cp = {m: X[m][2].copy() for m in X}
        for (m, i), ti, e in zip(keys, t, Ev):
            Cp[m][i] += ti * e
        return Q_of(X, d, uf, ul, Cp, clip=True)[2]
    best = 1e9
    rng = np.random.default_rng(0)
    starts = [np.zeros(25)] + [rng.uniform(-1, 1, 25) for _ in range(12)]
    for s0 in starts:
        r = minimize(f, s0, method='L-BFGS-B', bounds=[(-1, 1)] * 25)
        best = min(best, r.fun)
    print(f'd={d}: smallest Q found by local search with re-normalised W and clipped R_LL: {best:.6f}')

# 2S16 hit fractions (KDR17 eqs 2-4 convention: weight 1/e per real component), exact rationals
e = [Fr(str(q)) for q in obs[(2, 16)][2][1]]
w = [1 / q for q in e]
tot = sum(w)
names = ['c20', 'Re c21', 'Im c21', 'Re c22', 'Im c22']
for target in (Fr(86, 100), Fr(64, 100)):
    hits = []
    for mask in itertools.product([0, 1], repeat=5):
        fr = sum(wi for wi, h in zip(w, mask) if h) / tot
        if abs(fr - target) < Fr(5, 1000):
            hits.append(([n for n, h in zip(names, mask) if not h], float(fr)))
    # rounding allowance: errors +/-0.005 (hits at upper, misses at lower end gives max; reverse gives min)
    robust = []
    for mask in itertools.product([0, 1], repeat=5):
        hi = sum(1 / (q - Fr(5, 1000)) if h else 0 for q, h in zip(e, mask))
        lo_tot = lambda sgn: sum(1 / (q + sgn * Fr(5, 1000)) for q in e)
        fmax = sum((1 / (q - Fr(5, 1000))) for q, h in zip(e, mask) if h) / (sum((1 / (q - Fr(5, 1000))) for q, h in zip(e, mask) if h) + sum((1 / (q + Fr(5, 1000))) for q, h in zip(e, mask) if not h))
        fmin = sum((1 / (q + Fr(5, 1000))) for q, h in zip(e, mask) if h) / (sum((1 / (q + Fr(5, 1000))) for q, h in zip(e, mask) if h) + sum((1 / (q - Fr(5, 1000))) for q, h in zip(e, mask) if not h))
        if fmin < target + Fr(5, 1000) and fmax >= target - Fr(5, 1000):
            robust.append([n for n, h in zip(names, mask) if not h])
    print(f'2S16 fraction {float(target)}: combos (missed components) {hits}; with +/-0.005 error rounding: {len(robust)} combos')
