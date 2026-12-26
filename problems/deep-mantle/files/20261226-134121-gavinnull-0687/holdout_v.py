"""Independent re-computation of the five-mode hold-out test (stoneley-depth).
Inputs (all produced by this verification's own code):
  modes.json        : per-mode degree-s density responses per sub-layer (B, uHz per 0.01 fractional density)
  supp_readings.json, fig2_readings.json : own map readings of KDR17 default predictions
  cst-coef.dat      : observations and errors
  SP12RTS ES model  : mask coefficients L_st (computed here via sp12.py)
Exact rational arithmetic (fractions) is used for the affine worst-case bounds."""
import json, sys
from fractions import Fraction as Fr
import numpy as np
import cst, sp12, digit

SUBS = [(0, 100), (100, 191), (191, 200), (200, 391), (391, 491), (491, 582), (582, 591)]
TRAIN = ['1S12', '2S16', '2S17']
TEST = ['2S25', '3S26']
MOD = {'1S12': (1, 12), '2S16': (2, 16), '2S17': (2, 17), '2S25': (2, 25), '3S26': (3, 26)}


def bint(Bsub, h0, h1):
    return sum(b for (a0, a1), b in zip(SUBS, Bsub) if a0 >= h0 and a1 <= h1)


def load(modes_json, sph, pred3='self'):
    M = json.load(open(modes_json))
    obs = cst.parse('data/cst-coef.dat')
    sup = json.load(open('supp_readings.json'))
    f2 = json.load(open('fig2_readings.json' if pred3 == 'self' else 'fig2_xfer.json'))
    lmax, a = sp12.coeffs_at(sph, 2850.)
    LAT, LON, area = sp12.grid(2.0)
    v = sp12.field(lmax, a, LAT, LON)
    Lf = np.where(v < -0.001, v, 0.0)
    L2 = sp12.realvec(sp12.project(Lf, LAT, LON, area, 2))
    def dec(d):
        return {tuple(int(z) if z.lstrip('-').isdigit() else z for z in k.split(',')): q for k, q in d.items()}
    A = {}
    for m in MOD:
        if m == '3S26':
            A[m] = digit.vec(dec(f2['3S26 pred']), 2)
        else:
            A[m] = digit.vec(dec(sup[m + '_pred']), 2)
    C = {m: np.array([float(q) for q in obs[MOD[m]][2][0]]) for m in MOD}
    E = {m: np.array([float(q) for q in obs[MOD[m]][2][1]]) for m in MOD}
    return M, A, C, E, L2


def run(M, A, C, E, L2, d, u, Rlow, W=None):
    """returns (J_test, R_LL, predictions)"""
    x = {m: 100 * L2 * bint(M[m]['B2_mine'], d, u) for m in MOD}
    z = {m: (Rlow - 0.3) * 100 * L2 * bint(M[m]['B2_mine'], 0, d) for m in MOD}
    if W is None:
        W = {m: 1.0 / float(C[m] @ C[m]) for m in MOD}
    num = sum(W[m] * x[m] @ (C[m] - A[m] - z[m]) for m in TRAIN)
    den = sum(W[m] * x[m] @ x[m] for m in TRAIN)
    beta = num / den
    J = {m: W[m] * float(np.sum((A[m] + z[m] + beta * x[m] - C[m]) ** 2)) for m in TEST}
    return sum(J.values()) / len(TEST), 0.3 + beta, J


def delta(M, A, C, E, L2, d, u):
    J0, r0, j0 = run(M, A, C, E, L2, d, u, 0.3)
    J1, r1, j1 = run(M, A, C, E, L2, d, u, -2.0)
    return J1 - J0, (r0, r1), (J0, J1), {m: j1[m] - j0[m] for m in TEST}


# ---------- exact (rational) affine worst case with fixed denominators ----------
def frac_delta_coeffs(M, A, C, L2, d, u):
    """Delta as exact affine function of the 25 observations: returns (const, grad) in Fractions,
    with denominators W fixed at nominal observations.  Inputs converted exactly from floats."""
    F = lambda q: Fr(float(q))
    W = {m: 1 / sum(F(q) ** 2 for q in C[m]) for m in MOD}
    order = [(m, i) for m in TRAIN + TEST for i in range(5)]
    def vecF(v): return [F(q) for q in v]
    x = {m: [F(q) * F(bint(M[m]['B2_mine'], d, u)) * 100 for q in L2] for m in MOD}
    zb = {m: [F(q) * F(bint(M[m]['B2_mine'], 0, d)) * 100 for q in L2] for m in MOD}
    Af = {m: vecF(A[m]) for m in MOD}
    den = sum(W[m] * sum(xi * xi for xi in x[m]) for m in TRAIN)
    # J(Rlow) for symbolic c = c0 + t: evaluate exactly at c0 and at unit perturbations (affine => exact)
    def Jtest(c, Rl):
        k = Fr(Rl) - Fr(3, 10)
        z = {m: [k * q for q in zb[m]] for m in MOD}
        num = sum(W[m] * sum(xi * (ci - ai - zi) for xi, ci, ai, zi in zip(x[m], c[m], Af[m], z[m])) for m in TRAIN)
        beta = num / den
        return sum(W[m] * sum((ai + zi + beta * xi - ci) ** 2 for ai, zi, xi, ci in zip(Af[m], z[m], x[m], c[m])) for m in TEST) / 2
    c0 = {m: vecF(C[m]) for m in MOD}
    D0 = Jtest(c0, -2) - Jtest(c0, Fr(3, 10))
    grad = []
    for (m, i) in order:
        c1 = {k: list(v) for k, v in c0.items()}; c1[m][i] += 1
        c2 = {k: list(v) for k, v in c0.items()}; c2[m][i] -= 1
        # Delta is affine in c (quadratic terms cancel): central difference is exact
        D1 = Jtest(c1, -2) - Jtest(c1, Fr(3, 10)); D2 = Jtest(c2, -2) - Jtest(c2, Fr(3, 10))
        assert D1 + D2 == 2 * D0, "Delta not affine in observations"
        grad.append((D1 - D2) / 2)
    return D0, grad, order


if __name__ == "__main__":
    sph = sys.argv[1]
    M, A, C, E, L2 = load('modes.json', sph)
    print('L2 (SP12RTS mask, 2850 km)', np.round(L2, 7).tolist())
    for m in MOD:
        print(m, 'a(read)', np.round(A[m], 3).tolist(), 'c', C[m].tolist())
    geoms = [(100, 391), (100, 491), (191, 391), (191, 582), (200, 391), (200, 591)]
    res = {}
    for d, u in geoms:
        D, R, J, per = delta(M, A, C, E, L2, d, u)
        res[(d, u)] = D
        print(f'd={d} u={u}: R_LL {R[0]:.3f} -> {R[1]:.3f}; J {J[0]:.6f} -> {J[1]:.6f}; Delta {D:+.6f}; per-mode',
              {k: round(v, 6) for k, v in per.items()})
    for d, (uf, ul) in [(100, (391, 491)), (191, (391, 582)), (200, (391, 591))]:
        print(f'Q(d={d}) = {res[(d, ul)] - res[(d, uf)]:+.6f}')
    # exact affine bounds for Q at d=200, 191, 100
    for d, uf, ul in [(200, 391, 591), (191, 391, 582), (100, 391, 491)]:
        Df, gf, order = frac_delta_coeffs(M, A, C, L2, d, uf)
        Dl, gl, _ = frac_delta_coeffs(M, A, C, L2, d, ul)
        Ef = [Fr(float(E[m][i])) for m, i in order]
        Q0 = Dl - Df
        half = sum(abs(a - b) * e for a, b, e in zip(gl, gf, Ef))
        hf = sum(abs(a) * e for a, e in zip(gf, Ef)); hl = sum(abs(a) * e for a, e in zip(gl, Ef))
        print(f'd={d}: exact Q={float(Q0):.6f}, |dc|<=e box: [{float(Q0 - half):.6f}, {float(Q0 + half):.6f}]; '
              f'tau to zero Q {float(abs(Q0) / half):.3f}; tau to zero Delta_fixed {float(abs(Df) / hf):.3f}, Delta_lifted {float(abs(Dl) / hl):.3f}')
        # negative control: push observations to the vertex minimising Q; Q must reach the lower bound exactly
        sgn = [(-1 if (a - b) > 0 else 1) for a, b in zip(gl, gf)]
        C2 = {m: C[m].copy() for m in MOD}
        for (m, i), s_, e in zip(order, sgn, Ef):
            C2[m][i] = C[m][i] + s_ * float(e)
        Dl2 = delta(M, A, C2, E, L2, d, ul)[0]; Df2 = delta(M, A, C2, E, L2, d, uf)[0]
        Wn = {m: 1.0 / float(C[m] @ C[m]) for m in MOD}
        Dl3 = run(M, A, C2, E, L2, d, ul, -2.0, Wn)[0] - run(M, A, C2, E, L2, d, ul, 0.3, Wn)[0]
        Df3 = run(M, A, C2, E, L2, d, uf, -2.0, Wn)[0] - run(M, A, C2, E, L2, d, uf, 0.3, Wn)[0]
        print(f'   vertex refit, fixed W: Q={Dl3 - Df3:.6f}; same vertex with re-normalised W: Q={Dl2 - Df2:.6f}')
        # reading-error stress: baseline a shifted by 0.04 (supp) / 0.25 (3S26, composite) in worst direction
        da = [0.25 if m == '3S26' else 0.04 for m, i in order]
        stress = sum(abs(a - b) * Fr(q) for a, b, q in zip(gl, gf, da))
        print(f'   worst-case baseline reading shift adds +/-{float(stress):.6f} -> lower end {float(Q0 - half - stress):.6f}')
