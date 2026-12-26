"""Exact rational check of the two-new-size bound and its equality constructions
(j1j2-cylinder-holdout, section 4).  All signs on intervals are decided with sympy's
exact real-root counting (Sturm), so they cover every t, not a grid.
Usage: python verify_exact.py readings.txt  (readings from verify_fit.py)"""
import sys
from fractions import Fraction as Fr
import sympy as sp

t = sp.symbols('t')
R = sp.Rational
E, HALFGAP = R(3, 1000), R(1, 200)


def weights(x, z):
    """Lagrange weights at 0 for nodes 1, x, z."""
    A = x * z / ((1 - x) * (1 - z)); B = z / ((x - 1) * (x - z)); C = x / ((z - 1) * (z - x))
    return A, B, C


def sign_on(p, a, b, strict_neg=False, strict_pos=False):
    """True if p<0 (strict_neg) or p>0 (strict_pos) on closed [a,b], exactly."""
    P = sp.Poly(sp.expand(p), t)
    if P.is_zero:
        return False
    if P.count_roots(a, b) > 0:
        return False
    v = P.eval(a)
    return (v < 0) if strict_neg else (v > 0)


def max_abs_le(p, a, b, bound):
    """|p| <= bound on [a,b] exactly: bound - p >= 0 and bound + p >= 0 (roots allowed only as touches)."""
    ok = True
    for s in (1, -1):
        g = sp.Poly(sp.expand(bound - s * p), t)
        cands = [a, b] + [r for r in sp.Poly(sp.diff(g.as_expr(), t), t).real_roots() if a <= r <= b]
        ok &= min(g.eval(c) for c in cands) >= 0
    return ok


def construction(x, z, eta, gam):
    q = R(556, 1000) - R(240, 1000) * t + R(5091421, 10**8) * t**2
    r = R(556, 1000) - R(104, 1000) * t + R(3418183, 10**8) * t**2
    u = gam / 2 * t**2 * (1 - t)
    c = sp.symbols('c0:4'); h = sum(ci * t**i for i, ci in enumerate(c))
    sol = sp.solve([h.subs(t, 0) + HALFGAP, h.subs(t, 1) + 2 * E,
                    h.subs(t, x) - 2 * eta, h.subs(t, z) + 2 * eta], c)
    h = sp.expand(h.subs(sol))
    Q0, T0 = q + u, r - u
    return Q0, T0, sp.expand(Q0 + h), sp.expand(T0 - h), h


def check(x, z, eta, gam, data, label):
    Q0, T0, Q1, T1, h = construction(x, z, eta, gam)
    res = {}
    res['h cubic coeff == gamma'] = sp.Poly(h, t).coeff_monomial(t**3) == gam
    res['w0=0, w1=1/100'] = (sp.expand(T0 - Q0).subs(t, 0) == 0, sp.expand(T1 - Q1).subs(t, 0) == R(1, 100))
    res["d''' = +6G / -6G"] = (sp.diff(T0 - Q0, t, 3) == 6 * gam, sp.diff(T1 - Q1, t, 3) == -6 * gam)
    # columns strictly increase with L (decrease in t), gaps strictly decrease with L, t in [0,1]
    res['columns dec in t on [0,1]'] = all(sign_on(sp.diff(f, t), 0, 1, strict_neg=True) for f in (Q0, T0, Q1, T1))
    res['gaps inc in t on [0,1]'] = all(sign_on(sp.diff(T - Q, t), 0, 1, strict_pos=True)
                                        for Q, T in ((Q0, T0), (Q1, T1)))
    if gam == 0:   # f = 1/2 model: b <= 0, |c| <= -b/2
        res['f=1/2 model'] = all((lambda P: P.coeff_monomial(t) <= 0 and
                                  abs(P.coeff_monomial(t**2)) <= -P.coeff_monomial(t) / 2)(sp.Poly(f, t))
                                 for f in (Q0, T0, Q1, T1))
    # one common reading for every new size L in [16, N]: midpoint within eta of both
    res['|h|<=2eta on [z,x]'] = max_abs_le(h, z, x, 2 * eta)
    # old readings, after the L=6 shift Delta*t (record's device), both hypotheses
    for name, (Qo, To) in data.items():
        dQ = Qo[6] - (Q0 + Q1).subs(t, 1) / 2; dT = To[6] - (T0 + T1).subs(t, 1) / 2
        ok, spare = True, None
        for L in (6, 8, 10, 12, 14):
            tt = R(6, L)
            for f, obs, dd in ((Q0, Qo, dQ), (Q1, Qo, dQ), (T0, To, dT), (T1, To, dT)):
                dev = abs(f.subs(t, tt) + dd * tt - obs[L])
                ok &= dev <= E
                if L > 6:
                    spare = E - dev if spare is None else min(spare, E - dev)
        shifted = all(sign_on(sp.diff(f + dd * t, t), 0, 1, strict_neg=True)
                      for f, dd in ((Q0, dQ), (Q1, dQ), (T0, dT), (T1, dT)))
        res[f'old {name} within e (shift dQ={float(dQ):.1e}, dT={float(dT):.1e}); spare L>6'] = \
            (ok and shifted, float(spare))
    print(f'-- {label}')
    for k, v in res.items():
        print(f'   {k}: {v}')
    return res


def main():
    data = {'2a': ({}, {}), '2b': ({}, {})}
    for line in open(sys.argv[1]):
        if line.startswith('#'):
            continue
        v = line.split(); L = int(float(v[0]))
        rd = lambda s: R(round(Fr(s) * 10**8), 10**8)       # 8-decimal readings, exact
        data['2a'][0][L], data['2a'][1][L] = rd(v[1]), rd(v[3])
        data['2b'][0][L], data['2b'][1][L] = rd(v[5]), rd(v[6])

    print('[bound] x=3/8 (L=16); R = 2eA + 2eta(C-B) + Gamma*x*z')
    x = R(3, 8)
    for N in (30, 32):
        z = R(6, N); A, B, C = weights(x, z)
        etastar = (HALFGAP - 2 * E * A) / (2 * (C - B))
        print(f'   N={N}: (A,B,C)=({A},{B},{C}), sum={A+B+C}, eta*={etastar} ~ {float(etastar):.9f}')
    z = R(6, 32); A, B, C = weights(x, z)
    slack = HALFGAP - (2 * E * A + 2 * R(1, 2000) * (C - B))
    print(f'   N=32, eta=1/2000: 0.005 - R = {slack}; Gamma* = slack/(xz) = {slack / (x * z)}')
    # weights reproduce quadratics exactly (sanity) and fail on t^3 (negative control)
    for mono in (1, t, t**2, t**3):
        val = A * sp.sympify(mono).subs(t, 1) + B * sp.sympify(mono).subs(t, x) + C * sp.sympify(mono).subs(t, z)
        print(f'   extrapolation of {mono} to 0: {val}  (x*z = {x*z})')

    print('\n[equality constructions]')
    cases = [(R(6, 30), (HALFGAP - 2 * E * weights(x, R(6, 30))[0]) / (2 * (weights(x, R(6, 30))[2] - weights(x, R(6, 30))[1])), 0, 'N=30 eta* Gamma=0'),
             (R(6, 32), R(271, 528000), 0, 'N=32 eta* Gamma=0'),
             (R(6, 32), R(1, 2000), R(112, 73125), 'N=32 eta=1/2000 Gamma*')]
    for z, eta, gam, lab in cases:
        check(x, z, eta, gam, data, lab)

    print('\n[negative controls: perturbed certificates must fail]')
    # 1) eta 1% below eta*: interpolant h acquires a nonzero cubic term -> not quadratic
    z = R(6, 32)
    check(x, z, R(271, 528000) * R(99, 100), 0, data, 'N=32, eta = 0.99 eta*, Gamma=0 (expect cubic coeff != 0)')
    # 2) Gamma 1% below Gamma*: h cubic coeff no longer equals Gamma -> |d'''| > 6 Gamma
    check(x, z, R(1, 2000), R(112, 73125) * R(99, 100), data, 'N=32, Gamma = 0.99 Gamma* (expect cubic coeff != Gamma)')
    # 3) same construction tested against a tighter new tolerance
    Q0, T0, Q1, T1, h = construction(x, z, R(1, 2000), R(112, 73125))
    print('   |h|<=2*0.00049 on [z,x]:', max_abs_le(h, z, x, 2 * R(49, 100000)))
    # 4) old tolerance 0.0029 instead of 0.003 at L=6 (construction sits on the boundary)
    print('   L=6 half-split |Q1-Q0|/2 =', abs((Q1 - Q0).subs(t, 1)) / 2, '> 29/10000:',
          abs((Q1 - Q0).subs(t, 1)) / 2 > R(29, 10000))

    print('\n[explicit linear/quadratic counterexample, exact]')
    Q = R(53808, 10**5) - R(17713, 10**5) * t
    T0 = R(53808, 10**5) - R(5092, 10**5) * t
    T1 = R(54808, 10**5) - R(7825, 10**5) * t + R(1640, 10**5) * t**2
    print('   w:', (T0 - Q).subs(t, 0), (T1 - Q).subs(t, 0))
    print('   gaps inc in t on [0,1]:', [sign_on(sp.diff(T - Q, t), 0, 1, strict_pos=True) for T in (T0, T1)])
    print('   columns dec in t:', [sign_on(sp.diff(f, t), 0, 1, strict_neg=True) for f in (Q, T0, T1)])
    print('   f needed for T1 = |c|/(-b) =', R(1640, 7825), '~', float(R(1640, 7825)), '<= 0.21:', R(1640, 7825) <= R(21, 100))
    for name, (Qo, To) in data.items():
        m = max(max(abs(Q.subs(t, R(6, L)) - Qo[L]), abs(T.subs(t, R(6, L)) - To[L])) for L in Qo for T in (T0, T1))
        print(f'   {name}: max |dev| = {float(m):.8f}  < 0.002982: {m < R(2982, 10**6)}')
    # negative control: T1 curvature raised by 1e-4 -> |c|/(-b) = 1650/7825
    f_ctl = (R(1640, 10**5) + R(1, 10**4)) / R(7825, 10**5)
    print('   control c+1e-4: f needed', f_ctl, '~', float(f_ctl), '> 0.21:', f_ctl > R(21, 100))


if __name__ == '__main__':
    main()
