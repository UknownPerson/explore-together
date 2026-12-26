"""Interval certificates for the improved per-cell envelope (record kelvin-n-cap).

For a convex polyhedron with V = 1, S = A:
  D <= M <= S^2/3                      (Crofton: Lambda >= 3M/pi; Minkowski A^2 >= 3VM)
  D <= (2/3)S^2 - (pi/3) c S^2/(6(u_c - 1)),  u_c = (S(1+c^2/6)/s0)^(3/2), any c > 0
                                       (Lemma 2 of kelvin-dihedral-bound + Minkowski)
g(S) := min of the two.  Part 1: for each (z, q, T) certify g(S) < q(S - z) on [s0, T]
by adaptive bisection, choosing a rational c per box.  Then every periodic
equal-volume convex foam whose cells all have S_i <= T has mean S >= z, in particular
every such foam with n <= N cells per period, N = floor((T - s0)/(z - s0)).
Part 2: certify g(S) <= -gamma on [s0, s0 + tau] (used for the all-n bound).
"""
import sys
import mpmath as mp
from mpmath import iv
from scipy.optimize import minimize_scalar
import math

iv.dps = 40
mp.mp.dps = 40
S0F = (36 * math.pi) ** (1 / 3)
s0 = (36 * iv.pi) ** (iv.mpf(1) / 3)
PI = iv.pi


def copt(S):
    """float search for the c minimising the Lemma-2 bound at S (any c is valid)."""
    def f(t):
        c = math.exp(t)
        u = (S * (1 + c * c / 6) / S0F) ** 1.5
        return 2 / 3 * S * S - math.pi / 3 * c * S * S / (6 * (u - 1))
    r = minimize_scalar(f, bounds=(-14, 3), method="bounded", options={"xatol": 1e-9})
    return mp.mpf(str(round(math.exp(r.x), 6)))


def g_hi(I):
    """upper end of an enclosure of g over the box I (rational c chosen at the midpoint)."""
    mid = float(mp.mpf(I.mid))
    c = iv.mpf(copt(mid))
    hi1 = (I * I / 3).b
    u = (I * (1 + c * c / 6) / s0) ** (iv.mpf(3) / 2)
    if u.a <= 1:
        return hi1
    hi2 = (2 * I * I / 3 - PI / 3 * c * I * I / (6 * (u - 1))).b
    return min(hi1, hi2)


def certify(pred, lo, hi, N0=400, maxdepth=60):
    boxes = 0
    pts = [lo] + [lo + (hi - lo) * i / N0 for i in range(1, N0)] + [hi]
    assert pts[0] == lo and pts[-1] == hi and all(pts[i] < pts[i + 1] for i in range(N0))
    stack = [(pts[i], pts[i + 1], 0) for i in range(N0)]   # exact cover of [lo, hi]
    while stack:
        a, b, d = stack.pop()
        if pred(iv.mpf([a, b])):
            boxes += 1
            continue
        if d > maxdepth:
            raise RuntimeError("certificate failed near %s" % mp.nstr(a, 15))
        m = (a + b) / 2
        stack += [(a, m, d + 1), (m, b, d + 1)]
    return boxes


def part1(zs, qs, Ts):
    z, q, T = iv.mpf(zs), iv.mpf(qs), iv.mpf(Ts)
    pred = lambda I: g_hi(I) < (q * (I - z)).a
    nb = certify(pred, mp.mpf(s0.a), mp.mpf(T.b))
    Nn = int(mp.floor(mp.mpf(((T - s0) / (z - s0)).a)))
    assert (Nn * z - (Nn - 1) * s0).b <= T.a
    print("z=%s q=%s T=%s: g(S) < q(S-z) on [s0,T] certified with %d boxes; N = %d"
          % (zs, qs, Ts, nb, Nn), flush=True)


def part2(taus, gammas):
    tau, gam = iv.mpf(taus), iv.mpf(gammas)
    pred = lambda I: g_hi(I) < -gam.b
    nb = certify(pred, mp.mpf(s0.a), mp.mpf((s0 + tau).b), N0=200)
    print("g(S) < -%s on [s0, s0+%s] certified with %d boxes" % (gammas, taus, nb), flush=True)


if __name__ == "__main__":
    print("s0 =", mp.nstr(mp.mpf(s0.mid), 15))
    rows = [("5.0393", "47.6", "137.5"), ("5.03", "66.7", "194.5"), ("5.0", "115.7", "341.5"),
            ("4.95", "264.7", "788.5"), ("4.9", "784", "2346.5")]
    if len(sys.argv) > 1 and sys.argv[1] == "quick":
        rows = rows[:1]
    if len(sys.argv) > 1 and sys.argv[1] == "neg":   # negative controls: these must fail
        for r in [("5.0393", "47.6", "139"), ("5.0393", "50", "137.5"), ("5.0396", "47.6", "137.5")]:
            try:
                part1(*r)
                print("UNEXPECTED: certified", r)
            except RuntimeError as e:
                print("expected failure for z=%s q=%s T=%s: %s" % (r + (e,)))
        sys.exit()
    for r in rows:
        part1(*r)
    part2("0.1", "7.4")
