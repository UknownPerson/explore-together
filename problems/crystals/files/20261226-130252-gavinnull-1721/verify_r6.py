"""Independent check of the two-point dual certificate dual-R6.json.

F(k) = 1 + lam*G(k),  G(k) = sum_i w_i sinc(k r_i) - D (sin kR - kR cos kR)/k^3.

Method (written independently of the record's check_r6.py):
  * Projecting the measure onto one axis gives F(k) = 1 + lam * int g(u) cos(ku) du with
    g(u) = sum_{r_i >= |u|} w_i/(2 r_i) - D (R^2 - u^2)/4 on |u| < R.
    Hence |F''| <= M2 = 2 lam int_0^R u^2 |g| du; |g| is bounded on each piece between
    breakpoints by its endpoint values (g is monotone there). M2 is an exact fraction.
  * F is evaluated at dyadic rational nodes with mpmath interval arithmetic (iv, 160 bits).
    A cell [a,b] is proved when min(F(a),F(b)) - M2 (b-a)^2/8 > 0 (linear interpolation
    error bound); otherwise it is bisected.
  * For k >= K: |sinc(kr)| <= 1/(kr), |sin t - t cos t| <= 1 + t, so
    F >= 1 - lam [sum w_i/(r_i k) + D (1 + kR)/k^3], which increases with k.

Usage: python verify_r6.py dual-R6.json LAM_NUM LAM_DEN [WSCALE_NUM WSCALE_DEN] [DSCALE_NUM DSCALE_DEN]
"""
import json
import math
import sys
import time
from fractions import Fraction as Q

from mpmath import iv

iv.prec = 160


def I(x):
    x = Q(x)
    return iv.mpf(x.numerator) / iv.mpf(x.denominator)


def load(path):
    j = json.load(open(path, encoding="utf-8"))
    q = j["common_denominator"]
    r = [Q(n, q) for n in j["shell_radius_numerators"]]
    w = [Q(n, q) for n in j["shell_weight_numerators"]]
    return r, w, Q(j["D_numerator"], q), Q(j["R"])


def moments(r, w, D, R, n):
    return sum(b / a**n for a, b in zip(r, w)) + D * R ** (3 - n) / (n - 3)


def curvature(r, w, D, R):
    """int_0^R u^2 |g(u)| du bounded piecewise, plus exact 2 int_0^R g du for a sanity check."""
    pts = sorted(set([Q(0)] + r + [R]))
    g = lambda u, S: S - D * (R * R - u * u) / 4
    tot = Q(0)
    mass = Q(0)
    for a, b in zip(pts, pts[1:]):
        S = sum(wi / (2 * ri) for ri, wi in zip(r, w) if ri >= b)
        tot += max(abs(g(a, S)), abs(g(b, S))) * (b**3 - a**3) / 3
        mass += S * (b - a) - D * (R * R * (b - a) - (b**3 - a**3) / 3) / 4
    return 2 * tot, 2 * mass


class Cert:
    def __init__(self, r, w, D, R, lam):
        assert len(r) == len(w) and all(a > 0 for a in r) and all(b >= 0 for b in w)
        assert D >= 0 and lam > 0 and max(r) <= R
        self.r, self.w, self.D, self.R, self.lam = r, w, D, R, lam
        self.ri = [I(a) for a in r]
        self.wi = [I(b) for b in w]
        self.Di, self.Ri, self.li = I(D), I(R), I(lam)
        self.G0 = sum(w) - D * R**3 / 3
        self.cache = {}

    def F(self, k):
        """Interval enclosure of F(k) at an exact rational k >= 0."""
        if k in self.cache:
            return self.cache[k]
        if k == 0:
            v = I(1 + self.lam * self.G0)
        else:
            x = I(k)
            s = iv.mpf(0)
            for a, b in zip(self.ri, self.wi):
                t = x * a
                s += b * iv.sin(t) / t
            u = x * self.Ri
            J = (iv.sin(u) - u * iv.cos(u)) / x**3
            v = 1 + self.li * (s - self.Di * J)
        self.cache[k] = v
        return v

    def cutoff(self):
        S = sum(b / a for a, b in zip(self.r, self.w))
        t = lambda K: 1 - self.lam * (S / K + self.D * (1 + K * self.R) / Q(K) ** 3)
        K = 1
        while t(K) <= 0:
            K += 1
        return K, t(K)

    def cover(self, M2, K, step=Q(1, 16), maxdepth=40):
        Mi = I(M2)
        cells, depth = 0, 0
        lo_min, k_min = None, None
        n = int(K / step)
        stack = [(i * step, (i + 1) * step, 0) for i in range(n - 1, -1, -1)]
        while stack:
            a, b, d = stack.pop()
            fa, fb = self.F(a), self.F(b)
            for kk, ff in ((a, fa), (b, fb)):
                if ff.b < 0:
                    return ("FAIL", kk, ff)
                if lo_min is None or ff.a < lo_min:
                    lo_min, k_min = ff.a, kk
            cells += 1
            lb = (iv.mpf(min(fa.a, fb.a)) - Mi * I((b - a) ** 2 / 8))
            if lb.a > 0:
                depth = max(depth, d)
                continue
            if d >= maxdepth:
                return ("UNDECIDED", a, b)
            m = (a + b) / 2
            stack += [(m, b, d + 1), (a, m, d + 1)]
        return ("OK", cells, depth, len(self.cache), lo_min, k_min)


def up(x, n=12):
    v = -math.ceil(x * 10**n)
    return f"-{v // 10**n}.{v % 10**n:0{n}d}"


def main():
    a = sys.argv[1:]
    r, w, D, R = load(a[0])
    lam = Q(int(a[1]), int(a[2]))
    if len(a) >= 5:
        w = [b * Q(int(a[3]), int(a[4])) for b in w]
    if len(a) >= 7:
        D = D * Q(int(a[5]), int(a[6]))
    t0 = time.time()
    c = Cert(r, w, D, R, lam)
    Mg, mass = curvature(r, w, D, R)
    assert mass == c.G0, (mass, c.G0)
    crude = sum(b * x * x for x, b in zip(r, w)) / 3 + D * R**5 / 15
    print(f"shells {len(r)}  R {R}  lam {lam}  min r {float(min(r)):.9f}  max r {float(max(r)):.9f}")
    print(f"G(0) = {float(c.G0):.12f} (exact, equals 2*int g)   F(0) = {float(1 + lam * c.G0):.9f}")
    print(f"|G''| <= {float(Mg):.6f} from projection (crude bound {float(crude):.3f})")
    A6, A12 = moments(r, w, D, R, 6), moments(r, w, D, R, 12)
    print(f"A6 = {float(A6):.15f}  A12 = {float(A12):.15f}  c = {(float(A12 / A6)) ** (1 / 6):.12f}")
    print("bound, radii unchanged      ", up(lam * (A12 - 2 * A6) / 2))
    print("bound, radii scaled by c    ", up(-lam * A6 * A6 / (2 * A12)))
    K, tail = c.cutoff()
    print(f"tail: F >= {float(tail):.6f} for all k >= {K}")
    res = c.cover(lam * Mg, K)
    if res[0] == "OK":
        _, cells, depth, nodes, lo, km = res
        print(f"COVERED [0, {K}]: {cells} cells, {nodes} nodes, max depth {depth}; "
              f"smallest node lower bound F >= {float(lo):.3e} at k = {float(km):.10f}")
    else:
        print("REJECTED:", res[0], [str(x) for x in res[1:]], [float(x) if isinstance(x, Q) else x for x in res[1:]])
    print(f"time {time.time() - t0:.1f} s")


if __name__ == "__main__":
    main()
