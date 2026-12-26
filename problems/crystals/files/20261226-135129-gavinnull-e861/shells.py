"""Independent check, part 4 (exact rationals): Section 7 instance and the
Section 6 per-row ten-neighbour witnesses.  Usage: python shells.py data.json
data.json = problems/crystals/files/lj-neighbor-shell/data.json (CC BY 4.0)."""
import json, sys
from fractions import Fraction as F
from itertools import combinations, product

A, B, C = F(469, 1000), F(530, 1000), F(-104, 1000)


def need(ok, msg):
    if not ok:
        raise SystemExit("FAILED: " + msg)


# Section 7: coefficients and the example instance
need((2 * (1 - B), 2 * (1 - A), 2 * (1 - C)) == (F(47, 50), F(531, 500), F(276, 125)), "chord factors")
d, a, b, l, u, c, L = map(F, ("0.91", "0.96", "0.99", "0.96", "0.9888", "1.32", "1.472"))
need(0 < d < a < b and d < l < u < c < L and a * a + d * d > b * b, "ordering")
need(l * l >= F(47, 50) * b * b and u * u <= F(531, 500) * a * a and L * L >= F(276, 125) * b * b, "chords")
need(1 - (d / (2 * b)) ** 2 <= F(81, 100), "cap area")
need(b * b - d * d / 4 + ((b * b - a * a) / d) ** 2 < d * d, "lens 6 points")
need(F(1382, 1000) * (b * b - c * c / 4) + ((b * b - a * a) / c) ** 2 < d * d, "lens 5 points")
# 2(1-cos72) = (5-sqrt5)/2 <= 1.382  <=>  sqrt5 >= 2.236
need(F(2236, 1000) ** 2 <= 5, "cos 72")
print("section 7: chord factors 47/50 531/500 276/125; example instance satisfies all six conditions")


def fam(a, b, c, d, e, f, g, h, i):
    s = (-1, 1)
    return ([(a, x * b, 0) for x in s] + [(c, 0, x * d) for x in s]
            + [(e, x * f, y * g) for x, y in product(s, s)] + [(-h, x * i, 0) for x in s])


B10 = fam(361, 500, 1633, 1000, 622, 6135, 10000, 9, 20)
dot = lambda p, q: sum(x * y for x, y in zip(p, q))
ss = lambda t: t * abs(t)
pairs = [(F(ss(dot(p, q)), dot(p, p) * dot(q, q)), dot(p, q)) for p, q in combinations(B10, 2)]


def row_ok(row, k):
    """radii independently in [a, k a]: every pair outside the conflict set
    (0,l) U (u,L).  dist^2 = x^2+y^2-2txy is increasing in x and y because
    t < 1/k, so the extremes are x=y=a and x=y=ka; compare t with
    1 - r^2/(2R^2) through the order-preserving map v -> v|v|."""
    a, bb, l, u, L = row
    need(k * a < bb, "radius below b")
    bad = 0
    for z, D in pairs:
        need(z < ss(1 / k), "monotone")
        lo_ok = z <= ss(1 - l * l / (2 * a * a))          # dist >= l at x=y=a
        if D > 0:
            hi_ok = z >= ss(1 - u * u / (2 * (k * a) ** 2))   # dist <= u at x=y=ka
            if not (lo_ok and hi_ok):
                bad += 1
        else:
            if not z <= ss(1 - L * L / (2 * a * a)):       # dist >= L at x=y=a
                bad += 1
    return bad


rows = [tuple(F(x) for x in r[:5]) for r in json.load(open(sys.argv[1]))["shells"]]
k1, k2 = F("1.0003398"), F("1.0003399")
need(all(row_ok(r, k1) == 0 for r in rows), "rows at 1.0003398")
print("section 6: %d rows, B10 with radii independently in [a,1.0003398a]: no conflict in any row" % len(rows))
# negative control: at common radius 1.0003399 a some rows have a near pair beyond u
fail = []
for i, (a_, b_, l_, u_, L_) in enumerate(rows, 1):
    R = k2 * a_
    for z, D in pairs:
        if D > 0 and z < ss(1 - u_ * u_ / (2 * R * R)):   # dist > u strictly
            fail.append(i)
            break
print("negative control, common radius 1.0003399a: rows with a near pair strictly beyond u:", fail)
