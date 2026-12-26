"""Exact check of the 'two adjacent degree-5 vertices' lemma (record Sec. 4), as
re-derived in this verification, and search for its pattern in a graph list.
Usage: python special.py graphs.txt [index ...]"""
import sys
from fractions import Fraction as F
from itertools import combinations, permutations
from graphs import cos_encl, need, A, B, C

# --- inequalities of the lemma -------------------------------------------
lo_a, hi_a = F(235, 1000), F(425, 1000)
need(1 - 4 * B * B / (1 + A) > lo_a, "a >= 0.235")
need(1 - 4 * A * A / (1 + B) < hi_a, "a <= 0.425")
s0 = F(847, 1000)
need(s0 * s0 < 1 - B * B, "sqrt(1-B^2) > s0")
c1 = (B - A * A) / (1 - A * A)
need(c1 < cos_encl(F(133, 2))[0], "azimuth gap of a near pair > 66.5 deg")
need(A > cos_encl(F(133, 2))[1], "arccos A < 66.5 deg")
sin47, cos47 = F(732, 1000), F(6819, 10000)
need(cos_encl(43)[1] < sin47 and cos_encl(47)[0] > cos47, "sin47 < 0.732, cos47 > 0.6819")
T = lambda a: B * (1 + a) / s0
for a in (lo_a, hi_a):
    need(1 - a * a - T(a) ** 2 > 0, "T/rho < 1")      # concave in a: endpoints suffice


def Z_le(a, z0):
    # 0.732 T - 0.6819 sqrt(1-a^2-T^2) <= z0
    lhs = sin47 * T(a) - z0
    return lhs <= 0 or lhs * lhs <= cos47 ** 2 * (1 - a * a - T(a) ** 2)


Zb = {lo_a: F(164, 1000), hi_a: F(547, 1000)}
Pb = {lo_a: F(27, 1000), hi_a: F(300, 1000)}
Qb = {lo_a: F(958, 1000), hi_a: F(720, 1000)}
for a in (lo_a, hi_a):
    need(Z_le(a, Zb[a]), "Z endpoint")
    need(Zb[a] ** 2 <= Pb[a], "P endpoint")
    need(1 - a * a - Pb[a] - Qb[a] ** 2 > 0, "Q endpoint")   # concave: endpoints suffice
k = (Qb[lo_a] - Qb[hi_a]) / (hi_a - lo_a)   # k = -(slope of Q); slope = -119/95 < 0
need(k == F(119, 95), "slope of Q is -119/95")
need(2 * hi_a ** 2 - 1 + Pb[hi_a] < 0, "bracket negative")
need(2 * (B - s0 * k) < 0, "f concave")
lin = lambda tab, t: tab[lo_a] + (tab[hi_a] - tab[lo_a]) * (t - lo_a) / (hi_a - lo_a)
f = lambda t: B * (2 * t * t - 1) - (1 - B) * lin(Pb, t) + 2 * s0 * t * lin(Qb, t)
vals = (f(lo_a), f(hi_a))
need(vals == (F(-642383, 6250000), F(77653, 2000000)), "endpoint values")
need(min(vals) > C, "x.y > C")
print("two-star lemma: all inequalities hold; x.y >= %s > -0.104" % min(vals))


# --- pattern search -------------------------------------------------------
def pattern(edges, n=10):
    adj = [set() for _ in range(n)]
    for a, b in edges:
        adj[a].add(b); adj[b].add(a)
    for p in range(n):
        for q in adj[p]:
            if len(adj[p]) != 5 or len(adj[q]) != 5:
                continue
            R = adj[p] - adj[q] - {q}
            U = adj[q] - adj[p] - {p}
            if len(R) != 2 or len(U) != 2:
                continue
            r, s = R
            u, v = U
            if s not in adj[r] or v not in adj[u]:
                continue
            for x in (adj[r] & adj[s]) - adj[p] - {p}:
                for y in (adj[u] & adj[v]) - adj[q] - {q}:
                    if x != y and y not in adj[x]:
                        return (p, q, r, s, x, u, v, y)
    return None


if __name__ == "__main__":
    L = [l.split() for l in open(sys.argv[1]) if l.strip()]
    idx = [int(i) for i in sys.argv[2:]] or range(len(L))
    hits = []
    for i in idx:
        E = [tuple(map(int, e.split("-"))) for e in L[i]]
        m = pattern(E)
        if m:
            hits.append(i)
            print("graph %d: pattern (p,q,r,s,x,u,v,y) = %s" % (i, m))
    print("graphs containing the pattern:", hits)
