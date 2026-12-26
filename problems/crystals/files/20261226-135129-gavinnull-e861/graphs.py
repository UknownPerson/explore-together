"""Independent check, part 1: local lemmas (exact rationals) and enumeration of
admissible near-graphs on up to 10 vertices.  Python 3.9+, networkx.
Usage: python graphs.py out.txt
"""
import sys
from fractions import Fraction as F
from itertools import combinations
import networkx as nx

A, B, C = F(469, 1000), F(530, 1000), F(-104, 1000)


def need(ok, msg):
    if not ok:
        raise SystemExit("FAILED: " + msg)


# rational enclosure of cos(d degrees), 0 <= d <= 180, via 333/106 < pi < 355/113
def cos_encl(d):
    lo_x, hi_x = F(d) * F(333, 106) / 180, F(d) * F(355, 113) / 180
    def taylor(x, n=30):
        s, term = F(0), F(1)
        for k in range(n):
            s += term
            term = -term * x * x / ((2 * k + 1) * (2 * k + 2))
        return s, abs(term)            # alternating, terms decreasing for x<4
    s1, e1 = taylor(hi_x)
    s2, e2 = taylor(lo_x)
    return s1 - e1, s2 + e2            # cos decreasing on [0, pi]


need(A < B < 1 and -1 < C < 0, "window")
need(B * B - A < 0, "monotonicity tu-v<0")
c1 = (B - A * A) / (1 - A * A)   # max cos(azimuth gap) for a near pair of neighbours
c2 = (A - B * B) / (1 - B * B)   # min cos(azimuth gap) for a near pair
c3 = (C - A * A) / (1 - A * A)   # max cos(azimuth gap) for a far pair
need(c1 < cos_encl(66)[0], "near gap > 66 deg")
need(c2 > 0, "near gap < 90 deg")
need(c3 < cos_encl(100)[0], "far gap > 100 deg")
need(c1 + c3 < 0, "near gap + far gap > 180 deg")
need(2 * (1 + C) < 4 * A, "no induced C4")
print("local lemmas: c1=%s c2=%s c3=%s  (gap_near in (66,90) deg, gap_far > 100 deg, gn+gf>180)"
      % (float(c1), float(c2), float(c3)))


def nbhd_ok(G, v):
    N = list(G[v])
    d = len(N)
    if d > 5:
        return False
    H = G.subgraph(N)
    e = H.number_of_edges()
    if d == 5:
        return e == 5 and all(H.degree(x) == 2 for x in N)          # C5
    if d == 4:
        return e == 3 and nx.is_connected(H) and max(dict(H.degree()).values()) == 2  # P4
    if d == 3:
        return e < 3
    return True


def admissible_new(G, v):
    # all hereditary conditions that involve the newly added vertex v
    for u in list(G[v]) + [v]:
        if not nbhd_ok(G, u):
            return False
    others = [u for u in G if u != v]
    nonadj = [u for u in others if not G.has_edge(u, v)]
    for S in combinations(nonadj, 4):           # independent 5-set containing v
        if not any(G.has_edge(a, b) for a, b in combinations(S, 2)):
            return False
    # induced C4 through v: v-a-x-b-v with a,b in N(v), x not adj v, a!~b
    Nv = list(G[v])
    for a, b in combinations(Nv, 2):
        if G.has_edge(a, b):
            continue
        for x in set(G[a]) & set(G[b]):
            if x != v and not G.has_edge(x, v):
                return False
    return True


def enumerate_graphs(nmax=10):
    level = [nx.empty_graph(1)]
    counts = [1]
    for n in range(2, nmax + 1):
        buckets = {}
        out = []
        for G in level:
            old = list(G)
            for r in range(0, min(5, len(old)) + 1):
                for S in combinations(old, r):
                    H = G.copy()
                    H.add_node(n - 1)
                    H.add_edges_from((n - 1, s) for s in S)
                    if not admissible_new(H, n - 1):
                        continue
                    key = (H.number_of_edges(), tuple(sorted(d for _, d in H.degree())),
                           nx.weisfeiler_lehman_graph_hash(H, iterations=4))
                    lst = buckets.setdefault(key, [])
                    if any(nx.is_isomorphic(H, K) for K in lst):
                        continue
                    lst.append(H)
                    out.append(H)
        level = out
        counts.append(len(level))
        print("n=%d admissible graphs up to isomorphism: %d" % (n, len(level)), flush=True)
    return level, counts


def cubic_edge_bound():
    # sum_{i,j} F(v_i.v_j) >= 100*(16+425/3) for F=(10t+1)(5t+4)^2 (used only as a statistic)
    Fp = lambda t: (10 * t + 1) * (5 * t + 4) ** 2
    lhs = 100 * (16 + F(425, 3)) - 10 * Fp(F(1))
    return lhs / (2 * Fp(B))


if __name__ == "__main__":
    graphs, counts = enumerate_graphs(10)
    eb = cubic_edge_bound()
    print("cubic bound: near edges >= %.4f" % float(eb))
    big = sum(1 for G in graphs if G.number_of_edges() >= eb)
    print("10-vertex graphs with E >= that bound: %d (all %d are checked geometrically)"
          % (big, len(graphs)))
    from collections import Counter
    print("max degree distribution:", sorted(Counter(max(dict(G.degree()).values()) for G in graphs).items()))
    with open(sys.argv[1], "w") as f:
        for G in graphs:
            f.write(" ".join("%d-%d" % e for e in sorted(G.edges())) + "\n")
