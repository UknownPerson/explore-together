"""Independent Arb re-implementation of the finite-part certificate of lj-four (proof.md sec. 2-4).

For each reference stacking and each index-(4/p) sublattice, assemble the 15x15
lower-bound form Q = (1/8) sum_bonds J^T (g I + 4 k X X^T) J over all directed
bonds with r <= R from the four labels, with the per-bond factors k, g of
proof.md sec. 3, path lengths from my own BFS on the contact graph, and check
Q - f G > 0 by an interval LDL^T.  Also re-evaluates the tail coefficient.

usage: python qcheck.py RHO0 THETA TAILMAX name:f [name:f ...]
"""
import sys
from collections import defaultdict, deque
from math import sqrt

import numpy as np
from flint import arb, arb_mat, ctx

sys.path.insert(0, ".")
from ljv_ewald import STRUCT, hnfs, reduce_mod  # noqa: E402

ctx.prec = 200
R = 12
EDGE = arb("0.972")
# stationary references from arb_refs.py (my own Ewald + Newton); box radius 1e-12
REF = {
    "hcp": ("0.9712738593601200794093810", ["0.81638165246885431898"] * 2),
    "dhcp": ("0.9712537178585665696386331", ["0.81643926387631786204"] * 4),
    "hhcc": ("0.9712537409853311351199305", ["0.81643918992983191270", "0.81647019972353476657",
                                              "0.81643918992983191270", "0.81640822961759849750"]),
    "fcc": ("0.9712336909596459305206249", ["0.81649658092772603273"]),
}
BOX = arb(0, 1e-12)
SQ3 = arb(3).sqrt()
SIG = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]
SIDX = {(0, 0): 0, (1, 1): 1, (2, 2): 2, (0, 1): 3, (1, 0): 3, (0, 2): 4, (2, 0): 4, (1, 2): 5, (2, 1): 5}
GW = [1, 1, 1, 2, 2, 2] + [1] * 9


def build(name):
    s, tau = STRUCT[name]
    a = arb(REF[name][0]) + BOX
    h = [a * (arb(x) + BOX) for x in REF[name][1]]
    T = sum(h)
    e1 = [arb(1), arb(0), arb(0)]
    e2 = [arb(1) / 2, SQ3 / 2, arb(0)]
    b = [arb(1) / 2, SQ3 / 6, arb(0)]
    P = [[a * v for v in e1], [a * v for v in e2], [a * tau * b[0], a * tau * b[1], T]]
    X, z = [], arb(0)
    for si, hi in zip(s, h):
        X.append([a * si * b[0], a * si * b[1], z])
        z = z + hi
    return P, X, h


def fl(v):
    return float(v.mid())


def K(q, y, n):
    return sum(arb(n + 1 - j) / (q ** (n + 2 - j) * y ** j) for j in range(1, n + 1))


def Kw(q, y):
    return K(q, y, 6) - 2 * K(q, y, 3)


def Pn(z, n):
    return sum(arb(j * (n + 1 - j)) * z ** (j - 1) for j in range(1, n + 1))


def require(c, msg):
    if not c:
        raise AssertionError(msg)


def bonds_and_paths(P, X):
    Pf = np.array([[fl(v) for v in r] for r in P])
    Xf = np.array([[fl(v) for v in r] for r in X])
    p = len(X)
    Pinv = np.linalg.inv(Pf)
    lim = np.ceil((R + 4) * np.linalg.norm(Pinv, axis=0)).astype(int)
    N = np.array(np.meshgrid(*[np.arange(-l, l + 1) for l in lim], indexing="ij")).reshape(3, -1).T
    T = N @ Pf
    nodes = {}  # per start atom: list of (beta, n, r)
    near = defaultdict(list)  # contact graph: (alpha) -> list of (beta, n)
    allb = {}
    for al in range(p):
        lst = []
        for be in range(p):
            V = T + (Xf[be] - Xf[al])
            r = np.sqrt(np.einsum("ij,ij->i", V, V))
            for idx in np.nonzero((r < R + 2.5) & (r > 1e-9))[0]:
                lst.append((be, tuple(int(v) for v in N[idx]), r[idx]))
                if r[idx] < 0.98:
                    near[al].append((be, tuple(int(v) for v in N[idx])))
        allb[al] = lst
        rs = np.array([x[2] for x in lst])
        require(np.all(np.abs(rs - R) > 1e-6), "bond too close to R")
        require(len(near[al]) == 12, "contact count")
        require(np.min(rs[rs > 0.98]) > 1.3, "gap after contacts")
    # BFS on contact graph restricted to radius R+2.5 from start
    paths = {}
    for al in range(p):
        keep = {(be, n): r for be, n, r in allb[al]}
        dist = {(al, (0, 0, 0)): 0}
        dq = deque([(al, (0, 0, 0))])
        while dq:
            be, n = dq.popleft()
            for g, m in near[be]:
                nb = (g, (n[0] + m[0], n[1] + m[1], n[2] + m[2]))
                if nb in dist or nb not in keep:
                    continue
                dist[nb] = dist[(be, n)] + 1
                dq.append(nb)
        out = []
        for be, n, r in allb[al]:
            if r <= R:
                require((be, n) in dist, "no path")
                out.append((be, n, dist[(be, n)]))
        paths[al] = out
    return paths


def factors(P, X, paths, rho0, d):
    """per-bond k,g in arb; grouped moment sums by (alpha, beta, n mod d)."""
    groups = {}
    stats = {"nb": 0, "maxrho": arb(0), "minr": None}
    for al, lst in paths.items():
        for be, n, L in lst:
            Xv = [X[be][c] - X[al][c] + n[0] * P[0][c] + n[1] * P[1][c] + n[2] * P[2][c] for c in range(3)]
            q = Xv[0] * Xv[0] + Xv[1] * Xv[1] + Xv[2] * Xv[2]
            r = q.sqrt()
            K0 = 21 / q ** 8 - 12 / q ** 5
            wp = -6 / q ** 7 + 6 / q ** 4
            if L == 1:
                rho = rho0
                require(r > arb("0.97") and r < EDGE, "edge length")
                y = q * (1 + rho) ** 2
                require(5 * y ** 3 < 14, "w''' sign on edge")
                k = Kw(q, y)
                require(k > 0 and k < K0, "0<k<K0 edge")
            else:
                rho = rho0 * EDGE * L / r
                require(rho < 1, "rho<1")
                require(r > arb("0.97"), "min distance")
                require(5 * q ** 3 > 14, "w'''>=0 off-edge")
                y = q * (1 - rho) ** 2
                require(4 * y ** 3 > 7, "w''<0 on compression")
                zz = 1 / (1 - rho)
                require(2 * q ** 3 * Pn(zz, 6) > Pn(zz, 12), "divided-difference monotonicity")
                k = (1 - rho / 2) ** 2 * Kw(q, y)
                require(k < K0 and K0 < 0, "k<K0<0")
                if rho > stats["maxrho"]:
                    stats["maxrho"] = rho
            mu = k * K0 / (K0 - k)
            require(mu > 0, "mu>0")
            g = wp - mu * rho * rho * q
            M = [[(g if a == b else 0) + 4 * k * Xv[a] * Xv[b] for b in range(3)] for a in range(3)]
            key = (al, be, tuple(v % d for v in n))
            if key not in groups:
                groups[key] = [[[arb(0)] * 3 for _ in range(3)],
                               [[[arb(0)] * 3 for _ in range(3)] for _ in range(3)],
                               [[[[arb(0)] * 3 for _ in range(3)] for _ in range(3)] for _ in range(3)]]
            S0, S1, S2 = groups[key]
            for a in range(3):
                for b in range(3):
                    S0[a][b] += M[a][b]
                    for c in range(3):
                        S1[c][a][b] += Xv[c] * M[a][b]
                        for e in range(c, 3):
                            S2[c][e][a][b] += Xv[c] * Xv[e] * M[a][b]
            stats["nb"] += 1
    for S0, S1, S2 in groups.values():
        for c in range(3):
            for e in range(c):
                S2[c][e] = S2[e][c]
    return groups, stats


def Emat(a):
    E = [[0] * 6 for _ in range(3)]
    for r in range(3):
        E[r][SIDX[(r, a)]] = 1
    return E


def assemble(groups, M, p):
    d = 4 // p
    from ljv_ewald import cosets
    reps = [tuple(int(v) for v in c) for c in cosets(M)]
    labels = [(al, c) for c in reps for al in range(p)]
    lid = {lab: i for i, lab in enumerate(labels)}
    Q = [[arb(0)] * 15 for _ in range(15)]
    Es = [Emat(a) for a in range(3)]
    for (al, be, nd), (S0, S1, S2) in groups.items():
        for c in reps:
            i = lid[(al, c)]
            j = lid[(be, reduce_mod(np.array(c) + np.array(nd), M))]
            # Delta(i,j): 3x9
            Dl = [[0] * 9 for _ in range(3)]
            for col in range(3):
                coef = SIG[j][col] - SIG[i][col]
                for r in range(3):
                    Dl[r][3 * col + r] = coef
            # SS block (strain-strain), sum_ab E_a^T S2[a][b] E_b
            for a in range(3):
                for b in range(3):
                    A = S2[a][b]
                    for r in range(3):
                        for t in range(3):
                            x = A[r][t]
                            Q[SIDX[(r, a)]][SIDX[(t, b)]] += x
            # SU block: E_a^T S1[a] Dl
            for a in range(3):
                A = S1[a]
                for r in range(3):
                    for t in range(3):
                        for col in range(9):
                            if Dl[t][col]:
                                x = A[r][t] * Dl[t][col]
                                Q[SIDX[(r, a)]][6 + col] += x
                                Q[6 + col][SIDX[(r, a)]] += x
            # UU block
            for r in range(3):
                for c1 in range(9):
                    if not Dl[r][c1]:
                        continue
                    for t in range(3):
                        for c2 in range(9):
                            if Dl[t][c2]:
                                Q[6 + c1][6 + c2] += Dl[r][c1] * S0[r][t] * Dl[t][c2]
    return [[x / 8 for x in row] for row in Q]


def ldl_positive(A):
    n = len(A)
    A = [row[:] for row in A]
    for k in range(n):
        if not A[k][k] > 0:
            return False, k
        for i in range(k + 1, n):
            l = A[i][k] / A[k][k]
            for j in range(k + 1, n):
                A[i][j] = A[i][j] - l * A[k][j]
    return True, n


def main():
    rho0 = arb(sys.argv[1])
    theta = arb(sys.argv[2])
    tailmax = arb(sys.argv[3])
    b0, Rr = arb("0.48"), arb(R)
    L6 = 3 / (b0 ** 3 * 3 * (Rr - b0) ** 3)
    L8 = 3 / (b0 ** 3 * 5 * (Rr - b0) ** 5)
    tail = ((1 - theta) ** -6 - 1 - 6 * theta) / theta ** 2 * (L6 + 8 * L8)
    # 42*int_0^1 (1-t)(1-theta t)^-8 dt = ((1-theta)^-6-1-6 theta)/theta^2 (substitute u=1-theta t)
    pathc = rho0 * (((EDGE / arb("0.78")) ** 2 + arb(4) / 3).sqrt() + 2 * arb("0.98") / (3 * Rr))
    print("rho0", sys.argv[1], "tail coefficient", tail.str(10), "< %s:" % sys.argv[3], tail < tailmax,
          " infinite-part ratio", pathc.str(8), "< theta:", pathc < theta)
    for spec in sys.argv[4:]:
        name, f = spec.split(":")
        f = arb(f)
        P, X, h = build(name)
        require(all(x > arb("0.78") and x < arb("0.80") for x in h), "layer spacing range")
        p = len(X)
        d = 4 // p
        paths = bonds_and_paths(P, X)
        groups, st = factors(P, X, paths, rho0, d)
        worst = None
        allok = True
        for M in hnfs(d):
            Q = assemble(groups, M, p)
            Qf = np.array([[fl(x) for x in r] for r in Q])
            gs = 1 / np.sqrt(np.array(GW, float))
            lam = np.linalg.eigvalsh(gs[:, None] * Qf * gs[None, :]).min()
            ok, _ = ldl_positive([[Q[i][j] - (f * GW[i] if i == j else 0) for j in range(15)] for i in range(15)])
            allok &= ok
            if worst is None or lam < worst[0]:
                worst = (lam, M.tolist(), ok)
        print("%-5s bonds=%d sublattices=%d max non-edge rho=%s  min lambda(Q,G)=%.6f at M=%s  Q-%sG>0 for all: %s"
              % (name, st["nb"], len(hnfs(d)), st["maxrho"].str(6), worst[0], worst[1], f.str(4), allok), flush=True)


if __name__ == "__main__":
    main()
