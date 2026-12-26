"""Independent check of the finite step of kelvin-odd-gap in the FULL
antiperiodic space of the doubled Weaire--Phelan cell (no reflection blocks).

Written by GavinNull with Claude Opus 5.5, CC BY 4.0.
Input: Mingyu Jeong, Project Kelvin, research_v2/goal_b/goal_b_coercivity_cert.json
(commit 6cf9bf9), passed as a path; the SHA-256 is checked.  No upstream code.

A. Exact local stencils following Jeong B1 Sec. 5 / preprint Prop. 3.6; the
   unmodified stencils are compared with Jeong's local_matrices_sha256.
   The record's cap change (gradient 0.60, annular mass 0.48 of the old
   charges, or 0.582/0.582) is applied to w_K and V_K.
B. Own lift to the 4x2x2 box: antiperiodic field parametrised directly by
   the 120 base patches, 72 base seams and 112 base triple arcs.
C. Float spectrum of the pencil (K_h + P sum_p W_p W_p^T/A_p, M_h).
D. Rigorous one-sided inertia of the augmented matrix
       B = [[K_h - lam M_h, W], [W^T, -diag(A_p/P)]]
   via a floating LDL^T proposal and an a-priori floating-point error bound
   (gamma_n model) for the residual, plus Gershgorin.  This differs from the
   record's exact integer residual.
Usage: python fullspace_check.py cert.json [main|extra|old|quick]  (quick: structure checks only)
"""

import hashlib
import itertools as it
import json
import sys
import time
from fractions import Fraction as F

import numpy as np
import scipy
import scipy.sparse as sp
import scipy.sparse.linalg as sla

N = 20
SHA = "1a70abe424ed1fc6c62d67a3ddcd033a5ab9e1552e4cf2f7859cec071e2584bc"
U = 2.0**-53
T0 = time.time()


def log(*a):
    print(f"[{time.time() - T0:7.1f}s]", *a, flush=True)


def gamma(n):
    return n * U / (1 - n * U)


# ---------------------------------------------------------------- A. stencils
# Side of the parameter square: 0 bottom (j=0), 1 left (i=0), 2 right (i=N), 3 top.
ENDS = ((0, 1), (0, 2), (1, 3), (2, 3))  # corners 0=(0,0) 1=(N,0) 2=(0,N) 3=(N,N)
# Arc family on each side (hypothesis, confirmed by Jeong's stencil hash).
TRACE = ((None, "a", "12", "-b"), (None, "8", "24", "-2"), (None, None, "flat24", "flat12"))


def side_of(e):
    (i, j), (k, l) = e
    if i == k and i in (0, N):
        return (1 if i == 0 else 2), j
    if j == l and j in (0, N):
        return (0 if j == 0 else 3), i
    return None


def is_terminal(name, t):
    # Last mesh segment at a fourfold vertex; the '12' arcs start at a cut.
    return t == N - 1 or (t == 0 and name not in ("12", "flat12"))


def tri_split(i, j):
    ll, lr, ur, ul = (i, j), (i + 1, j), (i + 1, j + 1), (i, j + 1)
    if (i, j) in ((0, N - 1), (N - 1, 0)):
        return (ul, ur, lr), (ul, lr, ll)
    return (ll, lr, ur), (ll, ur, ul)


def stencils(d, cg_frac, cm_frac):
    """Exact triangle stencils. cg_frac=cm_frac=None gives Jeong's originals."""
    x = list(map(F, d["knots"]))
    assert len(x) == N + 1 and all(x[i] + x[N - i] == 1 for i in range(N + 1))
    robin = {tuple(k): tuple(map(F, v)) for k, v in d["robin"]}
    caps = [[tuple(map(F, c)) for c in g] for g in d["caps"]]
    b_out = F("0.085")
    cr = F(1893, 10000)
    out = [[], [], []]
    mom = [[F(0)] * 3 for _ in range(3)]
    kmax = F(0)
    aux = iter(d["local_bounds"])
    used = set()
    corners = set()
    for (f, i, j), (_, lo, hi, metrics) in d["cells"]:
        lo, hi = list(map(F, lo)), list(map(F, hi))
        act = [t for t, v in enumerate(lo) if v <= b_out]
        assert len(act) <= 1
        grad = mass = F(0)
        corner = False
        if act:
            a, _, grad, mass = caps[f][act[0]]
            corner = hi[act[0]] < a
            if corner:
                assert (i, j) in ((0, 0), (0, N - 1), (N - 1, 0), (N - 1, N - 1))
                corners.add((f, i, j))
        for vs, (abc, ell, j0, j1) in zip(tri_split(i, j), metrics):
            w, V, ak, ck_ak, h2, ev, er = map(F, next(aux))
            assert w == 1 - grad
            if corner:
                assert V == 0
                mass = F(0)
            else:
                assert V >= mass
            w_old, V_old = w, V
            if cg_frac is not None:
                w = 1 - cg_frac * grad
                V = V - (1 - cm_frac) * mass
            a_, b_, c_ = map(F, abc)
            ell, j0, j1 = F(ell), F(j0), F(j1)
            edges = [tuple(sorted(vs[:t] + vs[t + 1:])) for t in range(3)]
            g = [(x[vs[t - 1][1]] - x[vs[t - 2][1]], x[vs[t - 2][0]] - x[vs[t - 1][0]]) for t in range(3)]
            area = abs(g[0][0] * g[1][1] - g[1][0] * g[0][1]) / 2
            z = [(a_ * p + b_ * q, c_ * q) for p, q in g]
            assert h2 == max(p * p + q * q for p, q in z) / (a_ * c_) ** 2
            K = [[w * ell * (p * r + q * s) / area for r, s in z] for p, q in z]
            m = area * j1 / 3
            neg = F(0)
            for t, e in enumerate(edges):
                minus = plus = F(0)
                sd = side_of(e)
                if sd is not None:
                    q_side, seg = sd
                    name = TRACE[f][q_side]
                    if name and name != "8":
                        if name[0] == "-":
                            name, seg = name[1:], N - 1 - seg
                        if is_terminal(name, seg):
                            assert corner  # skipped arc lies in a cell inside the inner disk
                        else:
                            used.add((name, seg))
                            qlo, _, s0, s1 = robin[name, seg]
                            width = x[seg + 1] - x[seg]
                            minus = max(-qlo, F(0)) * s1 * width
                            plus = max(qlo, F(0)) * s0 * width
                neg += minus
                r = (1 + er) * minus
                K[t][t] += plus - r - m * V * (1 + ev)
                u1, u2 = (t + 1) % 3, (t + 2) % 3
                K[u1][u1] -= r / 3
                K[u2][u2] -= r / 3
                K[u1][u2] += r / 3
                K[u2][u1] += r / 3
            ck = cr**2 * j1 * h2 / ell
            tk = cr * (1 + cr) * h2 / (area * ell)
            assert w_old - (1 + 1 / ev) * V_old * ck - (1 + 1 / er) * neg * tk == ak
            rem = w - (1 + 1 / ev) * V * ck - (1 + 1 / er) * neg * tk
            assert rem >= ak > F("0.3346")
            kmax = max(kmax, ck / rem)
            mid, rad = (j0 + j1) / 2, (j1 - j0) / 2
            out[f].append((edges, K, m, area * mid / 3))
            mom[f][0] += area * j0
            mom[f][1] += area * mid**2 / j0
            mom[f][2] += area * rad**2 / j0
    assert next(aux, None) is None and len(used) == len(robin) == 128
    assert kmax <= F(25511, 10**8)
    return out, mom, kmax, corners


def stencil_hash(data):
    raw = json.dumps(data, separators=(",", ":"), default=str).encode() + b"\n"
    return hashlib.sha256(raw).hexdigest()


def local_matrices(data, lam):
    """Per patch type: exact assembled S = K - lam*M on the 1240 local CR edges."""
    inner = sorted({e for t in data[0] for e in t[0] if side_of(e) is None})
    assert len(inner) == 1160
    index = {e: k for k, e in enumerate(inner)}

    def loc(e):
        if e in index:
            return index[e]
        q, s = side_of(e)
        return 1160 + q * N + s

    res = []
    for f in range(3):
        S, Mm, Fl = {}, {}, [F(0)] * 1240
        for edges, K, m, fl in data[f]:
            ids = [loc(e) for e in edges]
            for a in range(3):
                Fl[ids[a]] += fl
                Mm[ids[a]] = Mm.get(ids[a], F(0)) + m
                for b in range(3):
                    S[ids[a], ids[b]] = S.get((ids[a], ids[b]), F(0)) + K[a][b]
        for k, v in Mm.items():
            S[k, k] = S.get((k, k), F(0)) - lam * v
        rows, cols = zip(*S)
        vals = np.array([float(v) for v in S.values()])
        Sf = sp.csr_matrix((vals, (rows, cols)), shape=(1240, 1240))
        Mf = sp.csr_matrix(
            (np.array([float(v) for v in Mm.values()]), (list(Mm), list(Mm))), shape=(1240, 1240)
        )
        res.append((Sf, Mf, np.array([float(v) for v in Fl])))
    return res, inner


# ---------------------------------------------------------------- B. lift
CEN = [(0, 0, 0), (100, 100, 100), (50, 0, 100), (150, 0, 100),
       (100, 50, 0), (100, 150, 0), (0, 100, 50), (0, 100, 150)]


def tor(a, b):
    return sum(min((p - q) % 200, (q - p) % 200) ** 2 for p, q in zip(a, b)) ** 0.5


def build_space(d, inner):
    pats = d["patches"]
    links = {(tuple(map(tuple, p)), q): (tuple(map(tuple, e)), r) for (p, q), (e, r) in d["oriented_links"]}
    # Label check: the two chambers of every patch are the two nearest centres
    # (in the periodic metric) to its corner centroid.
    for verts, (f, pair) in pats:
        c = []
        for k in range(3):
            r0 = verts[0][k]
            c.append(np.mean([r0 + ((v[k] - r0 + 100) % 200) - 100 for v in verts]))
        dist = sorted(range(8), key=lambda a: tor(c, CEN[a]))
        assert sorted(dist[:2]) == sorted(pair), (verts, pair)
    lp = []  # lifted patches: (f, (lo,hi), lifted corner tuple, base index, copy)
    for k, (verts, (f, pair)) in enumerate(pats):
        x0 = verts[0][0]
        ux = [x0 + ((v[0] - x0 + 100) % 200) - 100 for v in verts]
        assert max(ux) - min(ux) < 90
        cx = sum(ux) / 4
        for s in (0, 200):
            lab = []
            for a in pair:
                dx = ((CEN[a][0] - cx + 100) % 200) - 100
                assert abs(dx) < 90
                X = round(cx + dx + s) % 400
                lab.append(a + 8 * (X // 200))
            corners = tuple(((ux[t] + s) % 400, verts[t][1], verts[t][2]) for t in range(4))
            sides = []
            for q in range(4):
                e, rev = links[tuple(map(tuple, verts)), q]
                i0, i1 = ENDS[q]
                assert (e == (tuple(verts[i1]), tuple(verts[i0]))) if rev else (e == (tuple(verts[i0]), tuple(verts[i1])))
                le = (corners[i1], corners[i0]) if rev else (corners[i0], corners[i1])
                sides.append((le, rev))
            lp.append(dict(f=f, pair=tuple(sorted(lab)), corners=corners, base=k, copy=s // 200, sides=sides))
    # Edges of the complex
    inc = {}
    for pid, P in enumerate(lp):
        for q, (le, rev) in enumerate(P["sides"]):
            inc.setdefault(le, []).append((pid, q, rev))
    for le in inc:
        assert le[::-1] not in inc
    shift = lambda le: tuple(((v[0] + 200) % 400, v[1], v[2]) for v in le)
    kinds = {}
    for le, occ in inc.items():
        ids = sorted({a for pid, _, _ in occ for a in lp[pid]["pair"]})
        pairs = sorted(lp[pid]["pair"] for pid, _, _ in occ)
        if len(occ) == 2:
            assert len(ids) == 2 and pairs == [tuple(ids)] * 2
        else:
            assert len(occ) == 3 and len(ids) == 3 and pairs == list(it.combinations(ids, 2))
        kinds[le] = tuple(ids)
    for le, ids in kinds.items():
        assert kinds[shift(le)] == tuple(sorted((x + 8) % 16 for x in ids))
    # The 16 symmetries used for the test vectors map the lifted complex to itself.
    pos = [((c[0] + 200 * h) % 400, c[1], c[2]) for h in (0, 1) for c in CEN]
    byset = {frozenset(P["corners"]): P for P in lp}
    for s in it.product((1, -1), repeat=3):
        for h in (0, 1):
            act = lambda p: ((s[0] * p[0] + 200 * h) % 400, (s[1] * p[1]) % 200, (s[2] * p[2]) % 200)
            for P in lp:
                Q = byset[frozenset(map(act, P["corners"]))]
                assert Q["f"] == P["f"]
                assert Q["pair"] == tuple(sorted(pos.index(act(pos[a])) for a in P["pair"]))
    n2 = sum(len(o) == 2 for o in inc.values())
    n3 = sum(len(o) == 3 for o in inc.values())
    log("lifted patches", len(lp), "seams", n2, "triple arcs", n3)
    assert (len(lp), n2, n3) == (240, 144, 224)
    # Variables: base patch interiors, base seams, base triples.
    var = {}
    n = 0
    for pid, P in enumerate(lp):
        if P["copy"] == 0:
            var["p", P["base"]] = n
            n += 1160
    for le in sorted(inc):
        if ("e", le) in var or ("e", shift(le)) in var:
            continue
        var["e", le] = n
        n += N if len(inc[le]) == 2 else 2 * N
    log("antiperiodic dimension", n)
    assert n == 145120
    Tl = lambda a: (a + 8) % 16

    def edge_val(le, x, y, c):
        if ("e", le) in var:
            b, sgn = le, 1
        else:
            b, sgn, x, y = shift(le), -1, Tl(x), Tl(y)
        ids = kinds[b]
        base = var["e", b]
        if len(ids) == 2:
            assert {x, y} == set(ids)
            return [(base + c, sgn if (x, y) == ids else -sgn)]
        a1, a2, a3 = ids
        X, Y = base + c, base + N + c
        table = {(a1, a2): [(X, 1)], (a2, a3): [(Y, 1)], (a1, a3): [(X, 1), (Y, 1)]}
        if (x, y) in table:
            return [(v, sgn * s) for v, s in table[x, y]]
        return [(v, -sgn * s) for v, s in table[y, x]]

    # E: rows = 240 patches x 1240 local edges, value of u_{lo,hi} of that patch.
    rows, cols, vals = [], [], []
    for pid, P in enumerate(lp):
        lo, hi = P["pair"]
        r0 = pid * 1240
        if P["copy"] == 0:
            sg = 1
        else:
            tl = (Tl(lo), Tl(hi))
            sg = -1 if tl[0] < tl[1] else 1  # u_{lo,hi} = -u_{Tlo,Thi} on base
        b = var["p", P["base"]]
        rows += range(r0, r0 + 1160)
        cols += range(b, b + 1160)
        vals += [sg] * 1160
        for q, (le, rev) in enumerate(P["sides"]):
            for s in range(N):
                c = N - 1 - s if rev else s
                for v, co in edge_val(le, lo, hi, c):
                    rows.append(r0 + 1160 + q * N + s)
                    cols.append(v)
                    vals.append(co)
    E = sp.csr_matrix((np.array(vals, float), (rows, cols)), shape=(240 * 1240, n))
    # trace constraint check on random fields: at every triple segment sum of cyclic traces 0
    def trace_violations(val):
        """Count seam segments with unequal occurrence values and triple segments violating the trace."""
        bad = [0, 0]
        for le, occ in inc.items():
            for s in range(N):
                got = []  # one entry per occurrence (two occurrences of a seam share their pair)
                for pid, q, rev in occ:
                    idx = N - 1 - s if rev else s
                    got.append((lp[pid]["pair"], val[pid * 1240 + 1160 + q * N + idx]))
                if len(occ) == 2:
                    assert got[0][0] == got[1][0]
                    bad[0] += int(got[0][1] != got[1][1])
                else:
                    a1, a2, a3 = kinds[le]
                    g = dict(got)
                    assert len(g) == 3
                    bad[1] += int(g[a1, a2] + g[a2, a3] - g[a1, a3] != 0)
        return bad

    rng = np.random.default_rng(5)
    xr = rng.integers(-9, 10, n).astype(float)
    val = E @ xr
    nseam = sum(N for occ in inc.values() if len(occ) == 2)
    ntrip = sum(N for occ in inc.values() if len(occ) == 3)
    bad = trace_violations(val)
    log("seam segments checked", nseam, "violations", bad[0], "| triple segments checked", ntrip, "violations", bad[1])
    assert bad == [0, 0]
    # negative controls: change one occurrence of one seam segment / one triple segment
    for want in (2, 3):
        le, occ = next((le, occ) for le, occ in inc.items() if len(occ) == want)
        pid, q, rev = occ[0]
        bv = val.copy()
        bv[pid * 1240 + 1160 + q * N + (N - 1 if rev else 0)] += 1
        bb = trace_violations(bv)
        log(f"control: one perturbed {'seam' if want == 2 else 'triple'} occurrence -> violations", bb)
        assert bb[want - 2] == 1
    # antiperiodicity check on patch interiors: u_{Ta,Tb}(Tx) = -u_{ab}(x)
    for pid, P in enumerate(lp):
        if P["copy"] == 1:
            continue
        mate = [k for k, Q in enumerate(lp) if Q["base"] == P["base"] and Q["copy"] == 1][0]
        lo, hi = P["pair"]
        tl = (Tl(lo), Tl(hi))
        s = -1 if tl[0] < tl[1] else 1
        assert np.array_equal(val[mate * 1240: mate * 1240 + 1240], s * val[pid * 1240: pid * 1240 + 1240])
    # terminal classification consistent on the three sheets of each segment
    cls_count = {}
    for le, occ in inc.items():
        if len(occ) != 3:
            continue
        for s in range(N):
            kinds_s = set()
            for pid, q, rev in occ:
                name = TRACE[lp[pid]["f"]][q]
                idx = N - 1 - s if rev else s
                if name.startswith("-"):
                    name, idx = name[1:], N - 1 - idx
                kinds_s.add("axis" if name == "8" else ("terminal" if is_terminal(name, idx) else "regular"))
            assert len(kinds_s) == 1, (le, s, kinds_s)
            k = kinds_s.pop()
            cls_count[k] = cls_count.get(k, 0) + 1
    log("triple segment classes", cls_count)
    return lp, E, n


def group_tests():
    """Antiphase pressure test vectors per reflection character (own derivation)."""
    pos = [((c[0] + 200 * h) % 400, c[1], c[2]) for h in (0, 1) for c in CEN]
    G = [(s, h) for s in it.product((1, -1), repeat=3) for h in (0, 1)]

    def act(g, p):
        s, h = g
        return ((s[0] * p[0] + 200 * h) % 400, (s[1] * p[1]) % 200, (s[2] * p[2]) % 200)

    perm = {g: [pos.index(act(g, p)) for p in pos] for g in G}
    blocks = {}
    for sig in it.product((1, -1), repeat=3):
        chi = {g: (-1) ** g[1] * int(np.prod([t for t, z in zip(sig, g[0]) if z == -1])) for g in G}
        vecs = []
        for a in range(16):
            v = np.zeros(16)
            for g in G:
                v[perm[g][a]] += chi[g]
            if np.any(v):
                v = v / np.max(np.abs(v))
                if not any(np.allclose(v, w) or np.allclose(v, -w) for w in vecs):
                    vecs.append(v)
        blocks[sig] = vecs
    return blocks


# ---------------------------------------------------------------- C/D. algebra
def assemble(lp, E, n, locs, tests, P_pen, mom):
    blocks = [locs[p["f"]][0] for p in lp]
    S = sp.block_diag(blocks, format="csr")
    absS = sp.block_diag([abs(b) for b in blocks], format="csr")
    K = (E.T @ S @ E).tocsr()
    absK = (abs(E).T @ absS @ abs(E)).tocsr()
    Mb = sp.block_diag([locs[p["f"]][1] for p in lp], format="csr")
    M = (E.T @ Mb @ E).tocsr()
    flux = np.concatenate([locs[p["f"]][2] for p in lp])
    W, absW, A, Gam, Dv = [], [], [], [], []
    for p in tests:
        ws = [int(p[P["pair"][0]] - p[P["pair"][1]]) for P in lp]
        wrow = np.repeat(ws, 1240).astype(float)
        W.append(E.T @ (wrow * flux))
        absW.append(abs(E).T @ (np.abs(wrow) * flux))
        Ap = sum(w * w * mom[P["f"]][0] for w, P in zip(ws, lp))  # exact Fraction
        Gp = sum(w * w * mom[P["f"]][1] for w, P in zip(ws, lp))
        Dp = sum(w * w * mom[P["f"]][2] for w, P in zip(ws, lp))
        A.append(Ap)
        Gam.append(Gp / Ap)
        Dv.append(Dp / Ap)
    W = np.array(W).T if tests else np.zeros((n, 0))
    absW = np.array(absW).T if tests else np.zeros((n, 0))
    return K, absK, M, W, absW, A, Gam, Dv


def augmented(K, W, A, P_pen):
    Ws = sp.csr_matrix(W)
    return sp.bmat([[K, Ws], [Ws.T, sp.diags([float(-a / P_pen) for a in A])]], format="csc")


def lowest_eigs(K, M, W, A, P_pen, sigma, k=6):
    n = K.shape[0]
    r = W.shape[1]
    Bs = augmented((K - sigma * M).tocsr(), W, A, P_pen) if r else (K - sigma * M).tocsc()
    lu = sla.splu(Bs, permc_spec="MMD_AT_PLUS_A")
    Ainv = np.array([float(P_pen / a) for a in A])

    def opinv(b):
        return lu.solve(np.concatenate([b, np.zeros(r)]))[:n]

    def amul(x):
        return K @ x + W @ (Ainv * (W.T @ x))

    Aop = sla.LinearOperator((n, n), matvec=amul, dtype=float)
    Op = sla.LinearOperator((n, n), matvec=opinv, dtype=float)
    vals = sla.eigsh(Aop, k=k, M=M, sigma=sigma, OPinv=Op, which="LM", return_eigenvectors=False, tol=1e-10)
    return np.sort(vals)


def certify(B, absB, r, delta, scale):
    """Rigorous: n_-(B_exact) <= n_-(D) if Gershgorin bound on residual < delta.
    B is first congruence-scaled by an exact power-of-two diagonal (inertia kept)."""
    n = B.shape[0]
    Sd = sp.diags(scale)
    B = (Sd @ B @ Sd).tocsc()
    absB = (Sd @ absB @ Sd).tocsr()
    # Ordering: MMD on the field block, augmented rows last.
    nf = n - r
    lu0 = sla.splu(B[:nf, :nf].tocsc(), permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.0,
                   options={"SymmetricMode": True})
    order = np.concatenate([np.argsort(lu0.perm_c), np.arange(nf, n)])
    del lu0
    Pm = sp.csr_matrix((np.ones(n), (np.arange(n), order)), shape=(n, n))
    Bp = (Pm @ B @ Pm.T).tocsc()
    absBp = (Pm @ absB @ Pm.T).tocsr()
    lu = sla.splu(Bp - delta * sp.eye(n, format="csc"), permc_spec="NATURAL", diag_pivot_thresh=0.0,
                  options={"SymmetricMode": True, "Equil": False})
    assert np.array_equal(lu.perm_r, np.arange(n)) and np.array_equal(lu.perm_c, np.arange(n))
    L = lu.L.tocsr()
    D = lu.U.diagonal().copy()
    del lu
    assert np.all(L.diagonal() == 1.0) and sp.triu(L, 1).nnz == 0 and np.all(D != 0)
    neg = int(np.sum(D < 0))
    log("nnz(L)", L.nnz, "negative pivots", neg)
    m_i = np.diff(L.indptr)  # terms in any entry of row i of L D L^T <= nnz(row i)
    m = int(m_i.max())
    absL = abs(L)
    LDLabs = absL @ (np.abs(D) * (absL.T @ np.ones(n)))  # (|L||D||L^T|) 1
    LT = L.T.tocsc()
    LD = (L @ sp.diags(D)).tocsr()
    rowsum = np.zeros(n)
    Bp = Bp.tocsr()
    step = 4000
    for s0 in range(0, n, step):
        s1 = min(n, s0 + step)
        R = Bp[s0:s1] - delta * sp.eye(n, format="csr")[s0:s1] - LD[s0:s1] @ LT
        rowsum[s0:s1] = np.asarray(abs(R).sum(axis=1)).ravel()
    nB = int(np.diff(absBp.indptr).max())
    eps_B = gamma(64) + 2 * U  # stencil rounding + E^T S E sums (<=64 terms, checked below)
    eps_L = (m_i + 3) * U / (1 - (m_i + 3) * U)
    absBrow = np.asarray(absBp.sum(axis=1)).ravel()
    bound = (rowsum * (1 + 4 * U) + (eps_B + 4 * U) * absBrow + (eps_L + 4 * U) * LDLabs + 4 * U * delta) * (1 + 1e-9)
    margin = delta - bound.max()
    log("max row nnz L", m, "max row nnz B", nB, "max |R^| row", rowsum.max(),
        "max rounding term", ((eps_B + 4 * U) * absBrow + eps_L * LDLabs).max(), "margin", margin)
    return neg, margin, m


def main(path, mode, lam_override=None, noeig=False):
    print("Python", sys.version.split()[0], "NumPy", np.__version__, "SciPy", scipy.__version__)
    raw = open(path, "rb").read()
    assert hashlib.sha256(raw).hexdigest() == SHA
    d = json.loads(raw)
    old, mom, k_old, corners = stencils(d, None, None)
    h = stencil_hash(old)
    log("Jeong stencil hash reproduced:", h == d["local_matrices_sha256"], h[:16], "corner cells", len(corners))
    assert h == d["local_matrices_sha256"]
    if mode == "extra":
        P_pen, lam, cg, cm = 6, F("0.10"), F("0.582"), F("0.582")
    else:
        P_pen, lam, cg, cm = 6, F("0.18"), F("0.60"), F("0.48")
    new, _, k_new, _ = stencils(d, cg, cm)
    log("interpolation defect k old/new", float(k_old), float(k_new))
    use = old if mode == "old" else new
    locs0, inner = local_matrices(use, F(0))
    locsL, _ = local_matrices(use, lam)
    lp, E, n = build_space(d, inner)
    # every column of E has few entries -> number of terms per entry of E^T S E bounded
    colcnt = np.diff(E.tocsc().indptr).max()
    log("max patch-rows per variable", colcnt)
    blocks = group_tests()
    tests = []
    for sig, vecs in blocks.items():
        tests += vecs
    log("test vectors per block", {"".join("+-"[s < 0] for s in k): len(v) for k, v in blocks.items()})
    assert len(tests) == 8
    assert colcnt <= 30
    K0, _, M, W, absW, A, Gam, Dv = assemble(lp, E, n, locs0, tests, P_pen, mom)
    flux16 = []
    for a in range(16):
        e = np.zeros(16); e[a] = 1
        wrow = np.repeat([e[P["pair"][0]] - e[P["pair"][1]] for P in lp], 1240)
        flux16.append(E.T @ (wrow * np.concatenate([locs0[P["f"]][2] for P in lp])))
    C = np.array(flux16)
    sv = np.linalg.svd(C @ C.T, compute_uv=False)
    log("singular values of C C^T (antiperiodic flux rank)", np.sum(sv > 1e-12 * sv[0]))
    i0 = 0
    for sig, vecs in blocks.items():
        r = len(vecs)
        lab = "".join("+-"[s < 0] for s in sig)
        g, dv = sum(Gam[i0:i0 + r], F(0)), sum(Dv[i0:i0 + r], F(0))
        assert g <= F("3.17") and dv <= F("0.00255")
        log(f"block {lab}: r={r} Gamma={float(g):.10f} Dv={float(dv):.10f}")
        i0 += r
    log("symmetry |K-K^T|max", abs(K0 - K0.T).max())
    if mode == "quick":
        return
    if not noeig:
        ev = lowest_eigs(K0, M, W, A, P_pen, sigma=-3.0 if mode == "old" else -1.0, k=6)
        log("lowest eigenvalues of (K_h + P sum c_p^2, M_h):", ev)
        ev_free = lowest_eigs(K0, M, W[:, :0], [], P_pen, sigma=-3.0, k=6)
        log("same without flux penalty:", ev_free)
    if lam_override is not None:
        lam = lam_override
        locsL, _ = local_matrices(use, lam)
    # rigorous inertia at lam
    KL, absK, _, _, _, _, _, _ = assemble(lp, E, n, locsL, tests, P_pen, mom)
    B = augmented(KL, W, A, P_pen)
    absB = sp.bmat([[absK, sp.csr_matrix(absW)], [sp.csr_matrix(absW).T,
                    sp.diags([float(a / P_pen) for a in A])]], format="csr")
    # exact power-of-two congruence scaling ~ M_ii^(-1/2), A_p/P^(-1/2)
    dg = np.concatenate([M.diagonal(), [float(a / P_pen) for a in A]])
    assert np.all(dg > 0)
    scale = np.ldexp(1.0, -np.round(np.log2(dg) / 2).astype(int))
    for delta in (2.0**-10, 2.0**-12, 2.0**-8, 2.0**-14):
        neg, margin, m = certify(B, absB, len(tests), delta, scale)
        log(f"delta=2^{int(np.log2(delta))}: n_-(D)={neg}, r=8, margin={margin:.4e}")
        if neg <= 8 and margin > 0:
            print("PASS rigorous (float a-priori bound): n_-(B) <=", neg, "<= 8 at lambda", float(lam))
            break
    else:
        print("NO CERTIFICATE at lambda", float(lam), "mode", mode)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else "main",
         F(sys.argv[3]) if len(sys.argv) > 3 and sys.argv[3] != "-" else None,
         len(sys.argv) > 4 and sys.argv[4] == "noeig")
