#!/usr/bin/env python3
"""Independent check of qsl-open-audit (open 4x4 J1-J2 Heisenberg).

Written by Claude Opus 5.5 for GavinNull, CC BY 4.0.  Does not import or read
other authors' programs.  Inputs: bonds_4x4.csv and corr_4x4.csv of
qsl-ed-2x2-4x4-open (public), used only for comparison.

usage: python3 core.py bonds_4x4.csv corr_4x4.csv [g ...]   (g in 0 0.50 0.55)

Steps per g:
  1. float ED (M=0,1,2) -> E0, gaps, S(q), correlations, D4 labels;
  2. rigorous: exactly one M=0 level below c (mx,my,flip blocks, Cholesky with
     an exact integer residual), Rayleigh quotient / variance of an integer
     vector -> sin(theta);
  3. exact integer Gram sums -> D (42 and 120 pairs), F (42), with error bars;
  4. interval inverse -> rank 41 / 103 lower bounds, G, R and the constants
     M_G, d_G, M_R, d_R; then the bound chain of proof.md sec. 5, re-derived;
  5. controls.
"""
import os
for _k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_k, "1")
import sys, csv, json, math, time
from fractions import Fraction as Fr
from decimal import Decimal
import numpy as np
import scipy.sparse as sp
import scipy.linalg as sla
from scipy.sparse.linalg import eigsh

L, N = 4, 16
def xy(i): return (i % L, i // L)
PAIRS = [(i, j) for i in range(N) for j in range(i + 1, N)]
def d2(p):
    (a, b), (c, d) = xy(p[0]), xy(p[1]); return (a - c) ** 2 + (b - d) ** 2
EDGES = [p for p in PAIRS if d2(p) == 1]
DIAGS = [p for p in PAIRS if d2(p) == 2]
BONDS = EDGES + DIAGS
assert len(EDGES) == 24 and len(DIAGS) == 18
AINT = {"0": 0, "0.50": 10, "0.55": 11}           # 20*g
CUT = {"0": Fr(-89, 10), "0.50": Fr(-71, 10), "0.55": Fr(-71, 10)}
def site(x, y): return x + L * y
MX = [site(L - 1 - xy(i)[0], xy(i)[1]) for i in range(N)]
MY = [site(xy(i)[0], L - 1 - xy(i)[1]) for i in range(N)]
MD = [site(xy(i)[1], xy(i)[0]) for i in range(N)]
C4 = [site(L - 1 - xy(i)[1], xy(i)[0]) for i in range(N)]

def apply_sites(st, pi):
    out = np.zeros_like(st)
    for i in range(N):
        out |= ((st >> i) & 1) << pi[i]
    return out

class Sector:
    def __init__(self, nup):
        self.st = np.array([s for s in range(1 << N) if bin(s).count("1") == nup], dtype=np.int64)
        self.n = len(self.st)
        self.perm = {}
        for (i, j) in PAIRS:
            m = (1 << i) | (1 << j)
            bi, bj = (self.st >> i) & 1, (self.st >> j) & 1
            t = np.where(bi != bj, self.st ^ m, self.st)
            self.perm[(i, j)] = np.searchsorted(self.st, t)
        ar = np.arange(self.n)
        self.P = {b: sp.csr_matrix((np.ones(self.n, dtype=np.int64), (ar, self.perm[b])),
                                   shape=(self.n, self.n)) for b in BONDS}
    def idx(self, t):
        k = np.searchsorted(self.st, t); assert np.all(self.st[k] == t); return k
    def Hfloat(self, J):
        M = sp.csr_matrix((self.n, self.n))
        for w, b in zip(J, BONDS):
            if w: M = M + (w / 2.0) * self.P[b].astype(float)
        return (M - (sum(J) / 4.0) * sp.identity(self.n, format="csr")).tocsr()
    def H80(self, a):            # 80 H = sum a_b (2 P_b - 1), integer
        M = sp.csr_matrix((self.n, self.n), dtype=np.int64)
        for w, b in zip(a, BONDS):
            if w: M = M + (2 * w) * self.P[b]
        return (M - sum(a) * sp.identity(self.n, dtype=np.int64, format="csr")).tocsr()
    def expP(self, v, p): return float(v @ v[self.perm[p]])
    def expU(self, v, pi):
        k = self.idx(apply_sites(self.st, pi)); return float(v @ v[k])

def weights(g): return [1.0] * 24 + [float(g)] * 18
def aint(g): return [20] * 24 + [AINT[g]] * 18

def low(H, k, v0=None):
    w, V = eigsh(H, k=k, which="SA", tol=0, v0=v0, ncv=max(2 * k + 1, 30))
    o = np.argsort(w); return w[o], V[:, o]

def S2(sec, v): return sum(sec.expP(v, p) for p in PAIRS) - 48.0

# ---------- exact integer Gram via float64-exact limbs ----------
LB = 19; MASK = (1 << LB) - 1
def limbs(X):
    sg = np.where(X < 0, -1, 1).astype(np.int64)
    A = np.abs(X)
    mx = max(int(a) for a in A.ravel())
    nl = max(1, -(-mx.bit_length() // LB))
    return [(((A >> (LB * i)) & MASK).astype(np.int64) * sg).astype(np.float64) for i in range(nl)]
def exact_gram(X, Y):
    """X (m,n), Y (k,n) object arrays of Python ints -> exact X Y^T (object)."""
    assert X.shape[1] < (1 << 14)
    lx, ly = limbs(X), limbs(Y)
    res = np.zeros((X.shape[0], Y.shape[0]), dtype=object); res[...] = 0
    for i, a in enumerate(lx):
        for j, b in enumerate(ly):
            P = a @ b.T                                  # every partial sum < 2^52
            res = res + (np.rint(P).astype(np.int64).astype(object) * (1 << (LB * (i + j))))
    return res
def _selftest():
    rng = np.random.default_rng(1)
    X = np.array([[int(x) for x in r] for r in rng.integers(-2**62, 2**62, (3, 50))], dtype=object)
    X = X * (1 << 5)
    Y = np.array([[int(x) for x in r] for r in rng.integers(-2**62, 2**62, (4, 50))], dtype=object)
    E = exact_gram(X, Y)
    for i in range(3):
        for j in range(4):
            assert E[i, j] == sum(int(X[i, t]) * int(Y[j, t]) for t in range(50))
_selftest()

def fr_up_sqrt(x, den=10**15):        # upper bound of sqrt(x), x Fraction >= 0
    num = math.isqrt(math.ceil(x * den * den)) + 1
    return Fr(num, den)
def obj(a): return np.array([int(t) for t in a], dtype=object)

# ---------- PD certificate for an integer symmetric matrix ----------
def pd_certificate(M, perturb=False):
    """M: int64/object symmetric matrix with |entries| < 2^53. Returns (ok, info)."""
    Mf = np.array(M, dtype=np.float64)
    m = Mf.shape[0]
    lam = sla.eigh(Mf, eigvals_only=True, subset_by_index=[0, 0])[0]
    if not lam > 0:
        return False, f"lambda_min estimate {lam:.4g} <= 0"
    sig = lam / 2
    try:
        Lf = np.linalg.cholesky(Mf - sig * np.eye(m))
    except np.linalg.LinAlgError:
        return False, "cholesky failed"
    p = int(math.floor(39 - math.log2(np.abs(Lf).max())))
    Li = np.rint(Lf * 2.0 ** p).astype(np.int64)
    if perturb:
        Li[m - 1, 0] += Li[0, 0] // 4
    assert np.all(np.triu(Li, 1) == 0) and np.abs(Li).max() < 2 ** 39
    hi = Li >> 20; lo = Li - (hi << 20)
    hf, lf = hi.astype(np.float64), lo.astype(np.float64)
    def ex(a, b): return np.rint(a @ b.T).astype(np.int64).astype(object)
    hl = ex(hf, lf)
    LL = ex(hf, hf) * (1 << 40) + (hl + hl.T) * (1 << 20) + ex(lf, lf)
    T = np.array(M, dtype=object) * (1 << (2 * p)) - LL
    diag = np.array([T[i, i] for i in range(m)], dtype=object)
    off = np.abs(T).sum(axis=1) - np.abs(diag)
    margin = diag - off
    ok = all(int(d) > 0 for d in diag) and all(int(x) > 0 for x in margin)
    return ok, f"m={m} p={p} min(diag-offdiag)/2^2p={float(min(margin)) / 2**(2*p):.4g} lam/2={sig:.4g}"

def sym_blocks(sec):
    imgs = {}
    for sx in (0, 1):
        for sy in (0, 1):
            for f in (0, 1):
                s = sec.st
                if sx: s = apply_sites(s, MX)
                if sy: s = apply_sites(s, MY)
                if f: s = s ^ 0xFFFF
                imgs[(sx, sy, f)] = sec.idx(s)
    rep = np.min(np.stack(list(imgs.values())), axis=0)
    reps = np.nonzero(rep == np.arange(sec.n))[0]
    blocks = {}
    for cx in (1, -1):
        for cy in (1, -1):
            for cf in (1, -1):
                rows, cols, data = [], [], []
                for (sx, sy, f), im in imgs.items():
                    rows.append(im[reps]); cols.append(np.arange(len(reps)))
                    data.append(np.full(len(reps), (cx ** sx) * (cy ** sy) * (cf ** f), dtype=np.int64))
                Q = sp.coo_matrix((np.concatenate(data), (np.concatenate(rows), np.concatenate(cols))),
                                  shape=(sec.n, len(reps))).tocsc()
                Q.sum_duplicates(); Q.eliminate_zeros()
                keep = np.nonzero(np.diff(Q.indptr))[0]
                Q = Q[:, keep]
                mxabs = np.asarray(abs(Q).max(axis=0).todense()).ravel()
                Q = Q.tocsc(); Q.sort_indices()
                Q.data = Q.data // np.repeat(mxabs, np.diff(Q.indptr))
                assert set(np.unique(Q.data)) <= {-1, 1}
                blocks[(cx, cy, cf)] = Q
    return blocks

def bound_chain(eps, kappa, MG, dG, MR, dR, gamma, tighten=True):
    """proof.md sec. 5 chain, all in Fractions; returns (T, maxdev) upper bounds."""
    h = eps
    def solve(h):
        a = 1 - h * MG; assert a > 0
        bq = h * MR + kappa * MG; cq = kappa * MR
        disc = bq * bq + 4 * a * cq
        return (bq + fr_up_sqrt(disc)) / (2 * a)
    T = solve(h)
    if tighten and kappa == 0:
        for _ in range(3):
            h = eps * (gamma + 2 * T) / (2 * gamma + 2 * T)
            T = solve(h)
    dev = fr_up_sqrt((h * T + kappa) * (dR + T * dG))
    return T, dev

def main():
    bonds_csv, corr_csv = sys.argv[1], sys.argv[2]
    gl = sys.argv[3:] or ["0", "0.50", "0.55"]
    csvb, csvc = {}, {}
    with open(bonds_csv, newline="") as f:
        for r in csv.DictReader(f):
            csvb[(r["g"], int(r["i"]), int(r["j"]))] = Fr(Decimal(r["SiSj"]))
    with open(corr_csv, newline="") as f:
        for r in csv.DictReader(f):
            csvc[(r["g"], int(r["i"]), int(r["j"]))] = Fr(Decimal(r["SiSj"]))
    gkey = {"0": "0.00", "0.50": "0.50", "0.55": "0.55"}
    t0 = time.time()
    S0, S1, S2s = Sector(8), Sector(9), Sector(10)
    print("dims", S0.n, S1.n, S2s.n)
    # structural invariance of the bond list
    for pi in (MX, MY, MD):
        for lst in (EDGES, DIAGS):
            assert {tuple(sorted((pi[i], pi[j]))) for i, j in lst} == set(lst)
    out = {}
    for g in gl:
        print(f"===== g={g}  ({time.time()-t0:.0f}s)")
        J = weights(g); a = aint(g); W = sum(J); U = sum(a)
        H0 = S0.Hfloat(J)
        w0, V0 = low(H0, 16)
        Ss = [S2(S0, V0[:, k]) for k in range(16)]
        psi = V0[:, 0] * np.sign(V0[:, 0].sum())
        E0 = w0[0]
        e1 = low(S1.Hfloat(J), 2)[0]; e2 = low(S2s.Hfloat(J), 1)[0]
        sing = [w0[k] for k in range(16) if abs(Ss[k]) < 1e-6]
        def labels(v):
            return dict(C4=S0.expU(v, C4), sx=S0.expU(v, MX), sd=S0.expU(v, MD))
        ks = [k for k in range(16) if abs(Ss[k]) < 1e-6][1]
        kt = [k for k in range(16) if abs(Ss[k] - 2) < 1e-6][0]
        C = {p: S0.expP(psi, p) / 2 - 0.25 for p in PAIRS}
        def Sq(qx, qy):
            s = N * 0.75
            for (i, j), c in C.items():
                (x1, y1), (x2, y2) = xy(i), xy(j)
                s += 2 * math.cos(qx * (x1 - x2) + qy * (y1 - y2)) * c
            return s / N
        res = dict(E0=E0, E0N=E0 / N, Spp=Sq(math.pi, math.pi), m2=Sq(math.pi, math.pi) / N,
                   Sp0=Sq(math.pi, 0), S0p=Sq(0, math.pi), S00=Sq(0, 0),
                   gap_t=e1[0] - E0, gap_s=sing[1] - E0, gap_2=e2[0] - E0,
                   E1_M0=w0[1], S_low=[round(s, 6) for s in Ss[:6]],
                   lab_singlet1=labels(V0[:, ks]), lab_triplet=labels(V0[:, kt]),
                   resid=float(np.linalg.norm(H0 @ psi - E0 * psi)))
        res["csv_bond_maxdiff"] = max(abs(C[b] - float(csvb[(gkey[g],) + b])) for b in BONDS)
        res["csv_pair_maxdiff"] = max(abs(C[p] - float(csvc[(gkey[g],) + p])) for p in PAIRS)
        print(json.dumps(res, indent=1))

        # ---- rigorous: one level below c in M=0 ----
        c = CUT[g]; c80 = int(80 * c)
        Hi = S0.H80(a)
        assert np.all((Hi - Hi.T).data == 0)
        blocks = sym_blocks(S0)
        Qall = sp.hstack(list(blocks.values())).tocsc()
        assert Qall.shape[1] == S0.n
        Gm = (Qall.T @ Qall).tocoo()
        assert np.all(Gm.row == Gm.col)                      # orthogonal columns -> basis
        X = (Qall.T @ (Hi @ Qall)).tocoo()
        lab = np.concatenate([np.full(Q.shape[1], k) for k, Q in enumerate(blocks.values())])
        assert np.all(lab[X.row[X.data != 0]] == lab[X.col[X.data != 0]])   # block diagonal, exact
        Hc = (Hi - c80 * sp.identity(S0.n, dtype=np.int64, format="csr")).tocsr()
        beta = math.sqrt(80 * (w0[1] - E0)); kz = 10
        cert = {}
        for key, Q in blocks.items():
            A = (Q.T @ (Hc @ Q)).toarray().astype(np.int64)
            if key == (1, 1, 1):
                z = np.rint((1 << kz) * beta * (Q.T @ psi)).astype(np.int64)
                Mt = A.astype(object) * (1 << (2 * kz)) + np.outer(z.astype(object), z.astype(object))
                assert max(abs(int(t)) for t in Mt.ravel()) < 2 ** 53
                ok, info = pd_certificate(Mt)
                if g == "0.50":   # negative controls
                    okz, iz = pd_certificate(A)
                    okp, ip = pd_certificate(Mt, perturb=True)
                    print("  NEG z=0 on trivial block:", okz, iz)
                    print("  NEG perturbed Cholesky factor:", okp, ip)
                    assert not okz and not okp
            else:
                ok, info = pd_certificate(A)
            cert[str(key)] = ok
            print("  block", key, ok, info)
        assert all(cert.values())
        if g == "0.50":
            cb = int(80 * Fr(-69, 10))   # above E1 = -6.9558: must fail
            Hb = (Hi - cb * sp.identity(S0.n, dtype=np.int64, format="csr")).tocsr()
            Q = blocks[(-1, -1, -1)]
            okb, ib = pd_certificate((Q.T @ (Hb @ Q)).toarray().astype(np.int64))
            print("  NEG c=-6.9 on (-,-,-) block:", okb, ib); assert not okb
        # integer trial vector
        def H80v(x):
            o = -U * x
            for w, b in zip(a, BONDS):
                if w: o = o + (2 * w) * x[S0.perm[b]]
            return o
        # one refinement step: exact residual of round(2^56 psi), float MINRES correction
        v1 = obj(np.rint(psi * 2.0 ** 56)); hv1 = H80v(v1)
        n1 = int(np.dot(v1, v1)); x1 = int(np.dot(v1, hv1))
        den = 80 * n1 * 2 ** 56
        r = np.array([int(t) / den for t in (hv1 * n1 - x1 * v1)])
        r -= (psi @ r) * psi
        from scipy.sparse.linalg import minres
        try:
            dl, info = minres(H0 - E0 * sp.identity(S0.n, format="csr"), -r, rtol=1e-13, maxiter=5000)
        except TypeError:
            dl, info = minres(H0 - E0 * sp.identity(S0.n, format="csr"), -r, tol=1e-13, maxiter=5000)
        dl -= (psi @ dl) * psi
        v = v1 * (1 << 34) + obj(np.rint(dl * 2.0 ** 90))
        hv = H80v(v)
        n = int(np.dot(v, v)); x = int(np.dot(v, hv)); y = int(np.dot(hv, hv))
        rho = Fr(x, 80 * n); var = Fr(y, 6400 * n) - rho * rho
        assert rho < c
        gam = c - rho
        s2 = var / gam ** 2; s = fr_up_sqrt(s2, 10**45)
        dE = var / gam
        print(f"  rho={float(rho):.13f} gamma=c-rho={float(gam):.6f} sin(theta)<={float(s):.3e} rho-E0<={float(dE):.2e}")
        # exact moments
        tb = np.array([2 * v[S0.perm[p]] - v for p in PAIRS], dtype=object)       # 4 B_p v
        tv = exact_gram(tb, v.reshape(1, -1)).ravel()                               # <4B v, v>
        Cx = {p: Fr(int(tv[k]), 4 * n) for k, p in enumerate(PAIRS)}               # exact C in psi_hat
        S2val = 12 + 2 * sum(Cx.values())
        assert abs(S2val) + 240 * s < 1      # S(S+1)<1 -> singlet, unique in full space
        cerr = Fr(3, 2) * s
        mb = max(abs(Cx[b] - csvb[(gkey[g],) + b]) for b in BONDS)
        mp = max(abs(Cx[p] - csvc[(gkey[g],) + p]) for p in PAIRS)
        print(f"  |C_true - CSV| <= bonds {float(mb + cerr):.3e}, pairs {float(mp + cerr):.3e}")
        G120 = exact_gram(tb, tb)                                                   # 16 <B v,B v>
        idx = {p: k for k, p in enumerate(PAIRS)}
        bi = [idx[b] for b in BONDS]
        def Dx(k, l): return Fr(int(G120[k, l]), 16 * n) - Cx[PAIRS[k]] * Cx[PAIRS[l]]
        D120 = np.array([[float(Dx(k, l)) for l in range(120)] for k in range(120)])
        D42 = D120[np.ix_(bi, bi)]
        dD = Fr(9, 2) * s + Fr(9, 4) * s * s + Fr(1, 2**52)
        # F: <w_b|(H-rho)|w_d>
        t42 = tb[bi]
        h42 = np.array([H80v(t) for t in t42], dtype=object)                       # 80 H 4B v
        THT = exact_gram(t42, h42)                                                  # 16*80 <Bv|H|Bv>
        tHv = exact_gram(t42, hv.reshape(1, -1)).ravel()                            # 4*80 <Bv|H|v>
        Cb = [Cx[b] for b in BONDS]
        F42 = np.zeros((42, 42))
        for k in range(42):
            for l in range(42):
                BHB = Fr(int(THT[k, l]), 1280 * n); BHv_k = Fr(int(tHv[k]), 320 * n); BHv_l = Fr(int(tHv[l]), 320 * n)
                vHv = Fr(x, 80 * n); BB = Fr(int(G120[bi[k], bi[l]]), 16 * n)
                val = (BHB - Cb[l] * BHv_k - Cb[k] * BHv_l + Cb[k] * Cb[l] * vHv
                       - rho * (BB - Cb[k] * Cb[l]))
                F42[k, l] = float(val)
        dF = Fr(9, 2) * s * Fr(W).limit_denominator(1000) + 2 * dE + Fr(1, 2**44)   # + float rounding of |F|<=2.25W
        F42 = (F42 + F42.T) / 2
        Jv = np.array(J)
        print(f"  |D J|_inf={np.abs(D42 @ Jv).max():.2e}  eig(D42)[:3]={np.linalg.eigvalsh(D42)[:3]}")
        # interval inverse helpers
        def inv_bound(Af, dA):
            m = Af.shape[0]
            Z = np.linalg.inv(Af); Z = (Z + Z.T) / 2
            Zq = [[Fr(t) for t in r] for r in Z]; Aq = [[Fr(t) for t in r] for r in Af]
            Zn = max(sum(abs(t) for t in r) for r in Zq)
            R = 0
            for i in range(m):
                row = 0
                for j in range(m):
                    e = sum(Zq[i][k] * Aq[k][j] for k in range(m)) - (1 if i == j else 0)
                    row += abs(e)
                R = max(R, row)
            q = R + Zn * m * dA
            return Z, Zq, Zn, q
        # rank 41: exact A = D42 + 11^T (common denominator 16 n^2), one exact Newton step
        n2 = 16 * n * n
        Aint = np.array([[int(G120[bi[k], bi[l]]) * n - int(tv[bi[k]]) * int(tv[bi[l]]) + n2
                          for l in range(42)] for k in range(42)], dtype=object)   # = n2 * A
        Z = np.linalg.inv(D42 + 1.0); Z = (Z + Z.T) / 2
        Z0 = np.array([[int(t) for t in r] for r in np.rint(Z * 2.0 ** 60)], dtype=object)
        E = n2 * (1 << 60) * np.eye(42, dtype=np.int64).astype(object) - Aint.dot(Z0)
        num = Z0.dot(E); dd = (1 << 40) * n2
        Z3 = Z0 * (1 << 20) + np.array([[(int(t) + dd // 2) // dd for t in r] for r in num], dtype=object)
        Rm = (1 << 80) * n2 * np.eye(42, dtype=np.int64).astype(object) - Z3.dot(Aint)
        Zq = [[Fr(int(t), 1 << 80) for t in r] for r in Z3]
        Zn = max(sum(abs(t) for t in r) for r in Zq)
        dDx = Fr(9, 2) * s + Fr(9, 4) * s * s          # exact D of psi_hat vs true D
        q = Fr(max(sum(abs(int(t)) for t in r) for r in Rm), (1 << 80) * n2) + Zn * 42 * dDx
        assert q < 1
        eA = Zn * q / (1 - q)
        # rank 103: kernel candidates J (on bonds) and 16 site-incidence vectors
        K = np.zeros((120, 17))
        for k, b in enumerate(BONDS): K[idx[b], 0] = J[k]
        for k, (i, j) in enumerate(PAIRS): K[k, 1 + i] = 1; K[k, 1 + j] = 1
        kres = np.abs(D120 @ K).max()
        A120 = D120 + K @ K.T
        _, _, _, q120 = inv_bound(A120, dD + Fr(1, 2**50))
        print(f"  rank42: q={float(q):.3e}<1 -> rank>=41; DJ=0 exact -> rank=41.  "
              f"rank120: q={float(q120):.3e}  |D120 K|max={kres:.1e}")
        assert q120 < 1
        # G, R constants
        JJ = [[Fr(J[i]).limit_denominator(100) * Fr(J[j]).limit_denominator(100) / Fr(W).limit_denominator(1000) ** 2
               for j in range(42)] for i in range(42)]
        G0 = [[Zq[i][j] - JJ[i][j] for j in range(42)] for i in range(42)]
        Fq = [[Fr(t) for t in r] for r in F42]
        G0F = [[sum(G0[i][k] * Fq[k][j] for k in range(42)) for j in range(42)] for i in range(42)]
        R0 = [[sum(G0F[i][k] * G0[k][j] for k in range(42)) for j in range(42)] for i in range(42)]
        nG0 = max(sum(abs(t) for t in r) for r in G0)
        nF0 = max(sum(abs(t) for t in r) for r in Fq)
        nG = nG0 + eA; nF = nF0 + 42 * dF
        eR = eA * nF * nG + nG0 * 42 * dF * nG + nG0 * nF0 * eA
        MG = sum(abs(t) for r in G0 for t in r) + 42 * eA
        dG = max(G0[i][i] for i in range(42)) + eA
        MR = sum(abs(t) for r in R0 for t in r) + 42 * eR
        dR = max(R0[i][i] for i in range(42)) + eR
        print(f"  eG<={float(eA):.3e} eR<={float(eR):.3e}  M_G<={float(MG):.4f} d_G<={float(dG):.4f} "
              f"M_R<={float(MR):.4f} d_R<={float(dR):.4f}")
        epsCSV = mb + cerr
        # sign argument
        for e in (Fr(5, 10**13), Fr(1, 10**8)):
            eps = e + epsCSV
            r = fr_up_sqrt(eps * MG)
            assert c < -Fr(W).limit_denominator(1000) / 5 and (1 - r) / 5 - Fr(3, 4) * r - eps > 0
        rows = []
        for e, kap in ((Fr(5, 10**13), 0), (Fr(1, 10**8), 0), (Fr(1, 10**8), Fr(1, 10**10)), (Fr(1, 10**8), Fr(1, 10**8))):
            T, dev = bound_chain(e + epsCSV, Fr(kap), MG, dG, MR, dR, gam)
            rows.append((float(e), float(kap), float(T), float(dev)))
            print(f"  e={float(e):.0e} kappa={float(kap):.0e}: L1<={float(T):.9f} max<={float(dev):.9f}")
        # ---- counterexample family & controls (float ED of the new models) ----
        Gf = np.array([[float(t) for t in r] for r in G0])
        Dl = 0.0008 * Gf[:, 0] / Gf[0, 0]
        Jp = Jv + Dl
        Hp = S0.Hfloat(list(Jp))
        wp, Vp = low(Hp, 2, v0=psi)
        phi = Vp[:, 0]
        excess = float(psi @ (Hp @ psi)) - wp[0]
        Cp = np.array([S0.expP(phi, b) / 2 - 0.25 for b in BONDS])
        Cpsi = np.array([C[b] for b in BONDS])
        mdev = float(np.abs(Cp - Cpsi).max())
        tau = float(np.abs(Dl).sum()); dmax = float(np.abs(Dl).max())
        print(f"  near model: sum Delta={Dl.sum():.1e} max={np.abs(Dl).max():.6f} L1={tau:.6f} "
              f"excess(psi)={excess:.3e} bound DDD/(gamma-tau)={Dl@D42@Dl/(float(gam)-tau/2- tau/2):.3e} "
              f"own-GS max mean change={mdev:.3e}")
        # positive control: the bound with e = actual mean change must allow 0.0008
        Tpc, devpc = bound_chain(Fr(mdev) * Fr(1001, 1000) + epsCSV, Fr(0), MG, dG, MR, dR, gam)
        Tnc, devnc = bound_chain(Fr(mdev) * Fr(1001, 1000) + epsCSV, Fr(0), MG, dG, MR / 100, dR / 100, gam)
        print(f"  POS control: bound with e={mdev:.3e}: max<={float(devpc):.6f} (>= max|Delta|={dmax:.6f}: {devpc >= Fr(dmax)})")
        print(f"  NEG control: same with R/100: max<={float(devnc):.6f} (falsified by the explicit model: {devnc < Fr(dmax)})")
        res.update(rigor=dict(rho=float(rho), gamma=float(gam), sin=float(s), MG=float(MG), dG=float(dG),
                              MR=float(MR), dR=float(dR), q41=float(q), q103=float(q120), rows=rows,
                              epsCSV=float(epsCSV), near=dict(excess=excess, meanchange=mdev, L1=tau),
                              pos=float(devpc), neg=float(devnc)))
        out[g] = res
    print(json.dumps(out, indent=1, default=float))
    print(f"done {time.time()-t0:.0f}s")

if __name__ == "__main__":
    main()
