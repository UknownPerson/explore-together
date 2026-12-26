"""Exact diagonalisation of the spin-1/2 J1-J2 model on an open Lx x Ly
rectangle with optional weak wrap-around bonds (factor a on wrap NN bonds,
g*b on wrap diagonals), as in record j1j2-edge-crossing, generalised to Lx != Ly.

Convention: site i = x + Lx*y, S = sigma/2, hbar = 1, J1 = 1.
Bond list: every (x,y) of the Lx x Ly torus emits (x+1,y), (x,y+1) [NN] and
(x+1,y+1), (x+1,y)-(x,y+1) [diagonals], coordinates mod L.  A bond is
'interior' if it does not cross a boundary, otherwise it is a wrap bond and is
labelled by which boundary it crosses: 'x', 'y' or 'xy' (corner diagonal).
Each unordered pair once (checked).

Sectors: S^z_tot = 0, and the abelian group {Rx, Ry, spin flip} (Rx: x->Lx-1-x,
Ry: y->Ly-1-y).  Each of the 8 sectors gets an orthonormal orbit basis B; the
class matrices B^T A B are diagonalised by Lanczos (scipy eigsh).  Residuals
are recomputed in the full S^z=0 space.  S(S+1) is measured as ||S^+ v||^2
(valid in S^z=0).
"""
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh
from math import comb


def bond_list(Lx, Ly):
    seen = {}
    def site(x, y):
        return (x % Lx) + Lx * (y % Ly)
    for y in range(Ly):
        for x in range(Lx):
            cand = [((x, y), (x + 1, y), 'nn'), ((x, y), (x, y + 1), 'nn'),
                    ((x, y), (x + 1, y + 1), 'd'), ((x + 1, y), (x, y + 1), 'd')]
            for (p, q, kind) in cand:
                cx = (p[0] // Lx) != (q[0] // Lx)
                cy = (p[1] // Ly) != (q[1] // Ly)
                wrap = ('x' if cx else '') + ('y' if cy else '')
                i, j = sorted((site(*p), site(*q)))
                assert i != j
                key = (i, j)
                if key in seen:
                    raise ValueError('duplicate pair %s' % (key,))
                seen[key] = (kind, wrap or 'in')
    return [(i, j, k, w) for (i, j), (k, w) in sorted(seen.items())]


def classify(bonds):
    out = {}
    for i, j, k, w in bonds:
        out.setdefault((k, w), []).append((i, j))
    return out


class Model:
    def __init__(self, Lx, Ly):
        self.Lx, self.Ly, self.N = Lx, Ly, Lx * Ly
        N = self.N
        self.bonds = bond_list(Lx, Ly)
        self.classes = classify(self.bonds)
        # S^z = 0 basis, sorted
        self.states = self._sz_states(N, N // 2)
        self.dim = len(self.states)
        assert self.dim == comb(N, N // 2)
        # class matrices, entries are 4*S_i.S_j (integers)
        self.mats = {}
        for key, blist in self.classes.items():
            self.mats[key] = self._bond_matrix(blist)
        self._sym()

    @staticmethod
    def _sz_states(N, nup):
        # enumerate all N-bit integers with nup ones, sorted
        if N <= 26:
            x = np.arange(1 << N, dtype=np.int64)
            cnt = np.zeros_like(x)
            y = x.copy()
            for _ in range(N):
                cnt += y & 1
                y >>= 1
            return x[cnt == nup]
        raise ValueError('too large')

    def index(self, s):
        k = np.searchsorted(self.states, s)
        assert np.all(self.states[k] == s)
        return k

    def _bond_matrix(self, blist):
        st = self.states
        diag = np.zeros(self.dim)
        rows, cols = [], []
        for (i, j) in blist:
            bi = (st >> i) & 1
            bj = (st >> j) & 1
            same = bi == bj
            diag += np.where(same, 1.0, -1.0)
            idx = np.nonzero(~same)[0]
            t = st[idx] ^ ((1 << i) | (1 << j))
            rows.append(idx.astype(np.int32))
            cols.append(self.index(t).astype(np.int32))
        r = np.concatenate(rows)
        c = np.concatenate(cols)
        off = sp.csr_matrix((np.full(len(r), 2.0), (r, c)), shape=(self.dim, self.dim))
        off.sum_duplicates()
        return (diag, off)

    def _perm_of_sites(self, f):
        st = self.states
        out = np.zeros_like(st)
        for i in range(self.N):
            out |= ((st >> i) & 1) << f(i)
        return out

    def _sym(self):
        Lx, Ly, N = self.Lx, self.Ly, self.N
        rx = lambda i: (Lx - 1 - i % Lx) + Lx * (i // Lx)
        ry = lambda i: (i % Lx) + Lx * (Ly - 1 - i // Lx)
        full = (1 << N) - 1
        self.Prx = self.index(self._perm_of_sites(rx))
        self.Pry = self.index(self._perm_of_sites(ry))
        self.Pfl = self.index(self.states ^ full)
        # check bond list symmetric
        for f in (rx, ry):
            for key, bl in self.classes.items():
                s1 = set(bl)
                s2 = set(tuple(sorted((f(i), f(j)))) for i, j in bl)
                assert s1 == s2, key

    def project(self, v, ch):
        """P v, ch = (rx, ry, fl) characters in {+1,-1}."""
        crx, cry, cfl = ch
        w = v + crx * v[self.Prx]
        w = w + cry * w[self.Pry]
        w = w + cfl * w[self.Pfl]
        return w / 8.0

    def coeffs(self, g, a=0.0, b=0.0, ax=None, ay=None, bx=None, by=None, bxy=None):
        """coefficient of each bond class (energy = coefficient * S_i.S_j)."""
        ax = a if ax is None else ax
        ay = a if ay is None else ay
        bx = b if bx is None else bx
        by = b if by is None else by
        bxy = b if bxy is None else bxy
        c = {('nn', 'in'): 1.0, ('d', 'in'): g,
             ('nn', 'x'): ax, ('nn', 'y'): ay,
             ('d', 'x'): g * bx, ('d', 'y'): g * by, ('d', 'xy'): g * bxy}
        return {k: c[k] for k in self.mats}

    def apply(self, c, v):
        w = np.zeros_like(v)
        for key, (diag, off) in self.mats.items():
            ck = c.get(key, 0.0)
            if ck != 0.0:
                w += (0.25 * ck) * (diag * v + off @ v)
        return w

    def expval(self, key, v):
        diag, off = self.mats[key]
        return 0.25 * float(v @ (diag * v + off @ v))

    def S2(self, v):
        """<v|S^2|v> = ||S^+ v||^2 for v in S^z=0 (v normalised)."""
        st = self.states
        if not hasattr(self, '_up'):
            self._up = self._sz_states(self.N, self.N // 2 + 1)
        up = self._up
        acc = np.zeros(len(up))
        for i in range(self.N):
            m = ((st >> i) & 1) == 0
            t = st[m] | (1 << i)
            k = np.searchsorted(up, t)
            acc += np.bincount(k, weights=v[m], minlength=len(up))
        return float(acc @ acc)

    def sector(self, ch):
        """Orthonormal symmetry-adapted basis B (dim x d_s) and the class
        matrices K_X = B^T A_X B of the sector with characters ch."""
        if not hasattr(self, '_sec'):
            self._sec = {}
        if ch in self._sec:
            return self._sec[ch]
        crx, cry, cfl = ch
        ident = np.arange(self.dim)
        perms, chars = [], []
        for i in (0, 1):
            for j in (0, 1):
                for l in (0, 1):
                    p = ident
                    if i:
                        p = self.Prx[p]
                    if j:
                        p = self.Pry[p]
                    if l:
                        p = self.Pfl[p]
                    perms.append(p)
                    chars.append(crx ** i * cry ** j * cfl ** l)
        rep = np.min(np.stack(perms), axis=0)
        reps = np.nonzero(rep == ident)[0]
        col = np.full(self.dim, -1, dtype=np.int64)
        col[reps] = np.arange(len(reps))
        rows = np.concatenate([p[reps] for p in perms])
        cols = np.tile(np.arange(len(reps)), len(perms))
        data = np.concatenate([np.full(len(reps), float(x)) for x in chars])
        B = sp.csc_matrix((data, (rows, cols)), shape=(self.dim, len(reps)))
        B.sum_duplicates()
        B.eliminate_zeros()
        nrm = np.sqrt(np.asarray(B.multiply(B).sum(axis=0)).ravel())
        keep = np.nonzero(nrm > 0.5)[0]
        B = B[:, keep] @ sp.diags(1.0 / nrm[keep])
        B = B.tocsr()
        K = {}
        for key, (diag, off) in self.mats.items():
            A = off + sp.diags(diag)
            K[key] = (B.T @ (A @ B)).tocsr()
        self._sec[ch] = (B, K)
        return B, K

    def sector_lowest(self, c, ch, k=2, seed=1, tol=1e-13):
        B, K = self.sector(ch)
        Hs = None
        for key, Kx in K.items():
            ck = c.get(key, 0.0)
            if ck != 0.0:
                Hs = 0.25 * ck * Kx if Hs is None else Hs + 0.25 * ck * Kx
        rng = np.random.default_rng(seed)
        v0 = rng.standard_normal(B.shape[1])
        vals, vecs = eigsh(Hs, k=k, which='SA', v0=v0, tol=tol, ncv=max(20, 2 * k + 10))
        order = np.argsort(vals)
        vals, vecs = vals[order], vecs[:, order]
        res = []
        for n in range(k):
            v = B @ vecs[:, n]
            v = v / np.linalg.norm(v)
            hv = self.apply(c, v)
            e = float(v @ hv)
            r = float(np.linalg.norm(hv - e * v))
            # leakage outside sector
            leak = float(np.linalg.norm(v - self.project(v, ch)))
            res.append((e, r, leak, v))
        return res


SECTORS = [(rx, ry, fl) for fl in (1, -1) for rx in (1, -1) for ry in (1, -1)]


def name(ch):
    return 'Rx%sRy%sF%s' % tuple('+' if s > 0 else '-' for s in ch)
