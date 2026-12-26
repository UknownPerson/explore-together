"""Triangulated curved Weaire-Phelan foam on the torus (R/2Z)^3 and its
constrained second variation in Bloch sectors with phase +-1.

Library module.  Mesh(m, rep): m = refinement (each fan triangle of a Voronoi
face -> m^2 triangles), rep = (nx, ny, nz) replicates the 8-cell cube into an
explicit supercell.  Only numpy and scipy (float64) are used.
"""
import sys, time, itertools
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.spatial import Voronoi


L0 = 2.0
SITES = np.array([[0, 0, 0], [1, 1, 1],            # 2a  (Z12)
                  [.5, 0, 1], [1.5, 0, 1],          # 6c  (Z14)
                  [1, .5, 0], [1, 1.5, 0],
                  [0, 1, .5], [0, 1, 1.5]])


def periodic_voronoi(sites, box):
    """Faces of the periodic Voronoi diagram.
    Returns list of (i, j, t, polygon) : cell i (frame 0) | cell j shifted by t,
    polygon = absolute vertex coords ordered so the normal points from i to j+t."""
    n = len(sites)
    shifts = np.array(list(itertools.product([-1, 0, 1], repeat=3)))
    pts = np.concatenate([sites + box * s for s in shifts])
    idx = np.tile(np.arange(n), len(shifts))
    sh = np.repeat(shifts, n, axis=0)
    vor = Voronoi(pts)
    faces, seen = [], set()
    for (a, b), rv in zip(vor.ridge_points, vor.ridge_vertices):
        for (p, q) in ((a, b), (b, a)):
            if not np.all(sh[p] == 0):
                continue
            i, j, t = idx[p], idx[q], tuple(sh[q])
            key = (i, j, t)
            rkey = (j, i, tuple(-np.array(t)))
            if key in seen or rkey in seen:
                continue
            assert -1 not in rv
            seen.add(key)
            poly = vor.vertices[rv]
            c = poly.mean(0)
            nrm = pts[q] - pts[p]
            nrm /= np.linalg.norm(nrm)
            e1 = poly[0] - c; e1 /= np.linalg.norm(e1)
            e2 = np.cross(nrm, e1)
            ang = np.arctan2((poly - c) @ e2, (poly - c) @ e1)
            poly = poly[np.argsort(ang)]
            faces.append((i, j, np.array(t), poly, nrm))
    return faces


class Mesh:
    def __init__(self, m, rep=(1, 1, 1), coarse=None):
        """coarse = (Mesh, q) of a relaxed coarser mesh (rep (1,1,1)): the
        reference surface is then its piecewise-linear interpolation and the
        transversal directions are taken from that surface (re-referencing)."""
        self.m = m
        self.grids = {}
        self.rep = np.array(rep)
        box = L0 * self.rep.astype(float)
        self.box = box
        base = SITES
        sites = np.concatenate([base + L0 * np.array(c) for c in itertools.product(*[range(r) for r in rep])])
        self.ncell = len(sites)
        faces = periodic_voronoi(sites, box)
        self.faces_flat = faces
        P, Pf, kind, frame = [], [], [], []  # reference / flat canonical positions, kind, local frame
        keymap = {}

        def wrap(x):
            return np.mod(x, box)

        def canon(x):
            w = wrap(x)
            # offset 0.2357 keeps dyadic node coordinates (m=16) off rounding ties
            return tuple(np.round(w * 1e7 + 0.2357) % np.round(box * 1e7))

        def getv(x, k, fr, key=None, xd=None):
            """global id for flat point x (absolute); key for de-duplication;
            xd = reference (deformed) position when re-referencing."""
            if key is None:
                key = ('pos', canon(x))
            if key not in keymap:
                keymap[key] = len(P)
                Pf.append(wrap(x)); kind.append(k); frame.append(fr)
                P.append(Pf[-1] + (0 if xd is None else xd - x))
            g = keymap[key]
            s = np.round((x - Pf[g]) / box).astype(int)
            assert np.allclose(Pf[g] + s * box, x, atol=1e-6), (x, Pf[g])
            return g, s

        if coarse is not None:
            cm, cq = coarse
            Xc = cm.X(cq)
            mc = cm.m

        def cinterp(fi, a, ii, jj):
            """reference point, surface normal and sub-edge tangent from the
            coarse relaxed mesh at fine grid node (ii, jj) of fan triangle a."""
            G = cm.grids[(fi, a)]

            def node(I, J):
                g, s = G[(I, J)]
                return Xc[g] + s * cm.box
            I, ra = divmod(ii * mc, m)
            J, rb = divmod(jj * mc, m)
            if ra + rb <= m:
                tri = [(I + 1, J), (I, J + 1), (I, J)]
                w = [ra / m, rb / m, 1 - (ra + rb) / m]
                if I + J == mc:          # outer node line: only reached exactly at a node
                    if I > 0:
                        tri, w = [(I, J), (I - 1, J + 1), (I - 1, J)], [1, 0, 0]
                    else:
                        tri, w = [(I + 1, J - 1), (I, J), (I, J - 1)], [0, 1, 0]
            else:
                tri = [(I + 1, J), (I + 1, J + 1), (I, J + 1)]
                w = [1 - rb / m, (ra + rb) / m - 1, 1 - ra / m]
            pts = [node(*t) for t in tri]
            x = sum(wi * pi for wi, pi in zip(w, pts))
            n = np.cross(pts[1] - pts[0], pts[2] - pts[0]); n /= np.linalg.norm(n)
            e = None
            if ii == 0:
                Je = min(J, mc - 1)
                e = node(0, Je + 1) - node(0, Je); e /= np.linalg.norm(e)
            return x, n, e

        tris = []      # (g0,g1,g2), shifts (3x3) , cell_i, cell_j, t
        for fi, (ci, cj, t, poly, nrm) in enumerate(faces):
            k = len(poly)
            cen = poly.mean(0)
            # grid points for each fan triangle (cen, v_a, v_b)
            for a in range(k):
                b = (a + 1) % k
                pa, pb = poly[a], poly[b]
                ed = pb - pa
                ed /= np.linalg.norm(ed)
                grid = {}
                for ii in range(m + 1):
                    for jj in range(m + 1 - ii):
                        kk = m - ii - jj          # weights: cen ii, pa jj, pb kk
                        x = (ii * cen + jj * pa + kk * pb) / m
                        xd, fn, fe = (None, nrm, ed) if coarse is None else cinterp(fi, a, ii, jj)
                        if ii == m:
                            g = getv(x, 'face', fn, key=('cen', fi), xd=xd)
                        elif ii == 0 and jj == m:
                            g = getv(x, 'quad', None, xd=xd)
                        elif ii == 0 and kk == m:
                            g = getv(x, 'quad', None, xd=xd)
                        elif ii == 0:
                            g = getv(x, 'edge', fe, xd=xd)
                        elif kk == 0:     # spoke cen-pa
                            g = getv(x, 'face', fn, key=('spoke', fi, a, ii), xd=xd)
                        elif jj == 0:     # spoke cen-pb
                            g = getv(x, 'face', fn, key=('spoke', fi, b, ii), xd=xd)
                        else:
                            g = getv(x, 'face', fn, key=('in', fi, a, ii, jj), xd=xd)
                        grid[(ii, jj)] = g
                self.grids[(fi, a)] = grid
                # triangles, oriented like (cen, pa, pb)
                for ii in range(m):
                    for jj in range(m - ii):
                        c3 = [grid[(ii + 1, jj)], grid[(ii, jj + 1)], grid[(ii, jj)]]
                        tris.append(c3)
                        if ii + jj < m - 1:
                            c3 = [grid[(ii + 1, jj)], grid[(ii + 1, jj + 1)], grid[(ii, jj + 1)]]
                            tris.append(c3)
                # cell bookkeeping appended below
            tris_face = len(tris)
            self._mark(fi, tris_face)
        self.P = np.array(P)
        self.Pf = np.array(Pf)
        self.kind = kind
        self.nv = len(P)
        T = len(tris)
        self.tg = np.array([[c[0] for c in tr] for tr in tris])          # T x 3
        self.ts = np.array([[c[1] for c in tr] for tr in tris])          # T x 3 x 3
        fid = np.zeros(T, int)
        start = 0
        for fi, end in self._marks:
            fid[start:end] = fi; start = end
        self.tfid = fid
        self.tci = np.array([faces[f][0] for f in fid])
        self.tcj = np.array([faces[f][1] for f in fid])
        self.tt = np.array([faces[f][2] for f in fid])
        # orientation check: triangle normal along face normal i->j
        X = self.corners(self.P)
        N = np.cross(X[:, 1] - X[:, 0], X[:, 2] - X[:, 0])
        nr = np.array([faces[f][4] for f in fid])
        assert np.all(np.einsum('ij,ij->i', N, nr) > 0)
        # parametrisation X = P + B q
        rows, cols, vals = [], [], []
        dof_v = []
        d = 0
        for v in range(self.nv):
            if kind[v] == 'quad':
                basis = np.eye(3)
            elif kind[v] == 'edge':
                e = frame[v]
                a = np.cross(e, [1., 0.3, 0.1]); a /= np.linalg.norm(a)
                b = np.cross(e, a)
                basis = np.array([a, b])
            else:
                basis = np.array([frame[v]])
            for bvec in basis:
                for c in range(3):
                    rows.append(3 * v + c); cols.append(d); vals.append(bvec[c])
                dof_v.append(v)
                d += 1
        self.ndof = d
        self.dof_v = np.array(dof_v)
        self.B = sp.csr_matrix((vals, (rows, cols)), shape=(3 * self.nv, d))

    _marks = None

    def _mark(self, fi, end):
        if self._marks is None:
            self._marks = []
        self._marks.append((fi, end))

    def corners(self, Xv):
        """T x 3 x 3 absolute corner coords in the frame of cell i."""
        return Xv[self.tg] + self.ts * self.box

    def X(self, q):
        return self.P + (self.B @ q).reshape(-1, 3)

    # ---------------------------------------------------------------- energy
    def area_vol(self, q):
        C = self.corners(self.X(q))
        N = np.cross(C[:, 1] - C[:, 0], C[:, 2] - C[:, 0])
        A = 0.5 * np.linalg.norm(N, axis=1).sum()
        dt = np.einsum('ij,ij->i', C[:, 0], np.cross(C[:, 1], C[:, 2])) / 6
        Cj = C - (self.tt * self.box)[:, None, :]
        dtj = np.einsum('ij,ij->i', Cj[:, 0], np.cross(Cj[:, 1], Cj[:, 2])) / 6
        V = np.bincount(self.tci, dt, self.ncell) - np.bincount(self.tcj, dtj, self.ncell)
        return A, V

    def derivs(self, q, p, phase=None, need_hess=True):
        """Gradient of area, Jacobian of volumes (in q), and Hessian of
        Lagrangian A - sum p_c V_c.  If phase (3-vector of 0/1) is given, the
        quantities refer to displacements u(x + L0 e_a) = (-1)^{phase_a} u(x)
        on the doubled torus (real Bloch sector), per base period."""
        C = self.corners(self.X(q))
        Cj = C - (self.tt * self.box)[:, None, :]
        T = len(C)
        E = np.roll(C, -2, axis=1) - np.roll(C, -1, axis=1)      # e_i = p_{i+2} - p_{i+1}
        N = np.cross(C[:, 1] - C[:, 0], C[:, 2] - C[:, 0])
        nN = np.linalg.norm(N, axis=1)
        nh = N / nN[:, None]
        gA = 0.5 * np.cross(nh[:, None, :], E).reshape(T, 9)

        def gdet(c):   # gradient of det(c0,c1,c2)/6
            return np.stack([np.cross(c[:, 1], c[:, 2]), np.cross(c[:, 2], c[:, 0]),
                             np.cross(c[:, 0], c[:, 1])], axis=1).reshape(T, 9) / 6
        gVi = gdet(C)
        gVj = gdet(Cj)
        if phase is None:
            sgn = np.ones((T, 3))
            sgt = np.ones(T)
        else:
            # parity of each corner's absolute position, relative to canonical copy
            par = (self.ts @ np.array(phase)) % 2
            sgn = 1.0 - 2.0 * par
            # the neighbour j+t is the copy of j with parity t.phase; its volume
            # change is (-1)^(t.phase) times that of the canonical copy of j
            sgt = 1.0 - 2.0 * ((self.tt @ np.array(phase)) % 2)
        sg9 = np.repeat(sgn, 3, axis=1)
        idx9 = (3 * self.tg[:, :, None] + np.arange(3)[None, None, :]).reshape(T, 9)
        nX = 3 * self.nv
        gradA = np.bincount(idx9.ravel(), (gA * sg9).ravel(), nX)
        # volume Jacobian rows
        rr = np.concatenate([np.repeat(self.tci, 9), np.repeat(self.tcj, 9)])
        cc = np.concatenate([idx9.ravel(), idx9.ravel()])
        vv = np.concatenate([(gVi * sg9).ravel(), -(gVj * sg9 * sgt[:, None]).ravel()])
        JX = sp.csr_matrix((vv, (rr, cc)), shape=(self.ncell, nX))
        out = dict(gA=self.B.T @ gradA, J=(JX @ self.B).toarray())
        if need_hess:
            # Hessian of area: 1/2 ([e_i]x^T P [e_j]x / |N| + s_ij [n]x),
            # s_ij = +1 if j = i+2, -1 if j = i+1 (mod 3)
            Ex = skew(E)                                        # T x 3 x 3 x 3
            Pn = np.eye(3)[None] - nh[:, :, None] * nh[:, None, :]
            Hl = np.zeros((T, 3, 3, 3, 3))
            nx = skew(nh)
            for i in range(3):
                for j in range(3):
                    blk = np.einsum('tba,tbc,tcd->tad', Ex[:, i], Pn, Ex[:, j]) / nN[:, None, None]
                    if j == (i + 2) % 3:
                        blk = blk + nx
                    elif j == (i + 1) % 3:
                        blk = blk - nx
                    Hl[:, i, :, j, :] = 0.5 * blk
            # Hessian of det/6: block(i,i+1) = -[p_{i+2}]x, block(i,i+2) = [p_{i+1}]x
            pi = p[self.tci][:, None, None]; pj = p[self.tcj][:, None, None]
            for c, coef in ((C, -pi), (Cj, pj)):
                Px = skew(c)
                for i in range(3):
                    Hl[:, i, :, (i + 1) % 3, :] += coef * (-Px[:, (i + 2) % 3]) / 6
                    Hl[:, i, :, (i + 2) % 3, :] += coef * Px[:, (i + 1) % 3] / 6
            Hl = Hl.reshape(T, 9, 9)
            Hl = Hl * sg9[:, :, None] * sg9[:, None, :]
            r = np.repeat(idx9, 9, axis=1).ravel()
            c = np.tile(idx9, (1, 9)).ravel()
            HX = sp.csr_matrix((Hl.ravel(), (r, c)), shape=(nX, nX))
            out['H'] = (self.B.T @ HX @ self.B).tocsc()
        return out

    def mass(self, q):
        C = self.corners(self.X(q))
        a = 0.5 * np.linalg.norm(np.cross(C[:, 1] - C[:, 0], C[:, 2] - C[:, 0]), axis=1)
        va = np.bincount(self.tg.ravel(), np.repeat(a / 3, 3), self.nv)
        return va[self.dof_v]


def skew(v):
    """[v]x for arrays of 3-vectors (shape ... x 3 -> ... x 3 x 3)."""
    z = np.zeros(v.shape[:-1])
    return np.stack([np.stack([z, -v[..., 2], v[..., 1]], -1),
                     np.stack([v[..., 2], z, -v[..., 0]], -1),
                     np.stack([-v[..., 1], v[..., 0], z], -1)], -2)


def relax(mesh, tol=1e-12, maxit=40, verbose=True):
    q = np.zeros(mesh.ndof)
    n = mesh.ncell
    p = np.zeros(n)
    target = np.prod(mesh.box) / n
    act = np.arange(n - 1)            # total volume is fixed by the torus
    Mq = sp.diags(mesh.mass(q))
    mu = 1.0

    def resid(q, p):
        A, V = mesh.area_vol(q)
        d = mesh.derivs(q, p)
        J = d['J'][act]
        r1 = d['gA'] - J.T @ p[act]
        r2 = V[act] - target
        return A, d, J, r1, r2

    A, d, J, r1, r2 = resid(q, p)
    for it in range(maxit):
        res = max(np.abs(r1).max(), np.abs(r2).max())
        if verbose:
            print(f'  it {it:2d}  A={A:.14f}  |grad L|={np.abs(r1).max():.2e}  |dV|={np.abs(r2).max():.2e}  mu={mu:.0e}', flush=True)
        if res < tol:
            break
        # regularised Newton on the KKT system, accepted if the residual drops;
        # stop at the round-off floor (no decrease although res < 1e-10)
        stalled = False
        while True:
            K = sp.bmat([[d['H'] + mu * Mq, sp.csr_matrix(J.T)], [sp.csr_matrix(J), None]]).tocsc()
            sol = spla.spsolve(K, -np.concatenate([r1, r2]))
            dq, lam = sol[:mesh.ndof], sol[mesh.ndof:]
            qn = q + dq
            pn = p.copy(); pn[act] = p[act] - lam      # K uses +J^T, so lam = -dp
            An, dn, Jn, r1n, r2n = resid(qn, pn)
            if np.linalg.norm(np.concatenate([r1n, r2n])) < np.linalg.norm(np.concatenate([r1, r2])) or mu > 1e8:
                break
            if res < 1e-10:
                stalled = True
                break
            mu *= 10
        if stalled:
            break
        q, p, A, d, J, r1, r2 = qn, pn, An, dn, Jn, r1n, r2n
        mu = mu / 10 if mu > 1e-12 else 0.0
    return q, p, res


def S_of(A, mesh):
    n = mesh.ncell
    V = np.prod(mesh.box) / n
    return 2 * A / n / V ** (2 / 3)
