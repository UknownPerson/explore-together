"""Constrained second variation of the curved Weaire-Phelan foam for general
(complex) Bloch wavevectors: displacements u(x + 2 e_a) = exp(i theta_a) u(x),
theta in [-pi, pi]^3 per cube translation.  Box and topology are fixed.
Positive lowest eigenvalue at theta means: no volume-preserving, second-order
area-reducing direction in that Bloch sector.  A finite supercell is free of
such directions iff every one of its Bloch sectors is (theta = 0: only the
translation pseudo-zero modes).

Uses wpmesh.py of the record kelvin-double-bloch (mesh, relaxation, lumped
mass); found next to this file or in ../kelvin-double-bloch.

python kscan.py check m nx ny nz      explicit supercell vs union of Bloch sectors (dense)
python kscan.py real m [chain]        complex code at theta in {0,pi}^3 vs wpmesh real sectors
python kscan.py scan m chain kfile out.jsonl nproc
      kfile: JSON list of [a,b,c] with theta = pi*(a,b,c); chain e.g. 4,8 or - (flat reference)
"""
import os, sys, json, time
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
import scipy.linalg as sla

here = os.path.dirname(os.path.abspath(__file__))
for d in (here, os.path.join(here, '..', 'kelvin-double-bloch')):
    if os.path.exists(os.path.join(d, 'wpmesh.py')):
        sys.path.insert(0, d)
        break
from wpmesh import Mesh, relax, S_of, skew


def local_blocks(mesh, q, p):
    """Per-triangle 9x9 Hessian of A - sum p_c V_c and 9-vectors of the volume
    gradients (cell i side, cell j side).  Same formulas as Mesh.derivs, but
    without any phase, so that phases can be applied afterwards."""
    C = mesh.corners(mesh.X(q))
    Cj = C - (mesh.tt * mesh.box)[:, None, :]
    T = len(C)
    E = np.roll(C, -2, axis=1) - np.roll(C, -1, axis=1)
    N = np.cross(C[:, 1] - C[:, 0], C[:, 2] - C[:, 0])
    nN = np.linalg.norm(N, axis=1)
    nh = N / nN[:, None]

    def gdet(c):
        return np.stack([np.cross(c[:, 1], c[:, 2]), np.cross(c[:, 2], c[:, 0]),
                         np.cross(c[:, 0], c[:, 1])], axis=1).reshape(T, 9) / 6
    gVi, gVj = gdet(C), gdet(Cj)
    Ex = skew(E)
    Pn = np.eye(3)[None] - nh[:, :, None] * nh[:, None, :]
    nx = skew(nh)
    Hl = np.zeros((T, 3, 3, 3, 3))
    for i in range(3):
        for j in range(3):
            blk = np.einsum('tba,tbc,tcd->tad', Ex[:, i], Pn, Ex[:, j]) / nN[:, None, None]
            if j == (i + 2) % 3:
                blk = blk + nx
            elif j == (i + 1) % 3:
                blk = blk - nx
            Hl[:, i, :, j, :] = 0.5 * blk
    pi_ = p[mesh.tci][:, None, None]
    pj_ = p[mesh.tcj][:, None, None]
    for c, coef in ((C, -pi_), (Cj, pj_)):
        Px = skew(c)
        for i in range(3):
            Hl[:, i, :, (i + 1) % 3, :] += coef * (-Px[:, (i + 2) % 3]) / 6
            Hl[:, i, :, (i + 2) % 3, :] += coef * Px[:, (i + 1) % 3] / 6
    return Hl.reshape(T, 9, 9), gVi, gVj


class Bloch:
    def __init__(self, mesh, q, p):
        self.mesh = mesh
        Hl, self.gVi, self.gVj = local_blocks(mesh, q, p)
        T = len(Hl)
        self.T = T
        self.idx9 = (3 * mesh.tg[:, :, None] + np.arange(3)[None, None, :]).reshape(T, 9)
        r = (9 * np.arange(T)[:, None, None] + np.arange(9)[None, :, None]) + 0 * np.arange(9)[None, None, :]
        c = (9 * np.arange(T)[:, None, None] + np.arange(9)[None, None, :]) + 0 * np.arange(9)[None, :, None]
        self.Hbd = sp.csr_matrix((Hl.ravel(), (r.ravel(), c.ravel())), shape=(9 * T, 9 * T))
        self.M = mesh.mass(q)
        self.n = mesh.ndof

    def mats(self, theta):
        """Hermitian H(theta) (ndof x ndof, sparse) and complex J(theta) (8 x ndof)."""
        ms, T = self.mesh, self.T
        theta = np.asarray(theta, float)
        om9 = np.repeat(np.exp(1j * (ms.ts @ theta)), 3, axis=1)          # corner phases
        Cm = sp.csr_matrix((om9.ravel(), (np.arange(9 * T), self.idx9.ravel())),
                           shape=(9 * T, 3 * ms.nv)) @ ms.B
        H = (Cm.conj().T @ self.Hbd @ Cm).tocsc()
        H = (0.5 * (H + H.conj().T)).tocsc()
        ot = np.exp(1j * (ms.tt @ theta))       # neighbour j+t has volume change ot * (that of j)
        rr = np.concatenate([np.repeat(ms.tci, 9), np.repeat(ms.tcj, 9)])
        cc = np.concatenate([np.arange(9 * T), np.arange(9 * T)])
        vv = np.concatenate([self.gVi.ravel(), -(self.gVj * np.conj(ot)[:, None]).ravel()])
        J = (sp.csr_matrix((vv, (rr, cc)), shape=(ms.ncell, 9 * T)) @ Cm).toarray()
        return H, J


def real_form(H, J, M, theta):
    """Real symmetric problem equivalent to the Hermitian one.  Complex case:
    [[Re, -Im], [Im, Re]], every eigenvalue appears twice (mult = 2)."""
    t = np.mod(np.asarray(theta, float), 2 * np.pi)
    if np.all(np.minimum(np.abs(t - np.pi), np.minimum(t, 2 * np.pi - t)) < 1e-14):
        Jr = J.real
        if np.allclose(t, 0) or np.allclose(t, 2 * np.pi):
            Jr = Jr[:-1]                     # total volume is fixed by the torus
        return H.real.tocsc(), Jr, M, 1
    Hr = sp.bmat([[H.real, -H.imag], [H.imag, H.real]]).tocsc()
    Jr = np.block([[J.real, -J.imag], [J.imag, J.real]])
    return Hr, Jr, np.concatenate([M, M]), 2


def bordered(H, J, M, sigma):
    return sp.bmat([[H - sigma * sp.diags(M), sp.csr_matrix(J.conj().T)], [sp.csr_matrix(J), None]]).tocsc()


def lowest(H, J, M, k, sigma=-5.0):
    n, r = H.shape[0], J.shape[0]
    K = bordered(H, J, M, 0.0)
    Bm = sp.diags(np.concatenate([M, np.zeros(r)])).tocsc()
    lu = spla.splu(bordered(H, J, M, sigma))
    op = spla.LinearOperator(K.shape, matvec=lu.solve)
    w, X = spla.eigsh(K, k=k, M=Bm, sigma=sigma, which='LM', OPinv=op, tol=1e-12)
    o = np.argsort(w)
    U = X[:n, o]
    return w[o], max(np.linalg.norm(J @ U[:, i]) / np.linalg.norm(U[:, i]) for i in range(k))


def n_below(H, J, M, sigma, rankJ):
    """# constrained eigenvalues < sigma = n_neg([[H - sigma M, J^T], [J, 0]]) - rank J
    (Sylvester; LDL^T read off a symmetric-mode SuperLU factorisation)."""
    lu = spla.splu(bordered(H, J, M, sigma), permc_spec='MMD_AT_PLUS_A', diag_pivot_thresh=0.0,
                   options=dict(SymmetricMode=True))
    assert (lu.perm_r == lu.perm_c).all(), 'non-symmetric pivoting'
    d = lu.U.diagonal()
    return int((d < 0).sum()) - rankJ, float(np.abs(d).min())


def analyse(bl, theta, nev=4):
    H, J = bl.mats(theta)
    sv = np.linalg.svd(J, compute_uv=False)
    Hr, Jr, Mr, mult = real_form(H, J, bl.M, theta)
    rank = int(np.linalg.matrix_rank(Jr, 1e-10 * max(1.0, np.abs(Jr).max())))
    if mult == 1:
        w, ju = lowest(Hr, Jr, Mr, k=nev)
    else:                       # ARPACK on the complex Hermitian problem
        w, ju = lowest(H, J, bl.M, k=nev)
    # Sylvester count on the real form: no eigenvalue (ARPACK-missed or not) below (1-1e-5) lam1
    cnt, piv = n_below(Hr, Jr, Mr, (1 - 1e-5) * w[0], rank)
    assert cnt % mult == 0
    return dict(lam=[float(x) for x in w], below=cnt // mult, pivmin=piv, Ju=float(ju),
                rankJ=rank // mult, svJ_min=float(sv.min()), svJ_max=float(sv.max()))


def build(m, chain):
    prev = None
    for c in chain:
        cm = Mesh(c, coarse=prev)
        cq, _, _ = relax(cm, verbose=False)
        prev = (cm, cq)
    mesh = Mesh(m, coarse=prev)
    q, p, res = relax(mesh, verbose=False)
    A, V = mesh.area_vol(q)
    info = dict(m=m, chain=chain, dofs=mesh.ndof, triangles=len(mesh.tg), S=S_of(A, mesh),
                kkt=res, voldev=float(np.abs(V - 1).max()))
    return mesh, q, p, info


def cspec(H, J, M):
    """Full constrained spectrum, dense (complex Hermitian allowed)."""
    H = H.toarray() if sp.issparse(H) else H
    Z = sla.null_space(J, rcond=1e-10)
    return np.linalg.matrix_rank(J, 1e-10), \
        sla.eigh(Z.conj().T @ H @ Z, Z.conj().T @ (M[:, None] * Z), eigvals_only=True)


_BL = None


def _work(abc):
    th = np.pi * np.asarray(abc, float)
    t0 = time.time()
    r = analyse(_BL, th)
    r['k'] = abc
    r['sec'] = round(time.time() - t0, 2)
    return r


if __name__ == '__main__':
    mode = sys.argv[1]
    if mode == 'check':
        m = int(sys.argv[2]); rep = tuple(int(a) for a in sys.argv[3:6])
        m8 = Mesh(m); q8, p8, _ = relax(m8, verbose=False)
        ms = Mesh(m, rep); qs, ps, _ = relax(ms, verbose=False)
        A8, _ = m8.area_vol(q8); As, _ = ms.area_vol(qs)
        print(f'8-cell S={S_of(A8, m8):.13f}; {ms.ncell}-cell S={S_of(As, ms):.13f}; dofs {m8.ndof} / {ms.ndof}')
        d = ms.derivs(qs, ps)
        rs, ws = cspec(d['H'], d['J'], ms.mass(qs))
        bl = Bloch(m8, q8, p8)
        parts, ranks = [], []
        for idx in np.ndindex(*rep):
            th = 2 * np.pi * np.array(idx) / np.array(rep)
            H, J = bl.mats(th)
            r, w = cspec(H, J, bl.M)
            print(f'  theta/pi = {np.round(th / np.pi, 4)}: rank J = {r}, lowest {np.round(w[:4], 7)}')
            parts.append(w); ranks.append(r)
        wu = np.sort(np.concatenate(parts))
        print(f'supercell: rank J = {rs} (sum over sectors {sum(ranks)}), {len(ws)} eigenvalues vs {len(wu)}')
        print(f'supercell lowest {np.round(ws[:8], 7)}')
        print(f'union     lowest {np.round(wu[:8], 7)}')
        print('max |difference| over the full spectrum:', float(np.abs(np.sort(ws) - wu).max()))
        # at one generic theta: dense complex vs sparse complex ARPACK (the scan path)
        # vs an independent sparse ARPACK solve of the realified problem (each value twice)
        th = np.array([0.37, 0.21, 0.05]) * np.pi
        H, J = bl.mats(th)
        _, w = cspec(H, J, bl.M)
        a = analyse(bl, th)
        Hr, Jr, Mr, _ = real_form(H, J, bl.M, th)
        wr, _ = lowest(Hr, Jr, Mr, k=8)
        print(f'generic theta/pi=(0.37,0.21,0.05): dense complex {np.round(w[:4], 9)}  sparse complex {np.round(a["lam"], 9)}  below={a["below"]}')
        print(f'  sparse realified (each value twice) {np.round(wr, 9)}')
    elif mode == 'real':
        m = int(sys.argv[2]); chain = [int(c) for c in sys.argv[3].split(',')] if len(sys.argv) > 3 else []
        mesh, q, p, info = build(m, chain)
        print(info)
        bl = Bloch(mesh, q, p)
        for ph in [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 0), (1, 0, 1), (0, 1, 1), (1, 1, 1)]:
            d = mesh.derivs(q, p, phase=ph)
            H, J = bl.mats(np.pi * np.array(ph))
            eh = abs(H - d['H']).max(); ej = np.abs(J - d['J']).max()
            a = analyse(bl, np.pi * np.array(ph))
            print(f'  phase {ph}: max|H - H_wpmesh| = {eh:.1e}  max|J - J_wpmesh| = {ej:.1e}  lowest {np.round(a["lam"], 7)}  below={a["below"]}')
    elif mode == 'meff':
        # lumped-mass norm of a uniform translation projected onto the DOFs (converts the
        # small-|theta| coefficients c into elastic constants: C = c * m_eff / 2)
        for arg in sys.argv[2:]:
            m, _, ch = arg.partition(':')
            mesh, q, p, info = build(int(m), [int(c) for c in ch.split(',')] if ch else [])
            M = mesh.mass(q)
            me = []
            for a in np.eye(3):
                ua = mesh.B.T @ np.tile(a, mesh.nv)
                me.append(float(ua @ (M * ua)))
            info['m_eff_xyz'] = me
            print(json.dumps(info), flush=True)
    elif mode == 'scan':
        m = int(sys.argv[2]); chain = [] if sys.argv[3] == '-' else [int(c) for c in sys.argv[3].split(',')]
        ks = json.load(open(sys.argv[4])); out = sys.argv[5]; nproc = int(sys.argv[6])
        t0 = time.time()
        mesh, q, p, info = build(m, chain)
        _BL = Bloch(mesh, q, p)
        info['build_sec'] = round(time.time() - t0, 1)
        print(json.dumps(info), flush=True)
        with open(out, 'w') as f:
            f.write(json.dumps(dict(info=info)) + '\n')
            if nproc > 1:
                import multiprocessing as mp
                with mp.get_context('fork').Pool(nproc) as pool:
                    for r in pool.imap(_work, ks):
                        f.write(json.dumps(r) + '\n'); f.flush()
            else:
                for abc in ks:
                    r = _work(abc)
                    f.write(json.dumps(r) + '\n'); f.flush()
        print(f'done {len(ks)} k-points in {time.time() - t0:.1f}s', flush=True)
