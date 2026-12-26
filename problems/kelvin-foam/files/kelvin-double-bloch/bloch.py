"""Curved Weaire-Phelan foam: relax on (R/2Z)^3 and compute the lowest
constrained eigenvalues of the second variation of area in the real Bloch
sectors (phase +-1 per cube translation), i.e. on all index-2 supercells.

python bloch.py m [all]     (all: every one of the 8 sectors, else 000,100,110,111)
"""
import sys, time, json
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
import scipy.linalg as sla
from wpmesh import Mesh, relax, S_of

ALL = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 0), (1, 0, 1), (0, 1, 1), (1, 1, 1)]
REP = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (1, 1, 1)]


def sector_mats(mesh, q, p, phase):
    d = mesh.derivs(q, p, phase=phase)
    J = d['J']
    if phase == (0, 0, 0):
        J = J[:-1]                     # total volume is fixed by the torus
    return d['H'], J, mesh.mass(q)


def lowest(H, J, M, k=8, sigma=-5.0):
    """k constrained eigenvalues of H u = lam M u, J u = 0, nearest sigma."""
    n, r = H.shape[0], J.shape[0]
    K = sp.bmat([[H, sp.csr_matrix(J.T)], [sp.csr_matrix(J), None]]).tocsc()
    Bm = sp.diags(np.concatenate([M, np.zeros(r)])).tocsc()
    lu = spla.splu((K - sigma * Bm).tocsc())
    op = spla.LinearOperator(K.shape, matvec=lu.solve)
    w, X = spla.eigsh(K, k=k, M=Bm, sigma=sigma, which='LM', OPinv=op, tol=1e-12)
    o = np.argsort(w)
    U = X[:n, o]
    return w[o], U, max(np.linalg.norm(J @ U[:, i]) for i in range(k))


def n_negative(H, J, M, sigma=0.0):
    """Number of constrained eigenvalues < sigma, from the inertia of the
    bordered matrix [[H - sigma M, J^T], [J, 0]] (dense Bunch-Kaufman LDL^T):
    n_neg(K) = n_neg(constrained) + rank(J)."""
    r = J.shape[0]
    K = np.block([[H.toarray() - sigma * np.diag(M), J.T], [J, np.zeros((r, r))]])
    _, Dm, _ = sla.ldl(K)
    ev = []
    i = 0
    while i < len(Dm):            # 1x1 and 2x2 pivots
        if i + 1 < len(Dm) and Dm[i, i + 1] != 0:
            ev += list(np.linalg.eigvalsh(Dm[i:i + 2, i:i + 2])); i += 2
        else:
            ev.append(Dm[i, i]); i += 1
    ev = np.array(ev)
    return int((ev < 0).sum()) - int(np.linalg.matrix_rank(J, 1e-10)), float(np.abs(ev).min())


if __name__ == '__main__':
    m = int(sys.argv[1]); secs = ALL if 'all' in sys.argv else REP
    chain = []
    if '--chain' in sys.argv:          # e.g. --chain 4,8 : relax 4 (flat Voronoi reference), re-reference 8 on it, then m on 8
        chain = [int(c) for c in sys.argv[sys.argv.index('--chain') + 1].split(',')]
    t0 = time.time()
    prev = None
    for c in chain:
        cmesh = Mesh(c, coarse=prev)
        cq, cp, cres = relax(cmesh, verbose=False)
        print(f'  chain level m={c}: S={S_of(cmesh.area_vol(cq)[0], cmesh):.12f}  KKT res {cres:.1e}', flush=True)
        prev = (cmesh, cq)
    mesh = Mesh(m, coarse=prev)
    q, p, res = relax(mesh, verbose=False)
    A, V = mesh.area_vol(q)
    S = S_of(A, mesh)
    out = dict(m=m, vertices=mesh.nv, triangles=len(mesh.tg), dofs=mesh.ndof, S=S,
               kkt_residual=res, vol_dev=float(np.abs(V - 1).max()),
               p_Z12_minus_p_Z14=float(p[0] - p[2]), sectors={})
    print(f'm={m} V={mesh.nv} T={len(mesh.tg)} dofs={mesh.ndof}  S={S:.12f}  KKT res {res:.1e}  '
          f'vol dev {out["vol_dev"]:.1e}  p(Z12)-p(Z14)={p[0] - p[2]:.6f}', flush=True)
    for ph in secs:
        H, J, M = sector_mats(mesh, q, p, ph)
        w, U, jres = lowest(H, J, M)
        rec = dict(lowest=[float(x) for x in w], Ju_max=float(jres))
        msg = f'  sector {ph}: {np.array2string(w, precision=7, max_line_width=200)}  |Ju| {jres:.0e}'
        if mesh.ndof <= 7000:
            nneg, pivmin = n_negative(H, J, M)
            rec['n_negative_by_inertia'] = nneg
            msg += f'  #neg(inertia)={nneg}'
        out['sectors'][''.join(map(str, ph))] = rec
        print(msg, flush=True)
    out['seconds'] = round(time.time() - t0, 1)
    print(f'  time {out["seconds"]}s')
    out['chain'] = chain
    json.dump(out, open(f'bloch_m{m}' + (('_ref' + '-'.join(map(str, chain))) if chain else '') + '.json', 'w'), indent=1)
