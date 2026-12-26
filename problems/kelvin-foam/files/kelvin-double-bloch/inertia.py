"""Sparse Sylvester-inertia check of the lowest constrained eigenvalues.

For the constrained problem H u + J^T mu = lam M u, J u = 0, the number of
eigenvalues below sigma equals n_neg(K_sigma) - rank J, where
K_sigma = [[H - sigma M, J^T], [J, 0]].  K_sigma is factored by SuperLU with a
symmetric (minimum-degree) ordering and diagonal pivots only; if the row and
column permutations agree, P K P^T = L D L^T and the signs of diag(U) = D give
the inertia.  Counts are taken at sigma = 0 and sigma = 0.99*lam1 (both 0 iff
the ARPACK value lam1 is the lower end of the spectrum) and just above the
lowest ARPACK cluster (ARPACK may miss multiplicities; the count is exact).

--tight adds counts at (1-1e-5)*lam1 and (1+1e-5)*lam_c (lam_c = top of the
ARPACK cluster): if they are 0 and the cluster count, every eigenvalue of the
lowest cluster, including any ARPACK missed, lies in that bracket.

python inertia.py m [all] [--chain 4,12] [--dense] [--tight]
"""
import sys, time
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from wpmesh import Mesh, relax, S_of
from bloch import ALL, REP, sector_mats, lowest, n_negative


def n_below(H, J, M, sigma):
    r = J.shape[0]
    K = sp.bmat([[H - sigma * sp.diags(M), sp.csr_matrix(J.T)], [sp.csr_matrix(J), None]]).tocsc()
    lu = spla.splu(K, permc_spec='MMD_AT_PLUS_A', diag_pivot_thresh=0.0,
                   options=dict(SymmetricMode=True))
    assert (lu.perm_r == lu.perm_c).all(), 'non-symmetric pivoting'
    d = lu.U.diagonal()
    return int((d < 0).sum()) - int(np.linalg.matrix_rank(J, 1e-10)), float(np.abs(d).min())


if __name__ == '__main__':
    m = int(sys.argv[1]); secs = ALL if 'all' in sys.argv else REP
    chain = [int(c) for c in sys.argv[sys.argv.index('--chain') + 1].split(',')] if '--chain' in sys.argv else []
    t0 = time.time()
    prev = None
    for c in chain:
        cmesh = Mesh(c, coarse=prev)
        cq, cp, cres = relax(cmesh, verbose=False)
        prev = (cmesh, cq)
    mesh = Mesh(m, coarse=prev)
    q, p, res = relax(mesh, verbose=False)
    A, V = mesh.area_vol(q)
    print(f'm={m} chain={chain} V={mesh.nv} dofs={mesh.ndof} S={S_of(A, mesh):.12f} '
          f'KKT res {res:.1e} vol dev {np.abs(V - 1).max():.1e}', flush=True)
    for ph in secs:
        H, J, M = sector_mats(mesh, q, p, ph)
        w, U, jres = lowest(H, J, M)
        i = int(np.argmax(np.diff(w) > 1e-4 * w[-1]))      # end of the lowest cluster
        sig = [0.0, 0.99 * w[0], 0.5 * (w[i] + w[i + 1])]
        if '--tight' in sys.argv:
            sig += [(1 - 1e-5) * w[0], (1 + 1e-5) * w[i]]
        res = [n_below(H, J, M, s) for s in sig]
        msg = (f'  sector {ph}: lowest {np.array2string(w[:i + 2], precision=7, max_line_width=200)}  '
               f'#below 0 = {res[0][0]}  #below 0.99*lam1 = {res[1][0]}  '
               f'#below {sig[2]:.4f} = {res[2][0]} (ARPACK cluster size {i + 1})  '
               f'min|pivot| {min(r[1] for r in res[:3]):.1e}')
        if '--tight' in sys.argv:
            msg += (f'  #below {sig[3]:.8f} = {res[3][0]}  #below {sig[4]:.8f} = {res[4][0]}'
                    f'  (min|pivot| {min(res[3][1], res[4][1]):.1e})')
        if '--dense' in sys.argv:
            msg += '  dense: ' + ', '.join(str(n_negative(H, J, M, s)[0]) for s in sig)
        print(msg, flush=True)
    print(f'  time {time.time() - t0:.1f}s', flush=True)
