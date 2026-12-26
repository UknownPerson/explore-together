"""Compare explicit 16-cell supercell spectrum with the union of the two
Bloch sectors of the 8-cell mesh.  python supercell_check.py m nx ny nz"""
import sys
import numpy as np
import scipy.linalg as sla
from wpmesh import Mesh, relax, S_of

m = int(sys.argv[1]); rep = tuple(int(a) for a in sys.argv[2:5])


def cspec(mesh, q, p, phase=None):
    d = mesh.derivs(q, p, phase=phase)
    H = d['H'].toarray(); J = d['J']
    Z = sla.null_space(J, rcond=1e-10)
    M = mesh.mass(q)
    return np.linalg.matrix_rank(J, 1e-10), sla.eigh(Z.T @ H @ Z, Z.T @ (M[:, None] * Z), eigvals_only=True)


m8 = Mesh(m); q8, p8, _ = relax(m8, verbose=False)
A8, _ = m8.area_vol(q8)
m16 = Mesh(m, rep); q16, p16, _ = relax(m16, verbose=False)
A16, _ = m16.area_vol(q16)
print(f'8-cell: S={S_of(A8, m8):.13f}  A={A8:.13f}')
print(f'{m16.ncell}-cell: S={S_of(A16, m16):.13f}  A/{m16.ncell // 8}={A16 / (m16.ncell // 8):.13f}  dofs {m16.ndof} vs {m8.ndof}')
r16, w16 = cspec(m16, q16, p16)
phases = [np.array(ph) for ph in np.ndindex(*[min(r, 2) for r in rep])]
ws = []
for ph in phases:
    r, w = cspec(m8, q8, p8, tuple(ph))
    print(f'  sector {tuple(ph)}: rank J {r}, lowest {np.round(w[:4], 6)}')
    ws.append(w)
wu = np.sort(np.concatenate(ws))
print(f'supercell rank J {r16}; lowest {np.round(w16[:8], 6)}')
print(f'union of sectors (scaled mass: identical) lowest {np.round(wu[:8], 6)}')
print('max |difference| over full spectrum:', np.abs(np.sort(w16) - wu).max() if len(w16) == len(wu) else ('size', len(w16), len(wu)))
