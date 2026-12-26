"""Nonlinear check on the explicit 16-cell box (4 x 2 x 2):
 (a) control: the same deformation in both 8-cell groups gives exactly the
     8-cell area per bubble;
 (b) the lowest antiperiodic (sector 100) eigenmode, scaled to max vertex
     displacement eps, volumes restored by Gauss-Newton; area change for +eps
     and -eps compared with the quadratic prediction.
python plusminus.py m
"""
import sys
import numpy as np
from wpmesh import Mesh, relax, S_of
from bloch import sector_mats, lowest

m = int(sys.argv[1])
m8 = Mesh(m); q8, p8, _ = relax(m8, verbose=False)
m16 = Mesh(m, (2, 1, 1))
key8 = {tuple(np.round(P, 6) % 2.0): g for g, P in enumerate(m8.P)}
gmap = np.array([key8[tuple(np.round(P % 2.0, 6) % 2.0)] for P in m16.P])
copy = np.round((m16.P[:, 0] - m8.P[gmap, 0]) / 2.0).astype(int)
sgn = 1.0 - 2.0 * (copy % 2)


def lift(U8, s):
    """X-space field on 16-mesh from 8-mesh X-space field (s = per-vertex sign)."""
    return (s[:, None] * U8[gmap]).ravel()


# equilibrium of the 16-cell box = replicated 8-cell equilibrium
q16 = m16.B.T @ lift(m8.X(q8) - m8.P, np.ones(m16.nv))
assert np.abs(m16.B @ q16 - lift(m8.X(q8) - m8.P, np.ones(m16.nv))).max() < 1e-12
p16 = np.concatenate([p8, p8])
A8, _ = m8.area_vol(q8); A16, V16 = m16.area_vol(q16)
d16 = m16.derivs(q16, p16)
print(f'm={m}: 8-cell S={S_of(A8, m8):.13f}; 16-cell S={S_of(A16, m16):.13f}; '
      f'|grad L16|={np.abs(d16["gA"] - d16["J"].T @ p16).max():.1e}, vol dev {np.abs(V16 - 1).max():.1e}')


def restore(mesh, q, ncon):
    for _ in range(30):
        A, V = mesh.area_vol(q)
        r = V[:ncon] - 1.0
        if np.abs(r).max() < 1e-14:
            break
        J = mesh.derivs(q, np.zeros(mesh.ncell), need_hess=False)['J'][:ncon]
        q = q - J.T @ np.linalg.solve(J @ J.T, r)
    A, V = mesh.area_vol(q)
    return q, A, np.abs(V - 1).max()


# (a) same deformation in both groups
rng = np.random.default_rng(3)
w8 = 0.02 * rng.standard_normal(m8.ndof)
qa8, Aa8, e8 = restore(m8, q8 + w8, 7)
qa16 = m16.B.T @ lift(m8.X(qa8) - m8.P, np.ones(m16.nv))
Aa16, Va16 = m16.area_vol(qa16)
print(f'(a) identical random deformation (volumes restored): A8={Aa8:.13f}, A16/2={Aa16 / 2:.13f}, '
      f'diff {Aa16 / 2 - Aa8:.1e}; 16-cell vol dev {np.abs(Va16 - 1).max():.1e}')

# (b) lowest antiperiodic mode
H, J, M = sector_mats(m8, q8, p8, (1, 0, 0))
w, U, _ = lowest(H, J, M, k=4)
u8 = U[:, 0]
X16 = lift((m8.B @ u8).reshape(-1, 3), sgn)
v = m16.B.T @ X16
assert np.abs(m16.B @ v - X16).max() < 1e-12
v /= np.abs((m16.B @ v).reshape(-1, 3)).max(axis=0).max()
J16 = d16['J']
print(f'(b) lowest sector-100 eigenvalue {w[0]:.7f}; |J16 v| = {np.abs(J16 @ v).max():.1e}; '
      f'v^T H16 v = {v @ (d16["H"] @ v):.6f}')
for eps in [0.04, 0.02, 0.01, -0.01, -0.02, -0.04]:
    qe, Ae, ev = restore(m16, q16 + eps * v, 15)
    pred = 0.5 * eps ** 2 * (v @ (d16['H'] @ v))
    print(f'   eps={eps:+.2f}: dA = {Ae - A16:+.6e}  quadratic prediction {pred:.6e}  ratio {(Ae - A16) / pred:.4f}  vol dev {ev:.0e}')
