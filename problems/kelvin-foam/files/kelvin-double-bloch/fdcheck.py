import numpy as np
from wpmesh import Mesh
mesh = Mesh(2)
rng = np.random.default_rng(0)
q = 1e-3 * rng.standard_normal(mesh.ndof)
p = rng.standard_normal(mesh.ncell)
d = mesh.derivs(q, p)
v = rng.standard_normal(mesh.ndof)
h = 1e-5
def L(x):
    A, V = mesh.area_vol(x); return A - p @ V
A1, V1 = mesh.area_vol(q + h * v); A2, V2 = mesh.area_vol(q - h * v)
print('dA', (A1 - A2) / (2 * h), d['gA'] @ v)
print('dV', (V1 - V2) / (2 * h), d['J'] @ v)
print('d2L', (L(q + h * v) - 2 * L(q) + L(q - h * v)) / h**2, v @ (d['H'] @ v))
