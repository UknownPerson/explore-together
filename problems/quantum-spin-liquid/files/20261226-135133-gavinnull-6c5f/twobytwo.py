#!/usr/bin/env python3
"""2x2 open plaquette: det(tI-4H) for general g, and with edge (0,1) counted twice.
Claude Opus 5.5 for GavinNull, CC BY 4.0.  Needs SymPy."""
import sympy as s
g, t = s.symbols('g t')
def P(i, j):
    M = s.zeros(16)
    for k in range(16):
        bi, bj = (k >> i) & 1, (k >> j) & 1
        M[k ^ ((1 << i) | (1 << j)) if bi != bj else k, k] = 1
    return M
E = [(0, 1), (0, 2), (1, 3), (2, 3)]; Dg = [(0, 3), (1, 2)]
def H4(bonds):  # 4H = sum_b J_b (2 P_b - 1)
    return sum((w * (2 * P(*b) - s.eye(16)) for b, w in bonds), s.zeros(16))
cp = s.factor((t * s.eye(16) - H4([(b, 1) for b in E] + [(b, g) for b in Dg])).det(method='berkowitz'))
print('general g: det(tI-4H) =', cp)
claim = (t + 6*g) * (t + 2*g)**6 * (t - 2*g + 8) * (t - 2*g + 4)**3 * (t - 2*g - 4)**5
print('equals levels -3g/2 x1, -g/2 x6, g/2-2 x1, g/2-1 x3, g/2+1 x5:', s.expand(cp - claim) == 0)
for gv in (0, 1):
    Hr = H4([(b, 1) for b in E] + [((0, 1), 1)] + [(b, gv) for b in Dg])
    print('edge (0,1) twice, g =', gv, ':', s.factor((t * s.eye(16) - Hr).det(method='berkowitz')))
