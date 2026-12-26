"""Dense log-grid scan of E(h)-1770 for h in [0.01, 20] (numerical, not a proof)."""
import numpy as np
from analysis import load, chain, extra_term

m, s = load("main"), load("shift")
sm, cm = chain(m)
ss, cs = chain(s)
Q, F = cm["Q"], cm["F"]
U = Q & ~F
xF, xU, xS = np.log10(sm[F]), np.log10(sm[U]), np.log10(ss[cs["F"]])
lost = cs["Q"].sum() - cs["F"].sum()
hs = np.geomspace(0.01, 20, 241)
E = np.array([extra_term(xU, xF, xS, h, min(h / 80, 1e-3)) for h in hs])
d = E - lost
sign_changes = np.where(np.diff(np.sign(d)) != 0)[0]
print("lost", lost, "grid points", len(hs))
print("sign changes between:", [(round(hs[i], 5), round(hs[i + 1], 5)) for i in sign_changes])
print("min E on grid %.3f at h=%.4f; max E for h<0.69: %.3f" % (E.min(), hs[E.argmin()], E[hs < 0.69].max()))
print("E monotone increasing for h>0.2 on grid:", bool(np.all(np.diff(E[hs > 0.2]) > 0)))
# bisection of the crossing
lo, hi = 0.69, 0.71
for _ in range(30):
    mid = 0.5 * (lo + hi)
    if extra_term(xU, xF, xS, mid, mid / 2000) < lost:
        lo = mid
    else:
        hi = mid
print("crossing h in [%.6f, %.6f]" % (lo, hi))
