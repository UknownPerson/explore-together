"""72 equal-area sky regions (first star: 12 RA x 6 sin(dec)); drop one from both tables, h=0.05."""
import numpy as np
from analysis import load, chain, extra_term

m, s = load("main"), load("shift")
sm, cm = chain(m)
ss, cs = chain(s)
reg = lambda d: (np.floor(d["ra1"] / 30).astype(int) % 12) * 6 + np.clip(
    np.floor((np.sin(np.radians(d["dec1"])) + 1) * 3).astype(int), 0, 5)
rm, rs = reg(m), reg(s)
ch = []
for r in range(72):
    km, ks = rm != r, rs != r
    Q, F, SQ, SF = cm["Q"] & km, cm["F"] & km, cs["Q"] & ks, cs["F"] & ks
    U = Q & ~F
    E = extra_term(np.log10(sm[U]), np.log10(sm[F]), np.log10(ss[SF]), 0.05, 0.05 / 40)
    ch.append(100 * ((SF.sum() + E) - SQ.sum()) / Q.sum())
ch = np.array(ch)
print("LOO h=0.05 change (pp): all negative:", bool(np.all(ch < 0)), " range %.5f .. %.5f" % (ch.min(), ch.max()))
