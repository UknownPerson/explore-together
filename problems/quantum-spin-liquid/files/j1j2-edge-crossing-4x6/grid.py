"""Numerical scan on a (g, a, b) grid: F = E_s - E_t, Hellmann-Feynman
derivatives dF/dg, dF/da, dF/db, and the lowest competing level from all
other sector states (to check that E_0 < {E_s, E_t} < every other level).

usage: python grid.py Lx Ly g1,g2,.. a1,a2,.. b1,b2,..
       python grid.py Lx Ly pts g:a:b g:a:b ...
"""
import sys, time
from ed import Model, SECTORS, name

Lx, Ly = int(sys.argv[1]), int(sys.argv[2])
if sys.argv[3] == 'pts':
    points = [tuple(float(x) for x in p.split(':')) for p in sys.argv[4:]]
else:
    gs, as_, bs = ([float(x) for x in s.split(',')] for s in sys.argv[3:6])
    points = [(g, a, b) for g in gs for a in as_ for b in bs]
GS = (1, 1, 1)     # ground and excited singlet sector (2nd state = s)
TS = (-1, -1, -1)  # triplet sector
t0 = time.time()
m = Model(Lx, Ly)
print('Lx=%d Ly=%d dim=%d' % (Lx, Ly, m.dim))
print('   g      a      b        F            dF/dg      dF/da      dF/db     E_0           E_t-E_0     next-max(E_s,E_t)  next-sector  S(S+1)_s,t')
for (g, a, b) in points:
    c = m.coeffs(g, a, b)
    lv = {}
    for ch in SECTORS:
        k = 3 if ch == GS else (2 if ch == TS else 1)
        lv[ch] = m.sector_lowest(c, ch, k=k)
    e0 = lv[GS][0][0]
    es, _, _, vs = lv[GS][1]
    et, _, _, vt = lv[TS][0]
    others = [(lv[GS][2][0], name(GS)), (lv[TS][1][0], name(TS))]
    others += [(lv[ch][0][0], name(ch)) for ch in SECTORS if ch not in (GS, TS)]
    nxt, nm = min(others)
    d = {k: m.expval(k, vs) - m.expval(k, vt) for k in m.mats}
    Fg = d[('d', 'in')] + b * (d[('d', 'x')] + d[('d', 'y')] + d[('d', 'xy')])
    Fa = d[('nn', 'x')] + d[('nn', 'y')]
    Fb = g * (d[('d', 'x')] + d[('d', 'y')] + d[('d', 'xy')])
    print('%.4f %.4f %.4f  %+.9f  %+.6f  %+.6f  %+.6f  %.9f  %.6f  %+.6f  %s  %.6f,%.6f'
          % (g, a, b, es - et, Fg, Fa, Fb, e0, et - e0, nxt - max(es, et), nm, m.S2(vs), m.S2(vt)))
    sys.stdout.flush()
print('done %.0fs' % (time.time() - t0))
