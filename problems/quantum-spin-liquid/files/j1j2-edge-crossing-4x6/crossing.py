"""Singlet-triplet crossing F = E_s - E_t = 0 along one parameter, found by
Newton steps with Hellmann-Feynman derivatives, then a +-1e-11 sign bracket.
At the root, prints bond-class expectation values and the linear sensitivity
of the g-crossing to every wrap-bond class.

usage: python crossing.py Lx Ly VAR=start S_SECTOR:n T_SECTOR:n [key=val ...]
  VAR in g, a, b, t (t sets a=b=t); fixed keys: g, a, b, ax, ay, bx, by, bxy.
  sector e.g. Rx+Ry+F+:1 = 2nd-lowest state of that sector.
"""
import sys, time
from ed import Model, name


def parse_sector(s):
    nm, n = s.split(':')
    ch = (1 if nm[2] == '+' else -1, 1 if nm[5] == '+' else -1, 1 if nm[7] == '+' else -1)
    assert name(ch) == nm, (nm, name(ch))
    return ch, int(n)


def state(m, c, spec):
    ch, n = spec
    return m.sector_lowest(c, ch, k=n + 1)[n]


def ev(m, coefs, v):
    return sum(cf * m.expval(k, v) for k, cf in coefs.items() if cf != 0.0)


def main():
    Lx, Ly = int(sys.argv[1]), int(sys.argv[2])
    var, x = sys.argv[3].split('=')
    x = float(x)
    ss, ts = parse_sector(sys.argv[4]), parse_sector(sys.argv[5])
    fixed = {}
    for s in sys.argv[6:]:
        k, v = s.split('=')
        fixed[k] = float(v)

    def coeffs(xv):
        kw = dict(fixed)
        if var == 't':
            kw['a'] = kw['b'] = xv
        else:
            kw[var] = xv
        g = kw.pop('g')
        return m.coeffs(g, **kw)

    def dcoef(xv):   # coefficients are affine in the variable
        c1, c0 = coeffs(xv + 1.0), coeffs(xv)
        return {k: c1[k] - c0[k] for k in c1}

    t0 = time.time()
    m = Model(Lx, Ly)
    print('Lx=%d Ly=%d dim=%d var %s fixed %s  singlet %s  triplet %s'
          % (Lx, Ly, m.dim, var, fixed, sys.argv[4], sys.argv[5]))
    for it in range(10):
        c = coeffs(x)
        es, rs, _, vs = state(m, c, ss)
        et, rt, _, vt = state(m, c, ts)
        F = es - et
        dc = dcoef(x)
        Fx = ev(m, dc, vs) - ev(m, dc, vt)
        print(' it %d %s=%.13f F=%+.3e dF/d%s=%.6f resid %.1e %.1e  (%.0fs)'
              % (it, var, x, F, var, Fx, rs, rt, time.time() - t0))
        sys.stdout.flush()
        step = -F / Fx
        x += step
        if abs(step) < 2e-12:
            break
    h = 1e-11
    out = []
    for xx in (x - h, x + h):
        c = coeffs(xx)
        es, rs, _, vs = state(m, c, ss)
        et, rt, _, vt = state(m, c, ts)
        out.append((xx, es - et))
        print(' bracket %s=%.13f F=%+.4e resid %.1e %.1e' % (var, xx, es - et, rs, rt))
    print('ROOT %s in (%.11f, %.11f) signs %s %s' % (var, out[0][0], out[1][0],
          '+' if out[0][1] > 0 else '-', '+' if out[1][1] > 0 else '-'))
    c = coeffs(x)
    es, rs, _, vs = state(m, c, ss)
    et, rt, _, vt = state(m, c, ts)
    line = 'at root: E_s=%.12f E_t=%.12f' % (es, et)
    if ss[1] == 1:
        e0 = state(m, c, (ss[0], 0))[0]
        line += ' E_0=%.12f gap=%.9f' % (e0, et - e0)
    print(line)
    print('  class  bonds  <s|sum SiSj|s>  <t|sum SiSj|t>  difference')
    dF = {}
    for k in sorted(m.mats):
        d = m.expval(k, vs) - m.expval(k, vt)
        dF[k] = d
        print('  %-12s %3d  %+.10f  %+.10f  %+.10f' % (k, len(m.classes[k]), m.expval(k, vs), m.expval(k, vt), d))
    # sensitivity of the g-crossing (fixed other ratios) to each wrap class
    kwb = dict(fixed)
    if var == 't':
        kwb['a'] = kwb['b'] = x
    else:
        kwb[var] = x
    gg = kwb.pop('g')
    c1, c0 = m.coeffs(gg + 1.0, **kwb), m.coeffs(gg, **kwb)
    Fg = sum((c1[k] - c0[k]) * dF[k] for k in dF)
    print('  dF/dg = %.10f' % Fg)
    sens = {
        'a (all wrap NN)': dF[('nn', 'x')] + dF[('nn', 'y')],
        'ax (x-wrap NN)': dF[('nn', 'x')],
        'ay (y-wrap NN)': dF[('nn', 'y')],
        'b (all wrap diag)': gg * (dF[('d', 'x')] + dF[('d', 'y')] + dF[('d', 'xy')]),
        'bx (x-wrap diag)': gg * dF[('d', 'x')],
        'by (y-wrap diag)': gg * dF[('d', 'y')],
        'bxy (corner diag)': gg * dF[('d', 'xy')],
    }
    for k, v in sens.items():
        print('  dg_c/d%-20s = %+.8f   (dF = %+.8f)' % (k, -v / Fg, v))
    print('done %.0fs' % (time.time() - t0))


if __name__ == '__main__':
    main()
