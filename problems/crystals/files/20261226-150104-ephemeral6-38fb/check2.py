import numpy as np, mpmath as mp, lat
lat.set_precision(30, 1200)
mpf = mp.mpf
K = 30


def ck(k):
    return (1 if k % 2 == 0 else 0) - (1 if k % 3 == 0 else 0)


# --- c_k formula vs direct label enumeration (equal heights)
a = mpf('0.96'); l = mpf('0.57')
d1 = lat.diff_vs_alt(a, [l], [1], K)
d2 = sum(ck(k) * lat.G(a, k * l) for k in range(2, K + 1))
print('c_k formula vs labels', mp.nstr(d1 - d2, 3))

# --- section 5: three-step (0.5,0.5,0.6857), all + signs
for av in ('0.96', '0.975', '0.99'):
    d = lat.diff_vs_alt(mpf(av), [mpf('0.5'), mpf('0.5'), mpf('0.6857')], [1, 1, 1], 24)
    print('three-step a=%s diff' % av, mp.nstr(d, 10))

# --- section 5: sparse tall step, h=0.5618, every N=100000 steps +10
N = 100000; h = mpf('0.5618')
d = sum(ck(k) * ((N - k) * lat.G(a, k * h) + k * lat.G(a, k * h + 10)) for k in range(2, K + 1)) / N
print('sparse N=1e5 diff', mp.nstr(d, 13))


# --- section 6: moments and separately optimized energies
def moments(a, hs, eps, Kb=24, Kg0=None):
    """Per-atom M6, M12 (unordered pairs) for periodic step sequence; Bessel part to Kb steps."""
    a = mpf(a); A = a * a * mp.sqrt(3) / 2
    n = len(hs); per = n if n % 2 == 0 else 2 * n
    out = []
    for p in (3, 6):
        m = lat.inplane(p, a) / 2
        bes = mpf(0)
        for i in range(per):
            z = mpf(0); s = 0
            for k in range(1, Kb + 1):
                j = (i + k - 1) % n
                z += mpf(hs[j]); s += eps[(i + k - 1) % n]
                g0 = mp.pi / ((p - 1) * A * z ** (2 * p - 2))
                bes += lat.S(p, a, z, 0 if s % 3 == 0 else 1) - g0
        m += bes / per
        # g=0 part summed to infinity (float64 is enough at this size)
        hsf = np.array([float(x) for x in hs])
        tot = 0.0
        cs = np.concatenate([[0.0], np.cumsum(np.tile(hsf, 1 + (Kg0 or 200000) // n + 1))])
        kk = Kg0 or 200000
        for i in range(n):
            zz = cs[i + 1:i + 1 + kk] - cs[i]
            tot += np.sum(zz ** (2 - 2 * p))
            zl = zz[-1]; hbar = hsf.mean()
            tot += zl ** (3 - 2 * p) / ((2 * p - 3) * hbar) - zl ** (2 - 2 * p) / 2  # Euler-Maclaurin tail
        m += mp.pi / ((p - 1) * A) * mpf(tot / n)
        out.append(m)
    return out


h = mpf('0.56175')
for w in ([1, -1], [1, -1, 1], [1]):
    hs = [h] * len(w)
    M6, M12 = moments(a, hs, w)
    fixed = lat.diff_vs_alt(a, hs, w, K)
    print('word', w, 'fixed-scale diff', mp.nstr(fixed, 12), 'M6', mp.nstr(M6, 10), 'M12', mp.nstr(M12, 10),
          'E*', mp.nstr(-M6 ** 2 / M12, 10))

# --- section 6: N=1001 reversal example
N = 1001
hs = [mpf('0.5619'), mpf('0.5619')] + [mpf('0.96')] * (N - 2)
eps = [1] + [1 if j % 2 == 1 else -1 for j in range(1, N)]
alt = [1 if j % 2 == 0 else -1 for j in range(2 * N)]
hs2 = hs + hs
Mo6, Mo12 = moments(a, hs, eps, Kb=18, Kg0=60000)
X, Y = moments(a, hs2, alt, Kb=18, Kg0=60000)
u = X - Mo6; v = Y - Mo12
y0 = X / Y
C = 2 * u * y0 - v * y0 ** 2
sep = -Mo6 ** 2 / Mo12 + X ** 2 / Y
print('N=1001 y0', mp.nstr(y0, 10), 'orig-scale', mp.nstr(2 * u - v, 10), 'C', mp.nstr(C, 10),
      'separately', mp.nstr(sep, 10), 'formula', mp.nstr(C - (u - v * y0) ** 2 / (Y - v), 10))
print('direct fixed-scale via labels', mp.nstr(lat.diff_vs_alt(a, hs, eps, 18), 10))
