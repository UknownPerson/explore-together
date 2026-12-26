"""Independent certificate checks for lj-stacking-threshold (ball arithmetic, python-flint).

Usage: python cert.py [section ...]
  sections: const c4 deriv endpoints hundred thm2 examples uneven avg controls realspace
Every printed inequality is evaluated with Arb balls; 'ok' means the whole ball is on the
claimed side. Edge-length intervals are covered by closed sub-boxes (balls) of a.
"""
import sys
import time
from flint import arb, fmpq, ctx
import ljf
from ljf import F, G, T, Gz, Ga, S, ck, ball

Q = lambda p, q=1: arb(fmpq(p, q))
L = fmpq(561807, 10**6)
U = fmpq(561808, 10**6)
LU = ball((561807, 10**6), (561808, 10**6))
t = Q(1, 50)
A0, A1 = fmpq(96, 100), fmpq(99, 100)


def abox(n):
    """n closed balls covering [0.96, 0.99]."""
    w = (A1 - A0) / n
    return [arb(A0 + i * w).union(arb(A0 + (i + 1) * w)) for i in range(n)]


def show(name, x, ok):
    print(f"{name:44s} {x.str(12, radius=False) if hasattr(x, 'str') else x}  {'ok' if ok else 'FAIL'}")
    return ok


def B(a, l, K=24):
    s = arb(0)
    for k in range(2, K + 1):
        c = ck(k, k)
        if c:
            s += c * G(k * l, a)
    # |c_k G(kl)| <= 2F3 + F6 <= 3 F3... use 2F3+F6 at Kl, decaying by e^{-7l}<=t per step
    tl = (2 * F(3, K * l, a) + F(6, K * l, a)) * t / (1 - t)
    return s + arb(-tl.upper()).union(tl.upper())


def sec_const():
    ctx.prec = 128
    ljf.set_qmax(225)
    rho = 1 / (1 - t) ** 2 - 1                       # sum_{k>=3} (k-1) t^{k-2}
    S4 = 16 / (1 - t) + 8 * t / (1 - t) ** 2 + t * (1 + t) / (1 - t) ** 3
    edge_fac = 3 * (2 / (1 - t) + t / (1 - t) ** 2)
    print("decay: e^{7L} =", (7 * arb(L)).exp().str(8), "> 50:", (7 * arb(L)).exp() > 50,
          "; c_min = 4pi/(sqrt3*0.99) =", (4 * arb.pi() / (arb(3).sqrt() * Q(99, 100))).str(6))
    worst = {}
    allok = True
    for a in abox(300):
        g2 = G(2 * LU, a)
        g12, t12 = G(Q(6, 5), a), T(Q(6, 5), a)
        vals = {
            "C8 G(2l)>0, l in [L,U]": g2,
            "C1 G(1.2)-G(2l)": g12 - g2,
            "C2 F4(3L)-F7(3L)": F(4, 3 * arb(L), a) - F(7, 3 * arb(L), a),
            "C3 G(3U)-G(1.2+L)-3sum(k-2)T(kL)": G(3 * arb(U), a) - G(Q(6, 5) + arb(L), a)
                - edge_fac * T(4 * arb(L), a),
            "C5 G(1.2)-rho*T(1.2)": g12 - rho * t12,
            "C5' G(1.2)/T(1.2)": g12 / t12,
        }
        for k, v in vals.items():
            lo = v.lower()
            if k not in worst or lo < worst[k]:
                worst[k] = lo
            allok &= bool(v > 0)
    for k, v in worst.items():
        show(k + " (min lower)", v, v > 0)
    print("rho =", rho.str(8), " 2.4-L < 1.84:", 2.4 - float(L) < 1.84)
    print("ALL CONST", "ok" if allok else "FAIL")


def sec_c4():
    """on [3L, 1.84] the triple-window gain -G_z must beat the 4+-step positive loss."""
    ctx.prec = 128
    ljf.set_qmax(225)
    S4 = 16 / (1 - t) + 8 * t / (1 - t) ** 2 + t * (1 + t) / (1 - t) ** 3
    allok = True
    gmin, lmax = None, None
    for a in abox(10):
        loss = 12 * arb(U) * F(4, 4 * arb(L), a) * S4
        n = 60
        z0, z1 = 3 * L, fmpq(184, 100)
        for j in range(n):
            zb = arb(z0 + (z1 - z0) * j / n).union(arb(z0 + (z1 - z0) * (j + 1) / n))
            g = -Gz(zb, a)
            gmin = g.lower() if gmin is None or g.lower() < gmin else gmin
            allok &= bool(g - loss > 0)
        lmax = loss.upper() if lmax is None or loss.upper() > lmax else lmax
    show("C4 min -G_z on [3L,1.84]", gmin, gmin > 0)
    show("C4 max 12U F4(4L) S4 (loss/unit delta)", lmax, True)
    show("C4 gain-loss", gmin - lmax, gmin - lmax > 0)
    print("ALL C4 BOXES", "ok" if allok else "FAIL")


def sec_deriv():
    """dB/dl > 0 and dB/da > 0 on [0.96,0.99] x [L,U]."""
    ctx.prec = 128
    ljf.set_qmax(225)
    K = 20
    lo_l, lo_a = None, None
    for a in abox(60):
        dl = arb(0)
        da = arb(0)
        for k in range(2, K + 1):
            c = ck(k, k)
            if c:
                z = k * LU
                dl += c * k * Gz(z, a)
                da += c * Ga(z, a)
        zK = (K + 1) * arb(L)
        r = (Q(K + 2, K + 1)) ** 2 * t
        f4, f3 = F(4, zK, a), F(3, zK, a)
        tail_l = 24 * arb(U) * f4 * (K + 1) ** 2 / (1 - r)
        tail_a = 12 / Q(96, 100) * (3 * f3 / (1 - t) + 2 * arb(U) ** 2 * f4 * (K + 1) ** 2 / (1 - r))
        dl -= tail_l.upper()
        da -= tail_a.upper()
        lo_l = dl.lower() if lo_l is None or dl.lower() < lo_l else lo_l
        lo_a = da.lower() if lo_a is None or da.lower() < lo_a else lo_a
    show("dB/dl min over box", lo_l, lo_l > 0)
    show("dB/da min over box", lo_a, lo_a > 0)


def sec_endpoints():
    ctx.prec = 256
    ljf.set_qmax(400)
    a = Q(96, 100)
    for num, sign in [(561807, -1), (561808, 1)]:
        v = B(a, Q(num, 10**6))
        show(f"B(0.96,{num}e-6)", v, (v < 0) if sign < 0 else (v > 0))
    for num, sign in [(561807233054251, -1), (561807233054252, 1)]:
        v = B(a, Q(num, 10**15))
        show(f"B(0.96,{num}e-15)", v, (v < 0) if sign < 0 else (v > 0))
    for num in [561807233054250, 561807233054253]:
        v = B(a, Q(num, 10**15))
        print(f"  control B(0.96,{num}e-15) = {v.str(5)}")
    # value of l0 to 30 digits by bisection on B (ball signs decide)
    lo, hi = fmpq(561807233054251, 10**15), fmpq(561807233054252, 10**15)
    for _ in range(60):
        mid = (lo + hi) / 2
        v = B(a, arb(mid))
        if v < 0:
            lo = mid
        elif v > 0:
            hi = mid
        else:
            break
    # print the exact bracket rounded outward to 30 decimals (floor lo, ceil hi)
    s = 10 ** 30
    flo = int(lo.p) * s // int(lo.q)
    chi = -(-int(hi.p) * s // int(hi.q))
    print(f"  bisection width {float(hi - lo):.2e}; l0 in [0.{flo}, 0.{chi}] (outward-rounded)")


H_LO = "0.5618072330542514479220371104611549532069145414403140422940985947705292202652616196116785425505757564"
H_HI = H_LO[:-1] + "5"


def frac(s):
    ip, fp = s.split(".")
    return fmpq(int(ip + fp), 10 ** len(fp))


def sec_hundred():
    ctx.prec = 480
    ljf.set_qmax(1200)
    a = Q(96, 100)
    lo, hi = frac(H_LO), frac(H_HI)
    vl, vh = B(a, arb(lo), K=72), B(a, arb(hi), K=72)
    show("B(0.96, 100-digit left) * 1e112", vl * arb(10) ** 112, vl < 0)
    show("B(0.96, 100-digit right) * 1e112", vh * arb(10) ** 112, vh > 0)
    d = fmpq(1, 10**100)
    c1, c2 = B(a, arb(lo - d), K=72), B(a, arb(hi + d), K=72)
    c3, c4 = B(a, arb(lo + d), K=72), B(a, arb(hi - d), K=72)
    print("  control left-1e-100 negative:", c1 < 0, " right+1e-100 positive:", c2 > 0)
    print("  control shifted bracket [lo+d, hi+d]: left value positive ->", c3 > 0, "(bracket fails)")
    print("  control shifted bracket [lo-d, hi-d]: right value negative ->", c4 < 0, "(bracket fails)")


def tri_zeta(s):
    """sum over nonzero unit triangular lattice |x|^{-2s} = 6 zeta(s) L(s, chi_-3)."""
    Ls = (arb(s).zeta(Q(1, 3)) - arb(s).zeta(Q(2, 3))) / arb(3) ** s
    return 6 * arb(s).zeta() * Ls


def sec_thm2():
    ctx.prec = 128
    ljf.set_qmax(225)
    a = Q(96, 100)
    A = arb(3).sqrt() / 2 * a * a
    print("L(3,chi) check:", ((tri_zeta(3) / 6 / arb(3).zeta()) - 4 * arb.pi() ** 3 / (81 * arb(3).sqrt())).str(5))
    b = Q(54, 100)
    intra = tri_zeta(3) / (2 * a ** 6)
    first = S(3, b, a, 1)
    K = 60
    rest = sum((S(3, k * b, a, 0) for k in range(2, K + 1)), arb(0))
    # k > K: g=0 part in closed form, Bessel part bounded by decay from z=(K+1)b
    g0 = arb.pi() / (2 * A) * b ** -4 * (arb(4).zeta() - sum((arb(k) ** -4 for k in range(1, K + 1)), arb(0)))
    so, sn, tt = ljf.lattice_parts(3, (K + 1) * b, a)
    bes = 2 * arb.pi() / 2 * (so + sn + tt) / A / (1 - (-7 * b).exp())
    m6 = intra + first + rest + g0 + arb(0).union(bes.upper())
    show("M6 envelope (a=0.96, b=0.54) < 22", m6, m6 < 22)
    loss = Q(40, 39) ** 2 - 1
    worst, wn = None, None
    for n in range(54, 97):
        if n < 96:
            hmax = Q(110 * (n + 1), 10000)
            m12 = 3 / a ** 12 + 3 / (a * a / 3 + hmax ** 2) ** 6
        else:
            m12 = 3 / a ** 12
        z = Q(2 * n, 100)
        q = 22 / m12 * F(6, z, a) / T(z, a)
        if worst is None or q.upper() > worst:
            worst, wn = q.upper(), n
        if n in (54, 71, 96):
            print(f"  n={n} q bound {q.str(10)}")
    show(f"max q bound (n={wn})", worst, True)
    show("1 - q_max - ((40/39)^2-1) > 0", 1 - worst - loss, 1 - worst - loss > 0)
    print("  e^{7*0.54} > 40:", (7 * b).exp() > 40)
    # control: same band criterion with height ratio 1.71 (0.96/0.5619) instead of 1.1, b in [0.56,0.57]
    m12c = 3 / a ** 12 + 3 / (a * a / 3 + (Q(171, 100) * Q(57, 100)) ** 2) ** 6
    qc = 22 / m12c * F(6, Q(112, 100), a) / T(Q(112, 100), a)
    print("  control ratio 1.71, b in [0.56,0.57]: q bound", qc.str(6), "-> criterion",
          "fails" if qc + loss >= 1 else "passes")


def word_moments(p, a, h, word, K=60):
    """per-atom M_p for equal step height h and a periodic sign word (unrolled)."""
    A = arb(3).sqrt() / 2 * a * a
    N = len(word)
    tot = arb(0)
    for i in range(N):
        s_ = 0
        for k in range(1, K + 1):
            s_ += word[(i + k - 1) % N]
            tot += S(p, k * h, a, 0 if s_ % 3 == 0 else 1)
    tot /= N
    g0 = arb.pi() / ((p - 1) * A) * h ** (2 - 2 * p) * (arb(K) ** (3 - 2 * p)) / (2 * p - 3)
    so, sn, tt = ljf.lattice_parts(p, (K + 1) * h, a)
    bes = 2 * arb.pi() / ljf.fact(p - 1) * (so + sn + tt) / A / (1 - (-7 * h).exp())
    return tri_zeta(p) / (2 * a ** (2 * p)) + tot + arb(0).union((g0 + bes).upper())


def sec_examples():
    ctx.prec = 128
    ljf.set_qmax(225)
    a = Q(96, 100)
    h = Q(2247, 4000)
    for word in [(1, -1), (1, -1, 1), (1,)]:
        m6, m12 = word_moments(3, a, h, word), word_moments(6, a, h, word)
        print(f"  word {word}: fixed E = {(m12 - 2 * m6).str(10)}  optimised E = {(-(m6 ** 2) / m12).str(8)}")
    # fixed-scale differences by coordination sums
    for word, hs in [((1, -1, 1), [h]), ((1,), [h, Q(5618, 10000)])]:
        N = max(len(word), len(hs))
        N = N * len(word) * len(hs) // N if N % len(word) or N % len(hs) else N
        tot = arb(0)
        for i in range(N):
            z = arb(0)
            s_ = 0
            for k in range(1, 30):
                z += hs[(i + k - 1) % len(hs)]
                s_ += word[(i + k - 1) % len(word)]
                if k >= 2:
                    c = ck(k, s_)
                    if c:
                        tot += c * G(z, a)
        print(f"  fixed delta word {word} heights {[x.str(6, radius=False) for x in hs]}: {(tot / N).str(10)}")

def alt_moments(p, a, hs, N, kmax_exact):
    """per-atom M_p for the alternating stack with step heights hs (period N)."""
    A = arb(3).sqrt() / 2 * a * a
    intra = tri_zeta(p) / (2 * a ** (2 * p))
    # far-field Bessel bound: terms decay at least e^{-7 b}; reference at z = 25
    so, sn, tt = ljf.lattice_parts(p, Q(25), a)
    ref = 2 * arb.pi() / ljf.fact(p - 1) * (so + sn + tt) / A
    tot = arb(0)
    prefix = [arb(0)]
    for h in hs:
        prefix.append(prefix[-1] + h)
    cache = {}
    for k in range(1, kmax_exact + 1):
        acc = arb(0)
        cnt = {}
        for i in range(N):
            j = i + k
            z = prefix[min(j, N)] - prefix[i] if j <= N else (prefix[N] - prefix[i]) + prefix[j - N]
            key = z.mid().str(30)
            cnt.setdefault(key, [z, 0])[1] += 1
        for key, (z, m) in cnt.items():
            ck_ = (key, k % 2)
            if ck_ not in cache:
                if z.lower() > 25:
                    g0 = arb.pi() * z ** (2 - 2 * p) / (p - 1) / A
                    e = ref.upper() * (-7 * (z - 25)).exp().upper()
                    cache[ck_] = g0 + arb(-e).union(e)
                else:
                    cache[ck_] = S(p, z, a, k % 2)
            acc += m * cache[ck_]
        tot += acc / N
    # k > kmax_exact (>= 31): every window height >= 0.9335 k (at most 2k/N+2 short steps);
    # 0 < S <= g=0 term + Bessel part, the latter below ref * e^{-7(z-25)} with z > 29
    kk = kmax_exact + 1
    g0tail = arb.pi() / ((p - 1) * A) * Q(9335, 10000) ** (2 - 2 * p) * (arb(kk - 1) ** (3 - 2 * p)) / (2 * p - 3)
    tot += arb(0).union((g0tail + ref * 2).upper())
    return intra + tot


def sec_uneven():
    ctx.prec = 128
    ljf.set_qmax(225)
    a = Q(96, 100)
    N = 1001
    hs = [Q(5619, 10000)] * 2 + [Q(96, 100)] * (N - 2)
    signs = [1, 1] + [(-1) ** (j + 1) for j in range(2, N)]
    assert signs[1] == 1 and signs[2] == -1 and signs[N - 1] == -1
    # moment differences u = alt - orig for M6, v for M12 (per atom)
    u = arb(0)
    v = arb(0)
    prefix = [0]
    for s_ in signs:
        prefix.append(prefix[-1] + s_)
    pre_h = [arb(0)]
    for h in hs:
        pre_h.append(pre_h[-1] + h)
    groups = {}
    KMAX = 60
    for k in range(2, KMAX + 1):
        for i in range(N):
            j = i + k
            if j <= N:
                ssum = prefix[j] - prefix[i]
                z = pre_h[j] - pre_h[i]
            else:
                ssum = (prefix[N] - prefix[i]) + prefix[j - N]
                z = (pre_h[N] - pre_h[i]) + pre_h[j - N]
            c = ck(k, ssum)
            if c:
                key = z.mid().str(25)
                groups.setdefault(key, [z, 0])[1] += c
    for key, (z, m) in sorted(groups.items()):
        if m:
            u += m * F(3, z, a)
            v += m * F(6, z, a)
    print("  nonzero window groups (height, net coefficient):",
          [(z.str(6, radius=False), m) for z, m in sorted(groups.values(), key=lambda x: x[0].mid()) if m][:8])
    u /= N
    v /= N
    zt = Q(11238, 10000) + 58 * Q(96, 100)
    e3 = F(3, zt, a) / (1 - t)      # per-atom weight <= 1 per k, heights grow >= 0.5619 per step
    e6 = F(6, zt, a) / (1 - t)
    u += arb(-e3.upper()).union(e3.upper())
    v += arb(-e6.upper()).union(e6.upper())
    X = alt_moments(3, a, hs, N, 400)
    Y = alt_moments(6, a, hs, N, 400)
    y0 = X / Y
    show("u", u, True)
    show("v", v, True)
    show("X=M6(alt)", X, True)
    show("Y=M12(alt)", Y, True)
    show("y0 in (1.10,1.11)", y0, (y0 > Q(110, 100)) and (y0 < Q(111, 100)))
    fixed = 2 * u - v
    C = 2 * u * y0 - v * y0 ** 2
    sep = C - (u - v * y0) ** 2 / (Y - v)
    # independent closed form: -(X-u)^2/(Y-v) + X^2/Y
    sep2 = -(X - u) ** 2 / (Y - v) + X ** 2 / Y
    show("fixed-scale delta (orig-alt) > 0", fixed, fixed > 0)
    show("common alt-optimum delta < 0", C, C < 0)
    show("separately optimized delta < 0", sep, sep < 0)
    show("separately optimized (direct formula)", sep2, sep2 < 0)


def sec_avg():
    ctx.prec = 128
    ljf.set_qmax(225)
    a = Q(96, 100)
    h = Q(5618, 10000)
    show("G(2*0.5618) > 0 (a=0.96)", G(2 * h, a), G(2 * h, a) > 0)
    b0 = B(a, h)
    show("B(0.96,0.5618)", b0, b0 < 0)
    N = 100000
    corr = arb(0)
    for k in range(2, 25):
        c = ck(k, k)
        if c:
            corr += c * k * (G(k * h + 10, a) - G(k * h, a))
    tl = T(25 * h, a) * 25 * 2 / (1 - t)
    d = b0 + (corr + arb(-tl.upper()).union(tl.upper())) / N
    show("sparse tall-step example delta (N=1e5)", d, d < 0)
    bnd = T(2 * h, a) * (2 - t) / (1 - t) ** 2
    show("  generic correction bound N*|corr| <=", bnd, True)
    # three-step heights (0.5,0.5,b), b >= 0.6857, all a
    worst = None
    for aa in abox(60):
        e = (-Q(7, 2)).exp()
        ub = (G(Q(1), aa) + 2 * T(Q(11857, 10000), aa)) / 3 + T(Q(16857, 10000), aa) * e / (1 - e)
        worst = ub.upper() if worst is None or ub.upper() > worst else worst
    show("three-step example delta upper bound (all a, all b)", worst, worst < 0)
    print("  (uses G>0 above 1.6857 > 2*l0 and e^{-7*0.5} < e^{-3.5})")
    for bb in [Q(6857, 10000), Q(1), Q(10)]:
        hs = [Q(1, 2), Q(1, 2), bb]
        tot = arb(0)
        for i in range(3):
            z = arb(0)
            for k in range(1, 40):
                z += hs[(i + k - 1) % 3]
                if k >= 2:
                    tot += ck(k, k) * G(z, a)
        print(f"  direct delta a=0.96 b={bb.str() if hasattr(bb,'str') else bb}: {(tot / 3).str(8)}")


def sec_controls():
    """Perturbed certificates must fail."""
    ctx.prec = 128
    ljf.set_qmax(225)
    a = Q(96, 100)
    edge_fac = 3 * (2 / (1 - t) + t / (1 - t) ** 2)
    m_bad = G(3 * arb(U), a) - G(Q(6, 5), a) - edge_fac * T(4 * arb(L), a)
    print("  C3 with cross-boundary height 1.2 instead of 1.2+L:", m_bad.str(6), "->", "fails" if m_bad < 0 else "passes")
    # sum_{k>=3} (k-2) T(kL) <= T(3L) sum_{j>=0} (j+1) t^j = T(3L)/(1-t)^2
    m_bad2 = G(3 * arb(U), a) - G(Q(6, 5) + arb(L), a) - 3 / (1 - t) ** 2 * T(3 * arb(L), a)
    print("  C3 with edge sum started at k=3 (T(3L)):", m_bad2.str(6), "->", "fails" if m_bad2 < 0 else "passes")
    v = B(a, Q(5618, 10000))
    print("  threshold claimed 0.5618: B(0.96,0.5618) =", v.str(6), "->", "fails" if v < 0 else "passes")
    b1 = B(Q(99, 100), Q(5618, 10000))
    print("  (for comparison B(0.99,0.5618) =", b1.str(6), ")")


def sec_realspace():
    """float sanity check (not rigorous): direct real-space F_3 at a=0.96, z=1.2 vs the reciprocal series."""
    from math import fsum, sqrt
    a, z, p, R = 0.96, 1.2, 3, 400.0
    v1, v2 = (a, 0.0), (a / 2, a * sqrt(3) / 2)
    w = ((v1[0] + v2[0]) / 3, (v1[1] + v2[1]) / 3)
    M = int(R / a * 1.2) + 2
    terms = []
    for m1 in range(-M, M + 1):
        for m2 in range(-M, M + 1):
            x, y = m1 * v1[0] + m2 * v2[0], m1 * v1[1] + m2 * v2[1]
            r0 = x * x + y * y
            r1 = (x + w[0]) ** 2 + (y + w[1]) ** 2
            if r0 <= R * R:
                terms.append((r0 + z * z) ** -p)
            if r1 <= R * R:
                terms.append(-(r1 + z * z) ** -p)
    ctx.prec = 128
    ljf.set_qmax(225)
    print(f"  real-space disk sum R={R:g}: F3 = {fsum(terms):.15g}")
    print("  reciprocal ball:            F3 =", F(3, Q(6, 5), Q(96, 100)).str(15))


if __name__ == "__main__":
    secs = sys.argv[1:] or ["const", "c4", "deriv", "endpoints", "hundred", "thm2", "uneven", "avg", "controls",
                            "realspace"]
    for s in secs:
        t0 = time.time()
        print(f"== {s}")
        globals()["sec_" + s]()
        print(f"   ({time.time() - t0:.1f}s)")
        sys.stdout.flush()
