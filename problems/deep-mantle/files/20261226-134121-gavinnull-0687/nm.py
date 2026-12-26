"""Independent spheroidal normal-mode solver (radial ODE, RK4 + QR re-orthonormalisation)
and degree-s density splitting response by direct angular quadrature of the hydrostatic
energy functional.  Units: length 6371 km, density 5515 kg/m^3, G = 1."""
import numpy as np
from scipy.optimize import brentq
from scipy.special import eval_legendre, lpmv
import prem

RE = 6371.0
RHO0 = 5515.0
GSI = 6.6723e-11
TU = 1.0 / np.sqrt(GSI * RHO0)          # time unit [s]
VU = RE * 1e3 / TU                       # velocity unit [m/s]
RC = 3480.0
EXTRA = [RC + h for h in (100, 191, 200, 391, 491, 582, 591)]


def to_nd_omega(f_uHz):
    return 2 * np.pi * f_uHz * 1e-6 * TU


def to_uHz(w):
    return w / (2 * np.pi * TU) * 1e6


class Model:
    def __init__(self, pert=None, hmax=None, disp=True):
        """pert: list of (h0, h1, eps) multiplying density by (1+eps) at fixed velocities."""
        self.pert = pert or []; self.disp = disp
        b = sorted(set(prem.BOUNDS + EXTRA))
        self.sub = []  # (r0, r1, layer index, eps)
        for r0, r1 in zip(b[:-1], b[1:]):
            i = max(j for j in range(len(prem.L)) if prem.L[j][0] <= r0 + 1e-9)
            eps = 0.0
            for h0, h1, e in self.pert:
                if RC + h0 - 1e-9 <= r0 and r1 <= RC + h1 + 1e-9:
                    eps += e
            self.sub.append((r0, r1, i, eps))
        # cumulative mass (G=1 units: g = M(r)/r^2 with M = int 4 pi rho x^2 dx)
        self.mcum = [0.0]
        for r0, r1, i, eps in self.sub:
            xs, ws = np.polynomial.legendre.leggauss(12)
            rr = 0.5 * (r1 - r0) * xs + 0.5 * (r1 + r0)
            rho = np.array([prem.layer_props(i, r)[0] for r in rr]) * (1 + eps) * 1000 / RHO0
            x = rr / RE
            self.mcum.append(self.mcum[-1] + 4 * np.pi * np.sum(ws * 0.5 * (r1 - r0) / RE * rho * x ** 2))
        self.hmax = hmax or (lambda r: 1.0 if r < RC + 700 else (2.0 if r > RC else 5.0))

    def g(self, k, r):
        r0, r1, i, eps = self.sub[k]
        xs, ws = np.polynomial.legendre.leggauss(12)
        rr = 0.5 * (r - r0) * xs + 0.5 * (r + r0)
        rho = np.array([prem.layer_props(i, q)[0] for q in rr]) * (1 + eps) * 1000 / RHO0
        m = self.mcum[k] + 4 * np.pi * np.sum(ws * 0.5 * (r - r0) / RE * rho * (rr / RE) ** 2)
        return m / (r / RE) ** 2

    def props(self, k, r, w):
        r0, r1, i, eps = self.sub[k]
        rho, vpv, vph, vsv, vsh, eta, qm, qk = prem.layer_props(i, r)
        rho = rho * (1 + eps) * 1000 / RHO0
        vpv, vph, vsv, vsh = (v * 1000 / VU for v in (vpv, vph, vsv, vsh))
        A, C, Lm, N = rho * vph ** 2, rho * vpv ** 2, rho * vsv ** 2, rho * vsh ** 2
        F = eta * (A - 2 * Lm)
        lnf = np.log(to_uHz(w) * 1e-6) if self.disp else 0.0
        qmu = 2 / (np.pi * qm) * lnf if qm > 0 else 0.0
        qka = 2 / (np.pi * qk) * lnf
        kap = (C + 4 * A - 4 * N + 4 * F) / 9
        mu = (C + A + 6 * Lm + 5 * N - 2 * F) / 15
        dk, dm = kap * qka, mu * qmu
        A2 = A + dk + 4 / 3 * dm
        C2 = C + dk + 4 / 3 * dm
        F2 = F + dk - 2 / 3 * dm
        return rho, A2, C2, F2, Lm * (1 + qmu), N * (1 + qmu)

    def fluid(self, k):
        return self.sub[k][2] in prem.FLUID


def Asolid(r, rho, g, A, C, F, Lm, N, w, k2):
    x = r / RE
    M = np.zeros((6, 6))
    up = np.array([-2 * F / (C * x), 1 / C, k2 * F / (C * x), 0, 0, 0])
    fr = np.array([2 / x, 0, -k2 / x, 0, 0, 0])
    e = np.eye(6)
    M[0] = up
    M[1] = (-2 / x * e[1] + 2 / x * (F * up + (A - N) * fr) + k2 / x * e[3]
            - w * w * rho * e[0] - rho * e[5] - 4 * rho * g / x * e[0] + k2 * rho * g / x * e[2])
    M[2] = -e[0] / x + e[2] / x + e[3] / Lm
    M[3] = (-3 / x * e[3] - 1 / x * (F * up + (A - 2 * N) * fr + 2 * N / x * (e[0] + (1 - k2) * e[2]))
            - w * w * rho * e[2] - rho / x * e[4] + rho * g / x * e[0])
    M[4] = 4 * np.pi * rho * e[0] + e[5]
    M[5] = -2 / x * e[5] + k2 / x ** 2 * e[4] - 4 * np.pi * rho * k2 / x * e[2]
    return M


def Vfluid(r, rho, g, w):
    x = r / RE
    return np.array([rho * g, -1.0, -rho, 0.0]) / (w * w * rho * x)


def Afluid(r, rho, g, kap, w, k2):
    x = r / RE
    vc = Vfluid(r, rho, g, w)
    M = np.zeros((4, 4))
    M[0] = np.array([-2 / x, 1 / kap, 0, 0]) + k2 / x * vc
    M[1] = np.array([-w * w * rho - 4 * rho * g / x, 0, 0, -rho]) + k2 * rho * g / x * vc
    M[2] = np.array([4 * np.pi * rho, 0, 0, 1])
    M[3] = np.array([0, 0, k2 / x ** 2, -2 / x]) - 4 * np.pi * rho * k2 / x * vc
    return M


def amat(m, k, r, w, k2):
    rho, A, C, F, Lm, N = m.props(k, r, w)
    g = m.g(k, r)
    if m.fluid(k):
        return Afluid(r, rho, g, C, w, k2)
    return Asolid(r, rho, g, A, C, F, Lm, N, w, k2)


def qrpos(Y):
    Q, R = np.linalg.qr(Y)
    s = np.sign(np.diag(R)); s[s == 0] = 1
    return Q * s, (R.T * s).T


def nullS(srow):
    s0, s1, s2 = srow
    return np.array([[s1, s2], [-s0, 0.0], [0.0, -s0]])


FIDX = [0, 1, 4, 5]


def integrate(m, l, w, store=False, r0=100.0):
    k2 = l * (l + 1.0)
    Y = np.eye(6)[:, [0, 2, 4]]
    rec = []
    started = False
    for k, (ra, rb, i, eps) in enumerate(m.sub):
        if rb <= r0:
            continue
        ra = max(ra, r0)
        fl = m.fluid(k)
        if started:
            pf = m.fluid(k - 1)
            if pf != fl:
                if fl:  # solid -> fluid
                    Nn = nullS(Y[3])
                    Yn = (Y @ Nn)[FIDX]
                    Q, R = qrpos(Yn)
                    if store: rec.append(('s2f', Nn, R))
                    Y = Q
                else:   # fluid -> solid
                    Yn = np.zeros((6, 3)); Yn[FIDX, :2] = Y; Yn[2, 2] = 1.0
                    Q, R = qrpos(Yn)
                    if store: rec.append(('f2s', None, R))
                    Y = Q
        started = True
        n = max(2, int(np.ceil((rb - ra) / m.hmax(0.5 * (ra + rb)))))
        rs = np.linspace(ra, rb, n + 1)
        if store: rec.append(('node', k, rs[0], Y.copy()))
        for j in range(n):
            a, b = rs[j], rs[j + 1]
            h = (b - a) / RE
            A1 = amat(m, k, a, w, k2); A2 = amat(m, k, 0.5 * (a + b), w, k2); A3 = amat(m, k, b, w, k2)
            K1 = A1 @ Y; K2 = A2 @ (Y + 0.5 * h * K1); K3 = A2 @ (Y + 0.5 * h * K2); K4 = A3 @ (Y + h * K3)
            Yn = Y + h / 6 * (K1 + 2 * K2 + 2 * K3 + K4)
            Q, R = qrpos(Yn)
            Y = Q
            if store:
                rec.append(('step', R))
                rec.append(('node', k, b, Y.copy()))
    rt = RE / RE
    Bc = np.array([Y[1], Y[3] + (l + 1) / rt * Y[2]])
    return np.linalg.det(Bc), Bc, rec


def find_freq(m, l, f_guess, half=12.0, n=25):
    fs = np.linspace(f_guess - half, f_guess + half, n)
    ds = [integrate(m, l, to_nd_omega(f))[0] for f in fs]
    roots = []
    for a, b, da, db in zip(fs[:-1], fs[1:], ds[:-1], ds[1:]):
        if da * db < 0:
            roots.append(brentq(lambda f: integrate(m, l, to_nd_omega(f))[0], a, b, xtol=1e-7))
    return roots


def eigfun(m, l, f):
    w = to_nd_omega(f)
    k2 = l * (l + 1.0)
    det, Bc, rec = integrate(m, l, w, store=True)
    c = np.array([-Bc[0, 1], Bc[0, 0]])
    if np.linalg.norm(c) < 1e-300:
        c = np.array([-Bc[1, 1], Bc[1, 0]])
    c = c / np.linalg.norm(c)
    out = []
    for item in reversed(rec):
        if item[0] == 'node':
            _, k, r, Q = item
            out.append((k, r, Q @ c))
        elif item[0] == 'step':
            c = np.linalg.solve(item[1], c)
        elif item[0] == 's2f':
            _, Nn, R = item
            c = Nn @ np.linalg.solve(R, c)
        elif item[0] == 'f2s':
            d = np.linalg.solve(item[2], c)
            c = d[:2]
    out.reverse()
    # assemble full variables
    rows = []
    for k, r, x in out:
        rho, A, C, F, Lm, N = m.props(k, r, w)
        g = m.g(k, r)
        if m.fluid(k):
            V = Vfluid(r, rho, g, w) @ x
            d = Afluid(r, rho, g, C, w, k2) @ x
            U, R, P, B = x; S = 0.0
            Up, Vp = d[0], np.nan
        else:
            U, R, V, S, P, B = x
            d = Asolid(r, rho, g, A, C, F, Lm, N, w, k2) @ x
            Up, Vp = d[0], d[2]
        rows.append(dict(k=k, r=r, U=U, V=V, R=R, S=S, P=P, B=B, Up=Up, Vp=Vp, rho=rho, g=g,
                         A=A, C=C, F=F, L=Lm, N=N, fluid=m.fluid(k)))
    # fluid V' by finite differences within each sublayer
    ks = np.array([q['k'] for q in rows])
    for k in set(ks):
        idx = np.where(ks == k)[0]
        if rows[idx[0]]['fluid']:
            rr = np.array([rows[j]['r'] for j in idx]) / RE
            vv = np.array([rows[j]['V'] for j in idx])
            dv = np.gradient(vv, rr, edge_order=2)
            for j, q in zip(idx, dv):
                rows[j]['Vp'] = q
    return w, rows


def sublayer_trapz(rows, vals):
    """integral of vals dx (x=r/RE) by trapezoid within each sublayer"""
    ks = np.array([q['k'] for q in rows]); x = np.array([q['r'] for q in rows]) / RE
    tot = 0.0
    for k in sorted(set(ks)):
        idx = np.where(ks == k)[0]
        tot += np.trapezoid(vals[idx], x[idx]) if hasattr(np, 'trapezoid') else np.trapz(vals[idx], x[idx])
    return tot


def ylm0(l, mu):
    """real m=0 orthonormal Y, dY/dtheta, d2Y/dtheta2 at mu=cos(theta)"""
    nrm = np.sqrt((2 * l + 1) / (4 * np.pi))
    Y = nrm * eval_legendre(l, mu)
    Yt = nrm * lpmv(1, l, mu) if l > 0 else 0 * mu
    st = np.sqrt(1 - mu ** 2)
    Ytt = -l * (l + 1) * Y - (mu / st) * Yt
    return Y, Yt, Ytt


def density_response(w, rows, l, s, h0, h1, nq=120, ys_const=False):
    """delta omega (nondim) for delta ln rho = Y_s0(theta) (or 1 if ys_const) in h0<h<h1,
    velocities fixed (all moduli scale with rho).  Returns (domega, gaunt)."""
    k2 = l * (l + 1.0)
    mu, wq = np.polynomial.legendre.leggauss(nq)
    wq = 2 * np.pi * wq
    st = np.sqrt(1 - mu ** 2); cot = mu / st
    Y, Yt, Ytt = ylm0(l, mu)
    if ys_const:
        Ys, Yst, Ystt = np.ones_like(mu), 0 * mu, 0 * mu
    else:
        Ys, Yst, Ystt = ylm0(s, mu)
    x = np.array([q['r'] for q in rows]) / RE
    rr = np.array([q['r'] for q in rows])
    get = lambda key: np.array([q[key] for q in rows], float)
    U, V, Up, Vp, P, B, rho, g = (get(k) for k in ('U', 'V', 'Up', 'Vp', 'P', 'B', 'rho', 'g'))
    A, C, F, Lm, N = (get(k) for k in ('A', 'C', 'F', 'L', 'N'))
    inl = (rr >= RC + h0 - 1e-9) & (rr <= RC + h1 + 1e-9) & ~get('fluid').astype(bool)
    # in-layer rows: those whose sublayer lies within [h0,h1]
    ks = np.array([q['k'] for q in rows])
    lay_k = set()
    for kk in set(ks):
        idx = np.where(ks == kk)[0]
        if np.all(inl[idx]):
            lay_k.add(kk)
    inl = np.array([kk in lay_k for kk in ks])
    Pp = 4 * np.pi * rho * U + B
    # angular fields (nr, nq)
    ur = U[:, None] * Y[None]; ut = V[:, None] * Yt[None]
    err = Up[:, None] * Y[None]
    ett = (V[:, None] * Ytt[None] + ur) / x[:, None]
    epp = (ur + V[:, None] * cot[None] * Yt[None]) / x[:, None]
    ert = 0.5 * (Vp[:, None] * Yt[None] - ut / x[:, None] + U[:, None] * Yt[None] / x[:, None])
    elas = (C[:, None] * err ** 2 + A[:, None] * (ett ** 2 + epp ** 2) + 2 * (A - 2 * N)[:, None] * ett * epp
            + 2 * F[:, None] * err * (ett + epp) + 4 * Lm[:, None] * ert ** 2)
    sgs_r = U[:, None] * Up[:, None] * Y[None] ** 2 + (U * V)[:, None] * Yt[None] ** 2 / x[:, None] \
        - V[:, None] ** 2 * Yt[None] ** 2 / x[:, None]
    sgs_t = (U * Vp)[:, None] * (Y * Yt)[None] + V[:, None] ** 2 * (Yt * Ytt)[None] / x[:, None] \
        + (U * V)[:, None] * (Y * Yt)[None] / x[:, None]
    divs = (Up + 2 * U / x - k2 * V / x)[:, None] * Y[None]
    hessPhi = (4 * np.pi * rho - 2 * g / x)[:, None] * ur ** 2 + (g / x)[:, None] * ut ** 2
    adv = g[:, None] * (sgs_r - ur * divs)
    sgphi1 = -(U * Pp)[:, None] * Y[None] ** 2 - (V * P)[:, None] * Yt[None] ** 2 / x[:, None]
    kin = ur ** 2 + ut ** 2
    loc = elas + rho[:, None] * (hessPhi + adv + 2 * sgphi1 - w * w * kin)
    loc_r = (loc * Ys[None]) @ wq
    term1 = sublayer_trapz(rows, np.where(inl, loc_r, 0.0) * x ** 2)
    # static potential change: lap(dPhi) = 4 pi drho, drho = rho * Ys in layer
    f = np.where(inl, rho, 0.0)
    order = np.argsort(x, kind='stable')
    # cumulative integrals via sublayer trapezoids along increasing x
    def cum(vals):
        out = np.zeros_like(x)
        tot = 0.0
        prev_k = None
        for j in range(len(x)):
            if j > 0 and ks[j] == ks[j - 1]:
                tot += 0.5 * (vals[j] + vals[j - 1]) * (x[j] - x[j - 1])
            out[j] = tot
        return out
    sp = 0 if ys_const else s
    Ain = cum(f * x ** (sp + 2))
    Bout_all = cum(f * x ** (1 - sp))
    Bout = Bout_all[-1] - Bout_all
    pre = -4 * np.pi / (2 * sp + 1)
    psi = pre * (x ** (-(sp + 1)) * Ain + x ** sp * Bout)
    dpsi = pre * (-(sp + 1) * x ** (-sp - 2) * Ain + sp * x ** (sp - 1) * Bout)
    d2psi = 4 * np.pi * f - 2 * dpsi / x + sp * (sp + 1) * psi / x ** 2
    Hrr = d2psi[:, None] * Ys[None]
    Hrt = (dpsi / x - psi / x ** 2)[:, None] * Yst[None]
    Htt = psi[:, None] * Ystt[None] / x[:, None] ** 2 + (dpsi / x)[:, None] * Ys[None]
    sHs = ur ** 2 * Hrr + 2 * ur * ut * Hrt + ut ** 2 * Htt
    gradr = dpsi[:, None] * Ys[None]; gradt = psi[:, None] * Yst[None] / x[:, None]
    adv2 = sgs_r * gradr + sgs_t * gradt - divs * (ur * gradr + ut * gradt)
    nl = rho[:, None] * (sHs + adv2)
    term2 = sublayer_trapz(rows, (nl @ wq) * x ** 2)
    T2 = sublayer_trapz(rows, rho * (U ** 2 + k2 * V ** 2) * x ** 2)
    dw = (term1 + term2) / (2 * w * T2)
    gaunt = np.sum(wq * Y * Ys * Y)
    return dw, gaunt, term1 / (2 * w * T2), term2 / (2 * w * T2)


def reduced_formula(w, rows, l, s, h0, h1):
    """Cross-check: the record README's reduced density kernel (E_rho with nonlocal J),
    evaluated with this module's eigenfunctions.  P_dyn = phi1 = -y5.  Returns c_s0/(...) as domega/gaunt."""
    get = lambda key: np.array([q[key] for q in rows], float)
    x = get('r') / RE; rr = get('r')
    U, V, Up, Vp, y5, B, rho, g = (get(k) for k in ('U', 'V', 'Up', 'Vp', 'P', 'B', 'rho', 'g'))
    A, C, F, Lm, N = (get(k) for k in ('A', 'C', 'F', 'L', 'N'))
    ks = np.array([q['k'] for q in rows])
    b = l * (l + 1.0); ts = s * (s + 1.0); j = b - ts / 2
    eta = np.where(A - 2 * Lm != 0, F / np.where(A - 2 * Lm == 0, 1, A - 2 * Lm), 1.0)
    P = -y5; Pp = -(4 * np.pi * rho * U + B)
    Yv = (2 * U - b * V) / x; X = Vp + (U - V) / x
    EP = C * Up ** 2 + 2 * eta * A * Up * Yv + A * Yv ** 2
    ES = Lm * j * X ** 2 + N * ((2 * j * (j - 1) - b * b) * (V / x) ** 2 - Yv ** 2) - 4 * eta * Lm * Up * Yv
    Bf = rho * ((2 * b + ts / 2) * U * V - 4 * U ** 2) / x
    D = ts * rho * (U ** 2 - 1.5 * U * V + b * V ** 2 + 0.5 * x * (U * Vp - V * Up)) / x ** 2
    def cum(vals):
        out = np.zeros_like(x); tot = 0.0
        for i in range(len(x)):
            if i > 0 and ks[i] == ks[i - 1]:
                tot += 0.5 * (vals[i] + vals[i - 1]) * (x[i] - x[i - 1])
            out[i] = tot
        return out
    I1 = cum((s * Bf / x + D) * x ** (s + 2))
    I2a = cum((-(s + 1) * Bf / x + D) * x ** (1 - s)); I2 = I2a[-1] - I2a
    Jr = -4 * np.pi / (2 * s + 1) * (x ** (-(s + 1)) * I1 + x ** s * I2)
    Erho = EP + ES + rho * (2 * (U * Pp + j * V * P / x) - w * w * (U ** 2 + j * V ** 2)
                            + 2 * 4 * np.pi * rho * U ** 2 + g * ((j + b) * U * V - 4 * U ** 2) / x + Jr)
    inl = np.zeros(len(x), bool)
    for kk in set(ks):
        idx = np.where(ks == kk)[0]
        if (not rows[idx[0]]['fluid']) and rr[idx].min() >= RC + h0 - 1e-9 and rr[idx].max() <= RC + h1 + 1e-9:
            inl[idx] = True
    T2 = sublayer_trapz(rows, rho * (U ** 2 + b * V ** 2) * x ** 2)
    return sublayer_trapz(rows, np.where(inl, Erho, 0.0) * x ** 2) / (2 * w * T2)


def ke_near_cmb(rows, l, width=300.0):
    k2 = l * (l + 1.0)
    get = lambda key: np.array([q[key] for q in rows], float)
    rr = get('r'); e = get('rho') * (get('U') ** 2 + k2 * get('V') ** 2) * (rr / RE) ** 2
    near = np.where(np.abs(rr - RC) < width, e, 0.0)
    return sublayer_trapz(rows, near) / sublayer_trapz(rows, e)
