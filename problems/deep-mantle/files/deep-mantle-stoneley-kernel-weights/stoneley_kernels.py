"""PREM spheroidal-mode eigenfrequencies and sensitivity kernels for CMB Stoneley modes.

Self-written radial finite-element Rayleigh-Ritz solver (full self-gravitation,
isotropic PREM with 3 km ocean, physical dispersion to the mode frequency).
No third-party normal-mode code is used.

Energy functional (spherical harmonic Y_lm, int |Y|^2 dOmega = 1, L = l(l+1)):
  T     = int rho (U^2 + L V^2) r^2 dr
  Omega = int { kappa X^2 + 2 mu [U'^2 + L/2 (V' - V/r + U/r)^2
                 + (2U^2 - 2L U V + L(L-1) V^2)/r^2 - X^2/3]
               + rho [4 pi G rho U^2 - 2 g U (2U - L V)/r]          (hydrostatic gravity)
               + 2 rho (U P' + L V P / r)                            (perturbed potential)
               + (P'^2 + L P^2 / r^2) / (4 pi G) } r^2 dr
          + (l+1) a P(a)^2 / (4 pi G)
  X = U' + (2U - L V)/r ;  Omega = omega^2 T at an eigenmode.

Kernels: delta f = int K(r) dln m(r) dr. K0 = degree-0 (laterally uniform) kernel.
K2 = degree-2 splitting kernel: kinetic, kappa, mu and phi1-coupling terms carry the
exact angular factors (L - S/2)/L and (L-1-S/2)(L-S/2)/((L-1)L), S = s(s+1).
Hydrostatic-gravity terms: key 'rho' keeps them in s = 0 form; keys 'rho_gen_<side>'
use the degree-s first-order form of grav_general() (own derivation, see there).

Usage: python stoneley_kernels.py OUT.json [--fast]
"""
import json
import sys
import time

import numpy as np
from numpy.polynomial.legendre import leggauss
import scipy.sparse as sp
import scipy.sparse.linalg as spla

# ---------------------------------------------------------------- units
A_KM = 6371.0
RHOBAR = 5515.0                     # kg/m^3
G_SI = 6.6723e-11
TAU = 1.0 / np.sqrt(np.pi * G_SI * RHOBAR)   # s
VEL = A_KM * 1e3 / TAU                       # m/s
GN = 1.0 / np.pi                             # G in these units
R_CMB, R_ICB, R_OC = 3480.0, 1221.5, 6368.0

# ---------------------------------------------------------------- isotropic PREM
# (r_bottom, r_top, rho, vp, vs polynomials in x = r/6371 [g/cc, km/s], Qmu, Qkappa)
PREM = [
    (0.0, 1221.5, [13.0885, 0, -8.8381], [11.2622, 0, -6.3640], [3.6678, 0, -4.4475], 84.6, 1327.7),
    (1221.5, 3480.0, [12.5815, -1.2638, -3.6426, -5.5281], [11.0487, -4.0362, 4.8023, -13.5732], [0.0], np.inf, 57823.),
    (3480.0, 3630.0, [7.9565, -6.4761, 5.5283, -3.0807], [15.3891, -5.3181, 5.5242, -2.5514], [6.9254, 1.4672, -2.0834, 0.9783], 312., 57823.),
    (3630.0, 5600.0, [7.9565, -6.4761, 5.5283, -3.0807], [24.9520, -40.4673, 51.4832, -26.6419], [11.1671, -13.7818, 17.4575, -9.2777], 312., 57823.),
    (5600.0, 5701.0, [7.9565, -6.4761, 5.5283, -3.0807], [29.2766, -23.6027, 5.5242, -2.5514], [22.3459, -17.2473, -2.0834, 0.9783], 312., 57823.),
    (5701.0, 5771.0, [5.3197, -1.4836], [19.0957, -9.8672], [9.9839, -4.9324], 143., 57823.),
    (5771.0, 5971.0, [11.2494, -8.0298], [39.7027, -32.6166], [22.3512, -18.5856], 143., 57823.),
    (5971.0, 6151.0, [7.1089, -3.8045], [20.3926, -12.2569], [8.9496, -4.4597], 143., 57823.),
    (6151.0, 6291.0, [2.6910, 0.6924], [4.1875, 3.9382], [2.1519, 2.3481], 80., 57823.),
    (6291.0, 6346.6, [2.6910, 0.6924], [4.1875, 3.9382], [2.1519, 2.3481], 600., 57823.),
    (6346.6, 6356.0, [2.900], [6.800], [3.900], 600., 57823.),
    (6356.0, 6368.0, [2.600], [5.800], [3.200], 600., 57823.),
    (6368.0, 6371.0, [1.020], [1.450], [0.0], np.inf, 57823.),
]


def poly(c, x):
    return sum(ci * x ** i for i, ci in enumerate(c))


def prem_at(reg, r_km, f_hz):
    """rho [nondim], kappa, mu [nondim] for region reg at radius r_km, dispersed to f_hz."""
    _, _, cr, cp, cs, qm, qk = PREM[reg]
    x = r_km / A_KM
    rho = poly(cr, x) * 1000.0
    vp, vs = poly(cp, x) * 1000.0, poly(cs, x) * 1000.0
    mu = rho * vs ** 2
    kap = rho * vp ** 2 - 4.0 / 3.0 * mu
    lnf = np.log(f_hz / 1.0)
    mu = mu * (1.0 + 2.0 / np.pi * lnf / qm)
    kap = kap * (1.0 + 2.0 / np.pi * lnf / qk)
    s = RHOBAR * VEL ** 2
    return rho / RHOBAR, kap / s, mu / s


# ---------------------------------------------------------------- FE basis
def gll(p):
    if p == 1:
        return np.array([-1.0, 1.0])
    from numpy.polynomial.legendre import Legendre
    inner = Legendre.basis(p).deriv().roots()
    return np.concatenate([[-1.0], np.sort(inner.real), [1.0]])


def lagrange(nodes, x):
    n = len(nodes)
    Lv = np.ones((len(x), n))
    dL = np.zeros((len(x), n))
    for j in range(n):
        for m in range(n):
            if m != j:
                Lv[:, j] *= (x - nodes[m]) / (nodes[j] - nodes[m])
        for k in range(n):
            if k == j:
                continue
            t = np.ones(len(x)) / (nodes[j] - nodes[k])
            for m in range(n):
                if m != j and m != k:
                    t = t * (x - nodes[m]) / (nodes[j] - nodes[m])
            dL[:, j] += t
    return Lv, dL


class Model:
    def __init__(self, f_hz, fine_km=8.0, coarse_km=40.0, p=6, extra=(), pert=None):
        """pert: list of (r1, r2, dlnrho, dlnvs, dlnvp) shell perturbations (element-aligned)."""
        self.p = p
        breaks = sorted(set([b for reg in PREM for b in reg[:2]] + list(extra)))
        elems = []
        for r0, r1 in zip(breaks[:-1], breaks[1:]):
            reg = next(i for i, R in enumerate(PREM) if R[0] <= r0 + 1e-9 and r1 <= R[1] + 1e-9)
            mid = 0.5 * (r0 + r1)
            h = fine_km if abs(mid - R_CMB) < 600 else coarse_km
            if r1 > 6000:
                h = min(h, 20.0)
            n = max(1, int(np.ceil((r1 - r0) / h)))
            for k in range(n):
                elems.append((r0 + (r1 - r0) * k / n, r0 + (r1 - r0) * (k + 1) / n, reg))
        self.elems = elems
        self.nodes = gll(p)
        xq, wq = leggauss(p + 4)
        self.xq, self.wq = xq, wq
        self.Lq, self.dLq = lagrange(self.nodes, xq)
        ne, nq = len(elems), len(xq)
        rq = np.zeros((ne, nq)); jac = np.zeros(ne)
        rho = np.zeros((ne, nq)); kap = np.zeros((ne, nq)); mu = np.zeros((ne, nq))
        for e, (r0, r1, reg) in enumerate(elems):
            rq[e] = 0.5 * (r0 + r1) + 0.5 * (r1 - r0) * xq
            jac[e] = 0.5 * (r1 - r0) / A_KM
            rho[e], kap[e], mu[e] = prem_at(reg, rq[e], f_hz)
            mid = 0.5 * (r0 + r1)
            for (a1, a2, dr, dvs, dvp) in (pert or []):
                if a1 <= mid <= a2:
                    # perturb at fixed (or given) velocities
                    vs2 = mu[e] / rho[e]; vp2 = (kap[e] + 4 / 3 * mu[e]) / rho[e]
                    rho[e] = rho[e] * (1 + dr)
                    vs2 = vs2 * (1 + dvs) ** 2; vp2 = vp2 * (1 + dvp) ** 2
                    mu[e] = rho[e] * vs2; kap[e] = rho[e] * (vp2 - 4 / 3 * vs2)
        self.rq, self.jac, self.rho, self.kap, self.mu = rq / A_KM, jac, rho, kap, mu
        self.fluid = np.array([PREM[reg][4] == [0.0] for (_, _, reg) in elems])
        self.pert = pert
        # gravity g(r) = 4 pi G m(r)/r^2 with m(r) = int rho r^2 dr (exact sub-quadrature)
        xs, ws = leggauss(8)
        mcum = 0.0
        self.g = np.zeros_like(self.rq)
        self.mstart = np.zeros(ne)
        for e, (r0, r1, reg) in enumerate(elems):
            self.mstart[e] = mcum
            a = r0 / A_KM
            for q in range(nq):
                b = self.rq[e, q]
                rr = 0.5 * (a + b) + 0.5 * (b - a) * xs
                fac = self._rhofac(e)
                rh = prem_at(reg, rr * A_KM, f_hz)[0] * fac
                m = mcum + 0.5 * (b - a) * np.sum(ws * rh * rr ** 2)
                self.g[e, q] = 4 * np.pi * GN * m / b ** 2
            rr = 0.5 * (r0 + r1) / A_KM + 0.5 * (r1 - r0) / A_KM * xs
            rh = prem_at(reg, rr * A_KM, f_hz)[0] * self._rhofac(e)
            mcum += 0.5 * (r1 - r0) / A_KM * np.sum(ws * rh * rr ** 2)
        self.mtot = mcum

    def _rhofac(self, e):
        r0, r1, _ = self.elems[e]
        mid = 0.5 * (r0 + r1)
        f = 1.0
        for (a1, a2, dr, _, _) in (getattr(self, 'pert', None) or []):
            if a1 <= mid <= a2:
                f *= 1 + dr
        return f

    def dofs(self):
        """Global numbering for U, V, P. V discontinuous at fluid-solid interfaces."""
        ne, nn = len(self.elems), self.p + 1
        idx = np.zeros((ne, 3, nn), dtype=int)
        cnt = 0
        prev = None
        for e in range(ne):
            for f in range(3):
                for j in range(nn):
                    share = (j == 0 and e > 0)
                    if share and f == 1 and self.fluid[e] != self.fluid[e - 1]:
                        share = False
                    if share:
                        idx[e, f, j] = idx[e - 1, f, nn - 1]
                    else:
                        idx[e, f, j] = cnt; cnt += 1
        self.idx, self.ndof = idx, cnt
        # Dirichlet at r = 0: U, V, P of first node
        self.fixed = set(idx[0, :, 0].tolist())


def element_q(model, l):
    """Per-element, per-quadrature-point symmetric 6x6 forms on q = [U,U',V,V',P,P']."""
    L = l * (l + 1.0)
    r, rho, kap, mu, g = model.rq, model.rho, model.kap, model.mu, model.g
    sh = r.shape
    D = np.zeros(sh + (6, 6)); Mm = np.zeros(sh + (6, 6))
    # helper: add c * (a.q)(b.q), a and b given as {component index: coefficient}
    def add(c, a, b):
        for i, ai in a.items():
            for j, bj in b.items():
                D[..., i, j] += 0.5 * c * ai * bj
                D[..., j, i] += 0.5 * c * ai * bj
    U_, dU_, V_, dV_, P_, dP_ = ({k: 1.0} for k in range(6))
    X = {0: 2 / r, 1: 1.0, 2: -L / r}
    add(kap - 2 * mu / 3, X, X)
    add(2 * mu, dU_, dU_)
    E = {0: 1 / r, 2: -1 / r, 3: 1.0}
    add(mu * L, E, E)
    add(2 * mu * 2 / r ** 2, U_, U_)
    add(-2 * mu * 2 * L / r ** 2, U_, V_)
    add(2 * mu * L * (L - 1) / r ** 2, V_, V_)
    add(rho * 4 * np.pi * GN * rho, U_, U_)
    add(-2 * rho * g / r, U_, {0: 2.0, 2: -L})
    add(2 * rho, U_, dP_)
    add(2 * rho * L / r, V_, P_)
    add(1 / (4 * np.pi * GN), dP_, dP_)
    add(L / (4 * np.pi * GN) / r ** 2, P_, P_)
    Mm[..., 0, 0] = rho
    Mm[..., 2, 2] = rho * L
    return D, Mm


def assemble(model, l):
    model.dofs()
    D, Mm = element_q(model, l)
    Lq, dLq = model.Lq, model.dLq
    nn = model.p + 1
    rows, cols, kv, mv = [], [], [], []
    for e in range(len(model.elems)):
        J = model.jac[e]
        w = model.wq * J * model.rq[e] ** 2
        # B maps local dofs [U(nn), V(nn), P(nn)] -> q at each quad point
        B = np.zeros((len(w), 6, 3 * nn))
        for f in range(3):
            B[:, 2 * f, f * nn:(f + 1) * nn] = Lq
            B[:, 2 * f + 1, f * nn:(f + 1) * nn] = dLq / J
        Ke = np.einsum('q,qia,qij,qjb->ab', w, B, D[e], B)
        Me = np.einsum('q,qia,qij,qjb->ab', w, B, Mm[e], B)
        gi = model.idx[e].reshape(-1)
        rows.append(np.repeat(gi, 3 * nn)); cols.append(np.tile(gi, 3 * nn))
        kv.append(Ke.reshape(-1)); mv.append(Me.reshape(-1))
    n = model.ndof
    K = sp.coo_matrix((np.concatenate(kv), (np.concatenate(rows), np.concatenate(cols))), shape=(n, n)).tocsr()
    M = sp.coo_matrix((np.concatenate(mv), (np.concatenate(rows), np.concatenate(cols))), shape=(n, n)).tocsr()
    # exterior gravity term at r = a (last P node)
    ia = model.idx[-1, 2, -1]
    K = K + sp.coo_matrix(([(l + 1) * 1.0 / (4 * np.pi * GN)], ([ia], [ia])), shape=(n, n)).tocsr()
    keep = np.array([i for i in range(n) if i not in model.fixed])
    return K[keep][:, keep].tocsc(), M[keep][:, keep].tocsc(), keep


def solve(model, l, f_target_hz, k=8):
    K, M, keep = assemble(model, l)
    sig = (2 * np.pi * f_target_hz * TAU) ** 2
    lu = spla.splu((K - sig * M).tocsc())
    op = spla.LinearOperator(K.shape, matvec=lambda x: lu.solve(M @ x), dtype=float)
    vals, vecs = spla.eigs(op, k=k, which='LM', tol=1e-12)
    w2 = sig + 1.0 / vals.real
    out = []
    for i in np.argsort(w2):
        x = np.zeros(model.ndof); x[keep] = vecs[:, i].real
        out.append((w2[i], x))
    return out


def fields(model, x):
    """U, U', V, V', P, P' at quadrature points."""
    nn = model.p + 1
    F = np.zeros(model.rq.shape + (6,))
    for e in range(len(model.elems)):
        for f in range(3):
            c = x[model.idx[e, f]]
            F[e, :, 2 * f] = model.Lq @ c
            F[e, :, 2 * f + 1] = model.dLq @ c / model.jac[e]
    return F


def kernels(model, l, w2, x, s=2):
    """Return dict of kernels (per nondim radius) for dln rho (fixed velocities), dln vs, dln vp.

    K0: degree 0; K2: degree s (local exact factors, hydrostatic-gravity part s=0 form).
    Normalised so that delta(omega)/omega = int K dlnm dr (nondim r)."""
    L = l * (l + 1.0); S = s * (s + 1.0)
    F = fields(model, x)
    U, dU, V, dV, P, dP = [F[..., i] for i in range(6)]
    r, rho, kap, mu, g = model.rq, model.rho, model.kap, model.mu, model.g
    r2 = r ** 2
    T = np.sum(model.wq[None, :] * model.jac[:, None] * rho * (U ** 2 + L * V ** 2) * r2)
    norm = 1.0 / (2 * w2 * T)
    X = dU + (2 * U - L * V) / r
    fV = (L - S / 2) / L
    fVV = (L - 1 - S / 2) * (L - S / 2) / ((L - 1) * L)
    out = {}
    for tag, a, b in (('0', 1.0, 1.0), (str(s), fV, fVV)):
        Ek = X ** 2 * r2                                   # d Omega / d kappa
        Em =2 * (dU ** 2 + a * 0.5 * L * (dV - V / r + U / r) ** 2
                  + (2 * U ** 2 - 2 * L * U * V + b * L * (L - 1) * V ** 2) / r2 - X ** 2 / 3) * r2
        kin = -w2 * (U ** 2 + a * L * V ** 2) * r2
        phi = 2 * (U * dP + a * L * V * P / r) * r2
        hyd_loc = (8 * np.pi * GN * rho * U ** 2 - 2 * g * U * (2 * U - L * V) / r) * r2
        # nonlocal: 4 pi G r'^2 int_{r'}^a rho (-2 U (2U - L V)/r) dr
        nonloc = 4 * np.pi * GN * r2 * tail_integral(model, x, l)
        Krho_abs = kin + phi + hyd_loc + nonloc            # per unit absolute delta rho
        Kr = norm * (rho * Krho_abs + kap * Ek + mu * Em)  # dln rho at fixed velocities
        Ks = norm * (2 * mu * Em - 8.0 / 3.0 * mu * Ek)
        Kp = norm * (2 * (kap + 4.0 / 3.0 * mu) * Ek)
        Krho_grav = norm * rho * (hyd_loc + nonloc)        # approximate (s=0 form) part
        out[tag] = dict(rho=Kr, vs=Ks, vp=Kp, rho_hydgrav=Krho_grav, rho_phi=norm * rho * phi)
        ss = 0 if tag == '0' else s
        sides = ('solid',) if ss == 0 else ('solid', 'fluid', 'mean')
        for side in sides:
            hg = grav_general(model, x, l, ss, side)
            out[tag]['rho_hydgrav_gen_' + side] = norm * rho * hg
            out[tag]['rho_gen_' + side] = norm * (rho * (kin + phi + hg) + kap * Ek + mu * Em)
    return out


def tail_integral(model, x, l):
    """I(r_q) = int_{r_q}^{a} rho (-2 U (2U - L V)/r) dr at every quadrature point (nondim)."""
    L = l * (l + 1.0)
    xs, ws = leggauss(12)
    ne, nq = model.rq.shape
    I = np.zeros((ne, nq))
    nodes = model.nodes
    acc = 0.0
    for e in range(ne - 1, -1, -1):
        r0, r1, reg = model.elems[e]
        cU, cV = x[model.idx[e, 0]], x[model.idx[e, 1]]
        fac = model._rhofac(e)
        def f_on(a, b):
            rr = 0.5 * (a + b) + 0.5 * (b - a) * xs        # nondim
            xi = (2 * rr * A_KM - (r0 + r1)) / (r1 - r0)
            Lv, _ = lagrange(nodes, xi)
            Uq, Vq = Lv @ cU, Lv @ cV
            rh = prem_at(reg, rr * A_KM, F_REF[0])[0] * fac
            return 0.5 * (b - a) * np.sum(ws * rh * (-2 * Uq * (2 * Uq - L * Vq) / rr))
        b = r1 / A_KM
        for q in range(nq):
            I[e, q] = acc + f_on(model.rq[e, q], b)
        acc += f_on(r0 / A_KM, b)
    return I


def drho_dr(reg, r_km):
    """d rho / d r inside a region (nondim rho per nondim r)."""
    c = PREM[reg][2]
    x = r_km / A_KM
    return sum(i * ci * x ** (i - 1) for i, ci in enumerate(c) if i > 0) * 1000.0 / RHOBAR


def grav_general(model, x, l, s, side):
    """Hydrostatic-gravity part of the absolute density kernel for a degree-s perturbation.

    Derived from B_g(t,u) = -int rho (u.grad phi0) div t - int (t.grad phi0) div(rho u)
    with rho -> rho + drho(r) Y_s0 and phi0 -> phi0 + Phi(r) Y_s0 (Phi from Poisson):
      local:    [U (gU)' - g U X + (L - S/2) g U V / r] r^2
      nonlocal: - int (2 rho X + rho' U) (U Phi' + (S/2) V Phi / r) r^2 dr,
    rho' including jumps at discontinuities. At fluid-solid interfaces the tangential
    displacement V is two-valued; side = 'solid', 'fluid' or 'mean' selects the value.
    For s = 0 this must reproduce the hydrostatic part used in kernels()."""
    L = l * (l + 1.0); S = s * (s + 1.0)
    F = fields(model, x)
    U, dU, V = F[..., 0], F[..., 1], F[..., 2]
    r, rho, g = model.rq, model.rho, model.g
    X = dU + (2 * U - L * V) / r
    rp = np.zeros_like(r)
    for e, (r0, r1, reg) in enumerate(model.elems):
        rp[e] = drho_dr(reg, r[e] * A_KM) * model._rhofac(e)
    dg = 4 * np.pi * GN * rho - 2 * g / r
    local = (U * (dg * U + g * dU) - g * U * X + (L - S / 2) * g * U * V / r) * r ** 2
    w = (model.wq[None, :] * model.jac[:, None]).ravel()
    C1 = ((2 * rho * X + rp * U) * U * r ** 2).ravel() * w
    C2 = ((2 * rho * X + rp * U) * (S / 2) * V / r * r ** 2).ravel() * w
    rs = r.ravel()
    # interface (jump) contributions
    nn = model.p + 1
    pts, c1, c2 = [], [], []
    ne = len(model.elems)
    for e in range(ne):
        r1 = model.elems[e][1]
        reg_b = model.elems[e][2]
        rho_minus = prem_at(reg_b, r1, 1.0)[0] * model._rhofac(e)
        if e + 1 < ne:
            reg_a = model.elems[e + 1][2]
            rho_plus = prem_at(reg_a, r1, 1.0)[0] * model._rhofac(e + 1)
        else:
            rho_plus = 0.0
        J = rho_plus - rho_minus
        if abs(J) < 1e-12:
            continue
        rd = r1 / A_KM
        Ud = x[model.idx[e, 0, nn - 1]]
        Vm = x[model.idx[e, 1, nn - 1]]
        Vp = x[model.idx[e + 1, 1, 0]] if e + 1 < ne else Vm
        if e + 1 < ne and model.fluid[e] != model.fluid[e + 1]:
            v_solid = Vm if not model.fluid[e] else Vp
            v_fluid = Vm if model.fluid[e] else Vp
            Vd = {'solid': v_solid, 'fluid': v_fluid, 'mean': 0.5 * (Vm + Vp)}[side]
        else:
            Vd = 0.5 * (Vm + Vp)
        pts.append(rd); c1.append(J * Ud * Ud * rd ** 2); c2.append(J * Ud * (S / 2) * Vd / rd * rd ** 2)
    rs_all = np.concatenate([rs, np.array(pts)])
    C1a = np.concatenate([C1, np.array(c1)]); C2a = np.concatenate([C2, np.array(c2)])
    c0 = 4 * np.pi * GN / (2 * s + 1)
    tgt = r.ravel()
    nonloc = np.zeros_like(tgt)
    for j0 in range(0, len(tgt), 400):
        rq = tgt[j0:j0 + 400][None, :]
        rr = rs_all[:, None]
        below = rr < rq
        G = np.where(below, -c0 * rr ** s / rq ** (s + 1), -c0 * rq ** s / rr ** (s + 1))
        dG = np.where(below, -c0 * s * rr ** (s - 1) / rq ** (s + 1) if s > 0 else 0.0 * rr,
                      c0 * (s + 1) * rq ** s / rr ** (s + 2))
        nonloc[j0:j0 + 400] = -(rq[0] ** 2) * (C1a[:, None] * dG + C2a[:, None] * G).sum(axis=0)
    return local + nonloc.reshape(r.shape)


F_REF = [1.0]

# KDR13 Table 2 Stoneley modes (PREM frequency in microHz as printed there)
MODES = [(1, 11, 2347.58), (1, 12, 2555.09), (1, 13, 2766.28), (1, 14, 2975.83),
         (2, 15, 3240.91), (2, 16, 3443.51), (2, 25, 5398.30), (3, 26, 5620.57)]
EXTRA = (3530.0, 3580.0, 3630.0, 3680.0, 3730.0, 3780.0, 3871.0, 3430.0, 3380.0)


def integ(model, K, r1_km, r2_km):
    m = (model.rq * A_KM >= r1_km) & (model.rq * A_KM <= r2_km)
    return float(np.sum((model.wq[None, :] * model.jac[:, None] * K)[m]))


def run_mode(n, l, f_prem_uHz, fine, coarse, p, fd=True):
    f = f_prem_uHz * 1e-6
    for it in range(3):                                   # dispersion iteration
        F_REF[0] = f
        mod = Model(f, fine, coarse, p, EXTRA)
        res = solve(mod, l, f)
        # choose eigenvalue whose kinetic energy is most concentrated near the CMB among
        # those within 2 % of the target
        best = None
        for w2, x in res:
            fr = np.sqrt(max(w2, 0)) / (2 * np.pi * TAU)
            if abs(fr - f) / f > 0.02:
                continue
            Fq = fields(mod, x)
            L = l * (l + 1.0)
            ek = mod.rho * (Fq[..., 0] ** 2 + L * Fq[..., 2] ** 2) * mod.rq ** 2 * mod.wq[None, :] * mod.jac[:, None]
            near = np.abs(mod.rq * A_KM - R_CMB) < 400
            frac = ek[near].sum() / ek.sum()
            cand = (frac, fr, w2, x)
            if best is None or frac > best[0]:
                best = cand
        frac, fr, w2, x = best
        f = fr
    others = sorted(np.sqrt(max(w2_, 0)) / (2 * np.pi * TAU) * 1e6 for w2_, _ in res)
    K = kernels(mod, l, w2, x)
    rec = dict(mode=f"{n}S{l}", n=n, l=l, f_prem_kdr13_uHz=f_prem_uHz, f_this_uHz=fr * 1e6,
               rel_diff=(fr * 1e6 - f_prem_uHz) / f_prem_uHz, cmb_energy_frac_400km=frac,
               nearby_eigenfreqs_uHz=others)
    # kernel tables on mantle side, h = 0..391 km, and integrals
    fuHz = fr * 1e6
    tab = {}
    for tag in K:
        d = {}
        for kn, Kv in K[tag].items():
            d[kn] = {}
            for (a, b, name) in ((R_CMB, R_CMB + 50, 'h0_50'), (R_CMB, R_CMB + 100, 'h0_100'),
                                 (R_CMB, R_CMB + 150, 'h0_150'), (R_CMB, R_CMB + 200, 'h0_200'),
                                 (R_CMB, R_CMB + 250, 'h0_250'), (R_CMB, R_CMB + 300, 'h0_300'),
                                 (R_CMB, R_CMB + 391, 'h0_391'), (R_CMB + 391, 6371, 'h391_top'),
                                 (R_CMB - 100, R_CMB, 'core_100'), (0, R_CMB, 'core_all')):
                # delta f [uHz] for dlnm = 1 in the shell
                d[kn][name] = integ(mod, Kv, a, b) * fuHz
        tab['K' + tag] = d
    rec['shell_integrals_uHz_per_unit_dlnm'] = tab
    # kernel profile (mantle side 0-600 km and core side 300 km), per km, uHz
    m = (mod.rq * A_KM >= R_CMB - 300) & (mod.rq * A_KM <= R_CMB + 600)
    hh = (mod.rq * A_KM - R_CMB)[m]
    o = np.argsort(hh)
    rec['profile'] = dict(h_km=hh[o].round(3).tolist(),
                          **{f'K{t}_{kn}': (K[t][kn][m][o] * fuHz / A_KM).tolist()
                             for t in K for kn in K[t] if kn in ('rho', 'vs', 'vp') or kn.startswith('rho_gen')})
    if fd:
        chk = []
        eps = 1e-3
        for (a, b, kn) in ((R_CMB, R_CMB + 100, 'rho'), (R_CMB + 100, R_CMB + 391, 'rho'),
                           (R_CMB - 100, R_CMB, 'rho'), (R_CMB, R_CMB + 100, 'vs'),
                           (R_CMB, R_CMB + 100, 'vp'), (R_CMB + 391, 5600.0, 'rho')):
            fr_pm = []
            for sgn in (+1, -1):
                pr = {'rho': (sgn * eps, 0, 0), 'vs': (0, sgn * eps, 0), 'vp': (0, 0, sgn * eps)}[kn]
                mp = Model(f, fine, coarse, p, EXTRA, pert=[(a, b) + pr])
                rp = solve(mp, l, fr, k=4)
                w2p = min(rp, key=lambda t: abs(t[0] - w2))[0]
                fr_pm.append(np.sqrt(w2p) / (2 * np.pi * TAU) * 1e6)
            fd_val = (fr_pm[0] - fr_pm[1]) / (2 * eps)
            ker_val = integ(mod, K['0'][kn], a, b) * fuHz
            chk.append(dict(shell_km=[a, b], param=kn, fd_uHz=fd_val, kernel_uHz=ker_val))
        rec['fd_check'] = chk
    return rec


def main():
    out = sys.argv[1]
    fast = '--fast' in sys.argv
    t0 = time.time()
    res = dict(settings=dict(model='isotropic PREM, 3 km ocean, dispersion to mode frequency (ref 1 s)',
                             G=G_SI, units='delta f in microHz for dlnm = 1 (100 %) in the shell'))
    meshes = [(8.0, 40.0, 6), (4.0, 20.0, 6)] if not fast else [(16.0, 80.0, 5)]
    modes = MODES if not fast else MODES[:1]
    res['modes'] = []
    for n, l, fp in modes:
        rec = run_mode(n, l, fp, *meshes[0], fd=True)
        if len(meshes) > 1:
            rec2 = run_mode(n, l, fp, *meshes[1], fd=False)
            rec['f_fine_mesh_uHz'] = rec2['f_this_uHz']
            rec['K2_rho_h0_100_fine'] = rec2['shell_integrals_uHz_per_unit_dlnm']['K2']['rho']['h0_100']
        res['modes'].append(rec)
        print(rec['mode'], f"{rec['f_this_uHz']:.3f}", f"{fp:.2f}", f"{rec['rel_diff']:+.2e}",
              f"cmbfrac={rec['cmb_energy_frac_400km']:.3f}", f"{time.time() - t0:.0f}s", flush=True)
    with open(out, 'w') as fh:
        json.dump(res, fh)


if __name__ == '__main__':
    main()
