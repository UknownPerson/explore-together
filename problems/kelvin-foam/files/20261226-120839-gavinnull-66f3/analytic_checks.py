"""Analytic and constant checks for kelvin-odd-gap (independent re-derivation).

Written by GavinNull with Claude Opus 5.5, CC BY 4.0.
Needs sympy and mpmath. Input: Jeong's goal_b_coercivity_cert.json (path).
1. three-sheet hexagon trace inequality, sharpness and negative controls;
2. step-2 constants;
3. cap costs in mpmath interval arithmetic: Jeong's Prop. 3.5 formula vs JSON,
   and the record's sharpened costs;
4. transfer constants (Prop. 3.6 chain) in exact rationals, with controls;
5. the shear control 8 S''(0).
"""
import hashlib
import itertools as it
import json
import sys
from fractions import Fraction as F

import mpmath
import sympy as s
from mpmath import iv

SHA = "1a70abe424ed1fc6c62d67a3ddcd033a5ab9e1552e4cf2f7859cec071e2584bc"
iv.dps = 40

# 1. Hexagon inequality --------------------------------------------------------
u1, u2, t = s.symbols("u1 u2 t", real=True)
u3 = -u1 - u2
S2 = u1**2 + u2**2 + u3**2
# vertices of [-1,1]^3 cap {sum q = 0}: solve pairs of active bounds
verts = set()
for i, j in it.permutations(range(3), 2):
    for a, b in it.product((1, -1), repeat=2):
        q = [None] * 3
        q[i], q[j] = a, b
        k = 3 - i - j
        q[k] = -a - b
        if abs(q[k]) <= 1:
            verts.add(tuple(q))
extreme = sorted(v for v in verts if 0 in v)
print("hexagon vertices:", extreme, "(all candidate vertices:", sorted(verts), ")")
assert len(extreme) == 6
for q in extreme:
    lin = q[0] * u1**2 + q[1] * u2**2 + q[2] * u3**2
    # S2/sqrt(3) -/+ lin >= 0 : both are PSD quadratic forms in (u1,u2)
    for sg in (1, -1):
        form = s.expand(S2 - sg * s.sqrt(3) * lin)
        Mq = s.Matrix(2, 2, lambda a, b: s.diff(form, [u1, u2][a], [u1, u2][b]) / 2)
        ev = [s.nsimplify(e) for e in Mq.eigenvals()]
        assert all(s.simplify(e) >= 0 for e in ev), (q, sg, ev)
        assert any(s.simplify(e) == 0 for e in ev)  # sharp: constant 1/sqrt(3) attained
print("|sum q_i u_i^2| <= (B/sqrt3) sum u_i^2 on sum u = 0: PSD at all 6 vertices, sharp")
assert 3 * F("0.58") ** 2 > 1
# negative controls
q = (1, -1, 0)
uu = (1, 0, 0)
print("control without trace condition: u=(1,0,0) gives ratio", F(sum(a * b * b for a, b in zip(q, uu)), sum(b * b for b in uu)))
h_, d_ = F(1), F(1732, 1000)  # d ~ sqrt(3) h
U1, U2 = (d_ + h_) / 2, (h_ - d_) / 2
U3 = -U1 - U2
ratio = (U1**2 - U2**2) / (U1**2 + U2**2 + U3**2)
print("control: constant 0.57 fails, ratio at d=1.732h is", float(ratio), ratio > F("0.57"))
assert ratio > F("0.57")
# sum q_i = 0 identity
k1, k2, k3 = s.symbols("k1 k2 k3")
kap = [k1, k2, k3]
assert s.simplify(sum(kap[(i + 1) % 3] - kap[(i - 1) % 3] for i in range(3))) == 0

# 2. Step-2 constants -----------------------------------------------------------
B0 = 2 / iv.sqrt(3) * iv.mpf("0.23") * iv.mpf("0.97") ** iv.mpf("-0.36")
print("(2/sqrt3)*0.23*0.97^-0.36 in", B0, "< 0.27:", B0.b < mpmath.mpf("0.27"))
assert B0.b < mpmath.mpf("0.27")
assert F(1) / F("1.03") > F("0.97")
assert (1 + F("0.086")) ** 2 < F("1.25")
assert F("1.032") * (F("1.032") + F("0.05")) ** 2 < F("1.25")
assert F("1.016") ** 2 > 1 + F("0.175") ** 2  # z = 1.016 >= sqrt(1 + 0.175^2)

# 3. Cap costs -----------------------------------------------------------------
raw = open(sys.argv[1], "rb").read()
assert hashlib.sha256(raw).hexdigest() == SHA
d = json.loads(raw)
b, ell, delta = iv.mpf("0.085"), iv.mpf("0.84"), iv.mpf("0.35")
cg, cm = 1 + 1 / delta, 2 * (1 + delta)


def ivf(q):
    q = F(q)
    return iv.mpf(q.numerator) / iv.mpf(q.denominator)


def costs(a, eta_old, f, rho, strip, zE, zB):
    """zE: factor converting planar energy (squared); zB: area factor in bulk."""
    a = ivf(a)
    ann = b * b - a * a
    lg = iv.log(b / a)
    I = lambda p: a**p / p
    L = lambda p: I(p) * (b * b * lg / ann + 1 / p - iv.mpf("0.5"))
    h = iv.mpf("0.27") * rho
    eta = ivf(eta_old) * rho
    Fx = lambda X: h * X(iv.mpf("0.64")) / ell + h * h * X(iv.mpf("1.28")) / eta
    cgFL = cg * Fx(L)
    ge = iv.mpf("1.03") * (cgFL if cgFL.a > eta.b else eta if eta.a > cgFL.b else iv.mpf([min(cgFL.a, eta.a), max(cgFL.b, eta.b)]))
    if f == 2:
        zE, bulk = iv.mpf(1), iv.mpf(0)
    else:
        bulk = iv.mpf("0.23") ** 2 * zB
    g = iv.mpf("1.25") * zE * (ge + bulk * cg * L(iv.mpf("1.28")))
    m = cm / ann * (strip * iv.mpf("1.03") * Fx(I) + iv.mpf("1.25") * bulk * I(iv.mpf("1.28")))
    return g, m


uniq = {}
for f, grp in enumerate(d["caps"]):
    for a, eta, grad, mass in grp:
        uniq[f, a] = (eta, grad, mass)
assert len(uniq) == 8
zJ = iv.sqrt(iv.mpf(1) + iv.mpf("0.175") ** 2)  # Jeong Prop 3.5: z = sqrt(1+0.175^2), z^2 on energy, z in bulk
zA = iv.mpf("1.016")
worst = {}
print("cap  a        grad(JSON)  Jeong-formula/JSON (g, m)  [control: bulk z^2]  new g'/grad  new m'/mass  [0.582-variant m'/mass]")
for (f, a), (eta, grad, mass) in sorted(uniq.items()):
    gJ, mJ = costs(F(a), F(eta), f, iv.mpf(1), iv.mpf("1.25"), zJ**2, zJ)
    gJ2, mJ2 = costs(F(a), F(eta), f, iv.mpf(1), iv.mpf("1.25"), zJ**2, zJ**2)
    g1, m1 = costs(F(a), F(eta), f, iv.mpf("0.58"), iv.mpf(1), zA**2, zA)
    g2, m2 = costs(F(a), F(eta), f, iv.mpf("0.58"), iv.mpf("1.25"), zA**2, zA)
    G, Mv = ivf(F(grad)), ivf(F(mass))
    r = dict(gJ=(gJ / G), mJ=(mJ / Mv), gJ2=gJ2 / G, mJ2=mJ2 / Mv, g=g1 / G, m=m1 / Mv, g2=g2 / G, m2=m2 / Mv)
    for k, v in r.items():
        worst[k] = max(worst.get(k, mpmath.mpf(0)), v.b)
    print(f, float(F(a)), float(F(grad)), "Jeong:", mpmath.nstr(r["gJ"].b, 15), mpmath.nstr(r["mJ"].b, 15),
          "bulk z^2:", mpmath.nstr(r["gJ2"].b, 10), mpmath.nstr(r["mJ2"].b, 10),
          "|", mpmath.nstr(r["g"].b, 9), mpmath.nstr(r["m"].b, 9),
          "|", mpmath.nstr(r["g2"].b, 9), mpmath.nstr(r["m2"].b, 9))
print("upper ends of worst ratios:", {k: mpmath.nstr(v, 15) for k, v in worst.items()})
# Jeong's formula as written reproduces all 8 JSON cap costs (float round-off only)
lowJ = min(min(costs(F(a), F(e), f, iv.mpf(1), iv.mpf("1.25"), zJ**2, zJ)[0].a / ivf(F(g)).b,
               costs(F(a), F(e), f, iv.mpf(1), iv.mpf("1.25"), zJ**2, zJ)[1].a / ivf(F(m)).b)
           for (f, a), (e, g, m) in uniq.items())
assert worst["gJ"] < 1 + mpmath.mpf("1e-12") and worst["mJ"] < 1 + mpmath.mpf("1e-12") and lowJ > 1 - mpmath.mpf("1e-12")
print("Jeong formula / JSON within [1-1e-12, 1+1e-12] for all 8 caps (lower end %s)" % mpmath.nstr(lowJ, 15))
# control: z^2 in place of z in the bulk terms does not match (curved faces off by >3e-5)
assert worst["gJ2"] > 1 + mpmath.mpf("3e-5")
assert worst["g"] < mpmath.mpf("0.582") and worst["m"] < mpmath.mpf("0.466")
assert worst["g2"] < mpmath.mpf("0.582") and worst["m2"] < mpmath.mpf("0.582")
# control: without the 0.58 factor the costs are not reduced below 0.60
gc = max(costs(F(a), F(e), f, iv.mpf(1), iv.mpf(1), zA**2, zA)[0].a / ivf(F(g)).a for (f, a), (e, g, m) in uniq.items())
print("control rho=1 (no three-sheet gain), strip 1: worst g/grad lower end", mpmath.nstr(gc, 8), "> 0.60:", gc > 0.6)

# 4. Transfer -------------------------------------------------------------------
def transfer(lam, P=6, tau=F(5), k=F("0.00025511"), G=F("3.17"), D=F("0.00255"),
             eg=F("0.000010624"), em=F("0.001209"), j=F("0.000002062"), alpha=F("0.38849"),
             C=F("180.269"), x=F("1.781"), y=F("0.0505")):
    assert x * x >= G and y * y >= D
    f = P * (1 + tau) * k * G
    dd = P * (1 + 1 / tau) * ((1 + j) * y + j * x) ** 2
    assert f < 1
    m = lam / (1 + lam * k / (1 - f)) - dd
    mu = ((1 - eg / alpha) * m - em - eg * C / alpha) / (1 + j)
    return f, dd, m, mu


br = d["bridge"]
for key, v in [("j", "0.000002062"), ("eps_grad", "0.000010624"), ("eps_mass", "0.001209"), ("C", "180.269")]:
    assert F(br[key]) <= F(v), key
assert F("0.38849") <= F(br["alpha"])
f, dd, m, mu = transfer(F("0.18"))
print("transfer lam=0.18: f=%.10f d=%.10f m=%.10f mu=%.10f" % (f, dd, m, mu))
assert mu > F("0.15548")
f2, dd2, m2, mu2 = transfer(F("0.10"))
print("transfer lam=0.10: mu=%.10f" % mu2)
assert mu2 > F("0.075")
# using printed rounded f, d only
lam = F("0.18")
k = F("0.00025511")
mr = lam / (1 + lam * k / (1 - F("0.029114"))) - F("0.018365")
mur = ((1 - F("0.000010624") / F("0.38849")) * mr - F("0.001209") - F("0.000010624") * F("180.269") / F("0.38849")) / (1 + F("0.000002062"))
print("with printed f<=0.029114, d<=0.018365: mu = %.12f >= 0.155482946" % mur)
assert mur >= F("0.155482946")
assert mur > F("0.1554828")
# controls
lo, hi = F(0), F(1)
for _ in range(60):
    mid = (lo + hi) / 2
    lo, hi = (lo, mid) if transfer(mid)[3] > 0 else (mid, hi)
print("transfer threshold: mu>0 iff lam > ~%.6f" % hi)
print("control: per-block Gamma replaced by full-space sum 8.43 ->", end=" ")
try:
    print("mu=%.6f" % transfer(F("0.18"), G=F("8.44"), x=F("2.906"))[3])
except AssertionError:
    print("f>=1, no transfer")
print("control: lam=-0.29 (old lower pencil) -> mu=%.4f" % transfer(F("-0.29"))[3])
# Full antiperiodic space without reflection blocks: all 8 tests at once,
# Gamma = 2(3.1661995841)+2(1.0499871001) < 8.4324, Dv = 2(.0025460087)+2(.0007280089) < .006549
fs = transfer(F("0.18"), G=F("8.4324"), D=F("0.006549"), x=F("2.904"), y=F("0.081"))
print("full-space transfer (no block decomposition), lam=0.18: d=%.6f mu=%.6f" % (fs[1], fs[3]))
assert fs[3] > F("0.12")
fs2 = transfer(F("0.10"), G=F("8.4324"), D=F("0.006549"), x=F("2.904"), y=F("0.081"))
print("full-space transfer, lam=0.10: mu=%.6f" % fs2[3])

# 5. Shear control -----------------------------------------------------------------
x, nx, ny, nz = s.symbols("x nx ny nz", real=True)
gp = s.diff(s.sin(s.pi * x / 2), x)
v = s.Matrix([nx - t * gp * ny, ny, nz])
area = s.sqrt(v.dot(v).subs(nz**2, 1 - nx**2 - ny**2))
sec = s.simplify(s.diff(area, t, 2).subs(t, 0).subs(nz**2, 1 - nx**2 - ny**2))
expect = gp**2 * ny**2 * (1 - nx**2)
assert s.simplify(sec.subs(nx**2 + ny**2 + nz**2, 1) - expect) == 0
J = s.Matrix([[1, 0, 0], [t * gp, 1, 0], [0, 0, 1]])
assert J.det() == 1 and s.simplify(s.sin(s.pi * (x + 2) / 2) + s.sin(s.pi * x / 2)) == 0
print("shear control: Jacobian 1, g(x+2)=-g(x), area'' density =", expect)
print("ALL ANALYTIC CHECKS PASSED")
