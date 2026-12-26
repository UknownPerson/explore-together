"""Analytic anisotropic PREM (Dziewonski & Anderson 1981), reference period 1 s.
Returns rho [g/cc], vpv, vph, vsv, vsh [km/s], eta, Qmu, Qkappa at radius r_km.
Layer index chosen by explicit (r0, r1] intervals so callers control the side of a discontinuity."""
import numpy as np

RE = 6371.0
# (r_bot, r_top, rho, vpv, vph, vsv, vsh, eta, Qmu, Qk) with polynomial coefficient lists in x=r/RE
L = []
def P(*c): return list(c)
L.append((0.0, 1221.5, P(13.0885, 0, -8.8381), P(11.2622, 0, -6.3640), None, P(3.6678, 0, -4.4475), None, None, 84.6, 1327.7))
L.append((1221.5, 3480.0, P(12.5815, -1.2638, -3.6426, -5.5281), P(11.0487, -4.0362, 4.8023, -13.5732), None, P(0.0), None, None, 0.0, 57823.))
RHO_LM = P(7.9565, -6.4761, 5.5283, -3.0807)
L.append((3480.0, 3630.0, RHO_LM, P(15.3891, -5.3181, 5.5242, -2.5514), None, P(6.9254, 1.4672, -2.0834, 0.9783), None, None, 312., 57823.))
L.append((3630.0, 5600.0, RHO_LM, P(24.9520, -40.4673, 51.4832, -26.6419), None, P(11.1671, -13.7818, 17.4575, -9.2777), None, None, 312., 57823.))
L.append((5600.0, 5701.0, RHO_LM, P(29.2766, -23.6027, 5.5242, -2.5514), None, P(22.3459, -17.2473, -2.0834, 0.9783), None, None, 312., 57823.))
L.append((5701.0, 5771.0, P(5.3197, -1.4836), P(19.0957, -9.8672), None, P(9.9839, -4.9324), None, None, 143., 57823.))
L.append((5771.0, 5971.0, P(11.2494, -8.0298), P(39.7027, -32.6166), None, P(22.3512, -18.5856), None, None, 143., 57823.))
L.append((5971.0, 6151.0, P(7.1089, -3.8045), P(20.3926, -12.2569), None, P(8.9496, -4.4597), None, None, 143., 57823.))
ANI = (P(2.6910, 0.6924), P(0.8317, 7.2180), P(3.5908, 4.6172), P(5.8582, -1.4678), P(-1.0839, 5.7176), P(3.3687, -2.4778))
L.append((6151.0, 6291.0) + ANI + (80., 57823.))
L.append((6291.0, 6346.6) + ANI + (600., 57823.))
L.append((6346.6, 6356.0, P(2.900), P(6.800), None, P(3.900), None, None, 600., 57823.))
L.append((6356.0, 6368.0, P(2.600), P(5.800), None, P(3.200), None, None, 600., 57823.))
L.append((6368.0, 6371.0, P(1.020), P(1.450), None, P(0.0), None, None, 0.0, 57823.))
BOUNDS = [l[0] for l in L] + [RE]
FLUID = {1, 12}


def poly(c, x):
    return sum(ci * x ** i for i, ci in enumerate(c))


def layer_props(i, r):
    lay = L[i]
    x = r / RE
    rho = poly(lay[2], x)
    vpv = poly(lay[3], x); vph = poly(lay[4], x) if lay[4] else vpv
    vsv = poly(lay[5], x); vsh = poly(lay[6], x) if lay[6] else vsv
    eta = poly(lay[7], x) if lay[7] else 1.0
    return rho, vpv, vph, vsv, vsh, eta, lay[8], lay[9]


if __name__ == "__main__":
    import sys
    rows = [list(map(float, l.split(','))) for l in open(sys.argv[1]) if l.strip()]
    rows = rows[::-1]  # increasing radius
    worst = 0
    prev = None
    for k, rw in enumerate(rows):
        r = rw[0]
        # layer: if duplicate radius, first occurrence (lower) belongs to lower layer
        cands = [i for i in range(len(L)) if L[i][0] <= r <= L[i][1]]
        dup_lower = (k + 1 < len(rows) and rows[k + 1][0] == r)
        i = cands[0] if dup_lower or len(cands) == 1 else cands[-1]
        p = layer_props(i, r)
        csv = (rw[2], rw[3], rw[4], rw[5], rw[6], rw[7])
        d = max(abs(a - b) for a, b in zip(p[:6], csv))
        worst = max(worst, d)
        if d > 6e-4:
            print("mismatch", r, i, np.round(p[:6], 5), csv)
    print("rows", len(rows), "max abs diff", worst)
