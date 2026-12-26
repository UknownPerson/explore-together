"""Independent SP12RTS reader: radial cubic spline (21 knots, 3-point end slopes),
real SH with complex-orthonormal CS-phase normalisation; mask and project."""
import sys
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.special import sph_harm_y

KN = np.array([-1.00000, -0.78631, -0.59207, -0.41550, -0.25499, -0.10909, 0.02353, 0.14409,
               0.25367, 0.35329, 0.44384, 0.52615, 0.60097, 0.66899, 0.73081, 0.78701,
               0.83810, 0.88454, 0.92675, 0.96512, 1.00000])


def read_sph(path):
    lines = open(path).read().splitlines()
    head = lines[0].split()
    lmax, nsp = int(head[0]), int(head[2])
    mask = head[3]
    nb = mask.count('1')
    vals = np.array(' '.join(lines[1:]).split(), float)
    nat = (lmax + 1) ** 2
    assert vals.size == nb * nat, (vals.size, nb, nat)
    return lmax, vals.reshape(nb, nat)


def d3(x, y):  # derivative at x[0] of quadratic through first three points
    x0, x1, x2 = x[:3]
    y0, y1, y2 = y[:3]
    return y0 * (2 * x0 - x1 - x2) / ((x0 - x1) * (x0 - x2)) + y1 * (x0 - x2) / ((x1 - x0) * (x1 - x2)) \
        + y2 * (x0 - x1) / ((x2 - x0) * (x2 - x1))


def basis(xd):
    out = np.zeros(21)
    for k in range(21):
        y = np.zeros(21); y[k] = 1
        a = d3(KN, y); b = d3(KN[::-1], y[::-1])
        out[k] = CubicSpline(KN, y, bc_type=((1, a), (1, b)))(xd)
    return out


def coeffs_at(path, depth):
    lmax, C = read_sph(path)
    r = 6371. - depth
    xd = -1 + 2 * (r - 3480.) / (6346.619 - 3480.)
    w = basis(xd)  # w[k] for knot k (k=0 at CMB)
    # file block i (0-based) <-> knot 20-i
    return lmax, sum(w[20 - i] * C[i] for i in range(21))


def field(lmax, a, lat, lon):
    th = np.radians(90 - lat); ph = np.radians(lon)
    f = np.zeros(np.broadcast(th, ph).shape)
    i = 0
    for l in range(lmax + 1):
        for m in range(l + 1):
            Y = sph_harm_y(l, m, th, ph)  # CS phase, complex orthonormal
            P = (Y * np.exp(-1j * m * ph)).real  # X_lm(theta)
            if m == 0:
                f = f + a[i] * P; i += 1
            else:
                f = f + a[i] * P * np.cos(m * ph) + a[i + 1] * P * np.sin(m * ph); i += 2
    return f


def grid(step=2.0):
    lat = np.arange(-90 + step / 2, 90, step)
    lon = np.arange(-180 + step / 2, 180, step)
    LON, LAT = np.meshgrid(lon, lat)
    area = np.radians(step) * (np.sin(np.radians(LAT + step / 2)) - np.sin(np.radians(LAT - step / 2)))
    return LAT, LON, area


def project(F, LAT, LON, area, s):
    th = np.radians(90 - LAT); ph = np.radians(LON)
    return np.array([np.sum(F * np.conj(sph_harm_y(s, t, th, ph)) * area) for t in range(s + 1)])


def realvec(c):  # [c_s0, Re c_s1, Im c_s1, ...]
    out = [c[0].real]
    for t in range(1, len(c)):
        out += [c[t].real, c[t].imag]
    return np.array(out)


if __name__ == "__main__":
    path = sys.argv[1]
    depth = float(sys.argv[2]) if len(sys.argv) > 2 else 2850.
    step = float(sys.argv[3]) if len(sys.argv) > 3 else 2.0
    lmax, a = coeffs_at(path, depth)
    print("zero-order term (percent):", 100 * a[0] / np.sqrt(4 * np.pi))
    LAT, LON, area = grid(step)
    v = field(lmax, a, LAT, LON)
    print("area check", area.sum() / (4 * np.pi))
    for thr in (-0.001,):
        M = v < thr
        L = np.where(M, v, 0.0)
        print("threshold", thr, "area fraction", (area * M).sum() / (4 * np.pi))
        afr = (area * M * (LON >= -80) * (LON < 100)).sum() / (4 * np.pi)
        print("  Africa sector [-80,100) frac", afr, "Pacific", (area * M).sum() / (4 * np.pi) - afr)
        for s in (2, 4, 6):
            print("  L_s", s, np.round(realvec(project(L, LAT, LON, area, s)), 7).tolist())
    # demeaned-before-mask variant
    vd = v - a[0] / np.sqrt(4 * np.pi)
    print("demeaned-first area fraction", (area * (vd < -0.001)).sum() / (4 * np.pi))
