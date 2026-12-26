"""Independent reader for KDR17 splitting-function maps (361x181 projected rasters, 10 colour bins).
Uses colour-bin boundary crossings between adjacent pixels as equations eta(lat,lon)=boundary value,
inverse Winkel Tripel (central meridian 180 E), least squares in real SH (complex-orthonormal, CS phase)."""
import numpy as np
from scipy.special import sph_harm_y

C1 = 2 / np.pi  # cos(phi1)


def wt_fwd(lat, lon, lon0=180.0):
    phi = np.radians(lat)
    lam = np.radians((lon - lon0 + 180.0) % 360.0 - 180.0)
    al = np.arccos(np.clip(np.cos(phi) * np.cos(lam / 2), -1, 1))
    sinc = np.where(al < 1e-12, 1.0, np.sin(al) / np.where(al < 1e-12, 1, al))
    x = 0.5 * (lam * C1 + 2 * np.cos(phi) * np.sin(lam / 2) / sinc)
    y = 0.5 * (phi + np.sin(phi) / sinc)
    return x, y


XMAX = 0.5 * (np.pi * C1 + np.pi)   # at lam=pi, phi=0
YMAX = np.pi / 2


def wt_inv(x, y, lon0=180.0, it=30):
    lam = x / XMAX * np.pi
    phi = y / YMAX * (np.pi / 2) * 0.98
    for _ in range(it):
        lat, lon = np.degrees(phi), np.degrees(lam) + lon0
        fx, fy = wt_fwd(lat, lon, lon0)
        h = 1e-7
        x1, y1 = wt_fwd(np.degrees(phi), np.degrees(lam + h) + lon0, lon0)
        x2, y2 = wt_fwd(np.degrees(phi + h), np.degrees(lam) + lon0, lon0)
        a, b, c, d = (x1 - fx) / h, (x2 - fx) / h, (y1 - fy) / h, (y2 - fy) / h
        det = a * d - b * c
        rx, ry = x - fx, y - fy
        dl = (d * rx - b * ry) / det
        dp = (-c * rx + a * ry) / det
        lam = np.clip(lam + dl, -np.pi, np.pi)
        phi = np.clip(phi + dp, -np.pi / 2 + 1e-9, np.pi / 2 - 1e-9)
    fx, fy = wt_fwd(np.degrees(phi), np.degrees(lam) + lon0, lon0)
    ok = (np.hypot(fx - x, fy - y) < 1e-8)
    return np.degrees(phi), np.degrees(lam) + lon0, ok


def basis(lat, lon, degrees):
    th = np.radians(90 - lat); ph = np.radians(lon)
    cols, labels = [], []
    for s in degrees:
        for t in range(s + 1):
            Y = sph_harm_y(s, t, th, ph)
            if t == 0:
                cols.append(Y.real); labels.append((s, 0, 'r'))
            else:
                cols.append(2 * Y.real); labels.append((s, t, 'r'))
                cols.append(-2 * Y.imag); labels.append((s, t, 'i'))
    return np.array(cols).T, labels


def crossings(img, cbar, width, reg='grid', flip=False):
    cb = np.array(cbar)
    k = -np.ones(img.shape[:2], int)
    for i, c in enumerate(cb):
        k[np.all(img == c, axis=2)] = i
    ny, nx = k.shape
    pts, vals = [], []
    # horizontal neighbours
    a, b = k[:, :-1], k[:, 1:]
    m = (a >= 0) & (b >= 0) & (np.abs(a - b) == 1)
    ii, jj = np.where(m)
    pts.append(np.c_[ii.astype(float), jj + 0.5]); vals.append(-5 * width + np.maximum(a[m], b[m]) * width)
    a, b = k[:-1, :], k[1:, :]
    m = (a >= 0) & (b >= 0) & (np.abs(a - b) == 1)
    ii, jj = np.where(m)
    pts.append(np.c_[ii + 0.5, jj.astype(float)]); vals.append(-5 * width + np.maximum(a[m], b[m]) * width)
    P = np.vstack(pts); v = np.concatenate(vals)
    if reg == 'grid':
        x = -XMAX + P[:, 1] * 2 * XMAX / (nx - 1)
        y = YMAX - P[:, 0] * 2 * YMAX / (ny - 1)
    else:
        x = -XMAX + (P[:, 1] + 0.5) * 2 * XMAX / nx
        y = YMAX - (P[:, 0] + 0.5) * 2 * YMAX / ny
    if flip:
        y = -y
    lat, lon, ok = wt_inv(x, y)
    return lat[ok], lon[ok], v[ok]


def read_map(img, cbar, width, degrees, with_s0=True, **kw):
    lat, lon, v = crossings(img, cbar, width, **kw)
    degs = ([0] if with_s0 else []) + list(degrees)
    G, lab = basis(lat, lon, degs)
    c, *_ = np.linalg.lstsq(G, v, rcond=None)
    res = v - G @ c
    return dict(zip(lab, c)), lab, float(np.sqrt(np.mean(res ** 2))), len(v)


def vec(cd, s):
    out = [cd[(s, 0, 'r')]]
    for t in range(1, s + 1):
        out += [cd[(s, t, 'r')], cd[(s, t, 'i')]]
    return np.array(out)
