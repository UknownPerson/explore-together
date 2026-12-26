"""Fit Winkel Tripel outline (centre cx,cy; scales sx,sy in pixels per unit) to each composite map."""
import numpy as np
from scipy.optimize import least_squares, brentq
import digit
import fig2read as F

PH = np.linspace(-np.pi / 2 + 1e-6, np.pi / 2 - 1e-6, 2001)
XB, YB = digit.wt_fwd(np.degrees(PH), np.full(PH.shape, 360.0 - 1e-9))  # lambda -> +pi (lon0=180)
XB = np.abs(XB)


def xb_of_y(y):
    return np.interp(y, YB, XB, left=np.nan, right=np.nan)


def fit_box(a, box):
    r0, r1, c0, c1 = box
    sub = a[r0:r1 + 1, c0:c1 + 1]
    nonw = ~np.all(sub > 245, axis=2)
    rows, L, R = [], [], []
    for i in range(sub.shape[0]):
        j = np.where(nonw[i])[0]
        if j.size:
            rows.append(i); L.append(j[0]); R.append(j[-1] + 1.0)  # edge positions in pixel-edge coords
    rows = np.array(rows, float) + 0.5; L = np.array(L, float); R = np.array(R, float)
    def resid(p):
        cx, cy, sx, sy = p
        y = (cy - rows) / sy
        xb = xb_of_y(y)
        ok = np.isfinite(xb) & (np.abs(y) < 1.3)
        out = np.zeros(2 * rows.size)
        out[:rows.size][ok] = (cx + sx * xb[ok]) - R[ok]
        out[rows.size:][ok] = (cx - sx * xb[ok]) - L[ok]
        out[:rows.size][~ok] = 0; out[rows.size:][~ok] = 0
        return out
    W, H = sub.shape[1], sub.shape[0]
    p0 = [W / 2, H / 2, W / (2 * digit.XMAX), W / (2 * digit.XMAX)]
    sol = least_squares(resid, p0, loss='soft_l1', f_scale=1.0)
    r = resid(sol.x)
    return sol.x, float(np.median(np.abs(r[r != 0])))


def read(a, box, cb, degrees, width, geo):
    r0, r1, c0, c1 = box
    sub = a[r0:r1 + 1, c0:c1 + 1]
    k = F.classify(sub, cb)
    P, v = F.crossings(k)
    cx, cy, sx, sy = geo
    x = (P[:, 1] + 0.5 - cx) / sx
    y = (cy - (P[:, 0] + 0.5)) / sy
    lat, lon, ok = digit.wt_inv(x, y)
    G, lab = digit.basis(lat[ok], lon[ok], [0] + list(degrees))
    c, *_ = np.linalg.lstsq(G, v[ok] * width, rcond=None)
    return dict(zip(lab, c)), int(ok.sum())


if __name__ == "__main__":
    import cst
    obs = cst.parse('data/cst-coef.dat')
    a = np.load('fig2.npy')
    B = F.boxes(a)
    geos = {}
    for ri, r in enumerate(B):
        for ci, b in enumerate(r):
            g, med = fit_box(a, b)
            geos[(ri, ci)] = g
            print(ri, ci, np.round(g, 2), 'sx/sy', round(g[2] / g[3], 4), 'median edge resid px', round(med, 3))
    for name, key, cb, mode, degs in [('2S16 obs', (0, 0), F.CB114, (2, 16), [2, 4, 6]),
                                      ('3S26 obs', (2, 0), F.CB118, (3, 26), [2, 4])]:
        cd, n = read(a, B[key[0]][key[1]], cb, degs, 1.0, geos[key])
        est = np.concatenate([digit.vec(cd, s) for s in degs])
        tru = np.concatenate([[float(q) for q in obs[mode][s][0]] for s in degs])
        w = float(est @ tru / (est @ est))
        print(name, 'n', n, 'implied width', round(w, 4), 'max err with round width',
              round(float(np.abs(est * round(w) - tru).max()), 4))
