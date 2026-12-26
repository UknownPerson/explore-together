"""Read the anti-aliased composite main-text Fig. 2 (KDR17): 8 maps, 4 rows x 2 columns."""
import numpy as np
import digit

CB114 = [[202, 50, 0], [232, 120, 0], [255, 180, 0], [255, 205, 0], [255, 230, 0], [227, 230, 10], [190, 205, 110], [180, 180, 240], [130, 130, 240], [30, 30, 220]]
CB118 = [[202, 80, 0], [255, 140, 0], [255, 180, 0], [255, 205, 0], [255, 230, 0], [227, 230, 10], [190, 205, 110], [180, 180, 240], [130, 130, 240], [30, 30, 220]]


def boxes(a):
    nonw = ~np.all(a > 245, axis=2)
    H, W = nonw.shape
    rows = np.where(nonw.any(axis=1))[0]
    # split rows into runs
    runs = np.split(rows, np.where(np.diff(rows) > 5)[0] + 1)
    out = []
    for r in runs:
        sub = nonw[r[0]:r[-1] + 1]
        cols = np.where(sub.any(axis=0))[0]
        cruns = np.split(cols, np.where(np.diff(cols) > 5)[0] + 1)
        out.append([(r[0], r[-1], c[0], c[-1]) for c in cruns])
    return out


def classify(a, cb, tol=12):
    cb = np.array(cb, float)
    d = np.linalg.norm(a[:, :, None, :].astype(float) - cb[None, None], axis=3)
    k = np.argmin(d, axis=2)
    k[np.min(d, axis=2) > tol] = -1
    return k


def crossings(k, maxgap=6):
    pts, vals = [], []
    for axis in (0, 1):
        kk = k if axis == 1 else k.T
        for i in range(kk.shape[0]):
            row = kk[i]
            idx = np.where(row >= 0)[0]
            if idx.size < 2:
                continue
            a, b = idx[:-1], idx[1:]
            ka, kb = row[a], row[b]
            m = (np.abs(ka - kb) == 1) & (b - a <= maxgap)
            mid = 0.5 * (a[m] + b[m])
            v = np.maximum(ka[m], kb[m]) - 5
            if axis == 1:
                pts.append(np.c_[np.full(mid.size, i, float), mid])
            else:
                pts.append(np.c_[mid, np.full(mid.size, i, float)])
            vals.append(v)
    return np.vstack(pts), np.concatenate(vals).astype(float)


def read(a, box, cb, degrees, width=1.0):
    r0, r1, c0, c1 = box
    sub = a[r0:r1 + 1, c0:c1 + 1]
    k = classify(sub, cb)
    P, v = crossings(k)
    ny, nx = sub.shape[:2]
    x = -digit.XMAX + (P[:, 1] + 0.5) * 2 * digit.XMAX / nx
    y = digit.YMAX - (P[:, 0] + 0.5) * 2 * digit.YMAX / ny
    lat, lon, ok = digit.wt_inv(x, y)
    G, lab = digit.basis(lat[ok], lon[ok], [0] + list(degrees))
    c, *_ = np.linalg.lstsq(G, v[ok] * width, rcond=None)
    res = v[ok] * width - G @ c
    return dict(zip(lab, c)), float(np.sqrt(np.mean(res ** 2))), int(ok.sum())


if __name__ == "__main__":
    import cst
    obs = cst.parse('data/cst-coef.dat')
    a = np.load('fig2.npy')
    B = boxes(a)
    for r in B:
        print([(b, b[1] - b[0] + 1, b[3] - b[2] + 1) for b in r])
    # unit-width fits of observed panels -> infer bin width by regression on obs coefficients
    for name, box, cb, mode, degs in [('2S16 obs', B[0][0], CB114, (2, 16), [2, 4, 6]),
                                      ('3S26 obs', B[2][0], CB118, (3, 26), [2, 4])]:
        cd, rr, n = read(a, box, cb, degs)
        est = np.concatenate([digit.vec(cd, s) for s in degs])
        tru = np.concatenate([[float(q) for q in obs[mode][s][0]] for s in degs])
        w = float(est @ tru / (est @ est))
        print(name, 'n', n, 'implied bin width', round(w, 4), 'max err after scaling by round(w)',
              round(float(np.abs(est * round(w) - tru).max()), 4))
