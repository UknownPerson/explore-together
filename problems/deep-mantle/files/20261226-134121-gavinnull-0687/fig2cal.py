"""Register composite-map geometry against fields with known coefficients, then read unknown maps."""
import json
import numpy as np
from scipy.optimize import least_squares
import digit
import fig2read as F
import fig2geo as FG


def field_at(cd, lat, lon):
    degs = sorted(set(k[0] for k in cd))
    G, lab = digit.basis(lat, lon, degs)
    return G @ np.array([cd[k] for k in lab])


def calib(a, box, cb, cd_known, w0, g0, fit_w=False):
    r0, r1, c0, c1 = box
    sub = a[r0:r1 + 1, c0:c1 + 1]
    k = F.classify(sub, cb)
    P, v = F.crossings(k)
    def resid(p):
        cx, cy, sx, sy = p[:4]
        w = p[4] if fit_w else w0
        x = (P[:, 1] + 0.5 - cx) / sx
        y = (cy - (P[:, 0] + 0.5)) / sy
        lat, lon, ok = digit.wt_inv(x, y, it=12)
        r = np.zeros(len(v))
        r[ok] = field_at(cd_known, lat[ok], lon[ok]) - v[ok] * w
        r[~ok] = 5.0
        return r
    p0 = list(g0) + ([w0] if fit_w else [])
    sol = least_squares(resid, p0, loss='soft_l1', f_scale=0.5, diff_step=1e-4)
    return sol.x, float(np.sqrt(np.mean(sol.fun ** 2)))


if __name__ == "__main__":
    import cst
    obs = cst.parse('data/cst-coef.dat')
    a = np.load('fig2.npy')
    B = F.boxes(a)
    def known_obs(mode, degs):
        cd = {(0, 0, 'r'): 0.0}
        for s in degs:
            c = [float(q) for q in obs[mode][s][0]]
            cd[(s, 0, 'r')] = c[0]
            for t in range(1, s + 1):
                cd[(s, t, 'r')] = c[2 * t - 1]; cd[(s, t, 'i')] = c[2 * t]
        return cd
    sup = json.load(open('supp_readings.json'))
    def known_sup(key):
        return {tuple([int(z) if z.lstrip('-').isdigit() else z for z in k.split(',')]): v for k, v in sup[key].items()}
    res = {}
    # column 0: observed maps (known)
    for (ri, mode, degs, cb, w) in [(0, (2, 16), [2, 4, 6], F.CB114, 4.0), (2, (3, 26), [2, 4], F.CB118, None)]:
        g0, _ = FG.fit_box(a, B[ri][0])
        fitw = w is None
        g, rms = calib(a, B[ri][0], cb, known_obs(mode, degs), 8.0 if fitw else w, g0, fit_w=fitw)
        print('col0 row', ri, mode, 'geom', np.round(g, 3), 'rms', round(rms, 3))
        res[('c0', ri)] = g
    # column 1 row 0: 2S16 prediction known from supplementary figure 5 reading
    g0, _ = FG.fit_box(a, B[0][1])
    g, rms = calib(a, B[0][1], F.CB114, known_sup('2S16_pred'), 4.0, g0)
    print('col1 row0 geom', np.round(g, 3), 'rms', round(rms, 3))
    res[('c1', 0)] = g
    json.dump({f'{k[0]}_{k[1]}': list(map(float, v)) for k, v in res.items()}, open('fig2geom.json', 'w'), indent=1)
