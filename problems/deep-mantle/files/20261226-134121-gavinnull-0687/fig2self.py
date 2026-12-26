"""Self-calibrated reading (geometry + coefficients jointly) of composite Fig. 2 maps,
validated on panels whose coefficients are known independently."""
import json
import numpy as np
from scipy.optimize import least_squares
import digit
import fig2read as F
import fig2geo as FG
import cst


def selfcal(a, box, cb, degs, width, g0):
    r0, r1, c0, c1 = box
    sub = a[r0:r1 + 1, c0:c1 + 1]
    k = F.classify(sub, cb)
    P, v = F.crossings(k)
    vv = v * width
    def solve(p):
        cx, cy, sc = p
        x = (P[:, 1] + 0.5 - cx) / sc
        y = (cy - (P[:, 0] + 0.5)) / sc
        lat, lon, ok = digit.wt_inv(x, y, it=12)
        G, lab = digit.basis(lat[ok], lon[ok], [0] + degs)
        c, *_ = np.linalg.lstsq(G, vv[ok], rcond=None)
        r = np.full(len(v), 3.0); r[ok] = vv[ok] - G @ c
        return r, dict(zip(lab, c))
    sol = least_squares(lambda p: solve(p)[0], [g0[0], g0[1], 0.5 * (g0[2] + g0[3])], diff_step=1e-4)
    r, cd = solve(sol.x)
    return sol.x, cd, float(np.sqrt(np.mean(r ** 2)))


if __name__ == "__main__":
    obs = cst.parse('data/cst-coef.dat')
    sup = json.load(open('supp_readings.json'))
    a = np.load('fig2.npy')
    B = F.boxes(a)
    def ref_obs(mode, s):
        return np.array([float(q) for q in obs[mode][s][0]])
    def ref_sup(key, s):
        d = {tuple(int(z) if z.lstrip('-').isdigit() else z for z in k.split(',')): v for k, v in sup[key].items()}
        return digit.vec(d, s)
    cases = [((0, 0), F.CB114, [2, 4, 6], 4.0, '2S16 obs', lambda s: ref_obs((2, 16), s)),
             ((0, 1), F.CB114, [2, 4, 6], 4.0, '2S16 pred', lambda s: ref_sup('2S16_pred', s)),
             ((1, 0), F.CB114, [2, 4, 6], 4.0, '2S16 dense', lambda s: ref_sup('2S16_dense', s)),
             ((1, 1), F.CB114, [2, 4, 6], 4.0, '2S16 light', lambda s: ref_sup('2S16_light', s)),
             ((2, 0), F.CB118, [2, 4], 8.0, '3S26 obs', lambda s: ref_obs((3, 26), s)),
             ((2, 1), F.CB118, [2, 4], 8.0, '3S26 pred', None),
             ((3, 0), F.CB118, [2, 4], 8.0, '3S26 dense', None),
             ((3, 1), F.CB118, [2, 4], 8.0, '3S26 light', None)]
    out = {}
    for (ri, ci), cb, degs, w, name, ref in cases:
        g0, _ = FG.fit_box(a, B[ri][ci])
        g, cd, rms = selfcal(a, B[ri][ci], cb, degs, w, g0)
        msg = ''
        if ref is not None:
            err = max(np.abs(digit.vec(cd, s) - ref(s)).max() for s in degs)
            msg = f'max|diff| vs reference {err:.4f}'
        print(name, 'geom', np.round(g, 3), 'abs cy', round(B[ri][ci][0] + g[1], 2), 'rms', round(rms, 3), msg)
        out[name] = {f'{k[0]},{k[1]},{k[2]}': float(v) for k, v in cd.items()}
        print('   s2', np.round(digit.vec(cd, 2), 3).tolist())
    json.dump(out, open('fig2_readings.json', 'w'), indent=1)
