"""Read all needed supplementary-figure panels (KDR17 Suppl. Figs 4, 5)."""
import json
import numpy as np
import digit, cst
from fig2read import CB114, CB118

obs = cst.parse('data/cst-coef.dat')
P = {  # key: (page, xref, cbar, width, degrees)
    '1S12_obs': (4, 86, CB114, 2.0, [2, 4]), '1S12_pred': (4, 90, CB114, 2.0, [2, 4]),
    '1S12_dense': (4, 92, CB114, 2.0, [2, 4]), '1S12_light': (4, 94, CB114, 2.0, [2, 4]),
    '2S17_obs': (4, 96, CB114, 4.0, [2]), '2S17_pred': (4, 98, CB114, 4.0, [2]),
    '2S17_dense': (4, 100, CB114, 4.0, [2]), '2S17_light': (4, 102, CB114, 4.0, [2]),
    '2S25_obs': (4, 104, CB118, 6.0, [2, 4, 6]), '2S25_pred': (4, 106, CB118, 6.0, [2, 4, 6]),
    '2S25_dense': (4, 108, CB118, 6.0, [2, 4, 6]), '2S25_light': (4, 110, CB118, 6.0, [2, 4, 6]),
    '2S16_obs': (5, 135, CB114, 4.0, [2, 4, 6]), '2S16_pred': (5, 138, CB114, 4.0, [2, 4, 6]),
    '2S16_dense': (5, 146, CB114, 4.0, [2, 4, 6]), '2S16_light': (5, 148, CB114, 4.0, [2, 4, 6]),
    '2S16_dense_H+10': (5, 140, CB114, 4.0, [2, 4, 6]), '2S16_default_H+10': (5, 142, CB114, 4.0, [2, 4, 6]),
    '2S16_light_H+10': (5, 144, CB114, 4.0, [2, 4, 6]), '2S16_dense_H-10': (5, 150, CB114, 4.0, [2, 4, 6]),
    '2S16_default_H-10': (5, 152, CB114, 4.0, [2, 4, 6]), '2S16_light_H-10': (5, 154, CB114, 4.0, [2, 4, 6]),
}
out, info = {}, {}
for key, (pg, xref, cb, w, degs) in P.items():
    img = np.load(f'img_{pg}_{xref}.npy')
    cd, lab, r, n = digit.read_map(img, cb, w, degs)
    cd2, _, r2, _ = digit.read_map(img, cb, w, degs + [degs[-1] + 2])
    hi = digit.vec(cd2, degs[-1] + 2)
    out[key] = {f'{k[0]},{k[1]},{k[2]}': float(v) for k, v in cd.items()}
    info[key] = dict(n=n, resid=round(r, 3), s0=round(cd[(0, 0, 'r')], 3), max_next_degree=round(float(np.abs(hi).max()), 3))
    msg = ''
    mode = (int(key[0]), int(key[2:4]))
    if key.endswith('_obs'):
        err = max(np.abs(digit.vec(cd, s) - np.array([float(q) for q in obs[mode][s][0]])).max() for s in degs)
        msg = f' max|err| vs cst-coef {err:.4f}'
    print(key, info[key], msg)
json.dump(out, open('supp_readings.json', 'w'), indent=1)
