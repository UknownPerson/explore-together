import numpy as np
import digit, cst
obs = cst.parse('data/cst-coef.dat')
CB114 = [[202, 50, 0], [232, 120, 0], [255, 180, 0], [255, 205, 0], [255, 230, 0], [227, 230, 10], [190, 205, 110], [180, 180, 240], [130, 130, 240], [30, 30, 220]]
CB118 = [[202, 80, 0], [255, 140, 0], [255, 180, 0], [255, 205, 0], [255, 230, 0], [227, 230, 10], [190, 205, 110], [180, 180, 240], [130, 130, 240], [30, 30, 220]]
panels = [((1, 12), 86, CB114, 2.0, [2, 4]), ((2, 17), 96, CB114, 4.0, [2]), ((2, 25), 104, CB118, 6.0, [2, 4, 6])]
for reg in ('grid', 'pixel'):
    for flip in (False, True):
        worst = 0; rms = []
        for mode, xref, cb, w, degs in panels:
            img = np.load(f'img_4_{xref}.npy')
            cd, lab, r, n = digit.read_map(img, cb, w, degs, reg=reg, flip=flip)
            for s in degs:
                truth = np.array([float(q) for q in obs[mode][s][0]])
                d = digit.vec(cd, s) - truth
                worst = max(worst, np.abs(d).max()); rms += list(d)
        print(reg, flip, 'max abs err', round(worst, 4), 'rms', round(float(np.sqrt(np.mean(np.square(rms)))), 4))
reg, flip = 'grid', False
for mode, xref, cb, w, degs in panels:
    img = np.load(f'img_4_{xref}.npy')
    cd, lab, r, n = digit.read_map(img, cb, w, degs + [degs[-1] + 2], reg=reg, flip=flip)
    print(mode, 'n', n, 'resid rms', round(r, 3), 's0', round(cd[(0, 0, 'r')], 3))
    for s in degs + [degs[-1] + 2]:
        tr = [float(q) for q in obs[mode][s][0]] if s in obs[mode] else None
        print('  s', s, np.round(digit.vec(cd, s), 3).tolist(), 'obs', tr)
