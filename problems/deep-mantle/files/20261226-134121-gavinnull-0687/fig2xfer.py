import json
import numpy as np
import digit
import fig2read as F
import fig2geo as FG
a = np.load('fig2.npy')
B = F.boxes(a)
g = json.load(open('fig2geom.json'))
c0r0, c0r2, c1r0 = g['c0_0'], g['c0_2'], g['c1_0']
cx = c1r0[0] + (c0r2[0] - c0r0[0])
cy_abs = c1r0[1] + B[0][1][0] + (c0r2[1] + B[2][0][0] - (c0r0[1] + B[0][0][0]))
cy = cy_abs - B[2][1][0]
sx = c1r0[2] * c0r2[2] / c0r0[2]; sy = c1r0[3] * c0r2[3] / c0r0[3]
out = {}
for (ri, name) in [(2, '3S26 pred'), (3, None)]:
    if name is None:
        continue
    cd, n = FG.read(a, B[ri][1], F.CB118, [2, 4], 8.0, (cx, cy, sx, sy))
    print(name, 'transferred geom', np.round([cx, cy, sx, sy], 3), 'n', n)
    print('  s2', np.round(digit.vec(cd, 2), 3).tolist())
    print('  s4', np.round(digit.vec(cd, 4), 3).tolist())
    out[name] = {f'{k[0]},{k[1]},{k[2]}': float(v) for k, v in cd.items()}
json.dump(out, open('fig2_xfer.json', 'w'), indent=1)
