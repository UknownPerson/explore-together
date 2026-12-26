"""Independent recheck of near-wall u_z variance peak extrapolation (pipe, B-G).
Usage: python verify.py DATA_DIR > verify_out.txt
DATA_DIR holds the public files from https://newton.dma.uniroma1.it/pipe/ :
  RetauN.dat (stat_new/Pipe_profiles_RetauN.dat), Retau1140_{FY,L,LL}.dat, flowprop_2025.dat
"""
import sys, os, itertools
import numpy as np
from scipy.optimize import linprog

D = sys.argv[1]
TABLE = {'B': (500, 495.6), 'C': (1140, 1132.2), 'D': (2000, 1972.0), 'E': (3000, 3026.8),
         'F': (6000, 6006.4), 'G': (12000, 12054.5)}  # README CASES table, Re_tau = u_tau R / nu
VAR = {'C-FY': ('1140_FY', 1132.2), 'C-L': ('1140_L', 1132.3), 'C-LL': ('1140_LL', 1131.0)}


def load(path):
    rows, head = [], None
    for ln in open(path, encoding='latin-1'):
        s = ln.split()
        if 'Friction Reynolds number' in ln:
            head = float(ln.split('=')[1])
        try:
            v = [float(t) for t in s]
        except ValueError:
            continue
        if len(v) >= 4:
            rows.append(v)
    a = np.array(rows)
    return a[:, 0], a[:, 3], head          # y+, <u_z'u_z'>+ (variance, not rms)


def peaks(y, v, lo=5.0, hi=40.0):
    idx = np.where((y >= lo) & (y <= hi))[0]
    k = idx[np.argmax(v[idx])]
    assert idx[0] < k < idx[-1], 'peak at window edge'
    assert np.sum(v[idx] == v[k]) == 1
    xs, fs = y[k-1:k+2], v[k-1:k+2]
    c2, c1, c0 = np.polyfit(xs, fs, 2)         # exact through 3 non-uniform points
    assert c2 < 0
    yv = -c1 / (2*c2)
    assert xs[0] < yv < xs[2]
    return dict(k=k, yg=y[k], Pg=v[k], yq=yv, Pq=np.polyval([c2, c1, c0], yv))


def fit_predict(x_tr, P_tr, x_te):
    out = {}
    for name, t in (('L', np.log), ('Q', lambda x: -np.asarray(x)**-0.25)):
        A = np.vstack([np.ones(len(x_tr)), t(np.asarray(x_tr))]).T
        coef, *_ = np.linalg.lstsq(A, P_tr, rcond=None)
        res = P_tr - A @ coef
        out[name] = dict(coef=coef, rms=np.sqrt(np.mean(res**2)),
                         pred=coef[0] + coef[1]*t(np.asarray(x_te)))
    return out


def score(pk, xs, key='Pq', override=None):
    P = {c: pk[c][key] for c in pk}
    if override:
        P.update(override)
    tr, te = 'BCDE', 'FG'
    fp = fit_predict([xs[c] for c in tr], np.array([P[c] for c in tr]), [xs[c] for c in te])
    obs = np.array([P[c] for c in te])
    eL, eQ = obs - fp['L']['pred'], obs - fp['Q']['pred']
    return fp, eL, eQ, np.mean(np.abs(eQ)) - np.mean(np.abs(eL))


pk, xs, xh = {}, {}, {}
print('case file x_table x_header gridrow y_grid P_grid y_quad P_quad slope_loglog maxP_y>40')
for c, (lab, x) in TABLE.items():
    y, v, h = load(os.path.join(D, f'Retau{lab}.dat'))
    p = peaks(y, v)
    pk[c], xs[c], xh[c] = p, x, h
    sl = np.log(v[1]/v[0]) / np.log(y[1]/y[0])
    print(c, f'Retau{lab}.dat', x, h, p['k'], f"{p['yg']:.5f} {p['Pg']:.6f} {p['yq']:.5f} {p['Pq']:.6f}",
          f'{sl:.5f}', f'{v[y > 40].max():.5f}')
    for lo, hi in ((3, 30), (8, 25), (5, 100)):
        assert abs(peaks(y, v, lo, hi)['Pq'] - p['Pq']) < 1e-12

fp, eL, eQ, S = score(pk, xs)
print('\nMAIN (3-pt quadratic, table x, equal weights, train B-E)')
for n in 'LQ':
    print(n, 'coef', fp[n]['coef'], 'train rms', round(fp[n]['rms'], 8), 'pred F,G', fp[n]['pred'])
print('e=P-Phat  L:', eL, ' Q:', eQ)
print('MAE L %.6f  MAE Q %.6f  S=MAE_Q-MAE_L %.8f' % (np.mean(abs(eL)), np.mean(abs(eQ)), S))
print('per-point |eQ|-|eL|:', np.abs(eQ) - np.abs(eL))

print('\nSENSITIVITY  (|eQ|-|eL| at F, G ; S)')
def rep(tag, r):
    _, a, b, s = r
    print(f'{tag:45s}', np.round(np.abs(b) - np.abs(a), 6), round(s, 6))
rep('grid max, train+test', score(pk, xs, 'Pg'))
fp0 = fp
Fg, Gg = pk['F']['Pg'], pk['G']['Pg']
eLg, eQg = np.array([Fg, Gg]) - fp0['L']['pred'], np.array([Fg, Gg]) - fp0['Q']['pred']
print(f"{'frozen quad model, test on grid max':45s}", np.round(abs(eQg)-abs(eLg), 6), round(np.mean(abs(eQg))-np.mean(abs(eLg)), 6))
rep('header x for all cases', score(pk, xh))
xFG = dict(xs); xFG['F'], xFG['G'] = xh['F'], xh['G']
rep('header x only for F,G', score(pk, xFG))

# flowprop_2025 column 6 (peak, 3-pt parabola), row order B,C,C-FY,C-L,C-LL,D,E,F,G
fl = [ln.split() for ln in open(os.path.join(D, 'flowprop_2025.dat')) if not ln.startswith('#') and ln.strip()]
names = ['B', 'C', 'C-FY', 'C-L', 'C-LL', 'D', 'E', 'F', 'G']
fpk = {n: float(r[5]) for n, r in zip(names, fl)}
fre = {n: float(r[1]) for n, r in zip(names, fl)}
print('profile peak minus flowprop peak:', {c: f"{pk[c]['Pq']-fpk[c]:+.8f}" for c in TABLE})
print('flowprop Re_tau:', {n: round(v, 1) for n, v in fre.items()})
rep('flowprop peak for F only', score(pk, xs, override={'F': fpk['F']}))
rep('flowprop peak for C and F', score(pk, xs, override={'C': fpk['C'], 'F': fpk['F']}))
rep('flowprop peaks all six', score(pk, xs, override={c: fpk[c] for c in TABLE}))
rep('flowprop peaks + flowprop Re_tau', score(pk, {c: fre[c] for c in TABLE}, override={c: fpk[c] for c in TABLE}))

# tie of F alone under frozen model
tF = np.mean(abs(eQ)) - np.mean(abs(eL))
print('F single-point tie: P_F where |eQ_F|=|eL_F|:', (fp['L']['pred'][0] + fp['Q']['pred'][0]) / 2,
      ' shift', (fp['L']['pred'][0] + fp['Q']['pred'][0]) / 2 - pk['F']['Pq'])

print('\nC VARIANTS (replace C in training)')
for n, (lab, x) in VAR.items():
    y, v, h = load(os.path.join(D, f'Retau{lab}.dat'))
    p = peaks(y, v)
    r = score(pk, dict(xs, C=x), override={'C': p['Pq']})
    print(n, 'row', p['k'], f"y_q {p['yq']:.5f} P_q {p['Pq']:.6f} dP vs C {p['Pq']-pk['C']['Pq']:+.6f}",
          'max pred shift', np.round(np.max(np.abs(np.r_[r[0]['L']['pred']-fp['L']['pred'], r[0]['Q']['pred']-fp['Q']['pred']])), 7),
          'S', round(r[3], 6), 'F,G', np.round(np.abs(r[2])-np.abs(r[1]), 6))

print('\nCONTROLS: noise-free data from each law on the six x')
x6 = np.array([xs[c] for c in 'BCDEFG'])
for gen, P6 in (('L', 3.0 + 0.7*np.log(x6)), ('Q', 10.9 - 16.4*x6**-0.25)):
    f = fit_predict(x6[:4], P6[:4], x6[4:])
    print('gen', gen, {n: (round(f[n]['rms'], 6), np.round(P6[4:]-f[n]['pred'], 6).tolist()) for n in 'LQ'})

print('\nSIX-POINT REFIT and far predictions')
f6 = fit_predict(x6, np.array([pk[c]['Pq'] for c in 'BCDEFG']), [24000, 50000, 100000])
print('rms L,Q', f6['L']['rms'], f6['Q']['rms'], 'L-Q at 24k,50k,100k', f6['L']['pred'] - f6['Q']['pred'])

print('\nMIN UNIFORM PERTURBATION TO TIE (LP over all 16 sign branches)')
# e = A (P + delta); rows LF, LG, QF, QG
def wts(t):
    tt = t(np.array([xs[c] for c in 'BCDE'])); te = t(np.array([xs[c] for c in 'FG']))
    m = tt.mean(); return 0.25 + np.outer(te - m, tt - m) / np.sum((tt - m)**2)
WL, WQ = wts(np.log), wts(lambda x: -x**-0.25)
A = np.zeros((4, 6))
A[0, :4], A[1, :4], A[2, :4], A[3, :4] = -WL[0], -WL[1], -WQ[0], -WQ[1]
A[0, 4] = A[2, 4] = 1; A[1, 5] = A[3, 5] = 1
P6 = np.array([pk[c]['Pq'] for c in 'BCDEFG'])
e0 = A @ P6
assert np.allclose(e0, np.r_[eL, eQ])

def min_r(free):
    best, bs, bd = np.inf, None, np.full(6, np.nan)
    for s in itertools.product([1, -1], repeat=4):   # sign of each error in branch
        s = np.array(s)
        # S = 0.5*(sQF eQF + sQG eQG - sLF eLF - sLG eLG) >= 0 ; s_i e_i >= 0 ; |d_j|<=r ; minimize r
        g = 0.5 * (s[2]*A[2] + s[3]*A[3] - s[0]*A[0] - s[1]*A[1])
        S0 = 0.5 * (s[2]*e0[2] + s[3]*e0[3] - s[0]*e0[0] - s[1]*e0[1])
        nv = 7  # d1..d6, r
        Aub, bub = [], []
        Aub.append(np.r_[-g, 0]); bub.append(S0)
        for i in range(4):
            Aub.append(np.r_[-s[i]*A[i], 0]); bub.append(s[i]*e0[i])
        for j in range(6):
            for sg in (1, -1):
                row = np.zeros(nv); row[j] = sg; row[6] = -1; Aub.append(row); bub.append(0)
        bounds = [(None, None) if free[j] else (0, 0) for j in range(6)] + [(0, None)]
        r = linprog(np.r_[np.zeros(6), 1], A_ub=np.array(Aub), b_ub=np.array(bub), bounds=bounds, method='highs')
        if r.status == 0 and r.x[6] < best:
            best, bs, bd = r.x[6], s, r.x[:6]
    return best, bs, np.sign(np.round(bd, 12))

for tag, fr in (('all six', [1]*6), ('B-E only', [1, 1, 1, 1, 0, 0]), ('F,G only', [0, 0, 0, 0, 1, 1]),
                ('F only', [0, 0, 0, 0, 1, 0]), ('G only', [0, 0, 0, 0, 0, 1])):
    r, s, d = min_r(fr)
    print(f'{tag:10s} r_min={r:.11f} branch={s} dir={d}')

print('\nSYNTHETIC PEAK ON ACTUAL GRIDS  f=8exp(-z^2/1.62)(1+0.15z), z=ln(y/15)')
f = lambda y: 8*np.exp(-np.log(y/15)**2/1.62)*(1 + 0.15*np.log(y/15))
z0 = (-1 + np.sqrt(1 + 4*0.15*0.1215)) / (2*0.15)
ya, Pa = 15*np.exp(z0), f(15*np.exp(z0))
print('analytic peak', ya, Pa)
mx = {}
for c, (lab, x) in list(TABLE.items()) + list(VAR.items()):
    y, _, _ = load(os.path.join(D, f'Retau{lab}.dat'))
    p = peaks(y, f(y))
    for kk, val in (('Pq', p['Pq']-Pa), ('yq', p['yq']-ya), ('Pg', p['Pg']-Pa), ('yg', p['yg']-ya)):
        if abs(val) > abs(mx.get(kk, (0, 0))[1]):
            mx[kk] = (c, val)
print({k: (c, f'{v:+.8f}') for k, (c, v) in mx.items()})

print('\nEXTRA')
# file line numbers (1-based, counting comment lines) of grid peaks
for c, (lab, x) in list(TABLE.items()) + list(VAR.items()):
    lines = open(os.path.join(D, f'Retau{lab}.dat'), encoding='latin-1').read().splitlines()
    nd = [i for i, ln in enumerate(lines) if ln.strip() and not ln.lstrip()[0] in '%#*']
    y, v, _ = load(os.path.join(D, f'Retau{lab}.dat'))
    print(c, 'grid-peak file line', nd[peaks(y, v)['k']] + 1)
# C-FY with flowprop Re_tau 1133.0
y, v, _ = load(os.path.join(D, 'Retau1140_FY.dat'))
r = score(pk, dict(xs, C=fre['C-FY']), override={'C': peaks(y, v)['Pq']})
print('C-FY with x=1133.0: S', round(r[3], 6), 'F,G', np.round(np.abs(r[2]) - np.abs(r[1]), 6))
# controls with frozen coefficients as generators
for gen, P6 in (('L', fp['L']['coef'][0] + fp['L']['coef'][1]*np.log(x6)), ('Q', fp['Q']['coef'][0] - fp['Q']['coef'][1]*x6**-0.25)):
    f2 = fit_predict(x6[:4], P6[:4], x6[4:])
    print('frozen-gen', gen, {n: (round(f2[n]['rms'], 6), float(np.max(np.abs(P6[4:]-f2[n]['pred'])))) for n in 'LQ'})
# grid-max branch: uniform radius and F-only maximum S
Pg6 = np.array([pk[c]['Pg'] for c in 'BCDEFG']); e0 = A @ Pg6
r, s, d = min_r([1]*6); print('grid-max all six r_min', round(r, 8), s, d)
rF, sF, dF = min_r([0, 0, 0, 0, 1, 0]); print('grid-max F only r_min (inf = no tie in any branch)', rF)
best = -1
for dF in np.linspace(-1, 1, 200001):
    e = e0 + A[:, 4]*dF
    best = max(best, 0.5*(abs(e[2]) + abs(e[3]) - abs(e[0]) - abs(e[1])))
print('grid-max F only: max S over dF in [-1,1]', round(best, 8))
# max prediction change when x of F,G (and also E) replaced by file-header values
for tag, xx in (('F,G header', xFG), ('E,F,G header', dict(xFG, E=xh['E']))):
    r = score(pk, xx)
    print(tag, 'max |dpred|', max(np.max(np.abs(r[0][n]['pred'] - fp[n]['pred'])) for n in 'LQ'))
# C-FY decimated to every other radial point (two phases)
y, v, _ = load(os.path.join(D, 'Retau1140_FY.dat'))
for ph in (0, 1):
    print('C-FY decimated phase', ph, 'P_q %.6f' % peaks(y[ph::2], v[ph::2])['Pq'])
