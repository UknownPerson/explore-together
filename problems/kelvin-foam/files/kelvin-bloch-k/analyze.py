"""Summarise scan_m*.jsonl written by kscan.py.  python analyze.py scan_m8.jsonl [scan_m12.jsonl ...]"""
import sys, json
import numpy as np


def load(fn):
    rows = [json.loads(l) for l in open(fn)]
    return rows[0]['info'], {tuple(round(x, 12) for x in r['k']): r for r in rows[1:]}


def key(k):
    return tuple(round(float(x), 12) for x in k)


args = [a for a in sys.argv[1:] if not a.startswith('--meff=')]
meff = {}
for a in sys.argv[1:]:
    if a.startswith('--meff='):          # output of: python kscan.py meff ...
        for l in open(a[7:]):
            if l.startswith('{'):
                d = json.loads(l)
                meff[d['m']] = float(np.mean(d['m_eff_xyz']))
runs = [load(fn) for fn in args]
dirs = {'[100]': (1, 0, 0), '[110]': (1, 1, 0), '[111]': (1, 1, 1), '[210]': (2, 1, 0), '[211]': (2, 1, 1),
        '[321]': (3, 2, 1), '[310]': (3, 1, 0), '[221]': (2, 2, 1), '[411]': (4, 1, 1), '[331]': (3, 3, 1)}
for info, R in runs:
    m = info['m']
    print(f"=== m={m} chain={info['chain']} dofs={info['dofs']} S={info['S']:.10f} kkt={info['kkt']:.1e} voldev={info['voldev']:.1e}")
    allk = list(R)
    print(f"k-points: {len(allk)};  #(eigenvalues below (1-1e-5)*lam1) summed over all k: {sum(r['below'] for r in R.values())};"
          f"  max |Ju|/|u| = {max(r['Ju'] for r in R.values()):.1e};  min |pivot| = {min(r['pivmin'] for r in R.values()):.1e}")
    nz = [k for k in allk if any(abs(x) > 0 for x in k)]
    print(f"rank J = 8 at every k != 0: {all(R[k]['rankJ'] == 8 for k in nz)};  rank J at Gamma = {R[(0.0, 0.0, 0.0)]['rankJ'] if (0.0, 0.0, 0.0) in R else '-'}")
    lg = R[(0.0, 0.0, 0.0)]['lam'] if (0.0, 0.0, 0.0) in R else None
    if lg:
        print(f"Gamma: lowest {np.round(lg, 7)}  (three translation pseudo-zero modes, positive by the parametrisation)")
    # wedge grid (multiples of 1/8 or 1/4); the shell point (1/8,0,0) alone does not make an eighth grid
    w8 = [k for k in nz if all(abs(8 * x - round(8 * x)) < 1e-9 for x in k) and k[0] >= k[1] >= k[2] >= 0]
    N = 8 if sum(any(abs(4 * x - round(4 * x)) > 1e-9 for x in k) for k in w8) > 1 else 4
    grid = [k for k in w8 if all(abs(N * x - round(N * x)) < 1e-9 for x in k)]
    lam1 = {k: R[k]['lam'][0] for k in grid}
    kmin = min(lam1, key=lam1.get)
    print(f"wedge grid points (k != 0): {len(grid)};  min lam1 = {lam1[kmin]:.6f} at theta/pi = {kmin}")
    far = [k for k in grid if np.linalg.norm(k) >= 0.5 - 1e-9]
    kf = min(far, key=lambda k: lam1[k])
    print(f"  over |theta| >= pi/2: min lam1 = {lam1[kf]:.6f} at {kf};  lam3 (lowest above the two acoustic-like branches) min over grid = "
          f"{min(R[k]['lam'][2] for k in grid):.6f}")
    # high-symmetry path
    segs = [('G-X', lambda t: (t, 0, 0)), ('X-M', lambda t: (1, t, 0)), ('M-G', lambda t: (1 - t, 1 - t, 0)),
            ('G-R', lambda t: (t, t, t)), ('R-X', lambda t: (1, 1 - t, 1 - t)), ('M-R', lambda t: (1, 1, t))]
    print(f"high-symmetry path, lam1 (lam2) at t = 0, 1/{N}, ..., 1:")
    for name, f in segs:
        vals = []
        for i in range(N + 1):
            k = key(f(i / N))
            if k == (0.0, 0.0, 0.0):
                vals.append('Gamma*')
            else:
                r = R.get(k)
                vals.append('-' if r is None else f"{r['lam'][0]:.4f}({r['lam'][1]:.4f})")
        print(f"  {name}: " + ' '.join(vals))
    # small |theta|: acoustic-like coefficients
    if lg:
        print("small |theta|: c_i = (lam_i - lam_Gamma)/|theta|^2, |theta| in units of 1 (theta = pi*k):")
        for name, d in dirs.items():
            d = np.array(d, float) / np.linalg.norm(d)
            out = []
            for r in (1 / 8, 1 / 16, 1 / 32, 1 / 64):
                k = key(np.round(d * r, 12))
                if k in R:
                    th2 = (np.pi * r) ** 2
                    out.append(f"r={r:.4f}: {(R[k]['lam'][0] - lg[0]) / th2:.4f},{(R[k]['lam'][1] - lg[0]) / th2:.4f}")
            if out:
                print(f"  {name}: " + ';  '.join(out))
        if m in meff:
            th2 = (np.pi / 16) ** 2
            cx = (R[key(np.round(np.array([1, 0, 0]) / 16, 12))]['lam'][0] - lg[0]) / th2
            d110 = np.array([1, 1, 0]) / np.sqrt(2) / 16
            cm = (R[key(np.round(d110, 12))]['lam'][1] - lg[0]) / th2
            d111 = np.array([1, 1, 1]) / np.sqrt(3) / 16
            cr = (R[key(np.round(d111, 12))]['lam'][0] - lg[0]) / th2
            C44, Cp = cx * meff[m] / 2, cm * meff[m] / 2
            print(f"  elastic constants (|theta| = pi/16, m_eff = {meff[m]:.6f}): C44 = {C44:.5f}, C' = {Cp:.5f}, "
                  f"A_Z = C44/C' = {C44 / Cp:.5f}, mu_KR = 2/5 (2C' + 3C44) = {0.4 * (2 * Cp + 3 * C44):.5f}; "
                  f"cubic check c[111] = {cr:.5f} vs (2c' + c44)/3 = {(2 * cm + cx) / 3:.5f}")
            for r in (1 / 8, 1 / 16, 1 / 32, 1 / 64):     # the same estimate at every shell radius
                th2 = (np.pi * r) ** 2
                c44 = (R[key(np.round(np.array([1, 0, 0]) * r, 12))]['lam'][0] - lg[0]) / th2 * meff[m] / 2
                cp = (R[key(np.round(np.array([1, 1, 0]) / np.sqrt(2) * r, 12))]['lam'][1] - lg[0]) / th2 * meff[m] / 2
                print(f"    |theta| = pi/{round(1 / r)}: C44 = {c44:.6f}, C' = {cp:.6f}")
    # symmetry images
    sym = [((0.375, 0.25, 0.125), 'a'), ((0.75, 0.5, 0.25), 'b')]
    for base, _ in sym:
        imgs = [k for k in allk if sorted(abs(x) for x in k) == sorted(base)]
        if len(imgs) > 1:
            L = np.array([R[k]['lam'] for k in imgs])
            print(f"symmetry images of {base}: {len(imgs)} points, max rel. spread of the 4 lowest = {np.max(np.ptp(L, 0) / L.mean(0)):.3e}")
# convergence across meshes at common points
if len(runs) > 1:
    common = set.intersection(*[set(R) for _, R in runs])
    pts = [(0.5, 0.0, 0.0), (1.0, 0.0, 0.0), (1.0, 1.0, 0.0), (1.0, 1.0, 1.0), (0.5, 0.5, 0.5), (0.75, 0.5, 0.25), (0.25, 0.0, 0.0)]
    print("convergence of lam1 in m at selected theta/pi:")
    for k in pts:
        if k in common:
            print(f"  {k}: " + '  '.join(f"m={info['m']}: {R[k]['lam'][0]:.5f}" for info, R in runs))
    g = sorted(common, key=lambda k: min(R[k]['lam'][0] for _, R in runs))
    g = [k for k in g if np.linalg.norm(k) > 0 and all(abs(4 * x - round(4 * x)) < 1e-9 for x in k)]
    print(f"min lam1 over common quarter-grid points: " + '  '.join(f"m={info['m']}: {min(R[k]['lam'][0] for k in g):.5f}" for info, R in runs))
