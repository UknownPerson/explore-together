"""Independent re-check of j1j2-cylinder-holdout: Fig. 2(a,b) of arXiv:2309.13630v3.
Reads vector markers with PyMuPDF, then redoes holdout fits, B, min tolerance and
bounded-curvature feasibility with scipy LP.  Usage: python verify_fit.py qq.pdf"""
import sys
import numpy as np
import fitz
from scipy.optimize import linprog

LS = np.array([6, 8, 10, 12, 14])


def panel(page, clip, xt, yt, p):
    """clip in pt; xt, yt: tick values; returns Q,T centres and bar half-heights."""
    x0, y0, x1, y1 = clip
    inside = lambda r: r.x0 >= x0 and r.x1 <= x1 and r.y0 >= y0 and r.y1 <= y1
    dr = [d for d in page.get_drawings() if inside(d['rect'])]
    blk = (0.0, 0.0, 0.0)
    # tick marks: black filled+stroked single short line
    tx = sorted({round(d['rect'].x0, 4) for d in dr if d.get('color') == blk and d['type'] == 'fs'
                 and len(d['items']) == 1 and d['rect'].width == 0 and d['rect'].height < 3})
    ty = sorted({round(d['rect'].y0, 4) for d in dr if d.get('color') == blk and d['type'] == 'fs'
                 and len(d['items']) == 1 and d['rect'].height == 0 and d['rect'].width < 3}, reverse=True)
    assert len(tx) == len(xt) and len(ty) == len(yt), (tx, ty)
    ax = np.polyfit(tx, xt, 1); ay = np.polyfit(ty, yt, 1)
    resx = np.max(np.abs(np.polyval(ax, tx) - xt)); resy = np.max(np.abs(np.polyval(ay, ty) - yt))
    red = (1.0, 0.0, 0.0)
    mk = [d for d in dr if d.get('fill') == red and d['type'] == 'fs' and d['rect'].width > 1
          and d['rect'].height > 1]
    bars = [d for d in dr if d['type'] == 's' and d.get('color') == red and len(d['items']) == 1
            and d['rect'].width == 0]
    out = {}
    for kind, n in (('Q', 8), ('T', 1)):          # circle = J2^c1 (Q), square = J2^c2 (T)
        pts = []
        for d in mk:
            if len(d['items']) != n:
                continue
            cx = (d['rect'].x0 + d['rect'].x1) / 2; cy = (d['rect'].y0 + d['rect'].y1) / 2
            xv = np.polyval(ax, cx)
            if xv < 0.02 ** p:                     # legend markers sit near x=0
                continue
            b = [e for e in bars if abs(e['rect'].x0 - cx) < 1e-3
                 and e['rect'].y0 - 3 < cy < e['rect'].y1 + 3]
            assert len(b) == 1
            b0, b1 = b[0]['rect'].y0, b[0]['rect'].y1
            pts.append((xv, np.polyval(ay, cy), abs(ay[0]) * (b1 - b0) / 2,
                        abs(np.polyval(ay, (b0 + b1) / 2) - np.polyval(ay, cy))))
        pts.sort(reverse=True)
        out[kind] = np.array(pts)
    return out, resx, resy


def fit_cols(x, yq, yt, w=None):
    """LS fit a_Q + b_Q x, a_T + b_T x; w=None free intercepts, else a_T=a_Q+w."""
    n = len(x); o = np.ones(n); z = np.zeros(n)
    if w is None:
        A = np.block([[o[:, None], x[:, None], z[:, None], z[:, None]],
                      [z[:, None], z[:, None], o[:, None], x[:, None]]])
        c = np.linalg.lstsq(A, np.r_[yq, yt], rcond=None)[0]
        return c[0], c[1], c[2], c[3]
    A = np.block([[o[:, None], x[:, None], z[:, None]], [o[:, None], z[:, None], x[:, None]]])
    c = np.linalg.lstsq(A, np.r_[yq, yt - w], rcond=None)[0]
    return c[0], c[1], c[0] + w, c[2]


def rmse(par, x, yq, yt):
    aq, bq, at, bt = par
    r = np.r_[aq + bq * x - yq, at + bt * x - yt]
    return np.sqrt(np.mean(r ** 2))


def holdout(Q, T, tr, te, p):
    x = 1.0 / LS ** p
    i = np.isin(LS, tr); j = np.isin(LS, te)
    free = fit_cols(x[i], Q[i], T[i])
    what = free[2] - free[0]
    single = fit_cols(x[i], Q[i], T[i], 0.0)
    ordered = free if what >= 0 else single
    e1 = rmse(single, x[j], Q[j], T[j]); e2 = rmse(ordered, x[j], Q[j], T[j])
    # B from the exact quadratic MSE(w) - MSE(0) = k w (w - B): sample 3 values of w
    m = lambda w: rmse(fit_cols(x[i], Q[i], T[i], w), x[j], Q[j], T[j]) ** 2
    ws = np.array([0.0, 0.01, 0.02]); ms = np.array([m(v) for v in ws]) - m(0)
    k = (ms[2] - 2 * ms[1]) / (2 * 0.01 ** 2)
    B = -(ms[1] / 0.01 - k * 0.01) / k
    dpred = {L: (single[2] + single[3] * xx) - (single[0] + single[1] * xx) for L, xx in zip(LS[j], x[j])}
    dobs = {L: T[LS == L][0] - Q[LS == L][0] for L in LS[j]}
    return what, e1, e2, B, dpred, dobs, free, ordered


def min_e(Q, T, p, single, keep=None):
    """LP: min e s.t. |y - a - b x| <= e in both columns (single: common a)."""
    keep = np.ones(5, bool) if keep is None else keep
    x = 1.0 / LS[keep] ** p
    # vars: aQ, bQ, aT, bT, e
    rows, rhs = [], []
    for col, y in ((0, Q[keep]), (2, T[keep])):
        for xi, yi in zip(x, y):
            v = np.zeros(5); v[col] = 1; v[col + 1] = xi
            rows.append(np.r_[v[:4], -1]); rhs.append(yi)
            rows.append(np.r_[-v[:4], -1]); rhs.append(-yi)
    Aeq = [[-1, 0, 1, 0, 0]] if single else None
    r = linprog(np.r_[0, 0, 0, 0, 1], A_ub=rows, b_ub=rhs, A_eq=Aeq, b_eq=[0] if single else None,
                bounds=[(None, None)] * 5, method='highs')
    return r.fun


def w_range(Q, T, p, e, keep=None):
    keep = np.ones(5, bool) if keep is None else keep
    x = 1.0 / LS[keep] ** p
    rows, rhs = [], []
    for col, y in ((0, Q[keep]), (2, T[keep])):
        for xi, yi in zip(x, y):
            v = np.zeros(4); v[col] = 1; v[col + 1] = xi
            rows += [v, -v]; rhs += [yi + e, -yi + e]
    out = []
    for s in (1, -1):
        r = linprog(s * np.array([-1, 0, 1, 0]), A_ub=rows, b_ub=rhs, bounds=[(None, None)] * 4,
                    method='highs')
        out.append(s * r.fun if r.status == 0 else None)
    return out  # [min w, max w]


def curv_feasible(Q, T, f, w, e):
    """t=6/L; each column a+bt+ct^2, b<=0, |c|<=-f b; aT=aQ+w; |model-y|<=e."""
    t = 6.0 / LS
    # vars aQ,bQ,cQ,bT,cT
    rows, rhs = [], []
    for y, cols in ((Q, (1, 2)), (T, (3, 4))):
        for ti, yi in zip(t, y):
            v = np.zeros(5); v[0] = 1; v[cols[0]] = ti; v[cols[1]] = ti * ti
            off = w if cols[0] == 3 else 0.0
            rows += [v, -v]; rhs += [yi - off + e, -yi + off + e]
        for sg in (1, -1):                        # sg*c + f*b <= 0
            v = np.zeros(5); v[cols[1]] = sg; v[cols[0]] = f; rows.append(v); rhs.append(0.0)
        v = np.zeros(5); v[cols[0]] = 1; rows.append(v); rhs.append(0.0)
    r = linprog(np.zeros(5), A_ub=rows, b_ub=rhs, bounds=[(None, None)] * 5, method='highs',
                options={'primal_feasibility_tolerance': 1e-10})
    return r.status == 0


def f_threshold(Q, T, w=0.010, e=0.003):
    lo, hi = 0.0, 0.5
    if not curv_feasible(Q, T, hi, w, e):
        return None
    for _ in range(40):
        mid = (lo + hi) / 2
        lo, hi = (lo, mid) if curv_feasible(Q, T, mid, w, e) else (mid, hi)
    return hi


def main():
    pg = fitz.open(sys.argv[1])[2]
    A, rx, ry = panel(pg, (95, 55, 295, 200), [0, .05, .10, .15], [.35, .40, .45, .50, .55], 1)
    Bp, rx2, ry2 = panel(pg, (85, 230, 176, 300), [0, .01, .02, .03], [.35, .40, .45, .50, .55], 2)
    print('tick-fit residuals 2a', rx, ry, ' 2b', rx2, ry2)
    for name, P, p in (('2a', A, 1), ('2b', Bp, 2)):
        print(f'Fig {name}: L, x, Q, Qbar, T, Tbar, |bar mid - marker| max')
        for k in range(5):
            q, t = P['Q'][k], P['T'][k]
            print(f'  {LS[k]:2d} {q[0]:.9f} {q[1]:.8f} {q[2]:.8f} {t[1]:.8f} {t[2]:.8f} '
                  f'{max(q[3], t[3]):.1e}  x-1/L^p={max(abs(q[0]-1/LS[k]**p), abs(t[0]-1/LS[k]**p)):.1e}')
    Q, T = A['Q'][:, 1], A['T'][:, 1]
    Qb, Tb = Bp['Q'][:, 1], Bp['T'][:, 1]
    print('2b - 2a: Q', np.round(Qb - Q, 9), ' T', np.round(Tb - T, 9))
    print('bar half 2b - 2a: Q', np.round(Bp['Q'][:, 2] - A['Q'][:, 2], 9))
    fa = fit_cols(1.0 / LS, Q, T)
    print('full p=1 fit 2a: aQ=%.5f aT=%.5f' % (fa[0], fa[2]))

    print('\n[holdout] units 1e-3: train | test | p=1 what single ordered B | p=2 what single ordered B')
    splits = [((6, 8, 10, 12), (14,)), ((8, 10, 12), (14,)), ((6, 8, 10), (12, 14)),
              ((8, 10), (12, 14)), ((6, 8, 10), (12,)), ((8, 10), (12,)), ((6, 8), (10, 12))]
    for tr, te in splits:
        s = f'  {str(tr):16s} {str(te):9s}'
        for p in (1, 2):
            wh, e1, e2, B, dp, do, _, _ = holdout(Q, T, tr, te, p)
            s += f' | {1e3*wh:8.3f} {1e3*e1:7.3f} {1e3*e2:7.3f} {1e3*B:8.3f}'
        print(s)
    # extra numbers quoted in the record (row 3 d-prediction errors, row1 reversed-order RMSE)
    wh, e1, e2, B, dp, do, free, _ = holdout(Q, T, (6, 8, 10), (12, 14), 1)
    print('  row3 p=1 single d_pred - d_obs:', {L: round(dp[L] - do[L], 6) for L in dp})
    ordd = {L: (free[2] + free[3] / L) - (free[0] + free[1] / L) - do[L] for L in dp}
    print('  row3 p=1 ordered d_pred - d_obs:', {L: round(v, 6) for L, v in ordd.items()})
    x = 1.0 / LS; i = LS <= 12
    print('  row1 p=1 free (reversed) RMSE: %.6f' % rmse(fit_cols(x[i], Q[i], T[i]), x[~i], Q[~i], T[~i]))
    # B by explicit sweep (sign check): MSE(w)-MSE(0) for w>0 small
    for tr, te in splits[:4]:
        x = 1.0 / LS; i = np.isin(LS, tr); j = np.isin(LS, te)
        m = [rmse(fit_cols(x[i], Q[i], T[i], w), x[j], Q[j], T[j]) ** 2 for w in np.linspace(0, .02, 201)]
        print(f'  {str(tr):16s} MSE increasing for all w in (0,0.02]: {all(np.diff(m) > 0)}')

    print('\n[min tolerance e] 2a')
    for p in (1, 2):
        print(f'  p={p}: free {min_e(Q, T, p, False):.8f}  single {min_e(Q, T, p, True):.8f}')
    print('  e=0.003 p=1 w range:', w_range(Q, T, 1, 0.003),
          ' without L=6:', w_range(Q, T, 1, 0.003, LS > 6))
    print('  e=0.003 p=2 feasible?', w_range(Q, T, 2, 0.003)[0] is not None)

    print('\n[bounded curvature] first f allowing w=0.010, e=0.003')
    print('  2a: %.7f   2b: %.7f' % (f_threshold(Q, T), f_threshold(Qb, Tb)))
    print('  2a e=0.002: %.6f   e=0.005 f=0 feasible: %s' % (f_threshold(Q, T, e=0.002),
                                                            curv_feasible(Q, T, 0.0, 0.010, 0.005)))
    # negative control: w=0.010 must fail at f slightly below threshold, w=0.03 never feasible
    ft = f_threshold(Q, T)
    print('  control f=thr-1e-4 feasible:', curv_feasible(Q, T, ft - 1e-4, 0.010, 0.003),
          ' w=0.010,f=0 feasible:', curv_feasible(Q, T, 0.0, 0.010, 0.003))

    print('\n[explicit counterexample] Q=0.53808-0.17713t, T0=0.53808-0.05092t, '
          'T1=0.54808-0.07825t+0.01640t^2')
    t = 6.0 / LS
    q = 0.53808 - 0.17713 * t; T0 = 0.53808 - 0.05092 * t; T1 = 0.54808 - 0.07825 * t + 0.0164 * t * t
    for nm, (qq, tt) in (('2a', (Q, T)), ('2b', (Qb, Tb))):
        print(f'  {nm}: max dev hyp0 {max(np.max(abs(q-qq)), np.max(abs(T0-tt))):.6f}'
              f'  hyp1 {max(np.max(abs(q-qq)), np.max(abs(T1-tt))):.6f}')
    np.savetxt(sys.argv[2] if len(sys.argv) > 2 else 'readings.txt',
               np.c_[LS, Q, A['Q'][:, 2], T, A['T'][:, 2], Qb, Tb], fmt='%.10f',
               header='L Q2a Qbar2a T2a Tbar2a Q2b T2b')


if __name__ == '__main__':
    main()
