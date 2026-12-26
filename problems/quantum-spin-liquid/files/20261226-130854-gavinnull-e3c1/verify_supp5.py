"""Independent read of Supp. Fig. 5 (page 12 of arXiv:2309.13630v3): truncation-error
extrapolation per sector and secant roots of F = E_red(0) - E_blue(0).
Usage: python verify_supp5.py qq.pdf"""
import re, sys
import numpy as np
import fitz

RED, BLUE, BLK, WHITE = (1.0, 0.0, 0.0), (0.0, 0.0, 1.0), (0.0, 0.0, 0.0), (1.0, 1.0, 1.0)


def lines_text(page):
    out = []
    for b in page.get_text('dict')['blocks']:
        for l in b.get('lines', []):
            for s in l['spans']:
                out.append((s['text'], fitz.Rect(s['bbox'])))
    return out


def panels(page):
    dr = page.get_drawings(); spans = lines_text(page)
    # axes frames: black stroked lines; axes background = white rect with 4 frame lines on its edges
    axes = [d['rect'] for d in dr if d['type'] == 'f' and d.get('fill') == WHITE
            and 150 < d['rect'].width < 200 and 100 < d['rect'].height < 150]
    res = []
    for ax in sorted(axes, key=lambda r: (round(r.y0), r.x0)):
        xt = sorted({d['rect'].x0 for d in dr if d.get('color') == BLK and d['type'] == 'fs'
                     and d['rect'].width == 0 and abs(d['rect'].y0 - ax.y1) < 1e-3
                     and ax.x0 - 1e-3 <= d['rect'].x0 <= ax.x1 + 1e-3})
        yt = sorted({d['rect'].y0 for d in dr if d.get('color') == BLK and d['type'] == 'fs'
                     and d['rect'].height == 0 and abs(d['rect'].x1 - ax.x0) < 1e-3
                     and ax.y0 - 1e-3 <= d['rect'].y0 <= ax.y1 + 1e-3})

        def label(xc, yc, horiz):
            if horiz:
                sel = [(r.x0, s) for s, r in spans
                       if abs((r.x0 + r.x1) / 2 - xc) < 12 and ax.y1 < r.y0 < ax.y1 + 6]
            else:
                sel = [(r.x0, s) for s, r in spans
                       if abs((r.y0 + r.y1) / 2 - yc) < 7 and ax.x0 - 45 < r.x0 and r.x1 <= ax.x0 + 1]
            return float(''.join(s for _, s in sorted(sel)).replace('−', '-').replace(' ', ''))
        xv = [label(x, None, True) for x in xt]; yv = [label(None, y, False) for y in yt]
        scale = 1e-5 if any('×' in s and ax.x1 - 40 < r.x0 < ax.x1 + 5 and ax.y1 < r.y0 < ax.y1 + 25
                            for s, r in spans) else 1.0
        fx = np.polyfit(xt, np.array(xv) * scale, 1); fy = np.polyfit(yt, yv, 1)
        rx = np.max(abs(np.polyval(fx, xt) - np.array(xv) * scale)); ry = np.max(abs(np.polyval(fy, yt) - yv))
        leg = [(s, r) for s, r in spans if ax.contains(r) and '=' in s]
        g = sorted({float(re.search(r'=([0-9.]+)', s).group(1)) for s, _ in leg})
        Ss = [int(re.search(r'S=(\d)', s).group(1)) for s, _ in sorted(leg, key=lambda a: a[1].y0)]
        legy = [r.y0 for _, r in leg]
        sec = {}
        for col in (RED, BLUE):
            pts = []
            for d in dr:
                r = d['rect']
                if d.get('fill') != col or d['type'] != 'fs' or not ax.contains(r) or r.width < 2:
                    continue
                cy = (r.y0 + r.y1) / 2
                if any(abs(cy - (ly + 6)) < 8 for ly in legy) and r.x1 < ax.x0 + 30:
                    continue  # legend marker
                pts.append((np.polyval(fx, (r.x0 + r.x1) / 2), np.polyval(fy, cy)))
            pts.sort()
            line = [d for d in dr if d['type'] == 's' and d.get('color') == col and len(d['items']) > 5
                    and ax.intersects(d['rect'])][0]
            P = np.array([[p.x, p.y] for it in line['items'] for p in it[1:3]])
            lf = np.polyfit(np.polyval(fx, P[:, 0]), np.polyval(fy, P[:, 1]), 1)
            sec['red' if col == RED else 'blue'] = (np.array(pts), lf[1])
        res.append(dict(g=g[0], S=Ss, sec=sec, rx=rx, ry=ry, scale=scale))
    return res


def main():
    pg = fitz.open(sys.argv[1])[11]
    P = panels(pg)
    assert len(P) == 8
    names = 'abcdefgh'
    windows = {'all4': slice(0, 4), 'low3': slice(0, 3), 'high3': slice(1, 4), 'low2': slice(0, 2)}
    F = {w: [] for w in windows}
    for n, p in zip(names, P):
        s = f'({n}) g={p["g"]} S(legend)={p["S"]} xscale={p["scale"]} tickres={p["rx"]:.1e},{p["ry"]:.1e}'
        for c in ('red', 'blue'):
            pts, dash0 = p['sec'][c]
            assert len(pts) == 4
            e0 = np.polyfit(pts[:, 0], pts[:, 1], 1)[1]
            s += f' | {c}: E0={e0:.6f} dash0-E0={dash0 - e0:.1e}'
        print(s)
        for w, sl in windows.items():
            e = {c: np.polyfit(p['sec'][c][0][sl, 0], p['sec'][c][0][sl, 1], 1)[1] for c in ('red', 'blue')}
            F[w].append(e['red'] - e['blue'])
    print('\nsecant roots: pair, g_l, g_h, F_l, F_h (all4), root per window, bracket(all4)')
    labels = ['L=12 Q', 'L=12 T', 'L=14 Q', 'L=14 T']
    for k in range(4):
        i, j = 2 * k, 2 * k + 1
        gl, gh = P[i]['g'], P[j]['g']
        roots = {w: gl - (gh - gl) * F[w][i] / (F[w][j] - F[w][i]) for w in windows}
        print(f'  {labels[k]}: {gl} {gh} F={F["all4"][i]:+.6f} {F["all4"][j]:+.6f} '
              + ' '.join(f'{w}={r:.6f}' for w, r in roots.items())
              + f'  brackets={F["all4"][i] * F["all4"][j] < 0}')
        if k == 2:
            print(f'     L=14 Q high3: F_h - F_l = {F["high3"][j] - F["high3"][i]:.5f}')


if __name__ == '__main__':
    main()
