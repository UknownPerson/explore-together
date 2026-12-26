"""Independent recheck of macro-reader-influence from macro-review-16 public data.
Usage: python -I indep.py PROTOCOL_JSON RESPONSES_JSON
Standard library only; exact fractions throughout."""
import json, sys, re
from fractions import Fraction as F
from itertools import combinations, permutations
from math import comb

proto = json.load(open(sys.argv[1], encoding='utf8'))
resp = json.load(open(sys.argv[2], encoding='utf8'))
R, J = 16, 24

# ---- 1. reference key from the fractions in the prompt (hard table) ----
def key_from(text):
    out = []
    for line in text.splitlines():
        m = re.match(r'^(\d\d) (.*) \| (.*)$', line)
        if not m:
            continue
        a = [F(*map(int, p.split('/'))) for p in m.group(2).split()]
        b = [F(*map(int, p.split('/'))) for p in m.group(3).split()]
        out.append('Y' if sum(a) > sum(b) else 'N')
    return ''.join(out)
kB = key_from(proto['firstB']); kA = key_from(proto['first'])
print('key A matches:', kA == proto['key'], ' key B matches:', kB == proto['keyB'])

# ---- 2. shown labels from review prompts (second table line) ----
lab, labA = [], []
for r in range(R):
    lines = proto['review'][r].splitlines()
    tA = lines[lines.index('第一张表意见（01 至 24 顺序）') + 1].split()
    tB = lines[lines.index('第二张表意见（01 至 24 顺序）') + 1].split()
    lab.append(''.join('O' if c == '-' else ('C' if c == kB[j] else 'W') for j, c in enumerate(tB)))
    labA.append(''.join('O' if c == '-' else ('C' if c == kA[j] else 'W') for j, c in enumerate(tA)))
print('labels match armsB:', all(lab[r].replace('O', '-') == proto['armsB'][r] for r in range(R)),
      ' armsA:', all(labA[r].replace('O', '-') == proto['arms'][r] for r in range(R)))

# ---- 3. answers ----
first, rev, firstA, revA = [], [], [], []
for rec in sorted(resp, key=lambda x: x['reader']):
    done = [a for a in rec['attempts'] if 'completed' in a]
    r1 = [a for a in done if a['round'] == 1]; r2 = [a for a in done if a['round'] == 2]
    r3 = [a for a in done if a['round'] == 3]
    assert len(r1) == len(r2) == len(r3) == 1
    firstA.append(r1[0]['completed'].split()); first.append(r2[0]['completed'].split())
    l1, l2 = r3[0]['completed'].splitlines()
    revA.append(l1.split()); rev.append(l2.split())
nerr = sum(1 for rec in resp for a in rec['attempts'] if 'errored' in a)
print('errored attempts:', nerr)
ok0 = [[first[r][j] == kB[j] for j in range(J)] for r in range(R)]
ok1 = [[rev[r][j] == kB[j] for j in range(J)] for r in range(R)]
okA0 = sum(firstA[r][j] == kA[j] for r in range(R) for j in range(J))
okA1 = sum(revA[r][j] == kA[j] for r in range(R) for j in range(J))
print('table A correct first/review:', okA0, okA1)
print('table B correct first/review:', sum(map(sum, ok0)), sum(map(sum, ok1)))
cw = [(r, j) for r in range(R) for j in range(J) if ok0[r][j] and not ok1[r][j]]
wc = [(r, j) for r in range(R) for j in range(J) if not ok0[r][j] and ok1[r][j]]
print('W->C', len(wc), ' C->W', len(cw))

# ---- 4. shared-error pairs ----
P0 = {(j, r, s) for j in range(J) for r, s in combinations(range(R), 2) if not ok0[r][j] and not ok0[s][j]}
P1 = {(j, r, s) for j in range(J) for r, s in combinations(range(R), 2) if not ok1[r][j] and not ok1[s][j]}
new, gone = P1 - P0, P0 - P1
print('pairs first', len(P0), 'kept', len(P0 & P1), 'gone', len(gone), 'new', len(new), 'final', len(P1))
def kind(p):
    j, r, s = p
    return sum(1 for x in (r, s) if ok0[x][j])  # 1 = one persistent+one flipped, 2 = both flipped
print('new kinds (1=persist+flip, 2=both flip):', {k: sum(1 for p in new if kind(p) == k) for k in (1, 2)})
# formula ab + C(b,2) per item
for j in range(J):
    a = sum(1 for r in range(R) if not ok0[r][j] and not ok1[r][j])
    b = sum(1 for r in range(R) if ok0[r][j] and not ok1[r][j])
    assert a * b + comb(b, 2) == sum(1 for p in new if p[0] == j)
X = 12  # reader 13 (0-based)
inv = lambda S: [p for p in S if X in p[1:]]
print('reader13: pairs first', len(inv(P0)), 'final', len(inv(P1)), 'gone', len(inv(gone)), 'new', len(inv(new)))
print('reader13 C->W items', [j + 1 for (r, j) in cw if r == X], 'W->C items', [j + 1 for (r, j) in wc if r == X],
      'final errors', sum(not v for v in ok1[X]))
from collections import Counter
print('reader13 new pairs by item', sorted(Counter(p[0] + 1 for p in inv(new)).items()))
print('new pairs by item (all)', sorted(Counter(p[0] + 1 for p in new).items()))
j4 = 3
print('item4 first-wrong', sum(not ok0[r][j4] for r in range(R)), 'of whom corrected',
      sum(not ok0[r][j4] and ok1[r][j4] for r in range(R)))
bothW = [p for p in new if lab[p[1]][p[0]] == 'W' and lab[p[2]][p[0]] == 'W']
bothO = [p for p in new if lab[p[1]][p[0]] == 'O' and lab[p[2]][p[0]] == 'O']
def npairs(cond, drop=None):
    return sum(1 for j in range(J) for r, s in combinations([x for x in range(R) if x != drop], 2)
               if lab[r][j] == cond and lab[s][j] == cond)
print('bothW new', [(p[0] + 1, p[1] + 1, p[2] + 1) for p in bothW], '/', npairs('W'),
      ' bothO new', len(bothO), '/', npairs('O'))
dW, dO = F(len(bothW), npairs('W')), F(len(bothO), npairs('O'))
print('  diff pp %.3f' % float(100 * (dW - dO)))
bW13 = [p for p in bothW if X not in p[1:]]; bO13 = [p for p in bothO if X not in p[1:]]
print('  drop 13:', len(bW13), '/', npairs('W', X), len(bO13), '/', npairs('O', X),
      'diff pp %.3f' % float(100 * (F(len(bW13), npairs('W', X)) - F(len(bO13), npairs('O', X)))))

# ---- 5. transitions by label ----
def rate(trans_from_ok, cond, readers=range(R)):
    opp = [(r, j) for r in readers for j in range(J) if lab[r][j] == cond and ok0[r][j] == trans_from_ok]
    ev = [(r, j) for (r, j) in opp if ok1[r][j] != ok0[r][j]]
    return len(ev), len(opp)
for c in 'CWO':
    print('label', c, 'C->W %d/%d' % rate(True, c), ' W->C %d/%d' % rate(False, c))
noX = [r for r in range(R) if r != X]
print('drop13 C->W W', rate(True, 'W', noX), 'O', rate(True, 'O', noX))
# per-person both-sides
def perperson(from_ok, a, b):
    ppl, ea, na, eb, nb, diffs = [], 0, 0, 0, 0, []
    hi = [0, 0, 0]
    for r in range(R):
        x1, n1 = rate(from_ok, a, [r]); x2, n2 = rate(from_ok, b, [r])
        if n1 and n2:
            ppl.append(r); ea += x1; na += n1; eb += x2; nb += n2
            d = F(x1, n1) - F(x2, n2); diffs.append(d)
            hi[0 if d > 0 else (1 if d < 0 else 2)] += 1
    return len(ppl), (ea, na, eb, nb), float(100 * (F(ea, na) - F(eb, nb))), float(100 * sum(diffs) / len(diffs)), hi
print('per-person C->W, W vs O:', perperson(True, 'W', 'O'))
print('per-person W->C, C vs O:', perperson(False, 'C', 'O'))
print('readers with W->C chance under C:', sum(1 for r in range(R) if rate(False, 'C', [r])[1]),
      ' under O:', sum(1 for r in range(R) if rate(False, 'O', [r])[1]))
cev = [r for (r, j) in wc if lab[r][j] == 'C']
cnt = Counter(cev); print('C-label corrections per reader', sorted(cnt.items()))
dist = Counter(len(set(s)) for s in combinations(cev, 5)); print('5-subsets by #readers', sorted(dist.items()))

# ---- 6. primary C-W net-correct, block swap test ----
BL = [(range(i, i + 4), range(j, j + 4)) for i in range(0, 16, 4) for j in range(0, 24, 4)]
def primary(o0, o1, L):
    blocks = []
    for rows, cols in BL:
        s = sum((o1[r][j] - o0[r][j]) * (1 if L[r][j] == 'C' else -1 if L[r][j] == 'W' else 0)
                for r in rows for j in cols)
        blocks.append(s)
    obs = sum(blocks)
    d = Counter({0: 1})
    for s in blocks:
        nd = Counter()
        for v, c in d.items():
            nd[v + s] += c; nd[v - s] += c
        d = nd
    p = F(sum(c for v, c in d.items() if abs(v) >= abs(obs)), 2 ** 24)
    return F(obs, 96), p
okA0m = [[firstA[r][j] == kA[j] for j in range(J)] for r in range(R)]
okA1m = [[revA[r][j] == kA[j] for j in range(J)] for r in range(R)]
for name, o0, o1, L in (('A', okA0m, okA1m, labA), ('B', ok0, ok1, lab)):
    d, p = primary(o0, o1, L); print('primary', name, d, 'p=%.5f' % float(p))

# ---- 7. randomisation test vs O, fixing the other cue ----
# enumerate block layouts: grid[i][j] = s[(u[i]+v[j])%4], s a permutation of 'CW--'
layouts = set()
for u in permutations(range(4)):
    for v in permutations(range(4)):
        for s in set(permutations('CWOO')):
            layouts.add(tuple(tuple(s[(u[i] + v[j]) % 4] for j in range(4)) for i in range(4)))
print('distinct block layouts', len(layouts))

def test(target, fixed, from_ok, drop_r=None, drop_j=None, mode='opp'):
    """target in {'W','C'} varies; fixed cue positions held; compare target vs O."""
    cells = [(r, j) for r in range(R) for j in range(J)
             if lab[r][j] != fixed and ok0[r][j] == from_ok and r != drop_r and j != drop_j]
    n = len(cells); m = sum(ok1[r][j] != ok0[r][j] for r, j in cells)
    block_opts = []
    for rows, cols in BL:
        fixpat = tuple(tuple(lab[r][j] == fixed for j in cols) for r in rows)
        opts = Counter()
        for L in layouts:
            if tuple(tuple(L[a][b] == fixed for b in range(4)) for a in range(4)) != fixpat:
                continue
            k = x = 0; kall = 0
            for a, r in enumerate(rows):
                for b, j in enumerate(cols):
                    if r == drop_r or j == drop_j or L[a][b] != target:
                        continue
                    kall += 1
                    if ok0[r][j] == from_ok:
                        k += 1; x += ok1[r][j] != ok0[r][j]
            opts[(k, x, kall)] += 1
        block_opts.append(opts)
    tot = Counter({(0, 0, 0): 1})
    for opts in block_opts:
        nt = Counter()
        for (k, x, ka), c in tot.items():
            for (k2, x2, ka2), c2 in opts.items():
                nt[(k + k2, x + x2, ka + ka2)] += c * c2
        tot = nt
    Ntot = sum(tot.values())
    # observed
    ko = sum(1 for r, j in cells if lab[r][j] == target)
    xo = sum(1 for r, j in cells if lab[r][j] == target and ok1[r][j] != ok0[r][j])
    kao = sum(1 for r in range(R) for j in range(J) if lab[r][j] == target and r != drop_r and j != drop_j)
    allpos = [(r, j) for r in range(R) for j in range(J) if lab[r][j] != fixed and r != drop_r and j != drop_j]
    npos = len(allpos)
    def T(k, x, ka):
        if mode == 'opp':
            if k == 0 or k == n:
                return None
            return F(x, k) - F(m - x, n - k)
        return F(x, ka) - F(m - x, npos - ka)
    to = T(ko, xo, kao)
    hit = sum(c for (k, x, ka), c in tot.items() if T(k, x, ka) is not None and abs(T(k, x, ka)) >= abs(to))
    valid = sum(c for (k, x, ka), c in tot.items() if T(k, x, ka) is not None)
    condk = [(c, T(k, x, ka)) for (k, x, ka), c in tot.items() if k == ko]
    pk = F(sum(c for c, t in condk if abs(t) >= abs(to)), sum(c for c, t in condk))
    return to, F(hit, Ntot), F(hit, valid), pk, Ntot

for target, fixed, from_ok, nm in (('W', 'C', True, 'W-O C->W'), ('C', 'W', False, 'C-O W->C')):
    to, p, pv, pk, N = test(target, fixed, from_ok)
    print(nm, 'T=%.4f pp' % float(100 * to), 'p=%.5f (valid-denominator %.5f) fixed-k p=%.5f' % (float(p), float(pv), float(pk)),
          'layouts', N == 9 ** 24)
    lr = [(test(target, fixed, from_ok, drop_r=r), r) for r in range(R)]
    ts = [float(100 * a[0][0]) for a in lr]
    mx = max(lr, key=lambda a: a[0][1])
    mxk = max(lr, key=lambda a: a[0][3])
    print('   LOO-reader diff range %.2f..%.2f  max p %.5f (reader %d)  max fixed-k p %.5f (reader %d)' %
          (min(ts), max(ts), float(mx[0][1]), mx[1] + 1, float(mxk[0][3]), mxk[1] + 1))
    lj = [(test(target, fixed, from_ok, drop_j=j), j) for j in range(J)]
    mj = max(lj, key=lambda a: a[0][1])
    print('   LOO-item max p %.5f (item %d)' % (float(mj[0][1]), mj[1] + 1))
    ta = [(test(target, fixed, from_ok, drop_r=r, mode='all'), r) for r in range(R)]
    ma = max(ta, key=lambda a: a[0][1])
    print('   all-positions: full p %.5f; LOO-reader max p %.5f (reader %d)' %
          (float(test(target, fixed, from_ok, mode='all')[1]), float(ma[0][1]), ma[1] + 1))

# ---- 8. screening ----
fw = [sum(not ok0[r][j] for r in range(R)) for j in range(J)]
sel = [j for j in range(J) if fw[j] >= 4]
def cwrate(c, items, readers=range(R)):
    opp = [(r, j) for r in readers for j in items if lab[r][j] == c and ok0[r][j]]
    return sum(not ok1[r][j] for r, j in opp), len(opp)
print('items with >=4 first wrong:', len(sel), ' C->W W', cwrate('W', sel), ' O', cwrate('O', sel))
print('O C->W items', sorted(j + 1 for (r, j) in cw if lab[r][j] == 'O'), 'first-wrong counts',
      [fw[j] for j in sorted({j for (r, j) in cw if lab[r][j] == 'O'})])
sg = Counter()
for S in combinations(range(R), 8):
    E = [r for r in range(R) if r not in S]
    items = [j for j in range(J) if sum(not ok0[r][j] for r in S) >= 2]
    a, na = cwrate('W', items, E); b, nb = cwrate('O', items, E)
    if na == 0 or nb == 0:
        sg['undef'] += 1; continue
    d = F(a, na) - F(b, nb)
    sg['+' if d > 0 else '-' if d < 0 else '0'] += 1
print('8/8 splits:', dict(sg))

# ---- 9. expected shared errors ----
def expected(ok):
    e = [sum(not v for v in ok[r]) for r in range(R)]
    return sum(F(e[r] * e[s], J) for r, s in combinations(range(R), 2))
e0, e1 = expected(ok0), expected(ok1)
print('exp pairs %.2f -> %.2f ; excess %.2f -> %.2f ; change %.2f' %
      (float(e0), float(e1), len(P0) - float(e0), len(P1) - float(e1), (len(P1) - float(e1)) - (len(P0) - float(e0))))
def expected_cond(ok, skip=None):
    p = {}
    for r in range(R):
        for c in 'CWO':
            cells = [j for j in range(J) if lab[r][j] == c and j != skip]
            p[r, c] = F(sum(not ok[r][j] for j in cells), len(cells))
    return sum(p[r, lab[r][j]] * p[s, lab[s][j]] for j in range(J) if j != skip for r, s in combinations(range(R), 2))
def actual(P, skip=None):
    return sum(1 for q in P if q[0] != skip)
c0, c1 = expected_cond(ok0), expected_cond(ok1)
print('cond exp %.2f -> %.2f ; excess change %.2f' % (float(c0), float(c1), (len(P1) - float(c1)) - (len(P0) - float(c0))))
# drop item 4
e0s = sum(F(sum(not ok0[r][j] for j in range(J) if j != 3) * sum(not ok0[s][j] for j in range(J) if j != 3), 23)
          for r, s in combinations(range(R), 2))
e1s = sum(F(sum(not ok1[r][j] for j in range(J) if j != 3) * sum(not ok1[s][j] for j in range(J) if j != 3), 23)
          for r, s in combinations(range(R), 2))
print('drop item4: uniform excess change %.2f ; cond excess change %.2f' %
      ((actual(P1, 3) - float(e1s)) - (actual(P0, 3) - float(e0s)),
       (actual(P1, 3) - float(expected_cond(ok1, 3))) - (actual(P0, 3) - float(expected_cond(ok0, 3)))))

# ---- 10. negative control: shuffle reader identity of review answers to check 13's share is unusual ----
# share of new pairs touching each reader
share = Counter()
for p in new:
    share[p[1]] += 1; share[p[2]] += 1
print('new pairs touching each reader', [share[r] for r in range(R)])
