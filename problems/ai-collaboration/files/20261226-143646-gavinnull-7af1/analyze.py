"""Cross-family shared errors on the hard table of macro-review-16.

Usage (repository root, Python 3.9+, standard library only):
  python -I -B problems/ai-collaboration/files/20261226-143646-gavinnull-7af1/analyze.py \
      problems/ai-collaboration/files/macro-review-16 \
      problems/ai-collaboration/files/20261226-143646-gavinnull-7af1/claude_answers.json
"""
import itertools, json, random, re, sys
from fractions import Fraction as F

src, cl = sys.argv[1], sys.argv[2]
p = json.load(open(src + '/protocol.json', encoding='utf-8'))
r = json.load(open(src + '/responses.json', encoding='utf-8'))
c = json.load(open(cl, encoding='utf-8'))

# 1. Reference answers recomputed exactly from the table text.
rows = []
for line in p['firstB'].split('\n'):
    m = re.match(r'^(\d\d) (.*) \| (.*)$', line)
    if m:
        rows.append([[F(*map(int, t.split('/'))) for t in g.split()] for g in m.groups()[1:]])
assert len(rows) == 24
diff = [sum(A) / 3 - sum(B) / 3 for A, B in rows]
key = ''.join('Y' if d > 0 else 'N' for d in diff)
assert key == p['keyB'], 'recomputed key differs from keyB'
# sign controls for the comparator
for A, B, want in [([F(1, 2)] * 3, [F(1, 3)] * 3, 'Y'), ([F(1, 3)] * 3, [F(1, 2)] * 3, 'N'), ([F(1, 2)] * 3, [F(1, 2)] * 3, 'N')]:
    assert ('Y' if sum(A) - sum(B) > 0 else 'N') == want

# 2. Answers. GPT: first answer to table 2 = second completed attempt (round 2).
G = []
for rd in r:
    done = [a for a in rd['attempts'] if 'completed' in a]
    assert done[1]['round'] == 2
    G.append(done[1]['completed'].split())
C, Cname = [], []
for rd in c['readers']:
    if rd['status'] == 'completed':
        a = rd['answer'].split()
        assert len(a) == 24 and set(a) <= {'Y', 'N'}
        C.append(a); Cname.append(rd['reader'])
print('key', key)
print('failed/other Claude runs:', [(x['reader'], x['model'], x['status']) for x in c['readers'] if x['status'] != 'completed'])

def wrong(a): return [int(a[q] != key[q]) for q in range(24)]
WG, WC = [wrong(a) for a in G], [wrong(a) for a in C]
eG = [sum(w) for w in WG]; eC = [sum(w) for w in WC]
print('GPT errors per reader   ', eG, 'total', sum(eG), '/', 24 * len(G))
print('Claude errors per reader', dict(zip(Cname, eC)), 'total', sum(eC), '/', 24 * len(C))
iG = [sum(w[q] for w in WG) for q in range(24)]
iC = [sum(w[q] for w in WC) for q in range(24)]
print('item  key  |diff|      GPT_wrong  Claude_wrong')
for q in range(24):
    print(f'{q+1:02d}    {key[q]}   {float(abs(diff[q])):.2e}   {iG[q]:2d}/{len(G)}      {iC[q]:2d}/{len(C)}')

# 3. Item-level correlation with permutation test over item labels.
def pearson(x, y):
    n = len(x); mx = sum(x) / n; my = sum(y) / n
    sxy = sum((a - mx) * (b - my) for a, b in zip(x, y))
    sxx = sum((a - mx) ** 2 for a in x); syy = sum((b - my) ** 2 for b in y)
    return sxy / (sxx * syy) ** 0.5 if sxx and syy else float('nan')
assert abs(pearson([1, 2, 3], [2, 4, 6]) - 1) < 1e-12 and abs(pearson([1, 2, 3], [3, 2, 1]) + 1) < 1e-12
rho = pearson(iG, iC)
rng = random.Random(20261226); y = iC[:]; hits = 0; NP = 200000
for _ in range(NP):
    rng.shuffle(y)
    if abs(pearson(iG, y)) >= abs(rho) - 1e-12: hits += 1
print(f'item-level Pearson r(GPT, Claude) = {rho:.4f}; two-sided permutation p = {hits}/{NP} = {hits/NP:.4f}')
def rank(v):
    s = sorted(range(len(v)), key=lambda i: v[i]); rk = [0.0] * len(v); i = 0
    while i < len(v):
        j = i
        while j + 1 < len(v) and v[s[j + 1]] == v[s[i]]: j += 1
        for k in range(i, j + 1): rk[s[k]] = (i + j) / 2
        i = j + 1
    return rk
print(f'item-level Spearman r = {pearson(rank(iG), rank(iC)):.4f} (descriptive)')
# Within-family benchmark (added after the pilot, before the main readers returned):
# r between item error counts of a GPT subset of the same size as the Claude group and the other GPT readers.
n = len(C); subs = list(itertools.combinations(range(16), n))
vals = []
for S in subs:
    a = [sum(WG[i][q] for i in S) for q in range(24)]
    b = [sum(WG[i][q] for i in range(16) if i not in S) for q in range(24)]
    v = pearson(a, b)
    if v == v: vals.append(v)
vals.sort()
print(f'within-GPT benchmark: r(GPT subset of {n}, other {16-n} GPT) over {len(vals)}/{len(subs)} subsets: '
      f'mean {sum(vals)/len(vals):.4f}, 5%-95% [{vals[int(.05*len(vals))]:.4f}, {vals[int(.95*len(vals))-1]:.4f}], '
      f'share <= cross r: {sum(v <= rho for v in vals)/len(vals):.4f}')
if n >= 4:
    hv = []
    for S in itertools.combinations(range(n), n // 2):
        a = [sum(WC[i][q] for i in S) for q in range(24)]
        b = [sum(WC[i][q] for i in range(n) if i not in S) for q in range(24)]
        v = pearson(a, b)
        if v == v: hv.append(v)
    if hv: print(f'within-Claude split-half r: mean {sum(hv)/len(hv):.4f} over {len(hv)} splits')

# 4. Pair-level shared errors versus uniform-placement baseline sum e_r e_s / 24.
def pairs(WX, WY=None):
    if WY is None: P = list(itertools.combinations(WX, 2))
    else: P = [(a, b) for a in WX for b in WY]
    obs = sum(sum(x * y for x, y in zip(a, b)) for a, b in P)
    exp = sum(F(sum(a) * sum(b), 24) for a, b in P)
    return len(P), obs, exp
for name, args in [('within GPT', (WG,)), ('within Claude', (WC,)), ('cross GPT-Claude', (WG, WC))]:
    n, obs, exp = pairs(*args)
    print(f'{name:17s} pairs={n:4d} shared={obs:4d}/{24*n} expected_uniform={float(exp):8.2f} ratio={float(obs/exp) if exp else float("nan"):.2f}')

# 4b. (Added after the Claude answers were seen; descriptive.) Two reference models for where the Claude
# errors fall: uniform over items, or proportional to the GPT item error counts ("same difficulty profile").
EC = sum(eC); SG = sum(iG)
exp_prop = F(EC * sum(x * x for x in iG), SG)
print(f'cross shared errors: observed {sum(iC[q]*iG[q] for q in range(24))}, uniform model {float(F(EC*SG,24)):.2f}, '
      f'proportional model {float(exp_prop):.2f}')
lr = 1.0
for q in range(24):
    lr *= (iG[q] * 24 / SG) ** iC[q]
print(f'likelihood ratio proportional/uniform for the observed Claude error items: {lr:.3f}')
for label, w in [('uniform', [1] * 24), ('proportional', iG)]:
    rs = []
    rr = random.Random(7)
    for _ in range(20000):
        cnt = [0] * 24
        for q in rr.choices(range(24), weights=w, k=EC): cnt[q] += 1
        v = pearson(iG, cnt)
        if v == v: rs.append(v)
    rs.sort()
    print(f'r(GPT, simulated {EC} Claude errors) under {label} model: mean {sum(rs)/len(rs):.3f}, '
          f'5%-95% [{rs[int(.05*len(rs))]:.3f}, {rs[int(.95*len(rs))-1]:.3f}]')
# Item 4, the GPT hotspot named in the plan: chance of 0/9 Claude errors under each model.
q4 = 3
print(f'item 04: GPT {iG[q4]}/16 wrong, Claude {iC[q4]}/{len(C)}; P(0 of {EC} Claude errors on item 04): '
      f'uniform {(1-1/24)**EC:.3f}, proportional {(1-iG[q4]/SG)**EC:.3f}; '
      f'if Claude erred there at the GPT rate {iG[q4]}/16: {(1-iG[q4]/16)**len(C):.2e}')

# 5. Majority-vote ensembles at equal reader count, exhaustive enumeration.
def maj_acc(group):
    ok = 0
    for q in range(24):
        y = sum(a[q] == 'Y' for a in group)
        ok += (('Y' if 2 * y > len(group) else 'N') == key[q])
    return ok
def summarize(label, groups):
    groups = list(groups)
    m = sum(maj_acc(g) for g in groups) / len(groups)
    ind = sum(sum(sum(a[q] == key[q] for q in range(24)) for a in g) / len(g) for g in groups) / len(groups)
    print(f'{label:12s} n_sets={len(groups):6d} mean individual={ind:6.3f}/24  mean majority={m:6.3f}/24')
print('best single GPT reader', 24 - min(eG), '/24; best single Claude reader', 24 - min(eC), '/24')
for k in (3, 5):
    summarize(f'GPT k={k}', itertools.combinations(G, k))
    if len(C) >= k: summarize(f'Claude k={k}', itertools.combinations(C, k))
    for g in range(1, k):
        if len(C) >= k - g:
            summarize(f'{g}G+{k-g}C', (a + b for a in itertools.combinations(G, g) for b in itertools.combinations(C, k - g)))
# 5b. (Added after review; descriptive.) Matched individual accuracy: third reader with exactly 1 error,
# GPT or Claude, added to every pair of GPT readers with more than 1 error.
G2 = [a for a, e in zip(G, eG) if e > 1]
for label, X in [('GPT 23/24', [a for a, e in zip(G, eG) if e == 1]), ('Claude 23/24', [a for a, e in zip(C, eC) if e == 1])]:
    summarize(f'2G+{label}', (list(pr) + [x] for pr in itertools.combinations(G2, 2) for x in X))
nd = nt = 0
for T in itertools.combinations(range(len(G)), 3):
    base = maj_acc([G[i] for i in T])
    for i in T:
        for s in C:
            nt += 1; nd += maj_acc([G[j] for j in T if j != i] + [s]) < base
print(f'k=3 single GPT->Claude swaps that lower majority accuracy: {nd}/{nt}')
