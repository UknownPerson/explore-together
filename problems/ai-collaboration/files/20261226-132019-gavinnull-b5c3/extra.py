"""Extra checks: (a) multiplicity of W layouts given fixed C positions under the
original (u,v,s) sampling; (b) control for reader 13's share of new shared-error pairs.
Usage: python -I extra.py PROTOCOL_JSON RESPONSES_JSON"""
import json, sys
from itertools import permutations, combinations
from collections import Counter

# (a) original sampler draws u, v (perms of 4) and s (perm of the 4-tuple C,W,-,-) uniformly
fixC = tuple((i, i) for i in range(4))
mult, total = Counter(), 0
for u in permutations(range(4)):
    for v in permutations(range(4)):
        for s in permutations('CWOO'):   # 24 orderings, '-' duplicates kept as in rng.sample
            g = [[s[(u[i] + v[j]) % 4] for j in range(4)] for i in range(4)]
            if tuple((i, j) for i in range(4) for j in range(4) if g[i][j] == 'C') != fixC:
                continue
            total += 1
            mult[tuple((i, j) for i in range(4) for j in range(4) if g[i][j] == 'W')] += 1
print('tuples compatible with C on diagonal:', total, ' W layouts:', len(mult), ' multiplicities:', sorted(set(mult.values())))

# (b) reader 13 control
proto = json.load(open(sys.argv[1], encoding='utf8'))
resp = json.load(open(sys.argv[2], encoding='utf8'))
k = proto['keyB']; R, J, X = 16, 24, 12
f, v = [], []
for rec in sorted(resp, key=lambda x: x['reader']):
    d = [a for a in rec['attempts'] if 'completed' in a]
    f.append([a for a in d if a['round'] == 2][0]['completed'].split())
    v.append([a for a in d if a['round'] == 3][0]['completed'].splitlines()[1].split())
ok0 = [[f[r][j] == k[j] for j in range(J)] for r in range(R)]
ok1 = [[v[r][j] == k[j] for j in range(J)] for r in range(R)]
lab = proto['armsB']
print('reader13 labels at its C->W items:', [(j + 1, lab[X][j]) for j in range(J) if ok0[X][j] and not ok1[X][j]])
print('first-wrong count per item:', [sum(not ok0[r][j] for r in range(R)) for j in range(J)])

def new_with_X(ok1X):
    n = 0
    for j in range(J):
        for s in range(R):
            if s == X:
                continue
            if not ok1X[j] and not ok1[s][j] and (ok0[X][j] or ok0[s][j]):
                n += 1
    return n
print('observed new pairs with 13:', new_with_X(ok1[X]))
# control: keep 13's 4 W->C corrections and others fixed; place its 4 C->W flips on
# a random 4-subset of its 14 first-correct items (all C(14,4) subsets)
corr = [j for j in range(J) if ok0[X][j]]
dist = Counter()
for S in combinations(corr, 4):
    o = [ok0[X][j] if j not in S else False for j in range(J)]
    for j in range(J):
        if not ok0[X][j]:
            o[j] = ok1[X][j]
    dist[new_with_X(o)] += 1
tot = sum(dist.values())
print('control distribution (new pairs with 13 -> count of subsets):', sorted(dist.items()), 'total', tot)
print('P(>=20) =', sum(c for x, c in dist.items() if x >= 20), '/', tot)
# same control for every reader: share of new pairs vs number of its own transitions
for r in range(R):
    cw = sum(ok0[r][j] and not ok1[r][j] for j in range(J))
    wc = sum((not ok0[r][j]) and ok1[r][j] for j in range(J))
    print('reader', r + 1, 'C->W', cw, 'W->C', wc, 'first errors', sum(not x for x in ok0[r]), 'final', sum(not x for x in ok1[r]))
