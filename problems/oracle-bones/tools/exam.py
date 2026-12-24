#!/usr/bin/env python3
"""考一考“看用法”的办法灵不灵：遮住一个认识的字，看能不能从五组例子里认出是同一个字的那组。

  python3 problems/oracle-bones/tools/exam.py                  考自带的办法
  python3 problems/oracle-bones/tools/exam.py 你的程序.py       考你自己写的办法

你的程序从标准输入读题目（JSON 列表），往标准输出写答案（每题一个 0 到 4 的编号，JSON 列表）。
每题：{"given": [[整条卜辞, 位置], ...], "choices": [五组同样格式的例子]}，要找的字写成 ◎。乱猜约对两成。
"""
import json, random, subprocess, sys
from usage import corpus, features, similarity, weights


def make(rng, n=60):
    occ = {}
    for _, lines in corpus():
        for line in lines:
            for ch in set(line):
                if len(ch) == 1 and ch != "□":
                    hidden = ["◎" if c == ch else c for c in line]
                    occ.setdefault(ch, []).append([hidden, hidden.index("◎")])
    pool = sorted(c for c, v in occ.items() if 16 <= len(v) <= 160)
    qs, ans = [], []
    for ch in rng.sample(pool, n):
        ctx = rng.sample(occ[ch], 16)
        choices = [ctx[8:]] + [rng.sample(occ[c], 8) for c in rng.sample([c for c in pool if c != ch], 4)]
        order = list(range(5))
        rng.shuffle(order)
        qs.append({"given": ctx[:8], "choices": [choices[k] for k in order]})
        ans.append(order.index(0))
    return qs, ans


def builtin(q):
    bags = [features(c) for c in [q["given"], *q["choices"]]]
    w = weights(bags)
    s = [similarity(bags[0], b, w) for b in bags[1:]]
    return s.index(max(s))


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1].startswith("-"):
        sys.exit(__doc__)
    seed = random.SystemRandom().randrange(10**6)
    qs, ans = make(random.Random(seed))
    if len(sys.argv) > 1:
        r = subprocess.run([sys.executable, sys.argv[1]], input=json.dumps(qs), capture_output=True, text=True, timeout=300)
        if r.returncode:
            sys.exit(r.stderr[-800:])
        got = json.loads(r.stdout)
    else:
        got = [builtin(q) for q in qs]
    right = sum(a == b for a, b in zip(got, ans))
    print(f"60 题对了 {right} 题（{right / 60:.0%}），乱猜约 20%。这次的考卷编号 {seed}")
