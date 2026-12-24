#!/usr/bin/env python3
"""查用例：一个字前后常出现什么，和哪些认识的字用法最像。只用 Python 自带的库。

  python3 problems/oracle-bones/tools/usage.py signs             列出还没有今字的字，和各自出现几次
  python3 problems/oracle-bones/tools/usage.py show 7b9lf        列出这个字出现过的每一条卜辞
  python3 problems/oracle-bones/tools/usage.py piece H7008       列出这一片上的全部卜辞
  python3 problems/oracle-bones/tools/usage.py find 戎于          找含有这串字的卜辞
  python3 problems/oracle-bones/tools/usage.py near 7b9lf [个数]  列出用法最像的已识字，并用一半材料重算，看稳不稳
"""
import json, math, random, sys
from collections import Counter
from pathlib import Path

DATA = Path(__file__).resolve().parent.parent / "data" / "corpus.json"


def corpus():
    return json.loads(DATA.read_text(encoding="utf-8"))


def norm(name):
    return name if len(name) == 1 or name.startswith("[") else f"[{name}]"


def occurrences(pieces):
    """字 -> [(片号, 整条卜辞, 位置)]"""
    out = {}
    for piece, lines in pieces:
        for line in lines:
            for i, ch in enumerate(line):
                if ch != "□":
                    out.setdefault(ch, []).append((piece, line, i))
    return out


def features(contexts):
    """contexts: [(整条卜辞, 位置)]，返回前后两个字的计数。□ 是残缺，不算。"""
    f = Counter()
    for line, i in contexts:
        for d in (-2, -1, 1, 2):
            j = i + d
            ch = line[j] if 0 <= j < len(line) else ("^" if j < 0 else "$")
            if ch != "□":
                f[(d, ch)] += 1 if abs(d) == 1 else 0.5
    return f


def weights(all_features):
    df = Counter(k for f in all_features for k in f)
    n = len(all_features)
    return {k: math.log(1 + n / v) for k, v in df.items()}


def similarity(a, b, w):
    va = {k: math.sqrt(v) * w.get(k, 1) for k, v in a.items()}
    vb = {k: math.sqrt(v) * w.get(k, 1) for k, v in b.items()}
    dot = sum(v * vb[k] for k, v in va.items() if k in vb)
    na = math.sqrt(sum(v * v for v in va.values()))
    nb = math.sqrt(sum(v * v for v in vb.values()))
    return dot / (na * nb) if na and nb else 0.0


def near(target, top=10, minimum=8, seed=0):
    occ = occurrences(corpus())
    feats = {c: features([(l, i) for _, l, i in v]) for c, v in occ.items() if len(v) >= minimum and len(c) == 1}
    w = weights(list(feats.values()))
    mine = [(l, i) for _, l, i in occ[target]]

    def rank(ctx):
        f = features(ctx)
        return sorted(((similarity(f, g, w), c) for c, g in feats.items() if c != target), reverse=True)

    full = rank(mine)[:top]
    rng, keep = random.Random(seed), Counter()
    for _ in range(20):
        half = rng.sample(mine, max(1, len(mine) // 2))
        keep.update(c for _, c in rank(half)[:top])
    return [(c, round(s, 3), keep[c]) for s, c in full]


def main():
    if len(sys.argv) < 2 or sys.argv[1] not in ("signs", "show", "piece", "find", "near") or (sys.argv[1] != "signs" and len(sys.argv) < 3):
        sys.exit(__doc__)
    cmd = sys.argv[1]
    if cmd == "signs":
        occ = occurrences(corpus())
        rows = sorted(((len(v), c) for c, v in occ.items() if c.startswith("[")), reverse=True)
        print("  ".join(f"{c}×{n}" for n, c in rows if n >= 3))
        print(f"共 {len(rows)} 个字没有今字，其中 {sum(n >= 3 for n, _ in rows)} 个出现至少 3 次。有外号和字形图的 8 个字见 problems/oracle-bones/README.md")
        return
    if cmd == "piece":
        lines = dict(corpus()).get(sys.argv[2])
        if not lines:
            sys.exit(f"资料里没有 {sys.argv[2]}")
        return print("\n".join(f"{sys.argv[2]}「{''.join(l)}」" for l in lines))
    if cmd == "find":
        rows = [(p, "".join(l)) for p, lines in corpus() for l in lines if sys.argv[2] in "".join(l)]
        for p, l in rows[:200]:
            print(f"{p}「{l}」")
        return print(f"共 {len(rows)} 条，{len({p for p, _ in rows})} 片" + ("，只列出前 200 条" if len(rows) > 200 else ""))
    target = norm(sys.argv[2])
    if cmd == "show":
        rows = occurrences(corpus()).get(target)
        if not rows:
            sys.exit(f"资料里没有 {target}")
        for piece, line, i in rows:
            print(f"{piece}「{''.join(line)}」")
        print(f"共 {len(rows)} 次，{len({r[0] for r in rows})} 片。引用时整段照抄，可以截短，不要改字。\n□ 是残缺；[7b9lf] 这样的是没有今字的字，字是完整的，不是残缺。\n想看它真实的样子：python3 problems/oracle-bones/tools/picture.py {rows[0][0]} {target.strip('[]')}（换片号就看别的片）")
    else:
        print("字  相似度  只用一半材料重算 20 次，仍进前列的次数（不到 15 次的不要当依据）")
        for c, s, k in near(target, int(sys.argv[3]) if len(sys.argv) > 3 else 10):
            print(c, f"{s:.3f}", f"{k}/20")


if __name__ == "__main__":
    main()
