#!/usr/bin/env python3
"""著录层（《合集》分期编号段，另加 HD）是否帮助 reliability.py 的同字匹配：同一题干和正确组，换成与正确组层构成相同的干扰组，正确率变化多少。

用法：python3 period.py corpus.json 1,2 out.json    （组号用逗号分隔）    只用标准库，单线程。
出题、去重和评分照抄 problems/oracle-bones/tools/reliability.py 与 usage.py（同一套随机调用），
因此“原题”与 reliability.py --set 组号 的题目逐题相同。

著录层按《甲骨文合集》各册的分期编号段划分（CiNii BN05177578 的分册著录）：
P1 1–19753，P1附 19754–22536，P2 22537–26878，P3 26879–31968，P4 31969–35342，P5 35343–39476；HD 为花园庄东地。
"""
import json, math, os, random, subprocess, sys
from collections import Counter

if os.environ.get("PYTHONHASHSEED") != "0":  # 整条用字来自集合，固定哈希种子以便逐数重现
    sys.exit(subprocess.run([sys.executable, *sys.argv], env={**os.environ, "PYTHONHASHSEED": "0"}).returncode)

SIZES, SAME, QUESTIONS, BOOT = (1, 2, 4, 8), 0.6, 600, 2000


def stratum(piece):
    if piece.startswith("HD"):
        return "HD"
    n = int(piece[1:])
    for hi, name in ((19753, "P1"), (22536, "P1附"), (26878, "P2"), (31968, "P3"), (35342, "P4"), (39476, "P5")):
        if n <= hi:
            return name
    return "摹本"


# ---- 以下照抄 reliability.py / usage.py ----
def words(line):
    return set(line) - {"□", "◎"}


def alike(a, b):
    return len(a & b) >= SAME * len(a | b)


def examples(corpus, deciphered):
    occ = {}
    for piece, lines in corpus:
        for line in lines:
            for ch in dict.fromkeys(line):
                if ch != "□" and (len(ch) == 1 if deciphered else ch.startswith("[")):
                    hidden = ["◎" if c == ch else c for c in line]
                    occ.setdefault(ch, []).append((piece, hidden, words(hidden)))
    out = {}
    for ch, rows in occ.items():
        keep = out[ch] = []
        for row in rows:
            if not any(row[0] == old[0] or alike(row[2], old[2]) for old in keep):
                keep.append(row)
    return out


def pick(rng, rows, n, taken):
    got = []
    for row in rng.sample(rows, len(rows)):
        if not any(row[0] == old[0] or alike(row[2], old[2]) for old in taken + got):
            got.append(row)
            if len(got) == n:
                return got
    return []


def make(rng, occ, size, n=QUESTIONS):
    """与 reliability.make 相同的随机调用；另返回目标字、各组原始用例和答案位置。"""
    pool = sorted(c for c, rows in occ.items() if 2 * size <= len(rows) < 4 * size)
    out = []
    while len(out) < n:
        for ch in rng.sample(pool, len(pool))[:n - len(out)]:
            own = rng.sample(occ[ch], 2 * size)
            groups, taken = [own[size:]], list(own)
            for other in rng.sample(pool, len(pool)):
                if len(groups) == 5:
                    break
                got = pick(rng, occ[other], size, taken) if other != ch else []
                if got:
                    groups.append(got)
                    taken += got
            order = rng.sample(range(5), 5)
            out.append({"target": ch, "stem": own[:size], "own": own, "groups": [groups[k] for k in order], "answer": order.index(0)})
    return out, pool


def features(contexts):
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


def whole(contexts):
    out = {}
    for line, _ in contexts:
        for ch in words(line):
            out[ch] = out.get(ch, 0) + 1
    return out


def scores(groups, count):
    bags = [count(c) for c in groups]
    w = weights(bags)
    return [similarity(bags[0], b, w) for b in bags[1:]]


def combined(stem, choices):
    show = lambda rows: [(line, line.index("◎")) for _, line, _ in rows]
    groups = [show(stem)] + [show(c) for c in choices]
    s = [a + b for a, b in zip(scores(groups, features), scores(groups, whole))]
    return s.index(max(s))
# ---- 照抄部分结束 ----


def period_only(stem, choices):
    """只看层的对照方法：层计数向量的余弦，并列时按并列数平分（返回正确项的期望得分所需的各项得分）。"""
    vec = lambda rows: Counter(stratum(p) for p, _, _ in rows)
    s0 = vec(stem)
    cos = lambda a, b: sum(a[k] * b[k] for k in a) / math.sqrt(sum(v * v for v in a.values()) * sum(v * v for v in b.values()))
    return [cos(s0, vec(c)) for c in choices]


def expected(sc, answer):
    top = max(sc)
    tied = [i for i, v in enumerate(sc) if top - v <= 1e-12]
    return 1 / len(tied) if answer in tied else 0.0


def redraw(rng, occ, pool, q, size, need):
    """按 make 的方式重抽 4 个干扰组；need 不为空时，每组的层构成须与 need 相同。抽不够时返回 None。"""
    taken, groups = list(q["own"]), []
    for other in rng.sample(pool, len(pool)):
        if len(groups) == 4:
            break
        if other == q["target"]:
            continue
        if need is None:
            got = pick(rng, occ[other], size, taken)
        else:
            want, got = Counter(need), []
            for row in rng.sample(occ[other], len(occ[other])):
                st = stratum(row[0])
                if want[st] > 0 and not any(row[0] == old[0] or alike(row[2], old[2]) for old in taken + got):
                    got.append(row)
                    want[st] -= 1
                    if len(got) == size:
                        break
            if len(got) < size:
                got = []
        if got:
            groups.append(got)
            taken += got
    if len(groups) < 4:
        return None
    correct = q["groups"][q["answer"]]
    return groups[:q["answer"]] + [correct] + groups[q["answer"]:]


def boot(rows, value, seed):
    """按目标字整群重抽，按题平均的 value 的 95% 区间（百分点）；每次重抽的分母为该次抽到的题数。"""
    by = {}
    for r in rows:
        by.setdefault((r["deciphered"], r["target"]), []).append(value(r))
    cl = [(sum(v), len(v)) for v in by.values()]
    rng, k, out = random.Random(seed), len(cl), []
    for _ in range(BOOT):
        draw = [cl[rng.randrange(k)] for _ in range(k)]
        out.append(100 * sum(s for s, _ in draw) / sum(n for _, n in draw))
    out.sort()
    return [round(out[int(0.025 * BOOT)], 2), round(out[int(0.975 * BOOT) - 1], 2)]


def boot_diff(rows, key_a, key_b, seed):
    return boot(rows, lambda r: r[key_b] - r[key_a], seed)


def era(piece):
    """历史时期的敏感性分析：P1附 并入 P1，HD 没有分期，返回 None。"""
    s = stratum(piece)
    return None if s == "HD" else "P1" if s == "P1附" else s


def share(a, b, key=stratum):
    """题干与正确组是否有共同的层（不需要多数层，因而没有并列）；任一用例的 key 为 None 时返回 None。"""
    sa, sb = {key(p) for p, _, _ in a}, {key(p) for p, _, _ in b}
    return None if None in sa | sb else bool(sa & sb)


def main(path, sets, out):
    corpus = json.load(open(path, encoding="utf-8"))
    report, pooled = {"cells": [], "pooled": []}, {}
    for deciphered, number in [(d, n) for d in (True, False) for n in sets]:
        occ = examples(corpus, deciphered)
        for size in SIZES:
            qs, pool = make(random.Random(f"{number}-{size}-{deciphered}"), occ, size)
            rows = []
            for i, q in enumerate(qs):
                correct = q["groups"][q["answer"]]
                need = Counter(stratum(p) for p, _, _ in correct)
                r = {"deciphered": deciphered, "target": q["target"], "same_stratum": share(q["stem"], correct), "same_era": share(q["stem"], correct, era),
                     "any_hd": any(stratum(p) == "HD" for g in [q["stem"]] + q["groups"] for p, _, _ in g),
                     "pair": "|".join(sorted({"+".join(sorted({stratum(p) for p, _, _ in g})) for g in (q["stem"], correct)}))}
                r["orig"] = int(combined(q["stem"], q["groups"]) == q["answer"])
                r["orig_period"] = expected(period_only(q["stem"], q["groups"]), q["answer"])
                ctl = redraw(random.Random(f"redraw-{number}-{size}-{deciphered}-{i}"), occ, pool, q, size, None)
                bal = redraw(random.Random(f"balance-{number}-{size}-{deciphered}-{i}"), occ, pool, q, size, need)
                r["ok"] = ctl is not None and bal is not None
                if r["ok"]:
                    r["redraw"] = int(combined(q["stem"], ctl) == q["answer"])
                    r["redraw_period"] = expected(period_only(q["stem"], ctl), q["answer"])
                    r["balanced"] = int(combined(q["stem"], bal) == q["answer"])
                    r["balanced_period"] = expected(period_only(q["stem"], bal), q["answer"])
                rows.append(r)
            pooled.setdefault((deciphered, size), []).extend(rows)
            ok = [r for r in rows if r["ok"]]
            cell = {
                "set": number, "deciphered": deciphered, "size": size, "chars": len(pool), "questions": len(rows),
                "orig": sum(r["orig"] for r in rows), "orig_period": round(sum(r["orig_period"] for r in rows), 2),
                "same_stratum": sum(r["same_stratum"] for r in rows),
                "orig_if_same_stratum": sum(r["orig"] for r in rows if r["same_stratum"]),
                "balanced_n": len(ok),
                "sub_orig": sum(r["orig"] for r in ok), "sub_redraw": sum(r["redraw"] for r in ok), "sub_balanced": sum(r["balanced"] for r in ok),
                "sub_orig_period": round(sum(r["orig_period"] for r in ok), 2),
                "sub_redraw_period": round(sum(r["redraw_period"] for r in ok), 2),
                "sub_balanced_period": round(sum(r["balanced_period"] for r in ok), 2),
                "balanced_minus_redraw_ci": boot_diff(ok, "redraw", "balanced", f"boot-{number}-{size}-{deciphered}") if ok else None,
                "flips_redraw_to_balanced": [sum(1 for r in ok if r["redraw"] and not r["balanced"]), sum(1 for r in ok if r["balanced"] and not r["redraw"])],
            }
            report["cells"].append(cell)
            print(json.dumps(cell, ensure_ascii=False), file=sys.stderr, flush=True)
    allok = []
    for (deciphered, size), rows in pooled.items():
        ok = [r for r in rows if r["ok"]]
        allok += ok
        part = lambda g, k: [len(g), sum(r[k] for r in g)]
        cell = {"sets": sets, "deciphered": deciphered, "size": size, "questions": len(rows),
                "orig": sum(r["orig"] for r in rows), "orig_period": round(sum(r["orig_period"] for r in rows), 2),
                "orig_same_stratum": part([r for r in rows if r["same_stratum"]], "orig"),
                "orig_cross_stratum": part([r for r in rows if not r["same_stratum"]], "orig"),
                "balanced_n": len(ok), "sub_redraw": sum(r["redraw"] for r in ok), "sub_balanced": sum(r["balanced"] for r in ok),
                "sub_redraw_period": round(sum(r["redraw_period"] for r in ok), 2), "sub_balanced_period": round(sum(r["balanced_period"] for r in ok), 2),
                "balanced_minus_redraw_ci": boot_diff(ok, "redraw", "balanced", f"pooled-{size}-{deciphered}") if ok else None,
                "redraw_same_cross": [part([r for r in ok if r["same_stratum"]], "redraw"), part([r for r in ok if not r["same_stratum"]], "redraw")],
                "balanced_same_cross": [part([r for r in ok if r["same_stratum"]], "balanced"), part([r for r in ok if not r["same_stratum"]], "balanced")]}
        cross = [r for r in rows if not r["same_stratum"]]
        cross_era = [r for r in rows if r["same_era"] is False]
        cell["cross_detail"] = {
            "chars": len({r["target"] for r in cross}), "chars_any": len({r["target"] for r in rows}),
            "orig_ci": boot(cross, lambda r: r["orig"], f"cross-{size}-{deciphered}") if cross else None,
            "pairs": dict(Counter(r["pair"] for r in cross).most_common())}
        cell["orig_cross_era"] = {  # 去掉含 HD 的题，P1附 并入 P1 后仍无共同时期的题
            "n": len(cross_era), "orig": sum(r["orig"] for r in cross_era), "chars": len({r["target"] for r in cross_era}),
            "orig_ci": boot(cross_era, lambda r: r["orig"], f"era-{size}-{deciphered}") if cross_era else None}
        strict = [r for r in cross_era if not r["any_hd"]]
        cell["orig_cross_era_no_hd"] = {  # 更严：题干和全部 5 个选项都不含 HD 用例
            "n": len(strict), "orig": sum(r["orig"] for r in strict), "chars": len({r["target"] for r in strict}),
            "orig_ci": boot(strict, lambda r: r["orig"], f"era-{size}-{deciphered}") if strict else None}
        report["pooled"].append(cell)
        print(json.dumps(cell, ensure_ascii=False), file=sys.stderr, flush=True)
    total = {"balanced_n": len(allok), "sub_redraw": sum(r["redraw"] for r in allok), "sub_balanced": sum(r["balanced"] for r in allok),
             "balanced_minus_redraw_ci": boot_diff(allok, "redraw", "balanced", "pooled-all")}
    report["pooled_all_cells"] = total
    print(json.dumps(total, ensure_ascii=False), file=sys.stderr, flush=True)
    with open(out, "w", encoding="utf-8") as f:
        json.dump(report, f, ensure_ascii=False, indent=1)


if __name__ == "__main__":
    main(sys.argv[1], [int(x) for x in sys.argv[2].split(",")], sys.argv[3])
