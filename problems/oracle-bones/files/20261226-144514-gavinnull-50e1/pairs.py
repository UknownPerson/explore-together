"""Pair the 15 rows of Zhang Yuwei (2022) Table 5 by the segment X M 戎 D Y.

Usage: python pairs.py rows.tsv
rows.tsv is my own transcription of p.193 (A, B, C stand for printed glyph images,
G for the small glyph after 其 in H6998). Only `seg` is compared; `pre` is ignored.
"""
import csv, itertools, sys

sys.stdout.reconfigure(encoding="utf-8")
GAPS = ("…", "□")


def parse(seg, brackets="strict", fill=None):
    t = seg.split()
    if fill:
        t = [fill if x == "□" else x for x in t]
    if brackets == "accept":
        t = [x.strip("〔〕") for x in t]
    if any(x in GAPS or "〔" in x for x in t) or "戎" not in t:
        return None
    i = t.index("戎")
    if i == 0:
        return None
    x, m = t[0], " ".join(t[1:i]) or "∅"
    rest = t[i + 1:]
    d = "眔" if rest[:1] == ["眔"] else "∅"
    rest = rest[1:] if d == "眔" else rest
    if len(rest) != 1:
        return None
    return x, m, d, rest[0]


def run(rows, label, ordered=True, **kw):
    ok = {}
    for r in rows:
        p = parse(r["seg"], kw.get("brackets", "strict"), kw.get("fill") if r["id"] in kw.get("fill_ids", ()) else None)
        if p:
            ok[r["id"]] = p
    out = {"眔-only": [], "M-only": [], "both": [], "identical": []}
    for a, b in itertools.combinations(ok, 2):
        (xa, ma, da, ya), (xb, mb, db, yb) = ok[a], ok[b]
        same_ends = (xa, ya) == (xb, yb) or (not ordered and (xa, ya) == (yb, xb))
        if not same_ends:
            continue
        k = ("identical" if (ma, da) == (mb, db) else "眔-only" if ma == mb else
             "M-only" if da == db else "both")
        out[k].append(f"{a}[{ma}/{da}]~{b}[{mb}/{db}]")
    notf = any({"不", "弗"} == {s.split("[")[1].split("/")[0] for s in pr.split("~")} for pr in out["M-only"])
    print(f"== {label}: comparable {len(ok)}/{len(rows)}; 不/弗-only pair: {'YES' if notf else 'none'}")
    for k, v in out.items():
        print(f"   {k}: {'; '.join(v) if v else '-'}")


rows = list(csv.DictReader(open(sys.argv[1], encoding="utf-8"), delimiter="\t"))
by = {r["id"]: r for r in rows}


def variant(**seg):
    return [dict(r, seg=seg.get(r["id"], r["seg"])) for r in rows if seg.get(r["id"], r["seg"]) is not None]


run(rows, "V0 table as printed")
run(variant(H6849="A 其 戎 眔 B"), "V1 H6849 as in main text ex.(9), p.171/p.196")
run(variant(H6849="A □ 戎 眔 B"), "V2 H6849 as in Zhang 2019 p.182")
run(variant(H6849=None), "V3 H6849 dropped")
run(variant(H6849="A 其 戎 眔 B", H6998=None), "V4 = V1 without H6998")
run(variant(H6849="A 其 戎 眔 B", **{"13a": None, "13b": None}), "V5 = V1 without 13a/13b (遥缀)")
run(variant(H6849="A 其 戎 眔 B"), "S1 = V1, ends unordered", ordered=False)
run(variant(H6849="A 其 戎 眔 B"), "S2 = V1, brackets accepted", brackets="accept")
run(variant(H6849="A 其 戎 眔 B"), "S3 = S2 + □→其 in H6851,H7005", brackets="accept",
    fill="其", fill_ids=("H6851", "H7005"))
run(variant(H6849="A 其 戎 眔 B"), "S4 = V1 + □→其 in H6851 only", fill="其", fill_ids=("H6851",))
