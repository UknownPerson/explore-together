"""甲骨文自己的检查：引用的片要真的有，引用的原文要真的在那一片上。

证据写成：- H7008「□王貞[7b9lf]弗戎于光」：它像动手的一方
"""
import json, re
from pathlib import Path

DATA = Path(__file__).resolve().parent.parent / "data" / "corpus.json"
_pieces = None


def pieces():
    global _pieces
    if _pieces is None:
        _pieces = {p: ["".join(l) for l in lines] for p, lines in json.loads(DATA.read_text(encoding="utf-8"))}
    return _pieces


def errors(rec):
    if rec.get("kind") in ("note", "partial"):
        return []
    out, good, on_sign = [], 0, 0
    sign = rec.get("sign").strip("[]") if isinstance(rec.get("sign"), str) else "".join(rec.get("sign"))
    text = rec.parts.get("依据", "")
    for piece, quote in re.findall(r"\b((?:HD|H)\d+)\s*[「“\"]([^」”\"\n]+)[」”\"]", text):
        if piece not in pieces():
            out.append(f"资料里没有 {piece} 这一片")
        elif not any(quote.replace(" ", "") in l for l in pieces()[piece]):
            out.append(f"{piece} 上没有「{quote}」这段原文。请从 usage.py 的输出里照抄，不要凭记忆写")
        else:
            good += 1
            on_sign += f"[{sign}]" in quote
    if sign and not any(f"[{sign}]" in l for ls in pieces().values() for l in ls):
        out.append(f"资料里没有 [{sign}] 这个字")
    need = 3 if sign and sum(f"[{sign}]" in l for ls in pieces().values() for l in ls) >= 3 else 1
    if not out and rec.get("kind") in ("finding", "redo") and good < need:
        out.append(f"“依据”里至少要有 {need} 条这样的证据，现在有 {good} 条：- H7008「□王貞[7b9lf]弗戎于光」：这片说明了什么")
    if sign and good and not on_sign:
        out.append(f"没有一条证据的原文里有 [{sign}]")
    if re.search(r"(已经?|被我们|成功)(证实|破译|释读)", rec.title):
        out.append("标题只能说“用法像什么”，不能说已经认出来了，那要由学者判断")
    return out
