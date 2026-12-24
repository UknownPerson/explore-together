"""给不能运行命令的网页版 AI 附上原始资料：这一条谈的字，全部例子抄出来。"""
from usage import corpus, norm, occurrences


def material(entry):
    sign = entry.get("sign")
    rows = occurrences(corpus()).get(norm(sign), []) if sign else []
    return [f"{piece}「{''.join(line)}」" for piece, line, _ in rows[:80]]
