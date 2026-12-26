"""张宇卫（2022）表五校读。资料与复现说明见 ../../entries/rong-pairs.md。
dainuofei, CC BY 4.0. Python >= 3.9. Optional pypdf 7.2.0 (--pdf), Pillow 13.0.0 (--pictures).
"""

import argparse
import csv
import hashlib
import json
from dataclasses import dataclass, replace
from decimal import Decimal
from itertools import combinations
from pathlib import Path

HERE = Path(__file__).resolve().parent
PDF_HASH = "714027c84726b5a35321338191b45d4b8350adcd396006dbf3eb74c244eb9bbb"


def check(ok, detail):
    if not ok:
        raise ValueError(detail)


@dataclass(frozen=True)
class Row:
    id: str
    ex: str
    col: str
    x: str
    m: str
    r: str
    d: str
    y: str

    def complete(self):
        # Only the span from x through y matters. 其+G is its own graphic sequence.
        return (
            self.r == "1"
            and self.d in {"0", "1"}
            and not any(c in self.x + self.m + self.y for c in "?…□[")
        )


def compare(rows, reverse=False, markers=("不", "弗")):
    """Return pairs differing in 眔 alone, the specified markers alone, or both."""
    d_only, m_only, both = [], [], []
    for a, b in combinations((r for r in rows if r.complete()), 2):
        ends = (b.y, b.x) if reverse else (b.x, b.y)
        if (a.x, a.y) != ends:
            continue
        pair = a.id + "/" + b.id
        if a.m == b.m and a.d != b.d:
            d_only.append(pair)
        if {a.m, b.m} == set(markers):
            (both if a.d != b.d else m_only).append(pair)
    return d_only, m_only, both


def change(rows, edits):
    check(set(edits) <= {r.id for r in rows}, edits)
    return [replace(r, **edits[r.id]) if r.id in edits else r for r in rows]


def report(label, rows, reverse=False):
    result = compare(rows, reverse)
    counts = f"{sum(r.complete() for r in rows)}/{len(rows)}"
    print(label, counts, *(", ".join(pairs) or "-" for pairs in result), sep="\t")


def check_corpus(by_id):
    # Match only these spans. A, B and C are local correspondences, not readings.
    codes = {"A": "𰀒", "B": "[jyskj]", "C": "[7b9lf]"}
    with (HERE.parents[1] / "data/corpus.json").open(encoding="utf-8") as f:
        corpus = dict(json.load(f))
    for key, piece in [
        ("H6848", "H6848"),
        ("H6851", "H6851"),
        ("H7005", "H7005"),
        ("13b", "H6996"),
    ]:
        a = by_id[key]
        span = [codes.get(a.x, a.x), a.m, "戎"]
        if a.d == "1":
            span.append("眔")
        span.append(codes.get(a.y, a.y))
        check(any(line[-len(span) :] == span for line in corpus[piece]), piece)
    for piece, span in [
        ("H7007", ["帚", "不", "戎", "于", codes["C"]]),
        ("H7008", [codes["C"], "弗", "戎", "于", "光"]),
    ]:
        check(any(line[-len(span) :] == span for line in corpus[piece]), piece)
    print("语料末段核对通过：H6848 H6851 H6996 H7005 H7007 H7008")


def check_data(path):
    """Verify the missing positions and local corpus labels against OBIMD."""
    raw = path.read_bytes()
    expected = "b504b0d4e7a0126d494c161f5445c5ee4225659ff5e94182685fce35d261aa19"
    check(hashlib.sha256(raw).hexdigest() == expected, "OBIMD data.json 版本不同")
    wanted = set(PHOTOS)
    groups = {}
    for item in json.loads(raw):
        name = item["RubbingName"]
        if name in wanted:
            line = item["RecordUtilSentenceGroupVoList"][0]["RecordUtilOracleCharVoList"]
            groups[name] = sorted(line, key=lambda c: c["OrderNumber"])
    for name in ("H6848", "H6851", "H7005"):
        m, r = groups[name][4:6]
        check(m["OrderNumber"] == 4 and r["Label"] == "iuouekyjwj", name)
        placeholder = name != "H6848"
        check(
            (m["SeatFont"], m["Label"]) == ((1, None) if placeholder else (0, "qmvfvw99v9")), name
        )
        print(name, "戎前", m["Position"], "SeatFont", m["SeatFont"], "Label", m["Label"])
    for name in ("H6848", "H6851"):
        line = groups[name]
        check(line[3]["Label"] == "zn65ejrc8f" and line[-1]["Label"] == "jyskjcj861", name)
    for name, index in (("H7005", -1), ("H7007", -1), ("H7008", 3)):
        check(groups[name][index]["Label"] == "7b9lfpes9d", name)
    print("H6997 首条 OrderNumber", [a["OrderNumber"] for a in groups["H6997"]])
    return groups


PHOTOS = {
    "H6848": "c20b02d193aa59091399d39bb7cd63a64eb12a650720e9d509f14cacd1943092",
    "H6851": "e6c2674deadb5158803cd036ceb15e5b97dd29808abf6102af103ceae253fb84",
    "H6996": "b5cee96b6c83838001e9243e980274a7f75e640906f1b10a8187d0997ec2c6b9",
    "H6997": "29ea392666dc0aebb41a876f787982a70f3b063f24255e63655778c29fbc2b94",
    "H7005": "bd6ed75e4782a2f289e3a42b2608cd37337557cbf29174af40ff143e66d544f8",
    "H7007": "ad097f07821d2c2ed5d1c72ca329ffca7816cc341d2ed4ec63d4fd54040b9eae",
    "H7008": "487c25fac6ff8c02bbd0a6a94644f6b6ef49738e70ba5b04845466eddbb8edb8",
}


def check_pictures(directory, groups):
    """Count dark rubbing background, not strokes. Coordinates are zero-based."""
    from PIL import Image, __version__

    print("Pillow", __version__)
    print("片号\tOrderNumber\tLabel\t位置\t<128/面积\t内框<64/外面积\t外框<160/内面积")
    for name, digest in PHOTOS.items():
        path = directory / (name + ".jpg")
        check(hashlib.sha256(path.read_bytes()).hexdigest() == digest, name + " 图片版本不同")
        line = groups[name]
        (i,) = [j for j, c in enumerate(line) if c["Label"] == "iuouekyjwj"]
        check(i > 0, name)
        # The last entry before 戎. H6997 has a jump in OrderNumber.
        indices = [i - 1]
        if name in ("H6851", "H7005"):
            indices.append(i)  # same-image 戎 controls
        if name == "H7007":
            indices.append(3)  # another SeatFont=1 box, before 帚
        with Image.open(path) as im:
            check(im.mode == "L", name)
            for j in indices:
                c = line[j]
                x, y, w, h = map(int, c["Position"].split(","))
                check(
                    x >= 4
                    and y >= 4
                    and min(w, h) > 8
                    and x + w + 4 <= im.width
                    and y + h + 4 <= im.height,
                    name,
                )
                inner = im.crop((x + 4, y + 4, x + w - 4, y + h - 4))
                box = im.crop((x, y, x + w, y + h))
                outer = im.crop((x - 4, y - 4, x + w + 4, y + h + 4))
                # Ratios below are conservative bounds for any four edges
                # shifted independently by at most 4 pixels, and t in [64,160].
                num = sum(box.histogram()[:128])
                lower = sum(inner.histogram()[:64])
                upper = sum(outer.histogram()[:160])
                a, b = (w + 8) * (h + 8), (w - 8) * (h - 8)
                print(
                    name,
                    c["OrderNumber"],
                    c["Label"],
                    c["Position"],
                    f"{num}/{w * h}",
                    f"{lower}/{a}",
                    f"{upper}/{b}",
                    sep="\t",
                )
                if j == i - 1 and name in ("H6851", "H7005"):
                    check(upper * 100 < 2 * b, name)
                    print(
                        name,
                        "原框中 <128 的相对坐标",
                        [(u, v) for v in range(h) for u in range(w) if box.getpixel((u, v)) < 128],
                    )
                if j == i - 1 and name in ("H6848", "H6996", "H7007", "H7008"):
                    check(lower * 100 > 18 * a, name)
                if j == i:
                    check(lower * 100 > 44 * a, name)


def text_span(a):
    """Projection into the PDF text layer. A, B, C and G are graphic inserts."""
    core = a.x + a.m + ("戎" if a.r == "1" else "") + a.d + a.y
    for old, new in [
        ("其+G", "其"),
        ("?", ""),
        ("…", "……"),
        ("0", ""),
        ("1", "眔"),
        ("[", "［"),
        ("]", "］"),
        ("A", ""),
        ("B", ""),
        ("C", ""),
    ]:
        core = core.replace(old, new)
    return core


def drawings(page, targets):
    """Extract local paths, transforms and image names for selected MCIDs."""
    depth = 0
    for args, op in page.get_contents().operations:
        if depth == 0:
            if op != b"BDC" or args[0] != "/Figure" or args[1].get("/MCID") not in targets:
                continue
            number = int(args[1]["/MCID"])
            ops, origin = [], None
        if op in (b"BDC", b"BMC"):
            depth += 1
        elif op == b"EMC":
            depth -= 1
            if depth == 0:
                yield number, tuple(ops)
        elif op == b"Do":
            ops.append((op, str(args[0])))
        elif op in (b"m", b"l", b"c", b"v", b"y", b"h", b"f", b"cm"):
            values = tuple(Decimal(str(v)) for v in args)
            if op == b"cm":
                # For 19/20/22/23 each page transform is followed by a local
                # translation. The other selected figures use only page transforms.
                if origin is None:
                    origin = values
                if values[:4] == origin[:4]:
                    values = values[:4] + (values[4] - origin[4], values[5] - origin[5])
            ops.append((op, values))


def check_pdf(path, rows):
    from pypdf import PdfReader

    check(hashlib.sha256(path.read_bytes()).hexdigest() == PDF_HASH, "PDF 版本不同")
    pdf = PdfReader(path)
    text = {i: "".join(pdf.pages[i - 1].extract_text().split()) for i in (5, 6, 15, 16, 27, 28, 30)}
    # Require each projected span before its catalogue number in the table.
    by_id = {a.id: a for a in rows}
    for a in rows:
        if a.id == "13a":
            continue
        if a.id == "13b":
            tag = "《合》6995+《合》6996"
        else:
            tag = ("《合》" if a.id.startswith("H") else "《英》") + a.id[1:]
        core = text_span(a)
        if a.id == "H6997":
            core += "。二［月］"
        if a.id == "13b":
            core = text_span(by_id["13a"]) + "。" + core
        check(core + "。（" + tag + "）" in text[27], f"p.193 {a.id}")
    # Now match the numbered examples independently of their position on p.193.
    source = text[5] + text[6]
    for a in change(rows, BODY):
        tag = f"（{a.ex}）"
        check(source.count(tag) == 1, tag)
        first = source.split(tag)[1].split("。")[0]
        check(first.endswith(text_span(a)), f"pp.171–172 {a.id}")
    check("（9）「其戎眔」" in text[30], "p.196 例9")
    for i in (15, 28):
        check("召方立，隹戎于西。（《屯》1049）" in text[i], f"p.{166 + i}")
    check("《合補》6309「……戎于……」" in text[16], "p.182")
    print("表五与正文例号所对文本层核对通过（图形另核）")
    table = dict(drawings(pdf.pages[26], {3108, 3110, 3114, 3116}))
    outlines = [[v for v in table[i] if v[0] != b"cm"] for i in (3108, 3114)]
    check(outlines[0] == outlines[1] and len(outlines[0]) == 176, "表五 A 字图")
    check(table[3110] == table[3116] and (b"Do", "/Im1") in table[3110], "表五 B 字图")
    print("p.193 6848/6849 左端路径相同（176 条），右端均引用 /Im1")
    ids = (658, 661, 665, 668, 686, 689)
    figs = dict(drawings(pdf.pages[5], ids))
    for i in ids:
        print("p.172 MCID", i, "绘图指令数", sum(op != b"cm" for op, _ in figs[i]))
    check(all(figs[i] == figs[658] for i in (661, 665, 668)), "例19/20/22/23")
    # The two controls share the same paths but have slightly different placement.
    paths = {i: [p for p in ops if p[0] != b"cm"] for i, ops in figs.items()}
    check(len(paths[658]) == 96 and paths[686] == paths[689] != paths[658], "例31a/b")
    print("路径及相对变换 658 = 661 = 665 = 668，路径与 686、689 不同")


BODY = {"H6849": {"d": "1"}, "E192": {"r": "1"}}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pdf", type=Path, help="可选，张宇卫 2022 原刊 PDF")
    parser.add_argument("--data", type=Path, help="可选，OBIMD data.json")
    parser.add_argument(
        "--pictures", type=Path, help="可选，picture.py 保存七张拓片的目录，需 --data"
    )
    args = parser.parse_args()
    if args.pictures and not args.data:
        parser.error("--pictures 需同时提供 --data")
    with (HERE / "table.tsv").open(encoding="utf-8") as f:
        rows = [Row(**r) for r in csv.DictReader(f, delimiter="\t")]
    by_id = {r.id: r for r in rows}
    check(len(rows) == len(by_id) == 15, "表行数或编号")
    check_corpus(by_id)
    print("有无眔与分栏不合（不计括号）", [r.id for r in rows if r.col != r.d.strip("[]")])
    print("不补字可比", [r.id for r in rows if r.complete()])
    left = [r.id for r in rows if r.col == "1" and {r.x, r.y.strip("[]")} == {"羴", "沚"}]
    labels = {"E618" if i == "H39941" else i for i in left}
    joined = {"E618" if i == "E192" else i for i in labels}
    print("羴、沚左栏：列次／合并异号／再依李文缀合分组", len(left), len(labels), len(joined))
    # A positive control for a pure 不/弗 contrast, then two exclusions.
    a = by_id["H7001"]
    b = replace(a, id="test", m="弗")
    check(compare([a, b]) == ([], ["H7001/test"], []), "不/弗")
    check(not any(compare([a, replace(b, x=a.y, y=a.x)])), "方向")
    check(not any(compare([replace(a, m="□"), replace(b, m="□", d="0")])), "缺字")
    print("表五同向且仅换其／弗", compare(rows, markers=("其", "弗"))[1])
    print("情形\t可比/行数\t仅眔\t仅不弗\t两处都变")
    report("表五照排", rows)
    base = change(rows, BODY)
    report("依例9、30", base)
    report("依2019年6849", change(base, {"H6849": {"m": "□"}}))
    report("不取6849", [r for r in base if r.id != "H6849"])
    report("不取6998", [r for r in base if r.id != "H6998"])
    report("只看两端对调", base, reverse=True)
    report("不取整组例13", [r for r in base if r.id not in {"13a", "13b"}])
    for k, edits in [
        ("7000两括号", {"H7000": {"m": "不", "y": "羴"}}),
        ("6851补其", {"H6851": {"m": "其"}}),
        ("7004取眔", {"H7004": {"d": "1"}}),
        ("7005补其", {"H7005": {"m": "其"}}),
        ("7004和7005", {"H7004": {"d": "1"}, "H7005": {"m": "其"}}),
    ]:
        report("假设 " + k, change(base, edits))
    if args.data:
        groups = check_data(args.data)
        if args.pictures:
            check_pictures(args.pictures, groups)
    if args.pdf:
        check_pdf(args.pdf, rows)


if __name__ == "__main__":
    main()
