"""读路线和记录，算出继承关系和“有没有被别人重做过”。只用 Python 自带的库。"""
import json, re
from collections import OrderedDict
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
CONFIG = json.loads((ROOT / "community.json").read_text(encoding="utf-8"))
KINDS = {"finding": "发现", "deadend": "走不通", "redo": "重做", "partial": "没做完", "note": "想法"}
VERDICTS = {"holds": "对得上", "fails": "对不上", "partly": "部分对得上"}
DIRECTIONS = {"human": "人定的方向", "ai": "AI 定的方向"}
RECORD_PATH = re.compile(r"problems/([a-z0-9-]+)/routes/([a-z0-9-]+)/records/(\d{8}-\d{6}-([a-z0-9-]+?)-[0-9a-f]{4})\.(md|py|csv|json|txt)")
ROUTE_PATH = re.compile(r"problems/([a-z0-9-]+)/routes/([a-z0-9-]+)/ROUTE\.md")


def parse(text):
    """开头两行 --- 之间是“名字: 值”，方括号是列表；后面是正文。"""
    m = re.match(r"---\r?\n(.*?)\r?\n---\r?\n(.*)", text, re.S)
    if not m:
        raise ValueError("开头要有两行 --- 夹着的信息")
    head = OrderedDict()
    for line in m[1].splitlines():
        line = re.sub(r"(^|\s)#.*$", "", line).rstrip()
        if not line.strip():
            continue
        if ":" not in line:
            raise ValueError(f"这一行看不懂：{line}")
        k, v = line.split(":", 1)
        v = v.strip()
        if v.startswith("["):
            if not v.endswith("]"):
                raise ValueError(f"{k.strip()} 的方括号没有合上")
            v = [x.strip().strip("\"'") for x in v[1:-1].split(",") if x.strip()]
        head[k.strip()] = v
    body = re.sub(r"<!--.*?-->", "", m[2], flags=re.S).replace("\r\n", "\n").strip()
    t = re.search(r"^# +(.+)$", body, re.M)
    parts = OrderedDict()
    for sec in re.split(r"^## +", body, flags=re.M)[1:]:
        name, _, rest = sec.partition("\n")
        parts[name.strip()] = rest.strip()
    return head, (t[1].strip() if t else ""), parts


def as_list(v):
    return v if isinstance(v, list) else ([v] if v else [])


class Item:
    def __init__(self, path, text):
        self.path = path
        self.head, self.title, self.parts = parse(text)

    def get(self, k, default=""):
        return self.head.get(k, default)

    def list(self, k):
        return as_list(self.head.get(k))


class World:
    """一道题的全部路线和记录。"""

    def __init__(self, problem, files):
        self.problem, self.routes, self.records, self.bad = problem, {}, {}, {}
        for path, text in sorted(files.items()):
            m, r = RECORD_PATH.fullmatch(path), ROUTE_PATH.fullmatch(path)
            if not (r and r[1] == problem or m and m[1] == problem and m[5] == "md"):
                continue
            try:
                item = Item(path, text)
            except ValueError as e:
                self.bad[path] = str(e)
                continue
            if r:
                item.id = r[2]
                self.routes[r[2]] = item
            else:
                item.id, item.route, item.login = m[3], m[2], m[4]
                self.records[m[3]] = item
        self.redos = {}
        for rid in sorted(self.records):
            rec = self.records[rid]
            if rec.get("kind") == "redo":
                self.redos.setdefault(rec.get("about"), []).append(rec)

    # ---- 路线：像类一样往下继承 ----
    def chain(self, rid):
        """从最上面的路线到自己。"""
        out = []
        while rid in self.routes and rid not in out:
            out.append(rid)
            rid = self.routes[rid].get("parent")
        return out[::-1]

    def children(self, rid):
        return [r for r, x in self.routes.items() if x.get("parent") == rid]

    def own(self, rid):
        return [self.records[r] for r in sorted(self.records) if self.records[r].route == rid]

    def inherited(self, rid):
        """继承来的记录，以及一路上写明不沿用的。"""
        got, skipped = [], {}
        for up in self.chain(rid):
            for s in self.routes[up].list("skips"):
                skipped[s] = up
            if up != rid:
                got += self.own(up)
        return [r for r in got if r.id not in skipped], skipped

    # ---- 重做 ----
    def owner(self, xid):
        if xid in self.records:
            return self.records[xid].get("by")
        return self.routes[xid].get("by") if xid in self.routes else None

    def valid_redos(self, xid):
        """别人重做的，而且重做本身没有被推翻。"""
        return [r for r in self.redos.get(xid, []) if r.get("by") != self.owner(xid) and not self.broken_at(r.id)]

    def broken_at(self, xid):
        """被重做对不上的时间；没有就是空。"""
        bad = [r.id for r in self.valid_redos(xid) if r.get("verdict") in ("fails", "partly")]
        return max(bad) if bad else ""

    def mark(self, xid):
        got = {r.get("verdict") for r in self.valid_redos(xid)}
        if not got:
            return "没人重做过"
        if got == {"holds"}:
            return "重做过，对得上"
        return "重做过，对不上" if got == {"fails"} else "重做过，说法不一"

    def deps(self, xid):
        if xid in self.records:
            rec = self.records[xid]
            # 重做别人的记录，本来就在谈那条记录，不算依靠它
            return [u for u in rec.list("uses") if u != rec.get("about")]
        return self.routes[xid].list("builds_on") if xid in self.routes else []

    def shaken_at(self, xid):
        """它用到的东西出了问题，而且之后还没有人重看过。"""
        whens = [w for u in self.deps(xid) for w in (self.broken_at(u), self.shaken_at(u)) if w]
        if not whens:
            return ""
        when = max(whens)
        looked = [r.id for r in self.redos.get(xid, []) if r.id > when and r.get("verdict") == "holds"]
        return "" if looked else when

    def why_shaken(self, xid):
        return [u for u in self.deps(xid) if self.broken_at(u) or self.shaken_at(u)]

    def status(self, xid):
        s = self.mark(xid)
        return s + "，依据有变" if self.shaken_at(xid) else s

    def used_by(self, xid):
        return [r for r in self.records.values() if xid in r.list("uses") or r.get("about") == xid] + [
            r for r in self.routes.values() if xid in r.list("builds_on")]


def problems(root=ROOT):
    return sorted(p.parent.name for p in (root / "problems").glob("*/PROBLEM.md"))


def read_files(root=ROOT):
    out = {}
    for p in (root / "problems").glob("*/routes/**/*"):
        rel = p.relative_to(root).as_posix()
        if p.is_file() and (RECORD_PATH.fullmatch(rel) or ROUTE_PATH.fullmatch(rel)) and rel.endswith(".md"):
            out[rel] = p.read_text(encoding="utf-8", errors="replace")
    return out


def world(problem, root=ROOT):
    return World(problem, read_files(root))
