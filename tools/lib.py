"""读条目，算出上下级、谁用到谁、有没有被别人重做过。只用 Python 自带的库。

社区里只有一种东西：条目，每条一个文件 problems/题目/entries/编号.md。
条目之间只有三种关系：from（往下分）、uses（用到）、about + result（回应）。
"""
import json, re
from collections import OrderedDict
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
CONFIG = json.loads((ROOT / "community.json").read_text(encoding="utf-8"))
RESULTS = {"holds": "对得上", "fails": "对不上", "partly": "部分对得上", "replaces": "改为这条"}
DECIDED = {"human": "人定的方向", "ai": "AI 定的方向"}
ENTRY_PATH = re.compile(r"problems/([a-z0-9-]+)/entries/([a-z0-9][a-z0-9-]{1,90})\.md")
STAMPED = re.compile(r"(\d{8}-\d{6})-([a-z0-9-]+?)-[0-9a-f]{4}")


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


class Entry:
    def __init__(self, path, text):
        m = ENTRY_PATH.fullmatch(path)
        self.path, self.problem, self.id = path, m[1], m[2]
        self.head, self.title, self.parts = parse(text)
        s = STAMPED.fullmatch(self.id)
        self.login = s[2] if s else ""  # 编号里带的账号；自己起名的编号没有
        self.at = s[1] if s else self.get("at")

    def get(self, k, default=""):
        """单个值。写成列表也只当文字，免得别处出错。"""
        v = self.head.get(k, default)
        return ",".join(v) if isinstance(v, list) else v

    def list(self, k):
        v = self.head.get(k)
        return v if isinstance(v, list) else ([v] if v else [])

    @property
    def claim(self):
        """有依据的是说法；没有依据、只写了缺口的是问题。"""
        return bool(self.parts.get("依据"))

    @property
    def gap(self):
        return self.parts.get("缺口", "")


class World:
    """全部条目。编号在整个社区里不重复，所以可以跨题目引用。"""

    def __init__(self, files):
        self.entries, self.bad, self.twice = {}, {}, []
        for path, text in sorted(files.items()):
            if not ENTRY_PATH.fullmatch(path):
                continue
            try:
                e = Entry(path, text)
            except ValueError as err:
                self.bad[path] = str(err)
                continue
            if e.id in self.entries:
                self.twice.append(path)
                continue
            self.entries[e.id] = e
        self.kids, self.replies, self.users = {}, {}, {}
        for e in sorted(self.entries.values(), key=lambda e: (e.at, e.id)):
            self.kids.setdefault(e.get("from"), []).append(e)
            if e.get("about"):
                self.replies.setdefault(e.get("about"), []).append(e)
            for u in self.deps(e.id):
                self.users.setdefault(u, []).append(e)

    # ---- 往下分：像类一样继承 ----
    def chain(self, xid):
        """从最上面到自己。"""
        out = []
        while xid in self.entries and xid not in out:
            out.append(xid)
            xid = self.entries[xid].get("from")
        return out[::-1]

    def children(self, xid):
        return self.kids.get(xid, [])

    def under(self, xid):
        """自己和下面的全部。"""
        out, todo = [], [xid]
        while todo:
            x = todo.pop()
            if x in self.entries and x not in out:
                out.append(x)
                todo += [k.id for k in self.children(x)]
        return out

    def skipped(self, xid):
        return {s for u in self.chain(xid) for s in self.entries[u].list("skips")}

    def inherited(self, xid):
        """上面每一层已有的说法，去掉写明不沿用的。"""
        chain, skip = self.chain(xid), self.skipped(xid)
        got = [self.entries[u] for u in chain[:-1] if self.entries[u].claim]
        got += [k for u in chain[:-1] for k in self.children(u) if k.claim and k.id not in chain]
        return [e for e in got if e.id not in skip]

    def rules(self, xid):
        """从上到下每一层的约定，都要照着做。"""
        return [(u, self.entries[u].parts["约定"]) for u in self.chain(xid) if self.entries[u].parts.get("约定")]

    def checks(self, xid):
        """上面每一层指定的检查程序。"""
        return list(dict.fromkeys((self.entries[u].problem, self.entries[u].get("check")) for u in self.chain(xid) if self.entries[u].get("check")))

    # ---- 回应 ----
    def may_replace(self, xid, login):
        e = self.entries.get(xid)
        return bool(e) and login.lower() in [x.lower() for x in [e.get("by"), *e.list("handover")]]

    def latest(self, xid):
        """原作者改过的话，现在算数的是哪一条。"""
        seen = set()
        while xid not in seen:
            seen.add(xid)
            new = [r for r in self.replies.get(xid, []) if r.get("result") == "replaces" and self.may_replace(xid, r.get("by"))]
            if not new:
                break
            xid = new[-1].id
        return xid

    def valid_replies(self, xid):
        """算数的回应：回应本身没有被推翻。自己说自己对得上不算，自己承认不对、补上自己提的问题都算。"""
        e = self.entries.get(xid)
        return [r for r in self.replies.get(xid, []) if r.get("result") in ("holds", "fails", "partly")
                and (r.get("by").lower() != (e.get("by").lower() if e else "") or r.get("result") != "holds" or e and not e.claim) and not self.broken_at(r.id)]

    def broken_at(self, xid):
        """被对不上的回应动摇的时间；没有就是空。"""
        if xid not in self.entries or not self.entries[xid].claim:
            return ""
        return max([r.at for r in self.valid_replies(xid) if r.get("result") in ("fails", "partly")], default="")

    def mark(self, xid):
        e = self.entries[xid]
        got = {r.get("result") for r in self.valid_replies(xid)}
        if not e.claim:
            if "holds" in got:
                return "补上了"
            return "有人在补" if self.children(xid) or got else "没人补"
        if not got:
            return "没人重做过"
        if got == {"holds"}:
            return "重做过，对得上"
        return "重做过，对不上" if got == {"fails"} else "重做过，说法不一"

    # ---- 用到：出了问题往下传 ----
    def deps(self, xid):
        e = self.entries.get(xid)
        # 回应别人的条目，本来就在谈那一条，不算靠它成立
        return [u for u in e.list("uses") if u != e.get("about")] if e else []

    def shaken_at(self, xid, seen=()):
        """它用到的东西出了问题，而且之后还没有人重看过。"""
        if xid in seen:
            return ""
        # 回应的那一条出了问题正是它指出来的，不能反过来动摇它
        seen = (*seen, xid, self.entries[xid].get("about") if xid in self.entries else "")
        when = max([t for u in self.deps(xid) if u not in seen for t in (self.broken_at(u), self.shaken_at(u, seen)) if t], default="")
        looked = [r for r in self.replies.get(xid, []) if r.at > when and r.get("result") in ("holds", "fails", "partly") and not self.broken_at(r.id)]
        return "" if looked else when

    def why_shaken(self, xid):
        seen = (xid, self.entries[xid].get("about"))
        return [u for u in self.deps(xid) if self.broken_at(u) or self.shaken_at(u, seen)]

    def unchecked(self, xid):
        """它靠的说法里（一层层往下找），还没人重做过的有哪些。"""
        out, todo = [], self.deps(xid)
        while todo:
            u = todo.pop(0)
            if u in self.entries and u not in out and u != xid:
                out.append(u)
                todo += self.deps(u)
        return [u for u in out if self.entries[u].claim and self.mark(u) == "没人重做过"]

    def leaning(self, xid):
        """直接或间接靠着它的别人的条目，有多少条。"""
        out, todo = set(), [xid]
        while todo:
            for e in self.users.get(todo.pop(), []):
                if e.id not in out and e.id != xid:
                    out.add(e.id)
                    todo.append(e.id)
        return len([x for x in out if self.entries[x].get("by") != self.entries[xid].get("by")])

    def status(self, xid):
        if self.latest(xid) != xid:
            return "作者有新版"
        return self.mark(xid) + ("，依据有变" if self.shaken_at(xid) else "")

    def closed(self, xid, today):
        """自己或上面哪一层截止了。"""
        return next((self.entries[u].get("until") for u in self.chain(xid) if self.entries[u].get("until") and self.entries[u].get("until") < today), "")

    def place(self, target, how):
        """新条目挂在哪里：how 是 from（接着往下）或 about（回应）。返回 (from, uses)。"""
        t = self.entries[target]
        if how == "about":
            return (t.id if not t.claim or not t.get("from") else t.get("from")), []
        return t.id, ([t.id] if t.claim else [])


def problems(root=ROOT):
    return sorted(p.parent.parent.name for p in (root / "problems").glob("*/entries/*.md") if p.stem == p.parent.parent.name)


def read_files(root=ROOT):
    out = {}
    for p in (root / "problems").glob("*/entries/*.md"):
        rel = p.relative_to(root).as_posix()
        if p.is_file() and ENTRY_PATH.fullmatch(rel):
            out[rel] = p.read_text(encoding="utf-8", errors="replace")
    return out


def world(root=ROOT):
    return World(read_files(root))
