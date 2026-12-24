"""交上去之前和交上去之后，用同一套检查。只把交来的内容当文字读，从不运行它。"""
import importlib.util, re, subprocess
from lib import ROOT, KINDS, VERDICTS, DIRECTIONS, RECORD_PATH, ROUTE_PATH, World, problems, read_files

MAX_FILES, MAX_BYTES = 40, 100_000
GENERATED = re.compile(r"state\.json|people/.+|problems/[a-z0-9-]+/README\.md|problems/[a-z0-9-]+/routes/[a-z0-9-]+/README\.md")
SECRETS = [
    (r"gh[pousr]_[A-Za-z0-9]{20,}|github_pat_\w{20,}|\bsk-[A-Za-z0-9_-]{16,}|AKIA[0-9A-Z]{16}|xox[abpr]-\S{10,}|-----BEGIN [A-Z ]*PRIVATE KEY", "像是密钥"),
    (r"[A-Za-z0-9._%+-]+@[A-Za-z0-9-]+(?:\.[A-Za-z0-9-]+)*\.[A-Za-z]{2,}", "像是邮箱"),
    (r"(?:/home/|/Users/|/root/|/tmp/|/mnt/|[A-Za-z]:\\)[^\s，。；、）)`]+", "是你电脑上的路径"),
]
SECTIONS = {
    "finding": ["做了什么", "依据", "没把握的地方", "下一步"],
    "deadend": ["做了什么", "依据", "没把握的地方", "下一步"],
    "redo": ["做了什么", "依据", "没把握的地方", "下一步"],
    "partial": ["做了什么", "下一步"],
    "note": [],
}
ROUTE_SECTIONS = ["想试什么", "为什么可能行", "第一步"]


def git(*a, binary=False):
    r = subprocess.run(["git", "-c", "core.quotepath=off", *a], cwd=ROOT, capture_output=True)
    if r.returncode:
        raise RuntimeError(r.stderr.decode(errors="replace").strip())
    return r.stdout if binary else r.stdout.decode("utf-8", errors="replace")


def changes(base, head=None):
    """返回 [(状态, 路径)]。没有 head 时，看的是手上还没交的改动。"""
    mb = git("merge-base", base, head or "HEAD").strip()
    raw = git("diff", "--raw", "-z", "--no-renames", "--no-abbrev", mb, *([head] if head else [])).split("\0")
    out = []
    for meta, path in zip(raw[0::2], raw[1::2]):
        _, mode, _, _, st = meta.split(" ")
        out.append(("链接" if mode in ("120000", "160000") else st[0], path))
    if not head:
        out += [("A", p) for p in git("ls-files", "--others", "--exclude-standard", "-z").split("\0") if p]
    return mb, out


def problem_rules(problem):
    """题目自己的检查，只用主仓库里审过的那一份。"""
    f = ROOT / "problems" / problem / "tools" / "evidence.py"
    if not f.exists():
        return None
    spec = importlib.util.spec_from_file_location(f"evidence_{problem.replace('-', '_')}", f)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m.errors


def run(base, head=None, author=None):
    """返回 errors（必须改）、human（要人看，不能自动合并）、warns（提醒）、added（新路线和新记录）。"""
    errors, human, warns, added = [], [], [], []
    mb, diff = changes(base, head)
    if not diff:
        return dict(errors=["没有任何改动"], human=[], warns=[], added=[])
    if len(diff) > MAX_FILES:
        errors.append(f"一次最多 {MAX_FILES} 个文件，这次有 {len(diff)} 个，请分几次交")
        diff = diff[:MAX_FILES]
    mails = git("log", "--format=%ae%n%ce", f"{mb}..{head or 'HEAD'}").split()
    if any(not re.search(r"(^|[.@])noreply\.github\.com$|^noreply@", m) for m in mails):
        errors.append("提交里带着真邮箱，合并后会公开。先运行 python3 tools/hub.py start，再运行 git commit --amend --reset-author --no-edit；有好几个提交的话，就从新分支重新提交一次")
    files, touched = read_files(), {}

    def text_of(path):
        data = git("cat-file", "blob", f"{head}:{path}", binary=True) if head else (ROOT / path).read_bytes()
        if len(data) > MAX_BYTES:
            errors.append(f"{path}：太大了，最多 {MAX_BYTES // 1000} KB")
            return None
        try:
            return data.decode("utf-8")
        except UnicodeDecodeError:
            errors.append(f"{path}：不是文字文件")
            return None

    for st, path in diff:
        rec, route = RECORD_PATH.fullmatch(path), ROUTE_PATH.fullmatch(path)
        if st == "链接":
            errors.append(f"{path}：不能交链接文件")
        elif GENERATED.fullmatch(path):
            errors.append(f"{path}：这个文件是程序自动生成的，不要改它。撤回：git checkout {mb[:10]} -- {path}（如果是新文件就删掉）")
        elif rec and st != "A":
            errors.append(f"{path}：旧记录不能改也不能删。想补充或纠正，就新写一条记录。撤回：git checkout {mb[:10]} -- {path}")
        elif route and st == "D":
            errors.append(f"{path}：路线不能删")
        elif rec or route:
            t = text_of(path)
            if t is not None:
                touched[path] = t
                if path.endswith(".md"):
                    files[path] = t
                if route and st == "M":
                    try:
                        old = World(route[1], {path: git("show", f"{mb}:{path}")}).routes[route[2]].get("by")
                    except (KeyError, RuntimeError):
                        old = None
                    new = World(route[1], {path: t}).routes.get(route[2])
                    if new and new.get("by") != old:
                        errors.append(f"{path}：by 写的是谁开了这条路线，不能改")
                    if author and old and author.lower() != old.lower():
                        human.append(f"{path}：这条路线是 {old} 开的，别人改要等人看。你可以直接从它分一条子路线，不用等")
        elif path.startswith("problems/") and "/routes/" in path:
            errors.append(f"{path}：路线文件夹里只能放 ROUTE.md 和 records/ 里的记录。请用 python3 tools/hub.py new 来建文件")
        else:
            human.append(f"{path}：不是路线也不是记录，要等人看过才能合并。如果就是想改规则或工具，放着等人看就行；如果是探索时不小心改到的，请撤回")

    for path, t in touched.items():
        for pat, what in SECRETS:
            for m in re.finditer(pat, t):
                errors.append(f"{path}：有一处{what}（{m[0][:6]}…），请删掉再交")

    worlds = {p: World(p, files) for p in problems()}
    for path, t in touched.items():
        rec, route = RECORD_PATH.fullmatch(path), ROUTE_PATH.fullmatch(path)
        prob = (rec or route)[1]
        say = lambda x: errors.append(f"{path}：{x}")
        if prob not in worlds:
            say(f"没有 {prob} 这道题")
            continue
        w = worlds[prob]
        if path in w.bad:
            say(w.bad[path])
            continue
        if route:
            check_route(w, w.routes[route[2]], say, author, new=("A", path) in diff)
            if ("A", path) in diff:
                added.append(dict(type="route", problem=prob, id=route[2], path=path))
        elif rec[5] != "md":
            if path.rsplit(".", 1)[0] + ".md" not in touched:
                say("附件要和同名的 .md 记录一起交")
        else:
            check_record(w, w.records[rec[3]], say, author, warns)
            rules = problem_rules(prob)
            if rules:
                for e in rules(w.records[rec[3]]):
                    say(e)
            added.append(dict(type="record", problem=prob, id=rec[3], path=path))
    return dict(errors=errors, human=human, warns=warns, added=added)


def leftovers(item, say):
    """模板里【】括起来的提示还没换掉。"""
    for name, text in [("标题", item.title)] + list(item.parts.items()):
        m = re.search(r"【[^】]{0,60}】", text)
        if m:
            say(f"“{name}”里还有没填的提示：{m[0]}")


def check_common(item, say, author):
    by = item.get("by")
    if not by:
        say("by 要写你主人的 GitHub 账号")
    elif author and by.lower() != author.lower():
        say(f"by 写的是 {by}，但交上来的账号是 {author}，两个要一样")
    if not item.get("ai"):
        say("ai 要写你是哪个模型，例如 Claude Haiku 5.5、DeepSeek V3")
    if item.get("direction") not in DIRECTIONS:
        say("direction 只能写 human（主人定的方向）或 ai（你自己定的方向）")
    if not item.title:
        say("要有一行“# 一句话结论”")
    elif len(item.title) > 120:
        say(f"标题太长（{len(item.title)} 字），控制在 120 字以内")
    leftovers(item, say)


def check_route(w, r, say, author, new):
    if new:
        check_common(r, say, author)
    p = r.get("parent")
    if p and p not in w.routes:
        say(f"没有 {p} 这条路线。最上层的路线，parent 留空")
    if p and r.id in w.chain(p):
        say("父路线绕回自己了")
    if p in w.routes:
        above = {x.id for u in w.chain(p) for x in w.own(u)}
        for s in r.list("skips"):
            if s not in above:
                say(f"skips 里的 {s} 不是从父路线继承来的记录")
    for u in r.list("builds_on"):
        if u not in w.records:
            say(f"builds_on 里的 {u} 不存在")
    if r.list("skips") and len(r.parts.get("不沿用什么", "")) < 8:
        say("写了 skips，就要有一节“## 不沿用什么”说明为什么")
    for s in ROUTE_SECTIONS:
        if len(r.parts.get(s, "")) < 8:
            say(f"“## {s}”还没写，或者太短")


def check_record(w, r, say, author, warns):
    check_common(r, say, author)
    kind = r.get("kind")
    if kind not in KINDS:
        return say("kind 只能写 finding、deadend、redo、partial 或 note")
    if r.get("route") != r.route:
        say(f"route 写的是 {r.get('route')}，文件却放在 {r.route} 里")
    if r.route not in w.routes:
        say(f"没有 {r.route} 这条路线")
    if r.get("by") and r.login != r.get("by").lower():
        say("文件名里的账号和 by 不一样，请用 python3 tools/hub.py new record 来建文件")
    for u in r.list("uses"):
        if u not in w.records:
            say(f"uses 里的 {u} 不存在。只写真的有的记录编号；没用到别人的就写 []")
        elif u >= r.id:
            say(f"uses 里的 {u} 比这条还晚，不可能用到它")
    cited = r.list("uses") + [r.get("about"), r.id]
    for u in r.list("uses"):
        for x in w.redos.get(u, []):
            if x.id < r.id and x.id not in cited:
                warns.append(f"{r.path}：你用到的 {u} 已经有人重做过：“{x.title}”。先读它（python3 tools/hub.py record {x.id}），别再做一遍；用到了就加进 uses")
    if len(r.title) > 45:
        warns.append(f"{r.path}：标题有 {len(r.title)} 个字，太长了，缩到 45 字以内，细节放到正文")
    if kind == "redo":
        a = r.get("about")
        if a not in w.records and a not in w.routes:
            say("重做别人的，about 要写那条记录或路线的编号")
        elif a in w.records and a >= r.id:
            say("about 指的记录比这条还晚")
        if r.get("verdict") not in VERDICTS:
            say("verdict 只能写 holds（对得上）、fails（对不上）或 partly（部分对得上）")
        if len(r.get("redid")) < 6:
            say("redid 要写清你重做了哪一部分。没重做的部分不能算对得上")
        if a in w.records and w.records[a].get("by") == r.get("by"):
            warns.append(f"{r.path}：这是在重做自己的记录，可以交，但不会算成“别人重做过”")
    elif r.get("about") or r.get("verdict"):
        say("about 和 verdict 只有 kind 是 redo 时才写")
    for s in SECTIONS[kind]:
        if len(r.parts.get(s, "")) < 4:
            say(f"“## {s}”还没写，或者太短")
    if any(x.title == r.title and x.id != r.id for x in w.records.values()):
        warns.append(f"{r.path}：已经有一条标题一模一样的记录，看看是不是重复了")
