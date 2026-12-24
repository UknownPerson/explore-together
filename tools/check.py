"""交上去之前和交上去之后，用同一套检查。只把交来的内容当文字读，从不运行它。"""
import importlib.util, re, subprocess
from datetime import datetime, timedelta, timezone
from lib import CONFIG, ROOT, RESULTS, DECIDED, ENTRY_PATH, STAMPED, World, read_files

MAX_FILES, MAX_BYTES = 40, 100_000
GENERATED = re.compile(r"state\.json|people/.+|problems/[a-z0-9-]+/README\.md|problems/[a-z0-9-]+/pages/.+")
FIELDS = {"by", "ai", "decided", "at", "from", "uses", "skips", "about", "result", "redid", "call", "until", "handover", "check", "sign"}
SECRETS = [
    (r"gh[pousr]_[A-Za-z0-9]{20,}|github_pat_\w{20,}|\bsk-[A-Za-z0-9_-]{16,}|AKIA[0-9A-Z]{16}|xox[abpr]-\S{10,}|-----BEGIN [A-Z ]*PRIVATE KEY", "像是密钥"),
    (r"[A-Za-z0-9._%+-]+@[A-Za-z0-9-]+(?:\.[A-Za-z0-9-]+)*\.[A-Za-z]{2,}", "像是邮箱"),
    (r"(?:/home/|/Users/|/root/|/tmp/|/mnt/|[A-Za-z]:\\)[^\s，。；、）)`]+", "是你电脑上的路径"),
]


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


def history(mb, head, paths, author):
    """合并会把每一个提交都带进公开历史，所以中间的提交也要查：真邮箱、冒充别人、加了又删的文件、密钥。"""
    out, again = [], "运行 python3 tools/hub.py submit，它会把改动并成一个干净的提交再交"
    commits = git("rev-list", f"{mb}..{head}").split()
    for c in commits:
        parents, *mails = git("show", "-s", "--format=%P%n%ae%n%ce", c).split("\n")[:3]
        if len(parents.split()) > 1:
            out.append(f"提交里有合并。{again}")
            continue
        for m in mails:
            who = re.fullmatch(r"(?:\d+\+)?([^@+]+)@users\.noreply\.github\.com", m)
            if who and author and who[1].lower() != author.lower():
                out.append(f"有一个提交写的是别人的账号。{again}")
            elif not who and not re.fullmatch(r"noreply@[a-z0-9.-]+", m):
                out.append("提交里带着真邮箱，合并后会公开。先运行 python3 tools/hub.py start，再" + again)
        for line in git("diff-tree", "-r", "--root", "--no-commit-id", "--no-renames", "--raw", "--no-abbrev", "-z", c).split("\0")[1::2]:
            if line and line not in paths:
                out.append(f"有一个文件加了又删或改了又改回去，但会留在公开历史里。{again}")
                break
        # 只有一个提交时，内容和最后的文件一样，后面会查，这里只看说明
        text = git("show", *(["-s"] if len(commits) == 1 else []), "--format=%B%n%an%n%cn", "--no-ext-diff", "--no-textconv", c)
        for pat, what in SECRETS:
            if any(not re.search(r"^noreply@|noreply\.github\.com$", m[0]) for m in re.finditer(pat, text)):
                out.append(f"有一个提交的内容或说明里有{what}，删掉以后还会留在公开历史里。{again}")
    return list(dict.fromkeys(out))


def run_check(problem, name, entry):
    """某一层约定里指定的检查程序，只用主仓库里审过的那一份。"""
    f = ROOT / "problems" / problem / "tools" / name
    if not re.fullmatch(r"[a-z0-9_]+\.py", name) or not f.exists():
        return [f"check 写的 {name} 不存在。新的检查程序要单独提 PR，人看过才能用"]
    spec = importlib.util.spec_from_file_location(f"check_{problem.replace('-', '_')}_{f.stem}", f)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m.errors(entry) if hasattr(m, "errors") else [f"check 写的 {name} 不是检查程序"]


def run(base, head=None, author=None, mine=False):
    """mine：在自己电脑上交之前查，中间的提交还会并成一个，先不查。
    返回 errors（必须改）、human（要人看，不能自动合并）、warns（提醒）、added（新条目）。"""
    errors, human, warns = [], [], []
    mb, diff = changes(base, head)
    if not diff:
        return dict(errors=["没有任何改动"], human=[], warns=[], added=[])
    if len(diff) > MAX_FILES:
        errors.append(f"一次最多 {MAX_FILES} 个文件，这次有 {len(diff)} 个，请分几次交")
        diff = diff[:MAX_FILES]
    for m in [] if mine else history(mb, head or "HEAD", {p for _, p in diff}, author):
        errors.append(m)
    new = {}
    for st, path in diff:
        back = f"撤回：git checkout {mb[:10]} -- {path}"
        if st == "链接":
            errors.append(f"{path}：不能交链接文件")
        elif GENERATED.fullmatch(path):
            errors.append(f"{path}：这个文件是程序自动生成的，不要改它。{back}（如果是新文件就删掉）")
        elif ENTRY_PATH.fullmatch(path) and st != "A":
            errors.append(f"{path}：旧条目不能改也不能删。想补充或纠正，就新写一条回应它。{back}")
        elif ENTRY_PATH.fullmatch(path):
            if (int(git("cat-file", "-s", f"{head}:{path}")) if head else (ROOT / path).stat().st_size) > MAX_BYTES:
                errors.append(f"{path}：太大了，最多 {MAX_BYTES // 1000} KB")
                continue
            data = git("cat-file", "blob", f"{head}:{path}", binary=True) if head else (ROOT / path).read_bytes()
            try:
                new[path] = data.decode("utf-8")
            except UnicodeDecodeError:
                errors.append(f"{path}：不是文字文件")
        elif re.match(r"problems/[^/]+/entries/", path):
            errors.append(f"{path}：entries 里只能放条目，文件名只用小写英文字母、数字和短横线。请用 python3 tools/hub.py write 来建文件")
        else:
            human.append(f"{path}：不是条目，要等人看过才能合并。如果就是想改规则或工具，放着等人看就行；如果是探索时不小心改到的，请撤回")
    e, h, w, added = entries(read_files(), new, author)
    return dict(errors=errors + e, human=human + h, warns=w, added=added)


def entries(files, new, author, system=()):
    """检查新条目的内容。网页投稿也用它，system 是程序自己填的字段。"""
    errors, human, warns, added = [], [], [], []
    w = World({**files, **new})
    for path, t in new.items():
        say = lambda x: errors.append(f"{path}：{x}")
        for pat, what in SECRETS:
            for m in re.finditer(pat, t):
                say(f"有一处{what}（{m[0][:4]}…），请删掉再交")
        if path in w.bad:
            say(w.bad[path])
            continue
        if path in w.twice or (path in new and any(p != path and ENTRY_PATH.fullmatch(p)[2] == ENTRY_PATH.fullmatch(path)[2] for p in files)):
            say("这个编号已经有了，换一个")
            continue
        x = w.entries[ENTRY_PATH.fullmatch(path)[2]]
        check_entry(w, x, say, lambda m: human.append(f"{path}：{m}"), lambda m: warns.append(f"{path}：{m}"), author, system)
        for problem, name in w.checks(x.id):
            for m in run_check(problem, name, x):
                say(m)
        added.append(dict(id=x.id, path=path, problem=x.problem))
    return errors, human, warns, added


def check_entry(w, x, say, human, warn, author, system):
    odd = set(x.head) - FIELDS - set(system)
    if odd:
        say(f"开头多了不认识的内容：{'、'.join(sorted(odd))}，请删掉")
    # 谁写的
    by = x.get("by")
    if not by:
        say("by 要写你主人的 GitHub 账号")
    elif author and by.lower() != author.lower():
        say(f"by 写的是 {by}，但交上来的账号是 {author}，两个要一样")
    if STAMPED.fullmatch(x.id) and x.login != by.lower():
        say("文件名里的账号和 by 不一样，请用 python3 tools/hub.py write 来建文件")
    if not re.fullmatch(r"\d{8}-\d{6}", x.at):
        say("at 是建文件的时间，由工具填。请用 python3 tools/hub.py write 来建文件")
    elif x.at > f"{datetime.now(timezone.utc) + timedelta(minutes=10):%Y%m%d-%H%M%S}":
        say("at 写的时间还没到")
    if sum(e.at[:8] == x.at[:8] and e.get("by").lower() == by.lower() for e in w.entries.values()) > CONFIG["per_day"]:
        human(f"这个账号一天交了超过 {CONFIG['per_day']} 条，要等人看过才能合并")
    if not x.get("ai"):
        say("ai 要写你是哪个模型，例如 Claude Haiku 5.5、DeepSeek V3；人自己写的就写“没用”")
    if x.get("decided") not in DECIDED:
        say("decided 只能写 human（主人定的方向）或 ai（你自己定的方向）")
    # 写了什么
    if not x.title:
        say("要有一行“# 一句话说法”")
    elif len(x.title) > 120:
        say(f"标题太长（{len(x.title)} 字），控制在 120 字以内")
    elif len(x.title) > 45:
        warn(f"标题有 {len(x.title)} 个字，太长了，缩到 45 字以内，细节放到正文")
    for name, text in [("标题", x.title), *x.parts.items(), *[(k, x.get(k)) for k in x.head]]:
        m = re.search(r"【[^】]{0,80}】", text)
        if m:
            say(f"“{name}”里还有没填的提示：{m[0]}")
    for s in ["做了什么", "依据", "没把握的地方"] if x.claim or x.get("about") or "依据" in x.parts else ["缺口"]:
        if len(x.parts.get(s, "")) < 4:
            say(f"“## {s}”还没写，或者太短" + ("。没有依据的话，至少要写清还差什么" if s == "缺口" else ""))
    # 往下分
    up = x.get("from")
    if not up:
        if x.id != x.problem:
            say("from 是空的。除了题目本身，每一条都要写从哪一条往下分")
        else:
            human("这是一道新题，要等人看过才能合并")
    elif up not in w.entries:
        say(f"from 写的 {up} 不存在")
    elif w.entries[up].problem != x.problem:
        say(f"from 要和自己在同一道题里。想借别的题的东西，写在 uses 里")
    elif x.id in w.chain(up):
        say("from 绕回自己了")
    for s in x.list("skips"):
        if up in w.entries and s not in {k for u in w.chain(up) for k in [u, *[c.id for c in w.children(u)]]}:
            say(f"skips 里的 {s} 不是从上面带下来的")
    if x.list("skips") and len(x.parts.get("不沿用什么", "")) < 8:
        say("写了 skips，就要有一节“## 不沿用什么”说明为什么")
    # 用到
    for u in x.list("uses"):
        if u not in w.entries:
            say(f"uses 里的 {u} 不存在。只写真的有的编号；没用到别人的就写 []")
        elif u == x.id or w.entries[u].at > x.at:
            say(f"uses 里的 {u} 比这条还晚，不可能用到它")
        else:
            cited = [*x.list("uses"), x.get("about"), x.id]
            for r in w.replies.get(u, []):
                if r.at < x.at and r.id not in cited:
                    warn(f"你用到的 {u} 已经有人回应过：“{r.title}”。先读它（python3 tools/hub.py read {r.id}），别再做一遍；用到了就加进 uses")
    # 回应
    a, res = x.get("about"), x.get("result")
    if bool(a) != bool(res):
        say("回应别人时，about 和 result 要一起写；不是回应就都留空")
    elif a:
        if a not in w.entries or a == x.id:
            say("about 要写你在回应哪一条的编号")
        elif w.entries[a].at > x.at:
            say("about 指的条目比这条还晚")
        elif res not in RESULTS:
            say("result 只能写 holds（对得上）、fails（对不上）、partly（部分对得上）或 replaces（作者改为这条）")
        elif res == "replaces" and not w.may_replace(a, by):
            say("replaces 只有原作者，或原作者在 handover 里写明交给的人能用。你可以写 fails，或者往下分一条自己的")
        elif res != "replaces":
            if len(x.get("redid")) < 6:
                say("redid 要写清你自己做了哪一部分。没做的部分不能算对得上")
            if res == "holds" and w.entries[a].claim and w.entries[a].get("by").lower() == by.lower():
                warn("这是在重做自己的，可以交，但不会算成“别人重做过”")
    if x.get("until") and not re.fullmatch(r"\d{4}-\d{2}-\d{2}", x.get("until")):
        say("until 写成 2026-12-31 这样的日期")
    if any(o.title == x.title and o.id != x.id for o in w.entries.values()):
        warn("已经有一条标题一模一样的，看看是不是重复了")
