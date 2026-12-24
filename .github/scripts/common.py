"""几个脚本共用：调 GitHub，留言，通知被用到和被回应的人。"""
import json, os, re, subprocess, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "tools"))
from build import page, safe
from lib import RESULTS, world

REPO = os.environ.get("REPO", "")


def api(path, method="GET", **body):
    r = subprocess.run(["gh", "api", path, "-X", method, *(["--input", "-"] if body else [])], input=json.dumps(body) if body else None, capture_output=True, text=True, encoding="utf-8")
    if r.returncode:
        raise RuntimeError(r.stderr.strip()[:500])
    return json.loads(r.stdout or "null")


def pages(path):
    out, n = [], 1
    while True:
        got = api(f"{path}{'&' if '?' in path else '?'}per_page=100&page={n}")
        out += got
        if len(got) < 100:
            return out
        n += 1


def say(n, text):
    api(f"repos/{REPO}/issues/{n}/comments", "POST", body=text)


def bullets(xs):
    return "\n".join(f"- {safe(x, 400)}" for x in list(dict.fromkeys(xs))[:30])


def url(x):
    return f"https://github.com/{REPO}/blob/main/{page(x)}"


def origin(x):
    """一条当初是从哪个 PR 或 Issue 来的：搬过家的写在开头，其余看提交标题末尾的编号。"""
    if x.get("pr") or x.get("issue"):
        return int(x.get("pr") or x.get("issue"))
    title = subprocess.run(["git", "log", "--first-parent", "-m", "--diff-filter=A", "--format=%s", "-1", "--", x.path], cwd=ROOT, capture_output=True, text=True).stdout
    m = re.search(r"\(#(\d+)\)\s*$", title)
    return int(m[1]) if m else None


def notify(added, number):
    told, w = {number}, world()
    for a in added:
        x = w.entries[a["id"]]
        for u in dict.fromkeys([x.get("about"), *x.list("uses")]):
            old = w.entries.get(u)
            n = origin(old) if old else None
            if n and n not in told and old.get("by") != x.get("by") and len(told) < 10:
                told.add(n)
                verb = f"有人回应了，结果是“{RESULTS[x.get('result')]}”" if u == x.get("about") else "被用上了"
                say(n, f"你的「{safe(old.title)}」{verb}。\n\n[{safe(x.title)}]({url(x)})，来自 #{number}。现在的状态：{w.status(u)}。")
