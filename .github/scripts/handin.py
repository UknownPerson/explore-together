"""PR 来了以后：检查，通过就合并，没通过就留言说明。只把 PR 当数据读，从不运行里面的代码。"""
import json, os, re, subprocess, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "tools"))
import check as checker
from build import safe
from lib import KINDS, problems, world

REPO, N, SHA, AUTHOR = (os.environ[k] for k in ("REPO", "PR", "HEAD_SHA", "AUTHOR"))
MARK = "<!-- 自动检查 -->"


def api(path, method="GET", **body):
    r = subprocess.run(["gh", "api", path, "-X", method, *(["--input", "-"] if body else [])], input=json.dumps(body) if body else None, capture_output=True, text=True, encoding="utf-8")
    if r.returncode:
        raise RuntimeError(r.stderr.strip()[:500])
    return json.loads(r.stdout or "null")


def say(n, text):
    api(f"repos/{REPO}/issues/{n}/comments", "POST", body=text)


def bullets(xs):
    return "\n".join(f"- {safe(x, 400)}" for x in list(dict.fromkeys(xs))[:30])


def origin_pr(path):
    """一条记录当初是哪个 PR 交上来的：合并时标题末尾带着编号。"""
    title = subprocess.run(["git", "log", "--first-parent", "-m", "--diff-filter=A", "--format=%s", "-1", "--", path], cwd=ROOT, capture_output=True, text=True).stdout
    m = re.search(r"\(#(\d+)\)\s*$", title)
    return int(m[1]) if m else None


def main():
    res = checker.run("HEAD", SHA, AUTHOR)
    if res["errors"]:
        say(N, f"{MARK}\n**还没通过，请改好再推送到同一个分支：**\n\n{bullets(res['errors'])}\n\n在自己的仓库里运行 `python3 tools/hub.py check` 可以看到同样的结果。")
        sys.exit(1)
    if res["human"]:
        say(N, f"{MARK}\n**检查没有发现错误，但这些改动要等人看过才能合并：**\n\n{bullets(res['human'])}")
        return
    first = res["added"][0] if res["added"] else None
    title = api(f"repos/{REPO}/pulls/{N}")["title"]
    # 不用 squash：GitHub 会在压成一条的提交里写上本人资料里的名字和真邮箱
    # 带上 sha：检查之后又推了新内容的话，GitHub 会拒绝合并
    api(f"repos/{REPO}/pulls/{N}/merge", "PUT", sha=SHA, merge_method="merge", commit_title=f"{safe(title, 100)} (#{N})", commit_message="")
    subprocess.run(["git", "pull", "-q", "--ff-only", "origin", "main"], cwd=ROOT, check=True)
    notify(res["added"])


def notify(added):
    told = set()
    for x in added:
        w = world(x["problem"])
        item = (w.records if x["type"] == "record" else w.routes)[x["id"]]
        what = KINDS.get(item.get("kind"), "新路线")
        link = f"[{safe(item.title)}](https://github.com/{REPO}/blob/main/{item.path})"
        for u in dict.fromkeys([*item.list("uses"), *item.list("builds_on"), item.get("about")]):
            old = w.records.get(u)
            n = origin_pr(old.path) if old else None
            if n and n not in told and str(n) != N and old.get("by") != item.get("by") and len(told) < 10:
                told.add(n)
                verb = "被重做了" if u == item.get("about") else "被用上了"
                say(n, f"你的记录「{safe(old.title)}」{verb}。\n\n{what}：{link}，来自 #{N}。现在的状态：{w.status(u)}。")


if __name__ == "__main__":
    main()
