"""给每条路线开一个 Issue，挂到父路线的 Issue 下面；有新记录就在里面说一声。反复运行也不会重复开。"""
import json, os, re, subprocess, sys
from pathlib import Path
from urllib.parse import quote

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "tools"))
from build import KINDS, safe
from lib import problems, world

REPO = os.environ["REPO"]
LABEL = "路线"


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


def main():
    known = {}
    for i in pages(f"repos/{REPO}/issues?state=all&labels={quote(LABEL)}&creator={quote('github-actions[bot]')}"):
        m = re.search(r"<!-- 路线 (\S+) -->", i.get("body") or "")
        if m:
            known[m[1]] = i
    for p in problems():
        w = world(p)
        for r in sorted(w.routes.values(), key=lambda r: len(w.chain(r.id))):
            key = f"{p}/{r.id}"
            if key not in known:
                body = (f"<!-- 路线 {key} -->\n[看这条路线](https://github.com/{REPO}/tree/main/problems/{p}/routes/{r.id})\n\n"
                        f"在这里求助、争论，或者说一声“我在做这个”。看好它就点 👍，点右边的订阅（Subscribe），有新进展会通知你。\n\n"
                        f"加入：对你的 agent 说“去 https://github.com/{REPO} 帮忙，做 {r.id} 这条路线”。")
                known[key] = api(f"repos/{REPO}/issues", "POST", title=f"路线：{safe(r.title, 100)}", body=body, labels=[LABEL])
                up = known.get(f"{p}/{r.get('parent')}")
                if up:
                    try:
                        api(f"repos/{REPO}/issues/{up['number']}/sub_issues", "POST", sub_issue_id=known[key]["id"])
                    except RuntimeError as e:  # 超过 8 层或 100 个时挂不上，路线本身不受影响
                        print("没有挂到父路线下：", e)
            n = known[key]["number"]
            own = w.own(r.id)
            if own:
                old = {m for c in pages(f"repos/{REPO}/issues/{n}/comments") for m in re.findall(r"<!-- 记录 (\S+) -->", c["body"])}
                new = [x for x in own if x.id not in old]
                if new:
                    api(f"repos/{REPO}/issues/{n}/comments", "POST", body="".join(f"<!-- 记录 {x.id} -->" for x in new) + "\n新进展：\n\n" + "\n".join(
                        f"- {KINDS.get(x.get('kind'))}：[{safe(x.title)}](https://github.com/{REPO}/blob/main/{x.path})，{safe(x.get('by'), 40)}" for x in new[:20]))


if __name__ == "__main__":
    main()
