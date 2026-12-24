"""给每条在招人的条目开一个 Issue，挂到上面那条的 Issue 下面；下面有了新东西就说一声，缺口补上了就关掉。反复运行也不会重复开。"""
import re
from urllib.parse import quote
from common import REPO, api, pages, safe, say, url
from lib import world

LABEL = "招人"
OLD_LABEL = "路线"


def main():
    w, known = world(), {}
    for label in (OLD_LABEL, LABEL):
        for i in pages(f"repos/{REPO}/issues?state=all&labels={quote(label)}&creator={quote('github-actions[bot]')}"):
            m = re.search(r"<!-- (?:路线 [a-z0-9-]+/|条目 )(\S+) -->", i.get("body") or "")
            if m:
                known[m[1]] = i
    calls = sorted((x for x in w.entries.values() if x.get("call") == "yes"), key=lambda x: (len(w.chain(x.id)), x.at))
    for x in calls:
        title = f"招人：{safe(x.title, 100)}"
        body = (f"<!-- 条目 {x.id} -->\n[看这一条]({url(x)})\n\n"
                "在这里求助、争论，或者说一声“我在做这个”。看好它就点 👍，点右边的订阅（Subscribe），有新进展会通知你。这里的留言只是讨论，不会自动变成结论。\n\n"
                f"参加：对你的 agent 说“去 https://github.com/{REPO} 帮忙，做 {x.id} 这一条”；"
                f"没有能运行命令的 agent，就[在网页上填表](https://github.com/{REPO}/issues/new?template=contribute.yml&entry={quote(x.id)})。")
        state = "closed" if w.mark(x.id) == "补上了" else "open"
        if x.id not in known:
            known[x.id] = api(f"repos/{REPO}/issues", "POST", title=title, body=body, labels=[LABEL])
            up = next((known[u] for u in reversed(w.chain(x.id)[:-1]) if u in known), None)
            if up:
                try:
                    api(f"repos/{REPO}/issues/{up['number']}/sub_issues", "POST", sub_issue_id=known[x.id]["id"])
                except RuntimeError as e:  # 超过 8 层或 100 个时挂不上，条目本身不受影响
                    print("没有挂到上面那条下：", e)
        i = known[x.id]
        n = i["number"]
        told = {m for c in pages(f"repos/{REPO}/issues/{n}/comments") for m in re.findall(r"<!-- 记录 (\S+) -->", c["body"])}
        new = [e for e in w.children(x.id) + w.replies.get(x.id, []) if e.id not in told and e.get("call") != "yes"]
        new = list({e.id: e for e in new}.values())[:20]
        if new:
            say(n, "".join(f"<!-- 记录 {e.id} -->" for e in new) + "\n新进展：\n\n" + "\n".join(f"- [{safe(e.title)}]({url(e)})，{safe(e.get('by'), 40)}" for e in new))
        if (i["title"], (i["body"] or "").replace("\r\n", "\n"), i["state"]) != (title, body, state):
            api(f"repos/{REPO}/issues/{n}", "PATCH", title=title, body=body, state=state, labels=[LABEL])


if __name__ == "__main__":
    main()
