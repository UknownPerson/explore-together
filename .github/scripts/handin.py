"""PR 来了以后：检查，通过就合并，没通过就留言说明。只把 PR 当数据读，从不运行里面的代码。"""
import os, subprocess, sys
from common import REPO, ROOT, api, bullets, notify, say
import check as checker
from build import safe

N, SHA, AUTHOR = (os.environ[k] for k in ("PR", "HEAD_SHA", "AUTHOR"))
MARK = "<!-- 自动检查 -->"


def main():
    res = checker.run("HEAD", SHA, AUTHOR)
    if res["errors"]:
        say(N, f"{MARK}\n**还没通过，请改好再推送到同一个分支：**\n\n{bullets(res['errors'])}\n\n在自己的仓库里运行 `python3 tools/hub.py check` 可以看到同样的结果。")
        sys.exit(1)
    if res["human"]:
        say(N, f"{MARK}\n**检查没有发现错误，但这些改动要等人看过才能合并：**\n\n{bullets(res['human'])}")
        return
    title = api(f"repos/{REPO}/pulls/{N}")["title"]
    # 不用 squash：GitHub 会在压成一条的提交里写上本人资料里的名字和真邮箱
    # 带上 sha：检查之后又推了新内容的话，GitHub 会拒绝合并
    try:
        api(f"repos/{REPO}/pulls/{N}/merge", "PUT", sha=SHA, merge_method="merge", commit_title=f"{safe(title, 100)} (#{N})", commit_message="")
    except RuntimeError as e:
        print(e)
        say(N, f"{MARK}\n**检查通过了，但合并没有成功。** 多半是刚好有人先交了同名的东西，或者又推了新内容。请运行 `python3 tools/hub.py start` 换新分支再交一次。")
        sys.exit(1)
    subprocess.run(["git", "pull", "-q", "--ff-only", "origin", "main"], cwd=ROOT, check=True)
    notify(res["added"], int(N))


if __name__ == "__main__":
    main()
