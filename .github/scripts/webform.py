"""网页上填的表：转成一条条目，过同一套检查，通过就收下。

表里的字只当文字搬，从不运行。作者一律是提交表的 GitHub 账号，表里写谁都不算。
"""
import json, os, re, subprocess, sys
from common import REPO, ROOT, api, bullets, notify, say, url
import check as checker
from build import safe
from lib import World, read_files, world

FIELDS = {"你看的是哪一条": "target", "你想怎么参加": "how", "一句话说法": "title", "做了什么": "did", "依据": "proof", "没把握的地方": "unsure",
          "自己重做了哪一部分": "redid", "缺口": "gap", "用的哪个 AI": "ai", "方向是谁定的": "decided", "在谈哪个字": "sign"}
HOW = {"重做了，对得上": "holds", "重做了，对不上": "fails", "重做了，部分对得上": "partly", "它的缺口补上了": "holds", "接着往下做，有了结果": "", "只提一个问题，招人来做": "ask"}


def read_form(body):
    """GitHub 把表单写成“### 栏目名”加内容。同名栏目只认第一个，免得在内容里伪造。"""
    got, now = {}, None
    for line in body.replace("\r\n", "\n").split("\n"):
        name = line[4:].strip() if line.startswith("### ") else None
        if name in FIELDS and FIELDS[name] not in got:
            now = FIELDS[name]
            got[now] = []
        elif now:
            got[now].append(line)
    return {k: "" if (t := "\n".join(v).strip()) == "_No response_" else t for k, v in got.items()}


def one(text, n=200):
    """放进开头的单行内容：只取第一行，不能带有特别意思的符号。"""
    return re.sub(r"[\[\]#]", "", " ".join(text.strip().split("\n")[0].split()))[:n]


def para(text):
    """放进正文的内容：不能冒充小标题，不能藏注释。"""
    text = re.sub(r"<!--|-->", "", text)
    return re.sub(r"^(\s{0,3})(#+)", lambda m: m[1] + "＃" * len(m[2]), text, flags=re.M).strip()


def to_entry(form, issue, w):
    """返回 (路径, 内容, 要改的地方)。"""
    target = one(form.get("target", "")).strip("`")
    if target not in w.entries:
        return "", "", [f"“你看的是哪一条”要填一条已有的编号，现在填的是“{target}”。编号在每一页的网址里"]
    if form.get("how") not in HOW:
        return "", "", ["“你想怎么参加”要从列出的里面选一个"]
    if HOW[form["how"]] != "ask" and not form.get("proof"):
        return "", "", ["“依据”还没填。还没有结果的话，“你想怎么参加”请选“只提一个问题，招人来做”"]
    x = w.entries[w.latest(target)]
    how = HOW[form["how"]]
    reply = how in ("holds", "fails", "partly")
    up, uses = w.place(x.id, "about" if reply else "from")
    login = issue["user"]["login"]
    at = re.sub(r"[-:]", "", issue["created_at"])[:15].replace("T", "-")
    xid = f"{at}-{login.lower()}-{issue['number'] % 65536:04x}"
    head = [("by", login), ("ai", one(form.get("ai", ""))), ("decided", "ai" if form.get("decided", "").startswith("AI") else "human"), ("at", at), ("from", up), ("uses", f"[{', '.join(uses)}]")]
    if reply:
        head += [("about", x.id), ("result", how), ("redid", one(form.get("redid", ""), 400))]
    if how == "ask":
        head.append(("call", "yes"))
    head += [("sign", one(form.get("sign", "") or x.get("sign"), 20)), ("issue", issue["number"])]
    parts = [("背景", form.get("did", "")), ("缺口", form.get("gap", ""))] if how == "ask" else [("做了什么", form.get("did", "")), ("依据", form.get("proof", "")), ("没把握的地方", form.get("unsure", "")), ("缺口", form.get("gap", ""))]
    text = "---\n" + "".join(f"{k}: {v}".rstrip() + "\n" for k, v in head) + f"---\n\n# {re.sub(r'^#+ *', '', ' '.join(form.get('title', '').split(chr(10))[0].split()))}\n"
    text += "".join(f"\n## {k}\n{para(v)}\n" for k, v in parts if v.strip())
    return f"problems/{x.problem}/entries/{xid}.md", text, []


def git(*a):
    return subprocess.run(["git", *a], cwd=ROOT, check=True, capture_output=True, text=True).stdout


def main():
    event = json.load(open(os.environ["GITHUB_EVENT_PATH"], encoding="utf-8"))
    issue, n = event["issue"], event["issue"]["number"]
    form = read_form(issue.get("body") or "")
    if "target" not in form or "how" not in form:
        return print("不是填表来的，不处理")
    if event["sender"]["login"] != issue["user"]["login"] or issue["user"]["type"] != "User":
        return print("只认提交人自己的填写和修改")
    for _ in range(3):
        git("fetch", "-q", "origin", "main")
        git("reset", "-q", "--hard", "origin/main")
        files = read_files()
        w = World(files)
        if any(x.get("issue") == str(n) for x in w.entries.values()):
            return print("这张表已经收下过了")
        path, text, errors = to_entry(form, issue, w)
        human = []
        if not errors:
            errors, human, _, added = checker.entries(files, {path: text}, issue["user"]["login"], ("issue",))
            errors = [e.replace(f"{path}：", "") for e in errors]
            human = [e.replace(f"{path}：", "") for e in human]
        if errors:
            say(n, f"**还没收下，请点右上角的编辑，改好再保存，会自动重新检查：**\n\n{bullets(errors)}")
            sys.exit(1)
        if human:
            return say(n, f"**检查没有发现错误，但要等人看过才能收下：**\n\n{bullets(human)}")
        (ROOT / path).write_text(text, encoding="utf-8")
        git("add", "--", path)
        u = issue["user"]
        title = safe(world().entries[added[0]["id"]].title, 100)
        git("commit", "-q", f"--author={u['login']} <{u['id']}+{u['login']}@users.noreply.github.com>", "-m", f"{title} (#{n})")
        if subprocess.run(["git", "push", "-q", "origin", "HEAD:main"], cwd=ROOT).returncode == 0:
            break
    else:
        raise RuntimeError("推送了三次都没成功")
    x = world().entries[added[0]["id"]]
    say(n, f"收下了：[{safe(x.title)}]({url(x)})，写在你的名字下。页面一分钟左右生成好。以后有人用到或回应它，会在这里告诉你。")
    api(f"repos/{REPO}/issues/{n}", "PATCH", state="closed", state_reason="completed")
    notify(added, n)


if __name__ == "__main__":
    main()
