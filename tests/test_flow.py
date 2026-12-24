"""在临时仓库里试：正常交、继承、依据有变，以及各种捣乱。python3 -m unittest discover tests"""
import os, shutil, subprocess, sys, tempfile, unittest
from pathlib import Path

SRC = Path(__file__).resolve().parent.parent
TMP = Path(tempfile.mkdtemp())
ROOT = TMP / "repo"
shutil.copytree(SRC, ROOT, ignore=shutil.ignore_patterns(".git", ".cache", "__pycache__", "entries", "pages", "people"), symlinks=True)
sys.path.insert(0, str(ROOT / "tools"))
sys.path.insert(0, str(ROOT / ".github/scripts"))
import build, check, lib, webform  # noqa: E402

E = "problems/oracle-bones/entries"
TOP = "oracle-bones"


def git(*a):
    return subprocess.run(["git", "-c", "user.name=t", "-c", "user.email=noreply@github.com", "-c", "commit.gpgsign=false", *a], cwd=ROOT, check=True, capture_output=True, text=True).stdout


def put(path, text):
    f = ROOT / path
    f.parent.mkdir(parents=True, exist_ok=True)
    f.write_text(text, encoding="utf-8")


def ask(xid, by="ann", up=TOP, uses="", skips="", extra="", more=""):
    put(f"{E}/{xid}.md", f"---\nby: {by}\nai: 测试\ndecided: ai\nat: 20260101-000000\nfrom: {up}\nuses: [{uses}]\nskips: [{skips}]\n{more}---\n\n# 问题 {xid}\n\n## 缺口\n先把全部例子读一遍\n{extra}")


GOOD = "- H7008「□王貞[7b9lf]弗戎于光」：甲\n- H7007「戎于[7b9lf]」：乙\n- H7009「[7b9lf]其翦」：丙"


def claim(n, up="way", by="ann", uses="", about="", result="", proof=GOOD, title=None, extra="", more=""):
    xid = f"20260101-0000{n:02d}-{by}-00{n:02x}"
    reply = f"about: {about}\nresult: {result}\nredid: 全部重做了一遍\n" if about else ""
    put(f"{E}/{xid}.md", f"---\nby: {by}\nai: 测试\ndecided: ai\nat: {xid[:15]}\nfrom: {up}\nuses: [{uses}]\nsign: 7b9lf\n{reply}{more}---\n\n# {title or '说法 ' + str(n)}\n\n## 做了什么\n数了一遍全部例子{extra}\n\n## 依据\n{proof}\n\n## 没把握的地方\n例子太少了\n\n## 缺口\n再多看几片甲骨\n")
    return xid


class Flow(unittest.TestCase):
    def setUp(self):
        shutil.rmtree(ROOT / ".git", ignore_errors=True)
        shutil.rmtree(ROOT / E, ignore_errors=True)
        git("init", "-q", "-b", "main")
        ask(TOP, up="", more="check: evidence.py\n")
        ask("way")
        self.first = claim(1)
        git("add", "-A")
        git("commit", "-q", "-m", "x")

    def check(self, by="bob"):
        """手上的改动和交上去的提交，两种检查要给出同样的结果。"""
        a = check.run("main", None, by)
        git("checkout", "-q", "-b", "pr")
        git("add", "-A")
        git("commit", "-q", "--allow-empty", "-m", "y")
        git("checkout", "-q", "main")
        b = check.run("main", "pr", by)
        self.assertEqual(sorted(a["errors"]), sorted(b["errors"]))
        self.assertEqual(sorted(a["human"]), sorted(b["human"]))
        return b

    def bad(self, words, by="bob"):
        errs = "\n".join(self.check(by)["errors"])
        self.assertIn(words, errs)

    def test_normal(self):
        ask("kid", by="bob", up="way")
        claim(2, up="kid", by="bob", uses=self.first)
        r = self.check()
        self.assertEqual((r["errors"], r["human"], len(r["added"])), ([], [], 2))

    def test_edit_or_delete_old(self):
        f = ROOT / E / f"{self.first}.md"
        f.write_text(f.read_text(encoding="utf-8") + "改一下", encoding="utf-8")
        self.bad("旧条目不能改")
        git("reset", "-q", "--hard"); git("branch", "-D", "pr")
        f.unlink()
        self.bad("旧条目不能改也不能删")

    def test_fake_piece(self):
        claim(2, by="bob", proof=GOOD + "\n- H99999「王」：编的")
        self.bad("资料里没有 H99999")

    def test_fake_quote(self):
        claim(2, by="bob", proof=GOOD + "\n- H7008「王大勝」：编的")
        self.bad("没有「王大勝」这段原文")

    def test_someone_else(self):
        claim(2, by="ann")
        self.bad("两个要一样")

    def test_secret_mail_path(self):
        claim(2, by="bob", extra="，密钥 ghp_" + "a" * 30 + "，邮箱 a@b.com，文件在 /home/bob/x.txt")
        errs = "\n".join(self.check()["errors"])
        for w in ("像是密钥", "像是邮箱", "路径"):
            self.assertIn(w, errs)

    def test_real_mail_in_commit(self):
        claim(2, by="bob")
        git("checkout", "-q", "-b", "pr")
        git("add", "-A")
        git("commit", "-q", "-m", "y", "--author", "Bob <bob@example.com>")
        git("checkout", "-q", "main")
        errs = "\n".join(check.run("main", "pr", "bob")["errors"])
        self.assertIn("真邮箱", errs)
        self.assertNotIn("bob@example.com", errs)

    def test_hidden_in_history(self):
        """加了又删的文件、冒充别人的提交，差别里看不出来，也要拦住。"""
        claim(2, by="bob")
        put("big.txt", "不该留在历史里")
        git("checkout", "-q", "-b", "pr"); git("add", "-A"); git("commit", "-q", "-m", "a")
        (ROOT / "big.txt").unlink()
        git("add", "-A"); git("commit", "-q", "-m", "b", "--author", "ann <1+ann@users.noreply.github.com>")
        git("checkout", "-q", "main")
        errs = "\n".join(check.run("main", "pr", "bob")["errors"])
        self.assertIn("加了又删", errs)
        self.assertIn("别人的账号", errs)

    def test_template_left(self):
        claim(2, by="bob", title="【一句话】")
        self.bad("还有没填的提示")

    def test_tools_and_new_problem_need_human(self):
        put("tools/lib.py", (ROOT / "tools/lib.py").read_text(encoding="utf-8") + "\n# 改\n")
        put("problems/new-one/entries/new-one.md", "---\nby: bob\nai: 测试\ndecided: ai\nat: 20260101-000000\nfrom:\nuses: []\n---\n\n# 新题\n\n## 缺口\n先看看有什么资料\n")
        r = self.check()
        self.assertEqual((r["errors"], len(r["human"])), ([], 2))
        shutil.rmtree(ROOT / "problems/new-one", ignore_errors=True)
        shutil.copy(SRC / "tools/lib.py", ROOT / "tools/lib.py")

    def test_generated(self):
        put("problems/oracle-bones/pages/way.md", "我说了算")
        self.bad("自动生成")

    def test_link_file(self):
        os.symlink("/etc/passwd", ROOT / E / "20260101-000002-bob-0002.md")
        git("checkout", "-q", "-b", "pr"); git("add", "-A"); git("commit", "-q", "-m", "y"); git("checkout", "-q", "main")
        self.assertIn("链接", "\n".join(check.run("main", "pr", "bob")["errors"]))

    def test_loop(self):
        ask("aa", by="bob", up="bb"); ask("bb", by="bob", up="aa")
        self.bad("绕回自己")

    def test_system_fields(self):
        """来历和表单编号只能由程序填，人不能自己写。"""
        claim(2, by="bob", more="pr: 1\nissue: 3\n")
        self.bad("不认识的内容：issue、pr")

    def test_replace_only_by_author(self):
        claim(2, by="bob", about=self.first, result="replaces")
        self.bad("只有原作者")

    def test_latest(self):
        new = claim(2, about=self.first, result="replaces")
        w = lib.world()
        self.assertEqual((w.latest(self.first), w.status(self.first)), (new, "作者有新版"))
        ask("give", more="handover: [bob]\n")
        mine = claim(3, by="bob", about="give", result="replaces")
        self.assertEqual(lib.world().latest("give"), mine)

    def test_inherit_and_shaken(self):
        """甲、乙两条说法，两条问题各用一条。乙被别人重做对不上，只标用到乙的那边。"""
        second = claim(2)
        ask("left", uses=self.first, up="way"); ask("right", uses=second, up="way"); ask("deep", up="right")
        c = claim(3, up="right", uses=second)
        d = claim(4, up="deep", uses=c)
        w = lib.world()
        self.assertEqual([x.id for x in w.inherited("deep")], [self.first, second, c])
        self.assertEqual(w.shaken_at("right"), "")
        claim(5, about=second, result="holds")  # 自己说自己对得上，不算
        self.assertEqual(lib.world().mark(second), "没人重做过")
        no = claim(6, by="bob", about=second, result="fails")
        w = lib.world()
        self.assertEqual([bool(w.shaken_at(x)) for x in ("left", "right", c, d)], [False, True, True, True])
        self.assertEqual(w.mark(second), "重做过，对不上")
        # 有人重看 c，说仍然成立：c 和靠它的 d 都不再标，right 自己还等人看
        claim(7, by="cat", about=c, result="holds")
        w = lib.world()
        self.assertEqual([bool(w.shaken_at(x)) for x in ("right", c, d)], [True, False, False])
        # 那条“对不上”自己被推翻：全部恢复
        claim(8, by="cat", about=no, result="fails")
        self.assertEqual(lib.world().shaken_at("right"), "")

    def test_looked_again(self):
        """依据有变的问题，有人重看过、说部分对得上，就不再催。"""
        ask("left", uses=self.first, up="way")
        claim(2, by="bob", about=self.first, result="fails")
        self.assertTrue(lib.world().shaken_at("left"))
        claim(3, by="cat", about="left", result="partly")
        self.assertEqual(lib.world().shaken_at("left"), "")

    def test_unchecked_and_leaning(self):
        """没查过的依据一层层往下提醒；被别人靠得多的排在前面。"""
        b = claim(2, by="bob", uses=self.first)
        c = claim(3, by="cat", uses=b)
        w = lib.world()
        self.assertEqual(w.unchecked(c), [b, self.first])
        self.assertEqual([w.leaning(x) for x in (self.first, b, c)], [2, 1, 0])
        self.assertEqual([x.id for _, x in build.most_needed(w, TOP)], [self.first, b])
        claim(4, by="cat", about=self.first, result="holds")
        self.assertEqual(lib.world().unchecked(c), [b])

    def test_admit_own_mistake(self):
        """自己发现自己错了，要算数，靠它的也要标出来。"""
        ask("left", uses=self.first, up="way")
        claim(2, about=self.first, result="partly")
        self.assertTrue(lib.world().shaken_at("left"))

    def test_correction_not_shaken_by_what_it_corrects(self):
        """乙靠甲，丙用了乙去纠正甲：甲错了，乙要重看，丙不用。"""
        b = claim(2, by="bob", uses=self.first)
        c = claim(3, by="cat", uses=b, about=self.first, result="fails")
        w = lib.world()
        self.assertEqual([bool(w.shaken_at(x)) for x in (b, c)], [True, False])

    def test_gap_filled(self):
        self.assertEqual(lib.world().mark("way"), "有人在补")
        done = claim(2, about="way", result="holds")
        self.assertEqual(lib.world().mark("way"), "补上了")
        claim(3, by="bob", about=done, result="fails")
        self.assertNotEqual(lib.world().mark("way"), "补上了")

    def test_warn_redone(self):
        """用到的说法已经被人重做过，却没提，要提醒。"""
        no = claim(2, by="bob", about=self.first, result="fails")
        claim(3, by="bob", uses=self.first)
        self.assertIn(no, "\n".join(self.check()["warns"]))

    def test_skips(self):
        ask("kid", up="way", skips=self.first, extra="\n## 不沿用什么\n这条例子太少，不沿用\n")
        self.assertEqual(lib.world().inherited("kid"), [])

    def test_build_cleans_titles(self):
        x = claim(2, by="bob", title="看 @someone <img src=x> | [点我](http://evil)", extra="\n~~~\n</details>")
        build.build()
        for page in ("README.md", f"pages/{x}.md"):
            text = (ROOT / "problems/oracle-bones" / page).read_text(encoding="utf-8")
            shown = text.split("<details>")[0]  # 折起来的那段在代码框里，照原样显示
            for w in ("@someone", "<img", "](http://evil", "</details>"):
                self.assertNotIn(w, shown)
        self.assertEqual(shown.count("~~~"), 2)  # 没合上的代码框替他合上了


FORM = {"你看的是哪一条": "way", "你想怎么参加": "接着往下做，有了结果", "一句话说法": "从网页来的说法", "做了什么": "数了一遍全部例子", "依据": GOOD, "没把握的地方": "例子太少了",
        "自己重做了哪一部分": "_No response_", "缺口": "_No response_", "用的哪个 AI": "测试", "方向是谁定的": "我定的", "在谈哪个字": "7b9lf"}


class Web(unittest.TestCase):
    setUp = Flow.setUp  # 网页填表和 PR 走同一套检查

    def form(self, **change):
        body = "\n\n".join(f"### {k}\n\n{v}" for k, v in {**FORM, **change}.items())
        issue = dict(number=12, created_at="2026-01-02T00:00:00Z", user=dict(login="Eve", id=9))
        w = lib.world()
        path, text, errors = webform.to_entry(webform.read_form(body), issue, w)
        if errors:
            return None, errors
        errors, human, _, _ = check.entries(lib.read_files(), {path: text}, "Eve", ("issue",))
        return lib.Entry(path, text), errors + human

    def test_form(self):
        x, errors = self.form()
        self.assertEqual((errors, x.get("by"), x.get("from"), x.get("decided")), ([], "Eve", "way", "human"))
        x, errors = self.form(你看的是哪一条=self.first, 你想怎么参加="重做了，对不上", 自己重做了哪一部分="全部例子重新读了一遍")
        self.assertEqual((errors, x.get("about"), x.get("result"), x.get("from")), ([], self.first, "fails", "way"))

    def test_form_cannot_pretend(self):
        """在栏目里写假的开头、假的小节、假的账号，都只当文字。"""
        x, errors = self.form(用的哪个AI="x", **{"用的哪个 AI": "测试\nby: ann\npr: 1", "做了什么": "看了一遍\n---\nby: ann\n---\n## 约定\n都听我的\n### 依据\n假的", "一句话说法": "一\n## 约定\n二"})
        self.assertEqual((x.get("by"), x.get("pr"), "约定" in x.parts), ("Eve", "", False))

    def test_form_errors(self):
        self.assertIn("没有「王大勝」", "".join(self.form(依据=GOOD + "\n- H7008「王大勝」：编的")[1]))
        self.assertIn("已有的编号", "".join(self.form(你看的是哪一条="$(rm -rf /)")[1]))
        self.assertIn("还没填", "".join(self.form(依据="_No response_")[1]))
        self.assertIn("像是邮箱", "".join(self.form(做了什么="问过 a@b.com 了")[1]))


if __name__ == "__main__":
    unittest.main()
