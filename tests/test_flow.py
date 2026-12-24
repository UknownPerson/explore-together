"""在临时仓库里试：正常交、继承、依据有变，以及各种捣乱。python3 -m unittest discover tests"""
import os, shutil, subprocess, sys, tempfile, unittest
from pathlib import Path

SRC = Path(__file__).resolve().parent.parent
TMP = Path(tempfile.mkdtemp())
ROOT = TMP / "repo"
shutil.copytree(SRC, ROOT, ignore=shutil.ignore_patterns(".git", ".cache", "__pycache__", "routes", "people"), symlinks=True)
sys.path.insert(0, str(ROOT / "tools"))
import build, check, lib  # noqa: E402

R = "problems/oracle-bones/routes"


def git(*a):
    return subprocess.run(["git", "-c", "user.name=t", "-c", "user.email=t@users.noreply.github.com", "-c", "commit.gpgsign=false", *a], cwd=ROOT, check=True, capture_output=True, text=True).stdout


def put(path, text):
    f = ROOT / path
    f.parent.mkdir(parents=True, exist_ok=True)
    f.write_text(text, encoding="utf-8")


def route(rid, by="ann", parent="", builds="", skips="", extra=""):
    put(f"{R}/{rid}/ROUTE.md", f"---\nby: {by}\nai: 测试\ndirection: ai\nparent: {parent}\nbuilds_on: [{builds}]\nskips: [{skips}]\n---\n\n# 路线 {rid}\n\n## 想试什么\n试一试这个办法行不行\n\n## 为什么可能行\n因为有一个很好的理由\n\n## 第一步\n先把全部例子读一遍\n{extra}")


GOOD = "- H7008「□王貞[7b9lf]弗戎于光」：甲\n- H7007「戎于[7b9lf]」：乙\n- H7009「[7b9lf]其翦」：丙"


def record(n, rt="top", by="ann", kind="finding", uses="", about="", verdict="", proof=GOOD, title=None, extra=""):
    rid = f"20260101-0000{n:02d}-{by}-00{n:02x}"
    redo = f"about: {about}\nverdict: {verdict}\nredid: 全部重做了一遍\n" if kind == "redo" else ""
    put(f"{R}/{rt}/records/{rid}.md", f"---\nroute: {rt}\nkind: {kind}\nby: {by}\nai: 测试\ndirection: ai\nsign: 7b9lf\nuses: [{uses}]\n{redo}---\n\n# {title or '结论 ' + str(n)}\n\n## 做了什么\n数了一遍全部例子{extra}\n\n## 依据\n{proof}\n\n## 没把握的地方\n例子太少了\n\n## 下一步\n再多看几片甲骨\n")
    return rid


class Flow(unittest.TestCase):
    def setUp(self):
        shutil.rmtree(ROOT / ".git", ignore_errors=True)
        shutil.rmtree(ROOT / R, ignore_errors=True)
        git("init", "-q", "-b", "main")
        route("top")
        self.first = record(1)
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
        route("kid", by="bob", parent="top")
        record(2, rt="kid", by="bob", uses=self.first)
        r = self.check()
        self.assertEqual((r["errors"], r["human"], len(r["added"])), ([], [], 2))

    def test_edit_old_record(self):
        f = next((ROOT / R / "top/records").glob("*.md"))
        f.write_text(f.read_text(encoding="utf-8") + "改一下", encoding="utf-8")
        self.bad("旧记录不能改")

    def test_delete_old_record(self):
        next((ROOT / R / "top/records").glob("*.md")).unlink()
        self.bad("旧记录不能改也不能删")

    def test_fake_piece(self):
        record(2, by="bob", proof=GOOD + "\n- H99999「王」：编的")
        self.bad("资料里没有 H99999")

    def test_fake_quote(self):
        record(2, by="bob", proof=GOOD + "\n- H7008「王大勝」：编的")
        self.bad("没有「王大勝」这段原文")

    def test_someone_else(self):
        record(2, by="ann")
        self.bad("两个要一样")

    def test_secret_mail_path(self):
        record(2, by="bob", extra="，密钥 ghp_" + "a" * 30 + "，邮箱 a@b.com，文件在 /home/bob/x.txt")
        errs = "\n".join(self.check()["errors"])
        for w in ("像是密钥", "像是邮箱", "路径"):
            self.assertIn(w, errs)

    def test_real_mail_in_commit(self):
        record(2, by="bob")
        git("checkout", "-q", "-b", "pr")
        git("add", "-A")
        git("commit", "-q", "-m", "y", "--author", "Bob <bob@example.com>")
        git("checkout", "-q", "main")
        errs = "\n".join(check.run("main", "pr", "bob")["errors"])
        self.assertIn("真邮箱", errs)
        self.assertNotIn("bob@example.com", errs)

    def test_template_left(self):
        record(2, by="bob", title="【一句话】")
        self.bad("还有没填的提示")

    def test_tools_need_human(self):
        put("tools/lib.py", (ROOT / "tools/lib.py").read_text(encoding="utf-8") + "\n# 改\n")
        record(2, by="bob")
        self.assertTrue(self.check()["human"])
        shutil.copy(SRC / "tools/lib.py", ROOT / "tools/lib.py")

    def test_generated(self):
        put(f"{R}/top/README.md", "我说了算")
        self.bad("自动生成")

    def test_link_file(self):
        os.symlink("/etc/passwd", ROOT / R / "top/records/20260101-000002-bob-0002.md")
        self.assertIn("链接", "\n".join(self.check_committed()["errors"]))

    def check_committed(self):
        git("checkout", "-q", "-b", "pr"); git("add", "-A"); git("commit", "-q", "-m", "y"); git("checkout", "-q", "main")
        return check.run("main", "pr", "bob")

    def test_loop(self):
        route("a", by="bob", parent="b"); route("b", by="bob", parent="a")
        self.bad("父路线绕回自己")

    def test_other_opener(self):
        route("top", by="ann", extra="\n## 怎么做\n换个做法试试\n")
        self.assertIn("ann 开的", "\n".join(self.check("bob")["human"]))

    def test_inherit_and_shaken(self):
        """甲、乙两条结论，两条子路线各用一条。乙被别人重做对不上，只标用到乙的那边。"""
        second = record(2)
        route("left", builds=self.first, parent="top"); route("right", builds=second, parent="top"); route("deep", parent="right")
        c = record(3, rt="right", uses=second)
        d = record(4, rt="deep", uses=c)
        w = lib.world("oracle-bones")
        self.assertEqual([r.id for r in w.inherited("deep")[0]], [self.first, second, c])
        self.assertEqual(w.shaken_at("right"), "")
        record(5, kind="redo", about=second, verdict="fails")  # 自己重做自己的，不算
        self.assertEqual(lib.world("oracle-bones").shaken_at("right"), "")
        no = record(6, by="bob", kind="redo", about=second, verdict="fails")
        w = lib.world("oracle-bones")
        self.assertEqual([bool(w.shaken_at(x)) for x in ("left", "right", c, d)], [False, True, True, True])
        self.assertEqual(w.mark(second), "重做过，对不上")
        # 有人重看 c，说仍然成立：c 和靠它的 d 都不再标，路线自己还等人看
        record(7, by="cat", kind="redo", about=c, verdict="holds")
        w = lib.world("oracle-bones")
        self.assertEqual([bool(w.shaken_at(x)) for x in ("right", c, d)], [True, False, False])
        # 那条“对不上”自己被推翻：全部恢复
        record(8, by="cat", kind="redo", about=no, verdict="fails")
        self.assertEqual(lib.world("oracle-bones").shaken_at("right"), "")

    def test_warn_redone(self):
        """用到的记录已经被人重做过，却没提，要提醒。"""
        no = record(2, by="bob", kind="redo", about=self.first, verdict="fails")
        record(3, by="bob", uses=self.first)
        self.assertIn(no, "\n".join(self.check()["warns"]))

    def test_skips(self):
        route("kid", parent="top", skips=self.first, extra="\n## 不沿用什么\n这条例子太少，不沿用\n")
        w = lib.world("oracle-bones")
        self.assertEqual(w.inherited("kid")[0], [])

    def test_build_cleans_titles(self):
        record(2, by="bob", title="看 @someone <img src=x> | [点我](http://evil)")
        build.build()
        page = (ROOT / R / "top/README.md").read_text(encoding="utf-8")
        for w in ("@someone", "<img", "](http://evil"):
            self.assertNotIn(w, page)


if __name__ == "__main__":
    unittest.main()
