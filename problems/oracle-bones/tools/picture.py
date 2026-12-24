#!/usr/bin/env python3
"""看拓片原图：从公开资料里只取这一片，不用下载整个资料包。

  python problems/oracle-bones/tools/picture.py H7008          取整片
  python problems/oracle-bones/tools/picture.py H7008 7b9lf    取整片，并把这个字的位置裁出来（需要 Pillow）

图片放在 .cache/ 里，不会被交上去。资料：OBIMD，CC BY 4.0。
"""
import io, json, re, sys, urllib.request, zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent.parent
CACHE = HERE.parent.parent / ".cache"
URL = "https://huggingface.co/datasets/KLOBIP/OBIMD/resolve/main/rubbing.zip"


class Remote(io.RawIOBase):
    """把网上的压缩包当成本地文件，只读需要的那几段。"""

    def __init__(self, url):
        with urllib.request.urlopen(urllib.request.Request(url, headers={"Range": "bytes=0-0"}), timeout=60) as r:
            self.url, self.size, self.at = r.url, int(r.headers["Content-Range"].split("/")[1]), 0

    def seekable(self):
        return True

    def readable(self):
        return True

    def tell(self):
        return self.at

    def seek(self, n, whence=0):
        self.at = n + (0, self.at, self.size)[whence]
        return self.at

    def readinto(self, buf):
        if self.at >= self.size or not len(buf):
            return 0
        end = min(self.at + len(buf), self.size) - 1
        req = urllib.request.Request(self.url, headers={"Range": f"bytes={self.at}-{end}"})
        with urllib.request.urlopen(req, timeout=60) as r:
            data = r.read()
        buf[: len(data)] = data
        self.at += len(data)
        return len(data)


def main():
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    piece, sign = sys.argv[1], sys.argv[2].strip("[]") if len(sys.argv) > 2 else None
    m = re.fullmatch(r"(HD|H)(\d+)", piece)
    if not m:
        sys.exit("片号写成 H7008 或 HD198 这样")
    places = json.loads((HERE / "data" / "places.json").read_text(encoding="utf-8"))
    name, marks = places.get(piece, [None, []])
    CACHE.mkdir(exist_ok=True)
    full = CACHE / f"{piece}.jpg"
    if not full.exists():
        try:
            with zipfile.ZipFile(io.BufferedReader(Remote(URL), 1 << 20)) as z:
                want = Path(name).name if name else f"{m[1].lower()}{int(m[2]):05d}.jpg"
                inside = [n for n in z.namelist() if n.endswith("/" + want) or n == want]
                if not inside:
                    sys.exit(f"资料包里没有 {piece} 的图")
                full.write_bytes(z.read(inside[0]))
        except OSError as e:
            sys.exit(f"取不到图（{e}）。没有看到图，就在条目里写“没看到图”，不要描述它的样子。")
    print("整片：", full.relative_to(Path.cwd()) if full.is_relative_to(Path.cwd()) else full)
    if sign:
        spots = [p[1:] for p in marks if p[0] == sign]
        if not spots:
            sys.exit(f"{piece} 上没有标出 [{sign}]")
        try:
            from PIL import Image
        except ImportError:
            sys.exit(f"没有装 Pillow，不能裁图。这个字在整片里的位置（左、上、宽、高）：{spots}")
        im = Image.open(full).convert("RGB")
        for i, (x, y, w, h) in enumerate(spots, 1):
            pad = max(w, h) // 2
            crop = im.crop((max(0, x - pad), max(0, y - pad), min(im.width, x + w + pad), min(im.height, y + h + pad)))
            out = CACHE / f"{piece}-{sign}-{i}.png"
            crop.resize((crop.width * 3, crop.height * 3)).save(out)
            print("这个字：", out.relative_to(Path.cwd()) if out.is_relative_to(Path.cwd()) else out)


if __name__ == "__main__":
    main()
