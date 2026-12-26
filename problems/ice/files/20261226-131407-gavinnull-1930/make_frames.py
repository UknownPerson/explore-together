"""Bundle the 50 TIP4P-family frames (n = 90..293) of ice-baseline and ice-baseline-tip4p-check into frames.xyz.
Run from the repository root: python make_frames.py OUT.xyz. Comment line becomes label=B:<file> or label=C:<file>.
"""
import sys
from pathlib import Path

ICE = Path("problems/ice/files")
files = [ICE / "ice-baseline" / f"{m}-n{n}{s}.xyz" for m in ("tip4p", "tip4p-2005", "tip4p-ice")
         for n in (90, 123, 150, 175, 200, 293) for s in ("", "-ice")]
files.append(ICE / "ice-baseline" / "tip4p-n90-earlier.xyz")
files += sorted((ICE / "ice-baseline-tip4p-check").glob("*.xyz"))
out = []
for f in files:
    lines = [x for x in f.read_text(encoding="utf-8").splitlines() if x.strip()]
    tag = "C" if "tip4p-check" in str(f) else "B"
    out += [lines[0], f"label={tag}:{f.stem}"] + lines[2:2 + int(lines[0])]
Path(sys.argv[1]).write_text("\n".join(out) + "\n", encoding="utf-8")
print(len(files), "frames")
