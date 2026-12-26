"""Rebuild the common ordered sample, using our published wide-shift-audit reader.
dainuofei, OpenAI Codex (GPT-6), CC BY 4.0. No network access.
"""

import argparse
import csv
import itertools
import sys
from pathlib import Path

import numpy as np

BASE = Path(__file__).resolve().parent.parent / "wide-shift-audit"
sys.path.insert(0, str(BASE))

from audit import BINS, EDGES, SKY, STAGES, check, chunks, classify, sky

DT = np.dtype([("s", "<f8"), ("level", "u1"), ("sky", "u1"), ("shift", "u1")])


def row_data(data, name):
    counts = np.zeros((BINS, SKY, len(STAGES)), dtype=np.int64)
    kept = []
    for x in chunks(data, name):
        cell, selections = classify(x)
        region = sky(x["ra1"], x["dec1"])
        stage = np.zeros(len(cell), dtype=np.uint8)
        for j, take in enumerate(selections):
            np.add.at(counts[:, :, j], (cell[take], region[take]), 1)
            if j:
                check(not np.any(take & ~selections[j - 1]), "nesting")
                stage[take] = j
        a = selections[1]
        rows = np.empty(int(a.sum()), dtype=DT)
        rows["s"] = x["sep_AU"][a]
        rows["level"] = stage[a]
        rows["sky"] = region[a]
        rows["shift"] = int(name == "shift")
        kept.append(rows)
    with (BASE / "sky.csv").open(encoding="utf-8", newline="") as f:
        for line in csv.DictReader(f):
            cell, region = int(line["bin_index"]), int(line["region"])
            for j, label in enumerate(STAGES):
                check(counts[cell, region, j] == int(line[label + "_" + name]), "cell count")
    print(name, dict(zip(STAGES, counts.sum(axis=(0, 1)).tolist())))
    return np.concatenate(kept)


def write_ordered(rows, out):
    """One symbol per distinct relevant separation. Group all ties."""
    main = (rows["shift"] == 0) & (rows["level"] >= STAGES.index("Q"))
    later = rows["level"] >= STAGES.index("F")
    keep = main | later
    s = rows["s"][keep]
    code = np.where(main[keep], np.where(later[keep], b"F", b"U"), b"S")
    print("distinct relevant separations", int(np.count_nonzero(np.diff(s))) + 1, "of", len(s))
    # Text format also handles tied events: a comma separates distinct s.
    cut = np.searchsorted(s, EDGES)
    with (out / "order.txt").open("w", encoding="ascii") as fp:
        for i, j in itertools.pairwise(cut):
            groups = np.r_[True, np.diff(s[i:j]) != 0]
            chars = np.empty(j - i, dtype="S2")
            chars[:] = code[i:j]
            chars[groups] = np.char.add(b",", code[i:j][groups])
            fp.write(chars.tobytes().replace(b"\0", b"").decode("ascii").lstrip(",") + "\n")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("data", type=Path)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    rows = np.concatenate([row_data(args.data, n) for n in ("main", "shift")])
    rows = rows[np.argsort(rows["s"], kind="stable")]
    check(np.min(rows["s"]) > 0 and np.isfinite(rows["s"]).all(), "separations")
    np.save(args.output / "rows.npy", rows, allow_pickle=False)
    write_ordered(rows, args.output)


if __name__ == "__main__":
    main()
