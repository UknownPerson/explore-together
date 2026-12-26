"""Plot numerical examples and discrete maxima from the Gaia reweighting study.
Python, NumPy, Matplotlib. dainuofei, CC BY 4.0. Run python plot.py WORK_DIRECTORY.
"""

import csv
import sys
from pathlib import Path

import matplotlib as mpl
import numpy as np
from kernel import evaluate, stage

mpl.use("Agg")
import matplotlib.pyplot as plt


def get(path):
    with path.open(encoding="utf-8") as fp:
        return list(csv.DictReader(fp))


def plot(path):
    records = [r for r in get(path / "smooth.csv") if r["transition"] == "QF"]
    before = float(records[0]["before"])
    marks = [(float(r["h_dex"]), float(r["change_pp"])) for r in records]
    maxima = get(path / "maxima.csv")
    ks = np.array([int(r["k"]) for r in maxima])
    yk = np.array([100 * (float(r["ratio_high_approx"]) - before) for r in maxima])
    case = stage(np.load(path / "rows.npy", allow_pickle=False), "F")
    xx = np.unique(np.r_[np.geomspace(0.01, 2, 58), [p[0] for p in marks], 0.7004])
    yy = [evaluate(case, h, order=2)["change_pp"] for h in xx]
    ink, muted, blue, orange, grid = "#142f43", "#4c6474", "#066883", "#a74709", "#dce5ea"
    mpl.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 10,
            "text.color": ink,
            "axes.labelcolor": ink,
            "xtick.color": muted,
            "ytick.color": muted,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.spines.bottom": False,
            "axes.spines.left": False,
        }
    )
    fig, (a, b) = plt.subplots(1, 2, figsize=(12, 6.3))
    fig.subplots_adjust(left=0.085, right=0.977, wspace=0.18, bottom=0.24, top=0.69)
    fig.text(
        0.049,
        0.92,
        "The five-parameter cut at fixed separation weights",
        fontsize=19,
        weight="bold",
    )
    fig.text(
        0.05,
        0.864,
        "Change in the shifted-to-candidate ratio, in percentage points.  "
        "Zero marks the pre-cut ratio of 1.885%.",
        fontsize=11,
        color=muted,
    )
    for ax in (a, b):
        ax.set_xscale("log")
        ax.set_axisbelow(True)
        ax.grid(axis="y", lw=0.85, color=grid)
        ax.tick_params(axis="both", which="both", length=0, pad=7)
        ax.axhline(0, color=ink, lw=1.25)
    for ax, txt, sub in [
        (a, "A    Continuous weights", "Double exponential smoothing of log separation"),
        (b, "B    Most adverse subdivision", "Largest change over all refinements of the ten bins"),
    ]:
        ax.text(0, 1.18, txt, fontsize=13, weight="bold", transform=ax.transAxes)
        ax.text(0, 1.085, sub, fontsize=9.7, color=muted, transform=ax.transAxes)
    a.set_xlim(0.009, 2.25)
    a.set_ylim(-0.225, 0.325)
    a.set_yticks([-0.2, -0.1, 0, 0.1, 0.2, 0.3])
    a.set_xticks(
        [0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1, 2],
        ["0.01", "0.02", "0.05", "0.1", "0.2", "0.5", "1", "2"],
    )
    a.set_xlabel("Kernel scale  h  (dex)", labelpad=10)
    a.plot(xx, yy, color=blue, lw=2.3)
    a.scatter(*zip(*marks), s=42, facecolor=blue, edgecolor="white", lw=0.9, zorder=3)
    a.axvline(0.7004, ymin=0.04, ymax=0.92, color=muted, lw=1, linestyle="--")
    a.annotate(
        "Sign changes at\n0.7000–0.7008 dex",
        xy=(0.7004, 0),
        xytext=(0.027, 0.155),
        fontsize=10,
        color=blue,
        weight="bold",
        arrowprops={"arrowstyle": "->", "color": blue, "lw": 1},
    )
    a.annotate(
        "−0.161 pp", xy=(0.05, marks[2][1]), xytext=(0.027, -0.083), color=blue, weight="bold"
    )
    b.set_xlim(0.84, 448)
    b.set_ylim(-0.234, 0.68)
    b.set_yticks([-0.2, 0, 0.2, 0.4, 0.6])
    b.set_xticks(
        [1, 2, 4, 8, 16, 32, 64, 128, 377], ["1", "2", "4", "8", "16", "32", "64", "128", "377"]
    )
    b.set_xlabel("Minimum retained candidate pairs per new bin", labelpad=10)
    b.vlines(ks, np.zeros(len(ks)), yk, color=np.where(yk > 0, orange, blue), lw=1.6)
    b.scatter(
        ks, yk, color=np.where(yk > 0, orange, blue), s=42, edgecolor="white", lw=0.8, zorder=3
    )
    for k, text, pos, color in [
        (8, "8 pairs can reverse the sign", (4.8, 0.49), orange),
        (9, "9 pairs guarantee a decline", (17, 0.284), blue),
    ]:
        b.annotate(
            text,
            xy=(k, yk[list(ks).index(k)]),
            xytext=pos,
            color=color,
            weight="bold",
            fontsize=9.5,
            arrowprops={
                "arrowstyle": "->",
                "color": color,
                "lw": 1,
                "shrinkB": 4,
                "relpos": (0.14, 0),
            },
        )
    fig.text(
        0.05,
        0.082,
        "A uses all pairs at each scale.  B allows data-dependent cuts inside the original bins.  "
        "The two vertical scales differ.",
        fontsize=9.3,
        color=muted,
    )
    fig.text(
        0.05,
        0.04,
        "Gaia eDR3   /   El-Badry, Rix & Heintz (2021), Zenodo 4435257   /   "
        "Reweighted by dainuofei   /   CC BY 4.0",
        fontsize=9,
        color=muted,
    )
    fig.savefig(path / "sensitivity.png", dpi=160, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    plot(Path(sys.argv[1]))
