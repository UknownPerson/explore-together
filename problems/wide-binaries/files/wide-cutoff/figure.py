"""Plot sampled values of the certified thermal formula, without simulation.
Python, python-flint and Matplotlib. dainuofei, CC BY 4.0.
"""

import argparse
from fractions import Fraction as F

import matplotlib
from flint import ctx
from thermal import Kernel, root

matplotlib.use("Agg")
from matplotlib import pyplot as plt


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", help="output PNG file")
    args = parser.parse_args()
    ctx.prec = 304
    k = Kernel(120)

    # gamma = -1/2 gives m=2. All points are sampled at rational x.
    def ratio(d, x):
        return float(k.tail(2, x, d) / base[d])

    base = {d: k.tail(2, 0, d) for d in (F(1), F(36, 25))}
    navy, blue, rust, grey = "#152d44", "#006b83", "#bd4a20", "#4d657b"
    matplotlib.rcParams.update(
        {"font.family": "DejaVu Sans", "font.size": 12, "text.color": navy, "axes.labelcolor": navy}
    )
    fig, (a, b) = plt.subplots(1, 2, figsize=(12, 5.15))
    fig.subplots_adjust(left=0.07, right=0.979, wspace=0.265, bottom=0.21, top=0.77)
    fig.text(
        0.026,
        0.91,
        "Fast projected orbits near a semimajor-axis cutoff",
        ha="left",
        fontsize=18,
        weight="bold",
    )
    fig.text(
        0.026,
        0.844,
        r"Newtonian two-body model    /    Full thermal eccentricities    /    $dN/da \propto a^{-1/2}$",
        color=grey,
        fontsize=12,
    )
    for ax in (a, b):
        ax.spines[["top", "right", "left"]].set_visible(False)
        ax.spines["bottom"].set_color("#b1c0cb")
        ax.tick_params(axis="both", colors=grey, length=0, pad=7, labelsize=11)
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#d9e1e7", linewidth=0.85)
        ax.set_xlabel(r"$x=s/a_{\rm max}$", fontsize=13, labelpad=7)

    grid = [F(i, 400) for i in range(401)]
    for d, style, c, label in ((F(36, 25), "--", rust, "u > 1.2"), (1, "-", blue, "u > 1")):
        a.plot(
            [float(x) for x in grid],
            [ratio(d, x) for x in grid],
            style,
            color=c,
            label=label,
            lw=2.7,
        )
    a.set_xlim(0, 1.01)
    a.set_ylim(-0.025, 1.07)
    a.set_yticks([i / 4 for i in range(5)])
    a.set_title("Tail probability / uncut value", fontsize=13, weight="bold", loc="left", pad=8)
    a.legend(loc="upper right", frameon=False, fontsize=11)
    a.scatter([0.56, 1], [0, 0], s=35, color=[rust, blue], zorder=4, clip_on=False)
    a.text(0.56, 0.058, "0.56", ha="center", va="bottom", fontsize=11, color=rust)
    b.set_title("Relative change for u > 1", fontsize=13, weight="bold", loc="left", pad=8)
    grid = [F(i, 4000) for i in range(401)]
    gain = [100 * (ratio(1, x) - 1) for x in grid]
    xs = [float(x) for x in grid]
    b.fill_between(
        xs, gain, 0, where=[y >= 0 for y in gain], color=blue, alpha=0.10, interpolate=True
    )
    b.axhline(0, color=grey, lw=1)
    b.plot(xs, gain, lw=2.7, color=blue)
    lo, hi, top = k.maximum(2, 1, 55)
    xm, ym = float((lo + hi) / 2), 100 * float(top / base[1] - 1)
    zero = float(root(lambda x: k.tail(2, x, 1) - base[1], hi, 1, 55)[0])
    b.plot([xm, xm], [0, ym], lw=1, ls=":", color=blue)
    b.scatter([xm, zero], [ym, 0], color=blue, s=36, zorder=4)
    b.text(xm, ym + 0.038, f"+{ym:.3f}%", ha="center", color=blue, weight="bold")
    b.text(xm, 0.02, f"{xm:.3f}", ha="center", fontsize=11, color=blue)
    b.text(zero - 0.002, -0.068, f"{zero:.3f}", ha="right", fontsize=11, color=grey)
    b.set_xlim(0, 0.10)
    b.set_ylim(-0.235, 0.397)
    b.set_yticks(
        [-0.2, -0.1, 0, 0.1, 0.2, 0.3], ["−0.2%", "−0.1%", "0%", "+0.1%", "+0.2%", "+0.3%"]
    )
    fig.text(
        0.026,
        0.029,
        "Each baseline is the limit at x = 0. The right panel enlarges the first tenth of the horizontal axis.",
        color=grey,
        fontsize=10.8,
    )
    fig.savefig(args.output, dpi=155, metadata={"Author": "dainuofei", "License": "CC BY 4.0"})
    plt.close(fig)


if __name__ == "__main__":
    main()
