"""Plot the shock tube with gauge effects (BHAC paper, Sect. 3.1).

Reads the final oneblock snapshots output/<case>0001.blk (primitive
variables, written by `./agile -i agile.par case_<case>.par`), maps every
case to the Minkowski frame,

    T = alpha t,   X = sqrt(gamma_11) (x + beta^x t),
    v_hat^i = sqrt(gamma_ii) u^i / W,   B_hat^i = sqrt(gamma_ii) B^i,

and compares it with case A. Writes output/gauge_shock_tube.png and
output/gauge_shock_tube_diff.png and prints the L1 differences to case A.

Usage (from this directory):  python plot_gauge.py
"""
import glob
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "output")

# alpha, beta^x, gamma_11, gamma_22, gamma_33 (paper Table 3)
GAUGES = {
    "A": (1.0, 0.0, 1.0, 1.0, 1.0),
    "B": (2.0, 0.0, 1.0, 1.0, 1.0),
    "C": (1.0, 0.4, 1.0, 1.0, 1.0),
    "D": (1.0, 0.0, 4.0, 1.0, 1.0),
    "E": (1.0, 0.0, 1.0, 4.0, 1.0),
    "F": (2.0, 0.4, 4.0, 9.0, 1.0),
}
# reference case A as a neutral line; B-F in categorical order, each with its
# own marker so identity does not rest on colour alone
STYLE = {
    "B": ("#257de0", "o"),
    "C": ("#f47230", "s"),
    "D": ("#00b894", "^"),
    "E": ("#f2a600", "D"),
    "F": ("#ee7fac", "v"),
}
REF_COLOR = "#333333"
TEXT = "#333333"
GRID = "#e5e5e5"


def read_oneblock(path):
    """Header names, time and the rows of a convert_type='oneblock' file."""
    with open(path) as f:
        names = f.readline().split()
        f.readline()                      # ncells1 ncells2 ncells3
        time = float(f.readline())
        data = np.loadtxt(f)
    return names, time, data


def load_case(case):
    files = sorted(glob.glob(os.path.join(OUT, f"{case}[0-9][0-9][0-9][0-9].blk")))
    if not files:
        return None
    names, t, d = read_oneblock(files[-1])
    col = {n: i for i, n in enumerate(names)}
    # 1D: keep the first transverse cell, sort along x
    d = d[(d[:, 1] == d[0, 1]) & (d[:, 2] == d[0, 2])]
    d = d[np.argsort(d[:, 0])]

    alpha, beta1, g11, g22, g33 = GAUGES[case]
    x = d[:, 0]
    u1, u2, u3 = d[:, col["u1"]], d[:, col["u2"]], d[:, col["u3"]]
    lfac = np.sqrt(1.0 + g11 * u1**2 + g22 * u2**2 + g33 * u3**2)
    return {
        "T": alpha * t,
        "X": np.sqrt(g11) * (x + beta1 * t),
        r"$\rho$": d[:, col["rho"]],
        r"$p$": d[:, col["p"]],
        r"$\Gamma$": lfac,
        r"$\hat v^x$": np.sqrt(g11) * u1 / lfac,
        r"$\hat v^y$": np.sqrt(g22) * u2 / lfac,
        r"$\hat B^y$": np.sqrt(g22) * d[:, col["b2"]],
    }


def style_axes(ax):
    ax.grid(True, color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color("#999999")
    ax.tick_params(colors=TEXT, labelsize=9)


def main():
    cases = {c: load_case(c) for c in GAUGES}
    missing = [c for c in cases if cases[c] is None]
    cases = {c: s for c, s in cases.items() if s is not None}
    if "A" not in cases:
        sys.exit(f"no snapshot of the reference case A in {OUT}")
    if missing:
        print("not (yet) available, skipped:", ", ".join(missing))
    style = {c: v for c, v in STYLE.items() if c in cases}
    ref = cases["A"]
    quantities = [k for k in ref if k not in ("T", "X")]

    print("Minkowski time T = alpha t of each snapshot:",
          ", ".join(f"{c} {cases[c]['T']:.4f}" for c in cases))

    # --- profiles --------------------------------------------------------
    fig, axes = plt.subplots(2, 3, figsize=(13, 7.2), sharex=True)
    for ax, q in zip(axes.flat, quantities):
        ax.plot(ref["X"], ref[q], color=REF_COLOR, linewidth=1.5,
                label="A (reference)", zorder=1)
        for k, (c, (color, marker)) in enumerate(style.items()):
            s = cases[c]
            # sparse markers, phase-shifted per case so they do not hide each other
            sl = slice(5 * k, None, 28)
            ax.plot(s["X"][sl], s[q][sl], linestyle="none", marker=marker,
                    markersize=5, markerfacecolor=color,
                    markeredgecolor="white", markeredgewidth=0.6,
                    label=c, zorder=2)
        ax.set_ylabel(q, color=TEXT, fontsize=11)
        style_axes(ax)
    for ax in axes[1]:
        ax.set_xlabel(r"$X = \sqrt{\gamma_{11}}\,(x + \beta^x t)$", color=TEXT)
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.suptitle("Shock tube with gauge effects at T = 0.4: case"
                 + ("s " if len(cases) > 1 else " ") + ", ".join(cases)
                 + " in the Minkowski frame", color=TEXT, y=0.985, fontsize=12)
    fig.legend(handles, labels, loc="upper center", ncol=6, frameon=False,
               fontsize=10, bbox_to_anchor=(0.5, 0.95))
    fig.tight_layout(rect=(0, 0, 1, 0.90))
    path = os.path.join(OUT, "gauge_shock_tube.png")
    fig.savefig(path, dpi=150)
    print("wrote", path)

    if not style:
        return

    # --- differences to case A ------------------------------------------
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.2), sharex=True)
    for ax, q in zip(axes, [r"$\rho$", r"$\hat B^y$"]):
        for c, (color, marker) in style.items():
            s = cases[c]
            inside = (s["X"] >= ref["X"][0]) & (s["X"] <= ref["X"][-1])
            diff = np.abs(s[q][inside] - np.interp(s["X"][inside], ref["X"], ref[q]))
            ax.semilogy(s["X"][inside], np.maximum(diff, 1e-17), color=color,
                        linewidth=1.2, label=c)
        ax.set_ylabel(r"$|$" + q + r"$ - $" + q + r"$_A|$", color=TEXT)
        ax.set_xlabel(r"$X$", color=TEXT)
        style_axes(ax)
    axes[0].legend(frameon=False, ncol=5, fontsize=9, loc="upper left")
    fig.suptitle("Difference to case A (case A interpolated to each case's X)",
                 color=TEXT, fontsize=12)
    fig.tight_layout()
    path = os.path.join(OUT, "gauge_shock_tube_diff.png")
    fig.savefig(path, dpi=150)
    print("wrote", path)

    # --- table -----------------------------------------------------------
    print()
    print("L1 difference to case A (mean |q - q_A| over the overlap in X):")
    print("case " + "".join(f"{q.strip('$').replace(chr(92), ''):>12}" for q in quantities))
    for c in style:
        s = cases[c]
        inside = (s["X"] >= ref["X"][0]) & (s["X"] <= ref["X"][-1])
        row = []
        for q in quantities:
            d = np.abs(s[q][inside] - np.interp(s["X"][inside], ref["X"], ref[q]))
            row.append(f"{d.mean():12.3e}")
        print(f"  {c}  " + "".join(row))


if __name__ == "__main__":
    main()
