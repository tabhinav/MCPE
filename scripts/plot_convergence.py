#!/usr/bin/env python3
"""Plot the Monte Carlo convergence study written by apps/convergence.cpp.

Reads results/convergence.csv (columns: num_paths,num_runs,rmse,mean_se,bias,seconds),
fits log10(RMSE) = log10(C) - slope * log10(N) by least squares, prints the fit,
and saves a log-log plot of RMSE and mean reported SE against N, with a slope -1/2
reference line.

Usage (from the project folder):
    python3 scripts/plot_convergence.py [input.csv] [output.png]
"""

import sys

import matplotlib

matplotlib.use("Agg")  # no display needed (WSL / headless)
import matplotlib.pyplot as plt
import matplotlib.ticker
import numpy as np

# Colours: first two categorical slots of the reference palette (CVD-validated pair).
RMSE_COLOR = "#257de0"  # blue
SE_COLOR = "#f47230"    # orange
REF_COLOR = "#666666"   # neutral grey for the theoretical reference line
TEXT_COLOR = "#191919"
MUTED_COLOR = "#666666"


def main() -> int:
    in_path = sys.argv[1] if len(sys.argv) > 1 else "results/convergence.csv"
    out_path = sys.argv[2] if len(sys.argv) > 2 else "results/convergence.png"

    data = np.genfromtxt(in_path, delimiter=",", names=True)
    n = data["num_paths"]
    rmse = data["rmse"]
    mean_se = data["mean_se"]
    bias = data["bias"]
    num_runs = int(data["num_runs"][0])

    # Least-squares fit in log-log space: log10(RMSE) = a + b * log10(N); RMSE = C * N^b.
    b, a = np.polyfit(np.log10(n), np.log10(rmse), 1)
    c = 10.0 ** a
    ratio = rmse / mean_se

    print(f"Input: {in_path}  ({len(n)} values of N, M = {num_runs} runs each)")
    print(f"Fitted slope      : {b:.4f}   (theory -0.5)")
    print(f"Fitted constant C : {c:.3f}    (RMSE ~ C / sqrt(N); theory = payoff s.d.)")
    print(f"RMSE / mean SE    : {ratio.min():.3f} to {ratio.max():.3f}")
    print(f"max |bias|        : {np.abs(bias).max():.6f}")

    fig, ax = plt.subplots(figsize=(7.5, 5.0), dpi=150)

    # Theoretical slope -1/2 line. Anchored at the first mean-SE point it would sit
    # exactly on top of the data, so it is drawn at half that level to stay visible:
    # only its slope matters, not its height.
    n_line = np.array([n.min(), n.max()])
    ref = 0.5 * mean_se[0] * np.sqrt(n[0] / n_line)
    ax.plot(n_line, ref, linestyle=(0, (4, 3)), linewidth=1.2, color=REF_COLOR,
            label="Slope $-1/2$ reference (shifted down)", zorder=1)

    ax.plot(n, mean_se, linewidth=2.0, color=SE_COLOR,
            label="Mean reported SE", zorder=2)
    ax.plot(n, rmse, linestyle="none", marker="o", markersize=7,
            markerfacecolor=RMSE_COLOR, markeredgecolor="white", markeredgewidth=1.5,
            label=f"RMSE vs Black-Scholes (fitted slope {b:.4f})", zorder=3)

    ax.set_xscale("log")
    ax.set_yscale("log")
    # Readable y ticks in plain decimals instead of a single 10^-1 label.
    y_ticks = [0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5]
    ax.yaxis.set_major_locator(matplotlib.ticker.FixedLocator(y_ticks))
    ax.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}"))
    ax.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax.set_xlabel("Number of paths N", color=TEXT_COLOR)
    ax.set_ylabel("Error in option price", color=TEXT_COLOR)
    ax.set_title(f"Monte Carlo convergence, European call (M = {num_runs:,} runs per N)",
                 color=TEXT_COLOR, fontsize=11, loc="left")

    # Recessive grid and axes.
    ax.grid(True, which="major", color="#e6e6e6", linewidth=0.8)
    ax.grid(True, which="minor", color="#f3f3f3", linewidth=0.5)
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color("#bbbbbb")
    ax.tick_params(colors=MUTED_COLOR, which="both")

    ax.legend(frameon=False, fontsize=9, labelcolor=TEXT_COLOR, loc="upper right")

    fig.tight_layout()
    fig.savefig(out_path)
    print(f"Wrote {out_path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
