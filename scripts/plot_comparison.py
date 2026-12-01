#!/usr/bin/env python3
"""Per-network figure: closeness curve vs. domainator's split-event plot.

Three panels sharing the x axis (-log10 e-value threshold; edges kept where
score > t):

  1  average closeness (Hornung & Terrapon) with the paper's chosen optima;
     with --degree-bound, also its O(E) degree bound, shading the gap between
     them (the path tier, the part only all-pairs BFS gives)
  2  closeness change per step, colored by whether domainator records a split
     of >= k nodes in that step, a smaller split, or none
  3  domainator split events: one stem per split threshold up to its largest
     single merge (min_child), one bead per distinct merge size, overlaid with
     the moving sum of split size (5 % window) on a right-hand axis

Also writes figures/information_summary.{png,svg}: one small-multiple bar panel
per summary measure across all networks.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np
import pandas as pd

from common import load_config, RESULTS, FIGURES

T = dict(surface="#ffffff", page="#ffffff", ink="#0b0b0b", secondary="#52514e",
         muted="#898781", grid="#e1e0d9", baseline="#c3c2b7",
         blue="#2a78d6", orange="#eb6834", aqua="#1baf7a")


def blend(color: str, toward: str, amount: float) -> str:
    a = [int(color[i:i + 2], 16) for i in (1, 3, 5)]
    b = [int(toward[i:i + 2], 16) for i in (1, 3, 5)]
    return "#" + "".join(f"{round(x * (1 - amount) + y * amount):02x}" for x, y in zip(a, b))


# One symbol per tool, shared by every figure: color = method (blue closeness, aqua split
# events), marker = implementation, hollow marker / dashed line = 1 thread, pale fill =
# extrapolated from sampled thresholds or sources.
TOOLS = {
    "closeness_networkx": (T["blue"], "^"),
    "closeness_scipy": (T["blue"], "s"),
    "closeness_rs": (T["blue"], "o"),
    "domainator_py": (T["aqua"], "s"),
    "domainator_rs/matrix_report": (T["aqua"], "o"),
    "domainator_rs/build_ssn": (T["aqua"], "D"),
}
DASHED = (0, (4, 2))


def tool_style(tool: str, threads1: bool, extrapolated: bool = False, markersize: float = 7) -> dict:
    """Line2D/plot keyword arguments for one tool's series."""
    c, mk = TOOLS[tool]
    face = blend(c, T["surface"], 0.6) if extrapolated else (T["surface"] if threads1 else c)
    return dict(color=c, marker=mk, markersize=markersize, markerfacecolor=face,
                markeredgecolor=c, markeredgewidth=1.6, linestyle=DASHED if threads1 else "-")


def style(ax):
    ax.set_facecolor(T["surface"])
    ax.grid(True, axis="y", color=T["grid"], linewidth=0.8, zorder=0)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(T["baseline"])
    ax.tick_params(colors=T["muted"], labelsize=8.5, length=0)


def ylabel(ax, text):
    ax.set_ylabel(text, fontsize=9.5, color=T["ink"], labelpad=8)


def moving_sum(thr, imp, lo, hi, frac=0.05, points=800):
    half = frac * (hi - lo) / 2
    g = np.linspace(lo, hi, points)
    return g, np.array([imp[(thr >= x - half) & (thr <= x + half)].sum() for x in g])


def legend_above(ax, handles, handlelength=1.6):
    leg = ax.legend(handles=handles, loc="lower left", bbox_to_anchor=(0.0, 0.98), frameon=False,
                    fontsize=8, ncol=len(handles), handlelength=handlelength, borderpad=0.1)
    for tx in leg.get_texts():
        tx.set_color(T["secondary"])


def direct_label(ax, x, y, text, color):
    ax.annotate(text, xy=(x, y), xytext=(4, 0), textcoords="offset points",
                fontsize=8.5, color=T["secondary"], va="center", ha="left")
    ax.plot([x], [y], marker="o", markersize=4, color=color, zorder=5)


def network_figure(fam: str, net: dict, k: int, outdir: Path, grid_max: float,
                   degree_bound: bool = False):
    sw = pd.read_csv(RESULTS / f"closeness/{fam}.tsv", sep="\t")
    st = pd.read_csv(RESULTS / f"steps/{fam}.tsv", sep="\t")
    ev = pd.read_csv(RESULTS / f"splits/{fam}.split_events.tsv", sep="\t")
    lo, hi = float(sw.threshold.min()), float(grid_max)
    ev = ev[(ev.threshold_value > lo) & (ev.threshold_value <= hi)]

    fig, axes = plt.subplots(3, 1, figsize=(9.6, 8.4), sharex=True,
                             gridspec_kw=dict(height_ratios=[2.0, 1.2, 2.0], hspace=0.24))
    fig.patch.set_facecolor(T["page"])
    for ax in axes:
        style(ax)
        for opt in net.get("paper_optima", []):
            ax.axvline(opt, color=T["baseline"], linewidth=1.0, linestyle=(0, (4, 3)), zorder=1)

    n, m = int(sw.number_nodes.iloc[0]), int(sw.number_edges.iloc[0])
    fig.text(0.07, 0.97, f"{fam}: closeness centrality vs. domainator split events",
             fontsize=14, fontweight="bold", color=T["ink"], ha="left", va="top")
    fig.text(0.07, 0.94,
             f"{n:,} nodes, {m:,} edges at 1e-{lo:g}.  Dashed lines: thresholds the paper "
             f"chose ({', '.join(f'1e-{o}' for o in net.get('paper_optima', []))}).\n"
             f"Closeness computed at {len(sw)} thresholds (1e-{lo:g} … 1e-{sw.threshold.max():g}, "
             f"one per integer −log10(e)); split events are exact at every threshold.",
             fontsize=9, color=T["secondary"], ha="left", va="top", linespacing=1.5)

    t = sw.threshold.to_numpy()
    c = sw.average_closeness.to_numpy()

    ax = axes[0]
    if degree_bound:
        d = sw.closeness_degree_bound.to_numpy()
        ax.fill_between(t, c, d, color=blend(T["orange"], T["surface"], 0.8), linewidth=0, zorder=2)
        ax.plot(t, d, color=T["orange"], linewidth=2.0, zorder=3)
        # fixed order: upper bound first, exact closeness last
        legend_above(ax, [Line2D([], [], color=T["orange"], linewidth=2.0, label="degree bound, O(E)"),
                          Line2D([], [], color=T["blue"], linewidth=2.0, label="closeness (BFS)")])
    ax.plot(t, c, color=T["blue"], linewidth=2.0, zorder=4)
    for opt in net.get("paper_optima", []):
        i = np.flatnonzero(np.isclose(t, opt))
        if len(i):
            ax.plot([opt], [c[i[0]]], marker="o", markersize=6, color=T["blue"],
                    markeredgecolor=T["surface"], markeredgewidth=1.5, zorder=5)
    for opt in net.get("paper_optima", []):
        # label each paper optimum in the empty band above 1.0, clear of both curves
        ax.annotate(f"1e-{opt}", xy=(opt, 1.06), xytext=(3, 0), textcoords="offset points",
                    ha="left", va="center", fontsize=8.5, color=T["secondary"])
    ylabel(ax, "Average closeness")
    ax.set_ylim(min(0, c.min()) - 0.03, 1.12)

    ax = axes[1]
    big = st[f"split_ge{k}"].to_numpy()
    anyk = st.split_any.to_numpy()
    # bars are closeness values, so closeness blue; shade says which split class the step holds
    small = blend(T["blue"], T["surface"], 0.55)
    colors = np.where(big, T["blue"], np.where(anyk, small, T["muted"]))
    ax.bar(st.t_to, st.dC, width=0.8, color=colors, zorder=3, linewidth=0)
    ax.axhline(0, color=T["baseline"], linewidth=1.0, zorder=2)
    ylabel(ax, "Δ closeness\nper step")
    legend_above(ax, [Patch(color=T["blue"], label=f"step holds a split ≥{k} nodes"),
                      Patch(color=small, label=f"only splits <{k}"),
                      Patch(color=T["muted"], label="no split")], handlelength=1.2)

    ax = axes[2]
    stem = blend(T["aqua"], T["surface"], 0.38)
    ax.vlines(ev.threshold_value, 0, ev.largest_merge, color=stem, linewidth=1.4, zorder=3)
    bx, by = [], []
    for _, e in ev.iterrows():
        for size in json.loads(e.merge_size_counts):
            bx.append(e.threshold_value)
            by.append(int(size))
    ax.plot(bx, by, linestyle="none", marker="o", markersize=3.2, color=T["aqua"],
            markeredgewidth=0, zorder=4)
    g, tot = moving_sum(ev.threshold_value.to_numpy(), ev.merge_impact.to_numpy(), lo, hi)
    ax.set_ylim(0, max(ev.largest_merge.max(), 10) * 1.15)
    ylabel(ax, "Split size, nodes\n(min_child)")
    # moving sum on its own right-hand axis: it adds up many splits, so its scale differs
    ax2 = ax.twinx()
    ax2.plot(g, tot, color=T["secondary"], linewidth=1.6, zorder=5)
    ax2.set_ylim(0, max(tot.max(), 1) * 1.15)
    for sp in ("top", "left", "bottom"):
        ax2.spines[sp].set_visible(False)
    ax2.spines["right"].set_color(T["baseline"])
    ax2.tick_params(colors=T["muted"], labelsize=8.5, length=0)
    ax2.set_ylabel("Moving sum of split size,\nnodes (5% window)", fontsize=9.5,
                   color=T["ink"], labelpad=10, rotation=270, va="bottom")
    top = ev.nlargest(4, "largest_merge")
    for _, e in top.iterrows():
        ax.annotate(f"{int(e.largest_merge)}", xy=(e.threshold_value, e.largest_merge),
                    xytext=(0, 3), textcoords="offset points", ha="center", fontsize=8,
                    color=T["secondary"], zorder=6,
                    bbox=dict(boxstyle="square,pad=0.1", fc=T["surface"], ec="none"))
    legend_above(ax, [Line2D([], [], color=stem, linewidth=1.4, marker="o", markersize=3.2,
                             markerfacecolor=T["aqua"], markeredgewidth=0,
                             label="split (min_child), one bead per merge"),
                      Line2D([], [], color=T["secondary"], linewidth=1.6,
                             label="moving sum, 5% window")])
    ax.set_xlim(lo, hi)
    ax.set_xlabel("Threshold, −log10(e-value)  (edges kept where e < 10^−t)",
                  fontsize=9.5, color=T["ink"], labelpad=6)
    fig.subplots_adjust(left=0.11, right=0.90, top=0.87, bottom=0.07)
    for ext in ("png", "svg"):
        out = outdir / f"{fam}.comparison.{ext}"
        fig.savefig(out, dpi=200, facecolor=T["page"])
    plt.close(fig)
    print(f"wrote {outdir}/{fam}.comparison.png/.svg")


def summary_figure(outdir: Path, k: int):
    s = pd.read_csv(RESULTS / "information_summary.tsv", sep="\t").sort_values("edges")
    panels = [
        (f"q1_ge{k}_share_on_nonsplit_steps", f"Closeness movement on steps\nwith no split ≥{k} nodes", "{:.0%}", (0, 1)),
        ("q4_largest_silent_decline", f"Largest closeness decline\nwith no split ≥{k} nodes", "{:.2f}", None),
        ("q3_corr_step_dC_dD", "Step-change correlation,\ncloseness vs. degree bound", "{:.2f}", (0, 1)),
        ("q3_path_tier_max", "Largest path-tier gap\n(degree bound − closeness)", "{:.2f}", None),
    ]
    fig, axes = plt.subplots(1, len(panels), figsize=(12.5, 3.6), sharey=True)
    fig.patch.set_facecolor(T["page"])
    y = np.arange(len(s))
    for ax, (col, title, fmt, lim) in zip(axes, panels):
        style(ax)
        ax.grid(True, axis="x", color=T["grid"], linewidth=0.8)
        ax.grid(False, axis="y")
        v = s[col].to_numpy(dtype=float)
        ax.barh(y, v, height=0.6, color=T["blue"], zorder=3)
        ax.axvline(0, color=T["baseline"], linewidth=1.0, zorder=4)
        for yi, vi in zip(y, v):
            ax.annotate(fmt.format(vi), xy=(vi, yi), xytext=(3 if vi >= 0 else -3, 0),
                        textcoords="offset points", va="center",
                        ha="left" if vi >= 0 else "right", fontsize=8, color=T["secondary"])
        ax.set_title(title, fontsize=9.5, color=T["ink"], loc="left")
        if lim:
            ax.set_xlim(*lim)
        else:
            lo_, hi_ = min(v.min(), 0), max(v.max(), 0)
            pad = 0.25 * (hi_ - lo_)
            ax.set_xlim(lo_ - (pad if lo_ < 0 else 0), hi_ + (pad if hi_ > 0 else 0))
    axes[0].set_yticks(y)
    axes[0].set_yticklabels([f"{f}  ({e/1e6:.1f}M edges)" for f, e in zip(s.network, s.edges)],
                            fontsize=8.5, color=T["ink"])
    fig.text(0.01, 0.98, "What closeness adds beyond the split-event plot",
             fontsize=13, fontweight="bold", color=T["ink"], va="top")
    fig.subplots_adjust(left=0.15, right=0.98, top=0.78, bottom=0.08, wspace=0.12)
    for ext in ("png", "svg"):
        fig.savefig(outdir / f"information_summary.{ext}", dpi=200, facecolor=T["page"])
    plt.close(fig)
    print(f"wrote {outdir}/information_summary.png/.svg")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--networks", nargs="*")
    ap.add_argument("--min-split", type=int, default=10)
    ap.add_argument("--degree-bound", action="store_true",
                    help="also draw closeness's O(E) degree bound and shade the gap to closeness")
    args = ap.parse_args(argv)
    cfg = load_config()
    outdir = FIGURES
    outdir.mkdir(exist_ok=True)
    for fam in args.networks or list(cfg["networks"]):
        network_figure(fam, cfg["networks"][fam], args.min_split, outdir, cfg["grid_max"],
                       degree_bound=args.degree_bound)
    summary_figure(outdir, args.min_split)
    return 0


if __name__ == "__main__":
    sys.exit(main())
