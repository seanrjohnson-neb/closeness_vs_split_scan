#!/usr/bin/env python3
"""Scaling figure and exponent table for the synthetic size series.

Top row: wall time against size, on log-log axes, one panel per series:
  A  nodes, with a fixed pair fraction (E ~ n^2)
  B  nodes, with a fixed mean degree (E ~ n)
  C  edges, with n fixed at 10k

Bottom row: the closeness/split-event time ratio. Above 1 means split events are faster.

Writes:
  figures/scaling.{png,svg}
  results/scaling/exponents.tsv  fitted log-log slope per method and series
  results/scaling/summary.tsv    per-network timings and ratios
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

from bench_scaling import SERIES
from common import FIGURES, OUT, RESULTS
from plot_comparison import T, style

SC = RESULTS / "scaling"


def methods_and_ratios(nt: int, cores: int):
    """Plotted series and ratios; nt = closeness thread count, cores = domainatoredux's pool."""
    methods = [
        # key, label, colour, filled, marker, linestyle
        ("closeness_rs/threads1", "Closeness, Rust, 1 thread", T["orange"], False, "o", (0, (4, 2))),
        (f"closeness_rs/threads{nt}", f"Closeness, Rust, {nt} threads", T["orange"], True, "o", "-"),
        ("domainator_py/matrix_report", "Split events, domainator matrix_report (Python, 1 thread)",
         T["blue"], True, "o", "-"),
        ("domainator_rs/matrix_report", f"Split events, domainatoredux matrix_report ({cores} threads)",
         T["aqua"], True, "o", "-"),
        ("domainator_rs/build_ssn_threads1", "Split events, domainatoredux build_ssn (1 thread)",
         T["aqua"], False, "s", (0, (4, 2))),
        ("domainator_rs/build_ssn", f"Split events, domainatoredux build_ssn ({cores} threads)",
         T["aqua"], True, "s", "-"),
    ]
    ratios = [
        ("closeness_rs/threads1", "domainator_rs/build_ssn_threads1",
         "Rust vs Rust, 1 thread each (closeness ÷ build_ssn)", T["aqua"], (0, (4, 2))),
        (f"closeness_rs/threads{nt}", "domainator_rs/build_ssn",
         "Rust vs Rust, all threads each (closeness ÷ build_ssn)", T["aqua"], "-"),
        (f"closeness_rs/threads{nt}", "domainator_py/matrix_report",
         f"Closeness on {nt} threads ÷ Python matrix_report", T["blue"], "-"),
    ]
    return methods, ratios


XAXIS = {"A": ("nodes", "Nodes  (pair fraction 0.3, E ∝ n²)"),
         "B": ("nodes", "Nodes  (mean degree 1000, E ∝ n)"),
         "C": ("edges", "Edges  (n = 10,000)")}
TITLES = {"A": "A · more sequences, same family", "B": "B · more nodes, same degree",
          "C": "C · more edges, same nodes"}


def fmt_n(v):
    return f"{v/1e6:.2g}M" if v >= 1e6 else f"{v/1e3:.2g}k"


def fit(x, y):
    """Log-log least-squares slope and R^2 over the finite points."""
    ok = np.isfinite(x) & np.isfinite(y) & (y > 0)
    if ok.sum() < 2:
        return float("nan"), float("nan")
    lx, ly = np.log(x[ok]), np.log(y[ok])
    b, a = np.polyfit(lx, ly, 1)
    res = ly - (a + b * lx)
    ss = ((ly - ly.mean()) ** 2).sum()
    return float(b), float(1 - (res ** 2).sum() / ss) if ss > 0 else float("nan")


def slope(x, y):
    return fit(x, y)[0]


R2_MIN = 0.97   # only label a slope when the curve is close to a power law


def spread(ys, gap):
    """Nudge sorted log-y label positions apart by at least `gap` (decades)."""
    order = np.argsort(ys)
    out = np.array(ys, float)
    for i in range(1, len(order)):
        if out[order[i]] - out[order[i - 1]] < gap:
            out[order[i]] = out[order[i - 1]] + gap
    return out


def main() -> int:
    runs = pd.read_csv(SC / "timing_runs.tsv", sep="\t")
    nets = pd.read_csv(SC / "networks.tsv", sep="\t").set_index("network")
    nt = int(runs[runs.method == "closeness_rs"].variant.str.extract(r"threads(\d+)")[0].astype(int).max())
    hw = json.loads((OUT / "system.json").read_text())["hardware"]
    METHODS, RATIOS = methods_and_ratios(nt, int(hw.get("physical_cores") or hw["logical_cpus"]))
    runs["key"] = runs.method + "/" + runs.variant
    wide = runs.groupby(["network", "key"]).wall_s.median().unstack()
    wide = nets.join(wide)
    for num, den, *_ in RATIOS:
        wide[f"{num} / {den}"] = wide[num] / wide[den]
    wide.to_csv(SC / "summary.tsv", sep="\t")

    exps = []
    for s, members in SERIES.items():
        d = wide.loc[[m for m in members if m in wide.index]]
        xcol = XAXIS[s][0]
        for key, *_ in METHODS:
            if key in d:
                b, r2 = fit(d[xcol].to_numpy(float), d[key].to_numpy(float))
                exps.append(dict(series=s, x=xcol, quantity=key, exponent=b, r2=r2))
        for num, den, *_ in RATIOS:
            c = f"{num} / {den}"
            exps.append(dict(series=s, x=xcol, quantity=c, exponent=slope(d[xcol].to_numpy(float), d[c].to_numpy(float))))
        exps.append(dict(series=s, x=xcol, quantity="edges", exponent=slope(d[xcol].to_numpy(float), d.edges.to_numpy(float))))
        exps.append(dict(series=s, x=xcol, quantity="bfs_work_total", exponent=slope(d[xcol].to_numpy(float), d.bfs_work_total.to_numpy(float))))
    exps = pd.DataFrame(exps)
    exps.to_csv(SC / "exponents.tsv", sep="\t", index=False)

    fig, axes = plt.subplots(2, 3, figsize=(13.0, 8.2), sharex="col",
                             gridspec_kw=dict(height_ratios=[1.6, 1], hspace=0.12, wspace=0.22))
    fig.patch.set_facecolor(T["page"])
    for col, (s, members) in enumerate(SERIES.items()):
        d = wide.loc[[m for m in members if m in wide.index]].sort_values(XAXIS[s][0])
        x = d[XAXIS[s][0]].to_numpy(float)
        top, bot = axes[0, col], axes[1, col]
        for ax in (top, bot):
            style(ax)
            ax.set_xscale("log")
            ax.grid(True, axis="x", color=T["grid"], linewidth=0.8)
        top.set_yscale("log")
        top.set_title(TITLES[s], fontsize=10.5, color=T["ink"], loc="left")
        labels = []
        for key, label, c, filled, mk, ls in METHODS:
            if key not in d:
                continue
            y = d[key].to_numpy(float)
            top.plot(x, y, color=c, linestyle=ls, linewidth=2, marker=mk, markersize=7,
                     markerfacecolor=c if filled else T["surface"], markeredgecolor=c,
                     markeredgewidth=1.6, zorder=3)
            row = exps[(exps.series == s) & (exps.quantity == key)].iloc[0]
            # label only curves that reach the right edge and are close to a power law
            if np.isfinite(y[-1]) and row.r2 >= R2_MIN:
                labels.append((np.log10(y[-1]), f"∝ x^{row.exponent:.1f}"))
        if labels:
            ys = spread([v for v, _ in labels], gap=0.16)
            for yl, (_, txt) in zip(ys, labels):
                top.text(x[-1] * 1.09, 10 ** yl, txt, va="center", fontsize=7.5, color=T["secondary"])
        bot.axhline(1, color=T["baseline"], linewidth=1.2, zorder=1)
        for num, den, label, c, ls in RATIOS:
            r = d[f"{num} / {den}"].to_numpy(float)
            bot.plot(x, r, color=c, linestyle=ls, linewidth=2, marker="o", markersize=6,
                     markerfacecolor=c if ls == "-" else T["surface"], markeredgecolor=c,
                     markeredgewidth=1.4, zorder=3)
        bot.set_yscale("log")
        bot.set_xlabel(XAXIS[s][1], fontsize=9, color=T["ink"])
        ticks = x
        bot.set_xticks(ticks)
        lc = d["largest_at_base"].to_numpy(float)
        bot.set_xticklabels([f"{fmt_n(v)}\n[{fmt_n(c)}]" for v, c in zip(ticks, lc)], fontsize=8)
        bot.minorticks_off()
        top.minorticks_off()
        if col == 0:
            top.set_ylabel("Wall time (s), matrix load included", fontsize=9.5, color=T["ink"])
            bot.set_ylabel("Closeness ÷ split events\n(> 1: split events faster)", fontsize=9, color=T["ink"])
    # shared y limits per row for comparability
    for row in (0, 1):
        lo = min(a.get_ylim()[0] for a in axes[row])
        hi = max(a.get_ylim()[1] for a in axes[row])
        for a in axes[row]:
            a.set_ylim(lo, hi)
    for a in axes[0]:
        a.set_xlim(a.get_xlim()[0], a.get_xlim()[1] * 1.6)   # room for exponent labels
    h1 = [Line2D([], [], color=c, linestyle=ls, linewidth=2, marker=mk, markersize=7,
                 markerfacecolor=c if f else T["surface"], markeredgecolor=c, markeredgewidth=1.6,
                 label=l) for _, l, c, f, mk, ls in METHODS]
    leg = fig.legend(handles=h1, loc="upper left", bbox_to_anchor=(0.055, 0.90), ncol=3,
                     frameon=False, fontsize=8.5, handlelength=2.6, columnspacing=1.4)
    for tx in leg.get_texts():
        tx.set_color(T["secondary"])
    h2 = [Line2D([], [], color=c, linestyle=ls, linewidth=2, marker="o", markersize=6,
                 markerfacecolor=c if ls == "-" else T["surface"], markeredgecolor=c,
                 markeredgewidth=1.4, label=l) for _, _, l, c, ls in RATIOS]
    leg2 = fig.legend(handles=h2, loc="lower center", bbox_to_anchor=(0.53, 0.0), ncol=3,
                      frameon=False, fontsize=8.5, columnspacing=2.5)
    for tx in leg2.get_texts():
        tx.set_color(T["secondary"])
    fig.text(0.055, 0.985, "Scaling of a closeness sweep vs. a split-event scan (synthetic SSNs)",
             fontsize=13, fontweight="bold", color=T["ink"], va="top")
    fig.text(0.055, 0.952, "Same hierarchical family model and GH51 score distribution throughout; "
             "176 thresholds (1e-5 … 1e-180).  Slope labels give the fitted log-log exponent where the fit has R² ≥ 0.97.\n"
             "[ ] under each tick: size of the largest connected component at 1e-5. Closeness cost follows component size, "
             "not total n, which is why B and C are not straight lines.",
             fontsize=8.5, color=T["secondary"], va="top")
    fig.subplots_adjust(left=0.075, right=0.985, top=0.815, bottom=0.13)
    for ext in ("png", "svg"):
        fig.savefig(FIGURES / f"scaling.{ext}", dpi=200, facecolor=T["page"])
    plt.close(fig)
    with pd.option_context("display.width", 250):
        print(exps.pivot_table(index="quantity", columns="series", values="exponent").round(2))
    print("wrote figures/scaling.png/.svg")
    return 0


if __name__ == "__main__":
    sys.exit(main())
