#!/usr/bin/env python3
"""Scaling figure and exponent table for the synthetic size series.

Top row: wall time against size, on log-log axes, one panel per series:
  A  nodes, with a fixed pair fraction (E ~ n^2)
  B  nodes, with a fixed mean degree (E ~ n)
  C  edges, with n fixed at 10k

Bottom row: the closeness/split-event time ratio. Above 1 means split events are faster.

Panel D: HDF file size against nodes. Measured for the real networks, as the full matrix
and as its maximum spanning tree (split events from either are identical), and predicted for a GH51-like family at several e-value cutoffs. The prediction is exact apart
from the labels: 12 bytes per stored edge (float64 score, int32 index; upper triangle only)
plus a per-node overhead taken from the real networks.

Writes:
  figures/scaling.{png,svg}
  figures/file_sizes.{png,svg}   panel D on its own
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
from matplotlib.gridspec import GridSpec
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

from bench_scaling import SERIES
from common import FIGURES, OUT, RESULTS
from plot_comparison import DASHED, TOOLS, T, blend, style, tool_style

SC = RESULTS / "scaling"


def methods_and_ratios(nt: int, cores: int):
    """Plotted series and ratios; nt = closeness thread count, cores = domainatoredux's pool."""
    # symbols come from plot_comparison.TOOLS so they match the timing and comparison figures
    methods = [
        # key, label, style kwargs
        ("closeness_rs/threads1", "Closeness, Rust, 1 thread", tool_style("closeness_rs", True)),
        (f"closeness_rs/threads{nt}", f"Closeness, Rust, {nt} threads", tool_style("closeness_rs", False)),
        ("domainator_py/matrix_report", "Split events, domainator matrix_report (Python, 1 thread)",
         tool_style("domainator_py", True)),
        ("domainator_rs/matrix_report", f"Split events, domainatoredux matrix_report ({cores} threads)",
         tool_style("domainator_rs/matrix_report", False)),
        ("domainator_rs/build_ssn_threads1", "Split events, domainatoredux build_ssn (1 thread)",
         tool_style("domainator_rs/build_ssn", True)),
        ("domainator_rs/build_ssn", f"Split events, domainatoredux build_ssn ({cores} threads)",
         tool_style("domainator_rs/build_ssn", False)),
        # the same scans reading the spanning-tree HDF instead of the full matrix: dotted
        ("domainator_py/matrix_report_mst", "Spanning-tree input, domainator matrix_report (Python)",
         {**tool_style("domainator_py", True), "linestyle": DOTTED}),
        ("domainator_rs/matrix_report_mst",
         f"Spanning-tree input, domainatoredux matrix_report ({cores} threads)",
         {**tool_style("domainator_rs/matrix_report", False), "linestyle": DOTTED}),
    ]

    def ratio_style(denominator, threads1):
        # a ratio is neither method, so gray; the marker is the denominator's
        c, mk = T["secondary"], TOOLS[denominator][1]
        return dict(color=c, marker=mk, markersize=6, markeredgecolor=c, markeredgewidth=1.4,
                    markerfacecolor=T["surface"] if threads1 else c,
                    linestyle=DASHED if threads1 else "-")

    ratios = [
        ("closeness_rs/threads1", "domainator_rs/build_ssn_threads1",
         "Rust vs Rust, 1 thread each (closeness ÷ build_ssn)", ratio_style("domainator_rs/build_ssn", True)),
        (f"closeness_rs/threads{nt}", "domainator_rs/build_ssn",
         "Rust vs Rust, all threads each (closeness ÷ build_ssn)", ratio_style("domainator_rs/build_ssn", False)),
        (f"closeness_rs/threads{nt}", "domainator_py/matrix_report",
         f"Closeness on {nt} threads ÷ Python matrix_report", ratio_style("domainator_py", False)),
    ]
    return methods, ratios


DOTTED = (0, (1, 1.6))
BYTES_PER_EDGE = 12            # float64 score + int32 column index, upper triangle only
SIZE_CUTOFFS = (10, 60, 120, 180)   # -log10(e) cutoffs drawn in panel D
SIZE_FAMILY = "GH51"


def size_panel(ax, title="D · input file size"):
    """Panel D: measured and predicted HDF size, full matrix vs maximum spanning tree.

    Drawn both as panel D of scaling.png and on its own as file_sizes.png. Returns a
    function that places the line labels along their lines; call it once the figure
    layout is final, since the on-screen angle depends on it.
    """
    f = pd.read_csv(SC / "file_sizes.tsv", sep="\t")
    # bytes per node beyond the edges (labels, row pointers, HDF metadata), from the real
    # networks, whose labels are realistic (the synthetic ones are short: s0 ... s159999)
    real = f[f.kind == "real"]
    per_node = float(np.median((real.hdf_bytes - BYTES_PER_EDGE * real.edges) / real.nodes))

    def bytes_for(n, e):
        return BYTES_PER_EDGE * e + per_node * n

    style(ax)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.grid(True, which="major", color=T["grid"], linewidth=0.8)
    n = np.geomspace(1e3, 2.5e5, 60)
    labels = []   # (x, size(x), text, color)
    sweep = RESULTS / "closeness" / f"{SIZE_FAMILY}.tsv"
    if sweep.exists():
        sw = pd.read_csv(sweep, sep="\t").set_index("threshold")
        n0 = sw.number_nodes.iloc[0]
        cut = [t for t in SIZE_CUTOFFS if t in sw.index]
        for i, t in enumerate(cut):
            dens = sw.number_edges[t] / (n0 * (n0 - 1) / 2)
            c = blend(T["blue"], T["surface"], 0.62 * i / max(len(cut) - 1, 1))
            ax.plot(n, bytes_for(n, dens * n * (n - 1) / 2), color=c, linewidth=1.8, zorder=2)
            labels.append((7e4, lambda x, d=dens: bytes_for(x, d * x * (x - 1) / 2),
                           f"1e-{t}: {dens:.0%} of pairs", c if i < 2 else T["secondary"]))
    ax.plot(n, bytes_for(n, n - 1), color=T["aqua"], linewidth=1.8, zorder=2)
    labels.append((6e4, lambda x: bytes_for(x, x - 1), "spanning tree: n − 1 edges",
                   T["aqua"]))
    for col, c in (("hdf_bytes", T["blue"]), ("mst_hdf_bytes", T["aqua"])):
        ax.plot(real.nodes, real[col], linestyle="none", marker="D", markersize=5, zorder=4,
                color=c, markeredgewidth=1.3)
    for r in real.itertuples():
        if r.network == SIZE_FAMILY:
            ax.annotate(f"{r.network}\n{r.hdf_bytes / 1e6:.0f} MB", xy=(r.nodes, r.hdf_bytes),
                        xytext=(-8, 6), textcoords="offset points", ha="right", va="bottom",
                        fontsize=7.5, color=T["ink"])
            ax.annotate(f"{r.network}\n{r.mst_hdf_bytes / 1e6:.2f} MB", xy=(r.nodes, r.mst_hdf_bytes),
                        xytext=(-8, 6), textcoords="offset points", ha="right", va="bottom",
                        fontsize=7.5, color=T["ink"])
    ax.set_xlim(n[0], n[-1])
    ax.set_ylim(5e4, 1e12)
    ax.set_yticks([1e5, 1e6, 1e7, 1e8, 1e9, 1e10, 1e11, 1e12])
    ax.set_yticklabels(["100 kB", "1 MB", "10 MB", "100 MB", "1 GB", "10 GB", "100 GB", "1 TB"],
                       fontsize=8)
    ax.set_xticks([1e3, 1e4, 1e5])
    ax.set_xticklabels(["1k", "10k", "100k"], fontsize=8)
    ax.minorticks_off()
    ax.set_xlabel("Nodes", fontsize=9, color=T["ink"])
    ax.set_ylabel("HDF file size", fontsize=9.5, color=T["ink"])
    if title:
        ax.set_title(title, fontsize=10.5, color=T["ink"], loc="left")
    same = int(f.mst_split_events_identical.sum())
    ax.text(0.03, 0.97,
            f"Lines: predicted for a {SIZE_FAMILY}-like family.\n"
            f"Split events from the spanning tree identical\nto the full matrix's in {same}/{len(f)} networks.",
            transform=ax.transAxes, ha="left", va="top", fontsize=7.5, color=T["secondary"],
            linespacing=1.35)
    h = [Line2D([], [], color=T["blue"], linewidth=1.8, label="full matrix (closeness needs this)"),
         Line2D([], [], color=T["aqua"], linewidth=1.8, label="maximum spanning tree (any cutoff)"),
         Line2D([], [], linestyle="none", marker="D", markersize=5, color=T["secondary"],
                label=f"measured, real ({len(real)} families)")]
    leg = ax.legend(handles=h, loc="lower right", frameon=False, fontsize=7.5, handlelength=1.8)
    for tx in leg.get_texts():
        tx.set_color(T["secondary"])

    def place(gap=4.5):
        for x, size, txt, c in labels:
            p1, p2 = ax.transData.transform([(x, size(x)), (x * 1.1, size(x * 1.1))])
            a = np.arctan2(p2[1] - p1[1], p2[0] - p1[0])
            ax.annotate(txt, xy=(x, size(x)), xytext=(-gap * np.sin(a), gap * np.cos(a)),
                        textcoords="offset points", rotation=np.degrees(a), rotation_mode="anchor",
                        ha="center", va="bottom", fontsize=7.5, color=c, zorder=5)
    return place


XAXIS = {"A": ("nodes", "Nodes  (pair fraction 0.3, E ∝ n²)"),
         "B": ("nodes", "Nodes  (mean degree 1000, E ∝ n)"),
         "C": ("edges", "Edges  (n = 10,000)")}
TITLES = {"A": "A · more sequences, same family", "B": "B · more nodes, same degree",
          "C": "C · more edges, same nodes"}


def fmt_n(v):
    if v >= 1e6:
        m = v / 1e6
        return f"{m:.0f}M" if m >= 100 else f"{m:.2g}M"
    k = v / 1e3
    return f"{k:.0f}k" if k >= 100 else f"{k:.2g}k"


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

    METHODS = [m for m in METHODS if m[0] in wide]   # e.g. no spanning-tree runs in older results
    fig = plt.figure(figsize=(17.0, 8.2))
    gs = GridSpec(2, 4, figure=fig, height_ratios=[1.6, 1], width_ratios=[1, 1, 1, 1.12],
                  hspace=0.12, wspace=0.22)
    axes = np.empty((2, 3), dtype=object)
    for col in range(3):
        axes[0, col] = fig.add_subplot(gs[0, col])
        axes[1, col] = fig.add_subplot(gs[1, col], sharex=axes[0, col])
        axes[0, col].tick_params(labelbottom=False)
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
        for key, label, st in METHODS:
            if key not in d:
                continue
            y = d[key].to_numpy(float)
            top.plot(x, y, linewidth=2, zorder=3, **st)
            row = exps[(exps.series == s) & (exps.quantity == key)].iloc[0]
            # label only curves that reach the right edge and are close to a power law
            if np.isfinite(y[-1]) and row.r2 >= R2_MIN:
                labels.append((np.log10(y[-1]), f"∝ x^{row.exponent:.1f}"))
        if labels:
            ys = spread([v for v, _ in labels], gap=0.25)
            for yl, (_, txt) in zip(ys, labels):
                top.text(x[-1] * 1.09, 10 ** yl, txt, va="center", fontsize=7.5, color=T["secondary"])
        bot.axhline(1, color=T["baseline"], linewidth=1.2, zorder=1)
        for num, den, label, st in RATIOS:
            r = d[f"{num} / {den}"].to_numpy(float)
            bot.plot(x, r, linewidth=2, zorder=3, **st)
        bot.set_yscale("log")
        bot.set_xlabel(XAXIS[s][1], fontsize=9, color=T["ink"])
        ticks = x
        bot.set_xticks(ticks)
        # same three rows on every panel, whichever quantity the panel varies
        bot.set_xticklabels([f"{fmt_n(r.nodes)}\n{fmt_n(r.edges)}\n[{fmt_n(r.largest_at_base)}]"
                             for r in d.itertuples()], fontsize=8, linespacing=1.3)
        if col == 0:
            # row names, laid out exactly like the tick labels (top-aligned, same pad and spacing)
            bot.annotate("nodes\nedges\n[largest comp.]", xy=(0, 0), xycoords="axes fraction",
                         xytext=(-10, -bot.xaxis.get_tick_params().get("pad", 3.5)),
                         textcoords="offset points", ha="right", va="top", multialignment="right",
                         fontsize=8, linespacing=1.3, color=T["muted"])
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
    place_size_labels = None
    if (SC / "file_sizes.tsv").exists():
        place_size_labels = size_panel(fig.add_subplot(gs[:, 3]))
    h1 = [Line2D([], [], linewidth=2, label=l, **st) for _, l, st in METHODS]
    leg = fig.legend(handles=h1, loc="upper left", bbox_to_anchor=(0.045, 0.90),
                     ncol=4 if len(h1) > 6 else 3, frameon=False, fontsize=8.5, handlelength=2.6,
                     columnspacing=1.4)
    for tx in leg.get_texts():
        tx.set_color(T["secondary"])
    h2 = [Line2D([], [], linewidth=2, label=l, **st) for _, _, l, st in RATIOS]
    leg2 = fig.legend(handles=h2, loc="lower center", bbox_to_anchor=(0.40, 0.0), ncol=3,
                      frameon=False, fontsize=8.5, columnspacing=2.5)
    for tx in leg2.get_texts():
        tx.set_color(T["secondary"])
    fig.text(0.045, 0.985, "Scaling of a closeness sweep vs. a split-event scan (synthetic SSNs)",
             fontsize=13, fontweight="bold", color=T["ink"], va="top")
    fig.text(0.045, 0.952, "Same hierarchical family model and GH51 score distribution throughout; "
             "176 thresholds (1e-5 … 1e-180).  Slope labels give the fitted log-log exponent where the fit has R² ≥ 0.97.\n"
             "Under each tick: nodes, edges, [nodes in the largest connected component at 1e-5]. Closeness cost follows component size, "
             "not total n, which is why B and C are not straight lines.",
             fontsize=8.5, color=T["secondary"], va="top")
    fig.subplots_adjust(left=0.07, right=0.985, top=0.815, bottom=0.145)
    if place_size_labels:
        place_size_labels()
    for ext in ("png", "svg"):
        fig.savefig(FIGURES / f"scaling.{ext}", dpi=200, facecolor=T["page"])
    plt.close(fig)
    with pd.option_context("display.width", 250):
        print(exps.pivot_table(index="quantity", columns="series", values="exponent").round(2))
    print("wrote figures/scaling.png/.svg")

    # panel D again, on its own
    if (SC / "file_sizes.tsv").exists():
        fig, ax = plt.subplots(figsize=(6.4, 6.0))
        fig.patch.set_facecolor(T["page"])
        place = size_panel(ax, title=None)
        fig.text(0.03, 0.975, "Input file size: full matrix vs. maximum spanning tree",
                 fontsize=12, fontweight="bold", color=T["ink"], va="top")
        fig.text(0.03, 0.925, "domainator HDF score matrix.  Closeness needs the full matrix; "
                 "split events need only\nthe spanning tree, which has n − 1 edges at any cutoff.",
                 fontsize=8.5, color=T["secondary"], va="top", linespacing=1.4)
        fig.subplots_adjust(left=0.15, right=0.97, top=0.84, bottom=0.10)
        place()
        for ext in ("png", "svg"):
            fig.savefig(FIGURES / f"file_sizes.{ext}", dpi=200, facecolor=T["page"])
        plt.close(fig)
        print("wrote figures/file_sizes.png/.svg")
    return 0


if __name__ == "__main__":
    sys.exit(main())
