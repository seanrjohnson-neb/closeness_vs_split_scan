#!/usr/bin/env python3
"""Timing figures: closeness sweep vs. split-event scan, per network.

figures/timing           two facets (closeness | split events) sharing one logarithmic
                         time axis;
figures/timing_combined  every method on one axis, closeness in the upper half of each
                         network's row and split events in the lower half;
figures/timing_ratios    closeness time ÷ split-event time per network, the real-network
                         counterpart of the bottom row of figures/scaling (matrix_report
                         for every split-event tool);
figures/memory_combined  timing_combined with peak RSS on the x axis instead of wall time
                         (only the methods timed under /usr/bin/time have a peak RSS).

Times are end-to-end wall time, matrix load included. Symbols follow plot_comparison.TOOLS, shared with the other figures:
color = method (blue closeness, aqua split events), marker = implementation,
hollow = 1 thread. Gray crosses are the runtimes Hornung & Terrapon report.

Baseline times extrapolated from sampled thresholds/sources are left out by default;
--extrapolated plots them too, with a pale fill. The markdown table always has them.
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
import numpy as np
import pandas as pd

from common import FIGURES, OUT, RESULTS, grid, load_config
from plot_comparison import DASHED, TOOLS, T, blend, style, tool_style

TICKS = [(0.01, "10 ms"), (0.1, "0.1 s"), (1, "1 s"), (10, "10 s"), (60, "1 min"),
         (600, "10 min"), (3600, "1 h"), (86400, "1 day"),
         (2592000, "30 days")]
MEM_TICKS = [(10, "10 MB"), (100, "100 MB"), (1024, "1 GB"), (10240, "10 GB"),
             (102400, "100 GB"), (1048576, "1 TB")]
PAPER_GH51_RAM_MB = 120 * 1024   # Hornung & Terrapon: >120 GB for GH51's 1e-10 network alone


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--extrapolated", action="store_true",
                    help="also plot baseline times extrapolated from sampled "
                         "thresholds/sources (pale fill)")
    args = ap.parse_args()

    full = pd.read_csv(RESULTS / "timing_summary.tsv", sep="\t")
    extrap_rows = full.basis.astype(str).str.startswith("extrapolated")
    df = full if args.extrapolated else full[~extrap_rows]
    hw = json.loads((OUT / "system.json").read_text())["hardware"]
    cores = int(hw.get("physical_cores") or hw["logical_cpus"])
    nets = (df.dropna(subset=["edges"]).drop_duplicates("network")
            .sort_values("edges").network.tolist())
    edges = df.dropna(subset=["edges"]).drop_duplicates("network").set_index("network").edges
    y = {f: i for i, f in enumerate(nets)}
    nmax = df.threads.max()

    def pick(method, variant):
        return df[(df.method == method) & (df.variant == variant)].set_index("network")

    left = [
        ("networkx (Hornung & Terrapon), 1 thread", pick("closeness_networkx", "all"), "closeness_networkx", True),
        ("scipy BFS, 1 thread", pick("closeness_scipy", "all"), "closeness_scipy", True),
        ("Rust MS-BFS + reuse, 1 thread", pick("closeness_rs", "threads1_incremental"), "closeness_rs", True),
        (f"Rust MS-BFS + reuse, {int(nmax)} threads",
         pick("closeness_rs", f"threads{int(nmax)}_incremental"), "closeness_rs", False),
    ]
    # build_ssn tracks matrix_report within a few percent, so only matrix_report is shown
    right = [
        ("domainator matrix_report (Python), 1 thread", pick("domainator_py", "matrix_report"), "domainator_py", True),
        ("domainatoredux matrix_report, 1 thread", pick("domainator_rs", "matrix_report_threads1"),
         "domainator_rs/matrix_report", True),
        (f"domainatoredux matrix_report, {cores} threads", pick("domainator_rs", "matrix_report"),
         "domainator_rs/matrix_report", False),
    ]
    paper = df[df.method == "paper_networkx"]

    lo = df.seconds_total.min() / 2
    hi = df.seconds_total.max() * 3
    ticks = [(v, l) for v, l in TICKS if lo <= v <= hi]
    cfg = load_config()
    cuts = sorted({cfg["networks"][f]["base_cutoff"] for f in nets})
    # most common count first, the others named by network: "176 thresholds per network (171 for GH19 and GH51)"
    by_n = {}
    for f in nets:
        by_n.setdefault(len(grid(cfg["networks"][f]["base_cutoff"], cfg["grid_max"])), []).append(f)
    main_n, *other_n = sorted(by_n, key=lambda k: -len(by_n[k]))
    others = "; ".join(f"{k} for {' and '.join(sorted(by_n[k]))}" for k in other_n)
    thr_note = f"{main_n} thresholds per network" + (f" ({others})" if others else "")
    subtitle = (f"End-to-end, matrix load included.  {hw['cpu']}, "
                f"{hw['logical_cpus']} logical CPUs, {hw['mem_gb']:.0f} GB.  "
                f"Color = method; shape = implementation; hollow = 1 thread.\n"
                f"Closeness sweep: {thr_note}, one per integer −log10(e) from the "
                f"network's base cutoff ({', '.join(f'1e-{c:g}' for c in cuts)}) to 1e-{cfg['grid_max']:g}.")
    extra = [Line2D([], [], linestyle="none", marker="x", markersize=7,
                    color=T["muted"], markeredgewidth=1.6, label="reported by Hornung and Terrapon (2023)")]
    if args.extrapolated and extrap_rows.any():
        extra.insert(0, Line2D([], [], linestyle="none", marker="o", markersize=7,
                               markerfacecolor=blend(T["muted"], T["surface"], 0.6),
                               markeredgecolor=T["muted"], markeredgewidth=1.6,
                               label="pale fill: extrapolated (sampled)"))

    def setup(ax, title=None):
        style(ax)
        ax.grid(True, axis="x", color=T["grid"], linewidth=0.8)
        ax.grid(False, axis="y")
        ax.set_xscale("log")
        if title:
            ax.set_title(title, fontsize=10, color=T["ink"], loc="left")

    def points(ax, series, offsets, col="seconds_total"):
        for (name, s, tool, threads1), off in zip(series, offsets):
            for fam in nets:
                if fam not in s.index or not np.isfinite(s.loc[fam, col]):
                    continue
                r = s.loc[fam]
                extrap = str(r.basis).startswith("extrapolated")
                ax.plot([r[col]], [y[fam] + off], zorder=4,
                        **{**tool_style(tool, threads1, extrap), "linestyle": "none"})

    def paper_marks(ax, below=False):
        for _, r in paper.iterrows():
            ax.plot([r.seconds_total], [y[r.network]], linestyle="none", marker="x",
                    markersize=7, color=T["muted"], markeredgewidth=1.6, zorder=3)
            note = ("paper: full sweep" if r.variant == "reported"
                    else "paper: 1e-10 network alone")
            edge = np.log10(hi / r.seconds_total) < 1.2   # centered note would run off the axis
            ax.annotate(note, xy=(r.seconds_total, y[r.network]),
                        xytext=(5 if edge else 0, -7 if below else 7), textcoords="offset points",
                        ha="right" if edge else "center", va="top" if below else "bottom",
                        fontsize=7.5, color=T["muted"])

    def handles(series):
        return [Line2D([], [], label=n, **{**tool_style(tool, t1), "linestyle": "none"})
                for n, _, tool, t1 in series]

    def legend(ax, hs, anchor, ncol, title=None):
        leg = ax.legend(handles=hs, loc="upper left", bbox_to_anchor=anchor, ncol=ncol,
                        frameon=False, fontsize=8, handletextpad=0.3, columnspacing=1.0,
                        title=title, title_fontsize=8.5, alignment="left")
        for tx in leg.get_texts():
            tx.set_color(T["secondary"])
        if title:
            leg.get_title().set_color(T["ink"])
        return leg

    def axes_finish(axes, xlim=None, xticks=None):
        axes[0].set_xlim(*(xlim or (lo, hi)))
        for ax in axes:
            ax.set_xticks([v for v, _ in xticks or ticks])
            ax.set_xticklabels([l for _, l in xticks or ticks], fontsize=8)
            ax.minorticks_off()
        axes[0].set_yticks(range(len(nets)))
        axes[0].set_yticklabels([f"{f}  ({edges[f]/1e6:.1f}M edges)" for f in nets],
                                fontsize=8.5, color=T["ink"])
        axes[0].set_ylim(-0.6, len(nets) - 0.4)

    def save(fig, name):
        for ext in ("png", "svg"):
            fig.savefig(FIGURES / f"{name}.{ext}", dpi=200, facecolor=T["page"])
        plt.close(fig)
        print(f"wrote figures/{name}.png/.svg")

    # 1. two facets: closeness sweep | split-event scan, shared time axis
    fig, axes = plt.subplots(1, 2, figsize=(12.0, 4.25), sharey=True, sharex=True,
                             gridspec_kw=dict(wspace=0.06))
    fig.patch.set_facecolor(T["page"])
    for ax, series, title in ((axes[0], left, "Closeness sweep, every integer threshold"),
                              (axes[1], right, "Split-event scan, all thresholds at once")):
        setup(ax, title)
        points(ax, series, np.linspace(-0.18, 0.18, len(series)))
        if ax is axes[0]:
            paper_marks(ax)
            legend(ax, handles(series) + extra, (0, -0.11), 2)
        else:
            legend(ax, handles(series), (0.05, -0.11), 1)
    axes_finish(axes)
    fig.text(0.01, 0.978, "Wall time: closeness sweep vs. domainator split-event scan",
             fontsize=13, fontweight="bold", color=T["ink"], va="top")
    fig.text(0.01, 0.919, subtitle, fontsize=8.5, color=T["secondary"], va="top", linespacing=1.5)
    fig.subplots_adjust(left=0.14, right=0.985, top=0.773, bottom=0.21)
    save(fig, "timing")

    # 2. one axis: every method on the same row per network
    #    (closeness in the upper half of each row, split events in the lower half)
    fig, ax = plt.subplots(figsize=(10.0, 6.0))
    fig.patch.set_facecolor(T["page"])
    setup(ax)
    for yy in np.arange(len(nets) - 1) + 0.5:
        ax.axhline(yy, color=T["grid"], linewidth=0.8, zorder=0)
    points(ax, left, np.linspace(0.36, 0.06, len(left)))
    points(ax, right, np.linspace(-0.06, -0.36, len(right)))
    paper_marks(ax, below=True)   # the upper half of each row holds the closeness points
    axes_finish([ax])
    legend(ax, handles(left) + extra, (0, -0.075), 1, "Closeness sweep, every integer threshold")
    ax.add_artist(ax.get_legend())
    legend(ax, handles(right), (0.5, -0.075), 1, "Split-event scan, all thresholds at once")
    fig.text(0.01, 0.984, "Wall time: closeness sweep vs. domainator split-event scan",
             fontsize=13, fontweight="bold", color=T["ink"], va="top")
    fig.text(0.01, 0.941, subtitle.replace("  Color", "\nColor"), fontsize=8.5,
             color=T["secondary"], va="top", linespacing=1.5)
    fig.subplots_adjust(left=0.17, right=0.975, top=0.824, bottom=0.253)
    save(fig, "timing_combined")

    # 2b. the same layout with peak RSS instead of wall time. networkx and scipy run without
    #     /usr/bin/time, so they have no peak RSS and are left out.
    has_rss = lambda series: [t for t in series if t[1].max_rss_mb.notna().any()]
    mleft, mright = has_rss(left), has_rss(right)
    mlo = df.max_rss_mb.min() / 2
    mhi = max(df.max_rss_mb.max(), PAPER_GH51_RAM_MB if "GH51" in y else 0) * 3
    mticks = [(v, l) for v, l in MEM_TICKS if mlo <= v <= mhi]
    fig, ax = plt.subplots(figsize=(10.0, 6.0))
    fig.patch.set_facecolor(T["page"])
    setup(ax)
    for yy in np.arange(len(nets) - 1) + 0.5:
        ax.axhline(yy, color=T["grid"], linewidth=0.8, zorder=0)
    points(ax, mleft, np.linspace(0.36, 0.06, len(mleft)), col="max_rss_mb")
    points(ax, mright, np.linspace(-0.06, -0.36, len(mright)), col="max_rss_mb")
    mextra = []
    if "GH51" in y:
        ax.plot([PAPER_GH51_RAM_MB], [y["GH51"]], linestyle="none", marker="x", markersize=7,
                color=T["muted"], markeredgewidth=1.6, zorder=3)
        ax.annotate("paper: >120 GB, 1e-10 network alone", xy=(PAPER_GH51_RAM_MB, y["GH51"]),
                    xytext=(5, -7), textcoords="offset points", ha="right", va="top",
                    fontsize=7.5, color=T["muted"])
        mextra = extra[-1:]
    axes_finish([ax], (mlo, mhi), mticks)
    legend(ax, handles(mleft) + mextra, (0, -0.075), 1, "Closeness sweep, every integer threshold")
    ax.add_artist(ax.get_legend())
    legend(ax, handles(mright), (0.5, -0.075), 1, "Split-event scan, all thresholds at once")
    missing = [n.split(",")[0] for n, *_ in left + right if (n, *_) not in mleft + mright]
    msub = (f"Peak resident set size (max RSS from /usr/bin/time), matrix load included.  "
            f"{hw['cpu']}, {hw['logical_cpus']} logical CPUs, {hw['mem_gb']:.0f} GB.\n"
            f"Color = method; shape = implementation; hollow = 1 thread.\n"
            f"Closeness sweep: {thr_note}."
            + (f"\nNot shown: {' and '.join(missing)}, which run without memory measurement."
               if missing else ""))
    fig.text(0.01, 0.984, "Peak memory: closeness sweep vs. domainator split-event scan",
             fontsize=13, fontweight="bold", color=T["ink"], va="top")
    fig.text(0.01, 0.941, msub, fontsize=8.5, color=T["secondary"], va="top", linespacing=1.5)
    fig.subplots_adjust(left=0.17, right=0.975, top=0.80, bottom=0.205)
    save(fig, "memory_combined")

    # 3. closeness ÷ split-event time per network, like the bottom row of figures/scaling
    def ratio_style(denominator, threads1):
        # a ratio is neither method, so gray; the marker is the denominator's
        c, mk = T["secondary"], TOOLS[denominator][1]
        return dict(color=c, marker=mk, markersize=6, markeredgecolor=c, markeredgewidth=1.4,
                    markerfacecolor=T["surface"] if threads1 else c,
                    linestyle=DASHED if threads1 else "-")

    rs_all = ("closeness_rs", f"threads{int(nmax)}_incremental")
    ratios = [
        ("Rust vs Rust, 1 thread each (closeness ÷ domainatoredux matrix_report)",
         ("closeness_rs", "threads1_incremental"), ("domainator_rs", "matrix_report_threads1"),
         ratio_style("domainator_rs/matrix_report", True)),
        (f"Rust vs Rust, all threads each ({int(nmax)} vs {cores}; closeness ÷ domainatoredux matrix_report)",
         rs_all, ("domainator_rs", "matrix_report"), ratio_style("domainator_rs/matrix_report", False)),
        (f"Closeness on {int(nmax)} threads ÷ domainator matrix_report (Python, 1 thread)",
         rs_all, ("domainator_py", "matrix_report"), ratio_style("domainator_py", False)),
    ]
    sec = full.set_index(["network", "method", "variant"]).seconds_total
    nodes = full.dropna(subset=["nodes"]).drop_duplicates("network").set_index("network").nodes
    largest = {f: int(pd.read_csv(RESULTS / f"closeness/{f}.tsv", sep="\t")
                      .sort_values("threshold").largest_component.iloc[0]) for f in nets}

    def kfmt(v):
        if v >= 1e6:
            return f"{v/1e6:.2g}M" if v < 1e8 else f"{v/1e6:.0f}M"
        return f"{v/1e3:.2g}k" if v < 1e5 else f"{v/1e3:.0f}k"

    fig, ax = plt.subplots(figsize=(6.4, 5.0))
    fig.patch.set_facecolor(T["page"])
    style(ax)
    ax.grid(True, axis="x", color=T["grid"], linewidth=0.8)
    ax.axhline(1, color=T["baseline"], linewidth=1.2, zorder=1)
    xs = np.arange(len(nets))
    print("closeness ÷ split events:")
    for label, num, den, st in ratios:
        r = np.array([sec[(f, *num)] / sec[(f, *den)] for f in nets])
        ax.plot(xs, r, linewidth=2, zorder=3, label=label, **st)
        print(f"  {label}: " + ", ".join(f"{f} {v:.3g}" for f, v in zip(nets, r)))
    ax.set_xticks(xs)
    ax.set_xticklabels([f"{f}\n{kfmt(nodes[f])}\n{kfmt(edges[f])}\n[{kfmt(largest[f])}]" for f in nets],
                       fontsize=8, linespacing=1.3)
    for tl in ax.get_xticklabels():
        tl.set_color(T["secondary"])
    ax.annotate("\nnodes\nedges\n[largest comp.]", xy=(0, 0), xycoords="axes fraction",
                xytext=(-10, -ax.xaxis.get_tick_params().get("pad", 3.5)),
                textcoords="offset points", ha="right", va="top", multialignment="right",
                fontsize=8, linespacing=1.3, color=T["muted"])
    ax.set_xlim(-0.4, len(nets) - 0.6)
    ax.set_ylim(0, None)
    ax.minorticks_off()
    ax.set_ylabel("Closeness ÷ split events\n(> 1: split events faster)", fontsize=9, color=T["ink"])
    leg = ax.legend(loc="upper left", bbox_to_anchor=(-0.2, -0.24), frameon=False, fontsize=8,
                    handlelength=2.6)
    for tx in leg.get_texts():
        tx.set_color(T["secondary"])
    fig.text(0.03, 0.978, "Closeness sweep ÷ split-event scan",
             fontsize=12, fontweight="bold", color=T["ink"], va="top")
    fig.text(0.03, 0.927, "Wall-time ratio, matrix load included.  Closeness: Rust MS-BFS + reuse over "
             "every integer threshold.\nNetworks ordered by edge count; [largest connected component at "
             "the base cutoff].", fontsize=8, color=T["secondary"], va="top", linespacing=1.4)
    fig.subplots_adjust(left=0.2, right=0.97, top=0.832, bottom=0.283)
    save(fig, "timing_ratios")

    # speedup table as markdown, for the README / manuscript
    tab = full[full.method != "paper_networkx"].pivot_table(
        index="label", columns="network", values="seconds_total", aggfunc="first")[nets]
    def fmt(v):
        if not np.isfinite(v):
            return ""
        for lim, div, unit in ((60, 1, "s"), (3600, 60, "min"), (86400, 3600, "h"), (1e99, 86400, "d")):
            if v < lim:
                return f"{v/div:.3g} {unit}"
    md = ["| method | " + " | ".join(nets) + " |", "|---|" + "---|" * len(nets)]
    for lab, r in tab.iterrows():
        md.append(f"| {lab} | " + " | ".join(fmt(v) for v in r) + " |")
    (RESULTS / "timing_table.md").write_text("\n".join(md) + "\n")
    print("\n".join(md))
    return 0


if __name__ == "__main__":
    sys.exit(main())
