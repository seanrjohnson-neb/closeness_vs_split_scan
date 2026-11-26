#!/usr/bin/env python3
"""Timing figure: closeness sweep vs. split-event scan, per network.

Two facets share one logarithmic time axis (end-to-end wall time, matrix load
included). Colour encodes the implementation, not the method: orange = networkx
(pure Python), blue = Python with numpy/scipy, aqua = Rust. Within the closeness
facet, a hollow marker is the 1-thread Rust run and a diamond marks a value
extrapolated from sampled thresholds/sources. Grey crosses are the runtimes
Hornung & Terrapon report.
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

from common import FIGURES, OUT, RESULTS
from plot_comparison import T, style

TICKS = [(0.01, "10 ms"), (0.1, "0.1 s"), (1, "1 s"), (10, "10 s"), (60, "1 min"),
         (600, "10 min"), (3600, "1 h"), (86400, "1 day"),
         (2592000, "30 days")]


def main() -> int:
    df = pd.read_csv(RESULTS / "timing_summary.tsv", sep="\t")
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
        ("networkx (Hornung & Terrapon)", pick("closeness_networkx", "all"), T["orange"], True, "o"),
        ("scipy BFS", pick("closeness_scipy", "all"), T["blue"], True, "o"),
        ("Rust MS-BFS + reuse, 1 thread", pick("closeness_rs", "threads1_incremental"), T["aqua"], False, "o"),
        (f"Rust MS-BFS + reuse, {int(nmax)} threads",
         pick("closeness_rs", f"threads{int(nmax)}_incremental"), T["aqua"], True, "o"),
    ]
    right = [
        ("domainator matrix_report (Python), 1 thread", pick("domainator_py", "matrix_report"), T["blue"], True, "o"),
        ("domainatoredux matrix_report, 1 thread", pick("domainator_rs", "matrix_report_threads1"), T["aqua"], False, "o"),
        (f"domainatoredux matrix_report, {cores} threads", pick("domainator_rs", "matrix_report"), T["aqua"], True, "o"),
        ("domainatoredux build_ssn, 1 thread", pick("domainator_rs", "build_ssn_threads1"), T["aqua"], False, "s"),
        (f"domainatoredux build_ssn, {cores} threads", pick("domainator_rs", "build_ssn"), T["aqua"], True, "s"),
    ]
    paper = df[df.method == "paper_networkx"]

    fig, axes = plt.subplots(1, 2, figsize=(12.0, 4.6), sharey=True, sharex=True,
                             gridspec_kw=dict(wspace=0.06))
    fig.patch.set_facecolor(T["page"])
    for ax, series, title in ((axes[0], left, "Closeness sweep, every integer threshold"),
                              (axes[1], right, "Split-event scan, all thresholds at once")):
        style(ax)
        ax.grid(True, axis="x", color=T["grid"], linewidth=0.8)
        ax.grid(False, axis="y")
        ax.set_xscale("log")
        ax.set_title(title, fontsize=10, color=T["ink"], loc="left")
        offsets = np.linspace(-0.18, 0.18, len(series))
        for (name, s, color, filled, mk), off in zip(series, offsets):
            for fam in nets:
                if fam not in s.index:
                    continue
                r = s.loc[fam]
                extrap = str(r.basis).startswith("extrapolated")
                ax.plot([r.seconds_total], [y[fam] + off], linestyle="none",
                        marker="D" if extrap else mk, markersize=7,
                        markerfacecolor=color if filled else T["surface"],
                        markeredgecolor=color, markeredgewidth=1.6, zorder=4)
        if ax is axes[0]:
            for _, r in paper.iterrows():
                ax.plot([r.seconds_total], [y[r.network]], linestyle="none", marker="x",
                        markersize=7, color=T["muted"], markeredgewidth=1.6, zorder=3)
                note = ("paper: full sweep" if r.variant == "reported"
                        else "paper: 1e-10 network alone")
                ax.annotate(note, xy=(r.seconds_total, y[r.network]), xytext=(0, 7),
                            textcoords="offset points", ha="center", va="bottom",
                            fontsize=7.5, color=T["muted"])
        handles = [Line2D([], [], linestyle="none", marker=mk, markersize=7,
                          markerfacecolor=c if f else T["surface"], markeredgecolor=c,
                          markeredgewidth=1.6, label=n) for n, _, c, f, mk in series]
        if ax is axes[0]:
            handles += [Line2D([], [], linestyle="none", marker="D", markersize=6,
                               markerfacecolor=T["muted"], markeredgecolor=T["muted"],
                               label="extrapolated (sampled)"),
                        Line2D([], [], linestyle="none", marker="x", markersize=7,
                               color=T["muted"], markeredgewidth=1.6, label="reported by the paper")]
        leg = ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(0, -0.11),
                        ncol=2 if ax is axes[0] else 1, frameon=False, fontsize=8, handletextpad=0.3, columnspacing=1.0)
        for tx in leg.get_texts():
            tx.set_color(T["secondary"])
    lo = df.seconds_total.min() / 2
    hi = df.seconds_total.max() * 3
    axes[0].set_xlim(lo, hi)
    ticks = [(v, l) for v, l in TICKS if lo <= v <= hi]
    for ax in axes:
        ax.set_xticks([v for v, _ in ticks])
        ax.set_xticklabels([l for _, l in ticks], fontsize=8)
        ax.minorticks_off()
    axes[0].set_yticks(range(len(nets)))
    axes[0].set_yticklabels([f"{f}  ({edges[f]/1e6:.1f}M edges)" for f in nets],
                            fontsize=8.5, color=T["ink"])
    axes[0].set_ylim(-0.6, len(nets) - 0.4)
    fig.text(0.01, 0.98, "Wall time: closeness sweep vs. domainator split-event scan",
             fontsize=13, fontweight="bold", color=T["ink"], va="top")
    fig.text(0.01, 0.925, f"End-to-end, matrix load included.  {hw['cpu']}, "
             f"{hw['logical_cpus']} logical CPUs, {hw['mem_gb']:.0f} GB.  "
             f"Colour = implementation, not method; hollow = 1 thread.", fontsize=8.5,
             color=T["secondary"], va="top")
    fig.subplots_adjust(left=0.14, right=0.985, top=0.83, bottom=0.27)
    for ext in ("png", "svg"):
        fig.savefig(FIGURES / f"timing.{ext}", dpi=200, facecolor=T["page"])
    plt.close(fig)
    print("wrote figures/timing.png/.svg")

    # speedup table as markdown, for the README / manuscript
    tab = df[df.method != "paper_networkx"].pivot_table(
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
