#!/usr/bin/env python3
"""Merge all timings into results/timing_summary.tsv (one row per network x method).

* domainator / domainatoredux / Rust closeness: median of the repeated runs in
  results/timing_runs.tsv. ``seconds_total`` is process wall time;
  ``seconds_compute`` excludes reading the matrix file.
* scipy / networkx closeness: ``seconds_compute`` is the per-threshold graph build
  plus closeness time summed over the full threshold grid, and ``seconds_total``
  adds the matrix load (parsed from the run log). Where the run sampled thresholds or
  sources, the missing work is extrapolated with a BFS-work model:
  closeness time at threshold t = a * W(t), with W(t) = sum over components of
  n_c (n_c + 2 m_c) taken from the exact Rust sweep for every threshold, and
  a = (sum of measured all-source times) / (sum of W at those thresholds). Graph
  build time is extrapolated in proportion to edge count the same way.
  ``basis`` says which rows are measured and which extrapolated.

The extrapolation is itself checked: for every full (unsampled) baseline run, the
10-threshold subsample is fed to the same model and its prediction is compared
with the measured total (results/extrapolation_check.tsv).
"""

from __future__ import annotations

import json
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import numpy as np
import pandas as pd

from common import OUT, RESULTS, load_config, pick_thresholds

def label(method: str, variant: str, threads: int) -> str:
    th = "1 thread" if threads == 1 else f"{threads} threads"
    if method == "closeness_networkx":
        return "Closeness: networkx (Hornung & Terrapon)"
    if method == "closeness_scipy":
        return "Closeness: scipy BFS"
    if method == "closeness_rs":
        reuse = " + reuse" if variant.endswith("_incremental") else ""
        return f"Closeness: Rust MS-BFS{reuse}, {th}"
    tool = variant.replace("_threads1", "")
    if method == "domainator_py":
        return f"Split events: domainator {tool} (Python), 1 thread"
    return f"Split events: domainatoredux {tool} (Rust), {th}"


def load_seconds_from_log(log: Path) -> float:
    m = re.search(r"loaded in ([\d.]+)s", log.read_text()) if log.exists() else None
    return float(m.group(1)) if m else float("nan")


def model_total(df: pd.DataFrame, full: pd.DataFrame):
    """(predicted closeness seconds, predicted build seconds) over the full grid."""
    ok = df[df.closeness_seconds_all_sources.notna()]
    work = ok.threshold.map(full.set_index("threshold").bfs_work)
    a = ok.closeness_seconds_all_sources.sum() / work.sum()
    close = a * full.bfs_work.sum()
    if "build_seconds" in ok and ok.build_seconds.notna().any():
        b = ok.build_seconds.sum() / ok.number_edges.sum()
        build = b * full.number_edges.sum()
    else:
        build = 0.0
    return close, build


def baseline_row(fam, method, cfg_net, full, nets_dir):
    f = nets_dir / f"{fam}.tsv"
    if not f.exists():
        return None, None
    df = pd.read_csv(f, sep="\t")
    load = load_seconds_from_log(f.with_suffix(".log"))
    measured = df[df.closeness_seconds_all_sources.notna()]
    complete = (len(measured) == len(full) and (measured.sources_timed == measured.number_nodes).all())
    if complete:
        compute = float(measured.closeness_seconds_measured.sum() + measured.build_seconds.sum())
        basis = "measured"
    else:
        c, b = model_total(df, full)
        compute = float(c + b)
        basis = (f"extrapolated from {len(measured)} thresholds x "
                 f"{int(measured.sources_timed.min()) if len(measured) else 0} sources")
    row = dict(network=fam, method=method, variant="all", threads=1,
               seconds_compute=compute, seconds_total=compute + load,
               seconds_load=load, basis=basis)
    check = None
    if complete:
        sub = df[df.threshold.isin(pick_thresholds(full.threshold.to_numpy(), 10))]
        c, b = model_total(sub, full)
        check = dict(network=fam, method=method, measured_s=compute,
                     predicted_from_10_thresholds_s=float(c + b),
                     relative_error=float((c + b) / compute - 1))
    return row, check


def main() -> int:
    cfg = load_config()
    runs = pd.read_csv(RESULTS / "timing_runs.tsv", sep="\t")
    hw = json.loads((OUT / "system.json").read_text())["hardware"]
    cores = int(hw.get("physical_cores") or hw["logical_cpus"])   # domainatoredux's default pool
    rows, checks = [], []
    for fam, net in cfg["networks"].items():
        full = pd.read_csv(RESULTS / f"closeness/{fam}.tsv", sep="\t")
        r = runs[(runs.network == fam) & (runs.method != "parity")]
        for (method, variant), g in r.groupby(["method", "variant"]):
            med = g.median(numeric_only=True)
            if method == "closeness_rs":
                load = med.stage_load_matrix
                threads = int(re.search(r"threads(\d+)", variant).group(1))
            else:
                load = med.stage_load_matrix if variant.startswith("matrix_report") else float("nan")
                threads = 1 if (method == "domainator_py" or variant.endswith("_threads1")) else cores
            rows.append(dict(network=fam, method=method, variant=variant, threads=threads,
                             seconds_total=med.wall_s,
                             seconds_compute=(med.wall_s - load) if load == load else float("nan"),
                             seconds_load=load, cpu_seconds=med.user_s + med.sys_s,
                             max_rss_mb=med.max_rss_mb, basis=f"measured, median of {len(g)}"))
        for method in ("closeness_scipy", "closeness_networkx"):
            row, check = baseline_row(fam, method, net, full, RESULTS / f"{method}")
            if row:
                rows.append(row)
            if check:
                checks.append(check)
    df = pd.DataFrame(rows)
    info = {f: (pd.read_csv(RESULTS / f"closeness/{f}.tsv", sep="\t").iloc[0], net)
            for f, net in cfg["networks"].items()}
    df["nodes"] = df.network.map(lambda f: int(info[f][0].number_nodes))
    df["edges"] = df.network.map(lambda f: int(info[f][0].number_edges))
    df["label"] = [label(m, v, t) for m, v, t in zip(df.method, df.variant, df.threads)]
    ref = df[(df.method == "domainator_py") & (df.variant == "matrix_report")].set_index("network").seconds_total
    df["x_slower_than_domainator_py_matrix_report"] = df.seconds_total / df.network.map(ref)
    paper = []
    for fam, net in cfg["networks"].items():
        if "paper_runtime_s" in net:
            paper.append(dict(network=fam, method="paper_networkx", variant="reported",
                              seconds_total=net["paper_runtime_s"],
                              basis="reported in the paper: full sweep, one desktop core"))
        if "paper_runtime_s_single_network_at_base" in net:
            paper.append(dict(network=fam, method="paper_networkx", variant="reported_one_threshold",
                              seconds_total=net["paper_runtime_s_single_network_at_base"],
                              basis="reported in the paper: base-cutoff network alone, server"))
    df = pd.concat([df, pd.DataFrame(paper)], ignore_index=True)
    df.to_csv(RESULTS / "timing_summary.tsv", sep="\t", index=False)
    pd.DataFrame(checks).to_csv(RESULTS / "extrapolation_check.tsv", sep="\t", index=False)
    with pd.option_context("display.width", 250, "display.max_colwidth", 60):
        print(df[["network", "label", "threads", "seconds_total", "seconds_compute",
                  "max_rss_mb", "basis"]].to_string(index=False))
        print(pd.DataFrame(checks).to_string(index=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
