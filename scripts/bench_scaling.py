#!/usr/bin/env python3
"""Synthetic size series: how closeness and split-event costs scale.

Every network comes from the same hierarchical model (scripts/synth_network.py), with
scores following GH51's real score distribution. There are three series, each isolating
one factor:

  A  more sequences, same family: pair fraction fixed at 0.3, so E ~ 0.15 n^2
     (n = 2.5k ... 20k)
  B  more nodes, fixed mean degree 1000, so E ~ 500 n
     (n = 5k ... 80k)
  C  more edges, fixed n = 10k: mean degree 250 ... 8000

Each network is timed with:
  * closeness_rs, 20 and 1 threads;
  * domainatoredux build_ssn and matrix_report, on all cores (default) and pinned to one
    core (taskset -c 0);
  * domainator (Python) matrix_report.

One repeat per network by default; scaling exponents are fitted on log-log axes. The
Python and Rust split events are checked for parity.

Outputs:
  results/scaling/networks.tsv     per-network structure: nodes, edges, split events,
                                   BFS work
  results/scaling/timing_runs.tsv  one row per timed run
"""

from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import re

import pandas as pd

from bench_timing import STAGE_RE, TIME_FMT
from common import RESULTS, ROOT, WORK

# name -> (nodes, kind, value); kind: "p" = pair fraction, "k" = mean degree
NETWORKS = {
    "A_n2500":  (2500, "p", 0.3),
    "A_n5000":  (5000, "p", 0.3),
    "A_n10000": (10000, "p", 0.3),
    "A_n14000": (14000, "p", 0.3),
    "A_n20000": (20000, "p", 0.3),
    "B_n5000":  (5000, "k", 1000),
    "B_n10000": (10000, "k", 1000),
    "B_n20000": (20000, "k", 1000),
    "B_n40000": (40000, "k", 1000),
    "B_n80000": (80000, "k", 1000),
    "C_k250":   (10000, "k", 250),
    "C_k500":   (10000, "k", 500),
    "C_k2000":  (10000, "k", 2000),
    "C_k4000":  (10000, "k", 4000),
    "C_k8000":  (10000, "k", 8000),
}
# series membership: B_n10000 is also the k = 1000 point of series C
SERIES = {
    "A": ["A_n2500", "A_n5000", "A_n10000", "A_n14000", "A_n20000"],
    "B": ["B_n5000", "B_n10000", "B_n20000", "B_n40000", "B_n80000"],
    "C": ["C_k250", "C_k500", "B_n10000", "C_k2000", "C_k4000", "C_k8000"],
}
BASE, GRID_MAX = 5, 180
OUT = RESULTS / "scaling"


def timed(cmd, timeout):
    try:
        proc = subprocess.run(["/usr/bin/time", "-f", TIME_FMT, *map(str, cmd)],
                              capture_output=True, text=True, timeout=timeout)
    except subprocess.TimeoutExpired:
        return dict(wall_s=float("nan"), status="timeout")
    if proc.returncode != 0:
        return dict(wall_s=float("nan"), status=f"failed rc={proc.returncode}: {proc.stderr[-300:]}")
    m = re.search(r"@@TIME wall=([\d.]+) user=([\d.]+) sys=([\d.]+) rss_kb=(\d+)", proc.stderr)
    out = dict(wall_s=float(m[1]), user_s=float(m[2]), sys_s=float(m[3]),
               max_rss_mb=int(m[4]) / 1024, status="ok")
    out.update({f"stage_{k}": float(v) for k, v in STAGE_RE.findall(proc.stderr)})
    return out


def generate(name, work, py):
    hdf = work / f"{name}.hdf"
    if hdf.exists() and hdf.with_suffix(".json").exists():
        return hdf
    n, kind, v = NETWORKS[name]
    flag = "--pair-fraction" if kind == "p" else "--mean-degree"
    subprocess.run([*py, str(ROOT / "scripts/synth_network.py"), "-n", str(n), flag, str(v),
                    "-o", str(hdf)], check=True)
    return hdf


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--work", type=Path, default=WORK / "synth")
    ap.add_argument("--closeness-bin", default="closeness_sweep")
    ap.add_argument("--domainatoredux", default="domainatoredux")
    ap.add_argument("--networks", nargs="*", default=list(NETWORKS))
    ap.add_argument("--repeats", type=int, default=1)
    ap.add_argument("--timeout", type=float, default=4 * 3600)
    ap.add_argument("--generate-only", action="store_true")
    args = ap.parse_args(argv)
    py = [sys.executable, "-I"]

    args.work.mkdir(parents=True, exist_ok=True)
    OUT.mkdir(parents=True, exist_ok=True)
    def expected_edges(k):
        n, kind, v = NETWORKS[k]
        return n * v / 2 if kind == "k" else v * n * (n - 1) / 2
    order = sorted(args.networks, key=expected_edges)
    for name in order:
        generate(name, args.work, py)
    if args.generate_only:
        return 0

    runs_f, nets_f = OUT / "timing_runs.tsv", OUT / "networks.tsv"
    runs = pd.read_csv(runs_f, sep="\t").to_dict("records") if runs_f.exists() else []
    nets = pd.read_csv(nets_f, sep="\t").to_dict("records") if nets_f.exists() else []
    done = {(r["network"], r["method"], r["variant"], r["repeat"]) for r in runs}
    nthreads = os.cpu_count()
    outdir = args.work / "outputs"
    outdir.mkdir(exist_ok=True)
    for name in order:
        hdf = args.work / f"{name}.hdf"
        o = outdir / name
        methods = {
            ("closeness_rs", f"threads{nthreads}"):
                [args.closeness_bin, "-i", hdf, "-o", f"{o}.cl{nthreads}.tsv", "--min", BASE,
                 "--max", GRID_MAX, "--threads", nthreads, "--json-out", f"{o}.cl{nthreads}.json"],
            ("closeness_rs", "threads1"):
                [args.closeness_bin, "-i", hdf, "-o", f"{o}.cl1.tsv", "--min", BASE,
                 "--max", GRID_MAX, "--threads", 1, "--json-out", f"{o}.cl1.json"],
            ("domainator_rs", "build_ssn"):
                [args.domainatoredux, "build_ssn", "-i", hdf, "--threshold", "0",
                 "--html_out", f"{o}.rs.ssn.html"],
            ("domainator_rs", "matrix_report"):
                [args.domainatoredux, "matrix_report", "-i", hdf, "--html_out", f"{o}.rs.mr.html",
                 "--json_out", f"{o}.rs.mr.json", "--profile_stages"],
            ("domainator_rs", "build_ssn_threads1"):
                ["taskset", "-c", "0", args.domainatoredux, "build_ssn", "-i", hdf, "--threshold", "0",
                 "--html_out", f"{o}.rs1.ssn.html"],
            ("domainator_rs", "matrix_report_threads1"):
                ["taskset", "-c", "0", args.domainatoredux, "matrix_report", "-i", hdf,
                 "--html_out", f"{o}.rs1.mr.html", "--json_out", f"{o}.rs1.mr.json", "--profile_stages"],
            ("domainator_py", "matrix_report"):
                ["domainator", "matrix_report", "-i", hdf, "--html_out", f"{o}.py.mr.html",
                 "--json_out", f"{o}.py.mr.json", "--profile_stages"],
        }
        for (method, variant), cmd in methods.items():
            for rep in range(args.repeats):
                if (name, method, variant, rep) in done:
                    continue
                r = timed(cmd, args.timeout)
                if method == "closeness_rs" and r["status"] == "ok":
                    j = json.loads(Path(cmd[cmd.index("--json-out") + 1]).read_text())
                    r.update(stage_load_matrix=j["load_seconds"], stage_build_graph=j["graph_seconds"],
                             stage_sweep=j["sweep_seconds"])
                runs.append(dict(network=name, method=method, variant=variant, repeat=rep, **r))
                print(f"{name:9s} {method:14s} {variant:14s} rep{rep} wall {r['wall_s']:9.2f}s "
                      f"{r['status']}", flush=True)
                pd.DataFrame(runs).to_csv(runs_f, sep="\t", index=False)
        if name not in {r["network"] for r in nets}:
            info = json.loads(hdf.with_suffix(".json").read_text())
            sw = pd.read_csv(f"{o}.cl{nthreads}.tsv", sep="\t")
            ja = json.loads(Path(f"{o}.py.mr.json").read_text())
            jb = json.loads(Path(f"{o}.rs.mr.json").read_text())
            a, b = ja["split_events"], jb["split_events"]
            nets.append(dict(network=name, nodes=info["nodes"], edges=info["edges"],
                             mean_degree=info["mean_degree"], pair_fraction=info["pair_fraction"],
                             components_at_base=int(sw.number_subnetworks.iloc[0]),
                             largest_at_base=int(sw.largest_component.iloc[0]),
                             components_at_max=int(sw.number_subnetworks.iloc[-1]),
                             closeness_at_base=float(sw.average_closeness.iloc[0]),
                             bfs_work_total=float(sw.bfs_work.sum()),
                             split_events_listed=len(a), split_events_total=ja["split_event_total"],
                             split_events_identical=a == b and ja["split_event_total"] == jb["split_event_total"],
                             series=",".join(s for s, m in SERIES.items() if name in m)))
            print(f"{name}: split events identical py/rs: {a == b} ({len(a)})", flush=True)
            pd.DataFrame(nets).to_csv(nets_f, sep="\t", index=False)
    print(f"wrote {runs_f} and {nets_f}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
