#!/usr/bin/env python3
"""Synthetic size series: how closeness and split-event costs scale.

Every network comes from the same hierarchical model (scripts/synth_network.py), with
scores following GH51's real score distribution. There are three series, each isolating
one factor:

  A  more sequences, same family: pair fraction fixed at 0.3, so E ~ 0.15 n^2
     (n = 2.5k ... 40k)
  B  more nodes, fixed mean degree 1000, so E ~ 500 n
     (n = 5k ... 160k)
  C  more edges, fixed n = 10k: mean degree 250 ... 8000

Each network is timed with:
  * closeness_rs, 20 and 1 threads;
  * domainatoredux build_ssn and matrix_report, on all cores (default) and pinned to one
    core (taskset -c 0);
  * domainator (Python) matrix_report;
  * domainatoredux and domainator matrix_report on the network's maximum spanning tree
    (domainatoredux transform_matrix --mst, not timed). Split events depend only on the
    spanning tree, so the scan gives the same answer from a file of n - 1 edges.

Single-threaded closeness is skipped above --max-edges-single-thread edges (default 1e8:
A_n28000 and A_n40000), where it would take about 2.5 h and 17 h.

One repeat per network by default; scaling exponents are fitted on log-log axes. The
Python and Rust split events are checked for parity.

Outputs:
  results/scaling/networks.tsv     per-network structure: nodes, edges, split events,
                                   BFS work
  results/scaling/timing_runs.tsv  one row per timed run
  results/scaling/file_sizes.tsv   HDF size of the full matrix and of its spanning tree, for
                                   the synthetic and the real networks, and whether the
                                   split events from the two are identical

--sizes-only fills in file_sizes.tsv for the networks already generated, without timing.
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
from common import RESULTS, ROOT, WORK, load_config

# name -> (nodes, kind, value); kind: "p" = pair fraction, "k" = mean degree
NETWORKS = {
    "A_n2500":  (2500, "p", 0.3),
    "A_n5000":  (5000, "p", 0.3),
    "A_n10000": (10000, "p", 0.3),
    "A_n14000": (14000, "p", 0.3),
    "A_n20000": (20000, "p", 0.3),
    "A_n28000": (28000, "p", 0.3),
    "A_n40000": (40000, "p", 0.3),
    "B_n5000":  (5000, "k", 1000),
    "B_n10000": (10000, "k", 1000),
    "B_n20000": (20000, "k", 1000),
    "B_n40000": (40000, "k", 1000),
    "B_n80000": (80000, "k", 1000),
    "B_n160000": (160000, "k", 1000),
    "C_k250":   (10000, "k", 250),
    "C_k500":   (10000, "k", 500),
    "C_k2000":  (10000, "k", 2000),
    "C_k4000":  (10000, "k", 4000),
    "C_k8000":  (10000, "k", 8000),
}
# series membership: B_n10000 is also the k = 1000 point of series C
SERIES = {
    "A": ["A_n2500", "A_n5000", "A_n10000", "A_n14000", "A_n20000", "A_n28000", "A_n40000"],
    "B": ["B_n5000", "B_n10000", "B_n20000", "B_n40000", "B_n80000", "B_n160000"],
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


def expected_edges(name):
    n, kind, v = NETWORKS[name]
    return n * v / 2 if kind == "k" else v * n * (n - 1) / 2


def spanning_tree(hdf: Path, dux: str) -> Path:
    """<name>.mst.hdf beside the input: its maximum spanning forest (not timed).

    Needs domainatoredux 4fc3a5b or later: earlier builds wrote an unreadable label table
    above 65,535 nodes.
    """
    mst = hdf.with_suffix(".mst.hdf")
    if not mst.exists():
        tmp = mst.with_suffix(".tmp.hdf")
        subprocess.run([dux, "transform_matrix", "-i", hdf, "--mst", "--hdf_out", tmp],
                       check=True, stdout=subprocess.DEVNULL)
        tmp.rename(mst)
    return mst


def report_json(hdf: Path, out: Path, dux: str) -> dict:
    """domainatoredux matrix_report JSON for hdf, run untimed if not already present."""
    if not out.exists():
        subprocess.run([dux, "matrix_report", "-i", hdf, "--json_out", out,
                        "--html_out", out.with_suffix(".html")], check=True,
                       stdout=subprocess.DEVNULL)
    return json.loads(out.read_text())


def stored_edges(hdf: Path) -> int:
    import h5py
    with h5py.File(hdf) as f:
        return int(f["SPARSE_CSR_INDICES"].shape[0])


def size_row(name, kind, hdf, full_json, mst_json, dux) -> dict:
    """File sizes of a network and its spanning tree, and split-event parity between them."""
    mst = spanning_tree(hdf, dux)
    a, b = report_json(hdf, full_json, dux), report_json(mst, mst_json, dux)
    return dict(network=name, kind=kind, nodes=a["nodes"], edges=stored_edges(hdf),
                hdf_bytes=hdf.stat().st_size, mst_edges=stored_edges(mst),
                mst_hdf_bytes=mst.stat().st_size,
                mst_split_events_identical=(a["split_events"] == b["split_events"]
                                            and a["split_event_total"] == b["split_event_total"]),
                split_events_total=a["split_event_total"])


def file_sizes(names, work, dux):
    """results/scaling/file_sizes.tsv for the given synthetic networks plus the real ones."""
    f = OUT / "file_sizes.tsv"
    rows = pd.read_csv(f, sep="\t").to_dict("records") if f.exists() else []
    have = {r["network"] for r in rows}
    outdir = work / "outputs"
    outdir.mkdir(exist_ok=True)
    todo = [(n, "synthetic", work / f"{n}.hdf") for n in names]
    todo += [(n, "real", WORK / f"{n}.hdf") for n in load_config()["networks"]]
    for name, kind, hdf in todo:
        if name in have or not hdf.exists():
            continue
        o = outdir / name
        r = size_row(name, kind, hdf, Path(f"{o}.rs.mr.json"), Path(f"{o}.rs.mst.mr.json"), dux)
        rows.append(r)
        print(f"{name:9s} full {r['hdf_bytes'] / 1e6:9.1f} MB   spanning tree "
              f"{r['mst_hdf_bytes'] / 1e6:6.2f} MB   split events identical: "
              f"{r['mst_split_events_identical']}", flush=True)
        pd.DataFrame(rows).to_csv(f, sep="\t", index=False)
    return rows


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
    ap.add_argument("--max-edges-single-thread", type=float, default=1e8,
                    help="skip single-threaded closeness on networks with more edges")
    ap.add_argument("--generate-only", action="store_true")
    ap.add_argument("--sizes-only", action="store_true",
                    help="only fill in file_sizes.tsv for networks already generated")
    args = ap.parse_args(argv)
    py = [sys.executable, "-I"]

    args.work.mkdir(parents=True, exist_ok=True)
    OUT.mkdir(parents=True, exist_ok=True)
    order = sorted(args.networks, key=expected_edges)
    if args.sizes_only:
        file_sizes(order, args.work, args.domainatoredux)
        return 0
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
        mst = spanning_tree(hdf, args.domainatoredux)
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
            ("domainator_rs", "matrix_report_mst"):
                [args.domainatoredux, "matrix_report", "-i", mst, "--html_out", f"{o}.rs.mst.mr.html",
                 "--json_out", f"{o}.rs.mst.mr.json", "--profile_stages"],
            ("domainator_py", "matrix_report_mst"):
                ["domainator", "matrix_report", "-i", mst, "--html_out", f"{o}.py.mst.mr.html",
                 "--json_out", f"{o}.py.mst.mr.json", "--profile_stages"],
        }
        if expected_edges(name) > args.max_edges_single_thread:
            del methods[("closeness_rs", "threads1")]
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
    file_sizes(order, args.work, args.domainatoredux)
    print(f"wrote {runs_f}, {nets_f} and {OUT / 'file_sizes.tsv'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
