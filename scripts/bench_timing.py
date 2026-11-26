#!/usr/bin/env python3
"""Time domainator split-event scanning and the Rust closeness sweep.

For every network, runs each method ``--repeats`` times, serially, under
``/usr/bin/time`` (wall, user, sys, max RSS), and parses each tool's own stage
timings so matrix loading can be separated from computation:

  domainator_py  matrix_report --html_out --json_out --profile_stages
  domainator_py  build_ssn --threshold 0 --html_out
  domainator_rs  matrix_report  (domainatoredux, same flags; its default thread pool,
                                 one thread per physical core)
  domainator_rs  build_ssn      (domainatoredux, same flags)
  domainator_rs  *_threads1     the same two, pinned to one core with ``taskset -c 0``
                                 (domainatoredux sizes its pool to the cores it may use)
  closeness_rs   closeness_sweep, {1, all} threads x {incremental, not}

The Python closeness baselines (networkx, scipy) take hours and are run by their own
scripts; ``summarize_timing.py`` merges everything.

The tools are taken from PATH (inside the container: the pinned builds). Hardware and
software versions are recorded separately, in ``<out>/system.json`` (system_info.py).
"""

from __future__ import annotations

import argparse
import json
import os
import re
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import pandas as pd

from common import RESULTS, WORK, load_config

TIME_FMT = "@@TIME wall=%e user=%U sys=%S rss_kb=%M"
STAGE_RE = re.compile(r"^\s+(\w+): ([\d.]+)s", re.M)


def timed(cmd: list[str]) -> dict:
    proc = subprocess.run(["/usr/bin/time", "-f", TIME_FMT, *cmd],
                          capture_output=True, text=True)
    if proc.returncode != 0:
        raise SystemExit(f"command failed ({proc.returncode}): {' '.join(cmd)}\n{proc.stderr[-3000:]}")
    m = re.search(r"@@TIME wall=([\d.]+) user=([\d.]+) sys=([\d.]+) rss_kb=(\d+)", proc.stderr)
    out = dict(wall_s=float(m[1]), user_s=float(m[2]), sys_s=float(m[3]), max_rss_mb=int(m[4]) / 1024)
    out.update({f"stage_{k}": float(v) for k, v in STAGE_RE.findall(proc.stderr)})
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--work", type=Path, default=WORK, help="dir holding <FAM>.hdf (local disk)")
    ap.add_argument("--closeness-bin", default="closeness_sweep")
    ap.add_argument("--domainatoredux", default="domainatoredux")
    ap.add_argument("--networks", nargs="*", help="default: all in config.yaml")
    ap.add_argument("--repeats", type=int, default=3)
    ap.add_argument("--out", type=Path, default=RESULTS / "timing_runs.tsv")
    args = ap.parse_args(argv)

    cfg = load_config()
    nets = args.networks or list(cfg["networks"])
    args.out.parent.mkdir(parents=True, exist_ok=True)

    outdir = args.work / "bench_outputs"
    outdir.mkdir(parents=True, exist_ok=True)
    nthreads = os.cpu_count()
    rows = []
    for fam in nets:
        hdf = args.work / f"{fam}.hdf"
        base = cfg["networks"][fam]["base_cutoff"]
        o = outdir / fam
        methods = {
            ("domainator_py", "matrix_report"):
                ["domainator", "matrix_report", "-i", hdf, "--html_out", f"{o}.py.mr.html",
                 "--json_out", f"{o}.py.mr.json", "--profile_stages"],
            ("domainator_py", "build_ssn"):
                ["domainator", "build_ssn", "-i", hdf, "--threshold", "0",
                 "--html_out", f"{o}.py.ssn.html"],
            ("domainator_rs", "matrix_report"):
                [args.domainatoredux, "matrix_report", "-i", hdf, "--html_out", f"{o}.rs.mr.html",
                 "--json_out", f"{o}.rs.mr.json", "--profile_stages"],
            ("domainator_rs", "build_ssn"):
                [args.domainatoredux, "build_ssn", "-i", hdf, "--threshold", "0",
                 "--html_out", f"{o}.rs.ssn.html"],
            ("domainator_rs", "matrix_report_threads1"):
                ["taskset", "-c", "0", args.domainatoredux, "matrix_report", "-i", hdf,
                 "--html_out", f"{o}.rs1.mr.html", "--json_out", f"{o}.rs1.mr.json", "--profile_stages"],
            ("domainator_rs", "build_ssn_threads1"):
                ["taskset", "-c", "0", args.domainatoredux, "build_ssn", "-i", hdf, "--threshold", "0",
                 "--html_out", f"{o}.rs1.ssn.html"],
        }
        for threads in (1, nthreads):
            for inc in (True, False):
                variant = f"threads{threads}_{'incremental' if inc else 'full'}"
                methods[("closeness_rs", variant)] = [
                    args.closeness_bin, "-i", hdf, "-o", f"{o}.rs.{variant}.tsv",
                    "--min", str(base), "--max", str(cfg["grid_max"]),
                    "--threads", str(threads), "--json-out", f"{o}.rs.{variant}.json",
                    *([] if inc else ["--no-incremental"])]
        for (method, variant), cmd in methods.items():
            cmd = [str(c) for c in cmd]
            for rep in range(args.repeats):
                r = timed(cmd)
                if method == "closeness_rs":
                    j = json.loads(Path(cmd[cmd.index("--json-out") + 1]).read_text())
                    r["stage_load_matrix"] = j["load_seconds"]
                    r["stage_build_graph"] = j["graph_seconds"]
                    r["stage_sweep"] = j["sweep_seconds"]
                    r["thresholds"] = j["thresholds"]
                rows.append(dict(network=fam, method=method, variant=variant, repeat=rep, **r))
                print(f"{fam:5s} {method:14s} {variant:26s} rep{rep} wall {r['wall_s']:8.2f}s "
                      f"rss {r['max_rss_mb']:8.0f} MB", flush=True)
            pd.DataFrame(rows).to_csv(args.out, sep="\t", index=False)
        # parity of split events between the Python and Rust domainator
        a = json.loads(Path(f"{o}.py.mr.json").read_text())["split_events"]
        b = json.loads(Path(f"{o}.rs.mr.json").read_text())["split_events"]
        print(f"{fam}: python/rust split_events identical: {a == b} ({len(a)} events)")
        rows.append(dict(network=fam, method="parity", variant="split_events_identical",
                         repeat=0, wall_s=float(a == b)))
    pd.DataFrame(rows).to_csv(args.out, sep="\t", index=False)
    print(f"wrote {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
