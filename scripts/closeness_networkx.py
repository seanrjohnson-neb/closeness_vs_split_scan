#!/usr/bin/env python3
"""Hornung & Terrapon's closeness computation (networkx), timed per threshold.

Reproduces the ``whole_network`` row of ``get_metrics_closeness_by_component.py``:
``nx.closeness_centrality(G, wf_improved=False)`` averaged over every node of the
undirected network at the threshold. (Their script then repeats the computation for
every subnetwork, roughly doubling its cost; that second pass is not timed here, so
these timings flatter the original workflow.) GML parsing is also excluded: graphs
are built from the HDF edge list, and build time is reported separately.

A full networkx sweep of a large network takes days, so two kinds of sampling are
available, and every row says what was measured:

* ``--sample K``  time K evenly spaced thresholds of the grid instead of all;
* ``--sources S`` at each threshold, time single-source closeness for S random
  nodes and scale by n / S (each call is one BFS, so this is an unbiased estimate
  of the all-sources time). The average closeness is only reported when every
  source was run.

``--max-edges`` skips thresholds whose graph would not fit in memory as a networkx
Graph; the summary step extrapolates those from the BFS-work model.
"""

from __future__ import annotations

import argparse
import signal
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import networkx as nx
import numpy as np
import pandas as pd

from common import bfs_work, grid, load_edges, pick_thresholds


class Timeout(Exception):
    pass


def _alarm(signum, frame):
    raise Timeout()


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("hdf", type=Path)
    ap.add_argument("-o", "--out", type=Path, required=True)
    ap.add_argument("--min", type=float, required=True)
    ap.add_argument("--max", type=float, default=180)
    ap.add_argument("--sample", type=int, default=0, help="thresholds to time (0 = all)")
    ap.add_argument("--sources", type=int, default=0, help="sources per threshold (0 = all)")
    ap.add_argument("--max-edges", type=float, default=8e6)
    ap.add_argument("--timeout", type=int, default=7200, help="seconds per threshold")
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args(argv)

    edges, load_s = load_edges(args.hdf)
    n = edges.n_nodes
    print(f"{args.hdf.name}: {n} nodes, {len(edges)} edges, loaded in {load_s:.2f}s", flush=True)
    rng = np.random.default_rng(args.seed)
    signal.signal(signal.SIGALRM, _alarm)
    rows = []
    for t in pick_thresholds(grid(args.min, args.max), args.sample):
        keep = edges.score > t
        src, tgt = edges.source[keep], edges.target[keep]
        row = dict(threshold=float(t), number_nodes=n, number_edges=int(keep.sum()),
                   bfs_work=bfs_work(n, src, tgt), status="ok")
        if row["number_edges"] > args.max_edges:
            row["status"] = "skipped_max_edges"
            rows.append(row)
            print(f"  t={t:g}: {row['number_edges']} edges > --max-edges, skipped", flush=True)
            continue
        t0 = time.perf_counter()
        G = nx.Graph()
        G.add_nodes_from(range(n))
        G.add_edges_from(zip(src.tolist(), tgt.tolist()))
        row["build_seconds"] = time.perf_counter() - t0
        row["number_subnetworks"] = nx.number_connected_components(G)
        full = args.sources <= 0 or args.sources >= n
        nodes = None if full else rng.choice(n, size=args.sources, replace=False)
        row["sources_timed"] = n if full else len(nodes)
        signal.alarm(args.timeout)
        t0 = time.perf_counter()
        try:
            if full:
                c = nx.closeness_centrality(G, wf_improved=False)
                row["average_closeness"] = float(sum(c.values()) / n)
            else:
                for u in nodes:
                    nx.closeness_centrality(G, u=int(u), wf_improved=False)
                row["average_closeness"] = float("nan")
            measured = time.perf_counter() - t0
            row["closeness_seconds_measured"] = measured
            row["closeness_seconds_all_sources"] = measured * n / row["sources_timed"]
        except Timeout:
            row["status"] = "timeout"
            row["closeness_seconds_measured"] = float(args.timeout)
        finally:
            signal.alarm(0)
        del G
        rows.append(row)
        print(f"  t={t:g}: {row['number_edges']} edges, {row['status']}, "
              f"closeness {row.get('closeness_seconds_all_sources', float('nan')):.2f}s "
              f"(all sources), avg {row.get('average_closeness', float('nan')):.6f}", flush=True)
        pd.DataFrame(rows).to_csv(args.out, sep="\t", index=False)
    df = pd.DataFrame(rows)
    df.attrs["load_seconds"] = load_s
    df.to_csv(args.out, sep="\t", index=False)
    print(f"wrote {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
