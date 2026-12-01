#!/usr/bin/env python3
"""Vectorized closeness sweep with scipy BFS, timed.

Uses ``common.average_closeness`` (scipy ``shortest_path(unweighted=True)`` in row
chunks, as in the SSN manuscript's closeness report script), on the same graphs and
with the same score > t semantics as the other implementations. Single process.

For networks where a full sweep would take a day, ``--sample`` / ``--sources``
work as in closeness_networkx.py: timed thresholds are a subset of the grid, and
at each one the BFS runs from a random subset of sources and is scaled by n / S.
"""

from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import numpy as np
import pandas as pd
from scipy.sparse.csgraph import connected_components, shortest_path

from common import adjacency, average_closeness, bfs_work, grid, load_edges, pick_thresholds



def sampled_closeness_time(adj, nodes, chunk=512) -> float:
    t0 = time.perf_counter()
    for start in range(0, len(nodes), chunk):
        shortest_path(adj, method="D", unweighted=True, directed=False,
                      indices=nodes[start:start + chunk])
    return time.perf_counter() - t0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("hdf", type=Path)
    ap.add_argument("-o", "--out", type=Path, required=True)
    ap.add_argument("--min", type=float, required=True)
    ap.add_argument("--max", type=float, default=180)
    ap.add_argument("--sample", type=int, default=0)
    ap.add_argument("--sources", type=int, default=0)
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args(argv)

    edges, load_s = load_edges(args.hdf)
    n = edges.n_nodes
    print(f"{args.hdf.name}: {n} nodes, {len(edges)} edges, loaded in {load_s:.2f}s", flush=True)
    rng = np.random.default_rng(args.seed)
    rows = []
    t_all = time.perf_counter()
    for t in pick_thresholds(grid(args.min, args.max), args.sample):
        keep = edges.score > t
        src, tgt = edges.source[keep], edges.target[keep]
        t0 = time.perf_counter()
        adj = adjacency(n, src, tgt)
        n_comp = connected_components(adj, directed=False)[0]
        build_s = time.perf_counter() - t0
        full = args.sources <= 0 or args.sources >= n
        row = dict(threshold=float(t), number_subnetworks=int(n_comp), number_nodes=n,
                   number_edges=int(keep.sum()), build_seconds=build_s)
        if full:
            t0 = time.perf_counter()
            row["average_closeness"] = average_closeness(adj, n)
            row["closeness_seconds_measured"] = time.perf_counter() - t0
            row["sources_timed"] = n
        else:
            nodes = np.sort(rng.choice(n, size=args.sources, replace=False))
            row["average_closeness"] = float("nan")
            row["closeness_seconds_measured"] = sampled_closeness_time(adj, nodes)
            row["sources_timed"] = len(nodes)
            row["bfs_work"] = bfs_work(n, src, tgt)
        row["closeness_seconds_all_sources"] = (row["closeness_seconds_measured"]
                                                * n / row["sources_timed"])
        rows.append(row)
        print(f"  t={t:g}: {row['number_edges']} edges, "
              f"{row['closeness_seconds_all_sources']:.2f}s", flush=True)
    total = time.perf_counter() - t_all
    df = pd.DataFrame(rows)
    df.to_csv(args.out, sep="\t", index=False)
    print(f"wrote {args.out}; sweep loop {total:.1f}s, load {load_s:.2f}s")
    return 0


if __name__ == "__main__":
    sys.exit(main())
