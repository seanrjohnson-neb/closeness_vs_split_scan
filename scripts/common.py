"""Shared helpers for the Hornung closeness benchmark.

Threshold semantics everywhere: at threshold t the network keeps edges with
score > t, where score = -log10(e-value). This is Hornung & Terrapon's "e-value
below the cutoff" and domainator's strictly-above ``--threshold``.
"""

from __future__ import annotations

import collections
import os
import time
from pathlib import Path

import numpy as np
import scipy.sparse as sp
import yaml

# Where things live. The Makefile exports these; the defaults suit running a script by hand
# from a checkout of this repository.
ROOT = Path(__file__).resolve().parent.parent                       # code: Makefile, config.yaml
DATA = Path(os.environ.get("HB_DATA", ROOT / "data/hdf"))           # bundled <FAM>.hdf inputs
OUT = Path(os.environ.get("HB_OUT", ROOT / "run"))                  # one benchmark run
RESULTS = OUT / "results"
FIGURES = OUT / "figures"
WORK = Path(os.environ.get("HB_WORK", OUT / "work"))                # scratch: HDF copies, tool outputs


def load_config() -> dict:
    """config.yaml; ``HB_NETS`` (space-separated, set by the Makefile) selects a subset."""
    cfg = yaml.safe_load((ROOT / "config.yaml").read_text())
    want = os.environ.get("HB_NETS", "").split()
    if want:
        cfg["networks"] = {k: cfg["networks"][k] for k in want}
    return cfg


def grid(base_cutoff: float, grid_max: float) -> np.ndarray:
    return np.arange(base_cutoff, grid_max + 0.5, 1.0)


def load_edges(hdf: Path):
    """(edges, seconds). edges = domainator SortedUndirectedEdges (agg=max)."""
    from domainator.data_matrix import DataMatrix
    t0 = time.perf_counter()
    matrix = DataMatrix.from_file(str(hdf))
    edges = matrix.sorted_undirected_edges(skip_zeros=True, agg=max)
    return edges, time.perf_counter() - t0


def adjacency(n: int, src: np.ndarray, tgt: np.ndarray):
    a = sp.csr_matrix((np.ones(len(src), np.int8), (src, tgt)), shape=(n, n))
    return (a + a.T).tocsr()


def bfs_work(n: int, src: np.ndarray, tgt: np.ndarray) -> float:
    """sum over non-singleton components of n_c * (n_c + 2 m_c)."""
    from scipy.sparse.csgraph import connected_components
    _, lab = connected_components(adjacency(n, src, tgt), directed=False)
    size = np.bincount(lab, minlength=lab.max() + 1).astype(float)
    adj = np.bincount(lab[src], minlength=len(size)).astype(float) * 2
    keep = size >= 2
    return float((size[keep] * (size[keep] + adj[keep])).sum())


def pick_thresholds(full_grid: np.ndarray, sample: int) -> np.ndarray:
    if sample <= 0 or sample >= len(full_grid):
        return full_grid
    idx = np.unique(np.linspace(0, len(full_grid) - 1, sample).round().astype(int))
    return full_grid[idx]


# --------------------------------------------------------------------------- #
# The two functions below were copied from ``ssn_closeness_report.py`` (the
# closeness-vs-threshold report script of the domainator SSN manuscript), so this
# repository has no outside imports.
# --------------------------------------------------------------------------- #

def split_events(tree, metric: str):
    """One row per threshold, with the individual merges behind each total.

    ``component_size_summary_by_threshold`` scores every MST edge separately;
    matrix_report then sums the rows sharing a threshold. Grouping the same rows
    into a size -> count histogram keeps both readings.
    """
    import pandas as pd
    from domainator.ssn_hierarchy import (COMPONENT_MERGE_IMPACT_COL, COMPONENT_THRESHOLD_COL,
                                          component_size_summary_by_threshold)
    summary = component_size_summary_by_threshold(tree, merge_impact_metric=metric)
    if len(summary) < 2:
        return pd.DataFrame(columns=["threshold_value", "merge_impact",
                                     "merge_size_counts", "largest_merge", "merge_count"])
    grouped = collections.defaultdict(collections.Counter)
    for threshold, impact in zip(summary[1:, COMPONENT_THRESHOLD_COL],
                                 summary[1:, COMPONENT_MERGE_IMPACT_COL]):
        if impact > 0:
            grouped[float(threshold)][int(impact)] += 1
    rows = []
    for threshold in sorted(grouped):
        counts = grouped[threshold]
        rows.append({
            "threshold_value": threshold,
            "merge_impact": float(sum(size * n for size, n in counts.items())),
            "merge_size_counts": dict(sorted(counts.items(), reverse=True)),
            "largest_merge": float(max(counts)),
            "merge_count": int(sum(counts.values())),
        })
    return pd.DataFrame(rows)


def average_closeness(adjacency, n_nodes: int, chunk: int = 512) -> float:
    """Mean closeness over all nodes, matching networkx ``wf_improved=False``.

    For each node: (reachable - 1) / (sum of distances to reachable nodes), per
    component; an isolated node scores 0. Distances are computed with scipy BFS in
    row chunks so the full n x n matrix is never materialized.
    """
    from scipy.sparse.csgraph import shortest_path
    if n_nodes == 0:
        return 0.0
    total = 0.0
    for start in range(0, n_nodes, chunk):
        idx = np.arange(start, min(start + chunk, n_nodes))
        dist = shortest_path(adjacency, method="D", unweighted=True,
                             directed=False, indices=idx)
        finite = np.isfinite(dist)
        finite[np.arange(len(idx)), idx] = False          # exclude self
        reach = finite.sum(axis=1)
        summed = np.where(finite, dist, 0.0).sum(axis=1)
        total += np.where(summed > 0, reach / np.where(summed > 0, summed, 1), 0.0).sum()
    return float(total / n_nodes)
