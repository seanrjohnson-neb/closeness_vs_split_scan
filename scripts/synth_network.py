#!/usr/bin/env python3
"""Generate a synthetic SSN as a domainator HDF score matrix.

Model: a fixed hierarchical "sequence space" in 12 dimensions:
8 families x 5 subfamilies x 4 groups. Each level offsets its center from its
parent's, with spreads of 1.0, 0.45 and 0.2. Points are drawn around their group
center with spread 0.1, and the group weights are Dirichlet-distributed. The
hierarchy is fixed by ``--hierarchy-seed``, so networks of different sizes sample
the *same* family, only more or less densely.

Edges: the ``--pair-fraction`` closest pairs, by Euclidean distance. A pair's score is
its distance rank, mapped through the empirical score quantile function of a
reference network (default GH51). Score marginals are therefore realistic, and the
nested clusters produce split events at every scale. Scores are capped exactly as in
the real data, so there are ties at the cap.

Choose the density with either ``--pair-fraction`` p (E ~ p n^2 / 2) or
``--mean-degree`` k (p = k / (n - 1)).
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np
import scipy.sparse as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import RESULTS, WORK  # noqa: E402

DIM = 12
BRANCH = (8, 5, 4)
SPREAD = (1.0, 0.45, 0.2)
LEAF_SPREAD = 0.1
QUANTILES = RESULTS / "scaling/score_quantiles.json"


def hierarchy(seed: int):
    rng = np.random.default_rng(seed)
    centers = np.zeros((1, DIM))
    for b, s in zip(BRANCH, SPREAD):
        centers = (np.repeat(centers, b, axis=0)
                   + rng.normal(0, s, (len(centers) * b, DIM)))
    weights = rng.dirichlet(np.full(len(centers), 0.7))
    return centers, weights


def score_quantiles(reference_hdf: Path, k: int = 2001) -> np.ndarray:
    if QUANTILES.exists():
        q = json.loads(QUANTILES.read_text())
        if q["reference"] == str(reference_hdf):
            return np.array(q["quantiles"])
    from domainator.data_matrix import DataMatrix
    m = DataMatrix.from_file(str(reference_hdf))
    d = m.data if sp.issparse(m.data) else sp.csr_array(m.data)
    s = sp.triu(d, k=1).tocoo().data
    s = s[s > 0]
    qs = np.quantile(s, np.linspace(0, 1, k))
    QUANTILES.parent.mkdir(parents=True, exist_ok=True)
    QUANTILES.write_text(json.dumps({"reference": str(reference_hdf), "quantiles": qs.tolist()}))
    return qs


def close_pairs(x: np.ndarray, p: float, seed: int, chunk: int = 1024):
    """Upper-triangle pairs with distance below the p-quantile: (i, j, d)."""
    n = len(x)
    rng = np.random.default_rng(seed + 1)
    a = rng.integers(0, n, 4_000_000)
    b = rng.integers(0, n, 4_000_000)
    keep = a != b
    dsamp = np.linalg.norm(x[a[keep]] - x[b[keep]], axis=1)
    cut2 = float(np.quantile(dsamp, p)) ** 2
    sq = (x * x).sum(1)
    I, J, D = [], [], []
    for lo in range(0, n, chunk):
        hi = min(n, lo + chunk)
        d2 = sq[lo:hi, None] + sq[None, lo:] - 2.0 * (x[lo:hi] @ x[lo:].T)
        d2[np.tril_indices(hi - lo, k=0, m=n - lo)] = np.inf   # j <= i
        r, c = np.nonzero(d2 < cut2)
        I.append((r + lo).astype(np.int32))
        J.append((c + lo).astype(np.int32))
        D.append(np.sqrt(np.maximum(d2[r, c], 0)).astype(np.float32))
    return np.concatenate(I), np.concatenate(J), np.concatenate(D)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("-n", "--nodes", type=int, required=True)
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--pair-fraction", type=float)
    g.add_argument("--mean-degree", type=float)
    ap.add_argument("-o", "--out", type=Path, required=True)
    ap.add_argument("--reference", type=Path, default=WORK / "GH51.hdf")
    ap.add_argument("--hierarchy-seed", type=int, default=0)
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args(argv)
    from domainator.data_matrix import DataMatrix

    t0 = time.perf_counter()
    n = args.nodes
    p = args.pair_fraction if args.pair_fraction is not None else args.mean_degree / (n - 1)
    centers, weights = hierarchy(args.hierarchy_seed)
    rng = np.random.default_rng(args.seed)
    leaf = rng.choice(len(centers), n, p=weights)
    x = (centers[leaf] + rng.normal(0, LEAF_SPREAD, (n, DIM))).astype(np.float64)
    i, j, d = close_pairs(x, p, args.seed)
    # rank by distance: closest pair -> highest score quantile
    order = np.argsort(d, kind="stable")
    u = np.empty(len(d))
    u[order] = (np.arange(len(d)) + 0.5) / len(d)
    qs = score_quantiles(args.reference)
    score = np.interp(1.0 - u, np.linspace(0, 1, len(qs)), qs)
    n_edges = len(d)
    del d, u, order
    # close_pairs returns i < j only, so this is the upper triangle of a symmetric matrix;
    # writing it with symmetric=True stores exactly what the full symmetric matrix would,
    # at half the peak memory (the 240M-edge networks need it)
    csr = sp.csr_array((score, (i, j)), shape=(n, n))
    del score, i, j
    labels = [f"s{k}" for k in range(n)]
    args.out.parent.mkdir(parents=True, exist_ok=True)
    DataMatrix.write_hdf(csr, str(args.out), labels, labels, data_type="score", symmetric=True)
    info = dict(nodes=n, edges=int(n_edges), pair_fraction=p, mean_degree=2 * n_edges / n,
                groups=len(centers), groups_used=int(len(np.unique(leaf))),
                hierarchy_seed=args.hierarchy_seed, seed=args.seed,
                reference=str(args.reference), seconds=time.perf_counter() - t0)
    args.out.with_suffix(".json").write_text(json.dumps(info, indent=2) + "\n")
    print(json.dumps(info))
    return 0


if __name__ == "__main__":
    sys.exit(main())
