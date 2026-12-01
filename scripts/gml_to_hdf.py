#!/usr/bin/env python3
"""Convert a Hornung & Terrapon e-value GML network into a domainator HDF matrix.

The GML files are directed (BLAST all-vs-all: most pairs appear once per query
direction, with slightly different e-values), carry the e-value as a quoted
string ``weight``, and can be multi-GB once decompressed. networkx cannot load the
large ones in reasonable memory, so this is a streaming regex parser that turns
each decompressed chunk straight into numpy arrays.

Scores are ``-log10(evalue)``. BLAST prints e-values below ~1e-180 as ``0.0``;
those map to ``--zero-evalue-score`` (default 181, one step above the floor).
Directed pairs are symmetrized by keeping the max score (min e-value), which is
domainator's ``agg=max`` SSN convention. Self loops are dropped. Every node in
the GML is kept, including nodes with no edges.

Writes ``<out>.hdf`` (domainator DataMatrix, data_type ``score``) and
``<out>.convert.json`` with counts and a round-trip check.
"""

from __future__ import annotations

import argparse
import bz2
import json
import re
import sys
import time
from pathlib import Path

import numpy as np
import scipy.sparse as sp

from domainator.data_matrix import DataMatrix

NODE_RE = re.compile(rb'node\s*\[\s*id\s+(\d+)\s+label\s+"([^"]*)"')
EDGE_RE = re.compile(rb'edge\s*\[\s*source\s+(\d+)\s+target\s+(\d+)\s+weight\s+"?([^"\s\]]+)"?')
BLOCK_END = re.compile(rb"\n\s*\]\s*\n")
CHUNK = 64 << 20


def open_stream(path: Path):
    return bz2.open(path, "rb") if path.suffix == ".bz2" else open(path, "rb")


def parse_gml(path: Path):
    """Return (node_ids, labels, src_ids, tgt_ids, evalue_strings_as_float)."""
    node_ids, labels = [], []
    src_parts, tgt_parts, w_parts = [], [], []
    n_edge_blocks = 0
    carry = b""
    with open_stream(path) as fh:
        while True:
            data = fh.read(CHUNK)
            buf = carry + data
            if data:
                # cut after the last complete block so no record straddles chunks
                last = None
                for last in BLOCK_END.finditer(buf, max(0, len(buf) - (1 << 20))):
                    pass
                if last is None:
                    carry = buf
                    continue
                piece, carry = buf[:last.end()], buf[last.end():]
            else:
                piece, carry = buf, b""
            for m in NODE_RE.finditer(piece):
                node_ids.append(int(m.group(1)))
                labels.append(m.group(2).decode())
            edges = EDGE_RE.findall(piece)
            n_edge_blocks += piece.count(b"edge [")
            if edges:
                arr = np.array(edges, dtype="S40")
                src_parts.append(arr[:, 0].astype(np.int64))
                tgt_parts.append(arr[:, 1].astype(np.int64))
                w_parts.append(arr[:, 2].astype(np.float64))
            if not data:
                break
    src = np.concatenate(src_parts) if src_parts else np.empty(0, np.int64)
    tgt = np.concatenate(tgt_parts) if tgt_parts else np.empty(0, np.int64)
    w = np.concatenate(w_parts) if w_parts else np.empty(0, np.float64)
    if n_edge_blocks != len(src):
        raise SystemExit(f"{path}: parsed {len(src)} edges but saw {n_edge_blocks} "
                         f"'edge [' blocks -- unexpected GML layout")
    return np.array(node_ids, np.int64), labels, src, tgt, w


def unique_labels(node_ids, labels):
    seen, out, collisions = set(), [], 0
    for nid, lab in zip(node_ids, labels):
        if lab in seen:
            lab = f"{lab}#id{nid}"
            collisions += 1
        seen.add(lab)
        out.append(lab)
    return out, collisions


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("gml", type=Path, help=".gml or .gml.bz2")
    ap.add_argument("-o", "--out", type=Path, required=True, help="output .hdf path")
    ap.add_argument("--zero-evalue-score", type=float, default=181.0)
    ap.add_argument("--check-sample", type=int, default=20000,
                    help="random edges re-checked after reloading the HDF")
    args = ap.parse_args(argv)

    t0 = time.perf_counter()
    node_ids, raw_labels, src, tgt, evalue = parse_gml(args.gml)
    t_parse = time.perf_counter() - t0
    print(f"{args.gml.name}: {len(node_ids)} nodes, {len(src)} directed edges "
          f"parsed in {t_parse:.1f}s", flush=True)

    order = np.argsort(node_ids, kind="stable")
    node_ids = node_ids[order]
    raw_labels = [raw_labels[i] for i in order]
    if len(np.unique(node_ids)) != len(node_ids):
        raise SystemExit("duplicate node ids in GML")
    labels, collisions = unique_labels(node_ids, raw_labels)
    n = len(node_ids)
    i = np.searchsorted(node_ids, src)
    j = np.searchsorted(node_ids, tgt)
    if np.any(node_ids[np.minimum(i, n - 1)] != src) or np.any(node_ids[np.minimum(j, n - 1)] != tgt):
        raise SystemExit("edge refers to an undeclared node id")

    if np.any(evalue < 0) or not np.all(np.isfinite(evalue)):
        raise SystemExit("negative or non-finite e-value")
    zero = evalue == 0
    with np.errstate(divide="ignore"):
        score = np.where(zero, args.zero_evalue_score, -np.log10(np.where(zero, 1.0, evalue)))
    finite_max = float(score[~zero].max()) if (~zero).any() else float("nan")
    if finite_max >= args.zero_evalue_score:
        raise SystemExit(f"--zero-evalue-score {args.zero_evalue_score} is not above the "
                         f"largest finite score {finite_max}")

    self_loop = i == j
    i, j, score = i[~self_loop], j[~self_loop], score[~self_loop]
    lo, hi = np.minimum(i, j), np.maximum(i, j)
    key = lo * n + hi
    # max score per unordered pair: sort by (key, score) and keep each key's last row
    o = np.lexsort((score, key))
    key, lo, hi, score = key[o], lo[o], hi[o], score[o]
    last = np.r_[key[1:] != key[:-1], True]
    first = np.r_[True, key[1:] != key[:-1]]
    pair_count = np.diff(np.r_[np.flatnonzero(first), len(key)])
    lo, hi, uscore = lo[last], hi[last], score[last]
    # how different are the two directions where both exist?
    min_per_pair = score[first]
    both = pair_count >= 2
    dir_diff = (uscore - min_per_pair)[both]

    m = len(uscore)
    csr = sp.csr_array((np.r_[uscore, uscore], (np.r_[lo, hi], np.r_[hi, lo])), shape=(n, n))
    matrix = DataMatrix(csr, labels, labels, data_type="score", copy_data=False)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    t1 = time.perf_counter()
    matrix.write(str(args.out), "hdf")
    t_write = time.perf_counter() - t1

    # round trip
    back = DataMatrix.from_file(str(args.out))
    bcsr = sp.csr_array(back.data) if not sp.issparse(back.data) else back.data.tocsr()
    rng = np.random.default_rng(0)
    pick = rng.choice(m, size=min(args.check_sample, m), replace=False) if m else np.empty(0, int)
    got = np.asarray(bcsr[lo[pick], hi[pick]]).ravel()
    got_t = np.asarray(bcsr[hi[pick], lo[pick]]).ravel()
    ok = (list(back.rows) == labels and bcsr.nnz == 2 * m
          and np.array_equal(got, uscore[pick]) and np.array_equal(got_t, uscore[pick]))

    degree = np.bincount(np.r_[lo, hi], minlength=n)
    info = {
        "source": str(args.gml),
        "hdf": str(args.out),
        "nodes": int(n),
        "nodes_without_edges": int((degree == 0).sum()),
        "directed_edges_in_gml": int(len(src)),
        "self_loops_dropped": int(self_loop.sum()),
        "undirected_edges": int(m),
        "pairs_in_both_directions": int(both.sum()),
        "pairs_in_one_direction": int((~both).sum()),
        "direction_score_diff_median": float(np.median(dir_diff)) if len(dir_diff) else 0.0,
        "direction_score_diff_max": float(dir_diff.max()) if len(dir_diff) else 0.0,
        "zero_evalue_directed_edges": int(zero.sum()),
        "zero_evalue_score": args.zero_evalue_score,
        "undirected_edges_at_zero_evalue_score": int((uscore == args.zero_evalue_score).sum()),
        "score_min": float(uscore.min()) if m else None,
        "score_max_finite": finite_max,
        "label_collisions_renamed": collisions,
        "parse_seconds": round(t_parse, 2),
        "write_seconds": round(t_write, 2),
        "roundtrip_ok": bool(ok),
    }
    side = args.out.with_suffix(".convert.json")
    side.write_text(json.dumps(info, indent=2) + "\n")
    print(json.dumps(info, indent=2))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
