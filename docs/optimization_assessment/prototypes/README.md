# Prototypes behind the split-event optimization plans

These standalone microbenchmarks produced the "measured" numbers in
[`../domainator_split_event_optimization.md`](../domainator_split_event_optimization.md)
and
[`../domainatoredux_split_event_optimization.md`](../domainatoredux_split_event_optimization.md).

They target domainator 1.0.0-rc.3 (`3f2dc42`) and domainatoredux `1954a94`, the versions before
the optimizations were made upstream; they will not run unchanged against later versions, and they
are not part of the container. They are **assessment code, not patches.** They copy the current logic of each tool, time it
stage by stage, and time faster alternatives against it. Neither repository is modified.

Every alternative **asserts** that it gives the current edge order and the current MST, so a
run that finishes cleanly is also a parity check.

## Python: `python/`

Run these in the `domainator` conda env (domainator 1.0.0-rc.3, numba installed).

| script | what it does |
|---|---|
| `py_breakdown.py <file.hdf> [nocurrent]` | Times domainator's split-event pipeline sub-stage by sub-stage: h5 read, mirror, `_max_symmetrized`, `tril`, `tocoo`, the structured-array sort, `SortedUndirectedEdges` validation, `MaxTree`, `component_size_summary_by_threshold`. It then times the alternatives: direct upper-triangle extraction, stable `argsort(-score)` with a gather (step P2), stats without a sort, and a numba Kruskal (step P1). It asserts the edge order and every `MaxTree` array (MST edges, gap counts, `edges_above`, `mst_above`) against the current implementation. `nocurrent` skips the slow current path, for large inputs. |
| `py_rankkey.py <file.hdf>` or `py_rankkey.py synthetic` | A rejected alternative: pack the dense score rank and the pair index into a uint64 and `np.sort` it. It is exact (asserted against the current order), but `searchsorted` dominates, so it is no faster than step P2. Requires n < 65,536. |

```bash
conda run --no-capture-output -n domainator python -I python/py_breakdown.py ~/hornung_bench_work/GH45.hdf
```

`py_breakdown.py` uses a few private attributes: `DataMatrix._max_symmetrized`, and
`MaxTree._edges_above_by_mst_edge` and `_mst_edges_above_by_mst_edge`. It is tied to rc.3 and
may need small edits for later versions.

## Rust: `rust_edge_pipeline/`

A standalone crate (only dependency: rayon) that copies domainatoredux's edge pipeline:
- `mirror_upper_triangle`;
- both branches of `symmetric_edges_desc`, the sparse `HashMap` and the dense scan;
- the `sort_by` comparator;
- Kruskal with the tie-group bookkeeping.

It times each part, then times the alternatives:

| label | alternative | plan step |
|---|---|---|
| altA | extract `(score, hi, lo)` straight from the upper-triangle CSR, then `sort_unstable_by` / `par_sort_unstable_by` | R2 |
| altB | packed `u128` keys with `sort_unstable` / `par_sort_unstable` | R3 |
| altC | counting-sort transpose plus 11-bit LSD radix (no faster) | — |

It also times stats without a sort (median via `select_nth_unstable`). It asserts that every
alternative's order, the dense path's order and the MST are identical to the current sparse
path.

```bash
cd rust_edge_pipeline
python dump_csr.py ~/hornung_bench_work/GH45.hdf /tmp/csr     # writes GH45.{val,ind,ptr}
CARGO_TARGET_DIR=/tmp/rbench_target cargo run --release -- GH45 /tmp/csr
# for large inputs: append "skipcur" to skip the slow HashMap path
# (it then uses the dense path as the reference)
```

Notes:
- The `skipcur` reference is the dense path, which needs n² × 8 bytes of RAM (0.8 GB at
  10k nodes).
- Build with the default target CPU so the timings match a stock domainatoredux release build.

## Provenance

- Written during the read-only assessment of 2026-11-22.
- Run on GH55, GH68, GH45 and GH51 (`~/hornung_bench_work/*.hdf`), on an i9-10900K with 31 GB
  of RAM under WSL2.
- Raw outputs from those runs were not kept. Rerun the scripts to reproduce them.
- After being copied here, both prototypes were re-run on GH55 from this folder (using
  `dump_csr.py` for the Rust input). Both finished with all parity assertions passing.
