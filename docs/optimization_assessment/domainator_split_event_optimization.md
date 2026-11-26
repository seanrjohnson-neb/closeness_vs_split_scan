# domainator: speeding up the split-event scan

**Status:** historical. This assessment describes domainator 1.0.0-rc.3 (`3f2dc42`). Most of its steps
(the compiled spanning-tree scan, a typed radix sort, and reading an upper-triangle matrix without
mirroring it) were then implemented upstream in commit `e9ad233`; see domainator's CHANGELOG. The
benchmark now runs that commit, and the timings measured before the change are in
[`before_optimization/`](before_optimization/).

**Applies to:**
- domainator 1.0.0-rc.3, commit `3f2dc42`;
- the `matrix_report` and `build_ssn --html_out` code paths, which both build a `MaxTree`.

**Measured on:** i9-10900K (10 cores / 20 threads), 31 GB RAM, WSL2, Python 3.13, numpy 2.5.

**Prototypes:** the measured alternatives (with parity assertions) are in
[`prototypes/python/`](prototypes/python/). See [`prototypes/README.md`](prototypes/README.md)
for how to run them.

**Summary:**
- On a 33.5M-edge network, `matrix_report` takes 80 s. About 95% of that is two
  implementation costs, not the algorithm:
  - numpy's generic sort for structured arrays;
  - a pure-Python Kruskal loop.
- Three small changes would cut it to about 8 s, with output identical to today's. Two more
  moderate changes would reach about 3 s.

## 1. Baseline

`domainator matrix_report --profile_stages` timings, median of 3 runs, single thread:

| network | nodes | edges | load_matrix | build_edge_table | build_max_tree | render | wall |
|---|---|---|---|---|---|---|---|
| GH45 | 3,200 | 2.6 M | 0.31 s | 1.83 s | 3.71 s | 0.08 s | 6.5 s |
| GH19 | 11,290 | 23.5 M | 1.66 s | 19.1 s | 34.8 s | 0.24 s | 56.6 s |
| GH51 | 10,086 | 33.5 M | 2.17 s | 28.1 s | 48.1 s | 0.24 s | 79.9 s |

Peak RSS on GH51 is 2.1 GB. Both of the slow stages scale linearly with E. The Kruskal loop
costs about 1.4 µs per edge.

## 2. Parity requirements (any optimization must keep these)

1. **Edge order.** Order edges by score descending, then `source` descending, then `target`
   descending.
   - Today this comes from a stable ascending sort on `score` over the row-major lower
     triangle, followed by `[::-1]` (`data_matrix.py:743`).
   - Every (source, target) pair is unique, so the order is a strict total order. Any sort
     that reproduces the full key gives identical output.
   - **A sort on score alone does not.** Within a group of tied scores (common: 55% of GH55's
     edges sit at the 181 cap), the order decides which edges enter the MST,
     and therefore the `min_child` values and the split events.
2. **Zeros and symmetrization.** `skip_zeros=True` and `agg=max` keep their current meaning.
3. **Summary statistics.** If mean, median and the histogram are computed differently, keep
   numpy's summation (pairwise `np.mean`) so the reported values don't change in the last
   digits.
4. **`MaxTree` attributes.** Keep the MST edge list, the per-MST-edge `edges_above` and
   `mst_above` counts, and the gap counts (`edge_count`) bit-identical.

**Check after each step:**
- the `matrix_report --json_out` output (`split_events`, merge events, edge statistics) must
  be byte-identical before and after;
- `MaxTree.mst_edges` and `edges_above_by_mst_edge` must be equal;
- run on GH55, GH68, GH45 and GH51 (`~/hornung_bench_work/*.hdf`), plus the synthetic networks
  in `~/hornung_bench_work/synth/`, which include heavy ties at the score cap.

## 3. Steps, highest gain per unit of effort first

### P1. Move the Kruskal loop out of Python: 48 s → ~0.3 s on GH51 (effort S)

- **Where:** `src/domainator/ssn_edges.py`, `MaxTree.__init__` (line 588). The loop starts
  around line 654. `find` and `union` are closures at lines 621 and 635.
- **Now:** for every edge, Python reads numpy scalars (`int(...)`, `float(...)`), tracks tie
  groups, calls the closure-based union-find, and appends tuples to Python lists. That is
  about 1.4 µs per edge, or 48 s for 33.5M edges.
- **Change:** move the loop body into an `@numba.njit` function. numba is already a
  dependency (`numba >=0.59` in `pyproject.toml`).
  - The function takes `source`, `target` and `score` as contiguous arrays.
  - It does union-find over an int32 parent array, with path halving and union by size. That
    doesn't change which edges are accepted.
  - It writes into preallocated (n − 1)-length arrays: MST source, target, score,
    `edge_count`, `edges_above` and `mst_above`. Convert those to the existing list
    attributes afterwards, if the public API needs lists.
- **Measured** in a prototype of the same loop: **0.27 s on GH51**, 0.016 s on GH45. Output is
  bit-identical for the MST edges, gap counts, `edges_above` and `mst_above`.
- **Parity risk:** none, provided the tie-group logic (`if score != group_score`) is copied
  exactly.
- **Also:** cache the compiled function (`cache=True`) so the first call doesn't pay about 1 s
  of JIT time.

### P2. Replace the structured-array sort: 28 s → ~5 s on GH51 (effort S)

- **Where:** `src/domainator/data_matrix.py`, `sorted_undirected_edges` (line 696). The sort is
  at line 743.
- **Now:** the code builds a packed structured array of `score` (f64), `source` (i32) and
  `target` (i32), then calls `edges.sort(order="score", kind="stable")`. numpy can't use its
  fast typed sort here: it falls back to a generic timsort that compares whole records. That
  is about 8.6× slower than sorting the score column by itself.
- **Change:** keep the three columns as separate arrays, in the same row-major lower-triangle
  order as today, so the stable tie order is preserved. Then compute
  `order = np.argsort(-score, kind="stable")` over the **reversed** arrays, and gather
  `score`, `source` and `target` with `order`.
  - Reversing first and sorting by descending score stably reproduces exactly "stable
    ascending, then `[::-1]`".
  - Construct `SortedUndirectedEdges` from the gathered arrays.
- **Measured:** argsort plus gather takes 3.6 s + 0.9 s on GH51 (0.21 s on GH45). Order was
  verified identical on GH45 and GH68.
- **Parity risk:** none if the reverse-then-stable-sort equivalence is kept. Add a unit test
  with many tied scores.
- **Ruled out:** a rank-packed uint64 key sorted with `np.sort`. It is also exact, but
  `searchsorted` dominates its cost (about 5.4 s at 33.5M edges), so it isn't faster.

### P3. Validate the edge table once: −0.5 to −0.8 s on GH51 (effort S)

- **Where:** `SortedUndirectedEdges.__post_init__` runs about six O(E) consistency checks. They
  run once when `sorted_undirected_edges` builds the table, and again in `MaxTree.__init__`,
  which makes a masked copy (`ssn_edges.py:593`).
- **Change:** skip the checks for internal construction (for example a private
  `_validated=True` flag, or a constructor that is trusted), or skip the masked copy when
  `skip_zeros` has already removed zeros.

### P4. A faster exact sort: ~5 s → ~1.7 s for edge extraction and sort (effort M)

Once P2 is in, the sort is the largest remaining cost.

- **Change:** a stable LSD radix sort in numba over a monotone integer encoding of the scores.
  - Map each f64 to a u64 that sorts in the same order, so negative scores and NaN keep
    today's ordering.
  - Optionally, do a counting-sort pass to bring edges into reverse row-major order first.
- **Expected:** about 1.5–2 s on GH51, single thread.
- **Parity risk:** low, but needs tests for ties, ±0.0 and NaN.

### P5. Read the upper triangle directly instead of mirroring: −1.8 s (effort M)

- **Where:** `data_matrix.py:111` (`mirror_upper_triangle`), called from the HDF reader at
  line 509.
- **Now:** an upper-triangle file is expanded into a full symmetric CSR on load, and the edge
  table then takes `tril` of it again. The mirror costs about 1.8 s of the 2.2 s load on GH51.
- **Change:** when the stored layout is `SPARSE_CSR_UPPER_TRIANGLE` and the caller only needs
  undirected edges (the `matrix_report` and `MaxTree` paths), build the edge arrays straight
  from the stored triangle. Mirror lazily, only when something actually needs full rows.
- **Parity:** the edge set is the same, but the extraction must produce the same pre-sort
  order that P2 relies on, i.e. lower-triangle row-major order. Equivalently, fold the
  difference into the sort key: it only has to reproduce the final order in §2.1.

### P6. `build_ssn`: don't loop over every edge in Python (effort S–M)

- **Where:** `src/domainator/build_ssn.py:154`, the `for ... in matrix.triangular_iter(...)`
  loop that builds network edges. `MaxTree` is built at line 262.
- **Change:** when no network file is written, skip the edge loop. When one is written, use
  vectorized threshold masks instead of a per-edge Python iterator.
- **Gain:** P1 and P2 apply to `build_ssn` too, since it builds the same `MaxTree`.

## 4. Expected result on GH51

| stage | now | after P1–P3 | after P1–P5 |
|---|---|---|---|
| load_matrix | 2.2 s | 2.2 s | ~0.5 s |
| build_edge_table | 28.1 s | ~5 s | ~1.7 s |
| build_max_tree | 48.1 s | ~0.3–0.6 s | ~0.3 s |
| render_outputs | 0.24 s | 0.24 s | 0.24 s |
| **total** | **79.9 s** | **~8 s** | **~3 s** |

The per-stage numbers are measured in prototypes. The totals are sums of those parts, so they
are estimates.

**Floor.** The cost can't go much below one sort of E keys plus E union-find steps plus the
load. That is about 2–2.5 s single-threaded on GH51 for compiled code, and P1–P5 get within
about 1.5× of it.

## 5. Not worth doing

- **Filter-Kruskal or stopping early once n − 1 MST edges are found.** The last tied group of
  MST edges starts at 46–99% of the sorted list (GH68 46%, GH55 94%, GH51 98%, GH45 99%).
  - Early exit saves almost nothing.
  - Filter-Kruskal saves under 1 s, and it would mean re-deriving `edges_above` and the gap
    counts, which is a real parity risk.
- **Union-find tuning on its own.** Once the loop is compiled, union-find costs about 0.2 s.
- **`component_size_summary_by_threshold`** (`ssn_hierarchy.py:99`). It loops only over the
  n − 1 MST edges, which is negligible (0.02 s on GH45).

## 6. Asymptotics

After these changes the split-event scan costs:
- O(E log E) for the sort, or O(E) with the radix sort in P4;
- O(E α(n)) for union-find;
- O(n) for the summaries.

It does not depend on how many thresholds are reported. For comparison, a closeness-centrality
sweep (Hornung & Terrapon 2023) costs about O(n · E) per threshold, multiplied by the number of
thresholds. The split-event scan's advantage over closeness therefore grows with the number of
nodes, and the remaining constant factors (§1) are the only thing narrowing it today. See the
`hornung_benchmark/` README for the measured comparison.
