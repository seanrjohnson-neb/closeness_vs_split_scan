# domainatoredux: speeding up the split-event scan

**Status:** historical. This assessment describes domainatoredux `1954a94`. Its steps (one sort, edges
read straight from the sparse matrix, a parallel sort and mirror, and `build_ssn` without dense copies)
were then implemented upstream in commits `828d55e` and `1076d69`; see domainatoredux's CHANGELOG. The
benchmark now runs `1076d69`, and the timings measured before the change are in
[`before_optimization/`](before_optimization/).

**Applies to:**
- domainatoredux commit `1954a94`, crate `domainator-core`;
- the `matrix_report` and `build_ssn --html_out` code paths, which both build a `MaxTree`.

**Measured on:** i9-10900K (10 cores / 20 threads), 31 GB RAM, WSL2, rustc 1.99, release build.

**Prototypes:** the replica of the current pipeline and the measured alternatives (with parity
assertions) are in [`prototypes/rust_edge_pipeline/`](prototypes/rust_edge_pipeline/). See
[`prototypes/README.md`](prototypes/README.md) for how to run them.

**Summary:**
- On a 33.5M-edge network, `matrix_report` takes 45 s. Almost all of it goes to building a
  SipHash `HashMap` of every matrix entry, and that work is done **twice**.
- The Kruskal step itself takes 0.2 s.
- Reading edges straight from the CSR, sorting once with a packed key, and reusing that sort
  would bring `matrix_report` to about 2.3 s (about 1.2 s on 20 threads).
- `build_ssn` would drop from 9.2 s to about 2 s, and would no longer need O(n²) memory.

## 1. Baseline

Timings are `--profile_stages`, median of 3 runs, single thread:

| network | nodes | edges | `matrix_report`: load | edge_table | max_tree | wall | `build_ssn --html_out` wall |
|---|---|---|---|---|---|---|---|
| GH45 | 3,200 | 2.6 M | 0.14 s | 0.85 s | 0.81 s | 1.8 s | 0.65 s |
| GH19 | 11,290 | 23.5 M | 1.65 s | 13.3 s | 13.3 s | 28.4 s | 7.6 s |
| GH51 | 10,086 | 33.5 M | 2.36 s | 21.3 s | 21.7 s | 45.3 s | 9.2 s |

Peak RSS on GH51 is 5.2 GB for `matrix_report` and 3.6 GB for `build_ssn`.

The table below is from a replica of the current code, which reproduces these timings on GH51
(per call, single thread):

| step | time |
|---|---|
| `HashMap<(usize, usize), (f64, u8)>` build over 67M mirrored entries | 18.3 s |
| drain the map into a `Vec` | 0.63 s |
| stable `sort_by` on `(f64, usize, usize)` | 4.0 s |
| **sparse `symmetric_edges_desc`, total** | **22.9 s** (run twice: ≈ edge_table + max_tree) |
| dense `symmetric_edges_desc` (densify 0.14 + n²/2 scan 1.19 + sort 3.35) | 4.7 s |
| Kruskal | 0.19 s |
| `mirror_upper_triangle` during load | 2.1 s (of the 2.4 s load) |

**Why `build_ssn` is 5× faster than `matrix_report`.**
- `build_ssn` calls `subset_matrix` (`tools/build_ssn.rs:99`). With no subset, that still returns
  `Storage::Dense(m.densify())` (around line 109).
- `MaxTree::from_matrix` then takes the dense branch of `symmetric_edges_desc`, which never
  builds the hash map.

So `build_ssn` is faster by accident, and it pays for it with two n × n f64 copies: 0.8 GB at
10k nodes, about 26 GB at 40k, and about 80 GB at 100k.

## 2. Parity requirements (any optimization must keep these)

1. **Edge order.** Edges are ordered by score descending, then `hi` descending, then `lo`
   descending (`hi > lo`).
   - This is the comparator at `matrix/ssn.rs:182`, and it matches domainator (Python).
   - Every (hi, lo) pair is unique, so the order is a strict total order, and **an unstable
     sort on the full key is exact**.
   - A sort on score alone is not exact. Within a group of tied scores, the order decides which
     edges enter the MST, and therefore `min_child` and the split events.
2. **Symmetrization.** The sparse path matches scipy's `data.maximum(data.T)`. A pair stored on
   only one side is compared against an implicit 0.0 (`ssn.rs:164–178`).
   - NaN is currently handled differently in the two paths: the sparse path turns NaN into
     −inf and then into 0.0 or the other side's value, while the dense path keeps NaN.
   - Decide which behaviour is intended, and keep that one explicitly.
3. **Edge statistics.** `mean` is summed sequentially over the **descending** array. It
   already differs from numpy's pairwise sum in the last few digits, and should keep its own
   summation order so that reports don't change.
4. **The Python port.** The `split_events` in `matrix_report --json_out` are identical to
   domainator (Python) today, on all 7 Hornung & Terrapon networks and on all 15 synthetic
   networks of the scaling series. Keep it that way.

**Check after each step:**
- the `--json_out` output must be byte-identical before and after, on GH55, GH68, GH45 and GH51
  (`~/hornung_bench_work/*.hdf`) and on the synthetic networks in `~/hornung_bench_work/synth/`,
  which include heavy ties at the score cap;
- `MaxTree::export_mst_edges()` must be equal before and after.

## 3. Steps, highest gain per unit of effort first

### R1. Sort once; derive edge statistics from the MST's sorted edges: −21 s on GH51 (effort S)

- **Where:** `tools/matrix_report.rs:115–150`. It calls `edge_scores_desc(matrix)`
  (`matrix/ssn.rs:377`), which runs the whole symmetrize-and-sort pipeline. It then calls
  `MaxTree::from_matrix(matrix)` (`ssn.rs:189`), which runs it again.
- **Change:**
  - Add `MaxTree::from_sorted_edges(n, Vec<(f64, usize, usize)>)`, or have `from_matrix` return
    or keep the sorted score column.
  - Compute mean, median, min, max and the histogram from that column.
  - If the statistics have to be reported before the tree is built, sort once and pass the
    sorted edges to both.
- **Parity:** this is the same descending array, so the sequential sum is unchanged.

### R2. Replace the `HashMap` with direct CSR extraction: 18.9 s → 0.2–0.5 s (effort S–M)

- **Where:** the `Storage::Sparse` branch of `symmetric_edges_desc` (`ssn.rs:142`, the hash map
  at lines 164–178).
- **Now:** SipHash, about 2 GB of buckets, and random access, which works out to about 270 ns
  per entry.
- **Change:**
  - **If the matrix is exactly symmetric** (always true for `SPARSE_CSR_UPPER_TRIANGLE` files;
    check other files in O(E)): emit `(score, row, col)` for each stored entry with `row > col`.
    Measured: **0.19 s** on GH51.
  - **The general case, max(M, Mᵀ):** build the CSR transpose with a counting sort, then merge
    each row of M with the same row of Mᵀ in one O(E) pass, using the implicit-0.0 rule from §2.2.
    Expected about 0.5 s.
  - Keep the NaN semantics you chose in §2.2.

### R3. Faster exact sort: 4.0 s → 1.2 s (0.4 s on 20 threads) (effort S)

- **Where:** `edges.sort_by(...)` at `ssn.rs:182`.
- **Change:** pack the key into a `u128`, then sort it with `sort_unstable()`, or with
  `par_sort_unstable()` from rayon (already a workspace dependency).
  - The high 64 bits hold the score mapped to an order-preserving u64, inverted so that higher
    scores come first. The order-preserving map is `total_cmp`'s: flip the sign bit for
    positives, all bits for negatives.
  - The low 64 bits hold `hi` and `lo` as two inverted u32s.
  - Then unpack.

  The order is exact because the key is unique (§2.1).
- **Measured on GH51:**

  | sort | time |
  |---|---|
  | `sort_unstable_by` on 16-byte tuples | 2.38 s |
  | packed u128, `sort_unstable` | 1.17 s |
  | packed u128, `par_sort_unstable`, 20 threads | 0.42 s |
  | counting transpose + 5-pass LSD radix | 0.90 + 0.94 s (no faster here) |

- **Related:** if a caller only needs the median and not the sorted order, `select_nth_unstable`
  takes 0.09 s.

### R4. Cheaper load: 2.4 s → 0.5–0.7 s (effort S–M)

- **Where:** `matrix/hdf5_io.rs:227` (`mirror_upper_triangle`, called at line 160). It builds a
  `Vec<Vec<…>>` per row.
- **Change:**
  - Mirror with two passes into flat CSR arrays: count row lengths, prefix-sum them, then
    scatter.
  - Better still, for tools that only need undirected edges, keep the stored upper triangle and
    extract from it directly. R2's symmetric fast path then needs no mirror at all.

### R5. `build_ssn`: no densifying, and no edge scan unless a network file is written: 9.2 s → ~2 s, and O(E) memory (effort S)

- **Where:**
  - `subset_matrix` (`tools/build_ssn.rs:99`, the `None` branch near line 109): densifies even
    when there is no subset.
  - `default_edges` (`build_ssn.rs:235`, called at line 305): a second densify and scan over
    all 33.5M edges, with node-name comparisons to orient each edge. That is about 1.5–2 s,
    wasted when only `--html_out` is requested.
- **Change:**
  - Return the matrix unchanged, or a cheap clone of its sparse storage, when `subset` is
    `None`.
  - Build `MaxTree` through the R1–R3 path.
  - Skip `default_edges` when no network output (XGMML, etc.) is requested.
- **Why it matters beyond speed:** the dense copies are O(n²) memory. They are the only part of
  the split-event pipeline that doesn't scale with E, and they rule `build_ssn` out for networks
  above about 35k nodes on a 32 GB machine.
- **Seen in the synthetic scaling series:** at a fixed mean degree of 1,000, `build_ssn` time
  grew as n^1.9 while edges grew as n^1.0. The 40k- and 80k-node networks could not be run,
  because the dense copies would need 26 GB and 102 GB.

## 4. Expected result on GH51

| | now | after R1–R5 (1 thread) | with `par_sort_unstable` (20 threads) |
|---|---|---|---|
| load | 2.4 s | 0.5–0.7 s | 0.5 s |
| edge table (statistics) | 21.3 s | ~0.05 s | ~0.05 s |
| extract + sort + Kruskal | 21.7 s | ~1.6 s | ~0.8 s |
| **`matrix_report` total** | **45.3 s** | **~2.3 s** | **~1.2 s** |
| **`build_ssn --html_out` total** | **9.2 s** | **~2 s** | **~1 s** |
| peak RSS (`matrix_report`) | 5.2 GB | ~1.5 GB (estimated) | |

The per-step numbers are measured in a standalone replica that was checked to produce the same
edge order and MST on GH55, GH68, GH45 and GH51. The totals are sums of those parts, so they are
estimates.

**Floor.** The cost can't go much below the load, plus one sort of E 16-byte keys, plus E
near-constant-time union-find steps. That is about 2–2.5 s single-threaded on GH51, and about
1 s on 20 threads. After R1–R5, domainatoredux would be at that floor.

## 5. Not worth doing

- **Filter-Kruskal, or stopping early after n − 1 MST edges.** The last tied group of MST edges
  starts at 46–99% of the sorted list (GH68 46%, GH55 94%, GH51 98%, GH45 99%). The saving is
  under 1 s, and it would mean re-deriving `edges_above` and the gap counts.
- **Union-find tuning.** Kruskal already takes 0.19 s.
- **Radix sort instead of a packed `sort_unstable`.** It was no faster on GH51 (see R3).

## 6. Asymptotics

After R1–R5 the split-event scan costs:
- O(E log E) for the sort;
- O(E α(n)) for union-find;
- O(n) for the summaries and merge events.

It does not depend on the number of thresholds, and needs O(E) memory once R5 removes the
densifying.

Remaining features that scale worse:
- the optional `--knn_projection`, which is O(thresholds × max_k);
- anything else that densifies the matrix.

For comparison, a closeness-centrality sweep (Hornung & Terrapon 2023) costs about O(n · E) per
threshold, multiplied by the number of thresholds. The `hornung_benchmark/` README has the
measured comparison and the synthetic scaling series.
