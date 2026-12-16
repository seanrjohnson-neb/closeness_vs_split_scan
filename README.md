# Closeness centrality vs. domainator split-event scanning

A benchmark comparing two ways to choose thresholds for a sequence similarity network (SSN):

- **Average closeness centrality.** Used by [Hornung & Terrapon (PLOS Comput Biol 19(8): e1010881, 2023)](https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1010881).
- **Split-event plots.** Produced by [domainator](https://github.com/nebiolabs/domainator)
  (`build_ssn`, `matrix_report`) and its Rust port
  [domainatoredux](https://github.com/nebiolabs/domainatoredux).

The benchmark runs on the authors' own seven networks and answers two questions:

1. **Computational cost.** The closeness side includes an optimized, multicore, SIMD Rust
   implementation (`closeness_rs`), so closeness is compared at its best, not only as the
   original networkx code.
2. **Information content.** What, if anything, does the closeness curve show that the
   split-event plot does not?

Everything runs from one Apptainer image. The image builds every tool from pinned sources,
including domainator and domainatoredux, which are fetched from GitHub at fixed commits. The
input networks are downloaded from Zenodo
([10.5281/zenodo.23891746](https://doi.org/10.5281/zenodo.23891746)). The results of a full
run, and a record of the machine it ran on, are in [`prerun/`](prerun/).

## Quick start

Requirements:
- [Apptainer](https://apptainer.org) ≥ 1.2;
- x86-64 with AVX2;
- 32 GB of RAM;
- about 15 GB of free disk for scratch files.

The build needs network access to GitHub, PyPI and crates.io; the download needs Zenodo.

```bash
git clone https://github.com/seanrjohnson-neb/closeness_vs_split_scan.git
cd closeness_vs_split_scan

# 1. Build the image (~400 MB).
apptainer build --fakeroot hornung_benchmark.sif hornung_benchmark.def

# 2. Download the seven input networks from Zenodo into data/hdf (181 MB zip, 770 MB unpacked).
apptainer run hornung_benchmark.sif download

# 3. Check that everything works: two small networks, a few minutes.
apptainer run hornung_benchmark.sif runs/smoke smoke

# 4. The full benchmark into a named folder: ~9 h on a 10-core desktop.
apptainer run hornung_benchmark.sif runs/my_machine all WORK=/local/scratch/hb_work
```

Run the image from the repository root. The runner reads the input networks from
`./data/hdf`, or from the folder that `HB_DATA_DIR` names. It writes everything into the
output folder you name:

| path | contents |
|---|---|
| `<out>/system.json` | the hardware, OS, tool commits and package versions of this run |
| `<out>/results/` | every table (see [Outputs](#outputs)) |
| `<out>/figures/` | every figure, as PNG and SVG |
| `<out>/logs/` | `make.log` (the whole run), plus `bench.log`, `scaling.log` and `parity.log` |
| `WORK` (default `<out>/work`) | scratch: copies of the inputs, synthetic networks and tool outputs (~10 GB); delete it afterwards |

### Building the image

- `--fakeroot` needs the `newuidmap` helper (Debian/Ubuntu package `uidmap`) and subuid
  mappings for your user. Without them, build with `--ignore-subuid --fakeroot`. That mode
  runs the host's `fakeroot` inside the image, which is why the base image is Debian trixie
  (glibc 2.41).
- If `/tmp` is small, set `APPTAINER_TMPDIR` and `APPTAINER_CACHEDIR` to a larger local disk.
  The build uses a few GB.
- The pins are `%arguments` in [`hornung_benchmark.def`](hornung_benchmark.def). Change one
  with `--build-arg`, e.g.:
  - `--build-arg TARGET_CPU=x86-64-v2` for a CPU without AVX2 (closeness will be slower);
  - `--build-arg DOMAINATOR_COMMIT=<sha>` to benchmark another commit.

| pin | value |
|---|---|
| `DOMAINATOR_COMMIT` | `e9ad2339eebf08ff2e0ad69eec57d4b7164ff217` |
| `DOMAINATOREDUX_COMMIT` | `4fc3a5bddafdc86485e31a13320e96221433f176` |
| `RUST_TOOLCHAIN` | 1.99.0 |
| `TARGET_CPU` | `x86-64-v3` (AVX2), for `closeness_rs` |
| Python packages | [`container/requirements.txt`](container/requirements.txt), on Python 3.13 |

The build runs `cargo test` for `closeness_rs`, and then checks that every tool starts.

`apptainer run-help hornung_benchmark.sif` and `apptainer run hornung_benchmark.sif --help`
list the targets.

### Running

```
apptainer run hornung_benchmark.sif download
apptainer run hornung_benchmark.sif OUT_DIR [TARGET ...] [VAR=value ...]
```

`download` fetches the input networks and checks them against `data/hdf/SHA256SUMS`. If they
are already present and valid, it does nothing. `--force` downloads them again.

| target | what it does | time* |
|---|---|---|
| `all` (default) | everything below, in order | ~9 h |
| `smoke` | `all` on GH55 and PL26, 1 repeat, tiny baseline samples, 3 synthetic networks | minutes |
| `sweeps` | exact Rust closeness sweeps of the 7 networks (inputs to the analysis) | 1 min |
| `bench` | timings: domainator, domainatoredux, Rust closeness (3 repeats) | ~30 min |
| `baselines` | scipy and networkx closeness timings | ~2.5 h |
| `validate` | Rust vs. scipy vs. networkx agreement | seconds |
| `analyze` | information-content analysis | minutes |
| `scaling` | synthetic size series: 18 networks up to 160k nodes and 240M edges, plus spanning-tree file sizes | ~5.5 h |
| `parity` | complete split-event lists, domainator vs. domainatoredux, all 25 networks | minutes |
| `figures` | all figures and summary tables | seconds |

\* On the machine in [Pre-run results](#pre-run-results).

Targets are make targets, so an interrupted run resumes where it stopped. To redo a step,
delete its output under `results/`.

| variable | default | meaning |
|---|---|---|
| `WORK` | `<out>/work` | scratch folder |
| `NETS` | all seven | subset of networks, e.g. `NETS="GH55 GH68"` |
| `REPEATS` | 3 | repeats per timed command in `bench` |
| `SCALING_NETWORKS` | all 18 | subset of the synthetic series, e.g. `"A_n2500 B_n5000"` |

**For timings you can trust:**
- Put `WORK` on a local disk, not a network or synced folder. The timed tools read their
  inputs from `WORK`.
- Keep the machine otherwise idle.
- Run one benchmark at a time. Never pass `-j`.
- make cannot handle spaces in paths: `WORK` must not contain spaces. The output folder may,
  because the runner changes into it first.
- Apptainer mounts your home directory, the current directory and `/tmp` by default. If
  `WORK` or the output folder is elsewhere, add `--bind /that/path` after `apptainer run`.

### Running without the container

The [`Makefile`](Makefile) drives everything and does not depend on the container. Download
the inputs with `python3 scripts/download_data.py`, which uses only the Python standard
library. The Makefile needs:
- Python 3.13 with [`container/requirements.txt`](container/requirements.txt);
- domainator installed from the pinned commit;
- `domainatoredux` and `closeness_sweep` on `PATH`, or passed as `DUX=` and `CLOSENESS=`;
- GNU make, GNU `time` and `taskset`.

Build `closeness_sweep` with:

```bash
RUSTFLAGS="-C target-cpu=x86-64-v3" cargo build --release --locked --manifest-path closeness_rs/Cargo.toml
```

Then run `make OUT=runs/native all`. [`hornung_benchmark.def`](hornung_benchmark.def) is the
exact recipe.

## Repository layout

| path | contents |
|---|---|
| `hornung_benchmark.def` | Apptainer recipe |
| `container/` | the runner (`run_benchmark.sh`) and pinned Python packages |
| `Makefile` | the whole pipeline |
| `config.yaml` | per network: base cutoff, and the optima, node counts and runtimes the paper reports |
| `scripts/` | baselines, timing harness, synthetic networks, analysis, figures, GML conversion |
| `closeness_rs/` | Rust crate, binary `closeness_sweep` |
| `data/hdf/` | `SHA256SUMS` and a conversion record per network; the networks themselves (`<FAM>.hdf`) are downloaded here |
| `prerun/` | results of a full run, with `system.json` |

## Outputs

Inside each output folder (`prerun/` is one):

| path | contents |
|---|---|
| `system.json` | hardware, OS, tool commits, package versions, start time |
| `results/closeness/<FAM>.tsv` | exact closeness sweep per network: average closeness, components, edges, degree bound, partition-only prediction, BFS work per threshold |
| `results/closeness_scipy/`, `results/closeness_networkx/` | baseline sweeps (sampled where noted) with their logs |
| `results/splits/<FAM>.split_events.tsv`, `.mst_merges.tsv` | domainator split events (grouped) and every spanning-tree merge |
| `results/steps/<FAM>.tsv` | per grid step: closeness change and the split events falling in it |
| `results/information_summary.tsv`, `information/<FAM>.json`, `peaks.tsv`, `silent_intervals.tsv` | information-content results |
| `results/timing_runs.tsv` | every timed run: wall, user, sys, peak RSS, per-stage times |
| `results/timing_summary.tsv`, `timing_table.md` | medians per network and method, and the table below |
| `results/validation.tsv`, `extrapolation_check.tsv` | closeness agreement between implementations; check of the baseline extrapolation |
| `results/split_event_parity.tsv` | complete split-event lists, domainator vs. domainatoredux |
| `results/scaling/` | synthetic series: `networks.tsv` (network properties, split-event counts, parity), `timing_runs.tsv`, `summary.tsv`, `exponents.tsv`; `file_sizes.tsv` (full vs spanning-tree HDF size and split-event parity, synthetic and real networks) |
| `figures/` | `timing` (closeness and split events in two panels), `timing_combined` (all methods on one axis; both show measured times only, and `plot_timing.py --extrapolated` adds the extrapolated baselines), `timing_ratios` (closeness ÷ split-event time per real network, all split-event tools on `matrix_report`), `memory_combined` (`timing_combined` with peak RSS on the x axis; networkx and scipy are not shown because they run without memory measurement), `scaling`, `file_sizes` (panel D of `scaling`, on its own), `information_summary`, and `<FAM>.comparison` per network (PNG + SVG) |
| `logs/` | `make.log` with every command run, plus the timing, scaling and parity logs |

## Input data

The inputs are the seven networks from the paper: GH19, GH45, GH51, GH54, GH55, GH68 and
PL26, as domainator HDF score matrices. Each was converted from the authors' published GML
file (see the paper's data availability statement) by
[`scripts/gml_to_hdf.py`](scripts/gml_to_hdf.py).

- They are archived on Zenodo as
  [`hdf_converted_from_Hornung_and_Terrapon_2023.zip`](https://zenodo.org/records/23891746/files/hdf_converted_from_Hornung_and_Terrapon_2023.zip)
  ([10.5281/zenodo.23891746](https://doi.org/10.5281/zenodo.23891746)).
  [`scripts/download_data.py`](scripts/download_data.py) fetches the archive and checks its
  SHA-256. It then extracts `data/hdf/<FAM>.hdf` and checks each file against
  `data/hdf/SHA256SUMS`.
- The conversion records (`<FAM>.convert.json`) and `SHA256SUMS` are in this repository and
  in the archive.
- To regenerate the HDFs from the GML files, put the files named in `config.yaml` (`.gml` or
  `.gml.bz2`) in one folder, then run:

  ```bash
  apptainer run hornung_benchmark.sif runs/convert hdf-from-gml GML_DIR=/path/to/gml
  ```

  The new HDFs go to `runs/convert/hdf/`.

### Conversion

- **Score.** `-log10(e-value)`. BLAST prints e-values below about 1e-180 as `0.0`; these become
  **181**, one step above the smallest nonzero e-value in the data (1e-180). This affects 55% of
  GH55's edges. Those edges are never removed within the paper's sweep range, so the cap does
  not change any result.
- **Symmetrization.** The GML files are directed. Most pairs appear once per BLAST query
  direction, with slightly different e-values. Each pair keeps the **better** e-value (the
  max score), which is domainator's `agg=max` convention. Self-loops are dropped. Nodes with
  no edges are kept.
- **Check.** Every HDF was reloaded, and 20,000 random edges were compared with the GML in both
  directions (`roundtrip_ok` in each `<FAM>.convert.json`). Node counts match the paper:

| family | nodes (paper) | undirected edges | base cutoff | notes |
|---|---|---|---|---|
| GH55 | 1,052 (1,052) | 302,970 | 1e-5 | edge count matches the paper's "30,2970" |
| GH68 | 1,510 (1,510) | 1,137,111 | 1e-5 | |
| PL26 | 1,657 (1,657) | 1,371,271 | 1e-5 | |
| GH54 | 1,594 (1,594) | 1,269,601 | 1e-5 | |
| GH45 | 3,200 (3,200) | 2,570,368 | 1e-5 | the second, iterated GH45 SSN |
| GH19 | 11,290 (11,290) | 23,516,536 | 1e-10 | |
| GH51 | 10,086 (10,086) | 33,530,398 | 1e-10 | matches the paper's maximum edge count exactly |

## Definitions

- **Threshold.** At threshold *t* the network keeps edges with **score > t**, i.e. e-value
  < 10^−t.
  - This is the paper's rule: the "10E-5" GML files contain no e-value ≥ 1e-5.
  - It is also domainator's strictly-above `--threshold`.
  - The grid runs from the file's base cutoff to 180 in steps of 1, the paper's 10^−1 steps.
    That is 176 thresholds (171 for GH19 and GH51).
- **Closeness.** networkx `closeness_centrality(G, wf_improved=False)` averaged over **all**
  nodes, with singletons scoring 0. This is the `whole_network` row of the authors'
  `get_metrics_closeness_by_component.py`. The non-singleton average is also written out.
- **Split events.** domainator's maximum spanning tree plus `component_size_summary_by_threshold`,
  with the default `min_child` merge impact. This is what `matrix_report` and `build_ssn`
  plot.

## What is timed

Every timing is end-to-end wall time of one command, including loading the matrix, measured with
`/usr/bin/time`. CPU time and peak RSS are recorded too.

**Closeness:**

| method | how it runs | threads |
|---|---|---|
| networkx (the authors' method) | [`scripts/closeness_networkx.py`](scripts/closeness_networkx.py) | 1 |
| scipy BFS | [`scripts/closeness_scipy.py`](scripts/closeness_scipy.py) | 1 |
| `closeness_rs` | `closeness_sweep` | 1 and 20 (all logical CPUs), each with and without reuse of unchanged components |

**Split events:**

| method | command | threads |
|---|---|---|
| domainator (Python) | `domainator matrix_report`, `domainator build_ssn --html_out` | single-threaded; numba kernels compiled before timing starts |
| domainatoredux (Rust) | `domainatoredux matrix_report`, `domainatoredux build_ssn --html_out` | the default (one per physical core, 10 here), and 1 thread by pinning to one CPU with `taskset -c 0` |

The scipy and networkx baselines are too slow to run in full on the larger networks, so
some are sampled and extrapolated:
- they run on 10 evenly spaced thresholds;
- for the large networks, BFS starts from a random subset of S source nodes, and the time is
  scaled by n/S;
- the time for the thresholds not run is predicted from a BFS-work model, t(threshold) ∝
  Σ over components of n_c (n_c + 2 m_c), which the Rust sweep computes exactly.

The sampling per network is in the `Makefile` (`SCIPY_ARGS_*`, `NX_ARGS_*`). The 5 baselines
that also ran in full check the extrapolation: the 10-threshold prediction is within
**0.1–5.3%** of the measured total (`results/extrapolation_check.tsv`).

## The Rust closeness implementation (`closeness_rs`)

It computes exact networkx values. The work is organized as follows:

1. **Reading and graph layout.**
   - The HDF is read with the pure-Rust [`hdf5-pure`](https://crates.io/crates/hdf5-pure)
     crate, the HDF reader domainatoredux uses.
   - One CSR adjacency is built, with each node's neighbors sorted by descending score. The
     edges kept at any threshold are then a prefix of each list, so no graph is rebuilt per
     threshold.
2. **Exact reuse across thresholds.**
   - One union-find pass walks the thresholds from high to low.
   - A component that no edge between consecutive thresholds touched is identical at both, so
     its closeness sum is reused.
   - Only "dirty" components become BFS jobs. `--no-incremental` turns this off; tools that
     compute each threshold separately behave like that setting.
3. **Bit-parallel multi-source BFS** (MS-BFS; Then et al., VLDB 2014).
   - Each 256-bit `[u64; 4]` word per node carries 256 BFS sources at once. With AVX2 enabled,
     LLVM lowers the OR/AND-NOT loops to AVX2.
   - Each level chooses push or pull by estimated edge work. Pull stops early once every
     outstanding source has been found, which suits these very dense SSNs.
4. **Parallelism.** Every (threshold, component, 256-source batch) task goes into one rayon
   pool, in memory-bounded chunks. Results are summed in a fixed order, so output is
   deterministic regardless of thread count.

Unit tests (`cargo test`) compare every combination of lane width (1, 2, 4, 8 words), reuse
on/off, and chunking against a naive per-source BFS, on:
- paths and stars;
- graphs with isolates;
- the paper's Fig 1 graph, two cliques joined by a bridge;
- random graphs with more sources than lanes.

## Pre-run results

`prerun/` holds a complete `all` run, produced from the repository root with:

```bash
apptainer run hornung_benchmark.sif prerun all WORK=<local scratch>
```

Local absolute paths in its logs and JSON files are replaced with `<repo>` and `<work>`.

**System** ([`prerun/system.json`](prerun/system.json)):

| | |
|---|---|
| CPU | Intel Core i9-10900K @ 3.70 GHz: 10 cores / 20 threads, AVX2, no AVX-512 |
| RAM | 31.2 GB |
| OS | Windows 11 + WSL2, kernel 6.18.58.1-microsoft-standard-WSL2; container OS Debian 13 (trixie) |
| tools | domainator `e9ad233` (1.0.0-rc.3), domainatoredux `4fc3a5b`, rustc 1.99.0 (`x86-64-v3`), Python 3.13.18 |
| packages | numpy 2.5.4, scipy 1.18.1, networkx 3.7, numba 0.68.0, h5py 3.16.0, pandas 3.1.0, matplotlib 3.11.2 |
| run | 2026-11-28, 8 h 36 min |

The machine was a desktop with an interactive session open but otherwise idle.

### Correctness

- **Closeness** (`results/validation.tsv`). Rust and the baselines agree to **≤ 6e-15** at every
  threshold where a baseline computed closeness from all sources:
  - scipy: all 176 thresholds of GH55, GH68, PL26 and GH54, plus 10 thresholds of GH45;
  - networkx: all 176 thresholds of GH55, plus 10 thresholds of PL26.

  Edge and component counts match at every threshold for every network.
- **Split events** (`results/split_event_parity.tsv`). domainator and domainatoredux produce
  identical complete split-event lists, using `matrix_report --max_merge_events 0`, on all 7
  real networks (5 to 6,481 events each) and all 18 synthetic ones (7 to 7,738). Their
  `split_event_total` counts agree as well.
  - By default `matrix_report` lists the strongest 500 events, plus a few back-filled so that no
    stretch of the threshold axis is empty.
  - GH19 (6,481) and GH45 (2,797) have more events than that, as do 5 synthetic networks.
- **Reproduction of the paper.**
  - GH55 has its closeness minimum at 1e-11 (0.519) and jumps at 1e-12 (0.914) and 1e-29
    (0.971). These are the paper's chosen thresholds.
  - GH54 falls from 1.00 to 0.70 between 1e-5 and 1e-131.

### Computational cost

Sources: `results/timing_summary.tsv`, `results/timing_table.md`, `figures/timing.png`.

![Wall time per network and method](prerun/figures/timing.png)

How to read the table:
- Rust and domainator rows are the median of 3 runs.
- ⁽ᵉ⁾ marks an extrapolated baseline (see [What is timed](#what-is-timed)).
- "10 thr" is domainatoredux's default thread count on this machine; "20 thr" is
  `closeness_sweep --threads 20`.

| method | GH55 | GH68 | GH54 | PL26 | GH45 | GH19 | GH51 |
|---|---|---|---|---|---|---|---|
| *undirected edges* | *0.30 M* | *1.1 M* | *1.3 M* | *1.4 M* | *2.6 M* | *23.5 M* | *33.5 M* |
| Closeness, networkx (Hornung & Terrapon) | 36 min | 52 min⁽ᵉ⁾ | 10.8 h⁽ᵉ⁾ | 10.7 h⁽ᵉ⁾ | 11.2 h⁽ᵉ⁾ | 7.7 d⁽ᵉ⁾ | 28.2 d⁽ᵉ⁾ |
| Closeness, scipy BFS | 2.3 min | 6.8 min | 24 min | 30 min | 21 min⁽ᵉ⁾ | 6.3 h⁽ᵉ⁾ | 18.5 h⁽ᵉ⁾ |
| Closeness, Rust + reuse, 1 thr | 0.32 s | 0.91 s | 2.1 s | 2.0 s | 2.5 s | 66 s | 109 s |
| Closeness, Rust + reuse, 20 thr | 0.10 s | 0.23 s | 0.48 s | 0.83 s | 0.58 s | 14.4 s | 22.3 s |
| Split events, domainator `matrix_report` | 1.0 s | 1.1 s | 0.98 s | 0.97 s | 1.3 s | 3.9 s | 4.8 s |
| Split events, domainator `build_ssn` | 1.2 s | 1.2 s | 1.2 s | 1.2 s | 1.9 s | 4.2 s | 5.3 s |
| Split events, domainatoredux `matrix_report`, 1 thr | 0.03 s | 0.11 s | 0.13 s | 0.15 s | 0.34 s | 3.3 s | 4.6 s |
| Split events, domainatoredux `matrix_report`, 10 thr | 0.02 s | 0.07 s | 0.08 s | 0.08 s | 0.19 s | 1.4 s | 1.8 s |
| Split events, domainatoredux `build_ssn`, 1 thr | 0.04 s | 0.12 s | 0.14 s | 0.15 s | 0.34 s | 3.3 s | 4.5 s |
| Split events, domainatoredux `build_ssn`, 10 thr | 0.03 s | 0.07 s | 0.08 s | 0.08 s | 0.19 s | 1.4 s | 1.8 s |

For comparison, the paper reports 12 h for the GH55 sweep, and 5 days plus >120 GB of RAM for
GH51's 1e-10 network alone.

What the table shows:

- **Against the closeness code that exists today**, the split-event scan is faster by orders
  of magnitude:
  - domainator's Python `matrix_report` is **2,100–510,000× faster** than networkx;
  - it is **130–14,000× faster** than scipy BFS.

  The gap widens with network size, because a closeness sweep runs one BFS per node at every
  threshold.
- **Against an optimized closeness implementation** (`closeness_rs`), the gap is smaller but
  still large:
  - **Rust against Rust, one thread each.** domainatoredux `build_ssn` is **7.5–24× faster**
    than the closeness sweep. The ratio grows with network size: 24× on GH51 (4.5 s against
    109 s).
  - **Using the whole machine.** Closeness on 20 threads is **3–12× slower** than
    domainatoredux `matrix_report` on its default 10 threads.
  - **In CPU time**, the 20-thread closeness sweep uses **12–55× the CPU time** of
    domainatoredux `build_ssn`: 332 CPU-s against 6.0 CPU-s on GH51.
  - **Against Python.** On the five small networks (≤ 2.6M edges), the 20-thread Rust closeness
    sweep (0.1–0.8 s) is faster in wall time than domainator's Python `matrix_report` (about
    1 s). About 0.7 s of that is start-up: importing Python packages and loading compiled
    numba kernels. On GH19 and GH51 it is **3.7× and 4.6× slower** than Python.
- **Threads in domainatoredux.** 10 threads make the scan 1.8–2.5× faster than one thread on
  GH45, GH19 and GH51. On GH51, `matrix_report` goes from 4.6 s to 1.8 s. Most of the
  remaining time is loading the matrix and sorting edges.
- **Reuse in `closeness_rs`** changes little: at most about 20% on one thread. On 20 threads it is
  sometimes slower than recomputing every component (PL26: 0.83 s with reuse, 0.51 s without).
  Most of a sweep's work is at low thresholds, where every component changes.
- **Peak memory on GH51:**
  - domainatoredux: 1.5–1.8 GB;
  - domainator: 1.9 GB;
  - `closeness_rs`: 3.2–3.6 GB.

### Information content

Sources: `results/information_summary.tsv`, `figures/<FAM>.comparison.png`,
`figures/information_summary.png`.

![Information-content summary](prerun/figures/information_summary.png)

1. **Closeness rises only at split events.** For every network, 100% of the upward closeness
   change falls on threshold steps where the maximum spanning tree loses an edge, i.e. where the
   split plot has an event. This is a theorem, not a statistical tendency:
   - removing edges inside a component can only lengthen shortest paths, so closeness falls;
   - closeness can rise only when a component splits into pieces that are internally closer.

   Every closeness peak is therefore at a split event. The split plot shows *where* the
   candidates are.
2. **The paper's chosen thresholds are among the split plot's largest events**
   (`results/peaks.tsv`). All 14 optima in the paper fall on split steps:
   - 9 are the largest or second-largest split in their network;
   - 11 are in the top 5.

   The three exceptions are peaks that closeness ranks highly and the split plot ranks low:
   - GH68 1e-154, a split of 5 nodes, rank 19;
   - GH51 1e-147, a split of 129 nodes, rank 16;
   - GH54 1e-139, a split of 11 nodes, rank 17.

   Each follows a long decline in closeness, so a small split restores a lot of it.
3. **What the split plot does not show is the decline between splits.** Within a cluster,
   closeness drifts down as edges thin out with no split. The share of total closeness variation
   on steps with no split of ≥ 10 nodes is:
   - GH19: 18%
   - GH45 and GH51: 47%
   - GH55: 48%
   - GH68: 53%
   - GH54: 72%
   - PL26: 88%

   The largest such silent declines (`results/silent_intervals.tsv`):

   | network | interval | closeness change |
   |---|---|---|
   | GH68 | 1e-5 → 1e-50 | 0.998 → 0.40, no MST edge lost |
   | GH54 | 1e-5 → 1e-131 | 1.00 → 0.70 |
   | PL26 | 1e-46 → 1e-180 | 1.00 → 0.72 |
   | GH55 | 1e-29 → 1e-135 | 0.97 → 0.81 |

   This drift is how closeness ranks a split by what came before it, and it is the information
   the split plot genuinely lacks.
4. **Most of that drift is local, not about paths.** A degree-only bound on closeness costs O(E)
   per threshold and needs no BFS. It is exact for components of diameter ≤ 2 and an upper bound
   otherwise.
   - It tracks the step-to-step closeness change with correlation 0.90–0.99.
   - It reproduces the curve with R² 0.80–0.995, except on GH51.
   - On GH51 (R² −0.26), long paths dominate. The bound follows the shape but not the level.

   The part that genuinely needs BFS has a maximum of 0.03–0.25.

In short, the split-event plot finds every candidate threshold that closeness can find, at a
fraction of the cost. The closeness curve adds a single quantity: how far each cluster has
loosened since its last split. A degree or density summary computed alongside the spanning
tree would recover most of that without BFS.

### Scaling on larger synthetic networks

Sources: `results/scaling/`, `figures/scaling.png`.

The seven real networks stop at about 11k nodes and 33.5M edges. To see how the gap develops
beyond that, `make scaling` times every method except the scipy and
networkx baselines on 18 synthetic SSNs.

![Scaling on synthetic networks](prerun/figures/scaling.png)

**The model** ([`scripts/synth_network.py`](scripts/synth_network.py)):
- A hierarchical latent family: 8 × 5 × 4 nested groups in 12 dimensions, with sequences drawn
  around group centers.
- The closest fraction p of all pairs become edges.
- Each edge's score is its distance rank mapped onto **GH51's empirical score distribution**,
  including the cap at 181, so tie structure and threshold behavior resemble a real SSN.
- Thresholds, scoring and every command line are the same as for the real networks: 176
  thresholds, 1e-5 to 1e-180.

**Three series**, each varying one thing:

| series | what grows | nodes | edges | mean degree |
|---|---|---|---|---|
| **A**, more sequences of the same family | n, with pair fraction fixed at 0.3 (E ∝ n²) | 2.5k → 40k | 0.94M → 240M | 750 → 12,000 |
| **B**, more nodes at the same degree | n, with mean degree fixed at 1,000 (E ∝ n) | 5k → 160k | 2.5M → 80M | 1,000 |
| **C**, more edges on the same nodes | E, with n fixed at 10,000 | 10k | 1.25M → 40M | 250 → 8,000 |

Each network was timed once, and every run finished.
- Single-threaded closeness was skipped above 100M edges (A_n28000 and A_n40000), where it
  would take about 2.5 h and 17 h.
- Peak memory grows with the edge count. On A_n40000 every tool that reads the full matrix
  needed 11–13 GB. The runs on spanning trees never needed more than 0.3 GB.

**Fitted log-log exponents** (`results/scaling/exponents.tsv`):

| | A: time ∝ n^x | B: time ∝ n^x | C: time ∝ E^x |
|---|---|---|---|
| Rust closeness, 1 thread | **3.3** (to 20k nodes) | not a power law (R² 0.79) | not a power law (R² 0.90) |
| Rust closeness, 20 threads | **3.4** | not a power law (R² 0.82) | not a power law (R² 0.91) |
| BFS work model Σ n_c(n_c + 2m_c) | 3.0 | 1.0 | 1.9 |
| domainator `matrix_report` | 1.6 | 0.9 | 0.6 |
| domainatoredux `matrix_report`, 10 threads | 2.0 | 1.1 | 0.9 |
| domainatoredux `build_ssn`, 1 thread | 2.1 | 1.1 | 0.9 |
| domainatoredux `build_ssn`, 10 threads | 1.8 | 1.0 | 0.7 |
| domainatoredux `matrix_report` on the spanning tree, 10 threads | 0.7 | 1.0 | flat |
| edges | 2.0 | 1.0 | 1.0 |

1. **Split events cost time linear in E.** domainatoredux follows the edge count in every
   series.
   - domainator's exponents are lower, because its ~1 s start-up is a large part of the small
     runs.
   - Above 10M edges, domainator is also linear in E: in series A it goes from 4.5 s at 15M
     edges to 17 s at 60M and 83 s at 240M.
   - From the spanning tree, which always has n − 1 edges, the scan takes 0.01–0.29 s. Its
     time is flat in series C, and its exponent in A is below 1 because start-up dominates.
2. **Closeness cost follows the size of the connected components, not n or E.** Under each
   tick, `figures/scaling.png` shows the largest component at 1e-5.
   - **Series A stays one component**, so closeness grows as **n^3.3–3.4**: one BFS per node,
     over O(E) = O(n²) edges.
   - **Series B fragments as n grows.** At fixed degree the families separate: B_n40000 has 28
     components (largest 5.4k), B_n80000 has 60 (largest 4.8k) and B_n160000 has 89 (largest
     9.6k). On 20 threads, closeness barely changes as n grows from 10k to 40k (14 s, 12 s,
     11 s), then rises to 34 s at 80k and 157 s at 160k.
   - **Series C rises steeply only while the network goes from fragmented (k = 250, 500) to
     connected.** From k = 1,000 to 8,000 (8× the edges), closeness on 1 thread rises only 5.6×,
     from 69 s to 387 s. In very dense graphs the pull BFS finishes in 2–3 levels and stops
     scanning a node's neighbors early.
3. **The ratio grows with component size.**

   | closeness ÷ split events | A, 2.5k → 40k nodes | B, 5k → 160k nodes | C, k 250 → 8,000 |
   |---|---|---|---|
   | Rust ÷ Rust, 1 thread each (÷ domainatoredux `build_ssn`) | 26× → **354×** (at 20k) | 49× → 55× (15–97×) | 8× → 75× (peak 132×) |
   | all threads each (20 vs. 10) | 5× → **656×** | 17× → 24× (7–37×) | 2× → 37× (peak 49×) |
   | Rust on 20 threads ÷ domainator `matrix_report` | 0.5× → **124×** | 2.3× → 4.7× (1.4–5.9×) | 0.2× → 7× (peak 10×) |

   - The ratio grows with n in A, where the single component grows.
   - In B it follows the largest component, not n. It falls from 10k to 40k nodes as the
     network fragments, then rises again at 160k, where the largest component reaches 9.6k.
   - In C it levels off once the network is connected, which matches the expectation:
     closeness is about O(n·E) per threshold, split events O(E log E) in total.
4. **Closeness is never faster than domainatoredux.** In all 18 networks, with all threads
   each, closeness is 2–656× slower than domainatoredux `build_ssn`.
   - Against domainator's Python `matrix_report`, closeness on 20 threads is faster only on the
     smallest or most fragmented networks: A_n2500, C_k250 and C_k500, all under 2.5M edges.
   - At 40k nodes and 240M edges (A_n40000):
     - Rust closeness takes 2.9 h on 20 threads (201,000 CPU-s);
     - domainator `matrix_report` takes 83 s;
     - domainatoredux `matrix_report` takes 14.5 s and `build_ssn` 15.7 s (53 and 57 CPU-s).
       That is about 3,600× less CPU than the threaded closeness sweep.
5. **Split events need only the spanning tree; closeness needs the full matrix** (panel D,
   `results/scaling/file_sizes.tsv`). A single-linkage split event depends only on the
   maximum spanning forest. So `matrix_report` gives the same split events from an HDF that
   holds just the forest's n − 1 edges, written by `transform_matrix --mst` or, without ever
   storing the full matrix, by `seq_dist --mst`. Closeness on that tree would be meaningless.
   - The split events were identical, full matrix vs spanning tree, in all 25 networks (18
     synthetic, 7 real). The spanning trees were written by domainatoredux
     `transform_matrix --mst` (not timed).
   - A full HDF costs 12 bytes per edge (float64 score and int32 index, upper triangle only),
     plus about 64 bytes per node for labels. That predicts every full HDF here to within
     1.1%. So at a fixed density the file grows as n².
   - GH51 at 10k nodes is 403 MB as a full matrix and 0.74 MB as a spanning tree. At GH51's
     density at 1e-10 (66% of pairs), 30k nodes would need 3.6 GB and 100k nodes 40 GB. The
     spanning tree would need 2.3 MB and 7.6 MB.
   - Measured on A_n40000 (240M edges): 2.9 GB as a full matrix, 2.3 MB as a spanning tree.
     From the tree, domainatoredux `matrix_report` takes 0.06 s and 41 MB of memory, against
     14.5 s and 11 GB from the full matrix. domainator takes 3.6 s against 83 s.

### Where the split-event time goes

Time per stage on GH51, from `--profile_stages`, in seconds:

| stage | domainator | domainatoredux, 1 thread | domainatoredux, 10 threads |
|---|---|---|---|
| load matrix | 0.7 | 1.6 | 0.7 |
| sort edges (`build_edge_table`) | 3.2 | 2.7 | 0.9 |
| spanning tree + split events | 0.2 | 0.2 | 0.2 |
| render outputs | 0.2 | 0.02 | 0.02 |

In both tools the scan is dominated by one sort of the edges and by reading the matrix. Building the
spanning tree and the split events takes 0.2 s.

## Caveats

- **What the networkx timings exclude.**
  - The authors' pipeline parses GML, while these timings load an HDF.
  - The authors' script also makes a second pass over each subnetwork, which these timings leave
    out.

  Their full pipeline is therefore slower than the figures here, which is consistent with the
  12 h GH55 runtime they report.
- **networkx on GH19 and GH51.** The lowest thresholds of GH19 (2) and GH51 (5) have more than
  8M edges and were too large to run with networkx in memory. The networkx totals for those two
  networks therefore come from the higher thresholds only, extrapolated with the BFS-work
  model, and are the least certain values in the table.
- **Hardware.** The timings are from one machine running WSL2. Absolute times will differ
  elsewhere. Ratios between methods should carry over better, except that `closeness_rs` and
  domainatoredux both gain from more cores, and domainator (Python) does not.
- **`closeness_rs` scope.** It is built for `x86-64-v3` (AVX2); see `--build-arg TARGET_CPU`
  above. It implements the closeness definition used here: unweighted, `wf_improved=False`,
  undirected threshold sweep. The algorithm is not specific to these networks, but the code is
  a research prototype: production use would need portable builds and input validation.
- **Threshold grid.** As in the paper, thresholds are every whole power of ten from 1e-5 (1e-10
  for GH19 and GH51) to 1e-180: 176 thresholds per network (171 for GH19 and GH51).
  - **Closeness only sees the grid.** It must recompute the curve at every grid point, and any
    change between two grid points is invisible. In an earlier test, a 10× finer grid (steps of
    10^0.1, 1,751 or 1,701 thresholds) did 9.9× the BFS work. On 20 threads it took 4.4×
    (GH55), 4.6× (GH45) and 6.7× (GH51) the wall time of the standard grid, in single runs.
    That is less than 10× because loading and graph building are fixed costs, and the extra
    jobs keep 20 threads busier.
  - **Split events use no grid.** Each event sits at the exact score of the spanning-tree edge
    that causes it, so one O(E log E) scan finds every threshold at which the partition changes,
    at any resolution. The default `matrix_report` output lists the strongest 500 of them
    (`--max_merge_events 0` lists all).

## License

MIT; see [`LICENSE`](LICENSE). The input networks are derived from data published by
Hornung & Terrapon (2023).

## Reference

Hornung BVH, Terrapon N (2023). An objective criterion to evaluate sequence-similarity networks
helps in dividing the protein family sequence space. *PLOS Comput Biol* 19(8): e1010881.
https://doi.org/10.1371/journal.pcbi.1010881
