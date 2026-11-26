#!/usr/bin/env python3
"""What does the closeness curve say that domainator's split-event plot does not?

Inputs per network: the exact Rust closeness sweep (results/closeness/<FAM>.tsv,
networkx semantics, validated against networkx and scipy) and domainator's split
events, recomputed here from the HDF with domainator's own MaxTree +
component_size_summary_by_threshold (what matrix_report / build_ssn plot).

A grid step is the interval (t_i, t_i+1]. Under the score > t rule the component
partition changes over that step iff a maximum-spanning-tree edge has its score in
it, so the split events falling in the step are exactly the MST merges with
t_i < score <= t_i+1. A step is a *split step* if it holds at least one merge whose
smaller side (min_child, the default merge impact) is >= k nodes; k = 1 counts
every split, k = --min-split (default 10, the paper's subfamily size) only the ones
the split plot shows as visible bars.

Closeness is decomposed into three tiers of increasing cost:

  partition  n_nonsingleton / n: closeness if every component were a clique.
             Determined by the MST, i.e. by what the split plot shows.
  degree     (n_c - 1) / (2 (n_c - 1) - deg) per node: exact if every component
             has diameter <= 2, an upper bound otherwise. O(E) per threshold.
  path       the gap between true closeness and the degree bound: the part that
             needs all-pairs BFS.

Q1  attribution: share of the closeness curve's total variation on split vs
    non-split steps, and by sign.
Q2  optima: does each prominent closeness peak, and each optimum the paper
    reports, sit on a split step, and how large is that split among all splits
    (its rank in the split plot)? Conversely, do the largest splits make peaks?
Q3  how well the degree tier tracks the closeness curve (R^2, step correlation),
    and how big the path tier gets.
Q4  "silent" intervals: the largest closeness declines over runs of steps with no
    split of >= k nodes, which the split plot shows as empty.
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import numpy as np
import pandas as pd
from scipy.signal import find_peaks

from common import RESULTS, WORK, load_config, load_edges, split_events


def mst_merges(hdf: Path):
    """One row per MST merge: score, min_child and product merge impact."""
    from domainator.ssn_edges import MaxTree
    from domainator.ssn_hierarchy import (COMPONENT_MERGE_IMPACT_COL,
                                          COMPONENT_THRESHOLD_COL,
                                          component_size_summary_by_threshold)
    timing = {}
    edges, timing["load_and_edge_table_s"] = load_edges(hdf)
    t0 = time.perf_counter()
    tree = MaxTree(edges)
    timing["max_tree_s"] = time.perf_counter() - t0
    t0 = time.perf_counter()
    s_min = component_size_summary_by_threshold(tree, merge_impact_metric="min_child")
    timing["component_summary_s"] = time.perf_counter() - t0
    s_prod = component_size_summary_by_threshold(tree, merge_impact_metric="product")
    df = pd.DataFrame({
        "score": s_min[1:, COMPONENT_THRESHOLD_COL],
        "min_child": s_min[1:, COMPONENT_MERGE_IMPACT_COL],
        "product": s_prod[1:, COMPONENT_MERGE_IMPACT_COL],
    })
    return df[df.min_child > 0].reset_index(drop=True), tree, timing


def steps_table(sw: pd.DataFrame, merges: pd.DataFrame, k: int) -> pd.DataFrame:
    t = sw.threshold.to_numpy()
    c = sw.average_closeness.to_numpy()
    d = sw.closeness_degree_bound.to_numpy()
    p = sw.closeness_partition_only.to_numpy()
    # merge -> step index i such that t[i] < score <= t[i+1]; merges at or below t[0]
    # or above t[-1] fall outside the swept range
    idx = np.searchsorted(t, merges.score.to_numpy(), side="left") - 1
    inside = (idx >= 0) & (idx < len(t) - 1)
    m = merges[inside].assign(step=idx[inside])
    g = m.groupby("step")
    rows = pd.DataFrame({
        "t_from": t[:-1], "t_to": t[1:],
        "dC": np.diff(c), "dD": np.diff(d), "dP": np.diff(p),
        "C_to": c[1:], "D_to": d[1:],
        "components_from": sw.number_subnetworks.to_numpy()[:-1],
        "components_to": sw.number_subnetworks.to_numpy()[1:],
    })
    rows["n_merges"] = g.size().reindex(rows.index, fill_value=0).to_numpy()
    rows["largest_merge"] = g.min_child.max().reindex(rows.index, fill_value=0).to_numpy()
    rows["sum_merge"] = g.min_child.sum().reindex(rows.index, fill_value=0).to_numpy()
    rows["split_any"] = rows.n_merges > 0
    rows[f"split_ge{k}"] = rows.largest_merge >= k
    # sanity: the partition changes exactly when an MST edge falls in the step
    assert ((rows.components_to != rows.components_from) == rows.split_any).all()
    return rows


def attribution(st: pd.DataFrame, col: str) -> dict:
    a = st.dC.abs()
    tv = a.sum()
    s = st[col]
    return {
        "total_variation": tv,
        "share_on_split_steps": a[s].sum() / tv,
        "share_on_nonsplit_steps": a[~s].sum() / tv,
        "rise_share_on_split_steps": st.dC[s & (st.dC > 0)].sum() / max(st.dC[st.dC > 0].sum(), 1e-300),
        "fall_share_on_nonsplit_steps": -st.dC[~s & (st.dC < 0)].sum() / max(-st.dC[st.dC < 0].sum(), 1e-300),
    }


def merge_rank(value: float, all_impacts: np.ndarray) -> int:
    return int((all_impacts > value).sum()) + 1


def silent_runs(st: pd.DataFrame, col: str, top: int):
    """Runs of consecutive non-split steps, most negative cumulative dC first."""
    runs, start = [], None
    flags = st[col].to_numpy()
    for i, f in enumerate(list(flags) + [True]):
        if not f and start is None:
            start = i
        elif f and start is not None:
            seg = st.iloc[start:i]
            runs.append(dict(t_from=float(seg.t_from.iloc[0]), t_to=float(seg.t_to.iloc[-1]),
                             steps=len(seg), dC=float(seg.dC.sum()), dD=float(seg.dD.sum()),
                             C_from=float(seg.C_to.iloc[0] - seg.dC.iloc[0]),
                             C_to=float(seg.C_to.iloc[-1]),
                             merges_below_k=int(seg.n_merges.sum()),
                             largest_merge_below_k=float(seg.largest_merge.max())))
            start = None
    return sorted(runs, key=lambda r: r["dC"])[:top]


def analyse(fam: str, net: dict, work: Path, args) -> dict:
    sw = pd.read_csv(RESULTS / f"closeness/{fam}.tsv", sep="\t")
    merges, tree, timing = mst_merges(work / f"{fam}.hdf")
    k = args.min_split
    st = steps_table(sw, merges, k)
    out = {"network": fam, "nodes": int(sw.number_nodes.iloc[0]),
           "edges": int(sw.number_edges.iloc[0]), "grid_steps": len(st),
           "mst_merges": len(merges), "domainator_py_inprocess": timing}

    # split events as matrix_report groups them (the helper the earlier report used)
    ev = split_events(tree, "min_child")
    (RESULTS / "splits").mkdir(parents=True, exist_ok=True)
    ev_out = ev.copy()
    ev_out["merge_size_counts"] = ev_out.merge_size_counts.map(
        lambda c: json.dumps({str(a): b for a, b in c.items()}, separators=(",", ":")))
    ev_out.to_csv(RESULTS / f"splits/{fam}.split_events.tsv", sep="\t", index=False)
    merges.to_csv(RESULTS / f"splits/{fam}.mst_merges.tsv", sep="\t", index=False)
    (RESULTS / "steps").mkdir(parents=True, exist_ok=True)
    st.to_csv(RESULTS / f"steps/{fam}.tsv", sep="\t", index=False)

    # Q1
    out["split_steps_any"] = int(st.split_any.sum())
    out[f"split_steps_ge{k}"] = int(st[f"split_ge{k}"].sum())
    for col, tag in (("split_any", "any"), (f"split_ge{k}", f"ge{k}")):
        for key, v in attribution(st, col).items():
            out[f"q1_{tag}_{key}"] = float(v)

    # Q2: prominent closeness peaks and the paper's optima vs split events
    c = sw.average_closeness.to_numpy()
    t = sw.threshold.to_numpy()
    impacts = merges.min_child.to_numpy()
    peaks, props = find_peaks(c, prominence=args.prominence)
    peak_rows = []
    for p, prom in zip(peaks, props["prominences"]):
        s = st.iloc[p - 1]          # step ending at the peak
        peak_rows.append(dict(network=fam, kind="closeness_peak", threshold=float(t[p]),
                              closeness=float(c[p]), prominence=float(prom),
                              split_at_step=bool(s.split_any), largest_merge=float(s.largest_merge),
                              merge_rank=merge_rank(s.largest_merge, impacts) if s.split_any else None))
    for opt in net.get("paper_optima", []):
        hit = np.flatnonzero(np.isclose(t, opt))
        if not len(hit) or hit[0] == 0:
            continue
        p = hit[0]
        # the paper's grid and ours can disagree by one step on which side of an exact
        # 1e-x e-value an edge falls, so accept the split in the step before or after
        window = st.iloc[max(p - 2, 0):min(p + 1, len(st))]
        best = window.loc[window.largest_merge.idxmax()]
        local_max = bool(c[p] >= c[max(p - 1, 0)] and c[p] >= c[min(p + 1, len(c) - 1)])
        peak_rows.append(dict(network=fam, kind="paper_optimum", threshold=float(opt),
                              closeness=float(c[p]), prominence=None,
                              split_at_step=bool(best.split_any), largest_merge=float(best.largest_merge),
                              merge_rank=merge_rank(best.largest_merge, impacts) if best.split_any else None,
                              closeness_local_max=local_max))
    pk = pd.DataFrame(peak_rows)
    cp = pk[pk.kind == "closeness_peak"] if len(pk) else pk
    out["q2_prominent_peaks"] = len(cp)
    out["q2_peaks_on_split_steps"] = int(cp.split_at_step.sum()) if len(cp) else 0
    out["q2_peak_merge_rank_median"] = float(cp.merge_rank.dropna().median()) if len(cp) else None
    out["q2_peak_merge_rank_max"] = float(cp.merge_rank.dropna().max()) if len(cp) else None
    po = pk[pk.kind == "paper_optimum"] if len(pk) else pk
    out["q2_paper_optima"] = len(po)
    out["q2_paper_optima_on_split"] = int(po.split_at_step.sum()) if len(po) else 0
    out["q2_paper_optima_merge_ranks"] = ",".join(str(int(r)) for r in po.merge_rank.dropna()) if len(po) else ""
    # converse: the N largest split steps -- does each make a prominent peak?
    big = st[st.split_any].nlargest(max(len(cp), 1) * 2, "largest_merge")
    peak_set = set(int(p) for p in peaks)
    out["q2_top_splits_checked"] = len(big)
    out["q2_top_splits_making_peaks"] = int(sum((i + 1) in peak_set for i in big.index))

    # Q3: tiers
    d = sw.closeness_degree_bound.to_numpy()
    resid = d - c
    var = ((c - c.mean()) ** 2).sum()
    out["q3_r2_degree_bound"] = float(1 - (resid ** 2).sum() / var) if var > 0 else None
    out["q3_corr_step_dC_dD"] = float(np.corrcoef(st.dC, st.dD)[0, 1])
    out["q3_path_tier_mean"] = float(resid.mean())
    out["q3_path_tier_max"] = float(resid.max())
    out["q3_path_tier_max_at"] = float(t[resid.argmax()])
    dpeaks, _ = find_peaks(d, prominence=args.prominence)
    out["q3_degree_bound_peaks"] = len(dpeaks)
    out["q3_closeness_peaks_matched_by_degree_bound"] = int(
        sum(np.any(np.abs(dpeaks - p) <= 1) for p in peaks))
    p_only = sw.closeness_partition_only.to_numpy()
    out["q3_partition_tier_r2"] = float(1 - ((p_only - c) ** 2).sum() / var) if var > 0 else None

    # Q4: silent declines
    silent = silent_runs(st, f"split_ge{k}", args.top_silent)
    out["q4_largest_silent_decline"] = silent[0]["dC"] if silent else 0.0
    out["q4_largest_silent_interval"] = f"{silent[0]['t_from']:g}-{silent[0]['t_to']:g}" if silent else ""
    for r in silent:
        r["network"] = fam
    return out, pk, silent


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--work", type=Path, default=WORK)
    ap.add_argument("--networks", nargs="*")
    ap.add_argument("--min-split", type=int, default=10)
    ap.add_argument("--prominence", type=float, default=0.02)
    ap.add_argument("--top-silent", type=int, default=3)
    args = ap.parse_args(argv)
    cfg = load_config()
    nets = args.networks or list(cfg["networks"])
    summary, peaks, silent = [], [], []
    for fam in nets:
        print(f"analysing {fam}", flush=True)
        s, pk, si = analyse(fam, cfg["networks"][fam], args.work, args)
        (RESULTS / "information").mkdir(parents=True, exist_ok=True)
        (RESULTS / f"information/{fam}.json").write_text(
            json.dumps({"summary": s, "peaks": pk.to_dict("records"), "silent": si},
                       indent=2, default=str) + "\n")
        s = {k: v for k, v in s.items() if k != "domainator_py_inprocess"}
        summary.append(s)
        peaks.append(pk)
        silent.extend(si)
    pd.DataFrame(summary).to_csv(RESULTS / "information_summary.tsv", sep="\t", index=False)
    pd.concat(peaks).to_csv(RESULTS / "peaks.tsv", sep="\t", index=False)
    pd.DataFrame(silent).to_csv(RESULTS / "silent_intervals.tsv", sep="\t", index=False)
    print(pd.DataFrame(summary).T.to_string())
    return 0


if __name__ == "__main__":
    sys.exit(main())
