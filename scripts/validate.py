#!/usr/bin/env python3
"""Check that the Rust closeness sweep agrees with scipy and networkx.

At every threshold where a baseline computed the average closeness from all
sources, compare it with results/closeness/<FAM>.tsv, along with the edge and
component counts. Writes results/validation.tsv; exits 1 if any difference
exceeds --tol.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import numpy as np
import pandas as pd

from common import load_config, RESULTS


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--tol", type=float, default=1e-12)
    args = ap.parse_args(argv)
    rows = []
    for fam in load_config()["networks"]:
        rs = pd.read_csv(RESULTS / f"closeness/{fam}.tsv", sep="\t")
        for method in ("scipy", "networkx"):
            f = RESULTS / f"closeness_{method}/{fam}.tsv"
            if not f.exists():
                continue
            b = pd.read_csv(f, sep="\t")
            j = b.merge(rs, on="threshold", suffixes=("", "_rs"))
            have = j.average_closeness.notna() if "average_closeness" in j else np.zeros(len(j), bool)
            jc = j[have]
            rows.append(dict(
                network=fam, method=method,
                thresholds_with_counts=len(j),
                thresholds_with_closeness=len(jc),
                max_abs_diff=float((jc.average_closeness - jc.average_closeness_rs).abs().max())
                if len(jc) else float("nan"),
                edges_match=bool((j.number_edges == j.number_edges_rs).all()),
                components_match=bool((j.number_subnetworks.dropna()
                                       == j.loc[j.number_subnetworks.notna(), "number_subnetworks_rs"]).all())
                if "number_subnetworks" in j else None,
            ))
    df = pd.DataFrame(rows)
    df.to_csv(RESULTS / "validation.tsv", sep="\t", index=False)
    print(df.to_string(index=False))
    bad = df[(df.max_abs_diff > args.tol) | ~df.edges_match | (df.components_match == False)]  # noqa: E712
    if len(bad):
        print(f"FAILED: {len(bad)} comparisons out of tolerance", file=sys.stderr)
        return 1
    print(f"all comparisons within {args.tol:g}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
