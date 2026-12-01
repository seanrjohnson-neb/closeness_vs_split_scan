#!/usr/bin/env python3
"""Compare the complete (uncapped) split-event lists of domainator and domainatoredux.

By default `matrix_report --json_out` lists only a selection of split events: the strongest
`--max_merge_events` (500), plus back-filled events so no 5% band of the threshold axis is
empty. This script reruns `matrix_report` with `--max_merge_events 0` (no cap) on every
network, the 7 real ones and every synthetic network found under <work>/synth, and checks
that the complete lists and the totals are identical.

Writes <out>/results/split_event_parity.tsv.
"""

from __future__ import annotations

import argparse
import json
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import RESULTS, WORK, load_config  # noqa: E402


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--work", type=Path, default=WORK)
    ap.add_argument("--domainatoredux", default="domainatoredux")
    a = ap.parse_args()
    hdfs = [a.work / f"{fam}.hdf" for fam in load_config()["networks"]]
    # not the spanning trees bench_scaling writes beside each network (<name>.mst.hdf)
    hdfs += sorted(h for h in (a.work / "synth").glob("*.hdf")
                   if not h.name.endswith((".mst.hdf", ".tmp.hdf")))
    out = a.work / "parity_uncapped"
    out.mkdir(parents=True, exist_ok=True)
    rows = []
    for hdf in hdfs:
        if not hdf.exists():
            print(f"skipping {hdf}: not found", flush=True)
            continue
        stem = out / hdf.stem
        cmds = {
            "py": ["domainator", "matrix_report", "-i", str(hdf), "--max_merge_events", "0",
                   "--html_out", f"{stem}.py.html", "--json_out", f"{stem}.py.json"],
            "rs": [a.domainatoredux, "matrix_report", "-i", str(hdf), "--max_merge_events", "0",
                   "--html_out", f"{stem}.rs.html", "--json_out", f"{stem}.rs.json"],
        }
        res = {}
        for k, cmd in cmds.items():
            subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL)
            res[k] = json.loads(Path(f"{stem}.{k}.json").read_text())
        py, rs = res["py"], res["rs"]
        row = dict(network=hdf.stem,
                   split_event_total=py["split_event_total"],
                   listed_py=len(py["split_events"]), listed_rs=len(rs["split_events"]),
                   totals_equal=py["split_event_total"] == rs["split_event_total"],
                   lists_identical=py["split_events"] == rs["split_events"])
        rows.append(row)
        print("\t".join(f"{k}={v}" for k, v in row.items()), flush=True)
    dest = RESULTS / "split_event_parity.tsv"
    dest.parent.mkdir(parents=True, exist_ok=True)
    keys = list(rows[0])
    dest.write_text("\t".join(keys) + "\n" + "".join("\t".join(str(r[k]) for k in keys) + "\n" for r in rows))
    print(f"wrote {dest}")
    return 0 if all(r["lists_identical"] and r["totals_equal"] for r in rows) else 1


if __name__ == "__main__":
    sys.exit(main())
