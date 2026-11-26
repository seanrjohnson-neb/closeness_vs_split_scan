#!/usr/bin/env python3
"""Dump a domainator HDF matrix's CSR arrays as raw binary files for the Rust microbenchmark.

    python dump_csr.py ~/hornung_bench_work/GH51.hdf /path/to/dumpdir
    # writes GH51.val (f64), GH51.ind (i32), GH51.ptr (i32)

The arrays are written exactly as stored, i.e. still upper-triangle for
SPARSE_CSR_UPPER_TRIANGLE files. The benchmark mirrors them itself, just as
domainatoredux's loader does.
"""

import sys
from pathlib import Path

import h5py
import numpy as np

src, out = Path(sys.argv[1]), Path(sys.argv[2])
out.mkdir(parents=True, exist_ok=True)
with h5py.File(src, "r") as f:
    np.ascontiguousarray(f["SPARSE_VALUES"][:], dtype="<f8").tofile(out / f"{src.stem}.val")
    np.ascontiguousarray(f["SPARSE_CSR_INDICES"][:], dtype="<i4").tofile(out / f"{src.stem}.ind")
    np.ascontiguousarray(f["SPARSE_CSR_INDPTR"][:], dtype="<i4").tofile(out / f"{src.stem}.ptr")
print(f"wrote {out}/{src.stem}.{{val,ind,ptr}}")
