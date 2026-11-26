"""Parity-safe numpy edge ordering via (dense score rank, pair index) packed into one uint64."""
import sys, time
import numpy as np, h5py

def tic(): return time.perf_counter()
T = {}
if sys.argv[1] == "synthetic":
    rng = np.random.default_rng(0)
    n = 10086; E = 33_530_398
    # random distinct upper-triangle pairs approximated by random pairs (duplicates harmless for timing)
    lo = rng.integers(0, n - 1, E, dtype=np.int64); hi = lo + 1 + (rng.integers(0, 2**31, E) % (n - 1 - lo))
    pool = np.round(rng.gamma(2.0, 40.0, 152997), 3) + 1e-3
    sc = pool[rng.integers(0, len(pool), E)]
    lo = lo.astype(np.int32); hi = hi.astype(np.int32)
    ref = None
else:
    with h5py.File(sys.argv[1], 'r') as f:
        vals = f['SPARSE_VALUES'][:]; ind = f['SPARSE_CSR_INDICES'][:]; ptr = f['SPARSE_CSR_INDPTR'][:]
    n = len(ptr) - 1
    rows = np.repeat(np.arange(n, dtype=np.int32), np.diff(ptr))
    keep = (ind > rows) & (vals != 0)
    hi = ind[keep]; lo = rows[keep]; sc = vals[keep]
    # reference = current python order: row-major lower (hi asc, lo asc), stable ascending by score, reversed
    o = np.lexsort((lo, hi)); rh, rl, rs = hi[o], lo[o], sc[o]
    cur = np.argsort(rs, kind='stable')[::-1]
    ref = (rh[cur], rl[cur], rs[cur])
assert n < 65536
t = tic(); uniq = np.unique(sc); T['np.unique(score) (value sort)'] = tic() - t
t = tic(); rank = np.searchsorted(uniq, sc); T['searchsorted rank'] = tic() - t
t = tic()
pair = hi.astype(np.uint64) * np.uint64(n) + lo.astype(np.uint64)
key = ((np.uint64(len(uniq) - 1) - rank.astype(np.uint64)) << np.uint64(32)) | (np.uint64(0xFFFFFFFF) - pair)
T['build u64 key'] = tic() - t
t = tic(); key.sort(); T['np.sort uint64 (x86-simd-sort)'] = tic() - t
t = tic()
p = np.uint64(0xFFFFFFFF) - (key & np.uint64(0xFFFFFFFF))
s_hi = (p // np.uint64(n)).astype(np.int32); s_lo = (p % np.uint64(n)).astype(np.int32)
s_sc = uniq[(np.uint64(len(uniq) - 1) - (key >> np.uint64(32))).astype(np.int64)]
T['decode'] = tic() - t
if ref is not None:
    assert np.array_equal(s_hi, ref[0]) and np.array_equal(s_lo, ref[1]) and np.array_equal(s_sc, ref[2])
    print("parity with current python order: OK")
print("E", len(sc), "unique", len(uniq))
for k, v in T.items(): print(f"  {k:40s} {v:7.3f} s")
print(f"  {'TOTAL':40s} {sum(T.values()):7.3f} s")
