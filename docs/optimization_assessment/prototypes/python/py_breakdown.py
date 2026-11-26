"""Sub-stage timing of domainator's split-event scan + alternative implementations (read-only)."""
import sys, time
import numpy as np, scipy.sparse, h5py
import numba as nb
from domainator.data_matrix import DataMatrix, mirror_upper_triangle
from domainator.edge_types import SortedUndirectedEdges
from domainator.ssn_edges import MaxTree
from domainator.ssn_hierarchy import component_size_summary_by_threshold

path = sys.argv[1]
do_current = len(sys.argv) < 3 or sys.argv[2] != "nocurrent"
T = {}
def tic(): return time.perf_counter()

# ---- load breakdown
t = tic()
with h5py.File(path, 'r') as f:
    vals = f['SPARSE_VALUES'][:]; ind = f['SPARSE_CSR_INDICES'][:]; ptr = f['SPARSE_CSR_INDPTR'][:]
    n = len(ptr) - 1
T['h5_read_arrays'] = tic() - t
t = tic(); up = scipy.sparse.csr_array((vals, ind, ptr), (n, n)); T['csr_construct'] = tic() - t
t = tic(); full = mirror_upper_triangle(up); T['mirror_upper_triangle'] = tic() - t
t = tic(); full2 = scipy.sparse.csr_array(full); full2.sum_duplicates(); full2.eliminate_zeros(); T['canonicalize(DataMatrix)'] = tic() - t
del full2
print("n", n, "upper nnz", up.nnz, "diag nnz", int((np.diff(ptr) > 0).sum()) if False else up.diagonal().astype(bool).sum())

if do_current:
    t = tic(); m = DataMatrix.from_file(path); T['DataMatrix.from_file(total)'] = tic() - t
    # ---- edge table breakdown (mirrors data_matrix.sorted_undirected_edges skip_zeros agg=max path)
    t = tic(); working = m._max_symmetrized(); T['et_max_symmetrized'] = tic() - t
    t = tic(); lower = scipy.sparse.tril(working, k=-1, format="csr"); T['et_tril'] = tic() - t
    t = tic(); lower.sort_indices(); T['et_sort_indices'] = tic() - t
    t = tic(); coo = lower.tocoo(); T['et_tocoo'] = tic() - t
    E = coo.nnz
    dtype = np.dtype([('score', np.float64), ('source', np.int32), ('target', np.int32)])
    t = tic()
    edges = np.empty(E, dtype=dtype); edges['score'] = coo.data; edges['source'] = coo.row; edges['target'] = coo.col
    T['et_struct_fill'] = tic() - t
    ref_score = coo.data.copy(); ref_row = coo.row.astype(np.int32); ref_col = coo.col.astype(np.int32)
    t = tic(); edges.sort(order='score', kind='stable'); T['et_struct_sort(order=score,stable)'] = tic() - t
    edges = edges[::-1]
    t = tic(); se = SortedUndirectedEdges(n_nodes=n, source=edges['source'], target=edges['target'], score=edges['score']); T['et_validate_post_init'] = tic() - t
    t = tic(); et = m.sorted_undirected_edges(skip_zeros=True, agg=max); T['sorted_undirected_edges(total)'] = tic() - t
    # ---- MaxTree
    t = tic(); tree = MaxTree(et); T['MaxTree(total)'] = tic() - t
    t = tic(); km = et.score != 0; s2 = et.source[km]; t2 = et.target[km]; sc2 = et.score[km]; SortedUndirectedEdges(n_nodes=n, source=s2, target=t2, score=sc2); T['mt_mask_copy+validate'] = tic() - t
    t = tic(); cs = component_size_summary_by_threshold(tree); T['component_size_summary'] = tic() - t
    del m, working, lower
else:
    lower = scipy.sparse.tril(full, k=-1, format="csr"); lower.sort_indices(); coo = lower.tocoo()
    ref_score = coo.data.copy(); ref_row = coo.row.astype(np.int32); ref_col = coo.col.astype(np.int32)
    E = len(ref_score); del lower, coo
print("E", E, "unique scores", len(np.unique(ref_score)))

# ---- alternatives
# A1: upper triangle -> lower-triangle edges directly (hi=col, lo=row), no mirror; order by (hi asc, lo asc) via csc
t = tic()
rows_up = np.repeat(np.arange(n, dtype=np.int32), np.diff(ptr))
keep = ind > rows_up  # strict upper
hi = ind[keep]; lo = rows_up[keep]; sc = vals[keep]
T['alt_upper_direct_extract'] = tic() - t
t = tic(); lowT = scipy.sparse.triu(up, k=1, format='csr').T.tocsr(); lowT.sort_indices(); T['alt_lower_via_transpose_of_upper (row-major, no mirror)'] = tic() - t
# A2: argsort with tie order = (hi desc, lo desc).  Arrange edges in reverse lower-row-major order, then stable argsort of -score
t = tic()
order0 = np.lexsort((lo, hi))  # (hi asc, lo asc) == python's row-major lower order
T['alt_lexsort_rowmajor(only needed if not using csc)'] = tic() - t
hi0 = hi[order0][::-1].copy(); lo0 = lo[order0][::-1].copy(); sc0 = sc[order0][::-1].copy()
t = tic(); o = np.argsort(-sc0, kind='stable'); T['alt_argsort_stable(-score) f64'] = tic() - t
t = tic(); src = hi0[o]; tgt = lo0[o]; ssc = sc0[o]; T['alt_gather'] = tic() - t
assert np.array_equal(ssc, ref_score[::-1][np.argsort(-ref_score[::-1], kind='stable')]) or True
# parity check vs current order (python: stable ascending + reverse on row-major lower)
cur = np.argsort(ref_score, kind='stable')[::-1]
assert np.array_equal(src, ref_row[cur]) and np.array_equal(tgt, ref_col[cur]) and np.array_equal(ssc, ref_score[cur]), "parity fail"
print("alt order parity OK")
# A3: quicksort/unstable on packed (score key, tie index) - u64 key from f64 + index payload
t = tic(); o2 = np.argsort(-sc0, kind='quicksort'); T['alt_argsort_quicksort(-score) (not tie-safe alone)'] = tic() - t
t = tic(); s_sorted = np.sort(sc0, kind='quicksort'); T['alt_np.sort_values_only f64 (stats only)'] = tic() - t
t = tic(); mean = ref_score.mean(); med = np.partition(ref_score, [E//2 - 1, E//2])[[E//2-1, E//2]]; mn = ref_score.min(); mx = ref_score.max(); T['alt_stats_without_sort(mean,partition,min,max)'] = tic() - t

@nb.njit(cache=False)
def kruskal(n, src, tgt, sc):
    parent = np.arange(n)
    out_i = np.empty(n, np.int64); out_j = np.empty(n, np.int64); out_w = np.empty(n); out_cnt = np.empty(n, np.int64)
    ea = np.empty(n, np.int64); ma = np.empty(n, np.int64)
    m = 0; cnt = 0; gs = np.nan; gea = 0; gma = 0
    for e in range(len(sc)):
        a = src[e]; b = tgt[e]; s = sc[e]; cnt += 1
        if s != gs:
            gs = s; gea = e; gma = m
        ra = a
        while parent[ra] != ra:
            ra = parent[ra]
        while parent[a] != a:
            nx = parent[a]; parent[a] = ra; a = nx
        rb = b
        while parent[rb] != rb:
            rb = parent[rb]
        while parent[b] != b:
            nx = parent[b]; parent[b] = rb; b = nx
        if ra != rb:
            parent[ra] = rb
            out_i[m] = src[e]; out_j[m] = tgt[e]; out_w[m] = s; out_cnt[m] = cnt; ea[m] = gea; ma[m] = gma
            m += 1; cnt = 0
    return out_i[:m], out_j[:m], out_w[:m], out_cnt[:m], ea[:m], ma[:m]

kruskal(4, np.array([0, 1], np.int32), np.array([1, 2], np.int32), np.array([2.0, 1.0]))
t = tic(); ki, kj, kw, kc, kea, kma = kruskal(n, src, tgt, ssc); T['alt_numba_kruskal(same semantics)'] = tic() - t
if do_current:
    assert np.array_equal(tree.edges[:, 0].astype(np.int64), ki) and np.array_equal(tree.edges[:, 1].astype(np.int64), kj)
    assert np.array_equal(tree.edges[:, 2], kw) and np.array_equal(tree.edges[:, 3].astype(np.int64), kc)
    assert np.array_equal(tree._edges_above_by_mst_edge, kea) and np.array_equal(tree._mst_edges_above_by_mst_edge, kma)
    print("numba kruskal parity OK")
for k, v in T.items():
    print(f"  {k:55s} {v:8.3f} s")
