// Standalone microbenchmark replicating domainatoredux's split-event-scan edge pipeline
// (copied logic, read-only assessment) and parity-preserving alternatives.
use rayon::prelude::*;
use std::collections::HashMap;
use std::time::Instant;

fn rd<T: Copy>(path: &str) -> Vec<T> {
    let b = std::fs::read(path).unwrap();
    let n = b.len() / std::mem::size_of::<T>();
    let mut v: Vec<T> = Vec::with_capacity(n);
    unsafe {
        std::ptr::copy_nonoverlapping(b.as_ptr(), v.as_mut_ptr() as *mut u8, b.len());
        v.set_len(n);
    }
    v
}

// ---- verbatim-equivalent of hdf5_io::mirror_upper_triangle
fn mirror(n: usize, values: &[f64], indices: &[i32], indptr: &[i32]) -> (Vec<f64>, Vec<i32>, Vec<i32>) {
    let mut rows: Vec<Vec<(i32, f64)>> = vec![Vec::new(); n];
    for r in 0..n {
        for k in indptr[r] as usize..indptr[r + 1] as usize {
            let c = indices[k] as usize;
            rows[r].push((indices[k], values[k]));
            if c > r {
                rows[c].push((r as i32, values[k]));
            }
        }
    }
    let mut ov = Vec::new();
    let mut oi = Vec::new();
    let mut op = vec![0i32; n + 1];
    for (r, row) in rows.iter_mut().enumerate() {
        row.sort_by_key(|&(c, _)| c);
        let mut k = 0;
        while k < row.len() {
            let (c, mut v) = row[k];
            k += 1;
            while k < row.len() && row[k].0 == c {
                v += row[k].1;
                k += 1;
            }
            if v != 0.0 {
                ov.push(v);
                oi.push(c);
            }
        }
        op[r + 1] = ov.len() as i32;
    }
    (ov, oi, op)
}

// ---- verbatim-equivalent of ssn::symmetric_edges_desc, sparse branch, split into timed parts
fn current_sparse(n: usize, v: &[f64], ind: &[i32], ptr: &[i32], t: &mut Vec<(String, f64)>) -> Vec<(f64, usize, usize)> {
    let s = Instant::now();
    let mut sym: HashMap<(usize, usize), (f64, u8)> = HashMap::new();
    for r in 0..n {
        for k in ptr[r] as usize..ptr[r + 1] as usize {
            let c = ind[k] as usize;
            if r != c {
                let key = if r > c { (r, c) } else { (c, r) };
                let e = sym.entry(key).or_insert((f64::NEG_INFINITY, 0));
                if v[k] > e.0 {
                    e.0 = v[k];
                }
                e.1 += 1;
            }
        }
    }
    t.push(("cur: HashMap symmetric-max build (SipHash)".into(), s.elapsed().as_secs_f64()));
    let s = Instant::now();
    let mut edges: Vec<(f64, usize, usize)> = Vec::new();
    for ((hi, lo), (best, seen)) in sym {
        let score = if seen < 2 && 0.0 > best { 0.0 } else { best };
        if score != 0.0 {
            edges.push((score, hi, lo));
        }
    }
    t.push(("cur: drain HashMap -> Vec<(f64,usize,usize)> (+drop map)".into(), s.elapsed().as_secs_f64()));
    let s = Instant::now();
    edges.sort_by(|a, b| b.0.total_cmp(&a.0).then(b.1.cmp(&a.1)).then(b.2.cmp(&a.2)));
    t.push(("cur: stable sort_by comparator (random-order input)".into(), s.elapsed().as_secs_f64()));
    edges
}

fn current_dense(n: usize, v: &[f64], ind: &[i32], ptr: &[i32], t: &mut Vec<(String, f64)>) -> Vec<(f64, usize, usize)> {
    let s = Instant::now();
    let mut d = vec![0.0f64; n * n];
    for r in 0..n {
        for k in ptr[r] as usize..ptr[r + 1] as usize {
            d[r * n + ind[k] as usize] = v[k];
        }
    }
    t.push(("ssn: densify n*n".into(), s.elapsed().as_secs_f64()));
    let s = Instant::now();
    let mut edges = Vec::new();
    for hi in 1..n {
        for lo in 0..hi {
            let a = d[hi * n + lo];
            let b = d[lo * n + hi];
            let score = if a > b { a } else { b };
            if score != 0.0 {
                edges.push((score, hi, lo));
            }
        }
    }
    t.push(("ssn: dense scan n^2/2 -> Vec".into(), s.elapsed().as_secs_f64()));
    let s = Instant::now();
    edges.sort_by(|a, b| b.0.total_cmp(&a.0).then(b.1.cmp(&a.1)).then(b.2.cmp(&a.2)));
    t.push(("ssn: stable sort_by comparator (row-major input)".into(), s.elapsed().as_secs_f64()));
    edges
}

struct Uf { p: Vec<usize> }
impl Uf {
    fn find(&mut self, mut x: usize) -> usize {
        let mut r = x;
        while self.p[r] != r { r = self.p[r]; }
        while self.p[x] != x { let nx = self.p[x]; self.p[x] = r; x = nx; }
        r
    }
    fn union(&mut self, a: usize, b: usize) -> bool {
        let (ra, rb) = (self.find(a), self.find(b));
        if ra != rb { self.p[ra] = rb; true } else { false }
    }
}

// Kruskal with the same tie-group prefix bookkeeping as MaxTree::from_matrix
fn kruskal<I: Iterator<Item = (f64, usize, usize)>>(n: usize, it: I) -> (Vec<(usize, usize, f64, u64, u64)>, usize) {
    let mut uf = Uf { p: (0..n).collect() };
    let mut out = Vec::new();
    let mut gs = f64::NAN; let mut gea = 0u64; let mut gma = 0u64;
    let mut cnt = 0usize;
    for (i, (s, hi, lo)) in it.enumerate() {
        if s != gs { gs = s; gea = i as u64; gma = out.len() as u64; }
        if uf.union(hi, lo) { out.push((hi, lo, s, gea, gma)); }
        cnt += 1;
    }
    (out, cnt)
}

#[inline]
fn desc_key(s: f64) -> u64 {
    // ascending order of returned key == descending total_cmp order of s
    let b = s.to_bits() as i64;
    let asc = (b ^ ((((b >> 63) as u64) >> 1) as i64)) as u64 ^ (1u64 << 63); // total_cmp-ordered, as unsigned
    !asc
}

fn main() {
    let name = std::env::args().nth(1).unwrap();
    let dir = std::env::args().nth(2).unwrap();
    let skip_current = std::env::args().nth(3).map(|s| s == "skipcur").unwrap_or(false);
    let v: Vec<f64> = rd(&format!("{dir}/{name}.val"));
    let ind: Vec<i32> = rd(&format!("{dir}/{name}.ind"));
    let ptr: Vec<i32> = rd(&format!("{dir}/{name}.ptr"));
    let n = ptr.len() - 1;
    let mut t: Vec<(String, f64)> = Vec::new();

    // ---------- current matrix_report path
    let s = Instant::now();
    let (mv, mi, mp) = mirror(n, &v, &ind, &ptr);
    t.push(("load: mirror_upper_triangle (Vec<Vec>)".into(), s.elapsed().as_secs_f64()));
    let reference: Vec<(f64, usize, usize)>;
    if !skip_current {
        let s0 = Instant::now();
        reference = current_sparse(n, &mv, &mi, &mp, &mut t);
        t.push(("cur: symmetric_edges_desc TOTAL (x2 in matrix_report)".into(), s0.elapsed().as_secs_f64()));
        let s = Instant::now();
        let (mst, _) = kruskal(n, reference.iter().copied());
        t.push(("cur: Kruskal scan over sorted edges".into(), s.elapsed().as_secs_f64()));
        let last = mst.last().unwrap();
        println!("E={} mst={} last-MST-edge tie-group starts at edge {} ({:.1}% of E)", reference.len(), mst.len(), last.3, 100.0 * last.3 as f64 / reference.len() as f64);
    } else {
        let s0 = Instant::now();
        reference = current_dense(n, &v, &ind, &ptr, &mut t);
        t.push(("ssn: dense path TOTAL".into(), s0.elapsed().as_secs_f64()));
    }
    drop((mv, mi, mp));
    if !skip_current {
        let s0 = Instant::now();
        let dense = current_dense(n, &v, &ind, &ptr, &mut t);
        t.push(("ssn: dense path TOTAL".into(), s0.elapsed().as_secs_f64()));
        assert!(dense == reference, "dense != sparse order");
    }
    let (ref_mst, _) = kruskal(n, reference.iter().copied());

    // ---------- alt A: extract straight from the stored upper triangle (no mirror, no hash)
    let s = Instant::now();
    let mut a: Vec<(f64, u32, u32)> = Vec::with_capacity(v.len());
    for r in 0..n {
        for k in ptr[r] as usize..ptr[r + 1] as usize {
            let c = ind[k] as usize;
            if c > r && v[k] != 0.0 { a.push((v[k], c as u32, r as u32)); }
        }
    }
    t.push(("altA: extract (score,hi,lo) from upper CSR".into(), s.elapsed().as_secs_f64()));
    let mut a2 = a.clone();
    let s = Instant::now();
    a.sort_unstable_by(|x, y| y.0.total_cmp(&x.0).then(y.1.cmp(&x.1)).then(y.2.cmp(&x.2)));
    t.push(("altA: sort_unstable_by comparator (16B elems)".into(), s.elapsed().as_secs_f64()));
    assert!(a.iter().zip(&reference).all(|(x, y)| x.0.to_bits() == y.0.to_bits() && x.1 as usize == y.1 && x.2 as usize == y.2));
    let s = Instant::now();
    a2.par_sort_unstable_by(|x, y| y.0.total_cmp(&x.0).then(y.1.cmp(&x.1)).then(y.2.cmp(&x.2)));
    t.push((format!("altA: par_sort_unstable_by ({} threads)", rayon::current_num_threads()), s.elapsed().as_secs_f64()));
    assert!(a2 == a);
    drop(a2);

    // ---------- alt B: packed u128 keys (score desc, hi desc, lo desc) -> primitive sort
    let s = Instant::now();
    let mut k: Vec<u128> = Vec::with_capacity(v.len());
    for r in 0..n {
        for kk in ptr[r] as usize..ptr[r + 1] as usize {
            let c = ind[kk] as usize;
            if c > r && v[kk] != 0.0 {
                k.push(((desc_key(v[kk]) as u128) << 64) | (((!(c as u32)) as u128) << 32) | ((!(r as u32)) as u128));
            }
        }
    }
    t.push(("altB: extract packed u128 keys".into(), s.elapsed().as_secs_f64()));
    let mut k2 = k.clone();
    let s = Instant::now();
    k.sort_unstable();
    t.push(("altB: sort_unstable u128".into(), s.elapsed().as_secs_f64()));
    let s = Instant::now();
    k2.par_sort_unstable();
    t.push(("altB: par_sort_unstable u128".into(), s.elapsed().as_secs_f64()));
    drop(k2);
    let fromkey = |x: u128| -> (usize, usize) { ((!((x >> 32) as u32)) as usize, (!(x as u32)) as usize) };
    assert!(k.iter().zip(&a).all(|(&x, y)| fromkey(x) == (y.1 as usize, y.2 as usize)));
    drop(k);

    // ---------- alt C: transpose to tie order (hi desc, lo desc) by counting sort, then stable LSD radix on 64-bit desc key
    let s = Instant::now();
    let mut colcnt = vec![0usize; n + 1];
    for r in 0..n { for kk in ptr[r] as usize..ptr[r + 1] as usize { let c = ind[kk] as usize; if c > r && v[kk] != 0.0 { colcnt[c] += 1; } } }
    // bucket for hi descending: offsets so larger hi comes first
    let mut off = vec![0usize; n + 1];
    let mut acc = 0; for hi in (0..n).rev() { off[hi] = acc; acc += colcnt[hi]; }
    let e = acc;
    let mut keys = vec![0u64; e];
    let mut pay = vec![0u32; e];
    for r in (0..n).rev() { // lo descending within each hi bucket
        for kk in ptr[r] as usize..ptr[r + 1] as usize {
            let c = ind[kk] as usize;
            if c > r && v[kk] != 0.0 { let p = off[c]; off[c] += 1; keys[p] = desc_key(v[kk]); pay[p] = (c * n + r) as u32; }
        }
    }
    t.push(("altC: counting-sort transpose to (hi desc, lo desc)".into(), s.elapsed().as_secs_f64()));
    let s = Instant::now();
    let mut kb = vec![0u64; e]; let mut pb = vec![0u32; e];
    let mut passes = 0;
    for shift in (0..64).step_by(11) {
        let mut h = vec![0usize; 2048];
        for &x in &keys { h[((x >> shift) & 2047) as usize] += 1; }
        if h.iter().any(|&c| c == e) { continue; }
        passes += 1;
        let mut sum = 0; for c in h.iter_mut() { let t0 = *c; *c = sum; sum += t0; }
        for i in 0..e { let d = ((keys[i] >> shift) & 2047) as usize; let p = h[d]; h[d] += 1; kb[p] = keys[i]; pb[p] = pay[i]; }
        std::mem::swap(&mut keys, &mut kb); std::mem::swap(&mut pay, &mut pb);
    }
    t.push((format!("altC: stable LSD radix 11-bit ({passes} passes)"), s.elapsed().as_secs_f64()));
    assert!(pay.iter().zip(&a).all(|(&p, y)| (p as usize / n, p as usize % n) == (y.1 as usize, y.2 as usize)));
    drop((kb, pb, keys, pay));

    // ---------- Kruskal and stats on the sorted alt A output
    let s = Instant::now();
    let (mst, _) = kruskal(n, a.iter().map(|x| (x.0, x.1 as usize, x.2 as usize)));
    t.push(("Kruskal scan (path compression, no rank)".into(), s.elapsed().as_secs_f64()));
    assert!(mst.len() == ref_mst.len() && mst.iter().zip(&ref_mst).all(|(x, y)| x == y), "MST parity");
    let s = Instant::now();
    let sum: f64 = a.iter().map(|x| x.0).sum();
    t.push(("stats: sequential sum over sorted scores".into(), s.elapsed().as_secs_f64()));
    let mut sc: Vec<f64> = v.iter().copied().filter(|&x| x != 0.0).collect();
    let s = Instant::now();
    let m = sc.len() / 2;
    let (_, med, _) = sc.select_nth_unstable_by(m, |x, y| y.total_cmp(x));
    let med = *med;
    t.push(("stats: median via select_nth_unstable (no sort)".into(), s.elapsed().as_secs_f64()));
    let _ = (sum, med);
    println!("E={} parity: altA/altB/altC/dense order == current; MST identical", a.len());
    for (k, x) in &t { println!("  {:62} {:8.3} s", k, x); }
}
