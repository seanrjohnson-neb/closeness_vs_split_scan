//! Bit-parallel multi-source BFS (MS-BFS; Then et al., VLDB 2014) for the per-source
//! sum of shortest-path distances inside one connected component.
//!
//! Each node carries `W` 64-bit words per bitset, so one batch runs `64 * W` BFSs at
//! once. Bitsets are plain `[u64; W]` arrays: with AVX2 enabled (`-C target-cpu=x86-64-v3`,
//! as in the container build, or `native`) LLVM lowers the OR/AND-NOT loops to AVX2
//! (W = 4 is one ymm register).
//!
//! Each level picks a direction (Beamer-style):
//! * push: every frontier node ORs its frontier bits into its neighbours' `next`;
//! * pull: every node not yet reached by all sources ORs its neighbours' frontier
//!   bits, stopping as soon as every still-missing source has been found.
//!
//! SSNs are dense (GH55: mean degree ~570), so after the first level pull with early
//! exit is usually far cheaper than push.

/// Component subgraph with local, contiguous node ids.
pub struct Local {
    pub n: usize,
    pub off: Vec<u32>,
    pub nbr: Vec<u32>,
}

impl Local {
    #[inline(always)]
    fn nbrs(&self, v: usize) -> &[u32] {
        &self.nbr[self.off[v] as usize..self.off[v + 1] as usize]
    }
    #[inline(always)]
    fn deg(&self, v: usize) -> usize {
        (self.off[v + 1] - self.off[v]) as usize
    }
}

#[inline(always)]
fn or_assign<const W: usize>(a: &mut [u64; W], b: &[u64; W]) {
    for i in 0..W {
        a[i] |= b[i];
    }
}

#[inline(always)]
fn is_zero<const W: usize>(a: &[u64; W]) -> bool {
    let mut x = 0;
    for i in 0..W {
        x |= a[i];
    }
    x == 0
}

#[inline(always)]
fn covers<const W: usize>(acc: &[u64; W], seen: &[u64; W], full: &[u64; W]) -> bool {
    let mut miss = 0;
    for i in 0..W {
        miss |= full[i] & !(acc[i] | seen[i]);
    }
    miss == 0
}

/// Run BFS from local sources `s0 .. s0 + cnt` (cnt <= 64 * W) of a connected
/// component and return the sum over those sources of `(n - 1) / sum_of_distances`,
/// i.e. their networkx closeness (wf_improved=False).
pub fn closeness_batch<const W: usize>(g: &Local, s0: usize, cnt: usize) -> f64 {
    let n = g.n;
    debug_assert!(cnt >= 1 && cnt <= 64 * W && s0 + cnt <= n);
    if n < 2 {
        return 0.0;
    }
    let mut seen = vec![[0u64; W]; n];
    let mut front = vec![[0u64; W]; n];
    let mut next = vec![[0u64; W]; n];
    let mut full = [0u64; W];
    for i in 0..cnt {
        full[i / 64] |= 1u64 << (i % 64);
    }
    let mut dist = vec![0u64; cnt];
    let mut flist: Vec<u32> = Vec::with_capacity(n);
    for i in 0..cnt {
        let s = s0 + i;
        seen[s][i / 64] |= 1u64 << (i % 64);
        front[s][i / 64] |= 1u64 << (i % 64);
        flist.push(s as u32);
    }
    let mut active: Vec<u32> = (0..n as u32).filter(|&v| seen[v as usize] != full).collect();
    let mut newlist: Vec<u32> = Vec::with_capacity(n);
    let mut level = 0u64;

    while !active.is_empty() && !flist.is_empty() {
        level += 1;
        let push_cost: usize = flist.iter().map(|&u| g.deg(u as usize)).sum();
        let pull_cost: usize = active.iter().map(|&v| g.deg(v as usize)).sum();
        if push_cost <= pull_cost {
            // `next` of nodes that are already fully seen may collect junk here; they
            // are never read again.
            for &u in &flist {
                let f = front[u as usize];
                for &w in g.nbrs(u as usize) {
                    or_assign(&mut next[w as usize], &f);
                }
            }
        } else {
            for &v in &active {
                let v = v as usize;
                let sv = seen[v];
                let mut acc = [0u64; W];
                for &u in g.nbrs(v) {
                    or_assign(&mut acc, &front[u as usize]);
                    if covers(&acc, &sv, &full) {
                        break;
                    }
                }
                next[v] = acc;
            }
        }
        newlist.clear();
        for &v in &active {
            let v = v as usize;
            let mut nv = next[v];
            for i in 0..W {
                nv[i] &= !seen[v][i];
            }
            next[v] = nv;
            if !is_zero(&nv) {
                newlist.push(v as u32);
            }
        }
        for &u in &flist {
            front[u as usize] = [0u64; W];
        }
        for &v in &newlist {
            let v = v as usize;
            let nv = next[v];
            next[v] = [0u64; W];
            front[v] = nv;
            or_assign(&mut seen[v], &nv);
            for (w, &word) in nv.iter().enumerate() {
                let mut b = word;
                while b != 0 {
                    let tz = b.trailing_zeros() as usize;
                    dist[w * 64 + tz] += level;
                    b &= b - 1;
                }
            }
        }
        std::mem::swap(&mut flist, &mut newlist);
        active.retain(|&v| seen[v as usize] != full);
    }
    debug_assert!(active.is_empty(), "component is not connected");
    let reach = (n - 1) as f64;
    dist.iter().map(|&d| if d > 0 { reach / d as f64 } else { 0.0 }).sum()
}
