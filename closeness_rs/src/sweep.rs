//! Closeness over a threshold sweep.
//!
//! At threshold `t` the network keeps the edges with score > t (Hornung & Terrapon keep
//! BLAST hits with e-value < cutoff, i.e. -log10(e) > t; domainator's `--threshold` is
//! also strictly above). The value reported per threshold is networkx's
//! `closeness_centrality(G, wf_improved=False)` averaged over all nodes, singletons
//! scoring 0 -- the `whole_network` row of `get_metrics_closeness_by_component.py`.
//!
//! 1. **Plan** (cheap, serial): walk the thresholds from high to low, adding edges to a
//!    union-find. A component at threshold k is identical to one at k+1 unless an edge
//!    added between them touched it; only touched ("dirty") components become BFS
//!    jobs, the rest reuse the closeness sum of the job that last computed them.
//!    `incremental = false` turns every non-singleton component at every threshold
//!    into a job, which is what a per-threshold tool (networkx, scipy) does.
//! 2. **Run** (parallel): jobs are cut into `64 * W`-source MS-BFS batches, and every
//!    batch of every job at every threshold goes into one rayon pool, in chunks bounded
//!    by `mem_edges` so the per-job subgraphs never all live at once.

use rayon::prelude::*;

use crate::hdf::Edges;
use crate::msbfs::{closeness_batch, Local};

pub struct Graph {
    pub n: usize,
    /// adjacency, each node's neighbours ordered by descending score, so the edges kept
    /// at any threshold are a prefix of the list
    pub off: Vec<usize>,
    pub nbr: Vec<u32>,
    pub sc: Vec<f64>,
    /// undirected edges, descending score
    pub e_lo: Vec<u32>,
    pub e_hi: Vec<u32>,
    pub e_sc: Vec<f64>,
}

impl Graph {
    pub fn new(e: Edges) -> Graph {
        let m = e.score.len();
        let mut order: Vec<u32> = (0..m as u32).collect();
        order.par_sort_unstable_by(|&a, &b| {
            e.score[b as usize]
                .partial_cmp(&e.score[a as usize])
                .unwrap()
                .then(a.cmp(&b))
        });
        let e_lo: Vec<u32> = order.iter().map(|&i| e.lo[i as usize]).collect();
        let e_hi: Vec<u32> = order.iter().map(|&i| e.hi[i as usize]).collect();
        let e_sc: Vec<f64> = order.iter().map(|&i| e.score[i as usize]).collect();
        drop(order);
        let n = e.n;
        let mut off = vec![0usize; n + 1];
        for i in 0..m {
            off[e_lo[i] as usize + 1] += 1;
            off[e_hi[i] as usize + 1] += 1;
        }
        for v in 0..n {
            off[v + 1] += off[v];
        }
        let mut pos = off[..n].to_vec();
        let mut nbr = vec![0u32; 2 * m];
        let mut sc = vec![0f64; 2 * m];
        // filling in descending edge order leaves every list sorted by descending score
        for i in 0..m {
            let (a, b, s) = (e_lo[i] as usize, e_hi[i] as usize, e_sc[i]);
            nbr[pos[a]] = b as u32;
            sc[pos[a]] = s;
            pos[a] += 1;
            nbr[pos[b]] = a as u32;
            sc[pos[b]] = s;
            pos[b] += 1;
        }
        Graph { n, off, nbr, sc, e_lo, e_hi, e_sc }
    }

    #[inline]
    pub fn deg_above(&self, v: usize, t: f64) -> usize {
        self.sc[self.off[v]..self.off[v + 1]].partition_point(|&x| x > t)
    }
}

pub struct Job {
    pub k: usize,
    pub members: Vec<u32>,
    /// adjacency entries of the job's subgraph (sum of degrees)
    pub adj: usize,
}

#[derive(Clone, Debug, Default)]
pub struct Level {
    pub threshold: f64,
    pub n_components: usize,
    pub n_edges: usize,
    pub nonsingleton_nodes: usize,
    pub largest_component: usize,
    /// sum over non-singleton nodes of (n_c - 1) / (2 (n_c - 1) - deg): exact when the
    /// component has diameter <= 2, an upper bound on closeness otherwise
    pub degree_bound_sum: f64,
    /// jobs whose closeness sums make up this threshold's total
    pub jobs: Vec<u32>,
    /// jobs first computed at this threshold
    pub jobs_new: usize,
    /// sum over non-singleton components of n_c * (n_c + 2 m_c): the work of one plain
    /// BFS from every node, used to extrapolate the networkx/scipy timings
    pub bfs_work: f64,
}

struct Dsu {
    parent: Vec<u32>,
    size: Vec<u32>,
}

impl Dsu {
    fn new(n: usize) -> Dsu {
        Dsu { parent: (0..n as u32).collect(), size: vec![1; n] }
    }
    fn find(&mut self, mut x: u32) -> u32 {
        while self.parent[x as usize] != x {
            let p = self.parent[x as usize];
            self.parent[x as usize] = self.parent[p as usize];
            x = p;
        }
        x
    }
    fn union(&mut self, a: u32, b: u32) -> bool {
        let (mut ra, mut rb) = (self.find(a), self.find(b));
        if ra == rb {
            return false;
        }
        if self.size[ra as usize] < self.size[rb as usize] {
            std::mem::swap(&mut ra, &mut rb);
        }
        self.parent[rb as usize] = ra;
        self.size[ra as usize] += self.size[rb as usize];
        true
    }
}

/// `thresholds` ascending. Returns the jobs to run and one `Level` per threshold.
pub fn plan(g: &Graph, thresholds: &[f64], incremental: bool) -> (Vec<Job>, Vec<Level>) {
    let n = g.n;
    let m = g.e_sc.len();
    let mut dsu = Dsu::new(n);
    let mut deg = vec![0u32; n];
    let mut comp_job = vec![u32::MAX; n];
    let mut dirty_stamp = vec![usize::MAX; n];
    let mut touched: Vec<u32> = Vec::new();
    let mut roots = vec![0u32; n];
    let mut root_slot = vec![u32::MAX; n];
    let mut jobs: Vec<Job> = Vec::new();
    let mut levels: Vec<Level> = Vec::with_capacity(thresholds.len());
    let mut n_comp = n;
    let mut p = 0usize;

    for k in (0..thresholds.len()).rev() {
        let t = thresholds[k];
        touched.clear();
        while p < m && g.e_sc[p] > t {
            let (a, b) = (g.e_lo[p], g.e_hi[p]);
            deg[a as usize] += 1;
            deg[b as usize] += 1;
            touched.push(a);
            touched.push(b);
            if dsu.union(a, b) {
                n_comp -= 1;
            }
            p += 1;
        }
        for &x in &touched {
            let r = dsu.find(x);
            dirty_stamp[r as usize] = k;
        }
        for v in 0..n {
            roots[v] = dsu.find(v as u32);
        }
        // new jobs for dirty (or, non-incremental, all) non-singleton components
        let first_new = jobs.len();
        for v in 0..n {
            let r = roots[v] as usize;
            if dsu.size[r] < 2 || !(dirty_stamp[r] == k || !incremental) {
                continue;
            }
            if root_slot[r] == u32::MAX || (root_slot[r] as usize) < first_new {
                root_slot[r] = jobs.len() as u32;
                comp_job[r] = jobs.len() as u32;
                jobs.push(Job { k, members: Vec::with_capacity(dsu.size[r] as usize), adj: 0 });
            }
            let j = &mut jobs[root_slot[r] as usize];
            j.members.push(v as u32);
            j.adj += deg[v] as usize;
        }
        let mut lev = Level {
            threshold: t,
            n_components: n_comp,
            n_edges: p,
            jobs_new: jobs.len() - first_new,
            ..Default::default()
        };
        let mut comp_adj = vec![0usize; n];
        for v in 0..n {
            comp_adj[roots[v] as usize] += deg[v] as usize;
        }
        for v in 0..n {
            let r = roots[v] as usize;
            let nc = dsu.size[r] as usize;
            if nc < 2 {
                continue;
            }
            if r == v {
                lev.bfs_work += nc as f64 * (nc + comp_adj[r]) as f64;
            }
            lev.nonsingleton_nodes += 1;
            lev.largest_component = lev.largest_component.max(nc);
            let d = deg[v] as f64;
            let a = (nc - 1) as f64;
            lev.degree_bound_sum += a / (2.0 * a - d);
            if r == v {
                debug_assert!(comp_job[r] != u32::MAX);
                lev.jobs.push(comp_job[r]);
            }
        }
        levels.push(lev);
    }
    levels.reverse();
    (jobs, levels)
}

fn build_local(g: &Graph, t: f64, members: &[u32]) -> Local {
    let mut map = vec![u32::MAX; g.n];
    for (i, &v) in members.iter().enumerate() {
        map[v as usize] = i as u32;
    }
    let mut off = Vec::with_capacity(members.len() + 1);
    let mut nbr = Vec::new();
    off.push(0u32);
    for &v in members {
        let v = v as usize;
        let d = g.deg_above(v, t);
        for &w in &g.nbr[g.off[v]..g.off[v] + d] {
            let lw = map[w as usize];
            debug_assert!(lw != u32::MAX, "neighbour outside its component");
            nbr.push(lw);
        }
        off.push(nbr.len() as u32);
    }
    Local { n: members.len(), off, nbr }
}

fn run_batch(words: usize, g: &Local, s0: usize, cnt: usize) -> f64 {
    match words {
        1 => closeness_batch::<1>(g, s0, cnt),
        2 => closeness_batch::<2>(g, s0, cnt),
        4 => closeness_batch::<4>(g, s0, cnt),
        8 => closeness_batch::<8>(g, s0, cnt),
        _ => panic!("words must be 1, 2, 4 or 8"),
    }
}

/// Closeness sum of every job. Deterministic: per-batch sums are added in source order.
pub fn run(g: &Graph, thresholds: &[f64], jobs: &[Job], words: usize, mem_edges: usize) -> Vec<f64> {
    let lanes = 64 * words;
    let mut out = vec![0f64; jobs.len()];
    let mut start = 0;
    while start < jobs.len() {
        let mut end = start;
        let mut budget = 0usize;
        while end < jobs.len() && (end == start || budget + jobs[end].adj <= mem_edges) {
            budget += jobs[end].adj;
            end += 1;
        }
        let chunk = &jobs[start..end];
        let locals: Vec<Local> = chunk
            .par_iter()
            .map(|j| build_local(g, thresholds[j.k], &j.members))
            .collect();
        // (job in chunk, first source), ordered by job then source
        let tasks: Vec<(usize, usize)> = locals
            .iter()
            .enumerate()
            .flat_map(|(ji, l)| (0..l.n).step_by(lanes).map(move |s| (ji, s)))
            .collect();
        // biggest subgraphs first, for load balance
        let mut order: Vec<usize> = (0..tasks.len()).collect();
        order.sort_by_key(|&i| std::cmp::Reverse(locals[tasks[i].0].nbr.len()));
        let mut res: Vec<(usize, f64)> = order
            .par_iter()
            .with_max_len(1)
            .map(|&i| {
                let (ji, s0) = tasks[i];
                let l = &locals[ji];
                (i, run_batch(words, l, s0, lanes.min(l.n - s0)))
            })
            .collect();
        res.sort_unstable_by_key(|r| r.0);
        for (i, v) in res {
            out[start + tasks[i].0] += v;
        }
        start = end;
    }
    out
}

pub struct Row {
    pub level: Level,
    pub closeness_sum: f64,
}

pub fn sweep(g: &Graph, thresholds: &[f64], incremental: bool, words: usize, mem_edges: usize) -> (Vec<Row>, usize, usize) {
    let (jobs, levels) = plan(g, thresholds, incremental);
    let sums = run(g, thresholds, &jobs, words, mem_edges);
    let lanes = 64 * words;
    let batches: usize = jobs.iter().map(|j| j.members.len().div_ceil(lanes)).sum();
    let rows = levels
        .into_iter()
        .map(|level| {
            let closeness_sum = level.jobs.iter().map(|&j| sums[j as usize]).sum();
            Row { level, closeness_sum }
        })
        .collect();
    (rows, jobs.len(), batches)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::VecDeque;

    /// Plain per-source BFS on the edges with score > t: networkx semantics.
    fn reference(n: usize, edges: &[(u32, u32, f64)], t: f64) -> f64 {
        let mut adj = vec![Vec::new(); n];
        for &(a, b, s) in edges {
            if s > t {
                adj[a as usize].push(b as usize);
                adj[b as usize].push(a as usize);
            }
        }
        let mut total = 0.0;
        for s in 0..n {
            let mut d = vec![usize::MAX; n];
            d[s] = 0;
            let mut q = VecDeque::from([s]);
            let (mut sum, mut reach) = (0usize, 0usize);
            while let Some(u) = q.pop_front() {
                for &w in &adj[u] {
                    if d[w] == usize::MAX {
                        d[w] = d[u] + 1;
                        sum += d[w];
                        reach += 1;
                        q.push_back(w);
                    }
                }
            }
            if sum > 0 {
                total += reach as f64 / sum as f64;
            }
        }
        total / n as f64
    }

    fn graph(n: usize, edges: &[(u32, u32, f64)]) -> Graph {
        Graph::new(Edges {
            n,
            lo: edges.iter().map(|e| e.0.min(e.1)).collect(),
            hi: edges.iter().map(|e| e.0.max(e.1)).collect(),
            score: edges.iter().map(|e| e.2).collect(),
        })
    }

    fn check(n: usize, edges: &[(u32, u32, f64)], thresholds: &[f64]) {
        let g = graph(n, edges);
        for &inc in &[true, false] {
            for &w in &[1usize, 2, 4, 8] {
                for &mem in &[1usize, 1 << 30] {
                    let (rows, _, _) = sweep(&g, thresholds, inc, w, mem);
                    for (row, &t) in rows.iter().zip(thresholds) {
                        let want = reference(n, edges, t);
                        let got = row.closeness_sum / n as f64;
                        assert!((got - want).abs() < 1e-12,
                                "t={t} inc={inc} w={w}: got {got} want {want}");
                        assert_eq!(row.level.n_edges, edges.iter().filter(|e| e.2 > t).count());
                    }
                }
            }
        }
    }

    #[test]
    fn path_graph() {
        let e: Vec<_> = (0..9).map(|i| (i, i + 1, 10.0 + i as f64)).collect();
        check(10, &e, &[0.0, 12.0, 15.5, 30.0]);
    }

    #[test]
    fn star_with_isolates() {
        let mut e: Vec<_> = (1..8).map(|i| (0, i, i as f64)).collect();
        e.push((8, 9, 3.0));
        check(12, &e, &[0.0, 2.0, 3.0, 5.0]);
    }

    #[test]
    fn two_cliques_and_a_bridge() {
        // paper Fig 1: two perfect 50-node subnetworks joined by one weak edge
        let mut e = Vec::new();
        for base in [0u32, 50] {
            for i in 0..50 {
                for j in i + 1..50 {
                    e.push((base + i, base + j, 100.0));
                }
            }
        }
        e.push((0, 50, 7.0));
        check(100, &e, &[5.0, 7.0, 100.0]);
        let g = graph(100, &e);
        let (rows, _, _) = sweep(&g, &[5.0, 7.0], true, 4, 1 << 30);
        assert!((rows[1].closeness_sum / 100.0 - 1.0).abs() < 1e-12);
        assert!(rows[0].closeness_sum / 100.0 < 0.7);
    }

    #[test]
    fn random_graphs_more_sources_than_lanes() {
        let mut x: u64 = 0x9E3779B97F4A7C15;
        let mut rnd = || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        };
        for &(n, m) in &[(40usize, 60usize), (700, 5000), (600, 30000)] {
            let mut e = Vec::new();
            for _ in 0..m {
                let a = (rnd() % n as u64) as u32;
                let b = (rnd() % n as u64) as u32;
                if a != b {
                    e.push((a, b, (rnd() % 50) as f64));
                }
            }
            e.sort_by_key(|&(a, b, _)| (a.min(b), a.max(b)));
            e.dedup_by_key(|&mut (a, b, _)| (a.min(b), a.max(b)));
            let th: Vec<f64> = (0..50).step_by(7).map(|t| t as f64).collect();
            check(n, &e, &th);
        }
    }
}
