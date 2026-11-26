//! closeness_sweep: average closeness centrality (networkx, wf_improved=False) of an
//! SSN at every threshold of a sweep, from a domainator HDF score matrix.

use std::fs::File;
use std::io::{BufWriter, Write};
use std::process::ExitCode;
use std::time::Instant;

use closeness_rs::{hdf, sweep};

const USAGE: &str = "\
usage: closeness_sweep -i MATRIX.hdf -o OUT.tsv [options]

  --min T            first threshold (default 5)
  --max T            last threshold (default 180)
  --step S           threshold step (default 1)
  --thresholds-file  one threshold per line (overrides --min/--max/--step)
  --threads N        worker threads (default: all logical CPUs)
  --no-incremental   recompute every component at every threshold
  --words W          64-bit words per bitset: 1, 2, 4 or 8 (default 4 = 256 sources)
  --mem-edges N      adjacency entries of job subgraphs held at once (default 4e8)
  --json-out FILE    timings and counts

Edges are kept at threshold t when score > t.";

struct Args {
    input: String,
    out: String,
    min: f64,
    max: f64,
    step: f64,
    thresholds_file: Option<String>,
    threads: usize,
    incremental: bool,
    words: usize,
    mem_edges: usize,
    json_out: Option<String>,
}

fn parse() -> Result<Args, String> {
    let mut a = Args {
        input: String::new(),
        out: String::new(),
        min: 5.0,
        max: 180.0,
        step: 1.0,
        thresholds_file: None,
        threads: 0,
        incremental: true,
        words: 4,
        mem_edges: 400_000_000,
        json_out: None,
    };
    let mut it = std::env::args().skip(1);
    while let Some(k) = it.next() {
        let mut val = || it.next().ok_or(format!("{k} needs a value"));
        match k.as_str() {
            "-i" | "--input" => a.input = val()?,
            "-o" | "--out" => a.out = val()?,
            "--min" => a.min = val()?.parse().map_err(|e| format!("--min: {e}"))?,
            "--max" => a.max = val()?.parse().map_err(|e| format!("--max: {e}"))?,
            "--step" => a.step = val()?.parse().map_err(|e| format!("--step: {e}"))?,
            "--thresholds-file" => a.thresholds_file = Some(val()?),
            "--threads" => a.threads = val()?.parse().map_err(|e| format!("--threads: {e}"))?,
            "--no-incremental" => a.incremental = false,
            "--words" => a.words = val()?.parse().map_err(|e| format!("--words: {e}"))?,
            "--mem-edges" => {
                a.mem_edges = val()?.parse::<f64>().map_err(|e| format!("--mem-edges: {e}"))? as usize
            }
            "--json-out" => a.json_out = Some(val()?),
            "-h" | "--help" => return Err(String::new()),
            other => return Err(format!("unknown argument {other}")),
        }
    }
    if a.input.is_empty() || a.out.is_empty() {
        return Err("-i and -o are required".into());
    }
    if ![1, 2, 4, 8].contains(&a.words) {
        return Err("--words must be 1, 2, 4 or 8".into());
    }
    Ok(a)
}

fn thresholds(a: &Args) -> Result<Vec<f64>, String> {
    let mut t: Vec<f64> = if let Some(f) = &a.thresholds_file {
        std::fs::read_to_string(f)
            .map_err(|e| format!("{f}: {e}"))?
            .lines()
            .map(str::trim)
            .filter(|l| !l.is_empty() && !l.starts_with('#'))
            .map(|l| l.parse::<f64>().map_err(|e| format!("{f}: {l}: {e}")))
            .collect::<Result<_, _>>()?
    } else {
        let n = ((a.max - a.min) / a.step + 1e-9).floor() as usize + 1;
        (0..n).map(|i| a.min + i as f64 * a.step).collect()
    };
    t.sort_by(|x, y| x.partial_cmp(y).unwrap());
    t.dedup();
    Ok(t)
}

fn main() -> ExitCode {
    let a = match parse() {
        Ok(a) => a,
        Err(e) => {
            if !e.is_empty() {
                eprintln!("error: {e}");
            }
            eprintln!("{USAGE}");
            return ExitCode::from(2);
        }
    };
    let th = match thresholds(&a) {
        Ok(t) => t,
        Err(e) => {
            eprintln!("error: {e}");
            return ExitCode::from(2);
        }
    };
    if a.threads > 0 {
        rayon::ThreadPoolBuilder::new().num_threads(a.threads).build_global().unwrap();
    }
    let threads = rayon::current_num_threads();

    let t0 = Instant::now();
    let edges = match hdf::read_edges(&a.input) {
        Ok(e) => e,
        Err(e) => {
            eprintln!("error reading {}: {e}", a.input);
            return ExitCode::FAILURE;
        }
    };
    let load_s = t0.elapsed().as_secs_f64();
    let t1 = Instant::now();
    let (n, m) = (edges.n, edges.score.len());
    let g = sweep::Graph::new(edges);
    let graph_s = t1.elapsed().as_secs_f64();
    let t2 = Instant::now();
    let (rows, n_jobs, n_batches) = sweep::sweep(&g, &th, a.incremental, a.words, a.mem_edges);
    let sweep_s = t2.elapsed().as_secs_f64();
    eprintln!(
        "{}: {n} nodes, {m} edges, {} thresholds, {n_jobs} component jobs, {n_batches} BFS batches; \
         load {load_s:.3}s graph {graph_s:.3}s sweep {sweep_s:.3}s ({threads} threads, incremental={})",
        a.input,
        th.len(),
        a.incremental
    );

    let write = || -> std::io::Result<()> {
        let mut w = BufWriter::new(File::create(&a.out)?);
        writeln!(
            w,
            "threshold\tnumber_subnetworks\tnumber_nodes\tnumber_edges\taverage_closeness\t\
             average_closeness_nonsingleton\tnonsingleton_nodes\tlargest_component\t\
             closeness_partition_only\tcloseness_degree_bound\tjobs_new\tbfs_work"
        )?;
        for r in &rows {
            let l = &r.level;
            let ns = l.nonsingleton_nodes;
            let avg_ns = if ns > 0 { r.closeness_sum / ns as f64 } else { 0.0 };
            writeln!(
                w,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                l.threshold,
                l.n_components,
                n,
                l.n_edges,
                r.closeness_sum / n as f64,
                avg_ns,
                ns,
                l.largest_component,
                ns as f64 / n as f64,
                l.degree_bound_sum / n as f64,
                l.jobs_new,
                l.bfs_work
            )?;
        }
        w.flush()?;
        if let Some(j) = &a.json_out {
            std::fs::write(
                j,
                format!(
                    "{{\n  \"input\": \"{}\",\n  \"nodes\": {n},\n  \"edges\": {m},\n  \
                     \"thresholds\": {},\n  \"threads\": {threads},\n  \"incremental\": {},\n  \
                     \"words\": {},\n  \"component_jobs\": {n_jobs},\n  \"bfs_batches\": {n_batches},\n  \
                     \"load_seconds\": {load_s},\n  \"graph_seconds\": {graph_s},\n  \
                     \"sweep_seconds\": {sweep_s}\n}}\n",
                    a.input.replace('\\', "\\\\").replace('"', "\\\""),
                    th.len(),
                    a.incremental,
                    a.words
                ),
            )?;
        }
        Ok(())
    };
    if let Err(e) = write() {
        eprintln!("error writing output: {e}");
        return ExitCode::FAILURE;
    }
    ExitCode::SUCCESS
}
