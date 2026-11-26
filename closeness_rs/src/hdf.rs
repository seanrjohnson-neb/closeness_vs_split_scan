//! Read a domainator DataMatrix HDF file (matrix file format 1.x/2.x, sparse CSR or
//! CSR upper triangle) as an undirected edge list.
//!
//! Mirrors domainator's SSN convention (`sorted_undirected_edges(agg=max)`): the
//! diagonal is ignored, and where both (i, j) and (j, i) are stored the larger score
//! is kept.

use std::path::Path;

use hdf5_pure::File;

pub struct Edges {
    pub n: usize,
    pub lo: Vec<u32>,
    pub hi: Vec<u32>,
    pub score: Vec<f64>,
}

fn err<E: std::fmt::Debug>(what: &str) -> impl FnOnce(E) -> String + '_ {
    move |e| format!("{what}: {e:?}")
}

/// Reads the CSR datasets only. The storage layout (`SPARSE_CSR_UPPER_TRIANGLE` or full
/// `SPARSE_CSR`) is inferred from the indices rather than from the `ARRAY_TYPE` attribute:
/// a matrix with no entry below the diagonal is read as an upper triangle. Both readings
/// give the same edges for an upper-triangle file, so the inference cannot change results.
pub fn read_edges(path: &str) -> Result<Edges, String> {
    let f = File::open(Path::new(path)).map_err(err("open"))?;
    if f.dataset("COL_LABELS").is_ok() {
        return Err("matrix has separate column labels; an SSN score matrix must be square \
                    with symmetric labels"
            .into());
    }
    let values = f
        .dataset("SPARSE_VALUES")
        .map_err(err("SPARSE_VALUES (dense matrices are not supported)"))?
        .read_f64()
        .map_err(err("SPARSE_VALUES"))?;
    let indices = f.dataset("SPARSE_CSR_INDICES").map_err(err("INDICES"))?.read_i64().map_err(err("INDICES"))?;
    let indptr = f.dataset("SPARSE_CSR_INDPTR").map_err(err("INDPTR"))?.read_i64().map_err(err("INDPTR"))?;
    let n = indptr.len().checked_sub(1).ok_or("empty INDPTR")?;
    if n > u32::MAX as usize {
        return Err("too many nodes".into());
    }
    let upper = (0..n).all(|r| {
        (indptr[r] as usize..indptr[r + 1] as usize).all(|k| indices[k] as usize >= r)
    });
    let (mut lo, mut hi, mut score) = (Vec::new(), Vec::new(), Vec::new());
    match upper {
        true => {
            lo.reserve(values.len());
            hi.reserve(values.len());
            score.reserve(values.len());
            for r in 0..n {
                for k in indptr[r] as usize..indptr[r + 1] as usize {
                    let c = indices[k] as usize;
                    if c > r && values[k] != 0.0 {
                        lo.push(r as u32);
                        hi.push(c as u32);
                        score.push(values[k]);
                    }
                }
            }
        }
        false => {
            let mut trip: Vec<(u32, u32, f64)> = Vec::with_capacity(values.len());
            for r in 0..n {
                for k in indptr[r] as usize..indptr[r + 1] as usize {
                    let c = indices[k] as usize;
                    if c != r && values[k] != 0.0 {
                        trip.push((r.min(c) as u32, r.max(c) as u32, values[k]));
                    }
                }
            }
            trip.sort_unstable_by(|a, b| (a.0, a.1).cmp(&(b.0, b.1)));
            let mut i = 0;
            while i < trip.len() {
                let (a, b, mut s) = trip[i];
                i += 1;
                while i < trip.len() && trip[i].0 == a && trip[i].1 == b {
                    s = s.max(trip[i].2);
                    i += 1;
                }
                lo.push(a);
                hi.push(b);
                score.push(s);
            }
        }
    }
    if score.iter().any(|s| !s.is_finite()) {
        return Err("non-finite score".into());
    }
    Ok(Edges { n, lo, hi, score })
}
