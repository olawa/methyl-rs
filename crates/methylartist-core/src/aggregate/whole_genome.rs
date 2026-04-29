use crate::bam::meth_iter::{meth_call_reader_from_indexed_reader, RegionFilterMode};
use crate::calls::MethState;
use anyhow::Result;
use rayon::prelude::*;
use rust_htslib::bam::{self, Read};
use std::collections::HashMap;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::sync::Arc;
use std::time::Instant;

const DEFAULT_WINDOW_CHUNK_SIZE: usize = 64;

#[derive(Clone, Debug)]
pub struct WgMethCounts {
    pub chrom: Arc<str>,
    pub pos0: u64,
    pub mod_code: char,
    pub methylated: u32,
    pub canonical: u32,
    pub ambiguous: u32,
}

#[derive(Clone, Debug)]
pub struct WgMethOptions {
    pub bin_size: u64,
    pub region_filter: RegionFilterMode,
    pub mod_code: Option<char>,
    pub motif: Option<String>,
    pub motifsize: usize,
    pub meth_thresh: f32,
    pub can_thresh: f32,
    pub threads: usize,
    pub summary: bool,
}

#[derive(Clone, Debug)]
struct WindowJob {
    index: usize,
    chrom: Arc<str>,
    start: u64,
    end: u64,
}

#[derive(Clone, Debug)]
pub struct WindowResult {
    pub index: usize,
    pub rows: Vec<WgMethCounts>,
    counters: WgMethRuntimeCounters,
}

#[derive(Clone, Debug)]
struct WindowChunkJob {
    windows: Vec<WindowJob>,
}

#[derive(Clone, Debug)]
struct WindowChunkResult {
    results: Vec<WindowResult>,
    counters: WgMethRuntimeCounters,
}

#[derive(Clone, Copy, Debug, Default)]
struct WgMethRuntimeCounters {
    windows_processed: u64,
    calls_emitted: u64,
    modified_calls: u64,
    canonical_calls: u64,
    ambiguous_calls: u64,
}

impl WgMethRuntimeCounters {
    fn merge(&mut self, other: Self) {
        self.windows_processed += other.windows_processed;
        self.calls_emitted += other.calls_emitted;
        self.modified_calls += other.modified_calls;
        self.canonical_calls += other.canonical_calls;
        self.ambiguous_calls += other.ambiguous_calls;
    }

    fn write_stderr(self, elapsed: std::time::Duration) {
        eprintln!(
            "wgmeth summary: windows_processed={} calls_emitted={} modified_calls={} canonical_calls={} ambiguous_calls={} elapsed_seconds={:.3}",
            self.windows_processed,
            self.calls_emitted,
            self.modified_calls,
            self.canonical_calls,
            self.ambiguous_calls,
            elapsed.as_secs_f64()
        );
    }
}

struct WgMethWorkerContext {
    bam: Option<bam::IndexedReader>,
    fasta: Option<rust_htslib::faidx::Reader>,
    init_error: Option<String>,
}

impl WgMethWorkerContext {
    fn open(bam_path: &str, fasta_path: Option<&str>, opts: &WgMethOptions) -> Self {
        let bam = match bam::IndexedReader::from_path(bam_path) {
            Ok(bam) => Some(bam),
            Err(err) => {
                return Self {
                    bam: None,
                    fasta: None,
                    init_error: Some(format!("opening BAM {bam_path}: {err}")),
                };
            }
        };
        let fasta = match (opts.motif.as_ref(), fasta_path) {
            (Some(_), Some(path)) => match rust_htslib::faidx::Reader::from_path(path) {
                Ok(reader) => Some(reader),
                Err(err) => {
                    return Self {
                        bam: None,
                        fasta: None,
                        init_error: Some(format!("opening FASTA {path}: {err}")),
                    };
                }
            },
            _ => None,
        };
        Self {
            bam,
            fasta,
            init_error: None,
        }
    }

    fn ensure_ready(&self) -> Result<()> {
        if let Some(err) = &self.init_error {
            anyhow::bail!("{err}");
        }
        Ok(())
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum WgMethFormat {
    Dss,
    BedMethyl,
}

pub fn run_wgmeth(
    bam_path: &str,
    fasta: Option<&rust_htslib::faidx::Reader>,
    fasta_path: Option<&str>,
    out_prefix: &str,
    formats: &[WgMethFormat],
    opts: WgMethOptions,
) -> Result<()> {
    let started = Instant::now();
    if opts.bin_size == 0 {
        anyhow::bail!("--bin-size must be > 0");
    }
    if opts.threads == 0 {
        anyhow::bail!("--threads must be >= 1");
    }
    if formats.is_empty() {
        anyhow::bail!("at least one output format is required");
    }
    if opts.threads > 1 && opts.motif.is_some() && fasta_path.is_none() {
        anyhow::bail!("parallel wgmeth with motif filtering requires a FASTA path");
    }

    let bam = bam::IndexedReader::from_path(bam_path)?;
    let header = bam.header().to_owned();
    let mut contigs: Vec<(String, u64)> = Vec::new();
    for (i, name) in header.target_names().iter().enumerate() {
        let len = header.target_len(i as u32).ok_or_else(|| {
            anyhow::anyhow!(
                "missing length for contig {}",
                String::from_utf8_lossy(name)
            )
        })?;
        contigs.push((String::from_utf8_lossy(name).to_string(), len));
    }

    let dss_path = format!("{out_prefix}.dss.tsv");
    let bed_path = format!("{out_prefix}.bedmethyl.tsv");
    let mut dss_writer = if formats.contains(&WgMethFormat::Dss) {
        Some(BufWriter::new(File::create(&dss_path)?))
    } else {
        None
    };
    let mut bed_writer = if formats.contains(&WgMethFormat::BedMethyl) {
        Some(BufWriter::new(File::create(&bed_path)?))
    } else {
        None
    };
    if let Some(w) = dss_writer.as_mut() {
        writeln!(w, "chr\tpos\tN\tX")?;
    }
    if let Some(w) = bed_writer.as_mut() {
        writeln!(w, "chrom\tstart\tend\tname\tscore\tstrand\tthickStart\tthickEnd\titemRgb\tcoverage\tpercentModified\tcountModified\tcountCanonical\tcountAmbiguous")?;
    }

    let jobs = build_window_jobs(&contigs, opts.bin_size)?;
    let mut runtime = WgMethRuntimeCounters::default();
    if opts.threads > 1 {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(opts.threads)
            .build()?;
        let fasta_path = fasta_path.map(|s| s.to_string());
        let chunks = build_window_chunks(&jobs, DEFAULT_WINDOW_CHUNK_SIZE);
        let chunk_results = pool.install(|| {
            chunks
                .par_iter()
                .map_init(
                    || WgMethWorkerContext::open(bam_path, fasta_path.as_deref(), &opts),
                    |ctx, chunk| {
                        ctx.ensure_ready()?;
                        let bam = ctx
                            .bam
                            .as_mut()
                            .ok_or_else(|| anyhow::anyhow!("worker BAM not available"))?;
                        let fasta_ref = ctx.fasta.as_ref();
                        process_window_chunk(chunk, bam, fasta_ref, &opts)
                    },
                )
                .collect::<Result<Vec<_>>>()
        })?;
        let mut results = Vec::new();
        for chunk in chunk_results {
            runtime.merge(chunk.counters);
            results.extend(chunk.results);
        }
        results.sort_by_key(|result| result.index);
        for result in results {
            for row in &result.rows {
                write_rows(row, &mut dss_writer, &mut bed_writer)?;
            }
        }
    } else {
        let mut bam = bam::IndexedReader::from_path(bam_path)?;
        for job in jobs {
            let result = process_window_job(&job, &mut bam, fasta, &opts)?;
            runtime.merge(result.counters);
            for row in &result.rows {
                write_rows(row, &mut dss_writer, &mut bed_writer)?;
            }
        }
    }
    if let Some(w) = dss_writer.as_mut() {
        w.flush()?;
    }
    if let Some(w) = bed_writer.as_mut() {
        w.flush()?;
    }
    if opts.summary {
        runtime.write_stderr(started.elapsed());
    }
    Ok(())
}

fn build_window_jobs(contigs: &[(String, u64)], bin_size: u64) -> Result<Vec<WindowJob>> {
    let mut jobs = Vec::new();
    let mut index = 0usize;
    for (chrom, len) in contigs {
        let chrom = Arc::<str>::from(chrom.clone());
        let mut pos = 0u64;
        while pos < *len {
            let end = std::cmp::min(pos + bin_size, *len);
            jobs.push(WindowJob {
                index,
                chrom: chrom.clone(),
                start: pos,
                end,
            });
            index += 1;
            pos = end;
        }
    }
    Ok(jobs)
}

fn build_window_chunks(jobs: &[WindowJob], chunk_size: usize) -> Vec<WindowChunkJob> {
    jobs.chunks(chunk_size.max(1))
        .map(|windows| WindowChunkJob {
            windows: windows.to_vec(),
        })
        .collect()
}

fn process_window_chunk(
    chunk: &WindowChunkJob,
    bam: &mut bam::IndexedReader,
    fasta: Option<&rust_htslib::faidx::Reader>,
    opts: &WgMethOptions,
) -> Result<WindowChunkResult> {
    let mut results = Vec::with_capacity(chunk.windows.len());
    let mut counters = WgMethRuntimeCounters::default();
    for job in &chunk.windows {
        let result = process_window_job(job, bam, fasta, opts)?;
        counters.merge(result.counters);
        results.push(result);
    }
    Ok(WindowChunkResult { results, counters })
}

fn process_window_job(
    job: &WindowJob,
    bam: &mut bam::IndexedReader,
    fasta: Option<&rust_htslib::faidx::Reader>,
    opts: &WgMethOptions,
) -> Result<WindowResult> {
    let mut reader = meth_call_reader_from_indexed_reader(
        bam,
        &job.chrom,
        job.start,
        job.end,
        opts.motifsize,
        opts.meth_thresh,
        opts.can_thresh,
        opts.motif.as_deref(),
        fasta,
        false,
        false,
    )?;
    reader.set_region_filter_mode(opts.region_filter);
    let mut counts: HashMap<(u64, char), WgMethCounts> = HashMap::new();
    let mut counters = WgMethRuntimeCounters {
        windows_processed: 1,
        ..WgMethRuntimeCounters::default()
    };
    for item in reader {
        let call = item?;
        if let Some(wanted) = opts.mod_code {
            if call.mod_code != wanted {
                continue;
            }
        }
        counters.calls_emitted += 1;
        let entry = counts
            .entry((call.pos0, call.mod_code))
            .or_insert_with(|| WgMethCounts {
                chrom: call.chrom.clone(),
                pos0: call.pos0,
                mod_code: call.mod_code,
                methylated: 0,
                canonical: 0,
                ambiguous: 0,
            });
        match call.state {
            MethState::Modified => {
                entry.methylated += 1;
                counters.modified_calls += 1;
            }
            MethState::Canonical => {
                entry.canonical += 1;
                counters.canonical_calls += 1;
            }
            MethState::Ambiguous => {
                entry.ambiguous += 1;
                counters.ambiguous_calls += 1;
            }
        }
    }
    let mut rows: Vec<_> = counts.into_values().collect();
    rows.sort_by(|a, b| a.pos0.cmp(&b.pos0).then(a.mod_code.cmp(&b.mod_code)));
    Ok(WindowResult {
        index: job.index,
        rows,
        counters,
    })
}

fn write_rows(
    row: &WgMethCounts,
    dss_writer: &mut Option<BufWriter<File>>,
    bed_writer: &mut Option<BufWriter<File>>,
) -> Result<()> {
    let coverage = row.methylated + row.canonical;
    if let Some(w) = dss_writer.as_mut() {
        if coverage > 0 {
            writeln!(
                w,
                "{}\t{}\t{}\t{}",
                row.chrom,
                row.pos0 + 1,
                coverage,
                row.methylated
            )?;
        }
    }
    if let Some(w) = bed_writer.as_mut() {
        let percent = if coverage == 0 {
            0.0
        } else {
            (row.methylated as f64 / coverage as f64) * 100.0
        };
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t.\t{}\t{}\t255,0,0\t{}\t{:.6}\t{}\t{}\t{}",
            row.chrom,
            row.pos0,
            row.pos0 + 1,
            row.mod_code,
            coverage,
            row.pos0,
            row.pos0 + 1,
            coverage,
            percent,
            row.methylated,
            row.canonical,
            row.ambiguous
        )?;
    }
    Ok(())
}
