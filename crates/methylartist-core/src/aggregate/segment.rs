use crate::bam::meth_iter::{meth_call_reader_from_indexed_reader, RegionFilterMode};
use crate::calls::MethState;
use anyhow::{bail, Result};
use flate2::read::MultiGzDecoder;
use rayon::prelude::*;
use rust_htslib::bam;
use rust_htslib::bam::Read as BamRead;
use rust_htslib::tbx;
use rust_htslib::tbx::Read as TbxRead;
use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::sync::Arc;
use std::time::Instant;

#[derive(Clone, Debug)]
pub struct Segment {
    pub chrom: Arc<str>,
    pub start: u64,
    pub end: u64,
    pub name: Option<Arc<str>>,
    pub strand: Option<char>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SegMethPhase {
    All,
    Hp1,
    Hp2,
    Unphased,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SegmentOutputFormat {
    Native,
    MethylartistCompat,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SegMethInput {
    Bam,
    BedMethyl,
}

impl SegMethPhase {
    pub fn as_str(self) -> &'static str {
        match self {
            SegMethPhase::All => "all",
            SegMethPhase::Hp1 => "hp1",
            SegMethPhase::Hp2 => "hp2",
            SegMethPhase::Unphased => "unphased",
        }
    }

    fn matches(self, hp: Option<u8>) -> bool {
        match self {
            SegMethPhase::All => true,
            SegMethPhase::Hp1 => hp == Some(1),
            SegMethPhase::Hp2 => hp == Some(2),
            SegMethPhase::Unphased => hp.is_none(),
        }
    }
}

#[derive(Clone, Debug, Default)]
struct ReadSegmentProfile {
    methylated: u32,
    canonical: u32,
    ambiguous: u32,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SegmentReadClass {
    HighMeth,
    LowMeth,
    Mixed,
    AmbiguousOnly,
    WeakInformative,
}

#[derive(Clone, Debug)]
pub struct SegmentClassOptions {
    pub high_meth_fraction: f64,
    pub low_meth_fraction: f64,
    pub min_informative_calls_per_read: u32,
}

impl Default for SegmentClassOptions {
    fn default() -> Self {
        Self {
            high_meth_fraction: 0.8,
            low_meth_fraction: 0.2,
            min_informative_calls_per_read: 1,
        }
    }
}

fn classify_read_profile(
    profile: &ReadSegmentProfile,
    opts: &SegmentClassOptions,
) -> SegmentReadClass {
    let informative = profile.methylated + profile.canonical;
    if informative == 0 && profile.ambiguous > 0 {
        return SegmentReadClass::AmbiguousOnly;
    }
    if informative < opts.min_informative_calls_per_read {
        return SegmentReadClass::WeakInformative;
    }
    let meth_fraction = profile.methylated as f64 / informative as f64;
    if meth_fraction >= opts.high_meth_fraction {
        SegmentReadClass::HighMeth
    } else if meth_fraction <= opts.low_meth_fraction {
        SegmentReadClass::LowMeth
    } else {
        SegmentReadClass::Mixed
    }
}

#[derive(Clone, Debug)]
pub struct DensityAuditOptions {
    pub min_motif_count: Option<u64>,
    pub min_informative_calls: Option<u64>,
    pub min_informative_reads: Option<u64>,
    pub min_called_motif_fraction: Option<f64>,
}

impl Default for DensityAuditOptions {
    fn default() -> Self {
        Self {
            min_motif_count: None,
            min_informative_calls: None,
            min_informative_reads: None,
            min_called_motif_fraction: None,
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum DensityReason {
    Pass,
    NoMotifs,
    LowMotifCount,
    LowInformativeCalls,
    LowInformativeReads,
    LowCalledMotifFraction,
}

impl DensityReason {
    fn as_str(self) -> &'static str {
        match self {
            DensityReason::Pass => "PASS",
            DensityReason::NoMotifs => "NO_MOTIFS",
            DensityReason::LowMotifCount => "LOW_MOTIF_COUNT",
            DensityReason::LowInformativeCalls => "LOW_INFORMATIVE_CALLS",
            DensityReason::LowInformativeReads => "LOW_INFORMATIVE_READS",
            DensityReason::LowCalledMotifFraction => "LOW_CALLED_MOTIF_FRACTION",
        }
    }
}

#[derive(Clone, Debug)]
pub struct DensityAudit {
    pub motif_count: u64,
    pub called_motif_count: u64,
    pub called_motif_fraction: Option<f64>,
    pub passes_density_filter: bool,
    pub density_filter_reason: DensityReason,
}

impl Default for DensityAudit {
    fn default() -> Self {
        Self {
            motif_count: 0,
            called_motif_count: 0,
            called_motif_fraction: None,
            passes_density_filter: true,
            density_filter_reason: DensityReason::Pass,
        }
    }
}

#[derive(Clone, Debug)]
pub struct SegmentStats {
    pub chrom: Arc<str>,
    pub start: u64,
    pub end: u64,
    pub name: Option<Arc<str>>,
    pub mod_code: char,
    pub phase: SegMethPhase,
    pub methylated_calls: u64,
    pub canonical_calls: u64,
    pub ambiguous_calls: u64,
    pub informative_calls: u64,
    pub read_count: u64,
    pub informative_read_count: u64,
    pub highmeth_read_count: u64,
    pub lowmeth_read_count: u64,
    pub weak_read_count: u64,
    pub methylated_read_count: u64,
    pub canonical_read_count: u64,
    pub mixed_read_count: u64,
    pub ambiguous_only_read_count: u64,
    pub ambiguous_read_count: u64,
    pub methylation_fraction: Option<f64>,
    pub compat_motif_count: u64,
    pub compat_highmeth_read_count: u64,
    pub compat_lowmeth_read_count: u64,
    pub motif_count: u64,
    pub called_motif_count: u64,
    pub called_motif_fraction: Option<f64>,
    pub passes_density_filter: bool,
    pub density_filter_reason: DensityReason,
}

impl SegmentStats {
    fn header() -> &'static str {
        "chrom\tstart\tend\tname\tmod_code\tphase\tmethylated_calls\tcanonical_calls\tambiguous_calls\tinformative_calls\tread_count\tinformative_read_count\thighmeth_read_count\tlowmeth_read_count\tweak_read_count\tmethylated_read_count\tcanonical_read_count\tmixed_read_count\tambiguous_only_read_count\tambiguous_read_count\tmethylation_fraction\tmotif_count\tcalled_motif_count\tcalled_motif_fraction\tpasses_density_filter\tdensity_filter_reason\n"
    }

    fn to_tsv(&self) -> String {
        let name = self.name.as_deref().unwrap_or(".");
        let frac = self
            .methylation_fraction
            .map(|v| format!("{v:.8}"))
            .unwrap_or_else(|| "NA".to_string());
        let called_frac = self
            .called_motif_fraction
            .map(|v| format!("{v:.8}"))
            .unwrap_or_else(|| "NA".to_string());
        format!(
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n",
            self.chrom,
            self.start,
            self.end,
            name,
            self.mod_code,
            self.phase.as_str(),
            self.methylated_calls,
            self.canonical_calls,
            self.ambiguous_calls,
            self.informative_calls,
            self.read_count,
            self.informative_read_count,
            self.highmeth_read_count,
            self.lowmeth_read_count,
            self.weak_read_count,
            self.methylated_read_count,
            self.canonical_read_count,
            self.mixed_read_count,
            self.ambiguous_only_read_count,
            self.ambiguous_read_count,
            frac,
            self.motif_count,
            self.called_motif_count,
            called_frac,
            self.passes_density_filter,
            self.density_filter_reason.as_str()
        )
    }
}

fn native_header() -> &'static str {
    SegmentStats::header()
}

fn compat_phase_suffix(phase: SegMethPhase) -> &'static str {
    match phase {
        SegMethPhase::All => "",
        SegMethPhase::Hp1 => "_ph1",
        SegMethPhase::Hp2 => "_ph2",
        SegMethPhase::Unphased => "_unphased",
    }
}

fn compat_sample_prefix(bam_path: &str, phase: SegMethPhase) -> String {
    let stem = std::path::Path::new(bam_path)
        .file_stem()
        .and_then(|s| s.to_str())
        .unwrap_or("sample");
    format!("{stem}{}", compat_phase_suffix(phase))
}

fn compat_header(sample_prefix: &str) -> String {
    let stats = [
        "meth_calls",
        "unmeth_calls",
        "no_calls",
        "methfrac",
        "readcount",
        "motifcount",
        "sigmeans",
        "highmeth",
        "lowmeth",
    ];
    let mut header = vec![
        "seg_id".to_string(),
        "seg_chrom".to_string(),
        "seg_start".to_string(),
        "seg_end".to_string(),
        "seg_name".to_string(),
        "seg_strand".to_string(),
    ];
    for stat in stats {
        header.push(format!("{sample_prefix}_m_{stat}"));
    }
    header.join("\t") + "\n"
}

fn compat_row(stats: &SegmentStats, segment: &Segment, _sample_prefix: &str) -> String {
    let seg_id = format!("{}:{}-{}", stats.chrom, stats.start, stats.end);
    let seg_name = segment.name.as_deref().unwrap_or("NoName");
    let seg_strand = segment.strand.unwrap_or('.');
    let meth_calls = stats.methylated_calls;
    let unmeth_calls = stats.canonical_calls;
    let no_calls = stats.ambiguous_calls;
    let methfrac = if meth_calls + unmeth_calls == 0 {
        "NaN".to_string()
    } else {
        format!("{}", meth_calls as f64 / (meth_calls + unmeth_calls) as f64)
    };
    let readcount = stats.read_count;
    let motifcount = stats.compat_motif_count;
    let sigmeans = "NA".to_string();
    let highmeth = stats.compat_highmeth_read_count;
    let lowmeth = stats.compat_lowmeth_read_count;
    [
        seg_id,
        stats.chrom.to_string(),
        stats.start.to_string(),
        stats.end.to_string(),
        seg_name.to_string(),
        seg_strand.to_string(),
        meth_calls.to_string(),
        unmeth_calls.to_string(),
        no_calls.to_string(),
        methfrac,
        readcount.to_string(),
        motifcount.to_string(),
        sigmeans,
        highmeth.to_string(),
        lowmeth.to_string(),
    ]
    .join("\t")
        + "\n"
}

#[derive(Clone, Debug)]
pub struct SegMethOptions {
    pub input: SegMethInput,
    pub mod_code: Option<char>,
    pub motif: Option<String>,
    pub motifsize: usize,
    pub meth_thresh: f32,
    pub can_thresh: f32,
    pub phase: SegMethPhase,
    pub class: SegmentClassOptions,
    pub audit: DensityAuditOptions,
    pub output_format: SegmentOutputFormat,
    pub genomic_windows: Option<u64>,
    pub summary: bool,
}

#[derive(Clone, Debug)]
pub struct SegmentJob {
    pub index: usize,
    pub segment: Segment,
}

struct SegmentWorkerContext {
    bam: Option<bam::IndexedReader>,
    fasta: Option<rust_htslib::faidx::Reader>,
    init_error: Option<String>,
}

impl SegmentWorkerContext {
    fn open(bam_path: &str, fasta_path: Option<&str>, opts: &SegMethOptions) -> Self {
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
            (Some(_), None) => None,
            (None, _) => None,
        };
        Self {
            bam,
            fasta,
            init_error: None,
        }
    }

    fn ensure_ready(&self) -> Result<()> {
        if let Some(err) = &self.init_error {
            bail!("{err}");
        }
        Ok(())
    }
}

struct SegmentAggregate {
    profiles: HashMap<Arc<str>, ReadSegmentProfile>,
    methylated_calls: u64,
    canonical_calls: u64,
    ambiguous_calls: u64,
    call_positions: HashSet<u64>,
    informative_positions: HashSet<u64>,
}

#[derive(Clone, Copy, Debug, Default)]
struct SegMethRuntimeCounters {
    segments_processed: u64,
    calls_emitted: u64,
    modified_calls: u64,
    canonical_calls: u64,
    ambiguous_calls: u64,
}

impl SegMethRuntimeCounters {
    fn add_stats(&mut self, stats: &SegmentStats) {
        self.segments_processed += 1;
        self.modified_calls += stats.methylated_calls;
        self.canonical_calls += stats.canonical_calls;
        self.ambiguous_calls += stats.ambiguous_calls;
        self.calls_emitted +=
            stats.methylated_calls + stats.canonical_calls + stats.ambiguous_calls;
    }

    fn merge(&mut self, other: Self) {
        self.segments_processed += other.segments_processed;
        self.calls_emitted += other.calls_emitted;
        self.modified_calls += other.modified_calls;
        self.canonical_calls += other.canonical_calls;
        self.ambiguous_calls += other.ambiguous_calls;
    }

    fn write_stderr(self, elapsed: std::time::Duration) {
        eprintln!(
            "segmeth summary: segments_processed={} calls_emitted={} modified_calls={} canonical_calls={} ambiguous_calls={} elapsed_seconds={:.3}",
            self.segments_processed,
            self.calls_emitted,
            self.modified_calls,
            self.canonical_calls,
            self.ambiguous_calls,
            elapsed.as_secs_f64()
        );
    }
}

pub fn parse_bed_segments(path: &str) -> Result<Vec<Segment>> {
    let file = File::open(path)?;
    let reader = BufReader::new(file);
    let mut out = Vec::new();
    for line in reader.lines() {
        let line = line?;
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let fields: Vec<&str> = line.split('\t').collect();
        if fields.len() < 3 {
            bail!("invalid BED line: {line}");
        }
        let chrom = Arc::<str>::from(fields[0].to_string());
        let start = fields[1].parse::<u64>()?;
        let end = fields[2].parse::<u64>()?;
        if end < start {
            bail!("invalid BED interval with end < start: {line}");
        }
        let name = fields.get(3).and_then(|v| {
            if *v == "." || v.is_empty() {
                None
            } else {
                Some(Arc::<str>::from((*v).to_string()))
            }
        });
        let strand = if fields.len() >= 6 {
            fields.get(5).and_then(|v| match *v {
                "+" => Some('+'),
                "-" => Some('-'),
                "." => Some('.'),
                _ => None,
            })
        } else {
            fields.get(4).and_then(|v| match *v {
                "+" => Some('+'),
                "-" => Some('-'),
                "." => Some('.'),
                _ => None,
            })
        };
        out.push(Segment {
            chrom,
            start,
            end,
            name,
            strand,
        });
    }
    Ok(out)
}

fn aggregate_segment_calls(
    opts: &SegMethOptions,
    calls: impl IntoIterator<Item = crate::calls::MethCall>,
) -> SegmentAggregate {
    let mut profiles: HashMap<Arc<str>, ReadSegmentProfile> = HashMap::new();
    let mut call_positions = HashSet::new();
    let mut informative_positions = HashSet::new();

    for call in calls {
        if let Some(wanted) = opts.mod_code {
            if call.mod_code != wanted {
                continue;
            }
        }
        if !opts.phase.matches(call.hp) {
            continue;
        }
        let entry = profiles.entry(call.read_name.clone()).or_default();
        call_positions.insert(call.pos0);
        match call.state {
            MethState::Modified => {
                entry.methylated += 1;
                informative_positions.insert(call.pos0);
            }
            MethState::Canonical => {
                entry.canonical += 1;
                informative_positions.insert(call.pos0);
            }
            MethState::Ambiguous => entry.ambiguous += 1,
        }
    }

    let mut methylated_calls = 0u64;
    let mut canonical_calls = 0u64;
    let mut ambiguous_calls = 0u64;
    for profile in profiles.values() {
        methylated_calls += profile.methylated as u64;
        canonical_calls += profile.canonical as u64;
        ambiguous_calls += profile.ambiguous as u64;
    }

    SegmentAggregate {
        profiles,
        methylated_calls,
        canonical_calls,
        ambiguous_calls,
        call_positions,
        informative_positions,
    }
}

#[derive(Debug)]
struct BedMethylRow {
    chrom: String,
    pos0: u64,
    coverage: u64,
    methfrac: f64,
    mod_code: char,
}

fn parse_bedmethyl_row(line: &str) -> Result<BedMethylRow> {
    let fields: Vec<&str> = line.trim_end().split('\t').collect();
    if fields.len() < 11 {
        bail!("invalid bedMethyl line: {line}");
    }
    let chrom = fields[0].to_string();
    let pos0 = fields[1].parse::<u64>()?;
    let mod_code = fields[3].chars().next().unwrap_or('m');
    let coverage = fields[9].parse::<u64>()?;
    let methfrac = fields[10].parse::<f64>()? / 100.0;
    Ok(BedMethylRow {
        chrom,
        pos0,
        coverage,
        methfrac,
        mod_code,
    })
}

#[derive(Default)]
struct BedMethylSegmentAccum {
    profiles: HashMap<Arc<str>, ReadSegmentProfile>,
    call_positions: HashSet<u64>,
    informative_positions: HashSet<u64>,
    methylated_calls: u64,
    canonical_calls: u64,
    total_coverage: u64,
}

impl BedMethylSegmentAccum {
    fn add_row(&mut self, row: &BedMethylRow) {
        self.call_positions.insert(row.pos0);
        self.informative_positions.insert(row.pos0);
        // bedMethyl stores coverage and percent methylation, so counts and
        // read-profile classes here are reconstructed pseudo-read summaries.
        let meth_count = (row.coverage as f64 * row.methfrac).floor() as u64;
        let unmeth_count = row.coverage.saturating_sub(meth_count);
        self.total_coverage += row.coverage;
        self.methylated_calls += meth_count;
        self.canonical_calls += unmeth_count;
        let profile = self
            .profiles
            .entry(Arc::<str>::from(format!("{}:{}", row.chrom, row.pos0)))
            .or_default();
        profile.methylated = profile
            .methylated
            .saturating_add(meth_count.min(u32::MAX as u64) as u32);
        profile.canonical = profile
            .canonical
            .saturating_add(unmeth_count.min(u32::MAX as u64) as u32);
    }

    fn into_aggregate(self) -> (SegmentAggregate, u64) {
        (
            SegmentAggregate {
                profiles: self.profiles,
                methylated_calls: self.methylated_calls,
                canonical_calls: self.canonical_calls,
                ambiguous_calls: 0,
                call_positions: self.call_positions,
                informative_positions: self.informative_positions,
            },
            self.total_coverage,
        )
    }
}

fn build_bedmethyl_stats(
    segment: &Segment,
    opts: &SegMethOptions,
    fasta: Option<&rust_htslib::faidx::Reader>,
    accum: BedMethylSegmentAccum,
) -> Result<SegmentStats> {
    let (aggregate, total_coverage) = accum.into_aggregate();
    let mut stats = build_segment_stats(segment, opts, aggregate, fasta)?;
    stats.read_count = total_coverage;
    stats.informative_read_count = total_coverage;
    Ok(stats)
}

fn aggregate_bedmethyl_segment(
    segment: &Segment,
    opts: &SegMethOptions,
    fasta: Option<&rust_htslib::faidx::Reader>,
    bed: &mut tbx::Reader,
) -> Result<SegmentStats> {
    if opts.phase != SegMethPhase::All {
        bail!("--phase is not supported with --bedmethyl input");
    }
    let tid = bed.tid(segment.chrom.as_ref())?;
    bed.fetch(tid, segment.start, segment.end)?;

    let mut accum = BedMethylSegmentAccum::default();

    for record in bed.records() {
        let line = String::from_utf8(record?)?;
        let row = parse_bedmethyl_row(&line)?;
        if row.chrom != segment.chrom.as_ref() {
            continue;
        }
        if let Some(wanted) = opts.mod_code {
            if row.mod_code != wanted {
                continue;
            }
        }
        accum.add_row(&row);
    }

    build_bedmethyl_stats(segment, opts, fasta, accum)
}

fn aggregate_bedmethyl_stream_segment(
    segment: &Segment,
    opts: &SegMethOptions,
    fasta: Option<&rust_htslib::faidx::Reader>,
    bed_path: &str,
) -> Result<SegmentStats> {
    if opts.phase != SegMethPhase::All {
        bail!("--phase is not supported with --bedmethyl input");
    }
    let file = File::open(bed_path)?;
    let decoder = MultiGzDecoder::new(file);
    let reader = BufReader::new(decoder);
    let mut accum = BedMethylSegmentAccum::default();
    let mut in_chrom = false;

    for line in reader.lines() {
        let line = line?;
        if is_bedmethyl_meta_line(&line) {
            continue;
        }
        let row = parse_bedmethyl_row(&line)?;
        match row.chrom.as_str().cmp(segment.chrom.as_ref()) {
            std::cmp::Ordering::Less => continue,
            std::cmp::Ordering::Greater => {
                if in_chrom {
                    break;
                }
                continue;
            }
            std::cmp::Ordering::Equal => in_chrom = true,
        }
        if row.pos0 < segment.start {
            continue;
        }
        if row.pos0 >= segment.end {
            break;
        }
        if let Some(wanted) = opts.mod_code {
            if row.mod_code != wanted {
                continue;
            }
        }
        accum.add_row(&row);
    }

    build_bedmethyl_stats(segment, opts, fasta, accum)
}

fn is_bedmethyl_meta_line(line: &str) -> bool {
    let trimmed = line.trim();
    trimmed.is_empty()
        || trimmed.starts_with('#')
        || trimmed.starts_with("track ")
        || trimmed.starts_with("browser ")
}

fn aggregate_bedmethyl_stream_windows(
    jobs: &[SegmentJob],
    opts: &SegMethOptions,
    fasta: Option<&rust_htslib::faidx::Reader>,
    bed_path: &str,
    sample_prefix: &str,
    out: &mut BufWriter<File>,
) -> Result<SegMethRuntimeCounters> {
    if opts.phase != SegMethPhase::All {
        bail!("--phase is not supported with --bedmethyl input");
    }

    let mut chrom_rank: HashMap<Arc<str>, usize> = HashMap::new();
    for job in jobs {
        if !chrom_rank.contains_key(&job.segment.chrom) {
            chrom_rank.insert(job.segment.chrom.clone(), chrom_rank.len());
        }
    }

    let file = File::open(bed_path)?;
    let decoder = MultiGzDecoder::new(file);
    let reader = BufReader::new(decoder);
    let mut current = 0usize;
    let mut accum = BedMethylSegmentAccum::default();
    let mut counters = SegMethRuntimeCounters::default();

    for line in reader.lines() {
        let line = line?;
        if is_bedmethyl_meta_line(&line) {
            continue;
        }
        let row = parse_bedmethyl_row(&line)?;
        let Some(row_rank) = chrom_rank.get(row.chrom.as_str()).copied() else {
            continue;
        };

        while current < jobs.len() {
            let segment = &jobs[current].segment;
            let segment_rank = chrom_rank
                .get(&segment.chrom)
                .copied()
                .ok_or_else(|| anyhow::anyhow!("missing rank for {}", segment.chrom))?;
            let row_is_beyond_segment = segment_rank < row_rank
                || (segment_rank == row_rank
                    && segment.chrom.as_ref() == row.chrom.as_str()
                    && row.pos0 >= segment.end);
            if !row_is_beyond_segment {
                break;
            }

            let stats = build_bedmethyl_stats(segment, opts, fasta, std::mem::take(&mut accum))?;
            counters.add_stats(&stats);
            write_segment_stats(&stats, segment, sample_prefix, out, opts.output_format)?;
            current += 1;
        }

        if current >= jobs.len() {
            break;
        }

        let segment = &jobs[current].segment;
        let segment_rank = chrom_rank
            .get(&segment.chrom)
            .copied()
            .ok_or_else(|| anyhow::anyhow!("missing rank for {}", segment.chrom))?;
        if segment_rank > row_rank {
            bail!(
                "bedMethyl input is not sorted in genomic-window order near {}:{}",
                row.chrom,
                row.pos0
            );
        }
        if segment_rank == row_rank
            && segment.chrom.as_ref() == row.chrom.as_str()
            && row.pos0 < segment.start
        {
            bail!(
                "bedMethyl input is not position-sorted near {}:{}",
                row.chrom,
                row.pos0
            );
        }
        if segment.chrom.as_ref() == row.chrom.as_str()
            && row.pos0 >= segment.start
            && row.pos0 < segment.end
        {
            if let Some(wanted) = opts.mod_code {
                if row.mod_code != wanted {
                    continue;
                }
            }
            accum.add_row(&row);
        }
    }

    while current < jobs.len() {
        let segment = &jobs[current].segment;
        let stats = build_bedmethyl_stats(segment, opts, fasta, std::mem::take(&mut accum))?;
        counters.add_stats(&stats);
        write_segment_stats(&stats, segment, sample_prefix, out, opts.output_format)?;
        current += 1;
    }

    Ok(counters)
}

fn build_segment_stats(
    segment: &Segment,
    opts: &SegMethOptions,
    aggregate: SegmentAggregate,
    fasta: Option<&rust_htslib::faidx::Reader>,
) -> Result<SegmentStats> {
    let mut informative_read_count = 0u64;
    let mut highmeth_read_count = 0u64;
    let mut lowmeth_read_count = 0u64;
    let mut methylated_read_count = 0u64;
    let mut canonical_read_count = 0u64;
    let mut mixed_read_count = 0u64;
    let mut ambiguous_read_count = 0u64;
    let mut ambiguous_only_read_count = 0u64;
    let mut weak_read_count = 0u64;
    let mut compat_highmeth_read_count = 0u64;
    let mut compat_lowmeth_read_count = 0u64;

    for profile in aggregate.profiles.values() {
        let informative = profile.methylated + profile.canonical;
        if informative > 0 {
            informative_read_count += 1;
        }
        match classify_read_profile(profile, &opts.class) {
            SegmentReadClass::HighMeth => highmeth_read_count += 1,
            SegmentReadClass::LowMeth => lowmeth_read_count += 1,
            SegmentReadClass::Mixed => mixed_read_count += 1,
            SegmentReadClass::AmbiguousOnly => {
                ambiguous_only_read_count += 1;
                ambiguous_read_count += 1;
            }
            SegmentReadClass::WeakInformative => weak_read_count += 1,
        }

        if profile.methylated > profile.canonical && profile.methylated > 0 {
            methylated_read_count += 1;
        } else if profile.canonical > profile.methylated && profile.canonical > 0 {
            canonical_read_count += 1;
        }

        let compat_total = profile.methylated + profile.canonical + profile.ambiguous;
        if compat_total > 0 {
            let compat_fraction = profile.methylated as f64 / compat_total as f64;
            if compat_fraction >= opts.class.high_meth_fraction {
                compat_highmeth_read_count += 1;
            }
            if compat_fraction <= opts.class.low_meth_fraction {
                compat_lowmeth_read_count += 1;
            }
        }
    }

    let informative_calls = aggregate.methylated_calls + aggregate.canonical_calls;
    let methylation_fraction = if informative_calls == 0 {
        None
    } else {
        Some(aggregate.methylated_calls as f64 / informative_calls as f64)
    };

    let density = compute_density_audit(
        segment,
        fasta,
        opts,
        &aggregate.informative_positions,
        informative_calls,
        informative_read_count,
    )?;

    Ok(SegmentStats {
        chrom: segment.chrom.clone(),
        start: segment.start,
        end: segment.end,
        name: segment.name.clone(),
        mod_code: opts.mod_code.unwrap_or('m'),
        phase: opts.phase,
        methylated_calls: aggregate.methylated_calls,
        canonical_calls: aggregate.canonical_calls,
        ambiguous_calls: aggregate.ambiguous_calls,
        informative_calls,
        read_count: aggregate.profiles.len() as u64,
        informative_read_count,
        highmeth_read_count,
        lowmeth_read_count,
        weak_read_count,
        methylated_read_count,
        canonical_read_count,
        mixed_read_count,
        ambiguous_only_read_count,
        ambiguous_read_count,
        methylation_fraction,
        compat_motif_count: aggregate.call_positions.len() as u64,
        compat_highmeth_read_count,
        compat_lowmeth_read_count,
        motif_count: density.motif_count,
        called_motif_count: density.called_motif_count,
        called_motif_fraction: density.called_motif_fraction,
        passes_density_filter: density.passes_density_filter,
        density_filter_reason: density.density_filter_reason,
    })
}

pub fn summarize_segment_calls(
    segment: &Segment,
    opts: &SegMethOptions,
    calls: impl IntoIterator<Item = crate::calls::MethCall>,
) -> SegmentStats {
    let aggregate = aggregate_segment_calls(opts, calls);
    build_segment_stats(segment, opts, aggregate, None).expect("segment summary")
}

pub fn compute_density_audit(
    segment: &Segment,
    fasta: Option<&rust_htslib::faidx::Reader>,
    opts: &SegMethOptions,
    informative_positions: &HashSet<u64>,
    informative_calls: u64,
    informative_read_count: u64,
) -> Result<DensityAudit> {
    let motif_count = if let Some(motif) = opts.motif.as_deref() {
        if motif.is_empty() {
            0
        } else if let Some(rf) = fasta {
            let seq = if segment.end > segment.start {
                rf.fetch_seq_string(
                    &segment.chrom,
                    segment.start as usize,
                    segment.end as usize - 1,
                )?
            } else {
                String::new()
            };
            count_exact_motif_matches(&seq, motif)
        } else {
            0
        }
    } else {
        0
    };

    let called_motif_count = informative_positions.len() as u64;
    let called_motif_fraction = if motif_count == 0 {
        None
    } else {
        Some(called_motif_count as f64 / motif_count as f64)
    };

    let density = &opts.audit;
    let mut reason = DensityReason::Pass;
    let mut passes = true;
    let motif_dependent =
        density.min_motif_count.is_some() || density.min_called_motif_fraction.is_some();

    if motif_count == 0 && motif_dependent {
        reason = DensityReason::NoMotifs;
        passes = false;
    } else {
        if let Some(min_motif_count) = density.min_motif_count {
            if motif_count < min_motif_count {
                reason = DensityReason::LowMotifCount;
                passes = false;
            }
        }
        if passes {
            if let Some(min_calls) = density.min_informative_calls {
                if informative_calls < min_calls {
                    reason = DensityReason::LowInformativeCalls;
                    passes = false;
                }
            }
        }
        if passes {
            if let Some(min_reads) = density.min_informative_reads {
                if informative_read_count < min_reads {
                    reason = DensityReason::LowInformativeReads;
                    passes = false;
                }
            }
        }
        if passes {
            if let Some(min_fraction) = density.min_called_motif_fraction {
                match called_motif_fraction {
                    Some(v) if v < min_fraction => {
                        reason = DensityReason::LowCalledMotifFraction;
                        passes = false;
                    }
                    None if motif_count == 0 => {
                        reason = DensityReason::NoMotifs;
                        passes = false;
                    }
                    _ => {}
                }
            }
        }
    }

    Ok(DensityAudit {
        motif_count,
        called_motif_count,
        called_motif_fraction,
        passes_density_filter: passes,
        density_filter_reason: reason,
    })
}

fn count_exact_motif_matches(seq: &str, motif: &str) -> u64 {
    let seq = seq.as_bytes();
    let motif = motif.as_bytes();
    if motif.is_empty() || seq.len() < motif.len() {
        return 0;
    }
    let mut count = 0u64;
    for i in 0..=seq.len() - motif.len() {
        if &seq[i..i + motif.len()] == motif {
            count += 1;
        }
    }
    count
}

fn parse_region(region: &str) -> Result<Segment> {
    let (chrom, rest) = region
        .split_once(':')
        .ok_or_else(|| anyhow::anyhow!("invalid region, expected chrom:start-end: {region}"))?;
    let (start, end) = rest
        .split_once('-')
        .ok_or_else(|| anyhow::anyhow!("invalid region, expected chrom:start-end: {region}"))?;
    let start = start.parse::<u64>()?;
    let end = end.parse::<u64>()?;
    if end < start {
        bail!("invalid region with end < start: {region}");
    }
    Ok(Segment {
        chrom: Arc::from(chrom.to_string()),
        start,
        end,
        name: Some(Arc::from(region.to_string())),
        strand: Some('.'),
    })
}

fn process_segment_job(
    job: &SegmentJob,
    bam: &mut bam::IndexedReader,
    fasta: Option<&rust_htslib::faidx::Reader>,
    opts: &SegMethOptions,
) -> Result<(usize, SegmentStats)> {
    let mut reader = meth_call_reader_from_indexed_reader(
        bam,
        &job.segment.chrom,
        job.segment.start,
        job.segment.end,
        opts.motifsize,
        opts.meth_thresh,
        opts.can_thresh,
        opts.motif.as_deref(),
        fasta,
        false,
        false,
    )?;
    reader.set_region_filter_mode(RegionFilterMode::StrictCallWithinRegion);

    let mut calls = Vec::new();
    for item in reader {
        let call = item?;
        if let Some(wanted) = opts.mod_code {
            if call.mod_code != wanted {
                continue;
            }
        }
        if !opts.phase.matches(call.hp) {
            continue;
        }
        calls.push(call);
    }

    let aggregate = aggregate_segment_calls(opts, calls);
    let stats = build_segment_stats(&job.segment, opts, aggregate, fasta)?;
    Ok((job.index, stats))
}

fn write_segment_stats(
    stats: &SegmentStats,
    segment: &Segment,
    sample_prefix: &str,
    out: &mut BufWriter<File>,
    output_format: SegmentOutputFormat,
) -> Result<()> {
    match output_format {
        SegmentOutputFormat::Native => out.write_all(stats.to_tsv().as_bytes())?,
        SegmentOutputFormat::MethylartistCompat => {
            out.write_all(compat_row(stats, segment, sample_prefix).as_bytes())?
        }
    }
    Ok(())
}

pub fn run_segmeth(
    bam_path: &str,
    fasta: Option<&rust_htslib::faidx::Reader>,
    fasta_path: Option<&str>,
    bed_path: Option<&str>,
    pos: Option<&str>,
    out_path: &str,
    threads: usize,
    opts: SegMethOptions,
) -> Result<()> {
    let started = Instant::now();
    if threads == 0 {
        bail!("--threads must be >= 1");
    }
    if opts.motif.is_some() && fasta.is_none() {
        bail!("--ref is required when --motif is supplied");
    }
    if threads > 1 && opts.motif.is_some() && fasta_path.is_none() {
        bail!("parallel segmeth with motif filtering requires a FASTA path");
    }
    let mut out = BufWriter::new(File::create(out_path)?);
    let sample_prefix = compat_sample_prefix(bam_path, opts.phase);
    match opts.output_format {
        SegmentOutputFormat::Native => out.write_all(native_header().as_bytes())?,
        SegmentOutputFormat::MethylartistCompat => {
            out.write_all(compat_header(&sample_prefix).as_bytes())?
        }
    }

    let segments = if let Some(window_size) = opts.genomic_windows {
        if window_size == 0 {
            bail!("--genomic-windows must be > 0");
        }
        if let Some(fasta) = fasta {
            genome_windows_from_fasta(fasta, window_size)?
        } else {
            match opts.input {
                SegMethInput::Bam => genome_windows_from_bam(bam_path, window_size)?,
                SegMethInput::BedMethyl => {
                    bail!("--genomic-windows requires --ref or BAM input")
                }
            }
        }
    } else if let Some(pos) = pos {
        vec![parse_region(pos)?]
    } else {
        let bed_path = bed_path
            .ok_or_else(|| anyhow::anyhow!("--bed is required unless --genomic-windows is set"))?;
        parse_bed_segments(bed_path)?
    };

    let jobs: Vec<SegmentJob> = segments
        .into_iter()
        .enumerate()
        .map(|(index, segment)| SegmentJob { index, segment })
        .collect();

    let mut runtime = SegMethRuntimeCounters::default();

    match opts.input {
        SegMethInput::Bam if threads > 1 => {
            let pool = rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()?;
            let fasta_path = fasta_path.map(|p| p.to_string());
            let mut results = pool.install(|| {
                jobs.par_iter()
                    .map_init(
                        || SegmentWorkerContext::open(bam_path, fasta_path.as_deref(), &opts),
                        |ctx, job| {
                            ctx.ensure_ready()?;
                            let bam = ctx
                                .bam
                                .as_mut()
                                .ok_or_else(|| anyhow::anyhow!("worker BAM not available"))?;
                            let fasta_ref = ctx.fasta.as_ref();
                            process_segment_job(job, bam, fasta_ref, &opts)
                        },
                    )
                    .collect::<Result<Vec<_>>>()
            })?;
            results.sort_by_key(|(index, _)| *index);
            for (index, stats) in results {
                let segment = &jobs[index].segment;
                runtime.add_stats(&stats);
                write_segment_stats(
                    &stats,
                    segment,
                    &sample_prefix,
                    &mut out,
                    opts.output_format,
                )?;
            }
        }
        SegMethInput::Bam => {
            let mut bam = bam::IndexedReader::from_path(bam_path)?;
            let mut results = Vec::with_capacity(jobs.len());
            for job in &jobs {
                let (index, stats) = process_segment_job(job, &mut bam, fasta, &opts)?;
                results.push((index, stats));
            }
            for (index, stats) in results {
                let segment = &jobs[index].segment;
                runtime.add_stats(&stats);
                write_segment_stats(
                    &stats,
                    segment,
                    &sample_prefix,
                    &mut out,
                    opts.output_format,
                )?;
            }
        }
        SegMethInput::BedMethyl => {
            if opts.genomic_windows.is_some() {
                runtime.merge(aggregate_bedmethyl_stream_windows(
                    &jobs,
                    &opts,
                    fasta,
                    bam_path,
                    &sample_prefix,
                    &mut out,
                )?);
            } else if pos.is_some() {
                for job in jobs {
                    let segment = &job.segment;
                    let stats =
                        aggregate_bedmethyl_stream_segment(&segment, &opts, fasta, bam_path)?;
                    runtime.add_stats(&stats);
                    write_segment_stats(
                        &stats,
                        segment,
                        &sample_prefix,
                        &mut out,
                        opts.output_format,
                    )?;
                }
            } else {
                let mut bed = tbx::Reader::from_path(bam_path)?;
                for job in jobs {
                    let segment = &job.segment;
                    let stats = aggregate_bedmethyl_segment(segment, &opts, fasta, &mut bed)?;
                    runtime.add_stats(&stats);
                    write_segment_stats(
                        &stats,
                        segment,
                        &sample_prefix,
                        &mut out,
                        opts.output_format,
                    )?;
                }
            }
        }
    }

    out.flush()?;
    if opts.summary {
        runtime.write_stderr(started.elapsed());
    }
    Ok(())
}

fn genome_windows_from_fasta(
    fasta: &rust_htslib::faidx::Reader,
    window_size: u64,
) -> Result<Vec<Segment>> {
    let mut segments = Vec::new();
    for i in 0..fasta.n_seqs() {
        let chrom = fasta.seq_name(i as i32)?;
        let len = fasta.fetch_seq_len(&chrom);
        let mut start = 0u64;
        while start < len {
            let end = (start + window_size).min(len);
            segments.push(Segment {
                chrom: Arc::from(chrom.clone()),
                start,
                end,
                name: Some(Arc::from(format!("{chrom}:{start}-{end}"))),
                strand: Some('.'),
            });
            start = end;
        }
    }
    Ok(segments)
}

fn genome_windows_from_bam(bam_path: &str, window_size: u64) -> Result<Vec<Segment>> {
    let bam = bam::IndexedReader::from_path(bam_path)?;
    let header = bam.header().to_owned();
    let mut segments = Vec::new();
    for tid in 0..header.target_count() {
        let chrom = String::from_utf8(header.tid2name(tid).to_vec())?;
        let len = header
            .target_len(tid)
            .ok_or_else(|| anyhow::anyhow!("missing target length for {chrom}"))?;
        let mut start = 0u64;
        while start < len {
            let end = (start + window_size).min(len);
            segments.push(Segment {
                chrom: Arc::from(chrom.clone()),
                start,
                end,
                name: Some(Arc::from(format!("{chrom}:{start}-{end}"))),
                strand: Some('.'),
            });
            start = end;
        }
    }
    Ok(segments)
}
