use anyhow::Result;
use clap::{Parser, Subcommand, ValueEnum};

mod dmr;
mod dmr_merge;
mod dmr_plots;
mod export_rsnap;
mod plots;

#[derive(Clone, Copy, Debug, PartialEq, Eq, ValueEnum)]
enum OutputFormat {
    Native,
    Methylartist,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, ValueEnum)]
enum SegMethPhaseArg {
    All,
    Hp1,
    Hp2,
    Unphased,
}

impl From<SegMethPhaseArg> for methylartist_core::aggregate::segment::SegMethPhase {
    fn from(value: SegMethPhaseArg) -> Self {
        match value {
            SegMethPhaseArg::All => Self::All,
            SegMethPhaseArg::Hp1 => Self::Hp1,
            SegMethPhaseArg::Hp2 => Self::Hp2,
            SegMethPhaseArg::Unphased => Self::Unphased,
        }
    }
}

#[derive(Parser)]
struct Cli {
    #[command(subcommand)]
    cmd: Cmd,
}

#[derive(Subcommand)]
enum Cmd {
    DumpCalls {
        #[arg(long)]
        bam: String,
        #[arg(long)]
        chrom: String,
        #[arg(long)]
        start: u64,
        #[arg(long)]
        end: u64,
        #[arg(long, default_value_t = 2)]
        motifsize: usize,
        #[arg(long, default_value_t = 0.8)]
        meth_thresh: f32,
        #[arg(long, default_value_t = 0.8)]
        can_thresh: f32,
        #[arg(long)]
        motif: Option<String>,
        #[arg(long = "ref")]
        ref_fasta: Option<String>,
        #[arg(long)]
        read_names: Option<String>,
        #[arg(long, default_value_t = false)]
        hp: bool,
        #[arg(long, default_value_t = false)]
        primary_only: bool,
        #[arg(long, default_value_t = false)]
        strict_region: bool,
    },
    #[command(name = "wgmeth")]
    WgMeth {
        #[arg(long)]
        bam: String,
        #[arg(long)]
        ref_fasta: String,
        #[arg(long)]
        out_prefix: String,
        #[arg(long = "mod", default_value = "m")]
        mod_code: char,
        #[arg(long)]
        motif: Option<String>,
        #[arg(long, default_value_t = 2)]
        motifsize: usize,
        #[arg(long, default_value_t = 0.8)]
        meth_thresh: f32,
        #[arg(long, default_value_t = 0.8)]
        can_thresh: f32,
        #[arg(long, default_value_t = 1_000_000)]
        bin_size: u64,
        #[arg(long, default_value_t = 1)]
        threads: usize,
        #[arg(long, default_value_t = false)]
        summary: bool,
        #[arg(long, default_value = "dss")]
        format: String,
    },
    #[command(name = "segmeth")]
    SegMeth {
        #[arg(long)]
        bam: String,
        #[arg(long)]
        bed: Option<String>,
        #[arg(long)]
        pos: Option<String>,
        #[arg(long = "out")]
        out_path: String,
        #[arg(long, default_value_t = false)]
        bedmethyl: bool,
        #[arg(long = "ref")]
        ref_fasta: Option<String>,
        #[arg(long)]
        genomic_windows: Option<u64>,
        #[arg(long = "mod", default_value = "m")]
        mod_code: char,
        #[arg(long)]
        motif: Option<String>,
        #[arg(long, default_value_t = 2)]
        motifsize: usize,
        #[arg(long, default_value_t = 0.8)]
        meth_thresh: f32,
        #[arg(long, default_value_t = 0.8)]
        can_thresh: f32,
        #[arg(long, value_enum, default_value_t = SegMethPhaseArg::All)]
        phase: SegMethPhaseArg,
        #[arg(long, default_value_t = 0.8)]
        high_meth_fraction: f64,
        #[arg(long, default_value_t = 0.2)]
        low_meth_fraction: f64,
        #[arg(long, default_value_t = 1)]
        min_informative_calls_per_read: u32,
        #[arg(long)]
        min_motif_count: Option<u64>,
        #[arg(long)]
        min_informative_calls: Option<u64>,
        #[arg(long)]
        min_informative_reads: Option<u64>,
        #[arg(long)]
        min_called_motif_fraction: Option<f64>,
        #[arg(long, default_value_t = 1)]
        threads: usize,
        #[arg(long, default_value_t = false)]
        summary: bool,
        #[arg(long, value_enum, default_value_t = OutputFormat::Native)]
        output_format: OutputFormat,
    },
    #[command(name = "qc-plots")]
    QcPlots {
        #[arg(long)]
        segmeth: String,
        #[arg(long)]
        out_dir: String,
    },
    #[command(name = "dmr")]
    Dmr {
        #[arg(long = "case")]
        case_path: String,
        #[arg(long)]
        control: String,
        #[arg(long)]
        out: String,
        #[arg(long, default_value_t = 0.25)]
        min_abs_delta: f64,
        #[arg(long, default_value_t = 10)]
        min_informative_calls: u64,
        #[arg(long, default_value_t = 2)]
        min_informative_reads: u64,
        #[arg(long, default_value_t = false)]
        require_density_pass: bool,
        #[arg(long)]
        max_q_value: Option<f64>,
    },
    #[command(name = "dmr-merge")]
    DmrMerge {
        #[arg(long)]
        dmr: String,
        #[arg(long)]
        out: String,
        #[arg(long, default_value_t = 500)]
        max_gap: u64,
        #[arg(long, default_value_t = false)]
        require_pass: bool,
        #[arg(long, default_value_t = false)]
        same_direction_only: bool,
    },
    #[command(name = "dmr-plots")]
    DmrPlots {
        #[arg(long)]
        dmr: String,
        #[arg(long)]
        merged_dmr: Option<String>,
        #[arg(long)]
        out_dir: String,
    },
    #[command(name = "export-rsnap")]
    ExportRsnap {
        #[arg(long)]
        dmr: String,
        #[arg(long)]
        merged_dmr: Option<String>,
        #[arg(long)]
        out_prefix: String,
        #[arg(long, default_value_t = false)]
        passing_only: bool,
    },
}

fn main() -> Result<()> {
    let cli = Cli::parse();
    match cli.cmd {
        Cmd::DumpCalls {
            bam,
            chrom,
            start,
            end,
            motifsize,
            meth_thresh,
            can_thresh,
            motif,
            ref_fasta,
            read_names,
            hp,
            primary_only,
            strict_region,
        } => {
            let reads = read_names.map(|s| {
                if s.is_empty() {
                    std::collections::HashSet::<String>::new()
                } else {
                    s.split(',').map(|s| s.to_string()).collect()
                }
            });
            let motif = motif.map(|m| {
                if motifsize != 2 && motifsize != m.len() {
                    eprintln!(
                        "warning: overriding --motifsize {} with motif length {}",
                        motifsize,
                        m.len()
                    );
                }
                m
            });
            let motifsize = motif.as_ref().map(|m| m.len()).unwrap_or(motifsize);
            let ref_reader = match ref_fasta {
                Some(path) => Some(rust_htslib::faidx::Reader::from_path(path)?),
                None => None,
            };
            let mut reader = methylartist_core::bam::meth_iter::meth_call_reader(
                &bam,
                &chrom,
                start,
                end,
                motifsize,
                meth_thresh,
                can_thresh,
                motif.as_deref(),
                ref_reader.as_ref(),
                primary_only,
                hp,
            )?;
            print!(
                "read_name\tchrom\tpos0\tprob_mod\tstate\tmod_code\thp\tis_reverse\tis_primary\n"
            );
            if strict_region {
                reader.set_region_filter_mode(
                    methylartist_core::bam::meth_iter::RegionFilterMode::StrictCallWithinRegion,
                );
            }
            reader.set_reads(reads.as_ref());
            for item in reader {
                let call = item?;
                print!("{}", methylartist_core::calls::format_call(&call));
            }
        }
        Cmd::WgMeth {
            bam,
            ref_fasta,
            out_prefix,
            mod_code,
            motif,
            motifsize,
            meth_thresh,
            can_thresh,
            bin_size,
            threads,
            summary,
            format,
        } => {
            let fasta_path = ref_fasta.as_str();
            let fasta = rust_htslib::faidx::Reader::from_path(fasta_path)?;
            let motif = motif.map(|m| m.to_string());
            let motifsize = motif.as_ref().map(|m| m.len()).unwrap_or(motifsize);
            if format.is_empty() {
                anyhow::bail!("at least one output format is required");
            }
            let formats = format
                .split(',')
                .map(|f| match f {
                    "dss" => Ok(methylartist_core::aggregate::whole_genome::WgMethFormat::Dss),
                    "bedmethyl" => {
                        Ok(methylartist_core::aggregate::whole_genome::WgMethFormat::BedMethyl)
                    }
                    other => anyhow::bail!("unsupported format: {other}"),
                })
                .collect::<Result<Vec<_>, _>>()?;
            let opts = methylartist_core::aggregate::whole_genome::WgMethOptions {
                bin_size,
                region_filter:
                    methylartist_core::bam::meth_iter::RegionFilterMode::StrictCallWithinRegion,
                mod_code: Some(mod_code),
                motif,
                motifsize,
                meth_thresh,
                can_thresh,
                threads,
                summary,
            };
            methylartist_core::aggregate::whole_genome::run_wgmeth(
                &bam,
                Some(&fasta),
                Some(fasta_path),
                &out_prefix,
                &formats,
                opts,
            )?;
        }
        Cmd::SegMeth {
            bam,
            bed,
            pos,
            out_path,
            bedmethyl,
            ref_fasta,
            mod_code,
            motif,
            motifsize,
            meth_thresh,
            can_thresh,
            phase,
            high_meth_fraction,
            low_meth_fraction,
            min_informative_calls_per_read,
            min_motif_count,
            min_informative_calls,
            min_informative_reads,
            min_called_motif_fraction,
            genomic_windows,
            threads,
            summary,
            output_format,
        } => {
            let motif = motif.map(|m| m.to_string());
            let motifsize = motif.as_ref().map(|m| m.len()).unwrap_or(motifsize);
            let fasta_path = ref_fasta.as_deref();
            let fasta = match (fasta_path, motif.is_some()) {
                (Some(path), _) => Some(rust_htslib::faidx::Reader::from_path(path)?),
                (None, true) => anyhow::bail!("--ref is required when --motif is supplied"),
                (None, false) => None,
            };
            let opts = methylartist_core::aggregate::segment::SegMethOptions {
                input: if bedmethyl {
                    methylartist_core::aggregate::segment::SegMethInput::BedMethyl
                } else {
                    methylartist_core::aggregate::segment::SegMethInput::Bam
                },
                mod_code: Some(mod_code),
                motif,
                motifsize,
                meth_thresh,
                can_thresh,
                phase: phase.into(),
                class: methylartist_core::aggregate::segment::SegmentClassOptions {
                    high_meth_fraction,
                    low_meth_fraction,
                    min_informative_calls_per_read,
                },
                audit: methylartist_core::aggregate::segment::DensityAuditOptions {
                    min_motif_count,
                    min_informative_calls,
                    min_informative_reads,
                    min_called_motif_fraction,
                },
                output_format: match output_format {
                    OutputFormat::Native => {
                        methylartist_core::aggregate::segment::SegmentOutputFormat::Native
                    }
                    OutputFormat::Methylartist => {
                        methylartist_core::aggregate::segment::SegmentOutputFormat::MethylartistCompat
                    }
                },
                genomic_windows,
                summary,
            };
            methylartist_core::aggregate::segment::run_segmeth(
                &bam,
                fasta.as_ref(),
                fasta_path,
                bed.as_deref(),
                pos.as_deref(),
                &out_path,
                threads,
                opts,
            )?;
        }
        Cmd::QcPlots { segmeth, out_dir } => {
            plots::run_qc_plots(&segmeth, &out_dir)?;
        }
        Cmd::Dmr {
            case_path,
            control,
            out,
            min_abs_delta,
            min_informative_calls,
            min_informative_reads,
            require_density_pass,
            max_q_value,
        } => {
            dmr::run_dmr(
                &case_path,
                &control,
                &out,
                dmr::DmrOptions {
                    min_abs_delta,
                    min_informative_calls,
                    min_informative_reads,
                    require_density_pass,
                    max_q_value,
                },
            )?;
        }
        Cmd::DmrMerge {
            dmr,
            out,
            max_gap,
            require_pass,
            same_direction_only,
        } => {
            dmr_merge::run_dmr_merge(
                &dmr,
                &out,
                dmr_merge::DmrMergeOptions {
                    max_gap,
                    require_pass,
                    same_direction_only,
                },
            )?;
        }
        Cmd::DmrPlots {
            dmr,
            merged_dmr,
            out_dir,
        } => {
            dmr_plots::run_dmr_plots(&dmr, merged_dmr.as_deref(), &out_dir)?;
        }
        Cmd::ExportRsnap {
            dmr,
            merged_dmr,
            out_prefix,
            passing_only,
        } => {
            export_rsnap::run_export_rsnap(
                &dmr,
                merged_dmr.as_deref(),
                &out_prefix,
                export_rsnap::ExportRsnapOptions { passing_only },
            )?;
        }
    }
    Ok(())
}
