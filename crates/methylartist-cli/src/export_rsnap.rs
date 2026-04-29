use anyhow::{anyhow, bail, Context, Result};
use std::fs;
use std::io::{BufWriter, Write};

#[derive(Clone, Debug)]
pub struct ExportRsnapOptions {
    pub passing_only: bool,
}

#[derive(Clone, Debug)]
struct DmrRow {
    seg_id: String,
    chrom: String,
    start: u64,
    end: u64,
    direction: String,
    delta_methfrac: Option<f64>,
    abs_delta_methfrac: Option<f64>,
    q_value: Option<f64>,
    passes_filters: bool,
}

#[allow(dead_code)]
#[derive(Clone, Debug)]
struct MergedRow {
    dmr_id: String,
    chrom: String,
    start: u64,
    end: u64,
    direction: String,
    weighted_delta_methfrac: Option<f64>,
    max_abs_delta_methfrac: Option<f64>,
    min_q_value: Option<f64>,
    passes_filters: bool,
}

pub fn run_export_rsnap(
    dmr_path: &str,
    merged_dmr_path: Option<&str>,
    out_prefix: &str,
    opts: ExportRsnapOptions,
) -> Result<()> {
    let dmr_rows = read_dmr_rows(dmr_path)?;
    write_candidate_bed(
        &dmr_rows,
        &format!("{out_prefix}.dmr.candidates.bed"),
        &opts,
    )?;
    write_candidate_bedgraph(
        &dmr_rows,
        &format!("{out_prefix}.dmr.delta.bedgraph"),
        &opts,
        |row| row.delta_methfrac,
    )?;
    write_candidate_bedgraph(
        &dmr_rows,
        &format!("{out_prefix}.dmr.neglog10q.bedgraph"),
        &opts,
        |row| row.q_value.map(neglog10_q),
    )?;

    if let Some(merged_path) = merged_dmr_path {
        let merged_rows = read_merged_rows(merged_path)?;
        write_merged_bed(&merged_rows, &format!("{out_prefix}.dmr.merged.bed"), &opts)?;
        write_merged_bedgraph(
            &merged_rows,
            &format!("{out_prefix}.dmr.merged_delta.bedgraph"),
            &opts,
        )?;
    }

    Ok(())
}

fn read_dmr_rows(path: &str) -> Result<Vec<DmrRow>> {
    let text = fs::read_to_string(path).with_context(|| format!("reading DMR TSV {path}"))?;
    let mut lines = text.lines();
    let header = lines
        .next()
        .ok_or_else(|| anyhow!("DMR TSV is empty: {path}"))?;
    let headers: Vec<&str> = header.split('\t').collect();
    let idx = |name: &str| -> Result<usize> {
        headers
            .iter()
            .position(|h| *h == name)
            .ok_or_else(|| anyhow!("DMR TSV is missing required column: {name}"))
    };
    let seg_id = idx("seg_id")?;
    let chrom = idx("chrom")?;
    let start = idx("start")?;
    let end = idx("end")?;
    let direction = idx("direction")?;
    let delta_methfrac = idx("delta_methfrac")?;
    let abs_delta_methfrac = idx("abs_delta_methfrac")?;
    let q_value = idx("q_value")?;
    let passes_filters = idx("passes_filters")?;

    let mut rows = Vec::new();
    for (line_idx, line) in lines.enumerate() {
        if line.trim().is_empty() {
            continue;
        }
        let line_no = line_idx + 2;
        let fields: Vec<&str> = line.split('\t').collect();
        let get = |i: usize| -> Result<&str> {
            fields
                .get(i)
                .copied()
                .ok_or_else(|| anyhow!("line {line_no} has too few columns"))
        };
        rows.push(DmrRow {
            seg_id: get(seg_id)?.to_string(),
            chrom: get(chrom)?.to_string(),
            start: parse_u64(get(start)?, line_no, "start")?,
            end: parse_u64(get(end)?, line_no, "end")?,
            direction: get(direction)?.to_string(),
            delta_methfrac: parse_optional_f64(get(delta_methfrac)?),
            abs_delta_methfrac: parse_optional_f64(get(abs_delta_methfrac)?),
            q_value: parse_optional_f64(get(q_value)?),
            passes_filters: parse_bool(get(passes_filters)?, line_no)?,
        });
    }
    Ok(rows)
}

fn read_merged_rows(path: &str) -> Result<Vec<MergedRow>> {
    let text =
        fs::read_to_string(path).with_context(|| format!("reading merged DMR TSV {path}"))?;
    let mut lines = text.lines();
    let header = lines
        .next()
        .ok_or_else(|| anyhow!("merged DMR TSV is empty: {path}"))?;
    let headers: Vec<&str> = header.split('\t').collect();
    let idx = |name: &str| -> Result<usize> {
        headers
            .iter()
            .position(|h| *h == name)
            .ok_or_else(|| anyhow!("merged DMR TSV is missing required column: {name}"))
    };
    let dmr_id = idx("dmr_id")?;
    let chrom = idx("chrom")?;
    let start = idx("start")?;
    let end = idx("end")?;
    let direction = idx("direction")?;
    let weighted_delta_methfrac = idx("weighted_delta_methfrac")?;
    let max_abs_delta_methfrac = idx("max_abs_delta_methfrac")?;
    let min_q_value = idx("min_q_value")?;
    let passes_filters = idx("passes_filters")?;

    let mut rows = Vec::new();
    for (line_idx, line) in lines.enumerate() {
        if line.trim().is_empty() {
            continue;
        }
        let line_no = line_idx + 2;
        let fields: Vec<&str> = line.split('\t').collect();
        let get = |i: usize| -> Result<&str> {
            fields
                .get(i)
                .copied()
                .ok_or_else(|| anyhow!("line {line_no} has too few columns"))
        };
        rows.push(MergedRow {
            dmr_id: get(dmr_id)?.to_string(),
            chrom: get(chrom)?.to_string(),
            start: parse_u64(get(start)?, line_no, "start")?,
            end: parse_u64(get(end)?, line_no, "end")?,
            direction: get(direction)?.to_string(),
            weighted_delta_methfrac: parse_optional_f64(get(weighted_delta_methfrac)?),
            max_abs_delta_methfrac: parse_optional_f64(get(max_abs_delta_methfrac)?),
            min_q_value: parse_optional_f64(get(min_q_value)?),
            passes_filters: parse_bool(get(passes_filters)?, line_no)?,
        });
    }
    Ok(rows)
}

fn write_candidate_bed(rows: &[DmrRow], path: &str, opts: &ExportRsnapOptions) -> Result<()> {
    let file = fs::File::create(path).with_context(|| format!("creating BED {path}"))?;
    let mut out = BufWriter::new(file);
    for row in rows {
        if opts.passing_only && !row.passes_filters {
            continue;
        }
        let score = score_from_abs_delta(row.abs_delta_methfrac);
        writeln!(
            out,
            "{}\t{}\t{}\t{}\t{}\t.",
            row.chrom,
            row.start,
            row.end,
            candidate_name(row),
            score
        )?;
    }
    out.flush()?;
    Ok(())
}

fn write_candidate_bedgraph<F>(
    rows: &[DmrRow],
    path: &str,
    opts: &ExportRsnapOptions,
    value: F,
) -> Result<()>
where
    F: Fn(&DmrRow) -> Option<f64>,
{
    let file = fs::File::create(path).with_context(|| format!("creating bedGraph {path}"))?;
    let mut out = BufWriter::new(file);
    for row in rows {
        if opts.passing_only && !row.passes_filters {
            continue;
        }
        if let Some(v) = value(row) {
            let v = if v.abs() < 1e-12 { 0.0 } else { v };
            writeln!(out, "{}\t{}\t{}\t{}", row.chrom, row.start, row.end, v)?;
        }
    }
    out.flush()?;
    Ok(())
}

fn write_merged_bed(rows: &[MergedRow], path: &str, opts: &ExportRsnapOptions) -> Result<()> {
    let file = fs::File::create(path).with_context(|| format!("creating BED {path}"))?;
    let mut out = BufWriter::new(file);
    for row in rows {
        if opts.passing_only && !row.passes_filters {
            continue;
        }
        let score = score_from_abs_delta(row.max_abs_delta_methfrac);
        writeln!(
            out,
            "{}\t{}\t{}\t{}\t{}\t.",
            row.chrom, row.start, row.end, row.dmr_id, score
        )?;
    }
    out.flush()?;
    Ok(())
}

fn write_merged_bedgraph(rows: &[MergedRow], path: &str, opts: &ExportRsnapOptions) -> Result<()> {
    let file = fs::File::create(path).with_context(|| format!("creating bedGraph {path}"))?;
    let mut out = BufWriter::new(file);
    for row in rows {
        if opts.passing_only && !row.passes_filters {
            continue;
        }
        if let Some(v) = row.weighted_delta_methfrac {
            writeln!(out, "{}\t{}\t{}\t{}", row.chrom, row.start, row.end, v)?;
        }
    }
    out.flush()?;
    Ok(())
}

fn candidate_name(row: &DmrRow) -> String {
    format!(
        "{}|{}|delta={}",
        row.seg_id,
        row.direction,
        format_optional(row.delta_methfrac)
    )
}

fn score_from_abs_delta(value: Option<f64>) -> u32 {
    let score = value
        .map(|v| (v.abs() * 1000.0).round() as i64)
        .unwrap_or(0)
        .clamp(0, 1000);
    score as u32
}

fn neglog10_q(q: f64) -> f64 {
    let q = if q <= 0.0 { 1e-300 } else { q };
    -q.log10()
}

fn parse_u64(value: &str, line_no: usize, column: &str) -> Result<u64> {
    value
        .parse::<u64>()
        .with_context(|| format!("line {line_no}: invalid integer in {column}: {value}"))
}

fn parse_bool(value: &str, line_no: usize) -> Result<bool> {
    match value {
        "true" => Ok(true),
        "false" => Ok(false),
        other => bail!("line {line_no}: invalid boolean in passes_filters: {other}"),
    }
}

fn parse_optional_f64(value: &str) -> Option<f64> {
    match value {
        "NA" | "NaN" | "" => None,
        other => other.parse::<f64>().ok().filter(|v| v.is_finite()),
    }
}

fn format_optional(value: Option<f64>) -> String {
    value
        .map(|v| format!("{v:.8}"))
        .unwrap_or_else(|| "NA".to_string())
}
