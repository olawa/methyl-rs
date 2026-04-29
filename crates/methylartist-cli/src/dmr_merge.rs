use anyhow::{anyhow, bail, Context, Result};
use std::collections::BTreeSet;
use std::fs;
use std::io::{BufWriter, Write};

#[derive(Clone, Debug)]
pub struct DmrMergeOptions {
    pub max_gap: u64,
    pub require_pass: bool,
    pub same_direction_only: bool,
}

#[derive(Clone, Debug)]
struct DmrRow {
    chrom: String,
    start: u64,
    end: u64,
    mod_code: char,
    direction: String,
    delta_methfrac: Option<f64>,
    abs_delta_methfrac: Option<f64>,
    case_methylated_calls: u64,
    case_canonical_calls: u64,
    case_informative_calls: u64,
    control_methylated_calls: u64,
    control_canonical_calls: u64,
    control_informative_calls: u64,
    q_value: Option<f64>,
    passes_filters: bool,
    filter_reason: String,
    seg_id: String,
    index: usize,
}

#[derive(Clone, Debug)]
struct MergedBlock {
    chrom: String,
    start: u64,
    end: u64,
    mod_code: char,
    direction: String,
    rows: Vec<DmrRow>,
}

pub fn run_dmr_merge(dmr_path: &str, out_path: &str, opts: DmrMergeOptions) -> Result<()> {
    if opts.max_gap == u64::MAX {
        bail!("--max-gap is too large");
    }
    let mut rows = read_dmr_rows(dmr_path)?;
    rows.sort_by(|a, b| {
        a.chrom
            .cmp(&b.chrom)
            .then(a.start.cmp(&b.start))
            .then(a.end.cmp(&b.end))
            .then(a.mod_code.cmp(&b.mod_code))
            .then(a.index.cmp(&b.index))
    });

    let mut blocks = Vec::new();
    let mut current: Option<MergedBlock> = None;
    for row in rows {
        if opts.require_pass && !row.passes_filters {
            flush_block(&mut current, &mut blocks);
            continue;
        }

        if !is_mergeable(&row) {
            flush_block(&mut current, &mut blocks);
            blocks.push(MergedBlock {
                chrom: row.chrom.clone(),
                start: row.start,
                end: row.end,
                mod_code: row.mod_code,
                direction: row.direction.clone(),
                rows: vec![row],
            });
            continue;
        }

        let can_merge = current.as_ref().is_some_and(|block| {
            let gap = row.start.saturating_sub(block.end);
            block.chrom == row.chrom
                && block.mod_code == row.mod_code
                && gap <= opts.max_gap
                && (!opts.same_direction_only || block.direction == row.direction)
        });

        if can_merge {
            if let Some(block) = current.as_mut() {
                block.end = block.end.max(row.end);
                if block.direction != row.direction {
                    block.direction = "mixed".to_string();
                }
                block.rows.push(row);
            }
        } else {
            flush_block(&mut current, &mut blocks);
            current = Some(MergedBlock {
                chrom: row.chrom.clone(),
                start: row.start,
                end: row.end,
                mod_code: row.mod_code,
                direction: row.direction.clone(),
                rows: vec![row],
            });
        }
    }
    flush_block(&mut current, &mut blocks);

    let file = fs::File::create(out_path)
        .with_context(|| format!("creating merged DMR TSV {out_path}"))?;
    let mut out = BufWriter::new(file);
    writeln!(
        out,
        "dmr_id\tchrom\tstart\tend\tmod_code\tdirection\tn_segments\tsegment_ids\tmean_delta_methfrac\tweighted_delta_methfrac\tmax_abs_delta_methfrac\tcase_methylated_calls\tcase_canonical_calls\tcase_informative_calls\tcontrol_methylated_calls\tcontrol_canonical_calls\tcontrol_informative_calls\tmin_q_value\tpasses_filters\tfilter_reasons"
    )?;
    for block in &blocks {
        write_block(&mut out, block)?;
    }
    out.flush()?;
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

    let chrom = idx("chrom")?;
    let start = idx("start")?;
    let end = idx("end")?;
    let mod_code = idx("mod_code")?;
    let direction = idx("direction")?;
    let delta_methfrac = idx("delta_methfrac")?;
    let abs_delta_methfrac = idx("abs_delta_methfrac")?;
    let case_methylated_calls = idx("case_methylated_calls")?;
    let case_canonical_calls = idx("case_canonical_calls")?;
    let case_informative_calls = idx("case_informative_calls")?;
    let control_methylated_calls = idx("control_methylated_calls")?;
    let control_canonical_calls = idx("control_canonical_calls")?;
    let control_informative_calls = idx("control_informative_calls")?;
    let q_value = idx("q_value")?;
    let passes_filters = idx("passes_filters")?;
    let filter_reason = idx("filter_reason")?;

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
        let mod_value = get(mod_code)?;
        let mod_char = mod_value
            .chars()
            .next()
            .ok_or_else(|| anyhow!("line {line_no}: empty mod_code"))?;
        let chrom_value = get(chrom)?.to_string();
        let start_value = parse_u64(get(start)?, line_no, "start")?;
        let end_value = parse_u64(get(end)?, line_no, "end")?;
        rows.push(DmrRow {
            chrom: chrom_value.clone(),
            start: start_value,
            end: end_value,
            mod_code: mod_char,
            direction: parse_direction(get(direction)?, line_no)?,
            delta_methfrac: parse_optional_f64(get(delta_methfrac)?),
            abs_delta_methfrac: parse_optional_f64(get(abs_delta_methfrac)?),
            case_methylated_calls: parse_u64(
                get(case_methylated_calls)?,
                line_no,
                "case_methylated_calls",
            )?,
            case_canonical_calls: parse_u64(
                get(case_canonical_calls)?,
                line_no,
                "case_canonical_calls",
            )?,
            case_informative_calls: parse_u64(
                get(case_informative_calls)?,
                line_no,
                "case_informative_calls",
            )?,
            control_methylated_calls: parse_u64(
                get(control_methylated_calls)?,
                line_no,
                "control_methylated_calls",
            )?,
            control_canonical_calls: parse_u64(
                get(control_canonical_calls)?,
                line_no,
                "control_canonical_calls",
            )?,
            control_informative_calls: parse_u64(
                get(control_informative_calls)?,
                line_no,
                "control_informative_calls",
            )?,
            q_value: parse_optional_f64(get(q_value)?),
            passes_filters: parse_bool(get(passes_filters)?, line_no)?,
            filter_reason: get(filter_reason)?.to_string(),
            seg_id: format!("{}:{}-{}", chrom_value, start_value, end_value),
            index: rows.len(),
        });
    }
    Ok(rows)
}

fn flush_block(current: &mut Option<MergedBlock>, blocks: &mut Vec<MergedBlock>) {
    if let Some(block) = current.take() {
        blocks.push(block);
    }
}

fn write_block(out: &mut BufWriter<fs::File>, block: &MergedBlock) -> Result<()> {
    let row_count = block.rows.len();
    let seg_ids = block
        .rows
        .iter()
        .map(|row| row.seg_id.as_str())
        .collect::<Vec<_>>()
        .join(",");
    let mean_delta = mean_delta(&block.rows);
    let weighted_delta = weighted_delta(&block.rows);
    let max_abs_delta = max_abs_delta(&block.rows);
    let case_methylated_calls: u64 = block.rows.iter().map(|row| row.case_methylated_calls).sum();
    let case_canonical_calls: u64 = block.rows.iter().map(|row| row.case_canonical_calls).sum();
    let case_informative_calls: u64 = block
        .rows
        .iter()
        .map(|row| row.case_informative_calls)
        .sum();
    let control_methylated_calls: u64 = block
        .rows
        .iter()
        .map(|row| row.control_methylated_calls)
        .sum();
    let control_canonical_calls: u64 = block
        .rows
        .iter()
        .map(|row| row.control_canonical_calls)
        .sum();
    let control_informative_calls: u64 = block
        .rows
        .iter()
        .map(|row| row.control_informative_calls)
        .sum();
    let min_q_value = min_q_value(&block.rows);
    let passes_filters = block.rows.iter().all(|row| row.passes_filters);
    let filter_reasons = unique_reasons(&block.rows);
    let dmr_id = format!(
        "{}:{}-{}:{}",
        block.chrom, block.start, block.end, block.mod_code
    );
    writeln!(
        out,
        "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
        dmr_id,
        block.chrom,
        block.start,
        block.end,
        block.mod_code,
        block.direction,
        row_count,
        seg_ids,
        format_optional(mean_delta),
        format_optional(weighted_delta),
        format_optional(max_abs_delta),
        case_methylated_calls,
        case_canonical_calls,
        case_informative_calls,
        control_methylated_calls,
        control_canonical_calls,
        control_informative_calls,
        format_optional(min_q_value),
        passes_filters,
        filter_reasons
    )?;
    Ok(())
}

fn is_mergeable(row: &DmrRow) -> bool {
    row.direction != "none"
        && row.delta_methfrac.is_some()
        && row.abs_delta_methfrac.is_some()
        && row.case_informative_calls > 0
        && row.control_informative_calls > 0
}

fn mean_delta(rows: &[DmrRow]) -> Option<f64> {
    let mut sum = 0.0;
    let mut count = 0usize;
    for row in rows {
        if let Some(delta) = row.delta_methfrac {
            sum += delta;
            count += 1;
        }
    }
    if count == 0 {
        None
    } else {
        Some(sum / count as f64)
    }
}

fn weighted_delta(rows: &[DmrRow]) -> Option<f64> {
    let case_informative: u64 = rows.iter().map(|row| row.case_informative_calls).sum();
    let control_informative: u64 = rows.iter().map(|row| row.control_informative_calls).sum();
    if case_informative == 0 || control_informative == 0 {
        return None;
    }
    let case_methylated: u64 = rows.iter().map(|row| row.case_methylated_calls).sum();
    let control_methylated: u64 = rows.iter().map(|row| row.control_methylated_calls).sum();
    Some(
        case_methylated as f64 / case_informative as f64
            - control_methylated as f64 / control_informative as f64,
    )
}

fn max_abs_delta(rows: &[DmrRow]) -> Option<f64> {
    let mut max_value = None;
    for row in rows {
        if let Some(delta) = row.abs_delta_methfrac {
            max_value = Some(match max_value {
                Some(current) if current > delta => current,
                _ => delta,
            });
        }
    }
    max_value
}

fn min_q_value(rows: &[DmrRow]) -> Option<f64> {
    let mut best = None;
    for row in rows {
        if let Some(q) = row.q_value {
            best = Some(match best {
                Some(current) if current < q => current,
                _ => q,
            });
        }
    }
    best
}

fn unique_reasons(rows: &[DmrRow]) -> String {
    let mut reasons = BTreeSet::new();
    for row in rows {
        reasons.insert(row.filter_reason.as_str().to_string());
    }
    reasons.into_iter().collect::<Vec<_>>().join(";")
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

fn parse_direction(value: &str, line_no: usize) -> Result<String> {
    match value {
        "hyper" | "hypo" | "none" | "mixed" => Ok(value.to_string()),
        other => bail!("line {line_no}: invalid direction: {other}"),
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
