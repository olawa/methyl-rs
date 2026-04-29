use anyhow::{anyhow, bail, Context, Result};
use std::collections::HashMap;
use std::fs;
use std::io::{BufWriter, Write};

#[derive(Clone, Debug)]
pub struct DmrOptions {
    pub min_abs_delta: f64,
    pub min_informative_calls: u64,
    pub min_informative_reads: u64,
    pub require_density_pass: bool,
    pub max_q_value: Option<f64>,
}

#[derive(Clone, Debug, Hash, PartialEq, Eq)]
struct SegmentKey {
    chrom: String,
    start: u64,
    end: u64,
    mod_code: char,
}

#[derive(Clone, Debug)]
struct SegMethRow {
    key: SegmentKey,
    name: String,
    methylated_calls: u64,
    canonical_calls: u64,
    informative_calls: u64,
    informative_reads: u64,
    called_motif_fraction: Option<f64>,
    passes_density_filter: bool,
}

#[derive(Clone, Debug)]
struct DmrRow {
    case: SegMethRow,
    control: SegMethRow,
    case_methfrac: Option<f64>,
    control_methfrac: Option<f64>,
    delta_methfrac: Option<f64>,
    abs_delta_methfrac: Option<f64>,
    direction: &'static str,
    p_value: Option<f64>,
    q_value: Option<f64>,
    odds_ratio: Option<f64>,
    filter_reason: FilterReason,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum FilterReason {
    NoInformativeCalls,
    LowInformativeCalls,
    LowInformativeReads,
    DensityFail,
    LowAbsDelta,
    HighQValue,
    Pass,
}

impl FilterReason {
    fn as_str(self) -> &'static str {
        match self {
            FilterReason::NoInformativeCalls => "NO_INFORMATIVE_CALLS",
            FilterReason::LowInformativeCalls => "LOW_INFORMATIVE_CALLS",
            FilterReason::LowInformativeReads => "LOW_INFORMATIVE_READS",
            FilterReason::DensityFail => "DENSITY_FAIL",
            FilterReason::LowAbsDelta => "LOW_ABS_DELTA",
            FilterReason::HighQValue => "HIGH_Q_VALUE",
            FilterReason::Pass => "PASS",
        }
    }
}

pub fn run_dmr(
    case_path: &str,
    control_path: &str,
    out_path: &str,
    opts: DmrOptions,
) -> Result<()> {
    let case_rows = read_native_segmeth(case_path)?;
    let control_rows = read_native_segmeth(control_path)?;
    let mut control_by_key = HashMap::with_capacity(control_rows.len());
    for row in control_rows {
        if control_by_key.insert(row.key.clone(), row).is_some() {
            bail!("duplicate control segment key");
        }
    }

    let mut rows = Vec::with_capacity(case_rows.len());
    let mut fisher_cache = LnFactCache::new();
    let mut q_inputs = Vec::new();
    for case in case_rows {
        let control = control_by_key.get(&case.key).ok_or_else(|| {
            anyhow!(
                "missing control row for {}:{}-{} mod {}",
                case.key.chrom,
                case.key.start,
                case.key.end,
                case.key.mod_code
            )
        })?;
        let (case_methfrac, control_methfrac, delta_methfrac, abs_delta_methfrac, direction) =
            calculate_effects(&case, control);
        let (p_value, odds_ratio) = fisher_exact(
            case.methylated_calls,
            case.canonical_calls,
            control.methylated_calls,
            control.canonical_calls,
            &mut fisher_cache,
        );
        let row = DmrRow {
            case,
            control: control.clone(),
            case_methfrac,
            control_methfrac,
            delta_methfrac,
            abs_delta_methfrac,
            direction,
            p_value,
            q_value: None,
            odds_ratio,
            filter_reason: FilterReason::Pass,
        };
        if let Some(p) = row.p_value {
            q_inputs.push((rows.len(), p));
        }
        rows.push(row);
    }

    let q_values = bh_q_values(&q_inputs, rows.len());
    for (idx, q_value) in q_values {
        rows[idx].q_value = Some(q_value);
    }
    for row in &mut rows {
        row.filter_reason = filter_reason(row, &opts);
    }

    let file =
        fs::File::create(out_path).with_context(|| format!("creating DMR TSV {out_path}"))?;
    let mut out = BufWriter::new(file);
    writeln!(
        out,
        "seg_id\tchrom\tstart\tend\tname\tmod_code\tcase_methfrac\tcontrol_methfrac\tdelta_methfrac\tabs_delta_methfrac\tdirection\tcase_methylated_calls\tcase_canonical_calls\tcase_informative_calls\tcase_informative_reads\tcontrol_methylated_calls\tcontrol_canonical_calls\tcontrol_informative_calls\tcontrol_informative_reads\tcase_called_motif_fraction\tcontrol_called_motif_fraction\tp_value\tq_value\todds_ratio\tcase_passes_density_filter\tcontrol_passes_density_filter\tpasses_filters\tfilter_reason"
    )?;

    for row in &rows {
        write_dmr_row(&mut out, row)?;
    }
    out.flush()?;
    Ok(())
}

fn read_native_segmeth(path: &str) -> Result<Vec<SegMethRow>> {
    let text = fs::read_to_string(path).with_context(|| format!("reading segmeth TSV {path}"))?;
    let mut lines = text.lines();
    let header = lines
        .next()
        .ok_or_else(|| anyhow!("native segmeth TSV is empty: {path}"))?;
    let headers: Vec<&str> = header.split('\t').collect();
    let idx = |name: &str| -> Result<usize> {
        headers
            .iter()
            .position(|h| *h == name)
            .ok_or_else(|| anyhow!("native segmeth TSV is missing required column: {name}"))
    };

    let chrom = idx("chrom")?;
    let start = idx("start")?;
    let end = idx("end")?;
    let name = idx("name")?;
    let mod_code = idx("mod_code")?;
    let methylated_calls = idx("methylated_calls")?;
    let canonical_calls = idx("canonical_calls")?;
    let informative_calls = idx("informative_calls")?;
    let informative_reads = idx("informative_read_count")?;
    let called_motif_fraction = idx("called_motif_fraction")?;
    let passes_density_filter = idx("passes_density_filter")?;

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
        rows.push(SegMethRow {
            key: SegmentKey {
                chrom: get(chrom)?.to_string(),
                start: parse_u64(get(start)?, line_no, "start")?,
                end: parse_u64(get(end)?, line_no, "end")?,
                mod_code: mod_char,
            },
            name: get(name)?.to_string(),
            methylated_calls: parse_u64(get(methylated_calls)?, line_no, "methylated_calls")?,
            canonical_calls: parse_u64(get(canonical_calls)?, line_no, "canonical_calls")?,
            informative_calls: parse_u64(get(informative_calls)?, line_no, "informative_calls")?,
            informative_reads: parse_u64(
                get(informative_reads)?,
                line_no,
                "informative_read_count",
            )?,
            called_motif_fraction: parse_optional_f64(get(called_motif_fraction)?),
            passes_density_filter: parse_bool(get(passes_density_filter)?, line_no)?,
        });
    }
    Ok(rows)
}

fn write_dmr_row(out: &mut BufWriter<fs::File>, row: &DmrRow) -> Result<()> {
    let passes = row.filter_reason == FilterReason::Pass;
    let seg_id = format!(
        "{}:{}-{}",
        row.case.key.chrom, row.case.key.start, row.case.key.end
    );
    writeln!(
        out,
        "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
        seg_id,
        row.case.key.chrom,
        row.case.key.start,
        row.case.key.end,
        row.case.name,
        row.case.key.mod_code,
        format_optional(row.case_methfrac),
        format_optional(row.control_methfrac),
        format_optional(row.delta_methfrac),
        format_optional(row.abs_delta_methfrac),
        row.direction,
        row.case.methylated_calls,
        row.case.canonical_calls,
        row.case.informative_calls,
        row.case.informative_reads,
        row.control.methylated_calls,
        row.control.canonical_calls,
        row.control.informative_calls,
        row.control.informative_reads,
        format_optional(row.case.called_motif_fraction),
        format_optional(row.control.called_motif_fraction),
        format_stat(row.p_value),
        format_stat(row.q_value),
        format_odds_ratio(row.odds_ratio),
        row.case.passes_density_filter,
        row.control.passes_density_filter,
        passes,
        row.filter_reason.as_str()
    )?;
    Ok(())
}

fn filter_reason(row: &DmrRow, opts: &DmrOptions) -> FilterReason {
    if row.case.informative_calls == 0 || row.control.informative_calls == 0 {
        return FilterReason::NoInformativeCalls;
    }
    if row.case.informative_calls < opts.min_informative_calls
        || row.control.informative_calls < opts.min_informative_calls
    {
        return FilterReason::LowInformativeCalls;
    }
    if row.case.informative_reads < opts.min_informative_reads
        || row.control.informative_reads < opts.min_informative_reads
    {
        return FilterReason::LowInformativeReads;
    }
    if opts.require_density_pass
        && (!row.case.passes_density_filter || !row.control.passes_density_filter)
    {
        return FilterReason::DensityFail;
    }
    if !matches!(row.abs_delta_methfrac, Some(delta) if delta >= opts.min_abs_delta) {
        return FilterReason::LowAbsDelta;
    }
    if let Some(max_q) = opts.max_q_value {
        if !matches!(row.q_value, Some(q) if q <= max_q) {
            return FilterReason::HighQValue;
        }
    }
    FilterReason::Pass
}

fn calculate_effects(
    case: &SegMethRow,
    control: &SegMethRow,
) -> (
    Option<f64>,
    Option<f64>,
    Option<f64>,
    Option<f64>,
    &'static str,
) {
    let case_methfrac = methfrac(case);
    let control_methfrac = methfrac(control);
    match (case_methfrac, control_methfrac) {
        (Some(case), Some(control)) => {
            let delta = case - control;
            let direction = if delta > 0.0 {
                "hyper"
            } else if delta < 0.0 {
                "hypo"
            } else {
                "none"
            };
            (
                Some(case),
                Some(control),
                Some(delta),
                Some(delta.abs()),
                direction,
            )
        }
        _ => (case_methfrac, control_methfrac, None, None, "none"),
    }
}

fn methfrac(row: &SegMethRow) -> Option<f64> {
    if row.informative_calls == 0 {
        None
    } else {
        Some(row.methylated_calls as f64 / row.informative_calls as f64)
    }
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
        other => bail!("line {line_no}: invalid boolean in passes_density_filter: {other}"),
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

fn format_stat(value: Option<f64>) -> String {
    match value {
        Some(v) if v.is_finite() => format!("{v:.12e}"),
        Some(v) => v.to_string(),
        None => "NA".to_string(),
    }
}

fn format_odds_ratio(value: Option<f64>) -> String {
    match value {
        Some(v) if v.is_finite() => format!("{v:.12e}"),
        Some(v) => v.to_string(),
        None => "NA".to_string(),
    }
}

#[derive(Clone, Debug, Default)]
struct LnFactCache {
    values: Vec<f64>,
}

impl LnFactCache {
    fn new() -> Self {
        Self { values: vec![0.0] }
    }

    fn ensure(&mut self, n: usize) {
        if self.values.len() > n {
            return;
        }
        let mut current = self.values.len();
        while current <= n {
            let next = self.values[current - 1] + (current as f64).ln();
            self.values.push(next);
            current += 1;
        }
    }

    fn ln_fact(&mut self, n: usize) -> f64 {
        self.ensure(n);
        self.values[n]
    }

    fn ln_choose(&mut self, n: usize, k: usize) -> f64 {
        if k > n {
            f64::NEG_INFINITY
        } else {
            self.ln_fact(n) - self.ln_fact(k) - self.ln_fact(n - k)
        }
    }
}

fn fisher_exact(
    case_methylated: u64,
    case_canonical: u64,
    control_methylated: u64,
    control_canonical: u64,
    cache: &mut LnFactCache,
) -> (Option<f64>, Option<f64>) {
    let a = case_methylated as usize;
    let b = case_canonical as usize;
    let c = control_methylated as usize;
    let d = control_canonical as usize;
    let row1 = a + b;
    let row2 = c + d;
    let col1 = a + c;
    let col2 = b + d;
    let total = row1 + row2;

    if row1 == 0 || row2 == 0 {
        return (None, None);
    }

    let min_x = row1.saturating_sub(col2);
    let max_x = row1.min(col1);
    let obs_logp = hypergeom_log_prob(a, row1, col1, total, cache);
    let mut p_value = 0.0_f64;
    for x in min_x..=max_x {
        let logp = hypergeom_log_prob(x, row1, col1, total, cache);
        if logp <= obs_logp + 1e-12 {
            p_value += (logp).exp();
        }
    }
    if !p_value.is_finite() {
        p_value = 1.0;
    }
    p_value = p_value.min(1.0);

    let odds_ratio = if b == 0 && c == 0 {
        Some(f64::INFINITY)
    } else if a == 0 && d == 0 {
        Some(0.0)
    } else if b == 0 || c == 0 {
        Some(f64::INFINITY)
    } else {
        Some((a as f64 * d as f64) / (b as f64 * c as f64))
    };

    (Some(p_value), odds_ratio)
}

fn hypergeom_log_prob(
    x: usize,
    row1: usize,
    col1: usize,
    total: usize,
    cache: &mut LnFactCache,
) -> f64 {
    let col2 = total - col1;
    let x2 = row1 - x;
    cache.ln_choose(col1, x) + cache.ln_choose(col2, x2) - cache.ln_choose(total, row1)
}

fn bh_q_values(valid_pvalues: &[(usize, f64)], total_rows: usize) -> Vec<(usize, f64)> {
    if valid_pvalues.is_empty() {
        return Vec::new();
    }
    let mut ranked = valid_pvalues.to_vec();
    ranked.sort_by(|a, b| a.1.total_cmp(&b.1).then_with(|| a.0.cmp(&b.0)));
    let m = ranked.len() as f64;
    let mut q_by_index = vec![None; total_rows];
    let mut running_min = 1.0_f64;
    for (rank_from_zero, (idx, p)) in ranked.iter().enumerate().rev() {
        let rank = (rank_from_zero + 1) as f64;
        let q = (p * m / rank).min(1.0);
        running_min = running_min.min(q);
        q_by_index[*idx] = Some(running_min);
    }
    q_by_index
        .into_iter()
        .enumerate()
        .filter_map(|(idx, q)| q.map(|q| (idx, q)))
        .collect()
}
