use anyhow::{anyhow, bail, Context, Result};
use kuva::backend::svg::SvgBackend;
use kuva::plot::{BarPlot, Histogram, ViolinPlot};
use kuva::render::layout::Layout;
use kuva::render::plots::Plot;
use kuva::render::render::render_multiple;
use std::collections::BTreeMap;
use std::fs;
use std::path::Path;

#[derive(Debug)]
struct SegMethRow {
    methylated_calls: u64,
    canonical_calls: u64,
    ambiguous_calls: u64,
    informative_calls: u64,
    highmeth_read_count: u64,
    lowmeth_read_count: u64,
    weak_read_count: u64,
    mixed_read_count: u64,
    ambiguous_only_read_count: u64,
    methylation_fraction: Option<f64>,
    called_motif_fraction: Option<f64>,
    passes_density_filter: bool,
    density_filter_reason: String,
}

#[derive(Debug)]
struct SegMethTable {
    rows: Vec<SegMethRow>,
}

#[derive(Debug, Default)]
struct QcSummary {
    segment_count: usize,
    methylated_calls: u64,
    canonical_calls: u64,
    ambiguous_calls: u64,
    informative_calls: u64,
    highmeth_read_count: u64,
    lowmeth_read_count: u64,
    mixed_read_count: u64,
    ambiguous_only_read_count: u64,
    weak_read_count: u64,
    density_pass_count: usize,
    density_fail_count: usize,
    density_reasons: BTreeMap<String, usize>,
    mean_segment_methylation_fraction: Option<f64>,
    median_segment_methylation_fraction: Option<f64>,
    weighted_global_methylation_fraction: Option<f64>,
    methylation_fraction_count: usize,
}

pub fn run_qc_plots(segmeth_path: &str, out_dir: &str) -> Result<()> {
    let table = read_native_segmeth(segmeth_path)?;
    fs::create_dir_all(out_dir).with_context(|| format!("creating output directory {out_dir}"))?;
    let out_dir = Path::new(out_dir);

    let summary = summarize(&table);
    write_summary(&summary, &out_dir.join("summary.tsv"))?;
    let methylation_fraction_title = format!(
        "Segment methylation fraction (mean={}, median={}, weighted_global={})",
        format_optional_summary(summary.mean_segment_methylation_fraction),
        format_optional_summary(summary.median_segment_methylation_fraction),
        format_optional_summary(summary.weighted_global_methylation_fraction),
    );
    write_fraction_histogram(
        &values(&table.rows, |row| row.methylation_fraction),
        &out_dir.join("methylation_fraction.svg"),
        &methylation_fraction_title,
        "methylation_fraction",
    )?;
    write_histogram(
        &table
            .rows
            .iter()
            .map(|row| row.informative_calls as f64)
            .collect::<Vec<_>>(),
        &out_dir.join("informative_calls.svg"),
        "Informative calls per segment",
        "informative_calls",
    )?;
    write_fraction_histogram(
        &values(&table.rows, |row| row.called_motif_fraction),
        &out_dir.join("called_motif_fraction.svg"),
        "Called motif fraction",
        "called_motif_fraction",
    )?;
    write_violin(
        vec![
            (
                "methylation_fraction".to_string(),
                values(&table.rows, |row| row.methylation_fraction),
            ),
            (
                "called_motif_fraction".to_string(),
                values(&table.rows, |row| row.called_motif_fraction),
            ),
        ],
        &out_dir.join("segmeth_fraction_violin.svg"),
        "Segmeth fraction distributions",
        "fraction",
    )?;
    write_bar(
        vec![
            ("highmeth".to_string(), summary.highmeth_read_count as f64),
            ("lowmeth".to_string(), summary.lowmeth_read_count as f64),
            ("mixed".to_string(), summary.mixed_read_count as f64),
            (
                "ambiguous_only".to_string(),
                summary.ambiguous_only_read_count as f64,
            ),
            ("weak".to_string(), summary.weak_read_count as f64),
        ],
        &out_dir.join("read_class_counts.svg"),
        "Read class counts",
        "reads",
    )?;
    write_bar(
        vec![
            ("PASS".to_string(), summary.density_pass_count as f64),
            ("FAIL".to_string(), summary.density_fail_count as f64),
        ],
        &out_dir.join("density_filter_counts.svg"),
        "Density filter counts",
        "segments",
    )?;

    Ok(())
}

fn read_native_segmeth(path: &str) -> Result<SegMethTable> {
    let text = fs::read_to_string(path).with_context(|| format!("reading segmeth TSV {path}"))?;
    let mut lines = text.lines();
    let header = lines
        .next()
        .ok_or_else(|| anyhow!("segmeth TSV is empty: {path}"))?;
    let headers: Vec<&str> = header.split('\t').collect();
    let idx = |name: &str| -> Result<usize> {
        headers
            .iter()
            .position(|h| *h == name)
            .ok_or_else(|| anyhow!("native segmeth TSV is missing required column: {name}"))
    };

    let methylated_calls = idx("methylated_calls")?;
    let canonical_calls = idx("canonical_calls")?;
    let ambiguous_calls = idx("ambiguous_calls")?;
    let informative_calls = idx("informative_calls")?;
    let highmeth_read_count = idx("highmeth_read_count")?;
    let lowmeth_read_count = idx("lowmeth_read_count")?;
    let weak_read_count = idx("weak_read_count")?;
    let mixed_read_count = idx("mixed_read_count")?;
    let ambiguous_only_read_count = idx("ambiguous_only_read_count")?;
    let methylation_fraction = idx("methylation_fraction")?;
    let called_motif_fraction = idx("called_motif_fraction")?;
    let passes_density_filter = idx("passes_density_filter")?;
    let density_filter_reason = idx("density_filter_reason")?;

    let mut rows = Vec::new();
    for (line_no, line) in lines.enumerate() {
        if line.trim().is_empty() {
            continue;
        }
        let fields: Vec<&str> = line.split('\t').collect();
        let get = |i: usize| -> Result<&str> {
            fields
                .get(i)
                .copied()
                .ok_or_else(|| anyhow!("line {} has too few columns", line_no + 2))
        };
        rows.push(SegMethRow {
            methylated_calls: parse_u64(get(methylated_calls)?, line_no + 2, "methylated_calls")?,
            canonical_calls: parse_u64(get(canonical_calls)?, line_no + 2, "canonical_calls")?,
            ambiguous_calls: parse_u64(get(ambiguous_calls)?, line_no + 2, "ambiguous_calls")?,
            informative_calls: parse_u64(
                get(informative_calls)?,
                line_no + 2,
                "informative_calls",
            )?,
            highmeth_read_count: parse_u64(
                get(highmeth_read_count)?,
                line_no + 2,
                "highmeth_read_count",
            )?,
            lowmeth_read_count: parse_u64(
                get(lowmeth_read_count)?,
                line_no + 2,
                "lowmeth_read_count",
            )?,
            weak_read_count: parse_u64(get(weak_read_count)?, line_no + 2, "weak_read_count")?,
            mixed_read_count: parse_u64(get(mixed_read_count)?, line_no + 2, "mixed_read_count")?,
            ambiguous_only_read_count: parse_u64(
                get(ambiguous_only_read_count)?,
                line_no + 2,
                "ambiguous_only_read_count",
            )?,
            methylation_fraction: parse_optional_f64(get(methylation_fraction)?),
            called_motif_fraction: parse_optional_f64(get(called_motif_fraction)?),
            passes_density_filter: parse_bool(get(passes_density_filter)?, line_no + 2)?,
            density_filter_reason: get(density_filter_reason)?.to_string(),
        });
    }

    Ok(SegMethTable { rows })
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

fn values(rows: &[SegMethRow], f: impl Fn(&SegMethRow) -> Option<f64>) -> Vec<f64> {
    rows.iter().filter_map(f).collect()
}

fn summarize(table: &SegMethTable) -> QcSummary {
    let mut summary = QcSummary {
        segment_count: table.rows.len(),
        ..QcSummary::default()
    };
    let mut methylation_fractions = Vec::new();
    for row in &table.rows {
        summary.methylated_calls += row.methylated_calls;
        summary.canonical_calls += row.canonical_calls;
        summary.ambiguous_calls += row.ambiguous_calls;
        summary.informative_calls += row.informative_calls;
        summary.highmeth_read_count += row.highmeth_read_count;
        summary.lowmeth_read_count += row.lowmeth_read_count;
        summary.mixed_read_count += row.mixed_read_count;
        summary.ambiguous_only_read_count += row.ambiguous_only_read_count;
        summary.weak_read_count += row.weak_read_count;
        if row.passes_density_filter {
            summary.density_pass_count += 1;
        } else {
            summary.density_fail_count += 1;
        }
        *summary
            .density_reasons
            .entry(row.density_filter_reason.clone())
            .or_insert(0) += 1;
        if let Some(value) = row.methylation_fraction {
            methylation_fractions.push(value);
        }
    }
    methylation_fractions.sort_by(|a, b| a.partial_cmp(b).unwrap());
    summary.methylation_fraction_count = methylation_fractions.len();
    if !methylation_fractions.is_empty() {
        summary.mean_segment_methylation_fraction =
            Some(methylation_fractions.iter().sum::<f64>() / methylation_fractions.len() as f64);
        let mid = methylation_fractions.len() / 2;
        summary.median_segment_methylation_fraction = if methylation_fractions.len() % 2 == 0 {
            Some((methylation_fractions[mid - 1] + methylation_fractions[mid]) / 2.0)
        } else {
            Some(methylation_fractions[mid])
        };
    }
    if summary.informative_calls > 0 {
        summary.weighted_global_methylation_fraction =
            Some(summary.methylated_calls as f64 / summary.informative_calls as f64);
    }
    summary
}

fn write_summary(summary: &QcSummary, path: &Path) -> Result<()> {
    let mut out = String::from("metric\tvalue\n");
    let mut push = |metric: &str, value: String| {
        out.push_str(metric);
        out.push('\t');
        out.push_str(&value);
        out.push('\n');
    };
    push("segment_count", summary.segment_count.to_string());
    push("methylated_calls", summary.methylated_calls.to_string());
    push("canonical_calls", summary.canonical_calls.to_string());
    push("ambiguous_calls", summary.ambiguous_calls.to_string());
    push("informative_calls", summary.informative_calls.to_string());
    push(
        "highmeth_read_count",
        summary.highmeth_read_count.to_string(),
    );
    push("lowmeth_read_count", summary.lowmeth_read_count.to_string());
    push("mixed_read_count", summary.mixed_read_count.to_string());
    push(
        "ambiguous_only_read_count",
        summary.ambiguous_only_read_count.to_string(),
    );
    push("weak_read_count", summary.weak_read_count.to_string());
    push("density_pass_count", summary.density_pass_count.to_string());
    push("density_fail_count", summary.density_fail_count.to_string());
    push(
        "methylation_fraction_count",
        summary.methylation_fraction_count.to_string(),
    );
    push(
        "mean_segment_methylation_fraction",
        format_optional_summary(summary.mean_segment_methylation_fraction),
    );
    push(
        "median_segment_methylation_fraction",
        format_optional_summary(summary.median_segment_methylation_fraction),
    );
    push(
        "weighted_global_methylation_fraction",
        format_optional_summary(summary.weighted_global_methylation_fraction),
    );
    for (reason, count) in &summary.density_reasons {
        push(&format!("density_reason_{reason}"), count.to_string());
    }
    fs::write(path, out).with_context(|| format!("writing {}", path.display()))
}

fn write_histogram(values: &[f64], path: &Path, title: &str, x_label: &str) -> Result<()> {
    let data = if values.is_empty() {
        vec![0.0]
    } else {
        values.to_vec()
    };
    let min = data.iter().copied().fold(f64::INFINITY, f64::min);
    let max = data.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let range = if min == max {
        (min - 0.5, max + 0.5)
    } else {
        (min, max)
    };
    let bins = data.len().clamp(5, 30);
    let plot = Histogram::new()
        .with_data(data)
        .with_bins(bins)
        .with_range(range)
        .with_color("steelblue");
    let plots = vec![Plot::Histogram(plot)];
    let layout = Layout::auto_from_plots(&plots)
        .with_width(900.0)
        .with_height(560.0)
        .with_title(title)
        .with_x_label(x_label)
        .with_y_label("segments");
    write_svg(plots, layout, path)
}

fn write_fraction_histogram(values: &[f64], path: &Path, title: &str, x_label: &str) -> Result<()> {
    let data = if values.is_empty() {
        vec![0.0]
    } else {
        values.to_vec()
    };
    let bins = data.len().clamp(5, 30);
    let plot = Histogram::new()
        .with_data(data)
        .with_bins(bins)
        .with_range((0.0, 1.0))
        .with_color("steelblue");
    let plots = vec![Plot::Histogram(plot)];
    let layout = Layout::auto_from_plots(&plots)
        .with_width(900.0)
        .with_height(560.0)
        .with_title(title)
        .with_x_label(x_label)
        .with_y_label("segments")
        .with_x_axis_min(0.0)
        .with_x_axis_max(1.0);
    write_svg(plots, layout, path)
}

fn write_bar(pairs: Vec<(String, f64)>, path: &Path, title: &str, y_label: &str) -> Result<()> {
    let plot = BarPlot::new().with_bars(pairs).with_color("steelblue");
    let plots = vec![Plot::Bar(plot)];
    let layout = Layout::auto_from_plots(&plots)
        .with_width(900.0)
        .with_height(560.0)
        .with_title(title)
        .with_y_label(y_label)
        .with_x_tick_rotate(-35.0);
    write_svg(plots, layout, path)
}

fn write_svg(plots: Vec<Plot>, layout: Layout, path: &Path) -> Result<()> {
    let scene = render_multiple(plots, layout);
    let svg = SvgBackend::new().render_scene(&scene);
    fs::write(path, svg).with_context(|| format!("writing {}", path.display()))
}

fn write_violin(
    groups: Vec<(String, Vec<f64>)>,
    path: &Path,
    title: &str,
    y_label: &str,
) -> Result<()> {
    let mut plot = ViolinPlot::new().with_width(28.0).with_color("steelblue");
    for (label, values) in groups {
        if !values.is_empty() {
            plot = plot.with_group(label, values);
        }
    }
    let plots = vec![Plot::Violin(plot)];
    let layout = Layout::auto_from_plots(&plots)
        .with_width(900.0)
        .with_height(560.0)
        .with_title(title)
        .with_y_label(y_label)
        .with_y_axis_min(0.0)
        .with_y_axis_max(1.0);
    write_svg(plots, layout, path)
}

fn format_optional_summary(value: Option<f64>) -> String {
    value
        .map(|v| format!("{v:.8}"))
        .unwrap_or_else(|| "NA".to_string())
}
