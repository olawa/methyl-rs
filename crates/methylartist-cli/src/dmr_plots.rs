use anyhow::{anyhow, bail, Context, Result};
use plotters::prelude::*;
use std::collections::BTreeMap;
use std::fs;
use std::path::Path;

#[derive(Debug, Clone)]
struct DmrRow {
    delta_methfrac: Option<f64>,
    abs_delta_methfrac: Option<f64>,
    q_value: Option<f64>,
    direction: String,
    passes_filters: bool,
    filter_reason: String,
}

#[derive(Debug, Clone)]
struct MergedRow {
    start: u64,
    end: u64,
    direction: String,
    n_segments: u64,
}

#[derive(Debug, Default)]
struct DmrSummary {
    rows_total: usize,
    rows_pass: usize,
    rows_fail: usize,
    hyper_pass: usize,
    hypo_pass: usize,
    none: usize,
    median_abs_delta: Option<f64>,
    min_q_value: Option<f64>,
    merged_regions: Option<usize>,
    merged_hyper: Option<usize>,
    merged_hypo: Option<usize>,
    median_merged_length: Option<f64>,
}

pub fn run_dmr_plots(dmr_path: &str, merged_dmr_path: Option<&str>, out_dir: &str) -> Result<()> {
    fs::create_dir_all(out_dir).with_context(|| format!("creating output directory {out_dir}"))?;
    let out_dir = Path::new(out_dir);

    let rows = read_dmr_rows(dmr_path)?;
    let merged_rows = match merged_dmr_path {
        Some(path) => Some(read_merged_rows(path)?),
        None => None,
    };

    let summary = summarize(&rows, merged_rows.as_ref());
    write_summary(&summary, &out_dir.join("dmr_summary.tsv"))?;
    write_counts(
        &direction_counts(&rows),
        &out_dir.join("direction_counts.tsv"),
    )?;
    write_counts(
        &filter_reason_counts(&rows),
        &out_dir.join("filter_reason_counts.tsv"),
    )?;

    write_histogram_png(
        &values_f64(&rows, |row| row.delta_methfrac),
        &out_dir.join("delta_methfrac.hist.png"),
        "DMR delta methylation fraction",
        "delta_methfrac",
        "regions",
        Some((-1.0, 1.0)),
    )?;
    write_histogram_png(
        &values_f64(&rows, |row| row.abs_delta_methfrac),
        &out_dir.join("abs_delta_methfrac.hist.png"),
        "Absolute DMR delta methylation fraction",
        "abs_delta_methfrac",
        "regions",
        Some((0.0, 1.0)),
    )?;
    write_volcano_png(&rows, &out_dir.join("dmr_volcano.png"), "DMR volcano")?;

    if let Some(merged_rows) = merged_rows.as_ref() {
        let lengths: Vec<f64> = merged_rows
            .iter()
            .map(|row| (row.end.saturating_sub(row.start)) as f64)
            .collect();
        let n_segments: Vec<f64> = merged_rows
            .iter()
            .map(|row| row.n_segments as f64)
            .collect();
        write_histogram_png(
            &lengths,
            &out_dir.join("merged_dmr_length.hist.png"),
            "Merged DMR lengths",
            "length",
            "merged regions",
            None,
        )?;
        write_histogram_png(
            &n_segments,
            &out_dir.join("merged_n_segments.hist.png"),
            "Merged DMR segment counts",
            "n_segments",
            "merged regions",
            None,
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
    let delta = idx("delta_methfrac")?;
    let abs_delta = idx("abs_delta_methfrac")?;
    let q_value = idx("q_value")?;
    let direction = idx("direction")?;
    let passes = idx("passes_filters")?;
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
        rows.push(DmrRow {
            delta_methfrac: parse_optional_f64(get(delta)?),
            abs_delta_methfrac: parse_optional_f64(get(abs_delta)?),
            q_value: parse_optional_f64(get(q_value)?),
            direction: get(direction)?.to_string(),
            passes_filters: parse_bool(get(passes)?, line_no)?,
            filter_reason: get(filter_reason)?.to_string(),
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
    let start = idx("start")?;
    let end = idx("end")?;
    let direction = idx("direction")?;
    let n_segments = idx("n_segments")?;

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
            start: parse_u64(get(start)?, line_no, "start")?,
            end: parse_u64(get(end)?, line_no, "end")?,
            direction: get(direction)?.to_string(),
            n_segments: parse_u64(get(n_segments)?, line_no, "n_segments")?,
        });
    }
    Ok(rows)
}

fn summarize(rows: &[DmrRow], merged: Option<&Vec<MergedRow>>) -> DmrSummary {
    let mut summary = DmrSummary {
        rows_total: rows.len(),
        ..Default::default()
    };
    let mut abs_deltas = Vec::new();
    let mut q_values = Vec::new();
    for row in rows {
        if row.direction == "none" {
            summary.none += 1;
        }
        if row.passes_filters {
            summary.rows_pass += 1;
            match row.direction.as_str() {
                "hyper" => summary.hyper_pass += 1,
                "hypo" => summary.hypo_pass += 1,
                _ => {}
            }
        } else {
            summary.rows_fail += 1;
        }
        if let Some(v) = row.abs_delta_methfrac {
            abs_deltas.push(v);
        }
        if let Some(v) = row.q_value {
            q_values.push(v);
        }
    }
    summary.median_abs_delta = median(&mut abs_deltas);
    summary.min_q_value = q_values.into_iter().reduce(f64::min);

    if let Some(merged_rows) = merged {
        summary.merged_regions = Some(merged_rows.len());
        summary.merged_hyper = Some(
            merged_rows
                .iter()
                .filter(|row| row.direction == "hyper")
                .count(),
        );
        summary.merged_hypo = Some(
            merged_rows
                .iter()
                .filter(|row| row.direction == "hypo")
                .count(),
        );
        let mut lengths: Vec<f64> = merged_rows
            .iter()
            .map(|row| (row.end.saturating_sub(row.start)) as f64)
            .collect();
        summary.median_merged_length = median(&mut lengths);
    }
    summary
}

fn direction_counts(rows: &[DmrRow]) -> BTreeMap<String, usize> {
    let mut counts = BTreeMap::new();
    for row in rows {
        *counts.entry(row.direction.clone()).or_insert(0) += 1;
    }
    counts
}

fn filter_reason_counts(rows: &[DmrRow]) -> BTreeMap<String, usize> {
    let mut counts = BTreeMap::new();
    for row in rows {
        *counts.entry(row.filter_reason.clone()).or_insert(0) += 1;
    }
    counts
}

fn write_summary(summary: &DmrSummary, path: &Path) -> Result<()> {
    let mut out = String::from("metric\tvalue\n");
    let mut push = |metric: &str, value: String| {
        out.push_str(metric);
        out.push('\t');
        out.push_str(&value);
        out.push('\n');
    };
    push("rows_total", summary.rows_total.to_string());
    push("rows_pass", summary.rows_pass.to_string());
    push("rows_fail", summary.rows_fail.to_string());
    push("hyper_pass", summary.hyper_pass.to_string());
    push("hypo_pass", summary.hypo_pass.to_string());
    push("none", summary.none.to_string());
    push(
        "median_abs_delta",
        format_optional(summary.median_abs_delta),
    );
    push("min_q_value", format_optional(summary.min_q_value));
    push(
        "merged_regions",
        summary
            .merged_regions
            .map(|v| v.to_string())
            .unwrap_or_else(|| "NA".to_string()),
    );
    push(
        "merged_hyper",
        summary
            .merged_hyper
            .map(|v| v.to_string())
            .unwrap_or_else(|| "NA".to_string()),
    );
    push(
        "merged_hypo",
        summary
            .merged_hypo
            .map(|v| v.to_string())
            .unwrap_or_else(|| "NA".to_string()),
    );
    push(
        "median_merged_length",
        format_optional(summary.median_merged_length),
    );
    fs::write(path, out).with_context(|| format!("writing {}", path.display()))
}

fn write_counts(counts: &BTreeMap<String, usize>, path: &Path) -> Result<()> {
    let mut out = String::from("category\tcount\n");
    for (category, count) in counts {
        out.push_str(category);
        out.push('\t');
        out.push_str(&count.to_string());
        out.push('\n');
    }
    fs::write(path, out).with_context(|| format!("writing {}", path.display()))
}

fn values_f64(rows: &[DmrRow], f: impl Fn(&DmrRow) -> Option<f64>) -> Vec<f64> {
    rows.iter().filter_map(f).collect()
}

fn write_histogram_png(
    values: &[f64],
    path: &Path,
    title: &str,
    x_label: &str,
    y_label: &str,
    range: Option<(f64, f64)>,
) -> Result<()> {
    let data = values.to_vec();
    let (min_x, max_x) = if let Some((min_x, max_x)) = range {
        (min_x, max_x)
    } else if data.is_empty() {
        (0.0, 1.0)
    } else {
        let min = data.iter().copied().fold(f64::INFINITY, f64::min);
        let max = data.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        if min == max {
            (min - 0.5, max + 0.5)
        } else {
            (min, max)
        }
    };
    let bins = if data.is_empty() {
        1
    } else {
        (data.len().clamp(5, 40)).min(60)
    };
    let counts = bin_counts(&data, min_x, max_x, bins);
    draw_histogram(path, title, x_label, y_label, min_x, max_x, &counts)
}

fn draw_histogram(
    path: &Path,
    title: &str,
    x_label: &str,
    y_label: &str,
    min_x: f64,
    max_x: f64,
    counts: &[u32],
) -> Result<()> {
    let root = BitMapBackend::new(path, (900, 560)).into_drawing_area();
    root.fill(&WHITE)?;
    let max_y = counts.iter().copied().max().unwrap_or(1).max(1);
    let mut chart = ChartBuilder::on(&root)
        .caption(title, ("sans-serif", 28))
        .margin(25)
        .x_label_area_size(40)
        .y_label_area_size(55)
        .build_cartesian_2d(min_x..max_x, 0u32..max_y)?;
    chart
        .configure_mesh()
        .x_desc(x_label)
        .y_desc(y_label)
        .draw()?;
    let bin_width = (max_x - min_x) / counts.len().max(1) as f64;
    chart.draw_series(counts.iter().enumerate().map(|(i, count)| {
        let x0 = min_x + i as f64 * bin_width;
        let x1 = if i + 1 == counts.len() {
            max_x
        } else {
            x0 + bin_width
        };
        Rectangle::new([(x0, 0), (x1, *count)], BLUE.mix(0.75).filled())
    }))?;
    root.present()?;
    Ok(())
}

fn draw_empty(path: &Path, title: &str) -> Result<()> {
    let root = BitMapBackend::new(path, (900, 560)).into_drawing_area();
    root.fill(&WHITE)?;
    root.draw(&Text::new(
        title,
        (40, 40),
        ("sans-serif", 28).into_font().color(&BLACK),
    ))?;
    root.draw(&Text::new(
        "No data",
        (40, 90),
        ("sans-serif", 20).into_font().color(&BLACK),
    ))?;
    root.present()?;
    Ok(())
}

fn bin_counts(values: &[f64], min_x: f64, max_x: f64, bins: usize) -> Vec<u32> {
    if bins == 0 {
        return Vec::new();
    }
    if values.is_empty() {
        return vec![0; bins];
    }
    let mut counts = vec![0u32; bins];
    let span = (max_x - min_x).max(f64::EPSILON);
    for value in values {
        let mut idx = (((*value - min_x) / span) * bins as f64).floor() as isize;
        if idx < 0 {
            idx = 0;
        }
        if idx as usize >= bins {
            idx = bins as isize - 1;
        }
        counts[idx as usize] += 1;
    }
    counts
}

fn write_volcano_png(rows: &[DmrRow], path: &Path, title: &str) -> Result<()> {
    let points: Vec<(f64, f64)> = rows
        .iter()
        .filter_map(|row| {
            let delta = row.delta_methfrac?;
            let q = row.q_value?;
            if !q.is_finite() || q.is_nan() {
                return None;
            }
            let clamped = q.max(1e-300);
            Some((delta, -clamped.log10()))
        })
        .collect();
    if points.is_empty() {
        return draw_empty(path, title);
    }
    let min_x = points.iter().map(|(x, _)| *x).fold(f64::INFINITY, f64::min);
    let max_x = points
        .iter()
        .map(|(x, _)| *x)
        .fold(f64::NEG_INFINITY, f64::max);
    let max_y = points
        .iter()
        .map(|(_, y)| *y)
        .fold(f64::NEG_INFINITY, f64::max)
        .max(1.0);
    let x_range = if min_x == max_x {
        (min_x - 0.5, max_x + 0.5)
    } else {
        (min_x, max_x)
    };
    let root = BitMapBackend::new(path, (900, 560)).into_drawing_area();
    root.fill(&WHITE)?;
    let mut chart = ChartBuilder::on(&root)
        .caption(title, ("sans-serif", 28))
        .margin(25)
        .x_label_area_size(45)
        .y_label_area_size(60)
        .build_cartesian_2d(x_range.0..x_range.1, 0f64..max_y)?;
    chart
        .configure_mesh()
        .x_desc("delta_methfrac")
        .y_desc("-log10(q_value)")
        .draw()?;
    chart.draw_series(
        points
            .iter()
            .map(|(x, y)| Circle::new((*x, *y), 3, RED.filled())),
    )?;
    root.present()?;
    Ok(())
}

fn median(values: &mut [f64]) -> Option<f64> {
    if values.is_empty() {
        return None;
    }
    values.sort_by(|a, b| a.total_cmp(b));
    let mid = values.len() / 2;
    if values.len() % 2 == 1 {
        Some(values[mid])
    } else {
        Some((values[mid - 1] + values[mid]) / 2.0)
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
