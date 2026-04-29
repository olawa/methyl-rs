use anyhow::Result;
use std::collections::HashMap;
use std::fs;
use std::process::Command;

const HEADER: &str = "chrom\tstart\tend\tname\tmod_code\tphase\tmethylated_calls\tcanonical_calls\tambiguous_calls\tinformative_calls\tread_count\tinformative_read_count\thighmeth_read_count\tlowmeth_read_count\tmixed_read_count\tambiguous_only_read_count\tweak_read_count\tmethylated_read_count\tcanonical_read_count\tambiguous_read_count\tmethylation_fraction\tmotif_count\tcalled_motif_count\tcalled_motif_fraction\tpasses_density_filter\tdensity_filter_reason";

#[derive(Clone)]
struct Row<'a> {
    chrom: &'a str,
    start: u64,
    end: u64,
    name: &'a str,
    mod_code: &'a str,
    methylated: u64,
    canonical: u64,
    informative_reads: u64,
    called_motif_fraction: &'a str,
    density_pass: bool,
}

fn row(r: Row<'_>) -> String {
    let informative = r.methylated + r.canonical;
    let methfrac = if informative == 0 {
        "NA".to_string()
    } else {
        format!("{:.8}", r.methylated as f64 / informative as f64)
    };
    format!(
        "{}\t{}\t{}\t{}\t{}\tall\t{}\t{}\t0\t{}\t{}\t{}\t0\t0\t0\t0\t0\t0\t0\t0\t{}\t0\t0\t{}\t{}\t{}",
        r.chrom,
        r.start,
        r.end,
        r.name,
        r.mod_code,
        r.methylated,
        r.canonical,
        informative,
        r.informative_reads,
        r.informative_reads,
        methfrac,
        r.called_motif_fraction,
        r.density_pass,
        if r.density_pass { "PASS" } else { "LOW_MOTIF_COUNT" }
    )
}

fn write_tsv(path: &std::path::Path, rows: &[String]) -> Result<()> {
    fs::write(path, format!("{}\n{}\n", HEADER, rows.join("\n")))?;
    Ok(())
}

fn run_dmr(
    case_path: &std::path::Path,
    control_path: &std::path::Path,
    out_path: &std::path::Path,
    extra: &[&str],
) -> Result<std::process::Output> {
    let exe = env!("CARGO_BIN_EXE_methylartist-cli");
    let mut cmd = Command::new(exe);
    cmd.args([
        "dmr",
        "--case",
        case_path.to_str().unwrap(),
        "--control",
        control_path.to_str().unwrap(),
        "--out",
        out_path.to_str().unwrap(),
    ])
    .args(extra);
    Ok(cmd.output()?)
}

fn read_rows(path: &std::path::Path) -> Result<Vec<HashMap<String, String>>> {
    let text = fs::read_to_string(path)?;
    let mut lines = text.lines();
    let header: Vec<String> = lines
        .next()
        .unwrap()
        .split('\t')
        .map(|s| s.to_string())
        .collect();
    Ok(lines
        .filter(|line| !line.is_empty())
        .map(|line| {
            header
                .iter()
                .cloned()
                .zip(line.split('\t').map(|s| s.to_string()))
                .collect()
        })
        .collect())
}

fn parse_f64_field(row: &HashMap<String, String>, key: &str) -> Option<f64> {
    match row.get(key).map(|s| s.as_str()) {
        Some("NA") | Some("NaN") | Some("") | None => None,
        Some(value) => value.parse::<f64>().ok(),
    }
}

fn base_case(methylated: u64, canonical: u64) -> Row<'static> {
    Row {
        chrom: "chr1",
        start: 0,
        end: 100,
        name: "seg1",
        mod_code: "m",
        methylated,
        canonical,
        informative_reads: 3,
        called_motif_fraction: "0.50000000",
        density_pass: true,
    }
}

fn base_control(methylated: u64, canonical: u64) -> Row<'static> {
    Row {
        name: "seg1_control",
        ..base_case(methylated, canonical)
    }
}

#[test]
fn dmr_hypermethylated_region_passes() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let case = dir.path().join("case.tsv");
    let control = dir.path().join("control.tsv");
    let out = dir.path().join("dmr.tsv");
    write_tsv(&case, &[row(base_case(8, 2))])?;
    write_tsv(&control, &[row(base_control(2, 8))])?;
    let output = run_dmr(
        &case,
        &control,
        &out,
        &["--min-abs-delta", "0.25", "--min-informative-calls", "10"],
    )?;
    assert!(output.status.success());
    let rows = read_rows(&out)?;
    assert_eq!(rows[0]["direction"], "hyper");
    assert_eq!(rows[0]["passes_filters"], "true");
    assert_eq!(rows[0]["filter_reason"], "PASS");
    assert!(parse_f64_field(&rows[0], "p_value").unwrap() < 1.0);
    assert!(parse_f64_field(&rows[0], "q_value").unwrap() <= 1.0);
    Ok(())
}

#[test]
fn dmr_hypomethylated_region_passes() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let case = dir.path().join("case.tsv");
    let control = dir.path().join("control.tsv");
    let out = dir.path().join("dmr.tsv");
    write_tsv(&case, &[row(base_case(2, 8))])?;
    write_tsv(&control, &[row(base_control(8, 2))])?;
    let output = run_dmr(
        &case,
        &control,
        &out,
        &["--min-abs-delta", "0.25", "--min-informative-calls", "10"],
    )?;
    assert!(output.status.success());
    let rows = read_rows(&out)?;
    assert_eq!(rows[0]["direction"], "hypo");
    assert_eq!(rows[0]["filter_reason"], "PASS");
    assert!(parse_f64_field(&rows[0], "odds_ratio").unwrap() > 0.0);
    Ok(())
}

#[test]
fn dmr_filter_reasons_cover_low_calls_reads_density_and_zero_calls() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let control = dir.path().join("control.tsv");
    let out = dir.path().join("dmr.tsv");
    write_tsv(&control, &[row(base_control(8, 2))])?;

    let case = dir.path().join("low_calls.tsv");
    write_tsv(&case, &[row(base_case(1, 1))])?;
    assert!(
        run_dmr(&case, &control, &out, &["--min-informative-calls", "10"])?
            .status
            .success()
    );
    assert_eq!(
        read_rows(&out)?[0]["filter_reason"],
        "LOW_INFORMATIVE_CALLS"
    );

    let case = dir.path().join("low_reads.tsv");
    write_tsv(
        &case,
        &[row(Row {
            informative_reads: 1,
            ..base_case(8, 2)
        })],
    )?;
    assert!(
        run_dmr(&case, &control, &out, &["--min-informative-reads", "2"])?
            .status
            .success()
    );
    assert_eq!(
        read_rows(&out)?[0]["filter_reason"],
        "LOW_INFORMATIVE_READS"
    );

    let case = dir.path().join("density.tsv");
    write_tsv(
        &case,
        &[row(Row {
            density_pass: false,
            ..base_case(8, 2)
        })],
    )?;
    assert!(run_dmr(&case, &control, &out, &["--require-density-pass"])?
        .status
        .success());
    assert_eq!(read_rows(&out)?[0]["filter_reason"], "DENSITY_FAIL");
    assert!(run_dmr(&case, &control, &out, &[])?.status.success());
    assert_ne!(read_rows(&out)?[0]["filter_reason"], "DENSITY_FAIL");

    let case = dir.path().join("zero.tsv");
    write_tsv(&case, &[row(base_case(0, 0))])?;
    assert!(run_dmr(&case, &control, &out, &[])?.status.success());
    let rows = read_rows(&out)?;
    assert_eq!(rows[0]["case_methfrac"], "NA");
    assert_eq!(rows[0]["p_value"], "NA");
    assert_eq!(rows[0]["q_value"], "NA");
    assert_eq!(rows[0]["odds_ratio"], "NA");
    assert_eq!(rows[0]["filter_reason"], "NO_INFORMATIVE_CALLS");
    Ok(())
}

#[test]
fn dmr_output_preserves_case_order() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let case = dir.path().join("case.tsv");
    let control = dir.path().join("control.tsv");
    let out = dir.path().join("dmr.tsv");
    let row_a = Row {
        chrom: "chr2",
        start: 200,
        end: 300,
        name: "second_genomic_first_case",
        ..base_case(8, 2)
    };
    let row_b = Row {
        chrom: "chr1",
        start: 0,
        end: 100,
        name: "first_genomic_second_case",
        ..base_case(8, 2)
    };
    write_tsv(&case, &[row(row_a.clone()), row(row_b.clone())])?;
    write_tsv(&control, &[row(row_b), row(row_a)])?;
    assert!(
        run_dmr(&case, &control, &out, &["--min-informative-calls", "10"])?
            .status
            .success()
    );
    let rows = read_rows(&out)?;
    assert_eq!(rows[0]["seg_id"], "chr2:200-300");
    assert_eq!(rows[1]["seg_id"], "chr1:0-100");
    Ok(())
}

#[test]
fn dmr_missing_control_row_errors() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let case = dir.path().join("case.tsv");
    let control = dir.path().join("control.tsv");
    let out = dir.path().join("dmr.tsv");
    write_tsv(&case, &[row(base_case(8, 2))])?;
    write_tsv(
        &control,
        &[row(Row {
            start: 100,
            end: 200,
            ..base_control(2, 8)
        })],
    )?;
    let output = run_dmr(&case, &control, &out, &[])?;
    assert!(!output.status.success());
    assert!(String::from_utf8_lossy(&output.stderr).contains("missing control row"));
    Ok(())
}

#[test]
fn dmr_parser_is_header_based() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let case = dir.path().join("case.tsv");
    let control = dir.path().join("control.tsv");
    let out = dir.path().join("dmr.tsv");
    let reordered_header = "passes_density_filter\tcalled_motif_fraction\tinformative_read_count\tinformative_calls\tcanonical_calls\tmethylated_calls\tmod_code\tname\tend\tstart\tchrom";
    let reordered_row = "true\t0.50000000\t3\t10\t2\t8\tm\tseg1\t100\t0\tchr1";
    fs::write(&case, format!("{reordered_header}\n{reordered_row}\n"))?;
    fs::write(
        &control,
        format!("{reordered_header}\ntrue\t0.50000000\t3\t10\t8\t2\tm\tseg1\t100\t0\tchr1\n"),
    )?;
    let output = run_dmr(&case, &control, &out, &["--min-informative-calls", "10"])?;
    assert!(output.status.success());
    assert_eq!(read_rows(&out)?[0]["filter_reason"], "PASS");
    Ok(())
}

#[test]
fn dmr_q_value_filter_is_optional() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let case = dir.path().join("case.tsv");
    let control = dir.path().join("control.tsv");
    let out = dir.path().join("dmr.tsv");
    write_tsv(
        &case,
        &[row(Row {
            methylated: 6,
            canonical: 4,
            informative_reads: 3,
            ..base_case(6, 4)
        })],
    )?;
    write_tsv(
        &control,
        &[row(Row {
            methylated: 4,
            canonical: 6,
            informative_reads: 3,
            ..base_control(4, 6)
        })],
    )?;
    assert!(run_dmr(&case, &control, &out, &["--min-abs-delta", "0.0"])?
        .status
        .success());
    assert_eq!(read_rows(&out)?[0]["filter_reason"], "PASS");

    assert!(run_dmr(
        &case,
        &control,
        &out,
        &["--min-abs-delta", "0.0", "--max-q-value", "0.5"],
    )?
    .status
    .success());
    assert_eq!(read_rows(&out)?[0]["filter_reason"], "HIGH_Q_VALUE");
    Ok(())
}

#[test]
fn dmr_missing_required_column_errors() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let case = dir.path().join("case.tsv");
    let control = dir.path().join("control.tsv");
    let out = dir.path().join("dmr.tsv");
    fs::write(
        &case,
        "chrom\tstart\tend\tname\tmod_code\tmethylated_calls\tcanonical_calls\tinformative_calls\tinformative_read_count\tpasses_density_filter\nchr1\t0\t100\tseg1\tm\t8\t2\t10\t3\ttrue\n",
    )?;
    write_tsv(&control, &[row(base_control(2, 8))])?;
    let output = run_dmr(&case, &control, &out, &[])?;
    assert!(!output.status.success());
    assert!(String::from_utf8_lossy(&output.stderr).contains("missing required column"));
    Ok(())
}
