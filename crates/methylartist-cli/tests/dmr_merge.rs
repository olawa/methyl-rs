use anyhow::Result;
use std::collections::HashMap;
use std::fs;
use std::process::Command;

const HEADER: &str = "seg_id\tchrom\tstart\tend\tname\tmod_code\tcase_methfrac\tcontrol_methfrac\tdelta_methfrac\tabs_delta_methfrac\tdirection\tcase_methylated_calls\tcase_canonical_calls\tcase_informative_calls\tcase_informative_reads\tcontrol_methylated_calls\tcontrol_canonical_calls\tcontrol_informative_calls\tcontrol_informative_reads\tcase_called_motif_fraction\tcontrol_called_motif_fraction\tp_value\tq_value\todds_ratio\tcase_passes_density_filter\tcontrol_passes_density_filter\tpasses_filters\tfilter_reason";

fn dmr_row(
    chrom: &str,
    start: u64,
    end: u64,
    mod_code: &str,
    direction: &str,
    delta: Option<f64>,
    abs_delta: Option<f64>,
    case_counts: (u64, u64, u64),
    control_counts: (u64, u64, u64),
    q_value: Option<f64>,
    passes: bool,
    filter_reason: &str,
) -> String {
    let (case_meth, case_can, case_info) = case_counts;
    let (ctrl_meth, ctrl_can, ctrl_info) = control_counts;
    let case_frac = if case_info == 0 {
        "NA".to_string()
    } else {
        format!("{:.8}", case_meth as f64 / case_info as f64)
    };
    let ctrl_frac = if ctrl_info == 0 {
        "NA".to_string()
    } else {
        format!("{:.8}", ctrl_meth as f64 / ctrl_info as f64)
    };
    let p_value = if case_info == 0 || ctrl_info == 0 {
        "NA".to_string()
    } else {
        "1.000000000000e-03".to_string()
    };
    let q = q_value
        .map(|v| format!("{v:.12e}"))
        .unwrap_or_else(|| "NA".to_string());
    let odds_ratio = if case_info == 0 || ctrl_info == 0 {
        "NA".to_string()
    } else {
        "2.000000000000e+00".to_string()
    };
    let fields = vec![
        format!("{chrom}:{start}-{end}"),
        chrom.to_string(),
        start.to_string(),
        end.to_string(),
        "seg".to_string(),
        mod_code.to_string(),
        case_frac,
        ctrl_frac,
        delta
            .map(|v| format!("{v:.8}"))
            .unwrap_or_else(|| "NA".to_string()),
        abs_delta
            .map(|v| format!("{v:.8}"))
            .unwrap_or_else(|| "NA".to_string()),
        direction.to_string(),
        case_meth.to_string(),
        case_can.to_string(),
        case_info.to_string(),
        "3".to_string(),
        ctrl_meth.to_string(),
        ctrl_can.to_string(),
        ctrl_info.to_string(),
        "3".to_string(),
        "0.50000000".to_string(),
        "0.50000000".to_string(),
        p_value,
        q,
        odds_ratio,
        "true".to_string(),
        "true".to_string(),
        passes.to_string(),
        filter_reason.to_string(),
    ];
    fields.join("\t")
}

fn write_tsv(path: &std::path::Path, rows: &[String]) -> Result<()> {
    fs::write(path, format!("{}\n{}\n", HEADER, rows.join("\n")))?;
    Ok(())
}

fn run_dmr_merge(
    dmr_path: &std::path::Path,
    out_path: &std::path::Path,
    extra: &[&str],
) -> Result<std::process::Output> {
    let exe = env!("CARGO_BIN_EXE_methylartist-cli");
    let mut cmd = Command::new(exe);
    cmd.args([
        "dmr-merge",
        "--dmr",
        dmr_path.to_str().unwrap(),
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

#[test]
fn merge_adjacent_same_direction_passing_rows() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let dmr = dir.path().join("dmr.tsv");
    let out = dir.path().join("merged.tsv");
    write_tsv(
        &dmr,
        &[
            dmr_row(
                "chr1",
                0,
                100,
                "m",
                "hyper",
                Some(0.4),
                Some(0.4),
                (8, 2, 10),
                (2, 8, 10),
                Some(0.01),
                true,
                "PASS",
            ),
            dmr_row(
                "chr1",
                120,
                200,
                "m",
                "hyper",
                Some(0.3),
                Some(0.3),
                (7, 3, 10),
                (3, 7, 10),
                Some(0.02),
                true,
                "PASS",
            ),
        ],
    )?;
    assert!(
        run_dmr_merge(&dmr, &out, &["--max-gap", "50", "--same-direction-only"])?
            .status
            .success()
    );
    let rows = read_rows(&out)?;
    assert_eq!(rows.len(), 1);
    assert_eq!(rows[0]["n_segments"], "2");
    assert_eq!(rows[0]["segment_ids"], "chr1:0-100,chr1:120-200");
    assert_eq!(rows[0]["direction"], "hyper");
    Ok(())
}

#[test]
fn merge_respects_gap_and_direction_and_mod_code() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let dmr = dir.path().join("dmr.tsv");
    let out = dir.path().join("merged.tsv");
    write_tsv(
        &dmr,
        &[
            dmr_row(
                "chr1",
                0,
                100,
                "m",
                "hyper",
                Some(0.4),
                Some(0.4),
                (8, 2, 10),
                (2, 8, 10),
                Some(0.01),
                true,
                "PASS",
            ),
            dmr_row(
                "chr1",
                300,
                400,
                "m",
                "hyper",
                Some(0.3),
                Some(0.3),
                (7, 3, 10),
                (3, 7, 10),
                Some(0.02),
                true,
                "PASS",
            ),
            dmr_row(
                "chr1",
                410,
                500,
                "u",
                "hyper",
                Some(0.3),
                Some(0.3),
                (7, 3, 10),
                (3, 7, 10),
                Some(0.02),
                true,
                "PASS",
            ),
        ],
    )?;
    assert!(
        run_dmr_merge(&dmr, &out, &["--max-gap", "50", "--same-direction-only"])?
            .status
            .success()
    );
    let rows = read_rows(&out)?;
    assert_eq!(rows.len(), 3);
    Ok(())
}

#[test]
fn merge_requires_pass_and_skips_failed_rows() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let dmr = dir.path().join("dmr.tsv");
    let out = dir.path().join("merged.tsv");
    write_tsv(
        &dmr,
        &[
            dmr_row(
                "chr1",
                0,
                100,
                "m",
                "hyper",
                Some(0.4),
                Some(0.4),
                (8, 2, 10),
                (2, 8, 10),
                Some(0.01),
                true,
                "PASS",
            ),
            dmr_row(
                "chr1",
                120,
                200,
                "m",
                "hyper",
                Some(0.3),
                Some(0.3),
                (7, 3, 10),
                (3, 7, 10),
                Some(0.02),
                false,
                "LOW_ABS_DELTA",
            ),
        ],
    )?;
    assert!(run_dmr_merge(&dmr, &out, &["--require-pass"])?
        .status
        .success());
    let rows = read_rows(&out)?;
    assert_eq!(rows.len(), 1);
    assert_eq!(rows[0]["passes_filters"], "true");
    Ok(())
}

#[test]
fn merge_computes_weighted_delta_and_min_q() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let dmr = dir.path().join("dmr.tsv");
    let out = dir.path().join("merged.tsv");
    write_tsv(
        &dmr,
        &[
            dmr_row(
                "chr1",
                100,
                200,
                "m",
                "hyper",
                Some(0.5),
                Some(0.5),
                (10, 0, 10),
                (5, 5, 10),
                Some(0.03),
                true,
                "PASS",
            ),
            dmr_row(
                "chr1",
                210,
                300,
                "m",
                "hyper",
                Some(0.25),
                Some(0.25),
                (5, 5, 10),
                (2, 8, 10),
                None,
                true,
                "PASS",
            ),
        ],
    )?;
    assert!(run_dmr_merge(&dmr, &out, &["--max-gap", "20"])?
        .status
        .success());
    let rows = read_rows(&out)?;
    assert_eq!(rows[0]["weighted_delta_methfrac"], "0.40000000");
    assert_eq!(rows[0]["min_q_value"], "0.03000000");
    Ok(())
}

#[test]
fn merge_is_deterministic_after_sorting() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let dmr = dir.path().join("dmr.tsv");
    let out = dir.path().join("merged.tsv");
    write_tsv(
        &dmr,
        &[
            dmr_row(
                "chr2",
                200,
                300,
                "m",
                "none",
                None,
                None,
                (0, 0, 0),
                (0, 0, 0),
                None,
                true,
                "NO_INFORMATIVE_CALLS",
            ),
            dmr_row(
                "chr1",
                0,
                100,
                "m",
                "hyper",
                Some(0.4),
                Some(0.4),
                (8, 2, 10),
                (2, 8, 10),
                Some(0.01),
                true,
                "PASS",
            ),
        ],
    )?;
    assert!(run_dmr_merge(&dmr, &out, &[])?.status.success());
    let rows = read_rows(&out)?;
    assert_eq!(rows[0]["chrom"], "chr1");
    assert_eq!(rows[1]["direction"], "none");
    Ok(())
}

#[test]
fn merge_missing_required_column_errors() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let dmr = dir.path().join("dmr.tsv");
    let out = dir.path().join("merged.tsv");
    fs::write(
        &dmr,
        "chrom\tstart\tend\tmod_code\tdirection\tdelta_methfrac\tabs_delta_methfrac\tcase_methylated_calls\tcase_canonical_calls\tcase_informative_calls\tcontrol_methylated_calls\tcontrol_canonical_calls\tcontrol_informative_calls\tpasses_filters\tfilter_reason\nchr1\t0\t100\tm\thyper\t0.4\t0.4\t8\t2\t10\t2\t8\t10\ttrue\tPASS\n",
    )?;
    let output = run_dmr_merge(&dmr, &out, &[])?;
    assert!(!output.status.success());
    assert!(String::from_utf8_lossy(&output.stderr).contains("missing required column"));
    Ok(())
}
