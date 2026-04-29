use anyhow::Result;
use std::collections::HashMap;
use std::fs;
use std::process::Command;

fn read_tsv(path: &std::path::Path) -> Result<Vec<HashMap<String, String>>> {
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

fn run_dmr_plots(
    dmr: &std::path::Path,
    merged: Option<&std::path::Path>,
    out_dir: &std::path::Path,
) -> Result<std::process::Output> {
    let exe = env!("CARGO_BIN_EXE_methylartist-cli");
    let mut cmd = Command::new(exe);
    cmd.args(["dmr-plots", "--dmr", dmr.to_str().unwrap()]);
    if let Some(merged) = merged {
        cmd.args(["--merged-dmr", merged.to_str().unwrap()]);
    }
    cmd.args(["--out-dir", out_dir.to_str().unwrap()]);
    Ok(cmd.output()?)
}

fn fixture_path(name: &str) -> std::path::PathBuf {
    std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fixtures/dmr_pipeline")
        .join(name)
}

#[test]
fn dmr_plots_create_expected_outputs_from_pipeline_fixture() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let out_dir = dir.path().join("qc");
    let output = run_dmr_plots(
        &fixture_path("expected.dmr.tsv"),
        Some(&fixture_path("expected.merged.dmr.tsv")),
        &out_dir,
    )?;
    assert!(output.status.success());

    for name in [
        "delta_methfrac.hist.png",
        "abs_delta_methfrac.hist.png",
        "dmr_volcano.png",
        "merged_dmr_length.hist.png",
        "merged_n_segments.hist.png",
        "dmr_summary.tsv",
        "direction_counts.tsv",
        "filter_reason_counts.tsv",
    ] {
        let path = out_dir.join(name);
        assert!(path.exists(), "{name} missing");
        assert!(fs::metadata(path)?.len() > 0);
    }

    let summary = read_tsv(&out_dir.join("dmr_summary.tsv"))?;
    let summary_map: HashMap<String, String> = summary
        .into_iter()
        .map(|row| (row["metric"].clone(), row["value"].clone()))
        .collect();
    assert_eq!(summary_map["rows_total"], "8");
    assert_eq!(summary_map["rows_pass"], "4");
    assert_eq!(summary_map["rows_fail"], "4");
    assert_eq!(summary_map["hyper_pass"], "3");
    assert_eq!(summary_map["hypo_pass"], "1");
    assert_eq!(summary_map["none"], "1");
    assert_eq!(summary_map["median_abs_delta"], "0.60000000");
    assert_eq!(summary_map["min_q_value"], "0.00765334");
    assert_eq!(summary_map["merged_regions"], "3");
    assert_eq!(summary_map["merged_hyper"], "2");
    assert_eq!(summary_map["merged_hypo"], "1");
    assert_eq!(summary_map["median_merged_length"], "100.00000000");
    Ok(())
}

#[test]
fn dmr_plots_without_merged_dmr_writes_na_merged_metrics() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let out_dir = dir.path().join("qc");
    let output = run_dmr_plots(&fixture_path("expected.dmr.tsv"), None, &out_dir)?;
    assert!(output.status.success());
    assert!(!out_dir.join("merged_dmr_length.hist.png").exists());
    assert!(!out_dir.join("merged_n_segments.hist.png").exists());

    let summary = read_tsv(&out_dir.join("dmr_summary.tsv"))?;
    let summary_map: HashMap<String, String> = summary
        .into_iter()
        .map(|row| (row["metric"].clone(), row["value"].clone()))
        .collect();
    assert_eq!(summary_map["merged_regions"], "NA");
    assert_eq!(summary_map["merged_hyper"], "NA");
    assert_eq!(summary_map["merged_hypo"], "NA");
    assert_eq!(summary_map["median_merged_length"], "NA");
    Ok(())
}

#[test]
fn dmr_plots_handle_zero_q_value_and_missing_columns() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let dmr = dir.path().join("zero_q.tsv");
    let out_dir = dir.path().join("qc");
    fs::write(
        &dmr,
        "seg_id\tchrom\tstart\tend\tname\tmod_code\tcase_methfrac\tcontrol_methfrac\tdelta_methfrac\tabs_delta_methfrac\tdirection\tcase_methylated_calls\tcase_canonical_calls\tcase_informative_calls\tcase_informative_reads\tcontrol_methylated_calls\tcontrol_canonical_calls\tcontrol_informative_calls\tcontrol_informative_reads\tcase_called_motif_fraction\tcontrol_called_motif_fraction\tp_value\tq_value\todds_ratio\tcase_passes_density_filter\tcontrol_passes_density_filter\tpasses_filters\tfilter_reason\nchr1:0-100\tchr1\t0\t100\tseg\tm\t0.50000000\t0.50000000\t0.00000000\t0.00000000\tnone\t5\t5\t10\t3\t5\t5\t10\t3\tNA\tNA\t1.000000000000e-01\t0\t1.000000000000e0\ttrue\ttrue\tfalse\tLOW_ABS_DELTA\n",
    )?;
    let output = run_dmr_plots(&dmr, None, &out_dir)?;
    assert!(output.status.success());
    assert!(out_dir.join("dmr_volcano.png").exists());

    let bad = dir.path().join("bad.tsv");
    fs::write(
        &bad,
        "seg_id\tchrom\tstart\tend\tname\tmod_code\tcase_methfrac\tcontrol_methfrac\tdelta_methfrac\tabs_delta_methfrac\tdirection\tcase_methylated_calls\tcase_canonical_calls\tcase_informative_calls\tcase_informative_reads\tcontrol_methylated_calls\tcontrol_canonical_calls\tcontrol_informative_calls\tcontrol_informative_reads\tcase_called_motif_fraction\tcontrol_called_motif_fraction\tp_value\todds_ratio\tcase_passes_density_filter\tcontrol_passes_density_filter\tpasses_filters\tfilter_reason\nchr1:0-100\tchr1\t0\t100\tseg\tm\t0.50000000\t0.50000000\t0.00000000\t0.00000000\tnone\t5\t5\t10\t3\t5\t5\t10\t3\tNA\tNA\t1.000000000000e-01\t1.000000000000e0\ttrue\ttrue\tfalse\tLOW_ABS_DELTA\n",
    )?;
    let output = run_dmr_plots(&bad, None, &out_dir)?;
    assert!(!output.status.success());
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(stderr.contains("missing required column"));
    Ok(())
}
