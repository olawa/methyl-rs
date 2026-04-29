use anyhow::Result;
use std::fs;
use std::process::Command;

fn fixture_path(name: &str) -> std::path::PathBuf {
    std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fixtures/export_rsnap")
        .join(name)
}

fn run_export_rsnap(
    dmr: &std::path::Path,
    merged_dmr: Option<&std::path::Path>,
    out_prefix: &std::path::Path,
    passing_only: bool,
) -> Result<std::process::Output> {
    let exe = env!("CARGO_BIN_EXE_methylartist-cli");
    let mut cmd = Command::new(exe);
    cmd.args([
        "export-rsnap",
        "--dmr",
        dmr.to_str().unwrap(),
        "--out-prefix",
        out_prefix.to_str().unwrap(),
    ]);
    if let Some(merged_dmr) = merged_dmr {
        cmd.args(["--merged-dmr", merged_dmr.to_str().unwrap()]);
    }
    if passing_only {
        cmd.arg("--passing-only");
    }
    Ok(cmd.output()?)
}

#[test]
fn export_rsnap_writes_expected_tracks() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let out_prefix = dir.path().join("sample");
    let output = run_export_rsnap(
        &fixture_path("expected.dmr.tsv"),
        Some(&fixture_path("expected.merged.dmr.tsv")),
        &out_prefix,
        false,
    )?;
    assert!(output.status.success());

    for name in [
        "sample.dmr.candidates.bed",
        "sample.dmr.delta.bedgraph",
        "sample.dmr.neglog10q.bedgraph",
        "sample.dmr.merged.bed",
        "sample.dmr.merged_delta.bedgraph",
    ] {
        assert!(out_prefix.with_file_name(name).exists());
    }

    for (actual, expected) in [
        ("sample.dmr.candidates.bed", "expected.dmr.candidates.bed"),
        ("sample.dmr.delta.bedgraph", "expected.dmr.delta.bedgraph"),
        (
            "sample.dmr.neglog10q.bedgraph",
            "expected.dmr.neglog10q.bedgraph",
        ),
        ("sample.dmr.merged.bed", "expected.dmr.merged.bed"),
        (
            "sample.dmr.merged_delta.bedgraph",
            "expected.dmr.merged_delta.bedgraph",
        ),
    ] {
        assert_eq!(
            fs::read_to_string(out_prefix.with_file_name(actual))?,
            fs::read_to_string(fixture_path(expected))?
        );
    }

    let q = fs::read_to_string(out_prefix.with_file_name("sample.dmr.neglog10q.bedgraph"))?;
    assert!(!q.contains("1300\t1400"));
    Ok(())
}

#[test]
fn export_rsnap_passing_only_excludes_failed_rows() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let out_prefix = dir.path().join("sample");
    let output = run_export_rsnap(
        &fixture_path("expected.dmr.tsv"),
        Some(&fixture_path("expected.merged.dmr.tsv")),
        &out_prefix,
        true,
    )?;
    assert!(output.status.success());
    assert_eq!(
        fs::read_to_string(out_prefix.with_file_name("sample.dmr.candidates.bed"))?,
        fs::read_to_string(fixture_path("expected.passing_only.dmr.candidates.bed"))?
    );
    assert_eq!(
        fs::read_to_string(out_prefix.with_file_name("sample.dmr.delta.bedgraph"))?,
        fs::read_to_string(fixture_path("expected.passing_only.dmr.delta.bedgraph"))?
    );
    assert_eq!(
        fs::read_to_string(out_prefix.with_file_name("sample.dmr.neglog10q.bedgraph"))?,
        fs::read_to_string(fixture_path("expected.passing_only.dmr.neglog10q.bedgraph"))?
    );
    Ok(())
}

#[test]
fn export_rsnap_skips_na_q_and_clamps_zero_q() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let dmr = dir.path().join("q.tsv");
    let out_prefix = dir.path().join("sample");
    fs::write(
        &dmr,
        "seg_id\tchrom\tstart\tend\tname\tmod_code\tcase_methfrac\tcontrol_methfrac\tdelta_methfrac\tabs_delta_methfrac\tdirection\tcase_methylated_calls\tcase_canonical_calls\tcase_informative_calls\tcase_informative_reads\tcontrol_methylated_calls\tcontrol_canonical_calls\tcontrol_informative_calls\tcontrol_informative_reads\tcase_called_motif_fraction\tcontrol_called_motif_fraction\tp_value\tq_value\tdodds_ratio\tcase_passes_density_filter\tcontrol_passes_density_filter\tpasses_filters\tfilter_reason\nchr1:0-100\tchr1\t0\t100\tseg\tm\t0.50000000\t0.50000000\t0.10000000\t0.10000000\thyper\t5\t5\t10\t3\t4\t6\t10\t3\tNA\tNA\t1.000000000000e-01\tNA\t1.000000000000e0\ttrue\ttrue\ttrue\tPASS\nchr1:100-200\tchr1\t100\t200\tseg\tm\t0.50000000\t0.50000000\t0.10000000\t0.10000000\thyper\t5\t5\t10\t3\t4\t6\t10\t3\tNA\tNA\t1.000000000000e-01\t0\t1.000000000000e0\ttrue\ttrue\ttrue\tPASS\n",
    )?;
    let output = run_export_rsnap(&dmr, None, &out_prefix, false)?;
    assert!(output.status.success());
    let q = fs::read_to_string(out_prefix.with_file_name("sample.dmr.neglog10q.bedgraph"))?;
    assert_eq!(q.lines().count(), 1);
    assert!(q.contains("300"));
    Ok(())
}

#[test]
fn export_rsnap_clamps_bed_score_to_1000() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let dmr = dir.path().join("high.tsv");
    let out_prefix = dir.path().join("sample");
    fs::write(
        &dmr,
        "seg_id\tchrom\tstart\tend\tname\tmod_code\tcase_methfrac\tcontrol_methfrac\tdelta_methfrac\tabs_delta_methfrac\tdirection\tcase_methylated_calls\tcase_canonical_calls\tcase_informative_calls\tcase_informative_reads\tcontrol_methylated_calls\tcontrol_canonical_calls\tcontrol_informative_calls\tcontrol_informative_reads\tcase_called_motif_fraction\tcontrol_called_motif_fraction\tp_value\tq_value\todds_ratio\tcase_passes_density_filter\tcontrol_passes_density_filter\tpasses_filters\tfilter_reason\nchr1:0-100\tchr1\t0\t100\tseg\tm\t0.50000000\t0.50000000\t2.40000000\t2.40000000\thyper\t5\t5\t10\t3\t1\t9\t10\t3\tNA\tNA\t1.000000000000e-01\t1.000000000000e-02\t1.000000000000e0\ttrue\ttrue\ttrue\tPASS\n",
    )?;
    let output = run_export_rsnap(&dmr, None, &out_prefix, false)?;
    assert!(output.status.success());
    let bed = fs::read_to_string(out_prefix.with_file_name("sample.dmr.candidates.bed"))?;
    assert!(bed.contains("\t1000\t."));
    Ok(())
}

#[test]
fn export_rsnap_omits_merged_tracks_when_absent() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let out_prefix = dir.path().join("sample");
    let output = run_export_rsnap(&fixture_path("expected.dmr.tsv"), None, &out_prefix, false)?;
    assert!(output.status.success());
    assert!(!out_prefix.with_file_name("sample.dmr.merged.bed").exists());
    assert!(!out_prefix
        .with_file_name("sample.dmr.merged_delta.bedgraph")
        .exists());
    Ok(())
}

#[test]
fn export_rsnap_missing_required_column_errors() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let dmr = dir.path().join("bad.tsv");
    let out_prefix = dir.path().join("sample");
    fs::write(
        &dmr,
        "seg_id\tchrom\tstart\tend\tname\tmod_code\tcase_methfrac\tcontrol_methfrac\tdelta_methfrac\tabs_delta_methfrac\tdirection\tcase_methylated_calls\tcase_canonical_calls\tcase_informative_calls\tcase_informative_reads\tcontrol_methylated_calls\tcontrol_canonical_calls\tcontrol_informative_calls\tcontrol_informative_reads\tcase_called_motif_fraction\tcontrol_called_motif_fraction\tp_value\todds_ratio\tcase_passes_density_filter\tcontrol_passes_density_filter\tpasses_filters\tfilter_reason\nchr1:0-100\tchr1\t0\t100\tseg\tm\t0.50000000\t0.50000000\t0.10000000\t0.10000000\thyper\t5\t5\t10\t3\t4\t6\t10\t3\tNA\tNA\t1.000000000000e-01\t1.000000000000e0\ttrue\ttrue\ttrue\tPASS\n",
    )?;
    let output = run_export_rsnap(&dmr, None, &out_prefix, false)?;
    assert!(!output.status.success());
    assert!(String::from_utf8_lossy(&output.stderr).contains("missing required column"));
    Ok(())
}
