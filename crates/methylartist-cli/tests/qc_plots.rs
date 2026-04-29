use anyhow::Result;
use std::fs;
use std::path::PathBuf;

#[test]
fn qc_plots_cli_writes_svg_outputs_and_summary() -> Result<()> {
    let root = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
    let dir = root
        .join("tmp")
        .join("qc_plots_cli_writes_svg_outputs_and_summary");
    if dir.exists() {
        fs::remove_dir_all(&dir)?;
    }
    fs::create_dir_all(&dir)?;
    let segmeth = dir.join("segmeth.tsv");
    fs::write(&segmeth, include_str!("fixtures/segmeth_native_qc.tsv"))?;
    let out_dir = dir.join("qc");
    let exe = env!("CARGO_BIN_EXE_methylartist-cli");
    let out = std::process::Command::new(exe)
        .args([
            "qc-plots",
            "--segmeth",
            segmeth.to_str().unwrap(),
            "--out-dir",
            out_dir.to_str().unwrap(),
        ])
        .output()?;

    eprintln!("STDERR:\n{}", String::from_utf8_lossy(&out.stderr));
    assert!(out.status.success());
    for name in [
        "methylation_fraction.svg",
        "informative_calls.svg",
        "called_motif_fraction.svg",
        "segmeth_fraction_violin.svg",
        "read_class_counts.svg",
        "density_filter_counts.svg",
    ] {
        let svg = fs::read_to_string(out_dir.join(name))?;
        assert!(svg.starts_with("<svg"));
    }
    let summary = fs::read_to_string(out_dir.join("summary.tsv"))?;
    assert!(summary.contains("segment_count\t3\n"));
    assert!(summary.contains("informative_calls\t5\n"));
    assert!(summary.contains("density_pass_count\t2\n"));
    assert!(summary.contains("density_fail_count\t1\n"));
    assert!(summary.contains("methylation_fraction_count\t2\n"));
    assert!(summary.contains("mean_segment_methylation_fraction\t0.33333334\n"));
    assert!(summary.contains("median_segment_methylation_fraction\t0.33333334\n"));
    assert!(summary.contains("weighted_global_methylation_fraction\t0.40000000\n"));
    assert!(summary.contains("density_reason_LOW_INFORMATIVE_CALLS\t1\n"));
    Ok(())
}

#[test]
fn qc_plots_rejects_missing_native_columns() -> Result<()> {
    let root = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
    let dir = root
        .join("tmp")
        .join("qc_plots_rejects_missing_native_columns");
    if dir.exists() {
        fs::remove_dir_all(&dir)?;
    }
    fs::create_dir_all(&dir)?;
    let segmeth = dir.join("compat.tsv");
    fs::write(&segmeth, include_str!("fixtures/segmeth_compat.tsv"))?;
    let out_dir = dir.join("qc");
    let exe = env!("CARGO_BIN_EXE_methylartist-cli");
    let out = std::process::Command::new(exe)
        .args([
            "qc-plots",
            "--segmeth",
            segmeth.to_str().unwrap(),
            "--out-dir",
            out_dir.to_str().unwrap(),
        ])
        .output()?;

    assert!(!out.status.success());
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(stderr.contains("missing required column: methylated_calls"));
    Ok(())
}
