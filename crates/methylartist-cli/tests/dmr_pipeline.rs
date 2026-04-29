use anyhow::Result;
use std::fs;
use std::process::Command;

#[test]
fn dmr_pipeline_matches_goldens() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let fixture_dir =
        std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/dmr_pipeline");
    let case = fixture_dir.join("case.native.segmeth.tsv");
    let control = fixture_dir.join("control.native.segmeth.tsv");
    let expected_dmr = fixture_dir.join("expected.dmr.tsv");
    let expected_merged = fixture_dir.join("expected.merged.dmr.tsv");
    let actual_dmr = dir.path().join("actual.dmr.tsv");
    let actual_merged = dir.path().join("actual.merged.dmr.tsv");

    let exe = env!("CARGO_BIN_EXE_methylartist-cli");
    let dmr_status = Command::new(exe)
        .args([
            "dmr",
            "--case",
            case.to_str().unwrap(),
            "--control",
            control.to_str().unwrap(),
            "--out",
            actual_dmr.to_str().unwrap(),
            "--min-abs-delta",
            "0.25",
            "--min-informative-calls",
            "2",
            "--min-informative-reads",
            "1",
            "--require-density-pass",
            "--max-q-value",
            "0.05",
        ])
        .status()?;
    assert!(dmr_status.success());

    let merge_status = Command::new(exe)
        .args([
            "dmr-merge",
            "--dmr",
            actual_dmr.to_str().unwrap(),
            "--out",
            actual_merged.to_str().unwrap(),
            "--max-gap",
            "100",
            "--same-direction-only",
            "--require-pass",
        ])
        .status()?;
    assert!(merge_status.success());

    assert_eq!(
        fs::read_to_string(actual_dmr)?,
        fs::read_to_string(expected_dmr)?
    );
    assert_eq!(
        fs::read_to_string(actual_merged)?,
        fs::read_to_string(expected_merged)?
    );
    Ok(())
}
