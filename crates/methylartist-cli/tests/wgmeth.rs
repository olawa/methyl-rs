use anyhow::Result;
use methylartist_core::test_utils::{make_tempdir, sam_to_record, write_bam, write_fasta};
use rust_htslib::bam::header::HeaderRecord;
use rust_htslib::bam::record::Aux;
use rust_htslib::bam::Header;

#[test]
fn wgmeth_cli_writes_files() -> Result<()> {
    let dir = make_tempdir();
    let fasta = write_fasta(&dir, "ACGCGTACGTACGT")?;
    let mut header = Header::new();
    header.push_record(
        HeaderRecord::new(b"SQ")
            .push_tag(b"SN", &"chr1")
            .push_tag(b"LN", &14),
    );
    let mut rec = sam_to_record(&header, "wg1\t0\tchr1\t1\t60\t5M\t*\t0\t0\tACGCG\tIIIII");
    rec.push_aux(b"MM", Aux::String("C+m,0;")).unwrap();
    let ml = vec![255u8];
    rec.push_aux(b"ML", Aux::ArrayU8((&ml[..]).into())).unwrap();
    let bam = write_bam(&dir, vec![rec])?;
    let out_prefix = dir.path().join("sample");
    let exe = env!("CARGO_BIN_EXE_methylartist-cli");
    let out = std::process::Command::new(exe)
        .args([
            "wgmeth",
            "--bam",
            bam.to_str().unwrap(),
            "--ref-fasta",
            fasta.to_str().unwrap(),
            "--out-prefix",
            out_prefix.to_str().unwrap(),
            "--mod",
            "m",
            "--motif",
            "CG",
            "--format",
            "dss,bedmethyl",
        ])
        .output()?;
    eprintln!("STDERR:\n{}", String::from_utf8_lossy(&out.stderr));
    assert!(out.status.success());
    assert!(out_prefix.parent().unwrap().join("sample.dss.tsv").exists());
    assert!(out_prefix
        .parent()
        .unwrap()
        .join("sample.bedmethyl.tsv")
        .exists());
    Ok(())
}
