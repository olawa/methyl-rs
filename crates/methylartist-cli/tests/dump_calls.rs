use anyhow::Result;
use methylartist_core::test_utils::{make_tempdir, sam_to_record, write_bam, write_fasta};
use rust_htslib::bam::header::HeaderRecord;
use rust_htslib::bam::record::Aux;
use rust_htslib::bam::Header;

#[test]
fn dump_calls_cli_emits_tsv() -> Result<()> {
    let dir = make_tempdir();
    let fasta = write_fasta(&dir, "ACGCGTACGTACGT")?;
    let mut header = Header::new();
    header.push_record(
        HeaderRecord::new(b"SQ")
            .push_tag(b"SN", &"chr1")
            .push_tag(b"LN", &14),
    );
    let mut rec = sam_to_record(&header, "r1\t0\tchr1\t1\t60\t5M\t*\t0\t0\tACGCG\tIIIII");
    rec.push_aux(b"MM", Aux::String("C+m,0;")).unwrap();
    let ml = vec![255u8];
    rec.push_aux(b"ML", Aux::ArrayU8((&ml[..]).into())).unwrap();
    let bam = write_bam(&dir, vec![rec])?;

    let exe = env!("CARGO_BIN_EXE_methylartist-cli");
    let out = std::process::Command::new(exe)
        .args([
            "dump-calls",
            "--bam",
            bam.to_str().unwrap(),
            "--chrom",
            "chr1",
            "--start",
            "0",
            "--end",
            "10",
            "--motif",
            "CG",
            "--ref",
            fasta.to_str().unwrap(),
            "--hp",
        ])
        .output()?;

    eprintln!("STDERR:\n{}", String::from_utf8_lossy(&out.stderr));
    assert!(out.status.success());
    let stdout = String::from_utf8(out.stdout)?;
    eprintln!("STDOUT:\n{}", stdout);
    assert!(stdout.starts_with("read_name\tchrom\tpos0"));
    assert!(stdout.contains("r1\tchr1\t1\t"));
    Ok(())
}
