use anyhow::Result;
use methylartist_core::test_utils::{make_tempdir, record_with_tags, write_bam, write_fasta};
use rust_htslib::bam::header::HeaderRecord;
use rust_htslib::bam::record::Aux;
use rust_htslib::bam::Header;
use std::fs;

#[test]
fn segmeth_cli_matches_python_compat_fixture() -> Result<()> {
    let dir = make_tempdir();
    let fasta = write_fasta(&dir, "ACGCGTACGTACGTACGCGTACGTACGT")?;
    let mut header = Header::new();
    header.push_record(
        HeaderRecord::new(b"SQ")
            .push_tag(b"SN", &"chr1")
            .push_tag(b"LN", &28),
    );
    let modified = record_with_tags(
        &header,
        "r_mod\t0\tchr1\t1\t60\t5M\t*\t0\t0\tACGCG\tIIIII",
        |rec| {
            rec.push_aux(b"MM", Aux::String("C+m,0;")).unwrap();
            let ml = vec![255u8];
            rec.push_aux(b"ML", Aux::ArrayU8((&ml[..]).into())).unwrap();
        },
    );
    let canonical = record_with_tags(
        &header,
        "r_can\t0\tchr1\t1\t60\t5M\t*\t0\t0\tACGCG\tIIIII",
        |rec| {
            rec.push_aux(b"MM", Aux::String("C+m,0;")).unwrap();
            let ml = vec![0u8];
            rec.push_aux(b"ML", Aux::ArrayU8((&ml[..]).into())).unwrap();
        },
    );
    let ambiguous = record_with_tags(
        &header,
        "r_amb\t0\tchr1\t1\t60\t5M\t*\t0\t0\tACGCG\tIIIII",
        |rec| {
            rec.push_aux(b"MM", Aux::String("C+m,0;")).unwrap();
            let ml = vec![127u8];
            rec.push_aux(b"ML", Aux::ArrayU8((&ml[..]).into())).unwrap();
            rec.push_aux(b"HP", Aux::U8(1)).unwrap();
        },
    );
    let bam = write_bam(&dir, vec![modified, canonical, ambiguous])?;
    let bam_named = dir.path().join("sample.bam");
    fs::copy(&bam, &bam_named)?;
    let bai_src = bam.with_extension("bam.bai");
    let bai_dst = bam_named.with_extension("bam.bai");
    fs::copy(&bai_src, &bai_dst)?;
    let bed = dir.path().join("segments.bed");
    fs::write(&bed, "chr1\t0\t10\tseg1\t+\nchr1\t20\t24\tempty\t+\n")?;
    let out = dir.path().join("seg.tsv");
    let exe = env!("CARGO_BIN_EXE_methylartist-cli");
    let result = std::process::Command::new(exe)
        .args([
            "segmeth",
            "--bam",
            bam_named.to_str().unwrap(),
            "--bed",
            bed.to_str().unwrap(),
            "--out",
            out.to_str().unwrap(),
            "--ref",
            fasta.to_str().unwrap(),
            "--mod",
            "m",
            "--motif",
            "CG",
            "--output-format",
            "methylartist",
        ])
        .output()?;
    assert!(result.status.success());

    let expected = include_str!("fixtures/compat/expected_python_segmeth.tsv");
    let actual = fs::read_to_string(&out)?;
    assert_eq!(actual, expected);
    Ok(())
}
