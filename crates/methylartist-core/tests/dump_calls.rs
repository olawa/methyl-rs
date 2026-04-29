use anyhow::Result;
use methylartist_core::bam::meth_iter::parse_methbam;
use methylartist_core::calls::{format_tsv, meth_state_int, MethState};
use methylartist_core::test_utils::{make_tempdir, record_with_tags, write_bam, write_fasta};
use rust_htslib::bam::header::HeaderRecord;
use rust_htslib::bam::record::Aux;
use rust_htslib::bam::{Format, Header, Writer};
use std::collections::HashSet;
use std::fs;
use std::io::Read as _;

#[test]
fn unit_state_encoding() {
    assert_eq!(meth_state_int(&MethState::Modified), 1);
    assert_eq!(meth_state_int(&MethState::Canonical), -1);
    assert_eq!(meth_state_int(&MethState::Ambiguous), 0);
}

#[test]
fn unit_tsv_format_is_deterministic() {
    let calls = vec![];
    assert!(format_tsv(&calls).starts_with("read_name\tchrom"));
}

#[test]
fn threshold_overwrite_prefers_canonical_when_both_pass() -> Result<()> {
    let dir = make_tempdir();
    let mut header = Header::new();
    header.push_record(
        HeaderRecord::new(b"SQ")
            .push_tag(b"SN", &"chr1")
            .push_tag(b"LN", &20),
    );
    let rec = record_with_tags(
        &header,
        "r0\t0\tchr1\t1\t60\t5M\t*\t0\t0\tACGCG\tIIIII",
        |rec| {
            rec.push_aux(b"MM", Aux::String("C+m,0;")).unwrap();
            let ml = vec![64u8];
            rec.push_aux(b"ML", Aux::ArrayU8((&ml[..]).into())).unwrap();
        },
    );
    let bam = write_bam(&dir, vec![rec])?;
    let calls = parse_methbam(
        &bam.to_string_lossy(),
        None,
        "chr1",
        0,
        10,
        2,
        0.2,
        0.2,
        None,
        None,
        false,
        true,
    )?;
    assert_eq!(calls.len(), 1);
    assert_eq!(calls[0].state, MethState::Canonical);
    Ok(())
}

#[test]
fn motif_length_overrides_motifsize() -> Result<()> {
    let dir = make_tempdir();
    let fasta = write_fasta(&dir, "ACGCGTACGTACGT")?;
    let mut header = Header::new();
    header.push_record(
        HeaderRecord::new(b"SQ")
            .push_tag(b"SN", &"chr1")
            .push_tag(b"LN", &14),
    );
    let rec = record_with_tags(
        &header,
        "r10\t0\tchr1\t1\t60\t5M\t*\t0\t0\tACGCG\tIIIII",
        |rec| {
            rec.push_aux(b"MM", Aux::String("C+m,0;")).unwrap();
            let ml = vec![255u8];
            rec.push_aux(b"ML", Aux::ArrayU8((&ml[..]).into())).unwrap();
        },
    );
    let bam = write_bam(&dir, vec![rec])?;
    let fa = rust_htslib::faidx::Reader::from_path(&fasta)?;
    let calls = parse_methbam(
        bam.to_string_lossy().as_ref(),
        None,
        "chr1",
        0,
        10,
        99,
        0.8,
        0.8,
        Some("CG"),
        Some(&fa),
        false,
        true,
    )?;
    assert_eq!(calls.len(), 1);
    assert_eq!(calls[0].pos0, 1);
    Ok(())
}

#[test]
fn reverse_call_can_escape_requested_interval_in_python_mode() -> Result<()> {
    let dir = make_tempdir();
    let _fasta = write_fasta(&dir, "AACGCGTACGTACG")?;
    let mut header = Header::new();
    header.push_record(
        HeaderRecord::new(b"SQ")
            .push_tag(b"SN", &"chr1")
            .push_tag(b"LN", &14),
    );
    let rec = record_with_tags(
        &header,
        "r11\t16\tchr1\t1\t60\t5M\t*\t0\t0\tACGCG\tIIIII",
        |rec| {
            rec.push_aux(b"MM", Aux::String("C+m,0;")).unwrap();
            let ml = vec![255u8];
            rec.push_aux(b"ML", Aux::ArrayU8((&ml[..]).into())).unwrap();
        },
    );
    let bam = write_bam(&dir, vec![rec])?;
    let calls = parse_methbam(
        &bam.to_string_lossy(),
        None,
        "chr1",
        0,
        1,
        2,
        0.8,
        0.8,
        None,
        None,
        false,
        true,
    )?;
    assert_eq!(calls.len(), 1);
    assert_eq!(calls[0].pos0, 3);
    Ok(())
}

#[test]
fn malformed_mm_is_rejected() {
    assert!(methylartist_core::bam::mm_ml::parse_mm("C+m?,0;").is_ok());
    assert!(methylartist_core::bam::mm_ml::parse_mm("C+mh,0;").is_err());
}

#[test]
fn forward_strand_cpg_call() -> Result<()> {
    let dir = make_tempdir();
    let fasta = write_fasta(&dir, "ACGCGTACGTACGT")?;
    let mut header = Header::new();
    header.push_record(
        HeaderRecord::new(b"SQ")
            .push_tag(b"SN", &"chr1")
            .push_tag(b"LN", &14),
    );
    let rec = record_with_tags(
        &header,
        "r1\t0\tchr1\t1\t60\t5M\t*\t0\t0\tACGCG\tIIIII",
        |rec| {
            rec.push_aux(b"MM", Aux::String("C+m,0;")).unwrap();
            let ml = vec![255u8];
            rec.push_aux(b"ML", Aux::ArrayU8((&ml[..]).into())).unwrap();
        },
    );
    let bam = write_bam(&dir, vec![rec])?;
    let fa = rust_htslib::faidx::Reader::from_path(&fasta)?;
    let calls = parse_methbam(
        bam.to_str().unwrap(),
        None,
        "chr1",
        0,
        10,
        2,
        0.8,
        0.8,
        Some("CG"),
        Some(&fa),
        false,
        true,
    )?;
    assert_eq!(calls.len(), 1);
    assert_eq!(calls[0].pos0, 1);
    assert_eq!(calls[0].state, MethState::Modified);
    Ok(())
}

#[test]
fn reverse_strand_motif_offset() -> Result<()> {
    let dir = make_tempdir();
    let _fasta = write_fasta(&dir, "AACGCGTACGTACG")?;
    let mut header = Header::new();
    header.push_record(
        HeaderRecord::new(b"SQ")
            .push_tag(b"SN", &"chr1")
            .push_tag(b"LN", &14),
    );
    let rec = record_with_tags(
        &header,
        "r2\t16\tchr1\t1\t60\t5M\t*\t0\t0\tACGCG\tIIIII",
        |rec| {
            rec.push_aux(b"MM", Aux::String("C+m,0;")).unwrap();
            let ml = vec![255u8];
            rec.push_aux(b"ML", Aux::ArrayU8((&ml[..]).into())).unwrap();
        },
    );
    let bam = write_bam(&dir, vec![rec])?;
    let calls = parse_methbam(
        bam.to_str().unwrap(),
        None,
        "chr1",
        0,
        10,
        2,
        0.8,
        0.8,
        None,
        None,
        false,
        true,
    )?;
    assert_eq!(calls.len(), 1);
    assert!(calls[0].is_reverse);
    Ok(())
}

#[test]
fn insertion_before_modified_base() -> Result<()> {
    let dir = make_tempdir();
    let mut header = Header::new();
    header.push_record(
        HeaderRecord::new(b"SQ")
            .push_tag(b"SN", &"chr1")
            .push_tag(b"LN", &20),
    );
    let rec = record_with_tags(
        &header,
        "r3\t0\tchr1\t1\t60\t2M1I3M\t*\t0\t0\tACACGT\tIIIIII",
        |rec| {
            rec.push_aux(b"MM", Aux::String("C+m,0;")).unwrap();
            let ml = vec![255u8];
            rec.push_aux(b"ML", Aux::ArrayU8((&ml[..]).into())).unwrap();
        },
    );
    let bam = write_bam(&dir, vec![rec])?;
    let calls = parse_methbam(
        &bam.to_string_lossy(),
        None,
        "chr1",
        0,
        10,
        2,
        0.8,
        0.8,
        None,
        None,
        false,
        true,
    )?;
    assert_eq!(calls.len(), 1);
    assert_eq!(calls[0].pos0, 1);
    Ok(())
}

#[test]
fn deletion_before_modified_base() -> Result<()> {
    let dir = make_tempdir();
    let mut header = Header::new();
    header.push_record(
        HeaderRecord::new(b"SQ")
            .push_tag(b"SN", &"chr1")
            .push_tag(b"LN", &20),
    );
    let rec = record_with_tags(
        &header,
        "r4\t0\tchr1\t1\t60\t2M1D3M\t*\t0\t0\tACCGT\tIIIII",
        |rec| {
            rec.push_aux(b"MM", Aux::String("C+m,0;")).unwrap();
            let ml = vec![255u8];
            rec.push_aux(b"ML", Aux::ArrayU8((&ml[..]).into())).unwrap();
        },
    );
    let bam = write_bam(&dir, vec![rec])?;
    let calls = parse_methbam(
        &bam.to_string_lossy(),
        None,
        "chr1",
        0,
        10,
        2,
        0.8,
        0.8,
        None,
        None,
        false,
        true,
    )?;
    assert_eq!(calls.len(), 1);
    assert_eq!(calls[0].pos0, 1);
    Ok(())
}

#[test]
fn softclip_skipped_when_unaligned() -> Result<()> {
    let dir = make_tempdir();
    let mut header = Header::new();
    header.push_record(
        HeaderRecord::new(b"SQ")
            .push_tag(b"SN", &"chr1")
            .push_tag(b"LN", &20),
    );
    let rec = record_with_tags(
        &header,
        "r5\t0\tchr1\t1\t60\t2S3M\t*\t0\t0\tAACCG\tIIIII",
        |rec| {
            rec.push_aux(b"MM", Aux::String("C+m,0;")).unwrap();
            let ml = vec![255u8];
            rec.push_aux(b"ML", Aux::ArrayU8((&ml[..]).into())).unwrap();
        },
    );
    let bam = write_bam(&dir, vec![rec])?;
    let calls = parse_methbam(
        &bam.to_string_lossy(),
        None,
        "chr1",
        0,
        10,
        2,
        0.8,
        0.8,
        None,
        None,
        false,
        true,
    )?;
    assert_eq!(calls.len(), 1);
    Ok(())
}

#[test]
fn ml_split_and_boundary_behaviour() -> Result<()> {
    let dir = make_tempdir();
    let mut header = Header::new();
    header.push_record(
        HeaderRecord::new(b"SQ")
            .push_tag(b"SN", &"chr1")
            .push_tag(b"LN", &20),
    );
    let rec = record_with_tags(
        &header,
        "r6\t0\tchr1\t1\t60\t5M\t*\t0\t0\tACGCG\tIIIII",
        |rec| {
            rec.push_aux(b"MM", Aux::String("C+m,0;C+h,0;")).unwrap();
            let ml = vec![204u8, 255u8];
            rec.push_aux(b"ML", Aux::ArrayU8((&ml[..]).into())).unwrap();
        },
    );
    let bam = write_bam(&dir, vec![rec])?;
    let calls = parse_methbam(
        &bam.to_string_lossy(),
        None,
        "chr1",
        0,
        10,
        2,
        0.8,
        0.8,
        None,
        None,
        false,
        true,
    )?;
    assert_eq!(calls.len(), 2);
    assert!(calls
        .iter()
        .any(|c| matches!(c.state, MethState::Ambiguous)));
    assert!(calls.iter().any(|c| matches!(c.state, MethState::Modified)));
    Ok(())
}

#[test]
fn primary_only_filters_secondary() -> Result<()> {
    let dir = make_tempdir();
    let mut header = Header::new();
    header.push_record(
        HeaderRecord::new(b"SQ")
            .push_tag(b"SN", &"chr1")
            .push_tag(b"LN", &20),
    );
    let primary = record_with_tags(
        &header,
        "r7\t0\tchr1\t1\t60\t5M\t*\t0\t0\tACGCG\tIIIII",
        |rec| {
            rec.push_aux(b"MM", Aux::String("C+m,0;")).unwrap();
            let ml = vec![255u8];
            rec.push_aux(b"ML", Aux::ArrayU8((&ml[..]).into())).unwrap();
        },
    );
    let secondary = record_with_tags(
        &header,
        "r7\t256\tchr1\t1\t60\t5M\t*\t0\t0\tACGCG\tIIIII",
        |rec| {
            rec.push_aux(b"MM", Aux::String("C+m,0;")).unwrap();
            let ml = vec![255u8];
            rec.push_aux(b"ML", Aux::ArrayU8((&ml[..]).into())).unwrap();
        },
    );
    let bam = write_bam(&dir, vec![primary, secondary])?;
    let calls = parse_methbam(
        &bam.to_string_lossy(),
        None,
        "chr1",
        0,
        10,
        2,
        0.8,
        0.8,
        None,
        None,
        true,
        true,
    )?;
    assert_eq!(calls.len(), 1);
    Ok(())
}

#[test]
fn hp_tag_is_captured() -> Result<()> {
    let dir = make_tempdir();
    let mut header = Header::new();
    header.push_record(
        HeaderRecord::new(b"SQ")
            .push_tag(b"SN", &"chr1")
            .push_tag(b"LN", &20),
    );
    let rec = record_with_tags(
        &header,
        "r8\t0\tchr1\t1\t60\t5M\t*\t0\t0\tACGCG\tIIIII",
        |rec| {
            rec.push_aux(b"MM", Aux::String("C+m,0;")).unwrap();
            let ml = vec![255u8];
            rec.push_aux(b"ML", Aux::ArrayU8((&ml[..]).into())).unwrap();
            rec.push_aux(b"HP", Aux::U8(7)).unwrap();
        },
    );
    let bam = write_bam(&dir, vec![rec])?;
    let calls = parse_methbam(
        &bam.to_string_lossy(),
        None,
        "chr1",
        0,
        10,
        2,
        0.8,
        0.8,
        None,
        None,
        false,
        true,
    )?;
    assert_eq!(calls[0].hp, Some(7));
    Ok(())
}

#[test]
fn empty_read_filter_accepts_no_reads() -> Result<()> {
    let dir = make_tempdir();
    let mut header = Header::new();
    header.push_record(
        HeaderRecord::new(b"SQ")
            .push_tag(b"SN", &"chr1")
            .push_tag(b"LN", &20),
    );
    let rec = record_with_tags(
        &header,
        "r9\t0\tchr1\t1\t60\t5M\t*\t0\t0\tACGCG\tIIIII",
        |rec| {
            rec.push_aux(b"MM", Aux::String("C+m,0;")).unwrap();
            let ml = vec![255u8];
            rec.push_aux(b"ML", Aux::ArrayU8((&ml[..]).into())).unwrap();
        },
    );
    let bam = write_bam(&dir, vec![rec])?;
    let filter: HashSet<String> = HashSet::new();
    let calls = parse_methbam(
        &bam.to_string_lossy(),
        Some(&filter),
        "chr1",
        0,
        10,
        2,
        0.8,
        0.8,
        None,
        None,
        false,
        true,
    )?;
    assert!(calls.is_empty());
    Ok(())
}

#[test]
fn wgmeth_writes_dss_and_bedmethyl() -> Result<()> {
    let dir = make_tempdir();
    let fasta = write_fasta(&dir, "ACGCGTACGTACGT")?;
    let mut header = Header::new();
    header.push_record(
        HeaderRecord::new(b"SQ")
            .push_tag(b"SN", &"chr1")
            .push_tag(b"LN", &14),
    );
    let rec1 = record_with_tags(
        &header,
        "wg1\t0\tchr1\t1\t60\t5M\t*\t0\t0\tACGCG\tIIIII",
        |rec| {
            rec.push_aux(b"MM", Aux::String("C+m,0;")).unwrap();
            let ml = vec![255u8];
            rec.push_aux(b"ML", Aux::ArrayU8((&ml[..]).into())).unwrap();
        },
    );
    let rec2 = record_with_tags(
        &header,
        "wg2\t0\tchr1\t1\t60\t5M\t*\t0\t0\tACGCG\tIIIII",
        |rec| {
            rec.push_aux(b"MM", Aux::String("C+m,0;")).unwrap();
            let ml = vec![255u8];
            rec.push_aux(b"ML", Aux::ArrayU8((&ml[..]).into())).unwrap();
        },
    );
    let rec3 = record_with_tags(
        &header,
        "wg3\t0\tchr1\t1\t60\t5M\t*\t0\t0\tACGCG\tIIIII",
        |rec| {
            rec.push_aux(b"MM", Aux::String("C+m,0;")).unwrap();
            let ml = vec![0u8];
            rec.push_aux(b"ML", Aux::ArrayU8((&ml[..]).into())).unwrap();
        },
    );
    let rec4 = record_with_tags(
        &header,
        "wg4\t0\tchr1\t1\t60\t5M\t*\t0\t0\tACGCG\tIIIII",
        |rec| {
            rec.push_aux(b"MM", Aux::String("C+h,0;")).unwrap();
            let ml = vec![255u8];
            rec.push_aux(b"ML", Aux::ArrayU8((&ml[..]).into())).unwrap();
        },
    );
    let bam = write_bam(&dir, vec![rec1, rec2, rec3, rec4])?;
    let out_prefix = dir.path().join("sample");
    let fasta_reader = rust_htslib::faidx::Reader::from_path(&fasta)?;
    methylartist_core::aggregate::whole_genome::run_wgmeth(
        bam.to_str().unwrap(),
        Some(&fasta_reader),
        Some(fasta.to_str().unwrap()),
        out_prefix.to_str().unwrap(),
        &[
            methylartist_core::aggregate::whole_genome::WgMethFormat::Dss,
            methylartist_core::aggregate::whole_genome::WgMethFormat::BedMethyl,
        ],
        methylartist_core::aggregate::whole_genome::WgMethOptions {
            bin_size: 10,
            region_filter:
                methylartist_core::bam::meth_iter::RegionFilterMode::StrictCallWithinRegion,
            mod_code: Some('m'),
            motif: Some("CG".to_string()),
            motifsize: 2,
            meth_thresh: 0.8,
            can_thresh: 0.8,
            threads: 1,
            summary: false,
        },
    )?;
    let mut dss = String::new();
    fs::File::open(out_prefix.parent().unwrap().join("sample.dss.tsv"))?
        .read_to_string(&mut dss)?;
    assert!(dss.contains("chr1\t2\t3\t2"));
    assert!(!dss.contains("\t0\t0"));
    let mut bed = String::new();
    fs::File::open(out_prefix.parent().unwrap().join("sample.bedmethyl.tsv"))?
        .read_to_string(&mut bed)?;
    assert!(bed.contains("chr1\t1\t2\tm"));
    Ok(())
}

#[test]
fn wgmeth_bins_do_not_double_count() -> Result<()> {
    let dir = make_tempdir();
    let fasta = write_fasta(&dir, "ACGCGTACGTACGT")?;
    let mut header = Header::new();
    header.push_record(
        HeaderRecord::new(b"SQ")
            .push_tag(b"SN", &"chr1")
            .push_tag(b"LN", &14),
    );
    let rec = record_with_tags(
        &header,
        "wg4\t16\tchr1\t1\t60\t5M\t*\t0\t0\tACGCG\tIIIII",
        |rec| {
            rec.push_aux(b"MM", Aux::String("C+m,0;")).unwrap();
            let ml = vec![255u8];
            rec.push_aux(b"ML", Aux::ArrayU8((&ml[..]).into())).unwrap();
        },
    );
    let bam = write_bam(&dir, vec![rec])?;
    let out_prefix = dir.path().join("sample2");
    let fasta_reader = rust_htslib::faidx::Reader::from_path(&fasta)?;
    methylartist_core::aggregate::whole_genome::run_wgmeth(
        bam.to_str().unwrap(),
        Some(&fasta_reader),
        Some(fasta.to_str().unwrap()),
        out_prefix.to_str().unwrap(),
        &[methylartist_core::aggregate::whole_genome::WgMethFormat::Dss],
        methylartist_core::aggregate::whole_genome::WgMethOptions {
            bin_size: 2,
            region_filter:
                methylartist_core::bam::meth_iter::RegionFilterMode::StrictCallWithinRegion,
            mod_code: Some('m'),
            motif: Some("CG".to_string()),
            motifsize: 2,
            meth_thresh: 0.8,
            can_thresh: 0.8,
            threads: 1,
            summary: false,
        },
    )?;
    let mut dss = String::new();
    fs::File::open(out_prefix.parent().unwrap().join("sample2.dss.tsv"))?
        .read_to_string(&mut dss)?;
    assert_eq!(dss.lines().count(), 2);
    Ok(())
}

#[test]
fn wgmeth_bin_size_zero_errors() -> Result<()> {
    let dir = make_tempdir();
    let fasta = write_fasta(&dir, "ACGCGTACGTACGT")?;
    let mut header = Header::new();
    header.push_record(
        HeaderRecord::new(b"SQ")
            .push_tag(b"SN", &"chr1")
            .push_tag(b"LN", &14),
    );
    let rec = record_with_tags(
        &header,
        "wg5\t0\tchr1\t1\t60\t5M\t*\t0\t0\tACGCG\tIIIII",
        |rec| {
            rec.push_aux(b"MM", Aux::String("C+m,0;")).unwrap();
            let ml = vec![255u8];
            rec.push_aux(b"ML", Aux::ArrayU8((&ml[..]).into())).unwrap();
        },
    );
    let bam = write_bam(&dir, vec![rec])?;
    let fasta_reader = rust_htslib::faidx::Reader::from_path(&fasta)?;
    let err = methylartist_core::aggregate::whole_genome::run_wgmeth(
        bam.to_str().unwrap(),
        Some(&fasta_reader),
        Some(fasta.to_str().unwrap()),
        dir.path().join("z").to_str().unwrap(),
        &[methylartist_core::aggregate::whole_genome::WgMethFormat::Dss],
        methylartist_core::aggregate::whole_genome::WgMethOptions {
            bin_size: 0,
            region_filter:
                methylartist_core::bam::meth_iter::RegionFilterMode::StrictCallWithinRegion,
            mod_code: Some('m'),
            motif: Some("CG".to_string()),
            motifsize: 2,
            meth_thresh: 0.8,
            can_thresh: 0.8,
            threads: 1,
            summary: false,
        },
    );
    assert!(err.is_err());
    Ok(())
}

#[test]
fn wgmeth_threads_match_serial_and_parallel() -> Result<()> {
    let dir = make_tempdir();
    let fasta = write_fasta(&dir, "ACGCGTACGTACGT")?;
    let mut header = Header::new();
    header.push_record(
        HeaderRecord::new(b"SQ")
            .push_tag(b"SN", &"chr1")
            .push_tag(b"LN", &14),
    );
    let rec = record_with_tags(
        &header,
        "wg6\t0\tchr1\t1\t60\t5M\t*\t0\t0\tACGCG\tIIIII",
        |rec| {
            rec.push_aux(b"MM", Aux::String("C+m,0;")).unwrap();
            let ml = vec![255u8];
            rec.push_aux(b"ML", Aux::ArrayU8((&ml[..]).into())).unwrap();
        },
    );
    let bam = write_bam(&dir, vec![rec])?;
    let fasta_reader = rust_htslib::faidx::Reader::from_path(&fasta)?;
    let serial = dir.path().join("serial");
    let parallel = dir.path().join("parallel");
    methylartist_core::aggregate::whole_genome::run_wgmeth(
        bam.to_str().unwrap(),
        Some(&fasta_reader),
        Some(fasta.to_str().unwrap()),
        serial.to_str().unwrap(),
        &[methylartist_core::aggregate::whole_genome::WgMethFormat::Dss],
        methylartist_core::aggregate::whole_genome::WgMethOptions {
            bin_size: 2,
            region_filter:
                methylartist_core::bam::meth_iter::RegionFilterMode::StrictCallWithinRegion,
            mod_code: Some('m'),
            motif: Some("CG".to_string()),
            motifsize: 2,
            meth_thresh: 0.8,
            can_thresh: 0.8,
            threads: 1,
            summary: false,
        },
    )?;
    methylartist_core::aggregate::whole_genome::run_wgmeth(
        bam.to_str().unwrap(),
        Some(&fasta_reader),
        Some(fasta.to_str().unwrap()),
        parallel.to_str().unwrap(),
        &[methylartist_core::aggregate::whole_genome::WgMethFormat::Dss],
        methylartist_core::aggregate::whole_genome::WgMethOptions {
            bin_size: 2,
            region_filter:
                methylartist_core::bam::meth_iter::RegionFilterMode::StrictCallWithinRegion,
            mod_code: Some('m'),
            motif: Some("CG".to_string()),
            motifsize: 2,
            meth_thresh: 0.8,
            can_thresh: 0.8,
            threads: 2,
            summary: false,
        },
    )?;
    let serial_tsv = fs::read_to_string(serial.with_extension("dss.tsv"))?;
    let parallel_tsv = fs::read_to_string(parallel.with_extension("dss.tsv"))?;
    assert_eq!(serial_tsv, parallel_tsv);
    Ok(())
}

#[test]
fn wgmeth_threads_match_serial_and_parallel_bedmethyl() -> Result<()> {
    let dir = make_tempdir();
    let fasta = write_fasta(&dir, "ACGCGTACGTACGT")?;
    let mut header = Header::new();
    header.push_record(
        HeaderRecord::new(b"SQ")
            .push_tag(b"SN", &"chr1")
            .push_tag(b"LN", &14),
    );
    let rec = record_with_tags(
        &header,
        "wg7\t0\tchr1\t1\t60\t5M\t*\t0\t0\tACGCG\tIIIII",
        |rec| {
            rec.push_aux(b"MM", Aux::String("C+m,0;")).unwrap();
            let ml = vec![255u8];
            rec.push_aux(b"ML", Aux::ArrayU8((&ml[..]).into())).unwrap();
        },
    );
    let bam = write_bam(&dir, vec![rec])?;
    let fasta_reader = rust_htslib::faidx::Reader::from_path(&fasta)?;
    let serial = dir.path().join("serial_bed");
    let parallel = dir.path().join("parallel_bed");
    methylartist_core::aggregate::whole_genome::run_wgmeth(
        bam.to_str().unwrap(),
        Some(&fasta_reader),
        Some(fasta.to_str().unwrap()),
        serial.to_str().unwrap(),
        &[methylartist_core::aggregate::whole_genome::WgMethFormat::BedMethyl],
        methylartist_core::aggregate::whole_genome::WgMethOptions {
            bin_size: 2,
            region_filter:
                methylartist_core::bam::meth_iter::RegionFilterMode::StrictCallWithinRegion,
            mod_code: Some('m'),
            motif: Some("CG".to_string()),
            motifsize: 2,
            meth_thresh: 0.8,
            can_thresh: 0.8,
            threads: 1,
            summary: false,
        },
    )?;
    methylartist_core::aggregate::whole_genome::run_wgmeth(
        bam.to_str().unwrap(),
        Some(&fasta_reader),
        Some(fasta.to_str().unwrap()),
        parallel.to_str().unwrap(),
        &[methylartist_core::aggregate::whole_genome::WgMethFormat::BedMethyl],
        methylartist_core::aggregate::whole_genome::WgMethOptions {
            bin_size: 2,
            region_filter:
                methylartist_core::bam::meth_iter::RegionFilterMode::StrictCallWithinRegion,
            mod_code: Some('m'),
            motif: Some("CG".to_string()),
            motifsize: 2,
            meth_thresh: 0.8,
            can_thresh: 0.8,
            threads: 2,
            summary: false,
        },
    )?;
    let serial_tsv = fs::read_to_string(serial.with_extension("bedmethyl.tsv"))?;
    let parallel_tsv = fs::read_to_string(parallel.with_extension("bedmethyl.tsv"))?;
    assert_eq!(serial_tsv, parallel_tsv);
    Ok(())
}

#[test]
fn wgmeth_preserves_bam_header_contig_order() -> Result<()> {
    let dir = make_tempdir();
    let fasta = dir.path().join("ref.fa");
    fs::write(&fasta, ">chr2\nACGCGTACGTACGT\n>chr1\nACGCGTACGTACGT\n")?;
    rust_htslib::faidx::build(&fasta).map_err(|e| anyhow::anyhow!(e.to_string()))?;
    let mut header = Header::new();
    header.push_record(
        HeaderRecord::new(b"SQ")
            .push_tag(b"SN", &"chr2")
            .push_tag(b"LN", &14),
    );
    header.push_record(
        HeaderRecord::new(b"SQ")
            .push_tag(b"SN", &"chr1")
            .push_tag(b"LN", &14),
    );
    let rec1 = record_with_tags(
        &header,
        "wg8\t0\tchr2\t1\t60\t5M\t*\t0\t0\tACGCG\tIIIII",
        |rec| {
            rec.push_aux(b"MM", Aux::String("C+m,0;")).unwrap();
            let ml = vec![255u8];
            rec.push_aux(b"ML", Aux::ArrayU8((&ml[..]).into())).unwrap();
        },
    );
    let rec2 = record_with_tags(
        &header,
        "wg9\t0\tchr1\t1\t60\t5M\t*\t0\t0\tACGCG\tIIIII",
        |rec| {
            rec.push_aux(b"MM", Aux::String("C+m,0;")).unwrap();
            let ml = vec![255u8];
            rec.push_aux(b"ML", Aux::ArrayU8((&ml[..]).into())).unwrap();
        },
    );
    let bam_path = dir.path().join("header_order.bam");
    {
        let mut writer = Writer::from_path(&bam_path, &header, Format::Bam)?;
        writer.write(&rec1)?;
        writer.write(&rec2)?;
    }
    rust_htslib::bam::index::build(
        &bam_path,
        None::<&std::path::PathBuf>,
        rust_htslib::bam::index::Type::Bai,
        1,
    )?;
    let out_prefix = dir.path().join("order");
    let fasta_reader = rust_htslib::faidx::Reader::from_path(&fasta)?;
    methylartist_core::aggregate::whole_genome::run_wgmeth(
        bam_path.to_str().unwrap(),
        Some(&fasta_reader),
        Some(fasta.to_str().unwrap()),
        out_prefix.to_str().unwrap(),
        &[methylartist_core::aggregate::whole_genome::WgMethFormat::Dss],
        methylartist_core::aggregate::whole_genome::WgMethOptions {
            bin_size: 20,
            region_filter:
                methylartist_core::bam::meth_iter::RegionFilterMode::StrictCallWithinRegion,
            mod_code: Some('m'),
            motif: Some("CG".to_string()),
            motifsize: 2,
            meth_thresh: 0.8,
            can_thresh: 0.8,
            threads: 2,
            summary: false,
        },
    )?;
    let dss = fs::read_to_string(out_prefix.with_extension("dss.tsv"))?;
    let rows: Vec<&str> = dss.lines().skip(1).collect();
    assert!(rows[0].starts_with("chr2\t"));
    assert!(rows[1].starts_with("chr1\t"));
    Ok(())
}
