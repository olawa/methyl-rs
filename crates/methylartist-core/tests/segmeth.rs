use anyhow::Result;
use flate2::{write::GzEncoder, Compression};
use methylartist_core::aggregate::segment::{
    compute_density_audit, parse_bed_segments, run_segmeth, summarize_segment_calls,
    DensityAuditOptions, DensityReason, SegMethInput, SegMethOptions, SegMethPhase, Segment,
    SegmentClassOptions, SegmentOutputFormat,
};
use methylartist_core::calls::{MethCall, MethState};
use methylartist_core::test_utils::{make_tempdir, record_with_tags, write_bam, write_fasta};
use rust_htslib::bam::header::HeaderRecord;
use rust_htslib::bam::record::Aux;
use rust_htslib::bam::Header;
use std::collections::HashSet;
use std::fs;
use std::io::Write;
use std::sync::Arc;

fn call(read: &str, pos0: u64, state: MethState, hp: Option<u8>, mod_code: char) -> MethCall {
    MethCall {
        read_name: Arc::from(read.to_string()),
        chrom: Arc::from("chr1"),
        pos0,
        prob_mod: 0.9,
        state,
        mod_code,
        hp,
        is_reverse: false,
        is_primary: true,
    }
}

fn opts(phase: SegMethPhase) -> SegMethOptions {
    SegMethOptions {
        input: SegMethInput::Bam,
        mod_code: Some('m'),
        motif: None,
        motifsize: 2,
        meth_thresh: 0.8,
        can_thresh: 0.8,
        phase,
        class: SegmentClassOptions::default(),
        audit: DensityAuditOptions::default(),
        output_format: SegmentOutputFormat::Native,
        genomic_windows: None,
        summary: false,
    }
}

fn class_opts(high: f64, low: f64, min_calls: u32) -> SegmentClassOptions {
    SegmentClassOptions {
        high_meth_fraction: high,
        low_meth_fraction: low,
        min_informative_calls_per_read: min_calls,
    }
}

fn audit_opts(
    min_motif_count: Option<u64>,
    min_informative_calls: Option<u64>,
    min_informative_reads: Option<u64>,
    min_called_motif_fraction: Option<f64>,
) -> DensityAuditOptions {
    DensityAuditOptions {
        min_motif_count,
        min_informative_calls,
        min_informative_reads,
        min_called_motif_fraction,
    }
}

#[test]
fn segment_summary_counts_reads_and_calls() {
    let segment = Segment {
        chrom: Arc::from("chr1"),
        start: 0,
        end: 10,
        name: Some(Arc::from("seg1")),
        strand: Some('+'),
    };
    let stats = summarize_segment_calls(
        &segment,
        &opts(SegMethPhase::All),
        vec![
            call("r1", 1, MethState::Modified, None, 'm'),
            call("r2", 1, MethState::Modified, None, 'm'),
            call("r3", 1, MethState::Canonical, None, 'm'),
        ],
    );
    assert_eq!(stats.methylated_calls, 2);
    assert_eq!(stats.canonical_calls, 1);
    assert_eq!(stats.informative_calls, 3);
    assert_eq!(stats.read_count, 3);
    assert_eq!(stats.highmeth_read_count, 2);
    assert_eq!(stats.lowmeth_read_count, 1);
    assert_eq!(stats.methylation_fraction, Some(2.0 / 3.0));
}

#[test]
fn segment_summary_deduplicates_reads_for_read_counts() {
    let segment = Segment {
        chrom: Arc::from("chr1"),
        start: 0,
        end: 10,
        name: None,
        strand: None,
    };
    let stats = summarize_segment_calls(
        &segment,
        &opts(SegMethPhase::All),
        vec![
            call("r1", 1, MethState::Modified, None, 'm'),
            call("r1", 3, MethState::Modified, None, 'm'),
            call("r1", 5, MethState::Canonical, None, 'm'),
        ],
    );
    assert_eq!(stats.read_count, 1);
    assert_eq!(stats.methylated_calls, 2);
    assert_eq!(stats.canonical_calls, 1);
    assert_eq!(stats.mixed_read_count, 1);
}

#[test]
fn segment_summary_tracks_ambiguous_only_reads() {
    let segment = Segment {
        chrom: Arc::from("chr1"),
        start: 0,
        end: 10,
        name: None,
        strand: None,
    };
    let stats = summarize_segment_calls(
        &segment,
        &opts(SegMethPhase::All),
        vec![call("r1", 1, MethState::Ambiguous, None, 'm')],
    );
    assert_eq!(stats.ambiguous_calls, 1);
    assert_eq!(stats.ambiguous_read_count, 1);
    assert_eq!(stats.ambiguous_only_read_count, 1);
    assert_eq!(stats.informative_calls, 0);
    assert_eq!(stats.methylation_fraction, None);
}

#[test]
fn segment_summary_filters_phase_and_mod() {
    let segment = Segment {
        chrom: Arc::from("chr1"),
        start: 0,
        end: 10,
        name: None,
        strand: None,
    };
    let stats = summarize_segment_calls(
        &segment,
        &opts(SegMethPhase::Hp1),
        vec![
            call("r1", 1, MethState::Modified, Some(1), 'm'),
            call("r2", 1, MethState::Modified, Some(2), 'm'),
            call("r3", 1, MethState::Modified, Some(1), 'h'),
        ],
    );
    assert_eq!(stats.read_count, 1);
    assert_eq!(stats.methylated_calls, 1);
    assert_eq!(stats.mod_code, 'm');
    assert_eq!(stats.phase, SegMethPhase::Hp1);
}

#[test]
fn segment_classification_labels_read_profiles() {
    let segment = Segment {
        chrom: Arc::from("chr1"),
        start: 0,
        end: 10,
        name: None,
        strand: None,
    };
    let opts = SegMethOptions {
        input: SegMethInput::Bam,
        mod_code: Some('m'),
        motif: None,
        motifsize: 2,
        meth_thresh: 0.8,
        can_thresh: 0.8,
        phase: SegMethPhase::All,
        class: class_opts(0.8, 0.2, 2),
        audit: DensityAuditOptions::default(),
        output_format: SegmentOutputFormat::Native,
        genomic_windows: None,
        summary: false,
    };
    let stats = summarize_segment_calls(
        &segment,
        &opts,
        vec![
            call("high", 1, MethState::Modified, None, 'm'),
            call("high", 3, MethState::Modified, None, 'm'),
            call("low", 1, MethState::Canonical, None, 'm'),
            call("low", 3, MethState::Canonical, None, 'm'),
            call("mixed", 1, MethState::Modified, None, 'm'),
            call("mixed", 3, MethState::Canonical, None, 'm'),
            call("amb", 1, MethState::Ambiguous, None, 'm'),
            call("weak", 1, MethState::Modified, None, 'm'),
        ],
    );
    assert_eq!(stats.highmeth_read_count, 1);
    assert_eq!(stats.lowmeth_read_count, 1);
    assert_eq!(stats.mixed_read_count, 1);
    assert_eq!(stats.ambiguous_only_read_count, 1);
    assert_eq!(stats.weak_read_count, 1);
    assert_eq!(stats.informative_read_count, 4);
}

#[test]
fn compat_read_counts_match_python_fraction_rules() {
    let segment = Segment {
        chrom: Arc::from("chr1"),
        start: 0,
        end: 10,
        name: None,
        strand: None,
    };
    let stats = summarize_segment_calls(
        &segment,
        &opts(SegMethPhase::All),
        vec![
            call("high", 1, MethState::Modified, None, 'm'),
            call("low", 1, MethState::Canonical, None, 'm'),
            call("amb", 1, MethState::Ambiguous, None, 'm'),
        ],
    );
    assert_eq!(stats.compat_highmeth_read_count, 1);
    assert_eq!(stats.compat_lowmeth_read_count, 2);
}

#[test]
fn weak_read_below_threshold_is_classified_weak() {
    let segment = Segment {
        chrom: Arc::from("chr1"),
        start: 0,
        end: 10,
        name: None,
        strand: None,
    };
    let opts = SegMethOptions {
        input: SegMethInput::Bam,
        mod_code: Some('m'),
        motif: None,
        motifsize: 2,
        meth_thresh: 0.8,
        can_thresh: 0.8,
        phase: SegMethPhase::All,
        class: class_opts(0.8, 0.2, 2),
        audit: DensityAuditOptions::default(),
        output_format: SegmentOutputFormat::Native,
        genomic_windows: None,
        summary: false,
    };
    let stats = summarize_segment_calls(
        &segment,
        &opts,
        vec![call("weak", 1, MethState::Modified, None, 'm')],
    );
    assert_eq!(stats.weak_read_count, 1);
    assert_eq!(stats.informative_read_count, 1);
}

#[test]
fn density_audit_counts_exact_and_overlapping_motifs() -> Result<()> {
    let dir = make_tempdir();
    let fasta = write_fasta(&dir, "AAAA")?;
    let segment = Segment {
        chrom: Arc::from("chr1"),
        start: 0,
        end: 4,
        name: None,
        strand: None,
    };
    let opts = SegMethOptions {
        input: SegMethInput::Bam,
        mod_code: Some('m'),
        motif: Some("AAA".to_string()),
        motifsize: 3,
        meth_thresh: 0.8,
        can_thresh: 0.8,
        phase: SegMethPhase::All,
        class: SegmentClassOptions::default(),
        audit: DensityAuditOptions::default(),
        output_format: SegmentOutputFormat::Native,
        genomic_windows: None,
        summary: false,
    };
    let audit = compute_density_audit(
        &segment,
        Some(&rust_htslib::faidx::Reader::from_path(&fasta)?),
        &opts,
        &HashSet::new(),
        0,
        0,
    )?;
    assert_eq!(audit.motif_count, 2);
    assert_eq!(audit.called_motif_count, 0);
    Ok(())
}

#[test]
fn density_audit_uses_unique_informative_positions() -> Result<()> {
    let segment = Segment {
        chrom: Arc::from("chr1"),
        start: 0,
        end: 10,
        name: None,
        strand: None,
    };
    let opts = SegMethOptions {
        input: SegMethInput::Bam,
        mod_code: Some('m'),
        motif: Some("CG".to_string()),
        motifsize: 2,
        meth_thresh: 0.8,
        can_thresh: 0.8,
        phase: SegMethPhase::All,
        class: SegmentClassOptions::default(),
        audit: DensityAuditOptions::default(),
        output_format: SegmentOutputFormat::Native,
        genomic_windows: None,
        summary: false,
    };
    let mut positions = HashSet::new();
    positions.insert(1);
    positions.insert(3);
    positions.insert(3);
    let audit = compute_density_audit(&segment, None, &opts, &positions, 3, 2)?;
    assert_eq!(audit.called_motif_count, 2);
    Ok(())
}

#[test]
fn density_audit_threshold_reasons_are_reported() -> Result<()> {
    let dir = make_tempdir();
    let fasta = write_fasta(&dir, "CGCG")?;
    let segment = Segment {
        chrom: Arc::from("chr1"),
        start: 0,
        end: 4,
        name: None,
        strand: None,
    };
    let mut positions = HashSet::new();
    positions.insert(1);
    let mut opts = SegMethOptions {
        input: SegMethInput::Bam,
        mod_code: Some('m'),
        motif: Some("CG".to_string()),
        motifsize: 2,
        meth_thresh: 0.8,
        can_thresh: 0.8,
        phase: SegMethPhase::All,
        class: SegmentClassOptions::default(),
        audit: audit_opts(Some(3), Some(5), Some(3), Some(0.6)),
        output_format: SegmentOutputFormat::Native,
        genomic_windows: None,
        summary: false,
    };
    let audit = compute_density_audit(
        &segment,
        Some(&rust_htslib::faidx::Reader::from_path(&fasta)?),
        &opts,
        &positions,
        1,
        1,
    )?;
    assert_eq!(audit.density_filter_reason, DensityReason::LowMotifCount);
    assert!(!audit.passes_density_filter);

    opts.audit.min_motif_count = Some(1);
    let audit = compute_density_audit(
        &segment,
        Some(&rust_htslib::faidx::Reader::from_path(&fasta)?),
        &opts,
        &positions,
        1,
        1,
    )?;
    assert_eq!(
        audit.density_filter_reason,
        DensityReason::LowInformativeCalls
    );

    opts.audit.min_informative_calls = Some(1);
    opts.audit.min_informative_reads = Some(2);
    let audit = compute_density_audit(
        &segment,
        Some(&rust_htslib::faidx::Reader::from_path(&fasta)?),
        &opts,
        &positions,
        1,
        1,
    )?;
    assert_eq!(
        audit.density_filter_reason,
        DensityReason::LowInformativeReads
    );

    opts.audit.min_informative_reads = Some(1);
    opts.audit.min_called_motif_fraction = Some(0.9);
    let audit = compute_density_audit(
        &segment,
        Some(&rust_htslib::faidx::Reader::from_path(&fasta)?),
        &opts,
        &positions,
        1,
        1,
    )?;
    assert_eq!(
        audit.density_filter_reason,
        DensityReason::LowCalledMotifFraction
    );
    Ok(())
}

#[test]
fn density_audit_reports_no_motifs_when_required() -> Result<()> {
    let segment = Segment {
        chrom: Arc::from("chr1"),
        start: 0,
        end: 10,
        name: None,
        strand: None,
    };
    let opts = SegMethOptions {
        input: SegMethInput::Bam,
        mod_code: Some('m'),
        motif: Some("CG".to_string()),
        motifsize: 2,
        meth_thresh: 0.8,
        can_thresh: 0.8,
        phase: SegMethPhase::All,
        class: SegmentClassOptions::default(),
        audit: audit_opts(Some(1), None, None, None),
        output_format: SegmentOutputFormat::Native,
        genomic_windows: None,
        summary: false,
    };
    let audit = compute_density_audit(&segment, None, &opts, &HashSet::new(), 0, 0)?;
    assert_eq!(audit.density_filter_reason, DensityReason::NoMotifs);
    assert!(!audit.passes_density_filter);
    Ok(())
}

#[test]
fn parse_bed_preserves_input_order() -> Result<()> {
    let dir = make_tempdir();
    let bed = dir.path().join("segments.bed");
    fs::write(&bed, "chr1\t10\t20\tsegA\t0\t+\nchr1\t30\t40\tsegB\t0\t-\n")?;
    let segments = parse_bed_segments(bed.to_str().unwrap())?;
    assert_eq!(segments.len(), 2);
    assert_eq!(segments[0].start, 10);
    assert_eq!(segments[1].name.as_deref(), Some("segB"));
    assert_eq!(segments[1].strand, Some('-'));
    Ok(())
}

#[test]
fn segmeth_writes_zero_rows_for_empty_segments() -> Result<()> {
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
        "r1\t16\tchr1\t1\t60\t5M\t*\t0\t0\tACGCG\tIIIII",
        |rec| {
            rec.push_aux(b"MM", Aux::String("C+m,0;")).unwrap();
            let ml = vec![255u8];
            rec.push_aux(b"ML", Aux::ArrayU8((&ml[..]).into())).unwrap();
        },
    );
    let bam = write_bam(&dir, vec![rec])?;
    let bed = dir.path().join("segments.bed");
    fs::write(&bed, "chr1\t0\t1\tseg1\t0\t+\n")?;
    let out = dir.path().join("out.tsv");
    run_segmeth(
        bam.to_str().unwrap(),
        Some(&rust_htslib::faidx::Reader::from_path(&fasta)?),
        Some(fasta.to_str().unwrap()),
        Some(bed.to_str().unwrap()),
        None,
        out.to_str().unwrap(),
        1,
        SegMethOptions {
            input: SegMethInput::Bam,
            mod_code: Some('m'),
            motif: Some("CG".to_string()),
            motifsize: 2,
            meth_thresh: 0.8,
            can_thresh: 0.8,
            phase: SegMethPhase::All,
            class: SegmentClassOptions::default(),
            audit: DensityAuditOptions::default(),
            output_format: SegmentOutputFormat::Native,
            genomic_windows: None,
            summary: false,
        },
    )?;
    let tsv = fs::read_to_string(&out)?;
    let row = tsv.lines().nth(1).unwrap();
    let fields: Vec<&str> = row.split('\t').collect();
    assert_eq!(fields.len(), 26);
    assert_eq!(fields[3], "seg1");
    assert_eq!(fields[10], "0");
    assert_eq!(fields[20], "NA");
    assert_eq!(fields[21], "0");
    assert_eq!(fields[22], "0");
    assert_eq!(fields[23], "NA");
    assert_eq!(fields[24], "true");
    assert_eq!(fields[25], "PASS");
    Ok(())
}

fn thread_test_inputs() -> Result<(tempfile::TempDir, std::path::PathBuf, std::path::PathBuf)> {
    let dir = make_tempdir();
    let mut header = Header::new();
    header.push_record(
        HeaderRecord::new(b"SQ")
            .push_tag(b"SN", &"chr1")
            .push_tag(b"LN", &200),
    );
    let modified = record_with_tags(
        &header,
        "mod\t0\tchr1\t1\t60\t5M\t*\t0\t0\tACGCG\tIIIII",
        |rec| {
            rec.push_aux(b"MM", Aux::String("C+m,0;")).unwrap();
            let ml = vec![255u8];
            rec.push_aux(b"ML", Aux::ArrayU8((&ml[..]).into())).unwrap();
        },
    );
    let canonical = record_with_tags(
        &header,
        "can\t0\tchr1\t21\t60\t5M\t*\t0\t0\tACGCG\tIIIII",
        |rec| {
            rec.push_aux(b"MM", Aux::String("C+m,0;")).unwrap();
            let ml = vec![0u8];
            rec.push_aux(b"ML", Aux::ArrayU8((&ml[..]).into())).unwrap();
        },
    );
    let bam = write_bam(&dir, vec![modified, canonical])?;
    let bed = dir.path().join("segments.bed");
    fs::write(&bed, "chr1\t20\t40\tsegB\t0\t+\nchr1\t0\t10\tsegA\t0\t+\n")?;
    Ok((dir, bam, bed))
}

fn run_threaded_segmeth(
    bam: &std::path::Path,
    bed: &std::path::Path,
    out: &std::path::Path,
    format: SegmentOutputFormat,
    threads: usize,
) -> Result<()> {
    run_segmeth(
        bam.to_str().unwrap(),
        None,
        None,
        Some(bed.to_str().unwrap()),
        None,
        out.to_str().unwrap(),
        threads,
        SegMethOptions {
            input: SegMethInput::Bam,
            mod_code: Some('m'),
            motif: None,
            motifsize: 2,
            meth_thresh: 0.8,
            can_thresh: 0.8,
            phase: SegMethPhase::All,
            class: SegmentClassOptions::default(),
            audit: DensityAuditOptions::default(),
            output_format: format,
            genomic_windows: None,
            summary: false,
        },
    )
}

#[test]
fn segmeth_threads_preserve_native_output_order() -> Result<()> {
    let (dir, bam, bed) = thread_test_inputs()?;
    let out1 = dir.path().join("serial.tsv");
    let out2 = dir.path().join("parallel.tsv");
    run_threaded_segmeth(&bam, &bed, &out1, SegmentOutputFormat::Native, 1)?;
    run_threaded_segmeth(&bam, &bed, &out2, SegmentOutputFormat::Native, 2)?;
    let serial = fs::read_to_string(&out1)?;
    let parallel = fs::read_to_string(&out2)?;
    assert_eq!(serial, parallel);
    let rows: Vec<&str> = parallel.lines().skip(1).collect();
    assert!(rows[0].contains("\tsegB\t"));
    assert!(rows[1].contains("\tsegA\t"));
    Ok(())
}

#[test]
fn segmeth_threads_preserve_compat_output() -> Result<()> {
    let (dir, bam, bed) = thread_test_inputs()?;
    let out1 = dir.path().join("serial_compat.tsv");
    let out2 = dir.path().join("parallel_compat.tsv");
    run_threaded_segmeth(
        &bam,
        &bed,
        &out1,
        SegmentOutputFormat::MethylartistCompat,
        1,
    )?;
    run_threaded_segmeth(
        &bam,
        &bed,
        &out2,
        SegmentOutputFormat::MethylartistCompat,
        2,
    )?;
    let serial = fs::read_to_string(&out1)?;
    let parallel = fs::read_to_string(&out2)?;
    assert_eq!(serial, parallel);
    Ok(())
}

#[test]
fn segmeth_threads_zero_errors() -> Result<()> {
    let (dir, bam, bed) = thread_test_inputs()?;
    let out = dir.path().join("bad.tsv");
    let err = run_threaded_segmeth(&bam, &bed, &out, SegmentOutputFormat::Native, 0)
        .expect_err("expected zero-thread error");
    assert!(err.to_string().contains("--threads must be >= 1"));
    Ok(())
}

#[test]
fn bedmethyl_genomic_windows_stream_once_and_aggregate_bins() -> Result<()> {
    let dir = make_tempdir();
    let fasta = write_fasta(&dir, "ACGCGTACGTACGTACGCGT")?;
    let bedmethyl = dir.path().join("calls.bedmethyl.gz");
    {
        let file = fs::File::create(&bedmethyl)?;
        let mut encoder = GzEncoder::new(file, Compression::default());
        encoder.write_all(
            b"chr1\t1\t2\tm\t0\t.\t1\t2\t255,0,0\t10\t80\n\
              chr1\t2\t3\tm\t0\t.\t2\t3\t255,0,0\t5\t20\n\
              chr1\t12\t13\tm\t0\t.\t12\t13\t255,0,0\t4\t50\n",
        )?;
        encoder.finish()?;
    }

    let out = dir.path().join("windows.tsv");
    run_segmeth(
        bedmethyl.to_str().unwrap(),
        Some(&rust_htslib::faidx::Reader::from_path(&fasta)?),
        Some(fasta.to_str().unwrap()),
        None,
        None,
        out.to_str().unwrap(),
        1,
        SegMethOptions {
            input: SegMethInput::BedMethyl,
            mod_code: Some('m'),
            motif: None,
            motifsize: 2,
            meth_thresh: 0.8,
            can_thresh: 0.8,
            phase: SegMethPhase::All,
            class: SegmentClassOptions::default(),
            audit: DensityAuditOptions::default(),
            output_format: SegmentOutputFormat::Native,
            genomic_windows: Some(10),
            summary: false,
        },
    )?;

    let tsv = fs::read_to_string(out)?;
    let rows: Vec<Vec<&str>> = tsv
        .lines()
        .skip(1)
        .map(|line| line.split('\t').collect())
        .collect();
    assert_eq!(rows.len(), 2);
    assert_eq!(rows[0][1], "0");
    assert_eq!(rows[0][2], "10");
    assert_eq!(rows[0][6], "9");
    assert_eq!(rows[0][7], "6");
    assert_eq!(rows[0][9], "15");
    assert_eq!(rows[0][10], "15");
    assert_eq!(rows[1][1], "10");
    assert_eq!(rows[1][2], "20");
    assert_eq!(rows[1][6], "2");
    assert_eq!(rows[1][7], "2");
    assert_eq!(rows[1][9], "4");
    Ok(())
}
