use anyhow::Result;
use rust_htslib::bam::header::HeaderRecord;
use rust_htslib::bam::{self, Format, Header, Writer};
use std::fs;
use std::path::PathBuf;
use tempfile::TempDir;

pub fn make_tempdir() -> TempDir {
    tempfile::tempdir().expect("tempdir")
}

pub fn write_fasta(dir: &TempDir, seq: &str) -> Result<PathBuf> {
    let path = dir.path().join("ref.fa");
    fs::write(&path, format!(">chr1\n{}\n", seq))?;
    rust_htslib::faidx::build(&path).map_err(|e| anyhow::anyhow!(e.to_string()))?;
    Ok(path)
}

pub fn sam_to_record(header: &Header, sam: &str) -> bam::Record {
    let mut hv = bam::HeaderView::from_header(header);
    bam::Record::from_sam(&mut hv, sam.as_bytes()).expect("sam record")
}

pub fn write_bam(dir: &TempDir, records: Vec<bam::Record>) -> Result<PathBuf> {
    let path = dir.path().join("reads.bam");
    let mut header = Header::new();
    header.push_record(
        HeaderRecord::new(b"SQ")
            .push_tag(b"SN", &"chr1")
            .push_tag(b"LN", &200),
    );
    {
        let mut writer = Writer::from_path(&path, &header, Format::Bam)?;
        for rec in records {
            writer.write(&rec)?;
        }
    }
    bam::index::build(&path, None::<&PathBuf>, bam::index::Type::Bai, 1)?;
    Ok(path)
}

#[allow(dead_code)]
pub fn record_with_tags<F>(header: &Header, sam: &str, f: F) -> bam::Record
where
    F: FnOnce(&mut bam::Record),
{
    let mut rec = sam_to_record(header, sam);
    f(&mut rec);
    rec
}
