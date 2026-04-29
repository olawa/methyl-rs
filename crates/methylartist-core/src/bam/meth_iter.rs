//! Streaming methylation-call extraction shared by `dump-calls` and `wgmeth`.
//!
//! `RegionFilterMode::AllowCallsOutsideFetchRegion` mirrors the Python
//! `parse_methbam()` behavior, where the fetched read region is used as a
//! selection hint but projected calls may fall slightly outside the requested
//! interval after reverse-strand motif adjustment.
//! `RegionFilterMode::StrictCallWithinRegion` is useful for aggregation layers
//! that need explicit ownership of positions.

use crate::bam::cigar_map::query_to_ref_map;
use crate::bam::mm_ml::{parse_mm, split_ml};
use crate::calls::{MethCall, MethState};
use crate::fasta::motif::rc;
use anyhow::Result;
use rust_htslib::bam::{self, Read};
use std::str;
use std::sync::Arc;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RegionFilterMode {
    AllowCallsOutsideFetchRegion,
    StrictCallWithinRegion,
}

enum BamHandle<'a> {
    Owned(bam::IndexedReader),
    Borrowed(&'a mut bam::IndexedReader),
}

impl<'a> BamHandle<'a> {
    fn header(&self) -> &bam::HeaderView {
        match self {
            BamHandle::Owned(reader) => reader.header(),
            BamHandle::Borrowed(reader) => reader.header(),
        }
    }

    fn fetch(&mut self, tid: u32, start: u64, end: u64) -> Result<()> {
        match self {
            BamHandle::Owned(reader) => {
                reader.fetch((tid, start, end))?;
            }
            BamHandle::Borrowed(reader) => {
                (*reader).fetch((tid, start, end))?;
            }
        }
        Ok(())
    }

    fn read(&mut self, rec: &mut bam::Record) -> Option<Result<()>> {
        match self {
            BamHandle::Owned(reader) => reader.read(rec).map(|r| r.map_err(Into::into)),
            BamHandle::Borrowed(reader) => (*reader).read(rec).map(|r| r.map_err(Into::into)),
        }
    }
}

pub struct MethCallReader<'a> {
    bam: BamHandle<'a>,
    rec_buf: bam::Record,
    chrom: Arc<str>,
    start: u64,
    end: u64,
    motifsize: usize,
    meth_thresh: f32,
    can_thresh: f32,
    restrict_motifs: Option<Vec<String>>,
    restrict_ref: Option<&'a rust_htslib::faidx::Reader>,
    primary_only: bool,
    hp_capture: bool,
    reads: Option<&'a std::collections::HashSet<String>>,
    region_filter_mode: RegionFilterMode,
    rec_iter_exhausted: bool,
    current_rec: Option<bam::Record>,
    pending_calls: std::vec::IntoIter<MethCall>,
}

fn build_reader<'a>(
    mut bam: BamHandle<'a>,
    chrom: &str,
    start: u64,
    end: u64,
    motifsize: usize,
    meth_thresh: f32,
    can_thresh: f32,
    restrict_motif: Option<&str>,
    restrict_ref: Option<&'a rust_htslib::faidx::Reader>,
    primary_only: bool,
    hp_capture: bool,
) -> Result<MethCallReader<'a>> {
    let tid = bam
        .header()
        .tid(chrom.as_bytes())
        .ok_or_else(|| anyhow::anyhow!("unknown contig {chrom}"))?;
    bam.fetch(tid, start, end)?;

    let restrict_motifs = match restrict_motif {
        Some(motif) => Some(vec![motif.to_ascii_uppercase()]),
        None => None,
    };
    let motifsize = match restrict_motifs.as_ref() {
        Some(motifs) => motifs[0].len(),
        None => motifsize,
    };

    Ok(MethCallReader {
        bam,
        rec_buf: bam::Record::new(),
        chrom: Arc::from(chrom.to_string()),
        start,
        end,
        motifsize,
        meth_thresh,
        can_thresh,
        restrict_motifs,
        restrict_ref,
        primary_only,
        hp_capture,
        reads: None,
        region_filter_mode: RegionFilterMode::AllowCallsOutsideFetchRegion,
        rec_iter_exhausted: false,
        current_rec: None,
        pending_calls: Vec::new().into_iter(),
    })
}

pub fn meth_call_reader<'a>(
    bam_fn: &str,
    chrom: &str,
    start: u64,
    end: u64,
    motifsize: usize,
    meth_thresh: f32,
    can_thresh: f32,
    restrict_motif: Option<&str>,
    restrict_ref: Option<&'a rust_htslib::faidx::Reader>,
    primary_only: bool,
    hp_capture: bool,
) -> Result<MethCallReader<'a>> {
    let bam = bam::IndexedReader::from_path(bam_fn)?;
    build_reader(
        BamHandle::Owned(bam),
        chrom,
        start,
        end,
        motifsize,
        meth_thresh,
        can_thresh,
        restrict_motif,
        restrict_ref,
        primary_only,
        hp_capture,
    )
}

pub fn meth_call_reader_from_indexed_reader<'a>(
    bam: &'a mut bam::IndexedReader,
    chrom: &str,
    start: u64,
    end: u64,
    motifsize: usize,
    meth_thresh: f32,
    can_thresh: f32,
    restrict_motif: Option<&str>,
    restrict_ref: Option<&'a rust_htslib::faidx::Reader>,
    primary_only: bool,
    hp_capture: bool,
) -> Result<MethCallReader<'a>> {
    build_reader(
        BamHandle::Borrowed(bam),
        chrom,
        start,
        end,
        motifsize,
        meth_thresh,
        can_thresh,
        restrict_motif,
        restrict_ref,
        primary_only,
        hp_capture,
    )
}

impl<'a> MethCallReader<'a> {
    pub fn set_reads(&mut self, reads: Option<&'a std::collections::HashSet<String>>) {
        self.reads = reads;
    }

    pub fn set_region_filter_mode(&mut self, mode: RegionFilterMode) {
        self.region_filter_mode = mode;
    }
}

pub fn parse_methbam(
    bam_fn: &str,
    reads: Option<&std::collections::HashSet<String>>,
    chrom: &str,
    start: u64,
    end: u64,
    motifsize: usize,
    meth_thresh: f32,
    can_thresh: f32,
    restrict_motif: Option<&str>,
    restrict_ref: Option<&rust_htslib::faidx::Reader>,
    primary_only: bool,
    hp_capture: bool,
) -> Result<Vec<MethCall>> {
    let reader = meth_call_reader(
        bam_fn,
        chrom,
        start,
        end,
        motifsize,
        meth_thresh,
        can_thresh,
        restrict_motif,
        restrict_ref,
        primary_only,
        hp_capture,
    )?;
    collect_calls(reader, reads)
}

pub fn collect_calls<'a>(
    mut reader: MethCallReader<'a>,
    reads: Option<&'a std::collections::HashSet<String>>,
) -> Result<Vec<MethCall>> {
    reader.set_reads(reads);
    let mut out = Vec::new();
    for item in reader {
        out.push(item?);
    }
    Ok(out)
}

impl<'a> Iterator for MethCallReader<'a> {
    type Item = Result<MethCall>;

    fn next(&mut self) -> Option<Self::Item> {
        loop {
            if let Some(call) = self.pending_calls.next() {
                return Some(Ok(call));
            }
            if self.rec_iter_exhausted {
                return None;
            }
            let rec = match self.bam.read(&mut self.rec_buf) {
                Some(Ok(())) => self.rec_buf.clone(),
                Some(Err(e)) => return Some(Err(e.into())),
                None => {
                    self.rec_iter_exhausted = true;
                    return None;
                }
            };
            self.current_rec = Some(rec);
            let calls = match self.process_current_record() {
                Ok(calls) => calls,
                Err(e) => return Some(Err(e)),
            };
            self.pending_calls = calls.into_iter();
        }
    }
}

impl<'a> MethCallReader<'a> {
    fn process_current_record(&mut self) -> Result<Vec<MethCall>> {
        let rec = self.current_rec.as_ref().unwrap();
        if rec.is_unmapped() || rec.seq().is_empty() {
            return Ok(vec![]);
        }

        if let Some(accept) = self.reads {
            let qname = str::from_utf8(rec.qname())?;
            if !accept.contains(qname) {
                return Ok(vec![]);
            }
        }

        if self.primary_only && (rec.is_secondary() || rec.is_supplementary()) {
            return Ok(vec![]);
        }

        let mm = match rec.aux(b"MM").ok().or_else(|| rec.aux(b"Mm").ok()) {
            Some(bam::record::Aux::String(mm)) => mm.to_string(),
            _ => return Ok(vec![]),
        };
        let ml = match rec.aux(b"ML").ok().or_else(|| rec.aux(b"Ml").ok()) {
            Some(bam::record::Aux::ArrayU8(ml)) => ml.iter().collect::<Vec<u8>>(),
            _ => return Ok(vec![]),
        };

        let mod_strings: Vec<String> = mm
            .trim_end_matches(';')
            .split(';')
            .filter(|s| !s.is_empty())
            .map(|s| s.to_string())
            .collect();
        let mls = split_ml(&mod_strings, &ml)?;
        let mut seq = String::from_utf8_lossy(&rec.seq().as_bytes()).to_string();
        let is_reverse = rec.is_reverse();
        if is_reverse {
            seq = rc(&seq);
        }
        let q2r = query_to_ref_map(&rec.cigar(), rec.pos() as u64);
        let read_name: Arc<str> = Arc::from(str::from_utf8(rec.qname())?.to_owned());
        let hp = if self.hp_capture {
            rec.aux(b"HP").ok().and_then(|a| match a {
                bam::record::Aux::U8(v) => Some(v),
                bam::record::Aux::I8(v) => Some(v as u8),
                _ => None,
            })
        } else {
            None
        };

        let mut out = Vec::new();
        for (mod_string, scores) in mod_strings.iter().zip(mls.iter()) {
            let subtags = parse_mm(mod_string)?;
            if subtags.is_empty() {
                continue;
            }
            let subtag = &subtags[0];
            let mod_base = subtag.base;
            let base_pos: Vec<usize> = seq
                .chars()
                .enumerate()
                .filter_map(|(i, b)| {
                    if b.to_ascii_uppercase() == mod_base.to_ascii_uppercase() {
                        Some(i)
                    } else {
                        None
                    }
                })
                .collect();
            let mut idx: isize = -1;
            for (skip, score) in subtag.skips.iter().zip(scores.iter()) {
                idx += 1 + (*skip as isize);
                if idx < 0 || (idx as usize) >= base_pos.len() {
                    break;
                }
                let bpos = base_pos[idx as usize];
                let qidx = if is_reverse {
                    rec.seq_len() - bpos - 1
                } else {
                    bpos
                };
                let mut genome_pos = match q2r.get(qidx).and_then(|x| *x) {
                    Some(p) => p,
                    None => continue,
                };
                if is_reverse {
                    genome_pos = genome_pos.saturating_sub((self.motifsize - 1) as u64);
                }
                if let (Some(rf), Some(allowed_motifs)) =
                    (self.restrict_ref, self.restrict_motifs.as_ref())
                {
                    let mut ref_motif = rf.fetch_seq_string(
                        &self.chrom,
                        genome_pos as usize,
                        genome_pos as usize + self.motifsize - 1,
                    )?;
                    if self.motifsize == 1 && is_reverse {
                        ref_motif = rc(&ref_motif);
                    }
                    let ref_motif = ref_motif.to_ascii_uppercase();
                    if !allowed_motifs.iter().any(|m| m == &ref_motif) {
                        continue;
                    }
                }
                if self.region_filter_mode == RegionFilterMode::StrictCallWithinRegion
                    && (genome_pos < self.start || genome_pos >= self.end)
                {
                    continue;
                }
                let p_mod = (*score as f32) / 255.0;
                let p_can = 1.0 - p_mod;
                let mut state = MethState::Ambiguous;
                if p_mod > self.meth_thresh {
                    state = MethState::Modified;
                }
                if p_can > self.can_thresh {
                    state = MethState::Canonical;
                }
                out.push(MethCall {
                    read_name: read_name.clone(),
                    chrom: self.chrom.clone(),
                    pos0: genome_pos,
                    prob_mod: p_mod,
                    state,
                    mod_code: subtag.mod_code,
                    hp,
                    is_reverse,
                    is_primary: !(rec.is_secondary() || rec.is_supplementary()),
                });
            }
        }
        Ok(out)
    }
}
