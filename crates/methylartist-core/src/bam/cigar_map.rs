use rust_htslib::bam::record::Cigar;

pub fn query_to_ref_map(cigar: &[Cigar], ref_start: u64) -> Vec<Option<u64>> {
    let mut out = Vec::new();
    let mut rpos = ref_start;

    for op in cigar {
        match *op {
            Cigar::Match(n) | Cigar::Equal(n) | Cigar::Diff(n) => {
                for _ in 0..n {
                    out.push(Some(rpos));
                    rpos += 1;
                }
            }
            Cigar::Ins(n) | Cigar::SoftClip(n) => {
                for _ in 0..n {
                    out.push(None);
                }
            }
            Cigar::Del(n) | Cigar::RefSkip(n) => {
                rpos += n as u64;
            }
            Cigar::HardClip(_) | Cigar::Pad(_) => {}
        }
    }
    out
}
