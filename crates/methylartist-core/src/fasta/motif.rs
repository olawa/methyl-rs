pub fn rc(dna: &str) -> String {
    dna.chars()
        .rev()
        .map(|b| match b.to_ascii_uppercase() {
            'A' => 'T',
            'C' => 'G',
            'G' => 'C',
            'T' => 'A',
            'U' => 'A',
            'R' => 'Y',
            'Y' => 'R',
            'S' => 'S',
            'W' => 'W',
            'K' => 'M',
            'M' => 'K',
            'B' => 'V',
            'D' => 'H',
            'H' => 'D',
            'V' => 'B',
            'N' => 'N',
            _ => 'N',
        })
        .collect()
}

pub fn iupac(motif: &str) -> Vec<String> {
    fn expand(base: char) -> &'static [&'static str] {
        match base.to_ascii_uppercase() {
            'A' => &["A"],
            'C' => &["C"],
            'G' => &["G"],
            'T' => &["T"],
            'U' => &["T"],
            'R' => &["A", "G"],
            'Y' => &["C", "T"],
            'S' => &["G", "C"],
            'W' => &["A", "T"],
            'K' => &["G", "T"],
            'M' => &["A", "C"],
            'B' => &["C", "G", "T"],
            'D' => &["A", "G", "T"],
            'H' => &["A", "C", "T"],
            'V' => &["A", "C", "G"],
            'N' => &["A", "C", "G", "T"],
            _ => &[],
        }
    }

    let mut motifs = vec![String::new()];
    for b in motif.chars() {
        let opts = expand(b);
        if opts.is_empty() {
            return vec![];
        }
        let mut next = Vec::new();
        for prefix in &motifs {
            for opt in opts {
                next.push(format!("{prefix}{opt}"));
            }
        }
        motifs = next;
    }
    motifs
}
