use anyhow::{bail, Result};

#[derive(Clone, Debug, PartialEq)]
pub struct MmSubtag {
    pub mod_code: char,
    // Parsed for completeness; methylartist compatibility currently does not filter by MM strand.
    pub strand: char,
    pub base: char,
    pub skips: Vec<usize>,
}

pub fn split_ml(mod_strings: &[String], ml: &[u8]) -> Result<Vec<Vec<u8>>> {
    let total_ms: usize = mod_strings
        .iter()
        .map(|ms| ms.split(',').skip(1).count())
        .sum();
    if total_ms != ml.len() {
        bail!(
            "mod bam formatting error total_ms: {total_ms}, len(ml): {}",
            ml.len()
        );
    }
    let mut out = Vec::new();
    let mut i = 0usize;
    for mod_string in mod_strings {
        let n = mod_string.split(',').skip(1).count();
        out.push(ml[i..i + n].to_vec());
        i += n;
    }
    Ok(out)
}

pub fn parse_mm(mm: &str) -> Result<Vec<MmSubtag>> {
    let mut out = Vec::new();
    for subtag in mm
        .trim_end_matches(';')
        .split(';')
        .filter(|s| !s.is_empty())
    {
        let mut parts = subtag.split(',');
        let head = parts
            .next()
            .ok_or_else(|| anyhow::anyhow!("malformed MM subtag: {subtag}"))?;
        let strand = if head.contains('-') { '-' } else { '+' };
        let mut head_parts = head.split(strand);
        let left = head_parts
            .next()
            .ok_or_else(|| anyhow::anyhow!("malformed MM head: {head}"))?;
        let right = head_parts
            .next()
            .ok_or_else(|| anyhow::anyhow!("malformed MM head: {head}"))?
            .trim_end_matches(|c| c == '?' || c == '.');
        if right.chars().count() != 1 {
            bail!("multiple modification codes are not supported: {head}");
        }
        let base = left
            .chars()
            .next()
            .ok_or_else(|| anyhow::anyhow!("malformed MM head: {head}"))?;
        let mod_code = right.chars().next().unwrap();
        let skips = parts
            .map(|p| p.parse::<usize>())
            .collect::<std::result::Result<Vec<_>, _>>()?;
        out.push(MmSubtag {
            mod_code,
            strand,
            base,
            skips,
        });
    }
    Ok(out)
}
