use std::sync::Arc;

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum MethState {
    Modified,
    Canonical,
    Ambiguous,
}

#[derive(Clone, Debug, PartialEq)]
pub struct MethCall {
    pub read_name: Arc<str>,
    pub chrom: Arc<str>,
    pub pos0: u64,
    pub prob_mod: f32,
    pub state: MethState,
    pub mod_code: char,
    pub hp: Option<u8>,
    pub is_reverse: bool,
    pub is_primary: bool,
}

pub fn meth_state_int(state: &MethState) -> i8 {
    match state {
        MethState::Modified => 1,
        MethState::Canonical => -1,
        MethState::Ambiguous => 0,
    }
}

pub fn format_tsv(calls: &[MethCall]) -> String {
    let mut out = String::from(
        "read_name\tchrom\tpos0\tprob_mod\tstate\tmod_code\thp\tis_reverse\tis_primary\n",
    );
    for c in calls {
        out.push_str(&format_call(c));
    }
    out
}

pub fn format_call(c: &MethCall) -> String {
    let hp =
        c.hp.map(|v| v.to_string())
            .unwrap_or_else(|| ".".to_string());
    format!(
        "{}\t{}\t{}\t{:.8}\t{}\t{}\t{}\t{}\t{}\n",
        c.read_name,
        c.chrom,
        c.pos0,
        c.prob_mod,
        meth_state_int(&c.state),
        c.mod_code,
        hp,
        c.is_reverse,
        c.is_primary
    )
}
