use crate::calls::MethState;

pub fn state_to_int(state: MethState) -> i8 {
    match state {
        MethState::Modified => 1,
        MethState::Canonical => -1,
        MethState::Ambiguous => 0,
    }
}
