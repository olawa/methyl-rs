pub mod aggregate;
pub mod bam;
pub mod calls;
pub mod fasta;

#[cfg(test)]
pub mod test_utils;

pub use calls::{MethCall, MethState};
