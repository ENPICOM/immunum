//! Numbering of nucleotide sequences (experimental). A read is aligned codon by codon, on both
//! strands (or only as given), against protein mode's consensus, and frameshifts are repaired as it
//! aligns. The numbering itself is [`crate::numbering`], shared with protein mode.
//!
//! - [`annotator`] — [`Annotator`], the entry point
//! - [`domain`] — [`Domain`], a domain found in a read, before it is numbered
//! - [`numbering_result`] — [`NumberingResult`], a domain numbered, and its FR/CDR split
//! - `dna_sequence` — a read checked to be nucleotides, and its reverse complement
//! - [`alignment`] — the codon-aware alignment
//! - [`scoring`] — protein mode's scoring matrices, with the costs of a frameshift repair

pub mod alignment;
pub mod annotator;
mod dna_sequence;
pub mod domain;
pub mod numbering_result;
pub mod scoring;

pub use annotator::{Annotator, Frameshift, FrameshiftKind, Strand};
pub use domain::Domain;
pub use numbering_result::{NumberingResult, SegmentResult};

#[cfg(test)]
mod tests;
