//! The numbering of a nucleotide sequence's domain, and its FR/CDR split
use std::ops::Range;

use super::annotator::{Frameshift, Strand};
use super::dna_sequence::DnaSequence;
use crate::numbering::{region_for_position, POSTFIX, PREFIX, SEGMENT_NAMES};
use crate::types::{Chain, Position, Scheme};
use crate::SequenceError;

// Segmenting gives two, the domain's bases and its amino acids, with the strand the bases are on
pub use crate::types::SegmentResult;

use serde::{Deserialize, Serialize};

/// Result of numbering a nucleotide sequence
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct NumberingResult {
    /// Detected chain type
    pub chain: Chain,
    /// Numbering scheme used
    pub scheme: Scheme,
    /// Numbered positions, one per codon of the domain
    pub positions: Vec<Position>,
    /// First aligned consensus position
    pub cons_start: usize,
    /// Last aligned consensus position
    pub cons_end: usize,
    /// Confidence score (normalized alignment score)
    pub confidence: f32,
    /// 0-based index of the domain's first base in the query, on `strand` (0 when no prefix)
    pub query_start: usize,
    /// 0-based index of the domain's last base in the query, on `strand` (query.len()-1 when no
    /// suffix)
    pub query_end: usize,
    /// The strand the domain was read on: the query, or its reverse complement
    pub strand: Strand,
    /// The repaired frameshifts, in read order
    pub frameshifts: Vec<Frameshift>,
    /// Each position's codon: its bases in the query, on `strand`
    pub codon_spans: Vec<Range<usize>>,
    /// Each position's amino acid, frameshifts repaired
    pub translated: String,
    /// False if the domain has a repaired frameshift or a stop codon. Without frameshift repair,
    /// frameshifts aren't detected, so only stop codons count
    pub is_productive: bool,
}

impl NumberingResult {
    /// Each numbered position with its residue: the amino acids the codons translate to,
    /// frameshifts repaired, not the bases
    pub fn residues(&self) -> impl Iterator<Item = (&Position, char)> + '_ {
        self.positions.iter().zip(self.translated.chars())
    }

    /// Split this domain into FR/CDR regions, twice: the regions' bases, then their amino acids,
    /// frameshifts repaired, and the strand the domain was read on, which the bases are from.
    /// `sequence` must be the read this result was numbered from, as given: the codon spans index
    /// into it (into its reverse complement on [`Strand::Reverse`]). On the reverse strand the
    /// bases come from the reverse complement, which is written with T: an RNA read gets T there,
    /// not U.
    ///
    /// As in [`Annotator::segment`](super::Annotator::segment), the bases before and after the
    /// domain are the `prefix` and `postfix` of the bases.
    ///
    /// An error when `sequence` isn't a valid read, as for
    /// [`Annotator::segment`](super::Annotator::segment).
    pub fn segment(
        &self,
        sequence: &str,
    ) -> Result<(SegmentResult, SegmentResult, Strand), SequenceError> {
        let sequence = DnaSequence::new(sequence)?;

        Ok(self.segment_of_sequence(&sequence, 0..sequence.len()))
    }

    /// [`NumberingResult::segment`] of `sequence`, already checked, where this domain owns the bases
    /// in `flanks` (on `strand`): the bases of `flanks` before and after the domain are its prefix
    /// and postfix. A read with several domains splits it between them, so that every base lands
    /// in exactly one domain.
    pub(super) fn segment_of_sequence(
        &self,
        sequence: &DnaSequence,
        flanks: Range<usize>,
    ) -> (SegmentResult, SegmentResult, Strand) {
        // Each codon's bases and amino acid go to the segment its position is in
        let mut bases: [String; 9] = Default::default();
        let mut amino_acids: [String; 9] = Default::default();
        for ((position, codon), amino_acid) in self
            .positions
            .iter()
            .zip(&self.codon_spans)
            .zip(self.translated.chars())
        {
            let segment = segment_index(position, self.scheme, self.chain);
            bases[segment].push_str(&sequence.sequence(self.strand)[codon.clone()]);
            amino_acids[segment].push(amino_acid);
        }

        let mut bases = segment_result(bases);
        let seq = sequence.sequence(self.strand);
        bases.prefix = seq[flanks.start..self.query_start].to_string();
        bases.postfix = seq[self.query_end + 1..flanks.end].to_string();

        (bases, segment_result(amino_acids), self.strand)
    }
}

/// Where `position` goes in [`SEGMENT_NAMES`]: its region under `scheme`, or the prefix or postfix
/// when it's in none
fn segment_index(position: &Position, scheme: Scheme, chain: Chain) -> usize {
    let name = match region_for_position(position.number, scheme, chain) {
        Some(region) => region.name(),
        None if position.number == 0 => PREFIX,
        None => POSTFIX,
    };
    SEGMENT_NAMES
        .iter()
        .position(|&segment| segment == name)
        .expect("SEGMENT_NAMES names every segment")
}

/// The segments, in [`SEGMENT_NAMES`] order, as a [`SegmentResult`]
fn segment_result(
    [prefix, fr1, cdr1, fr2, cdr2, fr3, cdr3, fr4, postfix]: [String; 9],
) -> SegmentResult {
    SegmentResult {
        prefix,
        fr1,
        cdr1,
        fr2,
        cdr2,
        fr3,
        cdr3,
        fr4,
        postfix,
    }
}
