//! A read checked to be nucleotides, on both strands
use std::borrow::Cow;
use std::cell::OnceCell;
use std::ops::Range;

use super::annotator::{reverse_complement, Strand};
use crate::annotator::{MAX_SEQUENCE_LENGTH, MIN_SEQUENCE_LENGTH};
use crate::error::SequenceError;

const NT_VOCABULARY: [char; 6] = ['A', 'C', 'T', 'G', 'U', 'N'];

/// A read, upper case and checked to be nucleotides, with its reverse complement worked out the
/// first time it's asked for. It lives only while the read is numbered or segmented.
pub(super) struct DnaSequence<'a> {
    forward: Cow<'a, str>,
    reverse: OnceCell<String>,
}

impl<'a> DnaSequence<'a> {
    /// `sequence` in upper case, or an error when it isn't a nucleotide sequence of a length that
    /// can hold a domain
    pub(super) fn new(sequence: &'a str) -> Result<Self, SequenceError> {
        let forward = if sequence.bytes().any(|b| b.is_ascii_lowercase()) {
            Cow::Owned(sequence.to_ascii_uppercase())
        } else {
            Cow::Borrowed(sequence)
        };
        let dna = Self {
            forward,
            reverse: OnceCell::new(),
        };
        dna.validate()?;
        Ok(dna)
    }

    fn validate(&self) -> Result<(), SequenceError> {
        for (i, b) in self.forward.chars().enumerate() {
            if !NT_VOCABULARY.contains(&b) {
                return Err(SequenceError::InvalidSequence(format!(
                    "invalid character {:?} at position {i}",
                    b
                )));
            }
        }
        let len = self.len();
        if len < MIN_SEQUENCE_LENGTH * 3 {
            return Err(SequenceError::InvalidSequence(format!(
                "sequence length {} is below minimum {}",
                len,
                MIN_SEQUENCE_LENGTH * 3
            )));
        }
        if len > MAX_SEQUENCE_LENGTH * 3 {
            return Err(SequenceError::InvalidSequence(format!(
                "sequence length {} exceeds maximum {}",
                len,
                MAX_SEQUENCE_LENGTH * 3
            )));
        }
        Ok(())
    }

    /// The number of bases, the same on both strands
    pub(super) fn len(&self) -> usize {
        self.forward.len()
    }

    /// The reverse complement, worked out on the first call
    pub(super) fn reverse(&self) -> &str {
        self.reverse
            .get_or_init(|| reverse_complement(&self.forward))
    }

    /// `range`, a range on one strand, as a range on the other: the same bases, read from the other
    /// strand. Mapping the result back gives `range` again.
    pub(super) fn reverse_complement_range(&self, range: Range<usize>) -> Range<usize> {
        let length = self.len();
        assert!(
            range.start <= range.end && range.end <= length,
            "range {range:?} is not within a sequence of {length} bases"
        );
        length - range.end..length - range.start
    }

    pub(super) fn forward_in_range(&self, range: Range<usize>) -> &str {
        &self.forward[range]
    }

    pub(super) fn reverse_in_range(&self, range: Range<usize>) -> (&str, Range<usize>) {
        let range = self.reverse_complement_range(range);
        (&self.reverse()[range.clone()], range)
    }

    pub(super) fn sequence(&self, strand: Strand) -> &str {
        match strand {
            Strand::Forward => &self.forward,
            Strand::Reverse => self.reverse(),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    // A DnaSequence of `dna` without validation: the reads below are too short to hold a domain
    fn unvalidated(dna: &str) -> DnaSequence<'_> {
        DnaSequence {
            forward: Cow::Borrowed(dna),
            reverse: OnceCell::new(),
        }
    }

    #[test]
    fn dna_sequence_rejects_aa_sequence() {
        let cdr3 = "AADPTRGLSYSGQWERPDYAS";

        let Err(error) = DnaSequence::new(cdr3) else {
            panic!("expected an amino-acid sequence to be rejected");
        };

        let SequenceError::InvalidSequence(message) = error else {
            panic!("expected InvalidSequence, got {error:?}");
        };
        assert!(message.contains("invalid character"), "{message}");
    }

    // Each range's bases, read on the reverse complement at the mapped range, are their reverse
    // complement, and mapping back gives the range again
    #[test]
    fn reverse_complement_range_holds_the_same_bases() {
        let dna = "AACGTTTGCA";
        let seq = unvalidated(dna);
        let reverse = reverse_complement(dna);
        for range in [0..0, 0..2, 2..5, 7..10, 0..10, 10..10] {
            let mapped = seq.reverse_complement_range(range.clone());
            assert_eq!(
                &reverse[mapped.clone()],
                reverse_complement(&dna[range.clone()]),
                "{range:?} -> {mapped:?}"
            );
            // A reverse strand's own reverse complement is the forward strand
            assert_eq!(
                unvalidated(&reverse).reverse_complement_range(mapped),
                range
            );
        }
    }

    #[test]
    #[should_panic(expected = "is not within a sequence of 10 bases")]
    fn reverse_complement_range_rejects_a_range_past_the_end() {
        unvalidated("AACGTTTGCA").reverse_complement_range(8..11);
    }
}
