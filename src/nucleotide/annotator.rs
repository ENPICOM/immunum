//! High-level API for nucleotide input: numbering a read codon by codon, on the read as given or
//! on either strand, with or without repairing frameshifts
use std::cell::RefCell;
use std::ops::Range;

use super::alignment::{align, AlignBuffer, Alignment};
use super::dna_sequence::DnaSequence;
use super::domain::Domain;
use super::numbering_result::{NumberingResult, SegmentResult};
use super::scoring::ScoringMatrix;
use crate::annotator::{DEFAULT_MIN_CONFIDENCE, MIN_SEQUENCE_LENGTH};
use crate::error::{Error, Result, SequenceError};
use crate::types::{Chain, Scheme};

use serde::{Deserialize, Serialize};

/// The strand a domain was read on: the read as given, or its reverse complement
#[derive(Debug, Serialize, Clone, Deserialize, Copy, PartialEq, Eq)]
pub enum Strand {
    Forward,
    Reverse,
}

#[derive(Debug, Serialize, Clone, Deserialize, Copy, PartialEq, Eq)]
/// How a frameshift shifted the frame: the read gained (`Insertion`) or lost (`Deletion`) that
/// many bases, so its codon is that many bases longer or shorter than three
pub enum FrameshiftKind {
    Insertion(u8),
    Deletion(u8),
}

#[derive(Debug, Clone, Serialize, Deserialize)]
/// A frameshift found in the read. Every one is repaired: its codon consumed 2 or 4 bases (or
/// 1 or 5), so the reading frame continues after it.
pub struct Frameshift {
    /// Index of the frameshift's codon in `codon_spans`
    pub idx: usize,
    pub kind: FrameshiftKind,
    /// Whether the amino acid at the frameshift's codon was imputed.
    pub imputed: bool,
}

pub(super) fn reverse_complement(dna: &str) -> String {
    dna.bytes()
        .rev()
        .map(|b| match b {
            b'A' => 'T',
            b'T' => 'A',
            b'C' => 'G',
            b'G' => 'C',
            b'U' => 'A',
            _ => 'N',
        })
        .collect()
}

pub(crate) fn translate_codon(codon: &[u8]) -> u8 {
    const CODE: &[u8; 64] = b"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG";
    let index = |b: u8| match b {
        b'T' => Some(0),
        b'C' => Some(1),
        b'A' => Some(2),
        b'G' => Some(3),
        b'U' => Some(0),
        _ => None,
    };
    // CODE lists the 64 codons in TCAG order: the first base picks a block of 16,
    // the second a block of 4 within it, the third the codon within that. Read as
    // a base-4 number with T=0, C=1, A=2, G=3, the codon is its own index into CODE:
    // TTT = 0 (F), TCA = 0*16 + 1*4 + 2 = 6 (S), GGG = 3*16 + 3*4 + 3 = 63 (G).
    match (index(codon[0]), index(codon[1]), index(codon[2])) {
        (Some(first), Some(second), Some(third)) => CODE[16 * first + 4 * second + third],
        _ => b'X',
    }
}

thread_local! {
    // Reused by every alignment on this thread. Kept between calls only up to `KEPT_ALIGN_CELLS`.
    static ALIGN_BUFFER: RefCell<AlignBuffer> = RefCell::new(AlignBuffer::new());
}

/// The most alignment matrix cells a thread keeps between calls: what a 1,000-base query needs
/// against a 128-position consensus, about 650 KB. A longer query still aligns, but its matrices are
/// freed when its call returns.
const KEPT_ALIGN_CELLS: usize = 1_001 * 129;

/// Annotator for numbering nucleotide sequences
#[derive(Clone, Serialize, Deserialize)]
pub struct Annotator {
    matrices: Vec<(Chain, ScoringMatrix)>,
    scheme: Scheme,
    min_confidence: f32,
    repair_frameshifts: bool,
    reverse_complement: bool,
}

impl Annotator {
    /// An annotator for `chains` under `scheme`. With `repair_frameshifts`, codons of 1, 2, 4 or 5
    /// bases repair frameshifts; without it, every codon is 3 bases and frameshifts aren't detected,
    /// so `is_productive` comes only from stop codons. With `reverse_complement`, a
    /// read is aligned on both strands, the read as given and its reverse complement; without it,
    /// only as given.
    pub fn new(
        chains: &[Chain],
        scheme: Scheme,
        repair_frameshifts: bool,
        reverse_complement: bool,
        min_confidence: Option<f32>,
    ) -> Result<Self> {
        if chains.is_empty() {
            return Err(Error::InvalidChain("no chains given".to_string()));
        }
        if let Some(confidence) = min_confidence.filter(|c| !(0.0..=1.0).contains(c)) {
            return Err(Error::InvalidMinConfidence(confidence));
        }

        for &chain in chains {
            scheme.validate_chain(chain)?;
        }

        let matrices = chains
            .iter()
            .map(|&chain| (chain, ScoringMatrix::load(chain)))
            .collect();

        Ok(Self {
            matrices,
            scheme,
            min_confidence: min_confidence.unwrap_or(DEFAULT_MIN_CONFIDENCE),
            repair_frameshifts,
            reverse_complement,
        })
    }

    /// Number a sequence by aligning to the configured chain types and applying the numbering scheme
    pub fn number(&self, sequence: &str) -> Result<NumberingResult, SequenceError> {
        let sequence = DnaSequence::new(sequence)?;

        Ok(self.best_domain(&sequence)?.numbered_as(self.scheme))
    }

    /// Segment a sequence into FR/CDR regions, twice: the regions' bases, then their amino acids,
    /// frameshifts repaired, and the strand the domain was read on, which the bases are from. The
    /// bases around the domain aren't translated, so only the bases have them, in the prefix and
    /// postfix. On the reverse strand the bases come from the reverse complement, which is written
    /// with T: an RNA read gets T there, not U.
    pub fn segment(
        &self,
        sequence: &str,
    ) -> Result<(SegmentResult, SegmentResult, Strand), SequenceError> {
        let sequence = DnaSequence::new(sequence)?;

        let numbering = self.best_domain(&sequence)?.numbered_as(self.scheme);
        let (mut dna_seg_result, aa_seg_result, strand) = numbering.segment(&sequence);

        let seq = sequence.sequence(numbering.strand);
        dna_seg_result.prefix = seq[0..numbering.query_start].to_string();
        dna_seg_result.postfix = seq[numbering.query_end + 1..seq.len()].to_string();

        Ok((dna_seg_result, aa_seg_result, strand))
    }

    /// Every domain in `sequence` numbered under this annotator's scheme, ordered by position; see
    /// [`Annotator::domains`] for how they're found, and for the error when there is none.
    pub fn number_domains(&self, sequence: &str) -> Result<Vec<NumberingResult>, SequenceError> {
        let sequence = DnaSequence::new(sequence)?;

        self.number_domains_of_sequence(&sequence)
    }

    /// The FR/CDR split of every domain in `sequence`, ordered by position, as
    /// [`Annotator::segment`] gives it: the domain's bases, its amino acids and the strand it was
    /// read on, which is the same for every domain. See [`Annotator::domains`] for how they're
    /// found. Every base lands in exactly one domain's segments: a domain's prefix holds the bases
    /// since the previous domain (or the start of the sequence), and only the last domain has the
    /// bases after it as its postfix. See [`Annotator::domains`] for the error when there is no
    /// domain.
    pub fn segment_domains(
        &self,
        sequence: &str,
    ) -> Result<Vec<(SegmentResult, SegmentResult, Strand)>, SequenceError> {
        let sequence = DnaSequence::new(sequence)?;

        let numbering_results = self.number_domains_of_sequence(&sequence)?;
        let mut start = 0;
        Ok(numbering_results
            .iter()
            .enumerate()
            .map(|(i, numbering)| {
                let end = if i + 1 == numbering_results.len() {
                    sequence.len()
                } else {
                    numbering.query_end + 1
                };
                let (mut dna_seg_result, aa_seg_result, strand) = numbering.segment(&sequence);
                let seq = sequence.sequence(numbering.strand);
                dna_seg_result.prefix = seq[start..numbering.query_start].to_string();
                dna_seg_result.postfix = seq[numbering.query_end + 1..end].to_string();

                start = end;
                (dna_seg_result, aa_seg_result, strand)
            })
            .collect())
    }

    /// Every variable domain in `sequence`, ordered by position; never empty.
    ///
    /// Aligns the sequence on both strands (only as given without `reverse_complement`) and keeps
    /// the best alignment's domain, then searches the bases before and after it the same way, but
    /// on that domain's strand only, each on its own, so every domain is the best alignment of the
    /// bases around it that no other domain holds. A part stops being searched once it is shorter
    /// than three times [`MIN_SEQUENCE_LENGTH`] bases or its best alignment falls below the minimum
    /// confidence. A domain of fewer than [`MIN_SEQUENCE_LENGTH`] residues found in a part is not
    /// reported, but the bases around it are searched.
    ///
    /// When there is no domain, the error says why, from the best alignment of the whole sequence,
    /// as [`Annotator::number`] reports it: [`SequenceError::LowConfidence`] when it falls below the
    /// minimum confidence, or [`SequenceError::DomainTooShort`] when it is confident but has fewer
    /// than [`MIN_SEQUENCE_LENGTH`] residues. Then nothing around it is searched.
    pub fn domains(&self, sequence: &str) -> Result<Vec<Domain>, SequenceError> {
        let sequence = DnaSequence::new(sequence)?;

        self.domains_of_sequence(&sequence)
    }

    fn number_domains_of_sequence(
        &self,
        sequence: &DnaSequence,
    ) -> Result<Vec<NumberingResult>, SequenceError> {
        Ok(self
            .domains_of_sequence(sequence)?
            .iter()
            .map(|domain| domain.numbered_as(self.scheme))
            .collect())
    }

    fn domains_of_sequence(&self, sequence: &DnaSequence) -> Result<Vec<Domain>, SequenceError> {
        let best = self.best_domain(sequence)?;
        let strand = best.strand;

        let mut found = vec![(best, 0..sequence.len())];
        let mut domains = Vec::new();
        while let Some((domain, part)) = found.pop() {
            // perform calculations only on forward strand
            let (query_start, query_end) = match strand {
                Strand::Forward => (domain.query_start, domain.query_end),
                Strand::Reverse => {
                    let reverse_range =
                        sequence.reverse_complement_range(domain.query_start..domain.query_end + 1);
                    (reverse_range.start, reverse_range.end - 1)
                }
            };
            for side in [part.start..query_start, query_end + 1..part.end] {
                // Minus 2 bases to account for frameshifts
                if side.len() >= (MIN_SEQUENCE_LENGTH * 3) - 2 {
                    let next = self.aligned_domain(sequence, side.clone(), &[strand]);
                    if next.confidence >= self.min_confidence {
                        found.push((next, side));
                    }
                }
            }
            if domain.codon_spans.len() >= MIN_SEQUENCE_LENGTH {
                domains.push(domain);
            }
        }

        domains.sort_by_key(|domain| domain.query_start);
        for i in 1..domains.len() {
            domains[i - 1].tail_limit = domains[i].query_start;
        }
        Ok(domains)
    }

    fn best_domain(&self, sequence: &DnaSequence) -> Result<Domain, SequenceError> {
        let strands: &[Strand] = if self.reverse_complement {
            &[Strand::Forward, Strand::Reverse]
        } else {
            &[Strand::Forward]
        };
        let domain = self.aligned_domain(sequence, 0..sequence.len(), strands);
        if domain.confidence < self.min_confidence {
            return Err(SequenceError::LowConfidence {
                confidence: domain.confidence,
                threshold: self.min_confidence,
            });
        }

        let min_residue_len = MIN_SEQUENCE_LENGTH;
        let domain_len = domain.codon_spans.len();
        if min_residue_len > domain_len {
            return Err(SequenceError::DomainTooShort {
                length: domain_len,
                minimum: min_residue_len,
            });
        }

        Ok(domain)
    }

    fn aligned_domain(
        &self,
        sequence: &DnaSequence,
        range: Range<usize>,
        strands: &[Strand],
    ) -> Domain {
        let mut best: Option<(Chain, Alignment, Strand, usize, &str)> = None;
        for &strand in strands {
            let (seq, offset) = match strand {
                Strand::Forward => (sequence.forward_in_range(range.clone()), range.start),
                Strand::Reverse => {
                    let (seq, reverse_range) = sequence.reverse_in_range(range.clone());
                    let offset = reverse_range.start;
                    (seq, offset)
                }
            };
            let (chain, alignment) = self.get_best_alignment(seq);

            let is_better = match &best {
                Some((_, prev, ..)) => alignment.score > prev.score,
                None => true,
            };
            if is_better {
                best = Some((chain, alignment, strand, offset, seq));
            }
        }

        let (chain, alignment, strand, offset, seq) =
            best.expect("`aligned_domain` is always given a strand");
        let confidence = if alignment.max_confidence_score > 0.0 {
            (alignment.confidence_score / alignment.max_confidence_score).clamp(0.0, 1.0)
        } else {
            0.0
        };

        Domain::new(
            chain,
            alignment,
            confidence,
            offset,
            offset + seq.len(),
            strand,
            seq,
        )
    }

    fn get_best_alignment(&self, sequence: &str) -> (Chain, Alignment) {
        ALIGN_BUFFER.with_borrow_mut(|buf| {
            // Align to all loaded chain types and find best match by raw alignment score
            let mut best: Option<(Chain, Alignment)> = None;
            for (chain, matrix) in &self.matrices {
                let alignment = align(
                    sequence,
                    self.repair_frameshifts,
                    &matrix,
                    Some(&mut *buf),
                );
                let is_better = match &best {
                    Some((_, prev)) => alignment.score > prev.score,
                    None => true,
                };

                if is_better {
                    best = Some((*chain, alignment));
                }
            }
            buf.release_above(KEPT_ALIGN_CELLS);

            best.expect("`Annotator::new` rejects an empty chain list")
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::types::IG_CHAINS;

    // Synthetic naive heavy chain, codon 1 through FR4: IGHV3-23*01, IGHD3-16*01, IGHJ4*01 (the
    // HEAVY_DNA of the synthetic nucleotide tests)
    const HEAVY_DNA: &str = "GAGGTGCAGCTGTTGGAGTCTGGGGGAGGCTTGGTACAGCCTGGGGGGTCCCTGAGACTCTCCTGTGCAGCCTCTGGATTCACCTTTAGCAGCTATGCCATGAGCTGGGTCCGCCAGGCTCCAGGGAAGGGGCTGGAGTGGGTCTCAGCTATTAGTGGTAGTGGTGGTAGCACATACTACGCAGACTCCGTGAAGGGCCGGTTCACCATCTCCAGAGACAATTCCAAGAACACGCTGTATCTGCAAATGAACAGCCTGAGAGCCGAGGACACGGCCGTATATTACTGTGCGAAAGGGCATGATTACGTTTGGGGGAGTTATGCTTATACCAGGACAATTGACTACTGGGGCCAAGGAACCCTGGTCACCGTCTCCTCA";

    fn nucleotide_numbering(read: &str, repair_frameshifts: bool) -> NumberingResult {
        Annotator::new(IG_CHAINS, Scheme::IMGT, repair_frameshifts, true, Some(0.0))
            .unwrap()
            .number(read)
            .unwrap()
    }

    // HEAVY_DNA with one base lost at 217 (FR3, outside any homopolymer run), which shifts the
    // reading frame
    fn heavy_dna_with_a_lost_base() -> String {
        format!("{}{}", &HEAVY_DNA[..217], &HEAVY_DNA[218..])
    }

    // The read with a lost base is repaired and numbered, but it isn't productive
    #[test]
    fn a_read_with_a_frameshift_is_not_productive() {
        let got = nucleotide_numbering(&heavy_dna_with_a_lost_base(), true);
        assert_eq!(got.frameshifts.len(), 1, "{:?}", got.frameshifts);
        assert!(!got.translated.contains('*'), "{}", got.translated);
        assert!(!got.is_productive);
    }

    // A stop codon in frame in the CDR3 (TAG for the Ile of ...TIDYWGQG): no frameshift, but the
    // read isn't productive
    #[test]
    fn a_read_with_a_stop_codon_is_not_productive() {
        let codon = HEAVY_DNA.find("ATTGACTACTGG").unwrap();
        assert_eq!(codon % 3, 0, "the Ile codon is in frame");
        let read = format!("{}TAG{}", &HEAVY_DNA[..codon], &HEAVY_DNA[codon + 3..]);
        let got = nucleotide_numbering(&read, true);
        assert!(got.frameshifts.is_empty(), "{:?}", got.frameshifts);
        assert!(got.translated.contains("*DYWGQG"), "{}", got.translated);
        assert!(!got.is_productive);
    }

    // The read with a lost base, numbered with and without `repair_frameshifts`: with it, the lost
    // base is repaired by a two-base codon and reported; without it, every codon is three bases
    // and no frameshift is reported
    #[test]
    fn repair_frameshifts_is_respected() {
        let read = heavy_dna_with_a_lost_base();

        let repaired = nucleotide_numbering(&read, true);
        assert_eq!(repaired.frameshifts.len(), 1, "{:?}", repaired.frameshifts);
        assert_eq!(
            repaired.frameshifts[0].kind,
            FrameshiftKind::Deletion(1),
            "{:?}",
            repaired.frameshifts
        );

        let unrepaired = nucleotide_numbering(&read, false);
        assert!(
            unrepaired.frameshifts.is_empty(),
            "{:?}",
            unrepaired.frameshifts
        );
        assert!(
            unrepaired.codon_spans.iter().all(|span| span.len() == 3),
            "{:?}",
            unrepaired.codon_spans
        );
    }

    // The reverse complement of HEAVY_DNA: with `reverse_complement` it is numbered on the reverse
    // strand; without it only the forward strand is aligned, which holds no domain, so it falls
    // below the default minimum confidence
    #[test]
    fn reverse_complement_is_respected() {
        let read = reverse_complement(HEAVY_DNA);

        let both_strands = Annotator::new(IG_CHAINS, Scheme::IMGT, true, true, None).unwrap();
        let got = both_strands.number(&read).unwrap();
        assert_eq!(got.strand, Strand::Reverse);

        let forward_only = Annotator::new(IG_CHAINS, Scheme::IMGT, true, false, None).unwrap();
        let got = forward_only.number(&read);
        assert!(
            matches!(got, Err(SequenceError::LowConfidence { .. })),
            "{got:?}"
        );
    }
}
