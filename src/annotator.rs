//! High-level API for sequence annotation and chain detection
use std::cell::RefCell;
use std::ops::Range;

use crate::alignment::{align, align_nt, AlignBuffer, AlignedPosition, Alignment, AlignmentNT};
use crate::error::{Error, Result, SequenceError};
use crate::numbering::{
    apply_numbering, segment as segment_positions, segment_nt as segment_positions_nt,
    SEGMENT_NAMES,
};
use crate::scoring::ScoringMatrix;
use crate::types::{Chain, Position, Scheme};

#[cfg(feature = "python")]
use pyo3::prelude::*;
use serde::{Deserialize, Serialize};

#[cfg_attr(feature = "python", pyclass(eq, eq_int))]
#[derive(Debug, Serialize, Clone, Deserialize, Copy, PartialEq, Eq)]
pub enum Strand {
    Forward = 0,
    Reverse = 1,
}

#[cfg_attr(feature = "python", pyclass(eq))]
#[derive(Debug, Serialize, Clone, Deserialize, Copy, PartialEq, Eq)]
/// Describes frameshift including how many bases were consumed for it
pub enum FrameshiftKind {
    Insertion(u8),
    Deletion(u8),
}

#[cfg_attr(feature = "python", pyclass(get_all))]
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

#[cfg_attr(feature = "python", pyclass(get_all))]
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct NucleotideNumbering {
    pub strand: Strand,
    pub frameshifts: Vec<Frameshift>,
    pub codon_spans: Vec<Range<usize>>,
    pub translated: String,
    // if it contains a stop codon or a frameshift
    pub is_productive: bool,
}

/// Result of numbering a sequence
#[cfg_attr(feature = "python", pyclass(get_all))]
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct NumberingResult {
    /// Detected chain type
    pub chain: Chain,
    /// Numbering scheme used
    pub scheme: Scheme,
    /// Numbered positions for the aligned region only
    pub positions: Vec<Position>,
    /// First aligned consensus position
    pub cons_start: usize,
    /// Last aligned consensus position
    pub cons_end: usize,
    /// Confidence score (normalized alignment score)
    pub confidence: f32,
    /// 0-based index of the first antibody position in the query (0 when no prefix)
    pub query_start: usize,
    /// 0-based index of the last antibody position in the query (query.len()-1 when no suffix)
    pub query_end: usize,

    // NT additions
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub nucleotide: Option<NucleotideNumbering>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SegmentResultNT {
    pub prefix: String,
    pub fr1: String,
    pub cdr1: String,
    pub fr2: String,
    pub cdr2: String,
    pub fr3: String,
    pub cdr3: String,
    pub fr4: String,
    pub postfix: String,
}

/// Result of segmenting a sequence into FR/CDR regions
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SegmentResult {
    pub prefix: String,
    pub fr1: String,
    pub cdr1: String,
    pub fr2: String,
    pub cdr2: String,
    pub fr3: String,
    pub cdr3: String,
    pub fr4: String,
    pub postfix: String,

    /// The regions' amino acids, frameshifts repaired. Nucleotide input only.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub nucleotide: Option<SegmentResultNT>,
}

impl SegmentResult {
    /// Each segment's residues with its name from [`SEGMENT_NAMES`], in sequence order
    pub fn regions(&self) -> [(&'static str, &str); 9] {
        let segments = [
            &self.prefix,
            &self.fr1,
            &self.cdr1,
            &self.fr2,
            &self.cdr2,
            &self.fr3,
            &self.cdr3,
            &self.fr4,
            &self.postfix,
        ];
        std::array::from_fn(|i| (SEGMENT_NAMES[i], segments[i].as_str()))
    }
}

/// Default minimum confidence threshold for accepting a numbering result.
///
/// Based on empirical analysis of validated sequences:
/// - Antibody sequences (IGH/IGK/IGL): min ~0.51, median ~0.78-0.85
/// - TCR sequences (TRA/TRB/TRG/TRD): min ~0.28, median ~0.62-0.83
///
/// A threshold of 0.5 filters non-immunoglobulin sequences while retaining
/// all validated antibody sequences. Some low-scoring TCR sequences (notably
/// TCR-A p5=0.39, TCR-B p5=0.49) may fall below this threshold due to less
/// complete consensus data. Set to 0.0 to disable filtering.
pub const DEFAULT_MIN_CONFIDENCE: f32 = 0.5;

/// Minimum allowed input sequence length.
pub const MIN_SEQUENCE_LENGTH: usize = 30;

/// Maximum allowed input sequence length.
pub const MAX_SEQUENCE_LENGTH: usize = 10000;

const NT_VOCABULARY: [char; 6] = ['A', 'C', 'T', 'G', 'U', 'N'];

/// Validate that `sequence` contains only standard amino acid characters
/// (case-insensitive) and that its length is within the allowed bounds.
fn validate_aminoacid_sequence(sequence: &str) -> Result<(), SequenceError> {
    let len = sequence.len();
    if len < MIN_SEQUENCE_LENGTH {
        return Err(SequenceError::InvalidSequence(format!(
            "sequence length {} is below minimum {}",
            len, MIN_SEQUENCE_LENGTH
        )));
    }
    if len > MAX_SEQUENCE_LENGTH {
        return Err(SequenceError::InvalidSequence(format!(
            "sequence length {} exceeds maximum {}",
            len, MAX_SEQUENCE_LENGTH
        )));
    }
    for (i, b) in sequence.bytes().enumerate() {
        if !b.is_ascii_alphabetic() {
            return Err(SequenceError::InvalidSequence(format!(
                "invalid character {:?} at position {i}",
                b as char
            )));
        }
    }
    Ok(())
}

fn validate_nucleotide_sequence(sequence: &str) -> Result<(), SequenceError> {
    let len = sequence.len();

    for (i, b) in sequence.chars().enumerate() {
        if !NT_VOCABULARY.contains(&b) {
            return Err(SequenceError::InvalidSequence(format!(
                "invalid character {:?} at position {i}",
                b
            )));
        }
    }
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

// An N (or any base but A, C, G and T) stays an N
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

/// The most alignment matrix cells a thread keeps between calls: what a 1,000-residue query needs
/// against a 128-position consensus, about 650 KB. A longer query still aligns, but its matrices are
/// freed when its call returns.
const KEPT_ALIGN_CELLS: usize = 1_001 * 129;

/// Per-domain results as every interface returns them: one per domain from
/// [`Annotator::number_domains`] or [`Annotator::segment_domains`], or, when the sequence couldn't
/// be searched, its error as the single result.
pub fn per_domain<T>(results: Result<Vec<T>, SequenceError>) -> Vec<Result<T, SequenceError>> {
    match results {
        Ok(results) => results.into_iter().map(Ok).collect(),
        Err(e) => vec![Err(e)],
    }
}

/// Annotator for numbering sequences
#[cfg_attr(
    feature = "python",
    pyclass(name = "_Annotator", module = "immunum._internal")
)]
#[cfg_attr(feature = "wasm", wasm_bindgen::prelude::wasm_bindgen(skip_typescript))]
#[derive(Clone, Serialize, Deserialize)]
pub struct Annotator {
    pub(crate) matrices: Vec<(Chain, ScoringMatrix)>,
    pub(crate) scheme: Scheme,
    pub(crate) chains: Vec<Chain>,
    pub(crate) min_confidence: f32,
    pub(crate) nucletide_input: bool,
    pub(crate) repair_frameshifts: bool,
}

impl Annotator {
    pub fn new(chains: &[Chain], scheme: Scheme, min_confidence: Option<f32>) -> Result<Self> {
        Annotator::new_nt(chains, scheme, None, min_confidence)
    }

    pub fn new_nt(
        chains: &[Chain],
        scheme: Scheme,
        repair_frameshifts: Option<bool>,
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
            chains: chains.to_vec(),
            min_confidence: min_confidence.unwrap_or(DEFAULT_MIN_CONFIDENCE),
            nucletide_input: repair_frameshifts.is_some(),
            repair_frameshifts: repair_frameshifts.unwrap_or(false),
        })
    }

    /// An annotator from chain and scheme names, as a user writes them: see [`Chain::parse_names`]
    /// for the chains and [`Scheme`] for the scheme.
    pub fn from_names<'a>(
        chains: impl IntoIterator<Item = &'a str>,
        scheme: &str,
        min_confidence: Option<f32>,
    ) -> Result<Self> {
        Self::new(
            &Chain::parse_names(chains)?,
            scheme.parse()?,
            min_confidence,
        )
    }

    /// Number a sequence by aligning to the configured chain types and applying the numbering scheme
    pub fn number(&self, sequence: &str) -> Result<NumberingResult, SequenceError> {
        let sequence = &sequence.to_ascii_uppercase();
        if self.nucletide_input {
            validate_nucleotide_sequence(sequence)?;
        } else {
            validate_aminoacid_sequence(sequence)?;
        }
        Ok(self.best_domain(sequence)?.numbered_as(self.scheme))
    }

    /// Segment a sequence into FR/CDR regions
    pub fn segment(&self, sequence: &str) -> Result<SegmentResult, SequenceError> {
        Ok(self
            .number(sequence)?
            .segment_within(sequence, 0..sequence.len()))
    }

    /// Every domain in `sequence` numbered under this annotator's scheme, ordered by position; see
    /// [`Annotator::domains`] for how they're found, and for the error when there is none.
    pub fn number_domains(&self, sequence: &str) -> Result<Vec<NumberingResult>, SequenceError> {
        Ok(self
            .domains(sequence)?
            .iter()
            .map(|domain| domain.numbered_as(self.scheme))
            .collect())
    }

    /// The FR/CDR split of every domain in `sequence`, ordered by position; see
    /// [`Annotator::domains`] for how they're found. Every residue lands in exactly one domain's
    /// segments: a domain's prefix holds the residues since the previous domain (or the start of the
    /// sequence), and only the last domain has the residues after it as its postfix. The domains'
    /// segments in order therefore rebuild `sequence`. See [`Annotator::domains`] for the error when
    /// there is no domain.
    pub fn segment_domains(&self, sequence: &str) -> Result<Vec<SegmentResult>, SequenceError> {
        let domains = self.number_domains(sequence)?;
        let mut start = 0;
        Ok(domains
            .iter()
            .enumerate()
            .map(|(i, domain)| {
                let end = if i + 1 == domains.len() {
                    sequence.len()
                } else {
                    domain.query_end + 1
                };
                let segments = domain.segment_within(sequence, start..end);
                start = end;
                segments
            })
            .collect())
    }

    /// Every variable domain in `sequence`, ordered by position; never empty.
    ///
    /// Aligns the sequence and keeps the best alignment's domain, then searches the residues before and
    /// after it the same way, each on its own, so every domain is the best alignment of the residues
    /// around it that no other domain holds. A part stops being searched once it is shorter than
    /// [`MIN_SEQUENCE_LENGTH`] or its best alignment falls below the minimum confidence. A domain
    /// shorter than [`MIN_SEQUENCE_LENGTH`] is not reported, but the residues around it are searched.
    ///
    /// When there is no domain, the error says why, from the best alignment of the whole sequence:
    /// [`SequenceError::LowConfidence`] when it falls below the minimum confidence, as
    /// [`Annotator::number`] reports it, or [`SequenceError::DomainTooShort`] when it is confident but
    /// too short and the residues around it hold no domain either.
    pub fn domains(&self, sequence: &str) -> Result<Vec<Domain>, SequenceError> {
        let min_seq_len;
        let sequence = &sequence.to_ascii_uppercase();
        if self.nucletide_input {
            validate_nucleotide_sequence(sequence)?;
            min_seq_len = MIN_SEQUENCE_LENGTH * 3;
        } else {
            validate_aminoacid_sequence(sequence)?;
            min_seq_len = MIN_SEQUENCE_LENGTH;
        }
        let best = self.best_domain(sequence)?;
        let best_length = best.query_end + 1 - best.query_start;

        // Every confident alignment found, with the part of the sequence it was the best of
        let mut found = vec![(best, 0..sequence.len())];
        let mut domains = Vec::new();
        while let Some((domain, part)) = found.pop() {
            for side in [
                part.start..domain.query_start,
                domain.query_end + 1..part.end,
            ] {
                if side.len() >= min_seq_len {
                    let next = self.aligned_domain(sequence, side.clone());
                    if next.confidence >= self.min_confidence {
                        found.push((next, side));
                    }
                }
            }
            if domain.query_end + 1 - domain.query_start >= min_seq_len {
                domains.push(domain);
            }
        }
        if domains.is_empty() {
            return Err(SequenceError::DomainTooShort {
                length: best_length,
                minimum: min_seq_len,
            });
        }

        domains.sort_by_key(|domain| domain.query_start);
        for i in 1..domains.len() {
            domains[i - 1].tail_limit = domains[i].query_start;
        }
        Ok(domains)
    }

    fn best_domain(&self, sequence: &str) -> Result<Domain, SequenceError> {
        let domain = self.aligned_domain(sequence, 0..sequence.len());
        if domain.confidence < self.min_confidence {
            return Err(SequenceError::LowConfidence {
                confidence: domain.confidence,
                threshold: self.min_confidence,
            });
        }
        Ok(domain)
    }

    // The domain of the best alignment of `sequence[part]`, whatever its confidence, placed in `sequence`
    fn aligned_domain(&self, sequence: &str, part: Range<usize>) -> Domain {
        let (chain, alignment, alignment_nt, rev_compl) =
            self.get_best_alignment(&sequence[part.clone()], self.repair_frameshifts);
        let confidence = if alignment.max_confidence_score > 0.0 {
            (alignment.confidence_score / alignment.max_confidence_score).clamp(0.0, 1.0)
        } else {
            0.0
        };

        // The strand the alignment used, so codon spans index the bases they were aligned on
        let sequence_nt: Option<Vec<u8>> = match rev_compl {
            Some(true) => Some(reverse_complement(sequence).into_bytes()),
            Some(false) => Some(sequence.as_bytes().to_vec()),
            None => None,
        };

        let (translated, codon_spans) = alignment_nt
            .map(|nt| (nt.translated, nt.codon_spans))
            .unzip();

        Domain::new(
            chain,
            alignment,
            confidence,
            part.start,
            sequence.len(),
            rev_compl,
            translated,
            codon_spans,
            sequence_nt,
        )
    }

    /// Align the sequence to all loaded chain types and return the best match
    /// If multiple chains were provided during initialization, this will align to all
    /// of them and return the best match. If only one chain was provided, it will
    /// align to that chain directly.
    fn get_best_alignment(
        &self,
        sequence: &str,
        repair_frameshifts: bool,
    ) -> (Chain, Alignment, Option<AlignmentNT>, Option<bool>) {
        ALIGN_BUFFER.with_borrow_mut(|buf| {
            // Align to all loaded chain types and find best match by raw alignment score
            let mut best: Option<(Chain, Alignment)> = None;
            let mut is_rev_compl: Option<bool> = None;
            let mut best_nt: Option<AlignmentNT> = None;
            for (chain, matrix) in &self.matrices {
                if self.nucletide_input {
                    for (i, &sequence) in [sequence, &reverse_complement(&sequence)]
                        .iter()
                        .enumerate()
                    {
                        let (alignment, alignment_nt) = align_nt(
                            sequence,
                            repair_frameshifts,
                            &matrix.positions,
                            Some(&mut *buf),
                        );
                        let is_better = match &best {
                            Some((_, prev)) => alignment.score > prev.score,
                            None => true,
                        };

                        if is_better {
                            is_rev_compl = Some(i == 1);
                            best = Some((*chain, alignment));
                            best_nt = Some(alignment_nt);
                        }
                    }
                } else {
                    let alignment = align(sequence, &matrix.positions, Some(&mut *buf));
                    let is_better = match &best {
                        Some((_, prev)) => alignment.score > prev.score,
                        None => true,
                    };
                    if is_better {
                        best = Some((*chain, alignment));
                    }
                }
            }
            buf.release_above(KEPT_ALIGN_CELLS);

            let (chain, alignment) = best.expect("`Annotator::new` rejects an empty chain list");
            (chain, alignment, best_nt, is_rev_compl)
        })
    }
}

fn frameshifts_from_translation_and_spans(
    codon_spans: &Vec<Range<usize>>,
    translated: &str,
) -> Vec<Frameshift> {
    let mut frameshifts: Vec<Frameshift> = Vec::new();
    for (idx, codon) in codon_spans.iter().enumerate() {
        let is_frameshift = codon.len() != 3;
        if !is_frameshift {
            continue;
        }

        let codon_len = codon.len();
        let is_insertion = codon_len > 3;
        let is_deletion = codon_len < 3;
        let is_imputed = translated.chars().nth(idx).unwrap() != 'X';
        if is_insertion {
            frameshifts.push(Frameshift {
                idx,
                kind: FrameshiftKind::Insertion((codon_len - 3) as u8),
                imputed: is_imputed,
            });
        } else if is_deletion {
            frameshifts.push(Frameshift {
                idx,
                kind: FrameshiftKind::Deletion((3 - codon_len) as u8),
                imputed: is_imputed,
            });
        }
    }
    frameshifts
}

/// A variable domain found in a sequence: the alignment that found it, before a numbering scheme is
/// applied. Number it under as many schemes as needed; none aligns again.
#[derive(Debug, Clone)]
pub struct Domain {
    chain: Chain,
    confidence: f32,
    query_start: usize,
    query_end: usize,
    cons_start: usize,
    cons_end: usize,
    // One alignment state per residue
    states: Vec<AlignedPosition>,
    // First index the AHo tail residue may not reach: the next domain's start, or the sequence end.
    tail_limit: usize,

    //NT additions
    /// If the alignment was performed on reverse complement
    pub reverse_complement: Option<bool>,
    pub translated: Option<String>,
    pub codon_spans: Option<Vec<Range<usize>>>,
    /// The whole query sequence, nucleotide input only
    pub sequence: Option<Vec<u8>>,
}

impl Domain {
    // `alignment` aligned the residues of the query sequence from `offset` on
    fn new(
        chain: Chain,
        alignment: Alignment,
        confidence: f32,
        offset: usize,
        tail_limit: usize,
        reverse_complement: Option<bool>,
        translated: Option<String>,
        codon_spans: Option<Vec<Range<usize>>>,
        sequence: Option<Vec<u8>>,
    ) -> Self {
        let states = match translated {
            Some(_) => alignment.positions, // NT alignment does not include flanking sequences
            None => alignment.positions[alignment.query_start..=alignment.query_end].to_vec(),
        };
        Self {
            chain,
            confidence,
            query_start: offset + alignment.query_start,
            query_end: offset + alignment.query_end,
            cons_start: alignment.cons_start as usize,
            cons_end: alignment.cons_end as usize,
            states,
            tail_limit,
            reverse_complement,
            translated,
            codon_spans,
            sequence,
        }
    }

    pub fn chain(&self) -> Chain {
        self.chain
    }

    /// Confidence of this domain's alignment
    pub fn confidence(&self) -> f32 {
        self.confidence
    }

    /// 0-based index of the domain's first residue in the searched sequence
    pub fn query_start(&self) -> usize {
        self.query_start
    }

    /// 0-based index of the domain's last residue
    pub fn query_end(&self) -> usize {
        self.query_end
    }

    /// First aligned consensus position
    pub fn cons_start(&self) -> usize {
        self.cons_start
    }

    /// Last aligned consensus position
    pub fn cons_end(&self) -> usize {
        self.cons_end
    }

    /// This domain numbered under `scheme`, from the alignment that found it. An error when `scheme`
    /// doesn't number this domain's chain.
    pub fn number(&self, scheme: Scheme) -> Result<NumberingResult> {
        scheme.validate_chain(self.chain)?;
        Ok(self.numbered_as(scheme))
    }

    // This domain numbered under `scheme`, which numbers its chain
    fn numbered_as(&self, scheme: Scheme) -> NumberingResult {
        let mut positions: Vec<Position> = apply_numbering(&self.states, scheme, self.chain);
        let mut query_end = self.query_end;

        let nt_input = self.reverse_complement.is_some();
        let mut codon_spans = self.codon_spans.clone();
        let mut translation = self.translated.clone();

        // AHo light chains carry one extra C-terminal position (149) beyond the IMGT-numbered
        // region: IMGT ends light chains at 127 -> AHo 148, so the 149 residue has no IMGT
        // state and is appended here when a residue follows, matching ANARCI's number_aho tail
        // rule. Heavy chains populate IMGT 128 -> AHo 149 directly and need no append.
        if scheme == Scheme::Aho
            && matches!(self.chain, Chain::IGK | Chain::IGL)
            && positions.last() == Some(&Position::new(148))
        {
            if nt_input {
                if query_end + 3 < self.tail_limit {
                    positions.push(Position::new(149));
                    let codon = query_end + 1..query_end + 4;
                    let seq = self.sequence.as_ref().unwrap();
                    let amino_acid = translate_codon(&seq[codon.clone()]) as char;
                    translation.as_mut().unwrap().push(amino_acid);
                    codon_spans.as_mut().unwrap().push(codon);
                    query_end += 3;
                }
            } else if query_end + 1 < self.tail_limit {
                positions.push(Position::new(149));
                query_end += 1;
            }
        }

        let nucleotide = match nt_input {
            true => {
                let frameshifts = frameshifts_from_translation_and_spans(
                    &codon_spans.as_ref().unwrap(),
                    &translation.as_ref().unwrap(),
                );
                let has_frameshifts = frameshifts.len() > 0;
                let contains_stop_codon = translation.as_ref().unwrap().contains('*');
                Some(NucleotideNumbering {
                    strand: if self.reverse_complement.unwrap() {
                        Strand::Reverse
                    } else {
                        Strand::Forward
                    },
                    frameshifts,
                    codon_spans: codon_spans.unwrap(),
                    translated: translation.unwrap(),
                    is_productive: !(has_frameshifts || contains_stop_codon),
                })
            }
            false => None,
        };

        NumberingResult {
            chain: self.chain,
            scheme,
            positions,
            cons_start: self.cons_start,
            cons_end: self.cons_end,
            confidence: self.confidence,
            query_start: self.query_start,
            query_end,
            nucleotide,
        }
    }
}

impl NumberingResult {
    /// Each numbered position with its residue. `sequence` is the whole sequence that was numbered,
    /// flanking residues included. For nucleotide input the residues are the amino acids the
    /// codons translate to, frameshifts repaired, not the bases.
    pub fn residues<'a>(
        &'a self,
        sequence: &'a str,
    ) -> Result<impl Iterator<Item = (&'a Position, char)> + 'a> {
        let residues = match &self.nucleotide {
            Some(nucleotide) => nucleotide.translated.as_str(),
            None => self.numbered(sequence)?,
        };
        Ok(self.positions.iter().zip(residues.chars()))
    }

    /// The FR/CDR split of `sequence`, the whole sequence that was numbered. The residues before the
    /// numbered ones open the prefix and the residues after them close the postfix, so the regions in
    /// order rebuild `sequence`.
    pub fn segment(&self, sequence: &str) -> Result<SegmentResult> {
        self.numbered(sequence)?;
        Ok(self.segment_within(sequence, 0..sequence.len()))
    }

    // The FR/CDR split of `sequence[span]`, which holds the residues this result numbered: the
    // residues of `span` before them open the prefix and those after them close the postfix
    fn segment_within(&self, sequence: &str, span: Range<usize>) -> SegmentResult {
        let nucleotide = if self.nucleotide.is_some() {
            let nt_numbering = self.nucleotide.as_ref().unwrap();
            let temp;
            let sequence = match nt_numbering.strand {
                Strand::Reverse => {
                    temp = reverse_complement(sequence);
                    temp.as_str()
                }
                Strand::Forward => sequence,
            };
            let codon_spans: &Vec<Range<usize>> = &nt_numbering.codon_spans;
            let mut map = segment_positions_nt(
                &self.positions,
                sequence,
                self.scheme,
                self.chain,
                codon_spans,
            );
            let [mut prefix, fr1, cdr1, fr2, cdr2, fr3, cdr3, fr4, mut postfix] =
                SEGMENT_NAMES.map(|name| map.remove(name).unwrap_or_default());
            prefix.insert_str(0, &sequence[span.start..self.query_start]);
            postfix.push_str(&sequence[self.query_end + 1..span.end]);

            Some(SegmentResultNT {
                prefix,
                fr1,
                cdr1,
                fr2,
                cdr2,
                fr3,
                cdr3,
                fr4,
                postfix,
            })
        } else {
            None
        };

        let mut map = if self.nucleotide.is_some() {
            let nt_numbering = self.nucleotide.as_ref().unwrap();
            segment_positions(
                &self.positions,
                &nt_numbering.translated,
                self.scheme,
                self.chain,
            )
        } else {
            let numbered = &sequence[self.query_start..=self.query_end];
            segment_positions(&self.positions, numbered, self.scheme, self.chain)
        };

        let [mut prefix, fr1, cdr1, fr2, cdr2, fr3, cdr3, fr4, mut postfix] =
            SEGMENT_NAMES.map(|name| map.remove(name).unwrap_or_default());

        if self.nucleotide.is_none() {
            prefix.insert_str(0, &sequence[span.start..self.query_start]);
            postfix.push_str(&sequence[self.query_end + 1..span.end]);
        }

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
            nucleotide,
        }
    }

    // The residues of `sequence` this result numbered
    fn numbered<'a>(&self, sequence: &'a str) -> Result<&'a str> {
        sequence
            .get(self.query_start..=self.query_end)
            .ok_or(Error::WrongSequence {
                start: self.query_start,
                end: self.query_end,
                length: sequence.len(),
            })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::types::ALL_CHAINS;

    #[test]
    fn test_create_annotator() {
        let annotator = Annotator::new(ALL_CHAINS, Scheme::IMGT, None).unwrap();
        assert_eq!(annotator.matrices.len(), 7);
    }

    #[test]
    fn test_create_annotator_with_chains() {
        let annotator = Annotator::new(&[Chain::IGH, Chain::IGK], Scheme::IMGT, None).unwrap();
        assert_eq!(annotator.matrices.len(), 2);
    }

    // The range was only checked by the Python wrapper; JavaScript, Polars and the CLI accepted any value.
    #[test]
    fn min_confidence_must_lie_in_zero_to_one() {
        for accepted in [None, Some(0.0), Some(1.0)] {
            assert!(Annotator::new(&[Chain::IGH], Scheme::IMGT, accepted).is_ok());
        }
        for rejected in [-0.01, 1.01, f32::NAN] {
            assert!(matches!(
                Annotator::new(&[Chain::IGH], Scheme::IMGT, Some(rejected)),
                Err(Error::InvalidMinConfidence(_))
            ));
        }
    }

    #[test]
    fn test_number_igh_sequence() {
        let annotator = Annotator::new(ALL_CHAINS, Scheme::IMGT, None).unwrap();

        // Known IGH sequence
        let sequence =
            "QVQLVQSGAEVKRPGSSVTVSCKASGGSFSTYALSWVRQAPGRGLEWMGGVIPLLTITNYAPRFQGRITITADRSTSTAYLELNSLRPEDTAVYYCAREGTTGKPIGAFAHWGQGTLVTVSS";

        let result = annotator.number(sequence).unwrap();

        // Should detect as IGH
        assert_eq!(result.chain, Chain::IGH);
        assert_eq!(result.scheme, Scheme::IMGT);
        assert!(result.confidence > 0.0 && result.confidence <= 1.0);
        assert_eq!(
            result.positions.len(),
            result.query_end - result.query_start + 1
        );
    }

    #[test]
    fn test_number_with_single_chain() {
        let annotator = Annotator::new(&[Chain::IGH], Scheme::IMGT, None).unwrap();
        let sequence =
            "QVQLVQSGAEVKRPGSSVTVSCKASGGSFSTYALSWVRQAPGRGLEWMGGVIPLLTITNYAPRFQGRITITADRSTSTAYLELNSLRPEDTAVYYCAREGTTGKPIGAFAHWGQGTLVTVSS";

        let result = annotator.number(sequence).unwrap();
        assert_eq!(result.chain, Chain::IGH);
    }

    #[test]
    fn test_empty_sequence() {
        let annotator = Annotator::new(ALL_CHAINS, Scheme::IMGT, None).unwrap();
        let result = annotator.number("");
        assert!(result.is_err());
    }

    // Full IGH from the task description (FR1 through FR4)
    const FULL_IGH: &str = "EVQLVESGGGLVQPGGSLRLSCAASGFNVSYSSIHWVRQAPGKGLEWVAYIYPSSGYTSYADSVKGRFTISADTSKNTAYLQMNSLRAEDTAVYYCARSYSTKLAMDYWGQGTLVTVSS";

    // PDB 1EFQ chain A, from fixtures/validation/ab_K_imgt.csv.
    const KAPPA: &str = "DIVMTQSPDSLAVSLGERATINCKSSQSVLYSSNSKNYLAWYQDKPGQPPKLLIYWASTRESGVPDRFSGSGSGTDFTLTISSLQAEDVAVYYCQQYYSTPYSFGQGTKLEIK";
    // The human kappa constant region. AHo numbers the residue after a kappa domain as position 149.
    const KAPPA_CONSTANT: &str = "RTVAAPSVFIFPPSDEQLKSGTASVVCLLNNFYPREAKVQWKVDNALQSGNSQESVTEQDSKDSTYSLSSTLTLSKADYEKHKVYACEVTHQGLSSPVTKSFNRGEC";
    const LINKER: &str = "GGGGSGGGGSGGGGS";
    const ANTIBODY_CHAINS: &[Chain] = &[Chain::IGH, Chain::IGK, Chain::IGL];

    fn spans(sequence: &str) -> Vec<(usize, usize, Chain)> {
        Annotator::new(ANTIBODY_CHAINS, Scheme::IMGT, None)
            .unwrap()
            .domains(sequence)
            .unwrap()
            .iter()
            .map(|domain| (domain.query_start, domain.query_end, domain.chain))
            .collect()
    }

    #[test]
    fn a_domain_numbers_like_number_in_every_scheme() {
        let kappa_with_constant = format!("{KAPPA}{KAPPA_CONSTANT}");
        let heavy_with_one = format!("{FULL_IGH}A");
        let kappa_with_one = format!("{KAPPA}A");
        for sequence in [
            FULL_IGH,
            KAPPA,
            kappa_with_constant.as_str(),
            heavy_with_one.as_str(),
            kappa_with_one.as_str(),
        ] {
            for scheme in [
                Scheme::IMGT,
                Scheme::Kabat,
                Scheme::Chothia,
                Scheme::Martin,
                Scheme::Aho,
            ] {
                let annotator = Annotator::new(ANTIBODY_CHAINS, scheme, None).unwrap();
                let expected = annotator.number(sequence).unwrap();
                let domains = annotator.domains(sequence).unwrap();
                assert_eq!(domains.len(), 1, "{scheme} {sequence}");
                let got = domains[0].number(scheme).unwrap();
                assert_eq!(got.positions, expected.positions, "{scheme} {sequence}");
                assert_eq!(
                    (got.query_start, got.query_end),
                    (expected.query_start, expected.query_end)
                );
                assert_eq!(
                    (got.chain, got.cons_start, got.cons_end),
                    (expected.chain, expected.cons_start, expected.cons_end)
                );
                assert_eq!(got.confidence, expected.confidence);
            }
        }
    }

    #[test]
    fn aho_numbers_the_residue_after_a_kappa_domain() {
        let sequence = format!("{KAPPA}{KAPPA_CONSTANT}");
        let annotator = Annotator::new(ANTIBODY_CHAINS, Scheme::IMGT, None).unwrap();
        let domain = &annotator.domains(&sequence).unwrap()[0];
        assert_eq!(domain.number(Scheme::IMGT).unwrap().query_end, 112);
        assert_eq!(domain.number(Scheme::Aho).unwrap().query_end, 113);
    }

    #[test]
    fn finds_both_domains_of_an_scfv() {
        assert_eq!(
            spans(&format!("{FULL_IGH}{LINKER}{KAPPA}")),
            vec![(0, 118, Chain::IGH), (134, 246, Chain::IGK)]
        );
    }

    #[test]
    fn a_kappa_domain_keeps_its_aho_tail_out_of_the_next_domain() {
        let sequence = format!("{KAPPA}{FULL_IGH}");
        let annotator = Annotator::new(ANTIBODY_CHAINS, Scheme::IMGT, None).unwrap();
        let domains = annotator.domains(&sequence).unwrap();
        assert_eq!(domains.len(), 2);
        let first = domains[0].number(Scheme::Aho).unwrap();
        assert!(first.query_end < domains[1].query_start);
    }

    // The residues after a domain are aligned on their own, so a domain that lost its N-terminal
    // residues can skip the consensus positions it lacks, as it can at the start of a sequence.
    #[test]
    fn an_n_truncated_domain_after_another_numbers_like_on_its_own() {
        let annotator = Annotator::new(ANTIBODY_CHAINS, Scheme::IMGT, None).unwrap();
        for start in [40, 60, 80] {
            let truncated = &FULL_IGH[start..];
            let domains = annotator
                .domains(&format!("{FULL_IGH}{truncated}"))
                .unwrap();
            assert_eq!(domains.len(), 2, "FULL_IGH[{start}..]");
            let got = domains[1].number(Scheme::IMGT).unwrap();
            let expected = annotator.number(truncated).unwrap();
            assert_eq!(got.positions, expected.positions, "FULL_IGH[{start}..]");
            assert_eq!(
                (got.query_start, got.query_end),
                (
                    FULL_IGH.len() + expected.query_start,
                    FULL_IGH.len() + expected.query_end
                )
            );
            assert_eq!(got.confidence, expected.confidence);
        }
    }

    #[test]
    fn finds_abutting_domains() {
        assert_eq!(
            spans(&format!("{FULL_IGH}{KAPPA}")),
            vec![(0, 118, Chain::IGH), (119, 231, Chain::IGK)]
        );
    }

    #[test]
    fn keeps_a_truncated_domain_beside_a_full_one() {
        assert_eq!(
            spans(&format!("{FULL_IGH}{}", &KAPPA[..57])),
            vec![(0, 118, Chain::IGH), (119, 175, Chain::IGK)]
        );
    }

    #[test]
    fn an_x_inside_a_domain_keeps_it_whole() {
        let sequence = format!("{}X{}", &FULL_IGH[..60], &FULL_IGH[61..]);
        assert_eq!(spans(&sequence), vec![(0, 118, Chain::IGH)]);
    }

    // Why `sequence` holds no domain
    fn no_domain(sequence: &str) -> &'static str {
        Annotator::new(ANTIBODY_CHAINS, Scheme::IMGT, None)
            .unwrap()
            .domains(sequence)
            .unwrap_err()
            .kind()
    }

    #[test]
    fn a_constant_region_holds_no_domain() {
        assert_eq!(no_domain(KAPPA_CONSTANT), "low_confidence");
    }

    #[test]
    fn an_x_run_holds_no_domain() {
        assert_eq!(no_domain(&"X".repeat(300)), "low_confidence");
    }

    #[test]
    fn segment_domains_puts_every_residue_in_exactly_one_domain() {
        let annotator = Annotator::new(ANTIBODY_CHAINS, Scheme::IMGT, None).unwrap();
        let (leader, tag) = ("MKYLL", "HHHHHH");
        let scfv = format!("{leader}{FULL_IGH}{LINKER}{KAPPA}{tag}");
        let segments = annotator.segment_domains(&scfv).unwrap();

        let rebuilt: String = segments
            .iter()
            .flat_map(|s| s.regions())
            .map(|(_, residues)| residues)
            .collect();
        assert_eq!(rebuilt, scfv);
        let flanks: Vec<_> = segments
            .iter()
            .map(|s| (s.prefix.as_str(), s.postfix.as_str()))
            .collect();
        assert_eq!(flanks, [(leader, ""), (LINKER, tag)]);

        // Between the flanks, each domain splits as it does on its own
        for (segments, domain) in segments.iter().zip([FULL_IGH, KAPPA]) {
            let alone = annotator.segment(domain).unwrap();
            assert_eq!(segments.regions()[1..8], alone.regions()[1..8]);
        }
    }

    #[test]
    fn segment_of_a_later_domain_needs_the_whole_sequence() {
        let scfv = format!("{FULL_IGH}{LINKER}{KAPPA}");
        let annotator = Annotator::new(ANTIBODY_CHAINS, Scheme::IMGT, None).unwrap();
        let kappa = annotator.domains(&scfv).unwrap()[1]
            .number(Scheme::IMGT)
            .unwrap();
        assert!(kappa.segment(&scfv).is_ok());
        assert!(kappa.segment(KAPPA).is_err());
    }

    #[test]
    fn an_annotator_is_shared_across_threads() {
        fn assert_sync<T: Send + Sync>() {}
        assert_sync::<Annotator>();
    }

    #[test]
    fn test_number_no_flanking_has_zero_query_start_end() {
        let annotator = Annotator::new(&[Chain::IGH], Scheme::IMGT, None).unwrap();
        let result = annotator.number(FULL_IGH).unwrap();
        assert_eq!(result.query_start, 0);
        assert_eq!(result.query_end, FULL_IGH.len() - 1);
        assert_eq!(result.positions.len(), FULL_IGH.len());
    }

    #[test]
    fn test_number_with_prefix() {
        let annotator = Annotator::new(&[Chain::IGH], Scheme::IMGT, None).unwrap();
        let prefix = "AAAAAA";
        let sequence = format!("{prefix}{FULL_IGH}");
        let result = annotator.number(&sequence).unwrap();
        assert_eq!(result.chain, Chain::IGH);
        assert_eq!(result.query_start, prefix.len());
        assert_eq!(result.query_end, sequence.len() - 1);
        assert_eq!(result.positions.len(), FULL_IGH.len());
    }

    #[test]
    fn test_number_with_suffix() {
        let annotator = Annotator::new(&[Chain::IGH], Scheme::IMGT, None).unwrap();
        let suffix = "AAAAAAA";
        let sequence = format!("{FULL_IGH}{suffix}");
        let result = annotator.number(&sequence).unwrap();
        assert_eq!(result.chain, Chain::IGH);
        assert_eq!(result.query_start, 0);
        assert_eq!(result.query_end, FULL_IGH.len() - 1);
        assert_eq!(result.positions.len(), FULL_IGH.len());
    }

    // Expected values from ANARCI: one residue past the domain is never part of it, except that AHo
    // numbers the residue after a light chain as position 149.
    #[test]
    fn test_one_trailing_residue_numbers_like_none() {
        let chains = [Chain::IGH, Chain::IGK, Chain::IGL];
        for scheme in [
            Scheme::IMGT,
            Scheme::Kabat,
            Scheme::Chothia,
            Scheme::Martin,
            Scheme::Aho,
        ] {
            let annotator = Annotator::new(&chains, scheme, None).unwrap();
            for domain in [FULL_IGH, KAPPA] {
                let bare = annotator.number(domain).unwrap();
                for residue in ["A", "G", "R", "W"] {
                    let sequence = format!("{domain}{residue}");
                    let with_tail = annotator.number(&sequence).unwrap();
                    let aho_light_tail = scheme == Scheme::Aho && bare.chain == Chain::IGK;
                    let mut expected = bare.positions.clone();
                    if aho_light_tail {
                        expected.push(Position::new(149));
                    }

                    assert_eq!(
                        with_tail.positions, expected,
                        "{scheme} {:?}+{residue}",
                        bare.chain
                    );
                    assert_eq!(
                        with_tail.query_end,
                        bare.query_start + expected.len() - 1,
                        "{scheme} {:?}+{residue}",
                        bare.chain
                    );
                    if !aho_light_tail {
                        assert_eq!(
                            annotator.segment(&sequence).unwrap().fr4,
                            annotator.segment(domain).unwrap().fr4,
                            "{scheme} {:?}+{residue}",
                            bare.chain
                        );
                    }
                }
            }
        }
    }

    /// Kabat segmentation, heavy and light. Guards the chain-specific region tables end to end:
    /// under Kabat, CDR-H2 is 50-65 (16 positions) while CDR-L2 is 50-56 (7), and light numbering
    /// stops at 107. A single shared table cannot produce both, which is what this catches.
    #[test]
    fn test_segment_kabat_heavy_and_light_differ() {
        let heavy_seq = "QVQLVQSGAEVKRPGSSVTVSCKASGGSFSTYALSWVRQAPGRGLEWMGGVIPLLTITNYAPRFQGRITITADRSTSTAYLELNSLRPEDTAVYYCAREGTTGKPIGAFAHWGQGTLVTVSS";
        let heavy = Annotator::new(&[Chain::IGH], Scheme::Kabat, None)
            .unwrap()
            .segment(heavy_seq)
            .unwrap();

        // Every residue lands in exactly one region, and nothing spills into prefix/postfix.
        let rebuilt = format!(
            "{}{}{}{}{}{}{}",
            heavy.fr1, heavy.cdr1, heavy.fr2, heavy.cdr2, heavy.fr3, heavy.cdr3, heavy.fr4
        );
        assert_eq!(
            rebuilt, heavy_seq,
            "Kabat heavy segments must reconstruct the input"
        );
        assert!(heavy.prefix.is_empty() && heavy.postfix.is_empty());

        // CDR-H1 is Kabat's five-residue 31-35, not the ten-residue AbM 26-35.
        assert!(
            heavy.cdr1.len() <= 7,
            "Kabat CDR-H1 should be ~5 residues (31-35, plus any 35A/35B), got {} in {:?}",
            heavy.cdr1.len(),
            heavy.cdr1
        );
        // CDR-H2 spans 50-65, so it is far longer than the seven-residue light CDR2.
        assert!(
            heavy.cdr2.len() >= 14,
            "Kabat CDR-H2 spans 50-65, expected >=14 residues, got {} in {:?}",
            heavy.cdr2.len(),
            heavy.cdr2
        );

        let light_seq = "DIQMTQSPSSLSASVGDRVTITCRASQSISSYLNWYQQKPGKAPKLLIYAASSLQSGVPSRFSGSGSGTDFTLTISSLQPEDFATYYCQQSYSTPPTFGQGTKVEIK";
        let light = Annotator::new(&[Chain::IGK], Scheme::Kabat, None)
            .unwrap()
            .segment(light_seq)
            .unwrap();
        let rebuilt = format!(
            "{}{}{}{}{}{}{}",
            light.fr1, light.cdr1, light.fr2, light.cdr2, light.fr3, light.cdr3, light.fr4
        );
        assert_eq!(
            rebuilt, light_seq,
            "Kabat light segments must reconstruct the input"
        );

        // CDR-L1 is 24-34: eleven positions, so clearly longer than CDR-H1.
        assert!(
            light.cdr1.len() >= 9,
            "Kabat CDR-L1 spans 24-34, expected >=9 residues, got {} in {:?}",
            light.cdr1.len(),
            light.cdr1
        );
        assert!(
            light.cdr2.len() <= 8,
            "Kabat CDR-L2 spans 50-56, expected <=8 residues, got {} in {:?}",
            light.cdr2.len(),
            light.cdr2
        );
        assert!(
            heavy.cdr2.len() > light.cdr2.len(),
            "Kabat CDR-H2 (50-65) must be longer than CDR-L2 (50-56)"
        );
    }

    /// Martin segmentation uses the AbM CDR definition, not Chothia's. On heavy chains AbM widens
    /// both loops -- H1 26-35 against Chothia's 26-32, H2 50-58 against 52-56 -- so the extra
    /// residues are exactly the ones Chothia hands to the flanking frameworks. On light chains AbM
    /// coincides with Kabat (24-34 / 50-56 / 89-97), which is what the light half checks.
    #[test]
    fn test_segment_martin_follows_abm_definition() {
        let heavy_seq = "QVQLVQSGAEVKRPGSSVTVSCKASGGSFSTYALSWVRQAPGRGLEWMGGVIPLLTITNYAPRFQGRITITADRSTSTAYLELNSLRPEDTAVYYCAREGTTGKPIGAFAHWGQGTLVTVSS";
        let martin = Annotator::new(&[Chain::IGH], Scheme::Martin, None)
            .unwrap()
            .segment(heavy_seq)
            .unwrap();
        let chothia = Annotator::new(&[Chain::IGH], Scheme::Chothia, None)
            .unwrap()
            .segment(heavy_seq)
            .unwrap();

        let rebuilt = format!(
            "{}{}{}{}{}{}{}{}{}",
            martin.prefix,
            martin.fr1,
            martin.cdr1,
            martin.fr2,
            martin.cdr2,
            martin.fr3,
            martin.cdr3,
            martin.fr4,
            martin.postfix
        );
        assert_eq!(
            rebuilt, heavy_seq,
            "Martin heavy segments must reconstruct the input"
        );

        // CDR-H1: AbM 26-35 = Chothia 26-32 plus 33, 34, 35, the first three Chothia FR2 residues.
        assert_eq!(
            martin.cdr1,
            format!("{}{}", chothia.cdr1, &chothia.fr2[..3]),
            "Martin CDR-H1 should extend Chothia's 26-32 to AbM's 26-35"
        );
        // CDR-H2: AbM 50-58 = Chothia 52-56 plus 50, 51 in front and 57, 58 behind.
        assert_eq!(
            martin.cdr2,
            format!(
                "{}{}{}",
                &chothia.fr2[chothia.fr2.len() - 2..],
                chothia.cdr2,
                &chothia.fr3[..2]
            ),
            "Martin CDR-H2 should span AbM's 50-58, not Chothia's 52-56"
        );
        // CDR-H3: AbM 95-102 opens one residue earlier than Chothia's 96-101 and closes one later.
        assert_eq!(
            martin.cdr3,
            format!(
                "{}{}{}",
                &chothia.fr3[chothia.fr3.len() - 1..],
                chothia.cdr3,
                &chothia.fr4[..1]
            ),
            "Martin CDR-H3 should span AbM's 95-102"
        );

        // AbM light is Kabat light, so both schemes must cut the same light chain identically.
        let light_seq = "DIQMTQSPSSLSASVGDRVTITCRASQSISSYLNWYQQKPGKAPKLLIYAASSLQSGVPSRFSGSGSGTDFTLTISSLQPEDFATYYCQQSYSTPPTFGQGTKVEIK";
        let martin_light = Annotator::new(&[Chain::IGK], Scheme::Martin, None)
            .unwrap()
            .segment(light_seq)
            .unwrap();
        let kabat_light = Annotator::new(&[Chain::IGK], Scheme::Kabat, None)
            .unwrap()
            .segment(light_seq)
            .unwrap();
        assert_eq!(
            (
                martin_light.cdr1.as_str(),
                martin_light.cdr2.as_str(),
                martin_light.cdr3.as_str()
            ),
            (
                kabat_light.cdr1.as_str(),
                kabat_light.cdr2.as_str(),
                kabat_light.cdr3.as_str()
            ),
            "AbM light (24-34 / 50-56 / 89-97) coincides with Kabat light"
        );
    }

    #[test]
    fn test_segment_igh_sequence() {
        let annotator = Annotator::new(&[Chain::IGH], Scheme::IMGT, None).unwrap();
        let sequence =
            "QVQLVQSGAEVKRPGSSVTVSCKASGGSFSTYALSWVRQAPGRGLEWMGGVIPLLTITNYAPRFQGRITITADRSTSTAYLELNSLRPEDTAVYYCAREGTTGKPIGAFAHWGQGTLVTVSS";
        let segments = annotator.segment(sequence).unwrap();
        assert_eq!(segments.fr1, "QVQLVQSGAEVKRPGSSVTVSCKAS");
        assert_eq!(segments.cdr1, "GGSFSTYA");
        assert_eq!(segments.cdr3, "AREGTTGKPIGAFAH");
        assert_eq!(segments.fr4, "WGQGTLVTVSS");
        assert!(segments.prefix.is_empty());
        assert!(segments.postfix.is_empty());
    }

    #[test]
    fn test_number_with_both_flanking() {
        let annotator = Annotator::new(&[Chain::IGH], Scheme::IMGT, None).unwrap();
        let prefix = "AAAAAA";
        let suffix = "AAAAAAA";
        let sequence = format!("{prefix}{FULL_IGH}{suffix}");
        let result = annotator.number(&sequence).unwrap();
        assert_eq!(result.chain, Chain::IGH);
        assert_eq!(result.query_start, prefix.len());
        assert_eq!(result.query_end, prefix.len() + FULL_IGH.len() - 1);
        assert_eq!(result.positions.len(), FULL_IGH.len());
    }

    #[test]
    fn residues_skip_the_flanking_residues() {
        let annotator = Annotator::new(&[Chain::IGH], Scheme::IMGT, None).unwrap();
        let sequence = format!("MGWSCIILFLVATATGVHSX{FULL_IGH}AAAAAAA");
        let flanked = annotator.number(&sequence).unwrap();
        let bare = annotator.number(FULL_IGH).unwrap();
        let got: Vec<_> = flanked.residues(&sequence).unwrap().collect();
        let expected: Vec<_> = bare.residues(FULL_IGH).unwrap().collect();
        assert_eq!(got, expected);
    }

    // Issue #58: residues the aligner leaves out were dropped instead of landing in prefix/postfix.
    #[test]
    fn segment_puts_flanking_residues_in_prefix_and_postfix() {
        let annotator = Annotator::new(&[Chain::IGH], Scheme::IMGT, None).unwrap();
        let sequence = "AAAAAQVQLQESGGGLVQPGGSLRLSCAASGFTFSNYKMNWVRQAPGKGLEWVSDISQSGASISYTGSVKGRFTISRDNAKNTLYLQMNSLKPEDTAVYYCARCPAPFTRDCFDVTSTTYAYRGQGTQVTVSSHHHHHHEPEA";
        let s = annotator.segment(sequence).unwrap();
        assert_eq!(s.prefix, "AAAAA");
        assert_eq!(s.postfix, "HHHHHHEPEA");
        assert_eq!(s.fr4, "RGQGTQVTVSS");
        let rebuilt = [
            &s.prefix, &s.fr1, &s.cdr1, &s.fr2, &s.cdr2, &s.fr3, &s.cdr3, &s.fr4, &s.postfix,
        ]
        .map(String::as_str)
        .concat();
        assert_eq!(rebuilt, sequence);
    }

    #[test]
    fn a_numbering_needs_the_sequence_it_numbered() {
        let annotator = Annotator::new(&[Chain::IGH], Scheme::IMGT, None).unwrap();
        let result = annotator.number(&format!("AAAAAA{FULL_IGH}")).unwrap();
        assert!(result.residues(FULL_IGH).is_err());
        assert!(result.segment(FULL_IGH).is_err());
    }

    /// Truncated but productive camel VHH reads from the Observed Antibody Space (Li et al. 2017,
    /// bactrian camel, run SRR3544217). Each aligns such that a Kabat heavy CDR1 or CDR3 collapses to
    /// a single residue, which asks `number_with_rules` to delete every base position but one. Three
    /// Kabat `deletion_order` tables were one entry short of that and sliced out of bounds, so these
    /// panicked at `numbering.rs:175` under Kabat while numbering fine under IMGT.
    const TRUNCATED_VHH_READS: &[(&str, &str)] = &[
        ("CDR1", "GWFRQAPGKEREGGAYIYTSDGIARYSDSVKGRFTISVDGVKKILFLQMNELKAEDTATYYCASTGRSNDCGPAQKLLLHSARGGRDFGIWGQGTQVTVS"),
        ("CDR3", "QLVESGGGLVQPGGSLRLSCAATGFTFSNNWMHWVRQAPGKGLEWVASISRSGGNTDYADSVKGRFTISRDNAKNTLYLHLNSLKPEDTAMYYCTNWGQGTQVTVS"),
        ("CDR1", "GWFRQAPGKEREGVAFISSEGAPTYADSVQGRFTISRNVLPERLSLQMTRLKAEDTAMYYCALDPSWDGRRIVLHGTFAAWECPREERQAFGVWGLGTQVTVS"),
        ("CDR3", "QLVESGGGLVQPGGSLRLSCAASGLTFSSHAMSWVRQAPGKGLEWVSGITGGGTSYYADPVKGRFTISRDNAKNSVYLQLNSLKAEDSAMYYCAKWGQGTQVTVS"),
        ("CDR1", "TWVRQAPGKGLEWVSTINSGGDSTYYADSVKGRFTISQDSAKNILYLQMRSLKPEDTAMYYCAARSVGWCPLFEHWLGKRAYTPGGYFANWGQGTQVTVS"),
        ("CDR1", "GWFRQAPGKEREGVAVIHKNIYVASNTPGAVFYADSVKGRFTISRDSAKNTLYLQMNSLKPEDAAMYSCAADSRYASCGWLLDRFRDFAYRGQGTQVTVS"),
    ];

    #[test]
    fn numbers_truncated_reads_under_kabat() {
        let annotator = Annotator::new(&[Chain::IGH], Scheme::Kabat, None).unwrap();

        for (region, sequence) in TRUNCATED_VHH_READS {
            let result = annotator
                .number(sequence)
                .unwrap_or_else(|err| panic!("{region} read failed to number: {err}"));

            assert_eq!(result.scheme, Scheme::Kabat);
            assert_eq!(
                result.positions.len(),
                result.query_end - result.query_start + 1,
                "{region} read got {} positions for {} aligned residues",
                result.positions.len(),
                result.query_end - result.query_start + 1,
            );
        }
    }

    #[test]
    fn numbers_truncated_reads_under_imgt_too() {
        let annotator = Annotator::new(&[Chain::IGH], Scheme::IMGT, None).unwrap();
        for (region, sequence) in TRUNCATED_VHH_READS {
            annotator
                .number(sequence)
                .unwrap_or_else(|err| panic!("{region} read failed to number under IMGT: {err}"));
        }
    }

    fn imgt_segments(sequence: &str) -> SegmentResult {
        Annotator::new(ANTIBODY_CHAINS, Scheme::IMGT, None)
            .unwrap()
            .segment(sequence)
            .unwrap()
    }

    // Mouse IGHV2-9*02 with G54V, a CDR3 and IGHJ4. IGHV2 has a 7-residue CDR2.
    #[test]
    fn a_variable_cdr2_residue_keeps_fr2_whole() {
        for residue in ["I", "N", "H", "Q", "W", "G"] {
            let sequence = format!("QVQLKESGPGLVAPSQSLSITCTVSGFSLTSYGVHWVRQPPGKGLEWLVV{residue}WAGGSTNYNSALMSRLSISKDNSKSQVFLKMNSLQTDDTAMYYCARDRGYYAMDYWGQGTSVTVSS");
            let segments = imgt_segments(&sequence);
            assert_eq!(segments.fr2, "VHWVRQPPGKGLEWLVV", "{residue}");
            assert_eq!(segments.cdr2, format!("{residue}WAGGST"), "{residue}");
        }
    }

    /// The only heavy chains in `fixtures/validation/ab_H_imgt.csv` with a real FR2 deletion,
    /// with ANARCI's IMGT numbering of FR2 (39-55). 5gjs_H has the same sequence as 5gjt_H.
    const FR2_DELETION_HEAVY_CHAINS: &[(&str, &str, &str)] = &[
        (
            "5gjt_H",
            "QVQLQESGPGLVKPSETLSLTCSVSGASISSYYWIWIRQPGKGLEWIGRFYTSGSPNYNPSLRSRVTMSVDTSKNQFSLKLTSVTAADTAVYYCAREEHITFGGVIVRYWGQGTLVTVSP",
            "39W 40I 41W 42I 43R 44Q 46P 47G 48K 49G 50L 51E 52W 53I 54G 55R",
        ),
        (
            "1mfe_H",
            "EVQVQQSGTVLARPGASVKMSCKASGYTFTNYWMHWIKQRPGGLEWIGAIYPGNSATFYNHKFRAKTKLTAVTSTITAYMELSSLTNEDSAVYYCTRGGHGYYGDYWGQGASLTVSS",
            "39M 40H 41W 42I 43K 44Q 45R 46P 47G 49G 50L 51E 52W 53I 54G 55A",
        ),
        (
            "1yc8_B",
            "VQLVESGGGSVQAGGSLRLSCAVSGSTYSPCTTGWVRQAPGGLEWVSSISSPGTIYYQDSVKGRFTISRDNAKNTVYLQMNSLQREDTGMYYCQIQCRSIREYWGQGTQVTVS",
            "39T 40G 41W 42V 43R 44Q 45A 46P 47G 49G 50L 51E 52W 53V 54S 55S",
        ),
    ];

    // Antibody FR2 has a conservation multiplier floor (see `conservation_multiplier_floor` in
    // build.rs), so a gap anywhere in it costs at least as much as at a conserved position. That
    // keeps FR2 whole when CDR2 is mutated, but it also makes the real FR2 deletions in these chains
    // more expensive: 5gjt_H's gap sits at 45, the one antibody FR2 position the floor raised once
    // the occupancy check was dropped. If the floor grows, these deletions are the first to leave
    // FR2 for a neighbouring CDR (at a floor of 5.0, 5gjt_H's moves to CDR1). The IGH validation
    // test would not notice: it asserts a 99% perfect rate, which leaves room for about 20
    // regressions.
    #[test]
    fn a_real_fr2_deletion_stays_in_fr2() {
        let annotator = Annotator::new(&[Chain::IGH], Scheme::IMGT, None).unwrap();
        for (header, sequence, expected_fr2) in FR2_DELETION_HEAVY_CHAINS {
            let result = annotator.number(sequence).unwrap();
            let fr2 = result
                .residues(sequence)
                .unwrap()
                .filter(|(position, _)| (39..=55).contains(&position.number))
                .map(|(position, residue)| format!("{position}{residue}"))
                .collect::<Vec<_>>()
                .join(" ");
            assert_eq!(fr2, *expected_fr2, "{header}");
        }
    }

    // Human IGKV1-39*01 and IGKJ1 with an extra S in FR1
    #[test]
    fn an_extra_fr1_residue_keeps_residue_1() {
        let segments = imgt_segments("DIQMTQSPSSSLSASVGDRVTITCRASQSISSYLNWYQQKPGKAPKLLIYAASSLQSGVPSRFSGSGSGTDFTLTISSLQPEDFATYYCQQSYSTPWTFGQGTKVEIK");
        assert_eq!(segments.prefix, "");
        assert_eq!(segments.fr1, "DIQMTQSPSSSLSASVGDRVTITCRAS");
    }

    // Alpaca IGHV3-3*01 up to C104; the FR4 that follows each CDR3 lacks two J residues.
    const VHH_TO_CDR3: &str = "QVQLVESGGGLVQAGGSLRLSCAASGRTFSSYAMGWFRQAPGKEREFVAAISWSGGSTYYADSVKGRFTISRDNAKNTVYLQMNSLKPEDTAVYYC";
    const SHORT_FR4: &str = "WGQGTVSS";

    #[test]
    fn a_tag_after_a_short_fr4_stays_out_of_the_domain() {
        let cdr3 = "AASGYYSGTSYGPSAS";
        let segments = imgt_segments(&format!("{VHH_TO_CDR3}{cdr3}{SHORT_FR4}GGGGSHHHHHH"));
        assert_eq!(segments.cdr3, cdr3);
        assert!(segments.fr4.starts_with("WGQG"), "{}", segments.fr4);
        assert!(segments.postfix.ends_with("GGGGSHHHHHH"));
    }

    #[test]
    fn a_long_cdr3_before_a_tail_keeps_its_fr4() {
        let cdr3 = "AADPTRGLSYSGQWERPDYAS";
        let segments = imgt_segments(&format!(
            "{VHH_TO_CDR3}{cdr3}{SHORT_FR4}{LINKER}{KAPPA_CONSTANT}"
        ));
        assert_eq!(segments.cdr3, cdr3);
        assert!(segments.fr4.starts_with("WGQG"), "{}", segments.fr4);
    }

    // Synthetic naive heavy chain, codon 1 through FR4: IGHV3-23*01, IGHD3-16*01, IGHJ4*01 (the
    // HEAVY_DNA of the synthetic nucleotide tests)
    const HEAVY_DNA: &str = "GAGGTGCAGCTGTTGGAGTCTGGGGGAGGCTTGGTACAGCCTGGGGGGTCCCTGAGACTCTCCTGTGCAGCCTCTGGATTCACCTTTAGCAGCTATGCCATGAGCTGGGTCCGCCAGGCTCCAGGGAAGGGGCTGGAGTGGGTCTCAGCTATTAGTGGTAGTGGTGGTAGCACATACTACGCAGACTCCGTGAAGGGCCGGTTCACCATCTCCAGAGACAATTCCAAGAACACGCTGTATCTGCAAATGAACAGCCTGAGAGCCGAGGACACGGCCGTATATTACTGTGCGAAAGGGCATGATTACGTTTGGGGGAGTTATGCTTATACCAGGACAATTGACTACTGGGGCCAAGGAACCCTGGTCACCGTCTCCTCA";

    fn nucleotide_numbering(read: &str, repair_frameshifts: bool) -> NucleotideNumbering {
        Annotator::new_nt(
            ANTIBODY_CHAINS,
            Scheme::IMGT,
            Some(repair_frameshifts),
            Some(0.0),
        )
        .unwrap()
        .number(read)
        .unwrap()
        .nucleotide
        .expect("nucleotide input gives a nucleotide part")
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

    #[test]
    fn validate_nucleotide_sequence_correctly_rejects_aa_sequence() {
        let cdr3 = "AADPTRGLSYSGQWERPDYAS";

        let Err(error) = validate_nucleotide_sequence(cdr3) else {
            panic!("expected an amino-acid sequence to be rejected");
        };

        let SequenceError::InvalidSequence(message) = error else {
            panic!("expected InvalidSequence, got {error:?}");
        };
        assert!(message.contains("invalid character"), "{message}");
    }
}

#[cfg(test)]
#[path = "nt_tests/mod.rs"]
mod nt_tests;
