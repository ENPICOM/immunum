//! A variable domain found in a nucleotide sequence, before a numbering scheme is applied
use std::ops::Range;

use super::alignment::Alignment;
use super::annotator::{translate_codon, Frameshift, FrameshiftKind, Strand};
use super::numbering_result::NumberingResult;
use crate::alignment::AlignedPosition;
use crate::error::Result;
use crate::numbering::apply_numbering;
use crate::types::{Chain, Position, Scheme};

/// A variable domain found in a nucleotide sequence: the alignment that found it, before a
/// numbering scheme is applied. Number it under as many schemes as needed; none aligns again.
#[derive(Debug, Clone)]
pub struct Domain {
    /// Detected chain type
    pub chain: Chain,
    /// Confidence of this domain's alignment
    pub confidence: f32,
    /// 0-based index of the domain's first base in the searched sequence, on [`Domain::strand`]
    pub query_start: usize,
    /// 0-based index of the domain's last base, on [`Domain::strand`]
    pub query_end: usize,
    /// First aligned consensus position
    pub cons_start: usize,
    /// Last aligned consensus position
    pub cons_end: usize,
    // One alignment state per codon
    pub(crate) states: Vec<AlignedPosition>,
    // First index the AHo tail residue may not reach: the next domain's start, or the sequence end.
    pub(super) tail_limit: usize,
    /// The strand the domain was read on
    pub strand: Strand,
    // Each codon's amino acid, frameshifts repaired
    pub(crate) translated: String,
    // Each codon's bases in the read, on `strand`
    pub(crate) codon_spans: Vec<Range<usize>>,

    pub(crate) residue_after_end: Option<char>,
}

impl Domain {
    // `alignment` aligned the bases of the query sequence from `offset` on
    pub(super) fn new(
        chain: Chain,
        alignment: Alignment,
        confidence: f32,
        offset: usize,
        tail_limit: usize,
        strand: Strand,
        sequence: &str,
    ) -> Self {
        // Keep the residue after end of numbered part of domain to be added
        // if numbering in Aho scheme, read comment inside numbered_as()
        let (query_start, query_end) =
            (offset + alignment.query_start, offset + alignment.query_end);

        let residue_after_end =
            if matches!(chain, Chain::IGK | Chain::IGL) && query_end + 3 < tail_limit {
                let codon_after_end = &sequence[alignment.query_end + 1..alignment.query_end + 4];
                let residue = translate_codon(codon_after_end.as_bytes());
                Some(residue as char)
            } else {
                None
            };

        let codon_spans = alignment
            .codon_spans
            .iter()
            .map(|span| span.start + offset..span.end + offset)
            .collect();

        Self {
            chain,
            confidence,
            query_start,
            query_end,
            cons_start: alignment.cons_start as usize,
            cons_end: alignment.cons_end as usize,
            states: alignment.positions,
            tail_limit,
            strand,
            translated: alignment.translated,
            codon_spans,
            residue_after_end,
        }
    }

    /// This domain numbered under `scheme`, from the alignment that found it. An error when `scheme`
    /// doesn't number this domain's chain.
    pub fn number(&self, scheme: Scheme) -> Result<NumberingResult> {
        scheme.validate_chain(self.chain)?;
        Ok(self.numbered_as(scheme))
    }

    // This domain numbered under `scheme`, which numbers its chain
    pub(super) fn numbered_as(&self, scheme: Scheme) -> NumberingResult {
        let mut positions: Vec<Position> = apply_numbering(&self.states, scheme, self.chain);
        let mut query_end = self.query_end;

        let mut codon_spans = self.codon_spans.clone();
        let mut translation = self.translated.clone();

        // AHo light chains carry one extra C-terminal position (149) beyond the IMGT-numbered
        // region: IMGT ends light chains at 127 -> AHo 148, so the 149 residue has no IMGT
        // state and is appended here when a residue follows, matching ANARCI's number_aho tail
        // rule. Heavy chains populate IMGT 128 -> AHo 149 directly and need no append.
        if scheme == Scheme::Aho
            && positions.last() == Some(&Position::new(148))
            && query_end + 3 < self.tail_limit
        {
            if let Some(residue) = self.residue_after_end {
                positions.push(Position::new(149));
                translation.push(residue);
                codon_spans.push(query_end + 1..query_end + 4);
                query_end += 3;
            }
        }

        let frameshifts = frameshifts_from_translation_and_spans(&codon_spans, &translation);
        let has_frameshifts = !frameshifts.is_empty();
        let contains_stop_codon = translation.contains('*');

        NumberingResult {
            chain: self.chain,
            scheme,
            positions,
            cons_start: self.cons_start,
            cons_end: self.cons_end,
            confidence: self.confidence,
            query_start: self.query_start,
            query_end,
            strand: self.strand,
            frameshifts,
            codon_spans,
            translated: translation,
            is_productive: !(has_frameshifts || contains_stop_codon),
        }
    }
}

fn frameshifts_from_translation_and_spans(
    codon_spans: &[Range<usize>],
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
