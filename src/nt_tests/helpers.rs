//! Helpers shared by the nucleotide-input tests, on synthetic reads and on real ones

use crate::annotator::*;
use crate::types::IG_CHAINS;

// The translation of `dna` in the frame of its first base, the standard genetic code: a stop
// reads as *, and a codon with an N (or any base but A, C, G and T) as X
pub(super) fn translate(dna: &str) -> String {
    dna.as_bytes()
        .chunks_exact(3)
        .map(|codon| char::from(translate_codon(codon)))
        .collect()
}

// Every confidence is reported (minimum 0), so a test sees the value instead of LowConfidence
pub(super) fn nt(scheme: Scheme) -> Annotator {
    Annotator::new_nt(IG_CHAINS, scheme, Some(true), Some(0.0)).unwrap()
}

// `protein` numbered in protein mode, which takes no stop: a * is numbered as an unknown residue, X
pub(super) fn protein_numbering(protein: &str, scheme: Scheme) -> NumberingResult {
    Annotator::new(IG_CHAINS, scheme, Some(0.0))
        .unwrap()
        .number(&protein.replace('*', "X"))
        .unwrap()
}

// The nucleotide part of a result, which nucleotide input always gives
#[track_caller]
pub(super) fn nucleotide(got: &NumberingResult) -> &NucleotideNumbering {
    got.nucleotide
        .as_ref()
        .expect("nucleotide input gives a nucleotide part")
}

// `got`'s codons: one per numbered position, in read order, from `query_start` through
// `query_end`, a frameshift's codon as many bases as its kind says
pub(super) fn assert_codon_spans(got: &NumberingResult) {
    let spans = &nucleotide(got).codon_spans;
    assert_eq!(spans.len(), got.positions.len(), "one codon per position");
    assert_eq!(
        spans.first().map(|s| s.start),
        Some(got.query_start),
        "{spans:?}"
    );
    assert_eq!(
        spans.last().map(|s| s.end - 1),
        Some(got.query_end),
        "{spans:?}"
    );
    for pair in spans.windows(2) {
        assert!(
            pair[0].end <= pair[1].start,
            "codons out of order: {pair:?}"
        );
    }
    for frameshift in &nucleotide(got).frameshifts {
        let len = spans[frameshift.idx].len();
        let expected = match frameshift.kind {
            FrameshiftKind::Deletion(n) => 3 - usize::from(n),
            FrameshiftKind::Insertion(n) => 3 + usize::from(n),
        };
        assert_eq!(len, expected, "{frameshift:?}: its codon is {len} bases");
    }
}

// `got` is one frameshift of `result`, of `kind`, its codon the 2 or 4 bases it consumed and
// touching bases `near` of the read (one base either side allowed), numbered at one of
// `positions`. Its residue is imputed as `imputed` says (`None`: either), and `imputed` agrees with
// the residue: X exactly when it isn't imputed.
pub(super) fn assert_frameshift(
    result: &NumberingResult,
    got: &Frameshift,
    kind: FrameshiftKind,
    imputed: Option<bool>,
    near: Range<usize>,
    positions: &[Position],
) {
    assert_eq!(got.kind, kind, "{got:?}");
    if let Some(imputed) = imputed {
        assert_eq!(got.imputed, imputed, "{got:?}");
    }
    let residue = nucleotide(result).translated.chars().nth(got.idx);
    assert_eq!(got.imputed, residue != Some('X'), "{got:?}: residue {residue:?}");
    let span = frameshift_span(result, got);
    let consumed = match kind {
        FrameshiftKind::Deletion(n) => 3 - usize::from(n),
        FrameshiftKind::Insertion(n) => 3 + usize::from(n),
    };
    assert_eq!(span.len(), consumed, "bases consumed: {got:?} at {span:?}");
    assert!(
        span.start <= near.end && span.end >= near.start,
        "{got:?} at {span:?} isn't next to bases {near:?}"
    );
    let position = frameshift_position(result, got);
    assert!(
        positions.contains(&position),
        "{got:?} at {position} isn't numbered at one of {positions:?}"
    );
}

// The bases of the codon a frameshift of `result` is at
#[track_caller]
pub(super) fn frameshift_span(result: &NumberingResult, got: &Frameshift) -> Range<usize> {
    nucleotide(result)
        .codon_spans
        .get(got.idx)
        .unwrap_or_else(|| panic!("{got:?} indexes no codon"))
        .clone()
}

// The numbered position of the codon a frameshift of `result` is at
#[track_caller]
pub(super) fn frameshift_position(result: &NumberingResult, got: &Frameshift) -> Position {
    *result
        .positions
        .get(got.idx)
        .unwrap_or_else(|| panic!("{got:?} indexes no position"))
}
