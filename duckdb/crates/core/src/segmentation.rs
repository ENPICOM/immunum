//! `immunum_segment` and `immunum_segment_domains`.

use duckdb_neo::{AsDuckDB, Result, types::List, vector::Vector};
use immunum::{Annotator, SegmentResult, SequenceError, per_domain};

use crate::function::AnnotatorFunction;

/// The fields of Python's `Annotator.segment`, as `immunum.polars.segment` returns them: on
/// failure only `error` and `error_kind` are set.
#[derive(AsDuckDB)]
pub(crate) struct Segmentation {
    prefix: Option<String>,
    fr1: Option<String>,
    cdr1: Option<String>,
    fr2: Option<String>,
    cdr2: Option<String>,
    fr3: Option<String>,
    cdr3: Option<String>,
    fr4: Option<String>,
    postfix: Option<String>,
    error: Option<String>,
    error_kind: Option<String>,
}

impl Segmentation {
    fn new(result: std::result::Result<SegmentResult, SequenceError>) -> Self {
        match result {
            Ok(s) => Self {
                prefix: Some(s.prefix),
                fr1: Some(s.fr1),
                cdr1: Some(s.cdr1),
                fr2: Some(s.fr2),
                cdr2: Some(s.cdr2),
                fr3: Some(s.fr3),
                cdr3: Some(s.cdr3),
                fr4: Some(s.fr4),
                postfix: Some(s.postfix),
                error: None,
                error_kind: None,
            },
            Err(e) => Self {
                prefix: None,
                fr1: None,
                cdr1: None,
                fr2: None,
                cdr2: None,
                fr3: None,
                cdr3: None,
                fr4: None,
                postfix: None,
                error: Some(e.to_string()),
                error_kind: Some(e.kind().to_string()),
            },
        }
    }
}

pub(crate) struct Segment;

impl AnnotatorFunction for Segment {
    const NAME: &'static str = "immunum_segment";
    const DESCRIPTION: &'static str = "Split an antibody or TCR sequence into its framework and \
        CDR regions, with the residues before and after the numbered region as prefix and \
        postfix. A sequence that can't be numbered gives only error and error_kind.";

    type Row = Segmentation;

    fn row(annotator: &Annotator, sequence: &str) -> Segmentation {
        Segmentation::new(annotator.segment(sequence))
    }

    /// A segmentation holds no list.
    unsafe fn reserve(_: &mut Vector<'_, Segmentation>, _: &[Option<Segmentation>]) -> Result<()> {
        Ok(())
    }
}

pub(crate) struct SegmentDomains;

impl AnnotatorFunction for SegmentDomains {
    const NAME: &'static str = "immunum_segment_domains";
    const DESCRIPTION: &'static str = "Split every variable domain in a sequence into its framework \
        and CDR regions, ordered by position: a list with a struct per domain, with the fields of \
        immunum_segment, whose segments in order rebuild the sequence. A sequence without a \
        domain gives a list of one struct with only error and error_kind.";

    type Row = List<Segmentation>;

    fn row(annotator: &Annotator, sequence: &str) -> List<Segmentation> {
        List(
            per_domain(annotator.segment_domains(sequence))
                .into_iter()
                .map(|domain| Some(Segmentation::new(domain)))
                .collect(),
        )
    }

    unsafe fn reserve(
        output: &mut Vector<'_, List<Segmentation>>,
        rows: &[Option<List<Segmentation>>],
    ) -> Result<()> {
        let domains = rows.iter().flatten().map(|row| row.0.len()).sum();
        // SAFETY: the caller writes `rows`, which hold `domains` domains.
        unsafe { output.set_child_size(domains) }
    }
}
