//! `immunum_number` and `immunum_number_domains`.

use duckdb_neo::{AsDuckDB, Result, error::Error, types::List, vector::Vector};
use immunum::{Annotator, NumberingResult, SequenceError, per_domain};

use crate::function::{AnnotatorFunction, reserve_list_field};

/// One numbered residue: its position, such as `111A`, and its amino acid.
#[derive(AsDuckDB)]
pub(crate) struct Residue {
    position: String,
    residue: String,
}

/// The fields of Python's `Annotator.number`, as `immunum.polars.number` returns them: on failure
/// only `error` and `error_kind` are set.
#[derive(AsDuckDB)]
pub(crate) struct Numbering {
    chain: Option<String>,
    scheme: Option<String>,
    confidence: Option<f32>,
    numbering: Option<List<Residue>>,
    query_start: Option<u32>,
    query_end: Option<u32>,
    error: Option<String>,
    error_kind: Option<String>,
}

/// The position of the `numbering` field in [`Numbering`].
const NUMBERING_FIELD: usize = 3;

impl Numbering {
    fn new(result: std::result::Result<NumberingResult, SequenceError>, sequence: &str) -> Self {
        match result {
            Ok(result) => Self {
                chain: Some(result.chain.to_string()),
                scheme: Some(result.scheme.to_string()),
                confidence: Some(result.confidence),
                numbering: Some(List(
                    result
                        .residues(sequence)
                        .expect("`result` numbered `sequence`")
                        .map(|(position, residue)| {
                            Some(Residue {
                                position: position.to_string(),
                                residue: residue.to_string(),
                            })
                        })
                        .collect(),
                )),
                query_start: Some(result.query_start as u32),
                query_end: Some(result.query_end as u32),
                error: None,
                error_kind: None,
            },
            Err(e) => Self {
                chain: None,
                scheme: None,
                confidence: None,
                numbering: None,
                query_start: None,
                query_end: None,
                error: Some(e.to_string()),
                error_kind: Some(e.kind().to_string()),
            },
        }
    }

    fn residues(&self) -> usize {
        self.numbering
            .as_ref()
            .map_or(0, |numbering| numbering.0.len())
    }
}

pub(crate) struct Number;

impl AnnotatorFunction for Number {
    const NAME: &'static str = "immunum_number";
    const DESCRIPTION: &'static str = "Number an antibody or TCR sequence: its chain, scheme, \
        confidence, the {position, residue} of every numbered residue, and the 0-based \
        query_start and query_end of the numbered region. A sequence that can't be numbered \
        gives only error and error_kind.";

    type Row = Numbering;

    fn row(annotator: &Annotator, sequence: &str) -> Numbering {
        Numbering::new(annotator.number(sequence), sequence)
    }

    unsafe fn reserve(
        output: &mut Vector<'_, Numbering>,
        rows: &[Option<Numbering>],
    ) -> Result<()> {
        let residues = rows.iter().flatten().map(Numbering::residues).sum();
        // SAFETY: the caller writes `rows`, which hold `residues` residues.
        unsafe { reserve_list_field::<Numbering, Residue>(output, NUMBERING_FIELD, residues) }
    }
}

pub(crate) struct NumberDomains;

impl AnnotatorFunction for NumberDomains {
    const NAME: &'static str = "immunum_number_domains";
    const DESCRIPTION: &'static str = "Number every variable domain in a sequence, such as both \
        domains of an scFv, ordered by position: a list with a struct per domain, with the fields \
        of immunum_number. A sequence without a domain gives a list of one struct with only \
        error and error_kind.";

    type Row = List<Numbering>;

    fn row(annotator: &Annotator, sequence: &str) -> List<Numbering> {
        List(
            per_domain(annotator.number_domains(sequence))
                .into_iter()
                .map(|domain| Some(Numbering::new(domain, sequence)))
                .collect(),
        )
    }

    unsafe fn reserve(
        output: &mut Vector<'_, List<Numbering>>,
        rows: &[Option<List<Numbering>>],
    ) -> Result<()> {
        let domains = rows.iter().flatten().flat_map(|row| row.0.iter().flatten());
        let (count, residues) = domains.fold((0, 0), |(count, residues), domain| {
            (count + 1, residues + domain.residues())
        });
        // SAFETY: the caller writes `rows`, which hold `count` domains of `residues` residues.
        unsafe {
            output.set_child_size(count)?;
            let mut children = output
                .children_mut()
                .ok_or_else(|| Error::internal("a LIST vector without a child"))?;
            let mut domains = children.get_vector_at_mut::<Numbering>(0)?;
            reserve_list_field::<Numbering, Residue>(&mut domains, NUMBERING_FIELD, residues)
        }
    }
}
