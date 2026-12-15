//! `immunum_number` and `immunum_number_domains`.

use std::collections::HashMap;
use std::sync::{Mutex, OnceLock};

use duckdb_loadable_macros::{AsDuckDBType, AsVectorElement, AsWritableVectorElement};
use duckdb_neo::{Result, error::Error, types::List, vector::Vector};
use immunum::{Annotator, NumberingResult, Position, SequenceError, per_domain};

use crate::function::{AnnotatorFunction, reserve_list_field};

/// One numbered residue: its position, such as `111A`, and its amino acid.
///
/// Both are shared strings rather than owned ones: a numbering holds some 120 residues, and
/// allocating two strings for each, then freeing them once the chunk is written, cost more than
/// numbering the sequences on 48 threads.
#[derive(AsDuckDBType, AsVectorElement, AsWritableVectorElement)]
pub(crate) struct Residue {
    position: &'static str,
    residue: &'static str,
}

/// `text`, kept for the rest of the process, once per distinct value.
fn intern(cache: &Mutex<HashMap<String, &'static str>>, text: String) -> &'static str {
    let mut cache = cache
        .lock()
        .unwrap_or_else(|poisoned| poisoned.into_inner());
    if let Some(&interned) = cache.get(&text) {
        return interned;
    }
    let interned: &'static str = Box::leak(text.clone().into_boxed_str());
    cache.insert(text, interned);
    interned
}

/// `position` as text, from a table of every number with no insertion or an insertion `A` to
/// `Z`, built once; any other insertion from a cache.
fn position_text(position: &Position) -> &'static str {
    const LETTERS: usize = 27;
    static TABLE: OnceLock<Vec<&'static str>> = OnceLock::new();
    static OTHERS: OnceLock<Mutex<HashMap<String, &'static str>>> = OnceLock::new();
    let table = TABLE.get_or_init(|| {
        (0..=u8::MAX)
            .flat_map(|number| {
                std::iter::once(None)
                    .chain(('A'..='Z').map(Some))
                    .map(move |insertion| Position { number, insertion })
            })
            .map(|position| &*Box::leak(position.to_string().into_boxed_str()))
            .collect()
    });
    let column = match position.insertion {
        None => Some(0),
        Some(letter @ 'A'..='Z') => Some(letter as usize - 'A' as usize + 1),
        Some(_) => None,
    };
    match column {
        Some(column) => table[position.number as usize * LETTERS + column],
        None => intern(OTHERS.get_or_init(Default::default), position.to_string()),
    }
}

/// `residue` as text: ASCII from a table built once, anything else from a cache.
fn residue_text(residue: char) -> &'static str {
    static ASCII: OnceLock<Vec<&'static str>> = OnceLock::new();
    static OTHERS: OnceLock<Mutex<HashMap<String, &'static str>>> = OnceLock::new();
    if residue.is_ascii() {
        let table = ASCII.get_or_init(|| {
            (0..128u8)
                .map(|byte| &*Box::leak((byte as char).to_string().into_boxed_str()))
                .collect()
        });
        table[residue as usize]
    } else {
        intern(OTHERS.get_or_init(Default::default), residue.to_string())
    }
}

/// The fields of Python's `Annotator.number`, as `immunum.polars.number` returns them: on failure
/// only `error` and `error_kind` are set.
#[derive(AsDuckDBType, AsVectorElement, AsWritableVectorElement)]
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
                                position: position_text(position),
                                residue: residue_text(residue),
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
