//! What every function shares: the signature `(sequence, chains, scheme, min_confidence)`, a bind
//! that builds the [`Annotator`] once per call site, and an `exec` that writes one row per sequence.

use std::marker::PhantomData;

use duckdb_neo::{
    DuckDBType, FromValue, Result,
    bind_arguments::BindArguments,
    connection::Context,
    data_chunk::VectorCollection,
    error::Error,
    extension::Extension,
    scalar::{ScalarBindCallbacks, ScalarCallbacks, ScalarFunctionBuilder},
    signature::{FunctionDocumentationBuilder, FunctionParameter, SignatureBuilder},
    types::List,
    vector::{Unknown, Vector, WritableVectorElement},
};
use immunum::{Annotator, Chain, DEFAULT_MIN_CONFIDENCE, Scheme};

use crate::{CATEGORY, parallel};

/// An example heavy chain, for the documented examples.
pub(crate) const EXAMPLE_SEQUENCE: &str = "QVQLVQSGAEVKRPGSSVTVSCKASGGSFSTYALSWVRQAPGRGLEWMGGVIPLLTITNYAPRFQGRITITADRSTSTAYLELNSLRPEDTAVYYCAREGTTGKPIGAFAHWGQGTLVTVSS";

/// One of the extension's functions: its name, documentation, and what it makes of a sequence.
pub(crate) trait AnnotatorFunction: 'static {
    const NAME: &'static str;
    const DESCRIPTION: &'static str;

    /// The result of one sequence, which is the function's return type.
    type Row: DuckDBType + Send + for<'a> WritableVectorElement<Write<'a> = Self::Row>;

    /// The result for `sequence`.
    fn row(annotator: &Annotator, sequence: &str) -> Self::Row;

    /// Size the list children of `output` for `rows`, which are written next.
    ///
    /// # Safety
    /// Every child element sized here must be written by writing `rows` to `output`.
    unsafe fn reserve(output: &mut Vector<'_, Self::Row>, rows: &[Option<Self::Row>])
    -> Result<()>;
}

/// What `bind` makes of a call site's settings.
pub(crate) struct Bound {
    chains: Vec<Chain>,
    scheme: Scheme,
    min_confidence: f32,
    annotator: Annotator,
    /// DuckDB's `threads` setting when the query was bound: how many threads may number a chunk.
    threads: usize,
}

/// Call sites with the same settings bind the same annotator; `threads` changes no result.
impl PartialEq for Bound {
    fn eq(&self, other: &Self) -> bool {
        self.chains == other.chains
            && self.scheme == other.scheme
            && self.min_confidence.to_bits() == other.min_confidence.to_bits()
    }
}

/// The registered implementation of `F`; every call site's state lives in [`Bound`].
struct Function<F>(PhantomData<fn() -> F>);

// Argument positions, in signature order; DuckDB passes named arguments in this order too.
const CHAINS: usize = 1;
const SCHEME: usize = 2;
const MIN_CONFIDENCE: usize = 3;

/// Argument `index`, which must be a non-NULL constant.
fn constant<T: FromValue>(
    arguments: &BindArguments<'_>,
    function: &str,
    index: usize,
) -> Result<T> {
    let name = arguments.name(index)?;
    let value = arguments
        .value(index)?
        .ok_or_else(|| Error::invalid_input(format!("{function}: `{name}` must be a constant")))?;
    T::from_value(&value)?
        .ok_or_else(|| Error::invalid_input(format!("{function}: `{name}` must not be NULL")))
}

impl<F: AnnotatorFunction> ScalarBindCallbacks for Function<F> {
    /// Build the annotator from the constant settings, rejecting unknown chains and schemes at bind
    /// time rather than per row.
    fn bind(&self, context: &Context, arguments: BindArguments<'_>) -> Result<Self::BindData> {
        let chains = constant::<List<String>>(&arguments, F::NAME, CHAINS)?
            .0
            .into_iter()
            .map(|chain| {
                chain.ok_or_else(|| {
                    Error::invalid_input(format!("{}: `chains` must not hold NULL", F::NAME))
                })
            })
            .collect::<Result<Vec<String>>>()?;
        let scheme = constant::<String>(&arguments, F::NAME, SCHEME)?;
        let min_confidence = constant::<f64>(&arguments, F::NAME, MIN_CONFIDENCE)? as f32;

        let invalid = |e: immunum::Error| Error::invalid_input(format!("{}: {e}", F::NAME));
        let chains = Chain::parse_names(chains.iter().map(String::as_str)).map_err(invalid)?;
        let scheme = scheme.parse::<Scheme>().map_err(invalid)?;
        let annotator = Annotator::new(&chains, scheme, Some(min_confidence)).map_err(invalid)?;
        // An unreadable setting (a host that doesn't report it) means one thread, never an error
        let threads = context
            .config()
            .and_then(|config| config.get_value("threads"))
            .and_then(|(value, _)| value.get::<i64>())
            .unwrap_or(None);
        Ok(Bound {
            chains,
            scheme,
            min_confidence,
            annotator,
            threads: threads.map_or(1, |threads| threads.max(1) as usize),
        })
    }
}

impl<F: AnnotatorFunction> ScalarCallbacks for Function<F> {
    type BindData = Bound;
    type InitData = ();

    /// Number every sequence of the chunk, on the threads [`parallel::map`] finds free; DuckDB
    /// may run chunks on several workers at once, and they share the annotator.
    fn exec(
        &self,
        bind_data: Option<&Self::BindData>,
        _init_data: Option<&mut Self::InitData>,
        _context: &Context,
        vectors: &mut VectorCollection,
        output: Vector<'_, Unknown>,
    ) -> Result<()> {
        let bound =
            bind_data.ok_or_else(|| Error::internal(format!("{}: missing bind data", F::NAME)))?;
        let row_count = vectors.row_count()?;
        let reader = vectors.get_vector_at::<String>(0)?.reader()?;
        let sequences = (0..row_count)
            .map(|row| reader.get(row))
            .collect::<Result<Vec<Option<&str>>>>()?;
        let rows = parallel::map(&sequences, bound.threads, |sequence| {
            sequence.map(|sequence| F::row(&bound.annotator, sequence))
        });

        let mut output = output.cast::<F::Row>()?;
        output.set_size(row_count)?;
        // SAFETY: every row is written below.
        unsafe { F::reserve(&mut output, &rows)? };
        let mut writer = output.writer()?;
        for (index, row) in rows.into_iter().enumerate() {
            writer.set(index, row)?;
        }
        Ok(())
    }
}

/// Register `F` as `F::NAME(sequence, chains, scheme, min_confidence := 0.5)`.
pub(crate) fn register<F: AnnotatorFunction>(extension: &Extension) -> Result<()> {
    let name = F::NAME;
    ScalarFunctionBuilder::new(
        name,
        SignatureBuilder::new()
            .param(FunctionParameter::new::<String>("sequence"))
            .param(FunctionParameter::new::<List<String>>("chains"))
            .param(FunctionParameter::new::<String>("scheme"))
            .param(FunctionParameter::with_default(
                "min_confidence",
                f64::from(DEFAULT_MIN_CONFIDENCE),
            ))
            .return_type(F::Row::logical_type(extension)?)
            .documentation(
                FunctionDocumentationBuilder::new()
                    .description(F::DESCRIPTION)
                    .add_example(
                        "Antibody chains, IMGT",
                        format!("{name}('{EXAMPLE_SEQUENCE}', ['IGH', 'IGK', 'IGL'], 'IMGT')"),
                    )
                    .add_example(
                        "Named arguments",
                        format!(
                            "{name}('{EXAMPLE_SEQUENCE}', chains := ['H'], scheme := 'kabat', min_confidence := 0.3)"
                        ),
                    )
                    .add_category(CATEGORY),
            ),
        Function::<F>(PhantomData),
    )
    .with_bind()
    .register(extension)
}

/// Size the `LIST` child of field `field` of the struct vector `output` to `elements`.
///
/// # Safety
/// The `elements` must all be written before DuckDB reads `output`.
pub(crate) unsafe fn reserve_list_field<
    S: DuckDBType + WritableVectorElement,
    T: WritableVectorElement,
>(
    output: &mut Vector<'_, S>,
    field: usize,
    elements: usize,
) -> Result<()> {
    let mut fields = output
        .children_mut()
        .ok_or_else(|| Error::internal("a STRUCT vector without fields"))?;
    let mut list = fields.get_vector_at_mut::<List<T>>(field)?;
    // SAFETY: passed on to the caller.
    unsafe { list.set_child_size(elements) }
}
