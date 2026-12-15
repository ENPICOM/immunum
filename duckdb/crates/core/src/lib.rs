//! The `immunum` DuckDB extension: antibody and T-cell receptor numbering as SQL scalar functions.
//!
//! | Function | Returns, per sequence |
//! |---|---|
//! | `immunum_number` | the numbering, as Python's `Annotator.number` and `immunum.polars.number` |
//! | `immunum_segment` | the FR/CDR segments, as `Annotator.segment` |
//! | `immunum_number_domains` | a numbering per variable domain, as `Annotator.number_domains` |
//! | `immunum_segment_domains` | the segments of each domain, as `Annotator.segment_domains` |
//!
//! Each takes the sequence and the annotator's settings, which must be constants:
//!
//! ```sql
//! SELECT immunum_number(sequence, ['IGH', 'IGK', 'IGL'], 'IMGT') FROM sequences;
//! SELECT immunum_segment(sequence, chains := ['H'], scheme := 'kabat', min_confidence := 0.3) FROM sequences;
//! ```
//!
//! A sequence that can't be numbered gives a struct with only `error` and `error_kind` set, as in
//! the other bindings, rather than failing the query; a NULL sequence gives NULL.

use duckdb_neo::{Result, extension::Extension};

mod function;
mod numbering;
mod parallel;
mod segmentation;

/// The category every function of this extension is documented under in `duckdb_functions()`.
pub const CATEGORY: &str = "immunum";

/// Register everything the extension provides.
pub fn register(extension: &Extension) -> Result<()> {
    function::register::<numbering::Number>(extension)?;
    function::register::<numbering::NumberDomains>(extension)?;
    function::register::<segmentation::Segment>(extension)?;
    function::register::<segmentation::SegmentDomains>(extension)?;
    Ok(())
}
