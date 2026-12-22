use crate::annotator::{per_domain, Annotator, NumberingResult, SegmentResult};
use crate::error::SequenceError;
use crate::nucleotide::{self, FrameshiftKind, Strand};
use crate::numbering::SEGMENT_NAMES;
use crate::types::{Position, SegmentResult as Regions};
use polars::prelude::*;
use polars_arrow::bitmap::MutableBitmap;
use polars_arrow::offset::Offsets;
use polars_core::utils::rayon::iter::{IntoParallelRefIterator, ParallelIterator};
use polars_core::POOL;
use pyo3_polars::derive::polars_expr;
use pyo3_polars::PolarsAllocator;
use serde::de::DeserializeOwned;
use serde::{Deserialize, Deserializer, Serialize};
use std::io::Write;

#[global_allocator]
static ALLOC: PolarsAllocator = PolarsAllocator::new();

// An annotator from the postcard bytes Python gives the plugin in its kwargs
fn deserialize_annotator_from_bytes<'de, D: Deserializer<'de>, A: DeserializeOwned>(
    d: D,
) -> Result<A, D::Error> {
    struct BytesVisitor;
    impl<'de> serde::de::Visitor<'de> for BytesVisitor {
        type Value = Vec<u8>;
        fn expecting(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
            write!(f, "byte array")
        }
        fn visit_bytes<E: serde::de::Error>(self, v: &[u8]) -> Result<Vec<u8>, E> {
            Ok(v.to_vec())
        }
        fn visit_byte_buf<E: serde::de::Error>(self, v: Vec<u8>) -> Result<Vec<u8>, E> {
            Ok(v)
        }
        fn visit_seq<A: serde::de::SeqAccess<'de>>(self, mut seq: A) -> Result<Vec<u8>, A::Error> {
            let mut bytes = Vec::new();
            while let Some(b) = seq.next_element::<u8>()? {
                bytes.push(b);
            }
            Ok(bytes)
        }
    }
    let bytes = d.deserialize_bytes(BytesVisitor)?;
    postcard::from_bytes(&bytes).map_err(serde::de::Error::custom)
}

#[derive(Serialize, Deserialize)]
struct NumberKwargs {
    #[serde(deserialize_with = "deserialize_annotator_from_bytes")]
    annotator: Annotator,
}

#[derive(Serialize, Deserialize)]
struct NucleotideKwargs {
    #[serde(deserialize_with = "deserialize_annotator_from_bytes")]
    annotator: nucleotide::Annotator,
}

// `annotate` on every sequence, in parallel; None where there was no sequence
fn per_row<'a, A: Clone + Send, R: Send>(
    ca: &'a StringChunked,
    annotator: A,
    annotate: impl Fn(&A, &'a str) -> R + Send + Sync,
) -> Vec<Option<R>> {
    let values: Vec<Option<&str>> = ca.into_iter().collect();
    POOL.install(|| {
        values
            .par_iter()
            .map_with(annotator, |ann, opt_v| Some(annotate(ann, (*opt_v)?)))
            .collect()
    })
}

// ── Numbering ────────────────────────────────────────────────────────────────

// One numbered residue: its position and its amino acid
fn residue_dtype() -> DataType {
    DataType::Struct(vec![
        Field::new("position".into(), DataType::String),
        Field::new("residue".into(), DataType::String),
    ])
}

// The fields `Annotator.number` returns in Python (JavaScript names `query_start` and `query_end`
// in camelCase), as Polars types
fn numbering_dtype() -> DataType {
    DataType::Struct(vec![
        Field::new("chain".into(), DataType::String),
        Field::new("scheme".into(), DataType::String),
        Field::new("confidence".into(), DataType::Float32),
        Field::new(
            "numbering".into(),
            DataType::List(Box::new(residue_dtype())),
        ),
        Field::new("query_start".into(), DataType::UInt32),
        Field::new("query_end".into(), DataType::UInt32),
        Field::new("error".into(), DataType::String),
        Field::new("error_kind".into(), DataType::String),
    ])
}

fn numbering_struct_output(_input_fields: &[Field]) -> PolarsResult<Field> {
    Ok(Field::new("numbering".into(), numbering_dtype()))
}

fn number_domains_struct_output(_input_fields: &[Field]) -> PolarsResult<Field> {
    Ok(Field::new(
        "domains".into(),
        DataType::List(Box::new(numbering_dtype())),
    ))
}

#[polars_expr(output_type_func=numbering_struct_output)]
fn numbering_class_struct_expr(inputs: &[Series], kwargs: NumberKwargs) -> PolarsResult<Series> {
    numbering_series(inputs[0].str()?, kwargs.annotator)
}

#[polars_expr(output_type_func=number_domains_struct_output)]
fn number_domains_class_struct_expr(
    inputs: &[Series],
    kwargs: NumberKwargs,
) -> PolarsResult<Series> {
    number_domains_series(inputs[0].str()?, kwargs.annotator)
}

// A numbering and the sequence it numbered. Its positions and residues go straight into the output
// columns: a `String` per residue here cost more memory than the columns themselves.
struct NumberedRow<'a> {
    result: NumberingResult,
    sequence: &'a str,
}

impl NumberedRow<'_> {
    fn residues(&self) -> impl Iterator<Item = (&Position, char)> {
        self.result
            .residues(self.sequence)
            .expect("`result` numbered `sequence`")
    }
}

// One numbering struct: the numbering, or the error that took its place
type Numbering<'a> = Result<NumberedRow<'a>, SequenceError>;

// `position` as text, written into `buf` rather than a new `String`
fn format_position<'b>(position: &Position, buf: &'b mut [u8; 8]) -> &'b str {
    let mut cursor = std::io::Cursor::new(&mut buf[..]);
    write!(cursor, "{position}").expect("a position fits in 8 bytes");
    let len = cursor.position() as usize;
    std::str::from_utf8(&buf[..len]).expect("a formatted position is UTF-8")
}

// One numbering struct per sequence
fn numbering_series(ca: &StringChunked, annotator: Annotator) -> PolarsResult<Series> {
    let rows = per_row(ca, annotator, |ann, value| {
        ann.number(value).map(|result| NumberedRow {
            result,
            sequence: value,
        })
    });
    numbering_struct(ca.name().clone(), &rows)
}

fn number_domains_series(ca: &StringChunked, annotator: Annotator) -> PolarsResult<Series> {
    domains_series(
        ca,
        annotator,
        |ann, value| {
            ann.number_domains(value).map(|results| {
                results
                    .into_iter()
                    .map(|result| NumberedRow {
                        result,
                        sequence: value,
                    })
                    .collect()
            })
        },
        numbering_struct,
    )
}

// A list per sequence of one struct per domain, or of a single error struct for a sequence that
// can't be searched. `domains` finds a sequence's domains; `structs` turns them into structs.
fn domains_series<'a, A: Clone + Send, D: Send>(
    ca: &'a StringChunked,
    annotator: A,
    domains: impl Fn(&A, &'a str) -> crate::Result<Vec<D>, SequenceError> + Send + Sync,
    structs: impl Fn(PlSmallStr, &[Option<Result<D, SequenceError>>]) -> PolarsResult<Series>,
) -> PolarsResult<Series> {
    let len = ca.len();
    let rows = per_row(ca, annotator, |ann, value| per_domain(domains(ann, value)));

    let mut offsets = Offsets::<i64>::with_capacity(len);
    let mut searched = MutableBitmap::with_capacity(len);
    for row in &rows {
        offsets.try_push(row.as_ref().map_or(0, Vec::len))?;
        searched.push(row.is_some());
    }
    let domains: Vec<Option<Result<D, SequenceError>>> =
        rows.into_iter().flatten().flatten().map(Some).collect();
    list_series(
        ca.name().clone(),
        structs("".into(), &domains)?,
        offsets,
        searched,
    )
}

// `values` cut into one list per row at `offsets`; a row is null where `valid` is unset
fn list_series(
    name: PlSmallStr,
    values: Series,
    offsets: Offsets<i64>,
    valid: MutableBitmap,
) -> PolarsResult<Series> {
    let values = values.rechunk().chunks()[0].clone();
    let list = LargeListArray::try_new(
        LargeListArray::default_datatype(values.dtype().clone()),
        offsets.into(),
        values,
        Some(valid.into()),
    )?;
    Ok(ListChunked::with_chunk(name, list).into_series())
}

// One struct per row, with the fields of `numbering_dtype`; a row is null where there was no sequence
fn numbering_struct(name: PlSmallStr, rows: &[Option<Numbering>]) -> PolarsResult<Series> {
    let len = rows.len();

    // Every numbered residue of every row in one flat struct column, which the rows' lists offset into
    let numbered_residues: usize = rows
        .iter()
        .flatten()
        .flatten()
        .map(|row| row.result.positions.len())
        .sum();
    let mut positions = StringChunkedBuilder::new("position".into(), numbered_residues);
    let mut residues = StringChunkedBuilder::new("residue".into(), numbered_residues);
    let mut offsets = Offsets::<i64>::with_capacity(len);
    let mut numbered = MutableBitmap::with_capacity(len);
    let (mut position_buf, mut residue_buf) = ([0; 8], [0; 4]);
    for row in rows {
        let mut row_residues = 0;
        if let Some(Ok(row)) = row {
            for (position, residue) in row.residues() {
                positions.append_value(format_position(position, &mut position_buf));
                residues.append_value(residue.encode_utf8(&mut residue_buf));
                row_residues += 1;
            }
        }
        offsets.try_push(row_residues)?;
        numbered.push(matches!(row, Some(Ok(_))));
    }
    let flat = StructChunked::from_series(
        "".into(),
        numbered_residues,
        [
            positions.finish().into_series(),
            residues.finish().into_series(),
        ]
        .iter(),
    )?
    .into_series();

    let mut chain = StringChunkedBuilder::new("chain".into(), len);
    let mut scheme = StringChunkedBuilder::new("scheme".into(), len);
    let mut confidence = PrimitiveChunkedBuilder::<Float32Type>::new("confidence".into(), len);
    let mut query_start = PrimitiveChunkedBuilder::<UInt32Type>::new("query_start".into(), len);
    let mut query_end = PrimitiveChunkedBuilder::<UInt32Type>::new("query_end".into(), len);
    let mut error = StringChunkedBuilder::new("error".into(), len);
    let mut error_kind = StringChunkedBuilder::new("error_kind".into(), len);
    for row in rows {
        match row {
            Some(Ok(row)) => {
                chain.append_value(row.result.chain.to_string());
                scheme.append_value(row.result.scheme.to_string());
                confidence.append_value(row.result.confidence);
                query_start.append_value(row.result.query_start as u32);
                query_end.append_value(row.result.query_end as u32);
                error.append_null();
                error_kind.append_null();
            }
            _ => {
                chain.append_null();
                scheme.append_null();
                confidence.append_null();
                query_start.append_null();
                query_end.append_null();
                let e = row.as_ref().and_then(|r| r.as_ref().err());
                error.append_option(e.map(ToString::to_string));
                error_kind.append_option(e.map(SequenceError::kind));
            }
        }
    }

    let fields = [
        chain.finish().into_series(),
        scheme.finish().into_series(),
        confidence.finish().into_series(),
        list_series("numbering".into(), flat, offsets, numbered)?,
        query_start.finish().into_series(),
        query_end.finish().into_series(),
        error.finish().into_series(),
        error_kind.finish().into_series(),
    ];
    StructChunked::from_series(name, len, fields.iter()).map(|ca| ca.into_series())
}

// ── Segmentation ─────────────────────────────────────────────────────────────

// The fields `Annotator.segment` returns in Python and JavaScript, as Polars types
fn segmentation_dtype() -> DataType {
    DataType::Struct(
        SEGMENT_NAMES
            .into_iter()
            .chain(["error", "error_kind"])
            .map(|name| Field::new(name.into(), DataType::String))
            .collect(),
    )
}

fn segmentation_struct_output(_input_fields: &[Field]) -> PolarsResult<Field> {
    Ok(Field::new("segmentation".into(), segmentation_dtype()))
}

fn segment_domains_struct_output(_input_fields: &[Field]) -> PolarsResult<Field> {
    Ok(Field::new(
        "domains".into(),
        DataType::List(Box::new(segmentation_dtype())),
    ))
}

#[polars_expr(output_type_func=segmentation_struct_output)]
fn segmentation_class_struct_expr(inputs: &[Series], kwargs: NumberKwargs) -> PolarsResult<Series> {
    segmentation_series(inputs[0].str()?, kwargs.annotator)
}

#[polars_expr(output_type_func=segment_domains_struct_output)]
fn segment_domains_class_struct_expr(
    inputs: &[Series],
    kwargs: NumberKwargs,
) -> PolarsResult<Series> {
    segment_domains_series(inputs[0].str()?, kwargs.annotator)
}

// One segmentation struct per sequence
fn segmentation_series(ca: &StringChunked, annotator: Annotator) -> PolarsResult<Series> {
    let rows = per_row(ca, annotator, |ann, value| ann.segment(value));
    segmentation_struct(ca.name().clone(), &rows)
}

fn segment_domains_series(ca: &StringChunked, annotator: Annotator) -> PolarsResult<Series> {
    domains_series(
        ca,
        annotator,
        |ann, value| ann.segment_domains(value),
        segmentation_struct,
    )
}

// One struct per row: a field per segment, and the error and its kind when the row couldn't be
// segmented; a row is null where there was no sequence
fn segmentation_struct(
    name: PlSmallStr,
    rows: &[Option<Result<SegmentResult, SequenceError>>],
) -> PolarsResult<Series> {
    let len = rows.len();
    let rows = rows.iter().map(|row| row.as_ref().map(Result::as_ref));
    regions_struct(name, rows, len)
}

// One struct per row with the fields of `segmentation_dtype`: a row's regions, or its error and
// error kind; every field is null for a row that is None
fn regions_struct<'a>(
    name: PlSmallStr,
    rows: impl Iterator<Item = Option<Result<&'a Regions, &'a SequenceError>>> + Clone,
    len: usize,
) -> PolarsResult<Series> {
    let mut fields = region_fields(rows.clone().map(|row| row.and_then(Result::ok)), len);
    fields.extend(error_fields(rows.map(|row| row.and_then(Result::err)), len));
    StructChunked::from_series(name, len, fields.iter()).map(|ca| ca.into_series())
}

// A field per segment, named as in `SEGMENT_NAMES`: each row's residues, or null for a row
// without regions
fn region_fields<'a>(rows: impl Iterator<Item = Option<&'a Regions>>, len: usize) -> Vec<Series> {
    let mut segments = SEGMENT_NAMES.map(|name| StringChunkedBuilder::new(name.into(), len));
    for row in rows {
        match row {
            Some(regions) => {
                for (builder, (_, residues)) in segments.iter_mut().zip(regions.regions()) {
                    builder.append_value(residues);
                }
            }
            None => segments
                .iter_mut()
                .for_each(|builder| builder.append_null()),
        }
    }
    segments
        .into_iter()
        .map(|builder| builder.finish().into_series())
        .collect()
}

// The `error` and `error_kind` fields: each failed row's error and its kind, null for the others
fn error_fields<'a>(
    rows: impl Iterator<Item = Option<&'a SequenceError>>,
    len: usize,
) -> [Series; 2] {
    let mut errors = StringChunkedBuilder::new("error".into(), len);
    let mut error_kinds = StringChunkedBuilder::new("error_kind".into(), len);
    for e in rows {
        errors.append_option(e.map(ToString::to_string));
        error_kinds.append_option(e.map(SequenceError::kind));
    }
    [
        errors.finish().into_series(),
        error_kinds.finish().into_series(),
    ]
}

// ── Nucleotide input ─────────────────────────────────────────────────────────

fn strand_name(strand: Strand) -> &'static str {
    match strand {
        Strand::Forward => "forward",
        Strand::Reverse => "reverse",
    }
}

// One struct of `fields`, a row per item; `fields` is a list of `(name, dtype)`
fn struct_dtype(fields: &[(&str, DataType)]) -> DataType {
    DataType::Struct(
        fields
            .iter()
            .map(|(name, dtype)| Field::new((*name).into(), dtype.clone()))
            .collect(),
    )
}

// The fields `NucleotideAnnotator.number` returns in Python, as Polars types: its dicts, `numbering`
// and `codon_spans`, are lists of structs keyed by position, and `frameshifts` a list of structs
fn nucleotide_numbering_dtype() -> DataType {
    let list = |fields: &[(&str, DataType)]| DataType::List(Box::new(struct_dtype(fields)));
    struct_dtype(&[
        ("chain", DataType::String),
        ("scheme", DataType::String),
        ("confidence", DataType::Float32),
        ("numbering", DataType::List(Box::new(residue_dtype()))),
        ("query_start", DataType::UInt32),
        ("query_end", DataType::UInt32),
        ("strand", DataType::String),
        (
            "codon_spans",
            list(&[
                ("position", DataType::String),
                ("start", DataType::UInt32),
                ("end", DataType::UInt32),
            ]),
        ),
        (
            "frameshifts",
            list(&[
                ("position", DataType::String),
                ("kind", DataType::String),
                ("length", DataType::UInt32),
                ("imputed", DataType::Boolean),
            ]),
        ),
        ("translated", DataType::String),
        ("is_productive", DataType::Boolean),
        ("error", DataType::String),
        ("error_kind", DataType::String),
    ])
}

// What `NucleotideAnnotator.segment` returns in Python, `(bases, amino_acids, strand)`, as one
// struct: `bases` and `amino_acids` are each what `segment` gives for protein
fn nucleotide_segmentation_dtype() -> DataType {
    struct_dtype(&[
        ("bases", segmentation_dtype()),
        ("amino_acids", segmentation_dtype()),
        ("strand", DataType::String),
    ])
}

fn nucleotide_numbering_struct_output(_input_fields: &[Field]) -> PolarsResult<Field> {
    Ok(Field::new("numbering".into(), nucleotide_numbering_dtype()))
}

fn nucleotide_number_domains_struct_output(_input_fields: &[Field]) -> PolarsResult<Field> {
    Ok(Field::new(
        "domains".into(),
        DataType::List(Box::new(nucleotide_numbering_dtype())),
    ))
}

fn nucleotide_segmentation_struct_output(_input_fields: &[Field]) -> PolarsResult<Field> {
    Ok(Field::new(
        "segmentation".into(),
        nucleotide_segmentation_dtype(),
    ))
}

fn nucleotide_segment_domains_struct_output(_input_fields: &[Field]) -> PolarsResult<Field> {
    Ok(Field::new(
        "domains".into(),
        DataType::List(Box::new(nucleotide_segmentation_dtype())),
    ))
}

#[polars_expr(output_type_func=nucleotide_numbering_struct_output)]
fn numbering_nucleotide_class_struct_expr(
    inputs: &[Series],
    kwargs: NucleotideKwargs,
) -> PolarsResult<Series> {
    let rows = per_row(inputs[0].str()?, kwargs.annotator, |ann, value| {
        ann.number(value)
    });
    nucleotide_numbering_struct(inputs[0].name().clone(), &rows)
}

#[polars_expr(output_type_func=nucleotide_number_domains_struct_output)]
fn number_domains_nucleotide_class_struct_expr(
    inputs: &[Series],
    kwargs: NucleotideKwargs,
) -> PolarsResult<Series> {
    domains_series(
        inputs[0].str()?,
        kwargs.annotator,
        |ann, value| ann.number_domains(value),
        nucleotide_numbering_struct,
    )
}

#[polars_expr(output_type_func=nucleotide_segmentation_struct_output)]
fn segmentation_nucleotide_class_struct_expr(
    inputs: &[Series],
    kwargs: NucleotideKwargs,
) -> PolarsResult<Series> {
    let rows = per_row(inputs[0].str()?, kwargs.annotator, |ann, value| {
        ann.segment(value)
    });
    nucleotide_segmentation_struct(inputs[0].name().clone(), &rows)
}

#[polars_expr(output_type_func=nucleotide_segment_domains_struct_output)]
fn segment_domains_nucleotide_class_struct_expr(
    inputs: &[Series],
    kwargs: NucleotideKwargs,
) -> PolarsResult<Series> {
    domains_series(
        inputs[0].str()?,
        kwargs.annotator,
        |ann, value| ann.segment_domains(value),
        nucleotide_segmentation_struct,
    )
}

// One nucleotide numbering
type NucleotideNumbering = Result<nucleotide::NumberingResult, SequenceError>;

// One struct per row, with the fields of `nucleotide_numbering_dtype`; a row is null where there
// was no sequence
fn nucleotide_numbering_struct(
    name: PlSmallStr,
    rows: &[Option<NucleotideNumbering>],
) -> PolarsResult<Series> {
    let len = rows.len();
    let numbered: Vec<Option<&nucleotide::NumberingResult>> = rows
        .iter()
        .map(|row| row.as_ref().and_then(|r| r.as_ref().ok()))
        .collect();
    let results = || numbered.iter().flatten();

    // Every row's residues, codon spans and frameshifts, each in one flat struct column that the
    // rows' lists offset into
    let positions: usize = results().map(|r| r.positions.len()).sum();
    let frameshifts: usize = results().map(|r| r.frameshifts.len()).sum();
    let mut residue_positions = StringChunkedBuilder::new("position".into(), positions);
    let mut residues = StringChunkedBuilder::new("residue".into(), positions);
    let mut span_positions = StringChunkedBuilder::new("position".into(), positions);
    let mut span_starts = PrimitiveChunkedBuilder::<UInt32Type>::new("start".into(), positions);
    let mut span_ends = PrimitiveChunkedBuilder::<UInt32Type>::new("end".into(), positions);
    let mut shift_positions = StringChunkedBuilder::new("position".into(), frameshifts);
    let mut shift_kinds = StringChunkedBuilder::new("kind".into(), frameshifts);
    let mut shift_lengths =
        PrimitiveChunkedBuilder::<UInt32Type>::new("length".into(), frameshifts);
    let mut shift_imputed = BooleanChunkedBuilder::new("imputed".into(), frameshifts);
    for result in results() {
        for ((pos, aa), span) in result.residues().zip(&result.codon_spans) {
            let pos = pos.to_string();
            residue_positions.append_value(&pos);
            residues.append_value(aa.to_string());
            span_positions.append_value(&pos);
            span_starts.append_value(span.start as u32);
            span_ends.append_value(span.end as u32);
        }
        for frameshift in &result.frameshifts {
            let (kind, length) = match frameshift.kind {
                FrameshiftKind::Insertion(length) => ("insertion", length),
                FrameshiftKind::Deletion(length) => ("deletion", length),
            };
            shift_positions.append_value(result.positions[frameshift.idx].to_string());
            shift_kinds.append_value(kind);
            shift_lengths.append_value(u32::from(length));
            shift_imputed.append_value(frameshift.imputed);
        }
    }
    let flat = |len: usize, fields: Vec<Series>| {
        StructChunked::from_series("".into(), len, fields.iter()).map(|ca| ca.into_series())
    };
    let flat_residues = flat(
        positions,
        vec![
            residue_positions.finish().into_series(),
            residues.finish().into_series(),
        ],
    )?;
    let flat_spans = flat(
        positions,
        vec![
            span_positions.finish().into_series(),
            span_starts.finish().into_series(),
            span_ends.finish().into_series(),
        ],
    )?;
    let flat_frameshifts = flat(
        frameshifts,
        vec![
            shift_positions.finish().into_series(),
            shift_kinds.finish().into_series(),
            shift_lengths.finish().into_series(),
            shift_imputed.finish().into_series(),
        ],
    )?;

    let mut chain = StringChunkedBuilder::new("chain".into(), len);
    let mut scheme = StringChunkedBuilder::new("scheme".into(), len);
    let mut confidence = PrimitiveChunkedBuilder::<Float32Type>::new("confidence".into(), len);
    let mut query_start = PrimitiveChunkedBuilder::<UInt32Type>::new("query_start".into(), len);
    let mut query_end = PrimitiveChunkedBuilder::<UInt32Type>::new("query_end".into(), len);
    let mut strand = StringChunkedBuilder::new("strand".into(), len);
    let mut translated = StringChunkedBuilder::new("translated".into(), len);
    let mut is_productive = BooleanChunkedBuilder::new("is_productive".into(), len);
    let mut position_offsets = Offsets::<i64>::with_capacity(len);
    let mut frameshift_offsets = Offsets::<i64>::with_capacity(len);
    let mut valid = MutableBitmap::with_capacity(len);
    for result in &numbered {
        match result {
            Some(result) => {
                chain.append_value(result.chain.to_string());
                scheme.append_value(result.scheme.to_string());
                confidence.append_value(result.confidence);
                query_start.append_value(result.query_start as u32);
                query_end.append_value(result.query_end as u32);
                strand.append_value(strand_name(result.strand));
                translated.append_value(&result.translated);
                is_productive.append_value(result.is_productive);
                position_offsets.try_push(result.positions.len())?;
                frameshift_offsets.try_push(result.frameshifts.len())?;
                valid.push(true);
            }
            None => {
                chain.append_null();
                scheme.append_null();
                confidence.append_null();
                query_start.append_null();
                query_end.append_null();
                strand.append_null();
                translated.append_null();
                is_productive.append_null();
                position_offsets.try_push(0)?;
                frameshift_offsets.try_push(0)?;
                valid.push(false);
            }
        }
    }

    let errors = rows
        .iter()
        .map(|row| row.as_ref().and_then(|r| r.as_ref().err()));
    let [error, error_kind] = error_fields(errors, len);
    let fields = [
        chain.finish().into_series(),
        scheme.finish().into_series(),
        confidence.finish().into_series(),
        list_series(
            "numbering".into(),
            flat_residues,
            position_offsets.clone(),
            valid.clone(),
        )?,
        query_start.finish().into_series(),
        query_end.finish().into_series(),
        strand.finish().into_series(),
        list_series(
            "codon_spans".into(),
            flat_spans,
            position_offsets,
            valid.clone(),
        )?,
        list_series(
            "frameshifts".into(),
            flat_frameshifts,
            frameshift_offsets,
            valid,
        )?,
        translated.finish().into_series(),
        is_productive.finish().into_series(),
        error,
        error_kind,
    ];
    StructChunked::from_series(name, len, fields.iter()).map(|ca| ca.into_series())
}

// One nucleotide segmentation: the regions' bases, their amino acids and the strand
type NucleotideSegmentation = Result<(SegmentResult, SegmentResult, Strand), SequenceError>;

// One struct per row, with the fields of `nucleotide_segmentation_dtype`. As in Python, a row that
// couldn't be segmented has its error in both `bases` and `amino_acids`, and a null `strand`;
// every field is null where there was no sequence.
fn nucleotide_segmentation_struct(
    name: PlSmallStr,
    rows: &[Option<NucleotideSegmentation>],
) -> PolarsResult<Series> {
    let len = rows.len();
    let regions = |name: &str, pick: fn(&(SegmentResult, SegmentResult, Strand)) -> &Regions| {
        let rows = rows
            .iter()
            .map(move |row| row.as_ref().map(|r| r.as_ref().map(pick)));
        regions_struct(name.into(), rows, len)
    };
    let mut strand = StringChunkedBuilder::new("strand".into(), len);
    for row in rows {
        let segmented = row.as_ref().and_then(|r| r.as_ref().ok());
        strand.append_option(segmented.map(|(_, _, strand)| strand_name(*strand)));
    }

    let fields = [
        regions("bases", |(bases, _, _)| bases)?,
        regions("amino_acids", |(_, amino_acids, _)| amino_acids)?,
        strand.finish().into_series(),
    ];
    StructChunked::from_series(name, len, fields.iter()).map(|ca| ca.into_series())
}
