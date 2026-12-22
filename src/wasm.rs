use js_sys::{Object, Reflect};
use wasm_bindgen::prelude::*;

use crate::annotator::{per_domain, Annotator, NumberingResult, SegmentResult};
use crate::nucleotide::{self, FrameshiftKind, Strand};
use crate::numbering::{region_spans, SEGMENT_NAMES};
use crate::types::{scheme_supports_chain, Chain, Scheme};
use crate::SequenceError;

// What every function throws: an `Error` with the message and the error's `kind`
fn to_js(e: crate::Error) -> JsValue {
    let error = js_sys::Error::new(&e.to_string());
    Reflect::set(&error, &"kind".into(), &e.kind().into()).unwrap();
    error.into()
}

// Sets `error` and `errorKind` on a returned object, both null on success
fn set_error(dict: &Object, error: Option<&SequenceError>) {
    let (message, kind) = match error {
        Some(e) => (
            JsValue::from_str(&e.to_string()),
            JsValue::from_str(e.kind()),
        ),
        None => (JsValue::NULL, JsValue::NULL),
    };
    Reflect::set(dict, &"error".into(), &message).unwrap();
    Reflect::set(dict, &"errorKind".into(), &kind).unwrap();
}

// What `Annotator.number` returns for `sequence`: the numbering, or the error with every other field
// null. The fields are camelCase on purpose, as JavaScript and TypeScript code expects:
// `queryStart`, `queryEnd` and `errorKind` here are `query_start`, `query_end` and `error_kind` in
// every other interface.
fn numbering_object(sequence: &str, result: Result<NumberingResult, SequenceError>) -> JsValue {
    let dict = Object::new();
    match result {
        Ok(result) => {
            let numbering = js_sys::Map::new();
            for (pos, ch) in result
                .residues(sequence)
                .expect("`result` numbered `sequence`")
            {
                numbering.set(
                    &JsValue::from_str(&pos.to_string()),
                    &JsValue::from_str(&ch.to_string()),
                );
            }
            Reflect::set(&dict, &"chain".into(), &result.chain.to_string().into()).unwrap();
            Reflect::set(&dict, &"scheme".into(), &result.scheme.to_string().into()).unwrap();
            Reflect::set(&dict, &"confidence".into(), &result.confidence.into()).unwrap();
            Reflect::set(&dict, &"numbering".into(), &numbering.into()).unwrap();
            Reflect::set(
                &dict,
                &"queryStart".into(),
                &(result.query_start as u32).into(),
            )
            .unwrap();
            Reflect::set(&dict, &"queryEnd".into(), &(result.query_end as u32).into()).unwrap();
            set_error(&dict, None);
        }
        Err(e) => {
            Reflect::set(&dict, &"chain".into(), &JsValue::NULL).unwrap();
            Reflect::set(&dict, &"scheme".into(), &JsValue::NULL).unwrap();
            Reflect::set(&dict, &"confidence".into(), &JsValue::NULL).unwrap();
            Reflect::set(&dict, &"numbering".into(), &JsValue::NULL).unwrap();
            Reflect::set(&dict, &"queryStart".into(), &JsValue::NULL).unwrap();
            Reflect::set(&dict, &"queryEnd".into(), &JsValue::NULL).unwrap();
            set_error(&dict, Some(&e));
        }
    }
    dict.into()
}

// What `Annotator.segment` returns: the segments, or the error with every segment null
fn segment_object(result: Result<SegmentResult, SequenceError>) -> JsValue {
    let dict = Object::new();
    match result {
        Ok(s) => {
            for (name, residues) in s.regions() {
                Reflect::set(
                    &dict,
                    &JsValue::from_str(name),
                    &JsValue::from_str(residues),
                )
                .unwrap();
            }
            set_error(&dict, None);
        }
        Err(e) => {
            for name in SEGMENT_NAMES {
                Reflect::set(&dict, &JsValue::from_str(name), &JsValue::NULL).unwrap();
            }
            set_error(&dict, Some(&e));
        }
    }
    dict.into()
}

// One object per domain, as `per_domain` returns them
fn domain_objects<T>(
    results: Result<Vec<T>, SequenceError>,
    object: impl Fn(Result<T, SequenceError>) -> JsValue,
) -> JsValue {
    per_domain(results)
        .into_iter()
        .map(object)
        .collect::<js_sys::Array>()
        .into()
}

#[wasm_bindgen(typescript_custom_section)]
const TS_TYPES: &str = r#"
/**
 * Ordered position → residue map, iterated in IMGT-correct order.
 * Keys are position strings (e.g. `"112A"`) and values are single-character residues.
 */
export type Numbering = Map<string, string>;

/**
 * Error thrown when immunum is set up or called wrongly, such as with an unknown chain name.
 * `message` says what went wrong; `kind` is a stable code for it: `"invalid_chain"`,
 * `"invalid_scheme"`, `"unsupported_chain"` or `"invalid_min_confidence"`.
 */
export interface ImmunumError extends Error {
    kind: string;
}

/**
 * Result returned by {@link Annotator.number}. On failure, chain/scheme/confidence/numbering/queryStart/queryEnd are null and error and errorKind contain the reason.
 *
 * The fields are camelCase on purpose, as JavaScript and TypeScript code expects: `queryStart`,
 * `queryEnd` and `errorKind` are `query_start`, `query_end` and `error_kind` in Python, Polars and
 * the CLI.
 */
export interface NumberingResult {
    /** Detected chain type: `"H"`, `"K"`, `"L"`, `"A"`, `"B"`, `"G"`, or `"D"`. Null on failure. */
    chain: string | null;
    /** Numbering scheme used: `"IMGT"`, `"Kabat"`, `"Chothia"`, `"Martin"` or `"Aho"`. Null on failure. */
    scheme: string | null;
    /** Alignment confidence score between 0 and 1. Null on failure. */
    confidence: number | null;
    /** Position-to-residue mapping for the aligned region. Null on failure. */
    numbering: Numbering | null;
    /** 0-indexed start of the aligned region in the input sequence (inclusive). Null on failure. */
    queryStart: number | null;
    /** 0-indexed end of the aligned region in the input sequence (inclusive). Null on failure. */
    queryEnd: number | null;
    /** Error message if numbering failed, null on success. */
    error: string | null;
    /** What went wrong if numbering failed: `"invalid_sequence"`, `"low_confidence"` or, from {@link Annotator.numberDomains} only, `"domain_too_short"`. Null on success. */
    errorKind: string | null;
}

/** FR/CDR segments returned by {@link Annotator.segment}. On failure, every region field is null and error and errorKind contain the reason. */
export interface SegmentationResult {
    fr1: string | null;
    cdr1: string | null;
    fr2: string | null;
    cdr2: string | null;
    fr3: string | null;
    cdr3: string | null;
    fr4: string | null;
    /** Residues before FR1 (non-canonical N-terminal extension). */
    prefix: string | null;
    /** Residues after FR4 (non-canonical C-terminal extension). */
    postfix: string | null;
    /** Error message if segmentation failed, null on success. */
    error: string | null;
    /** What went wrong if segmentation failed: `"invalid_sequence"`, `"low_confidence"` or, from {@link Annotator.segmentDomains} only, `"domain_too_short"`; from {@link NucleotideAnnotator.segment} too, for a domain of fewer than 30 residues. Null on success. */
    errorKind: string | null;
}

/** Inclusive `[start, end]` position bounds of each FR/CDR region, N- to C-terminal. */
export interface RegionSpans {
    fr1: [number, number];
    cdr1: [number, number];
    fr2: [number, number];
    cdr2: [number, number];
    fr3: [number, number];
    cdr3: [number, number];
    fr4: [number, number];
}

/**
 * The FR/CDR region boundaries a scheme uses for a chain, both named as for {@link Annotator}.
 * IMGT and AHo number every chain alike; Kabat, Chothia and Martin place their CDRs differently
 * on heavy and light chains.
 *
 * @throws {ImmunumError} `invalid_scheme` or `invalid_chain` for an unknown scheme or chain, and
 *   `unsupported_chain` for a chain the scheme doesn't number (only IMGT numbers TCR chains).
 */
export function regionsFor(scheme: string, chain: string): RegionSpans;

/**
 * Annotates antibody and T-cell receptor sequences with scheme-specific position numbers.
 *
 * @param chains - Chain types to consider during auto-detection. Each entry is a
 *   case-insensitive string. Accepted values:
 *   - Antibody heavy chain: `"IGH"` / `"H"` / `"heavy"`
 *   - Antibody kappa chain: `"IGK"` / `"K"` / `"kappa"`
 *   - Antibody lambda chain: `"IGL"` / `"L"` / `"lambda"`
 *   - TCR alpha chain:       `"TRA"` / `"A"` / `"alpha"`
 *   - TCR beta chain:        `"TRB"` / `"B"` / `"beta"`
 *   - TCR gamma chain:       `"TRG"` / `"G"` / `"gamma"`
 *   - TCR delta chain:       `"TRD"` / `"D"` / `"delta"`
 *
 *   A group of chains is accepted too: `"ig"` (IGH, IGK, IGL), `"tcr"` (TRA, TRB, TRG,
 *   TRD) or `"all"`. Pass all chains you want to consider; the annotator scores each and
 *   picks the best-matching one.
 *
 * @param scheme - Numbering scheme to use for output positions. Accepted values
 *   (case-insensitive):
 *   - `"IMGT"` / `"i"` — IMGT numbering (recommended; used internally)
 *   - `"Kabat"` / `"k"` — Kabat numbering (derived from IMGT)
 *   - `"Chothia"` / `"c"` — Chothia numbering (derived from IMGT)
 *   - `"Martin"` / `"m"` — Martin / extended Chothia numbering (derived from IMGT)
 *   - `"Aho"` / `"a"` — AHo numbering (derived from IMGT)
 *
 *   Only IMGT supports TCR chains; the other schemes are restricted to antibody
 *   chains (IGH, IGK, IGL). {@link schemeSupportsChain} checks a pair up front.
 *
 * @param minConfidence - Optional minimum alignment confidence threshold in the
 *   range `[0, 1]`. Sequences scoring below this value are rejected with an error.
 *   Defaults to `0.5` when `null` or omitted.
 *
 * @throws {ImmunumError} `invalid_chain` for an unknown chain name or no chains,
 *   `invalid_scheme` for an unknown scheme, `unsupported_chain` for a chain the scheme
 *   doesn't number and `invalid_min_confidence` for a `minConfidence` outside `[0, 1]`.
 */
export class Annotator {
    free(): void;
    [Symbol.dispose](): void;
    constructor(chains: string[], scheme: string, minConfidence?: number | null);
    /**
     * Number the variable domain that aligns best in a sequence: each of the domain's residues
     * under its position in `numbering`. A sequence that can't be numbered gives a result with
     * `error` and `errorKind` set: `"low_confidence"` when no alignment reaches the minimum
     * confidence, or `"invalid_sequence"`.
     */
    number(sequence: string): NumberingResult;
    /**
     * Number every variable domain in a sequence, such as both domains of an scFv. One
     * {@link NumberingResult} per domain, ordered by position, each what `number` returns for that
     * domain; never empty. A sequence without a domain gives a single result with `error` and
     * `errorKind` set: `"low_confidence"` when no alignment reaches the minimum confidence, as
     * `number` reports it, or `"domain_too_short"` when the best alignment is confident but shorter
     * than a domain must be. So does an invalid sequence, with `"invalid_sequence"`.
     *
     * A domain that lacks its first IMGT positions (a light chain starting at position 2, say) and
     * directly follows other residues, such as a linker, can have the residue just before it
     * numbered as its first position: IMGT position 1 is so variable that the sequence alone can't
     * tell a linker residue from the domain's own first residue.
     */
    numberDomains(sequence: string): NumberingResult[];
    /**
     * Split a sequence into FR/CDR regions: the residues before the domain as `prefix`, `fr1`–`fr4`
     * and `cdr1`–`cdr3`, and the residues after it as `postfix`, so the regions in order rebuild
     * the sequence. A sequence that can't be numbered gives a result with `error` and `errorKind`
     * set, as for `number`.
     */
    segment(sequence: string): SegmentationResult;
    /**
     * Split every variable domain in a sequence into FR/CDR regions. One
     * {@link SegmentationResult} per domain, ordered by position; never empty. A sequence without
     * a domain, or an invalid one, gives a single result with `error` and `errorKind` set, as for
     * `numberDomains`.
     *
     * Every residue lands in exactly one domain's regions: a domain's `prefix` holds the residues
     * since the previous domain (or the start of the sequence), and only the last domain has the
     * residues after it as its `postfix`. All domains' regions in order rebuild the sequence.
     */
    segmentDomains(sequence: string): SegmentationResult[];

}

/**
 * The strand a domain was read on: `"forward"` for the read as given, `"reverse"` for its reverse
 * complement.
 */
export type Strand = "forward" | "reverse";

/**
 * A frameshift {@link NucleotideAnnotator} found in a read and repaired: the codon at `position`
 * has 1, 2, 4 or 5 bases instead of 3, and the reading frame continues after it.
 */
export interface Frameshift {
    /** Position of the frameshift's codon, a key of `numbering` and `codonSpans`. */
    position: string;
    /** `"insertion"` when the read gained bases there, so the codon is longer than 3, or `"deletion"` when it lost them, so the codon is shorter. */
    kind: "insertion" | "deletion";
    /** How many bases the read gained or lost: 1 or 2. */
    length: number;
    /** True when the codon's amino acid is a best guess; false when it is unknown and reads `"X"`. */
    imputed: boolean;
}

/**
 * Result returned by {@link NucleotideAnnotator.number}: the numbering of a domain in a nucleotide
 * read. On failure, every field but error and errorKind is null.
 */
export interface NucleotideNumberingResult {
    /** Detected chain type: `"H"`, `"K"`, `"L"`, `"A"`, `"B"`, `"G"`, or `"D"`. Null on failure. */
    chain: string | null;
    /** Numbering scheme used: `"IMGT"`, `"Kabat"`, `"Chothia"`, `"Martin"` or `"Aho"`. Null on failure. */
    scheme: string | null;
    /** Alignment confidence score between 0 and 1. Null on failure. */
    confidence: number | null;
    /** Position to amino acid, in sequence order: each position's codon translated, frameshifts repaired. Null on failure. */
    numbering: Numbering | null;
    /** 0-indexed first base of the domain, on `strand` (inclusive). Null on failure. */
    queryStart: number | null;
    /** 0-indexed last base of the domain, on `strand` (inclusive). Null on failure. */
    queryEnd: number | null;
    /** The strand the domain was read on; `queryStart`, `queryEnd` and `codonSpans` index into it. Null on failure. */
    strand: Strand | null;
    /** Position to its codon's bases as `[start, end]`, end exclusive, on `strand`, so a forward read's codon is `read.slice(start, end)`. A codon has 3 bases, or 1, 2, 4 or 5 where a frameshift was repaired. Null on failure. */
    codonSpans: Map<string, [number, number]> | null;
    /** The repaired frameshifts, in read order; empty when there are none. Null on failure. */
    frameshifts: Frameshift[] | null;
    /** The domain's amino acids, one per position, in order, frameshifts repaired: `*` for a stop codon, `X` for a codon that can't be translated. Null on failure. */
    translated: string | null;
    /** False when the domain has a repaired frameshift or a stop codon. Without frameshift repair, frameshifts aren't detected, so only stop codons count. Null on failure. */
    isProductive: boolean | null;
    /** Error message if numbering failed, null on success. */
    error: string | null;
    /** What went wrong if numbering failed: `"invalid_sequence"` (shorter than 90 or longer than 30,000 bases, or holding a character other than A, C, G, T, U or N), `"low_confidence"` or `"domain_too_short"` (confident, but fewer than 30 residues). Null on success. */
    errorKind: string | null;
}

/**
 * What {@link NucleotideAnnotator.segment} returns: `[bases, aminoAcids, strand]`. Each region's
 * bases, on `strand`, and its amino acids, frameshifts repaired. The bases before and after the
 * domain aren't translated, so only `bases` has them, as `prefix` and `postfix`; the regions of
 * `bases` in order rebuild the read on `strand`. On failure, both results have `error` and
 * `errorKind` set and every region null, and `strand` is null.
 */
export type NucleotideSegments = [SegmentationResult, SegmentationResult, Strand | null];

/**
 * Annotates antibody and T-cell receptor nucleotide sequences (experimental). A read is aligned
 * codon by codon, as given and as its reverse complement, and frameshifts are repaired as it
 * aligns, so the positions are those its protein would get.
 *
 * A read is A, C, G, T, U and N, 90 to 30,000 bases. Lowercase works too, but a read holding any is
 * copied to uppercase first, so uppercase is faster.
 *
 * @param chains - Chain types to consider during auto-detection, as for {@link Annotator}.
 * @param scheme - Numbering scheme to use for output positions, as for {@link Annotator}.
 * @param minConfidence - Optional minimum alignment confidence in `[0, 1]`, as for
 *   {@link Annotator}. Defaults to `0.5` when `null` or omitted.
 * @param repairFrameshifts - Whether a codon may have 1, 2, 4 or 5 bases, which repairs a
 *   frameshift and reports it in `frameshifts`. Without it, every codon has 3 bases and frameshifts
 *   aren't detected: a read with a lost or extra base is numbered in the frame that aligns best, and
 *   `isProductive` comes only from stop codons. Defaults to `true` when `null` or omitted.
 * @param reverseComplement - Whether a read is aligned on its reverse complement as well as on the
 *   read as given, keeping the strand that aligns best. Without it, only the read as given is
 *   aligned. Defaults to `true` when `null` or omitted.
 *
 * @throws {ImmunumError} As for {@link Annotator}.
 */
export class NucleotideAnnotator {
    free(): void;
    [Symbol.dispose](): void;
    constructor(
        chains: string[],
        scheme: string,
        minConfidence?: number | null,
        repairFrameshifts?: boolean | null,
        reverseComplement?: boolean | null,
    );
    /**
     * Number the variable domain that aligns best in a nucleotide read: each position's amino acid
     * in `numbering` and its codon's span in `codonSpans`, on `strand`. A read that can't be
     * numbered gives a result with `error` and `errorKind` set.
     */
    number(sequence: string): NucleotideNumberingResult;
    /**
     * Number every variable domain in a nucleotide read, such as both domains of an scFv. One
     * {@link NucleotideNumberingResult} per domain, ordered by position on their strand, each what
     * `number` returns for that domain; never empty. The domains after the first are searched for
     * on the first domain's strand. A read without a domain, or an invalid one, gives a single
     * result with `error` and `errorKind` set, as for {@link Annotator.numberDomains}.
     */
    numberDomains(sequence: string): NucleotideNumberingResult[];
    /** Split a nucleotide read into FR/CDR regions, twice: the regions' bases and their amino acids, with the strand; see {@link NucleotideSegments}. On `"reverse"` the bases come from the reverse complement, which is written with T: an RNA read gets T there, not U. */
    segment(sequence: string): NucleotideSegments;
    /**
     * Split every variable domain in a nucleotide read into FR/CDR regions. One
     * {@link NucleotideSegments} per domain, ordered by position; never empty. A read without a
     * domain, or an invalid one, gives a single result with the error set, as for `segment`.
     *
     * Every base lands in exactly one domain's regions: a domain's `prefix` holds the bases since
     * the previous domain (or the start of the read), and only the last domain has the bases after
     * it as its `postfix`. Every domain is read on the same strand, the best domain's, and all
     * domains' bases in order rebuild the read on it.
     */
    segmentDomains(sequence: string): NucleotideSegments[];
}
"#;

#[wasm_bindgen]
impl Annotator {
    #[wasm_bindgen(constructor, js_name = "new", skip_typescript)]
    pub fn wasm_new(
        chains: Vec<String>,
        scheme: String,
        min_confidence: Option<f32>,
    ) -> Result<Annotator, JsValue> {
        Annotator::from_names(chains.iter().map(String::as_str), &scheme, min_confidence)
            .map_err(to_js)
    }

    #[wasm_bindgen(js_name = "number", skip_typescript)]
    pub fn wasm_number(&self, sequence: &str) -> JsValue {
        numbering_object(sequence, self.number(sequence))
    }

    #[wasm_bindgen(js_name = "numberDomains", skip_typescript)]
    pub fn wasm_number_domains(&self, sequence: &str) -> JsValue {
        domain_objects(self.number_domains(sequence), |result| {
            numbering_object(sequence, result)
        })
    }

    #[wasm_bindgen(js_name = "segment", skip_typescript)]
    pub fn wasm_segment(&self, sequence: &str) -> JsValue {
        segment_object(self.segment(sequence))
    }

    #[wasm_bindgen(js_name = "segmentDomains", skip_typescript)]
    pub fn wasm_segment_domains(&self, sequence: &str) -> JsValue {
        domain_objects(self.segment_domains(sequence), segment_object)
    }
}

fn strand_name(strand: Strand) -> &'static str {
    match strand {
        Strand::Forward => "forward",
        Strand::Reverse => "reverse",
    }
}

// What `NucleotideAnnotator.number` returns: the numbering, or the error with every other field
// null. camelCase as in `numbering_object`: `codonSpans` and `isProductive` are `codon_spans` and
// `is_productive` in Python.
fn nucleotide_numbering_object(
    result: Result<nucleotide::NumberingResult, SequenceError>,
) -> JsValue {
    let dict = Object::new();
    match result {
        Ok(result) => {
            let numbering = js_sys::Map::new();
            let codon_spans = js_sys::Map::new();
            for ((pos, aa), span) in result.residues().zip(&result.codon_spans) {
                let pos = JsValue::from_str(&pos.to_string());
                numbering.set(&pos, &JsValue::from_str(&aa.to_string()));
                let span =
                    js_sys::Array::of2(&(span.start as u32).into(), &(span.end as u32).into());
                codon_spans.set(&pos, &span);
            }
            let frameshifts = js_sys::Array::new();
            for frameshift in &result.frameshifts {
                let (kind, length) = match frameshift.kind {
                    FrameshiftKind::Insertion(length) => ("insertion", length),
                    FrameshiftKind::Deletion(length) => ("deletion", length),
                };
                let item = Object::new();
                let position = result.positions[frameshift.idx].to_string();
                Reflect::set(&item, &"position".into(), &position.into()).unwrap();
                Reflect::set(&item, &"kind".into(), &kind.into()).unwrap();
                Reflect::set(&item, &"length".into(), &length.into()).unwrap();
                Reflect::set(&item, &"imputed".into(), &frameshift.imputed.into()).unwrap();
                frameshifts.push(&item);
            }
            let fields: [(&str, JsValue); 11] = [
                ("chain", result.chain.to_string().into()),
                ("scheme", result.scheme.to_string().into()),
                ("confidence", result.confidence.into()),
                ("numbering", numbering.into()),
                ("queryStart", (result.query_start as u32).into()),
                ("queryEnd", (result.query_end as u32).into()),
                ("strand", strand_name(result.strand).into()),
                ("codonSpans", codon_spans.into()),
                ("frameshifts", frameshifts.into()),
                ("translated", result.translated.as_str().into()),
                ("isProductive", result.is_productive.into()),
            ];
            for (name, value) in fields {
                Reflect::set(&dict, &name.into(), &value).unwrap();
            }
            set_error(&dict, None);
        }
        Err(e) => {
            for name in [
                "chain",
                "scheme",
                "confidence",
                "numbering",
                "queryStart",
                "queryEnd",
                "strand",
                "codonSpans",
                "frameshifts",
                "translated",
                "isProductive",
            ] {
                Reflect::set(&dict, &name.into(), &JsValue::NULL).unwrap();
            }
            set_error(&dict, Some(&e));
        }
    }
    dict.into()
}

// What `NucleotideAnnotator.segment` returns: `[bases, aminoAcids, strand]`, both `segment`
// objects, or the error in both and strand null
fn nucleotide_segments(
    result: Result<(SegmentResult, SegmentResult, Strand), SequenceError>,
) -> JsValue {
    let (bases, amino_acids, strand) = match result {
        Ok((bases, amino_acids, strand)) => (
            segment_object(Ok(bases)),
            segment_object(Ok(amino_acids)),
            JsValue::from_str(strand_name(strand)),
        ),
        Err(e) => {
            let failed = segment_object(Err(e));
            let copy = Object::assign(&Object::new(), failed.unchecked_ref());
            (copy.into(), failed, JsValue::NULL)
        }
    };
    js_sys::Array::of3(&bases, &amino_acids, &strand).into()
}

/// [`nucleotide::Annotator`] as JavaScript's `NucleotideAnnotator`
#[wasm_bindgen(js_name = "NucleotideAnnotator", skip_typescript)]
pub struct NucleotideAnnotator {
    annotator: nucleotide::Annotator,
}

#[wasm_bindgen(js_class = "NucleotideAnnotator")]
impl NucleotideAnnotator {
    #[wasm_bindgen(constructor, skip_typescript)]
    pub fn new(
        chains: Vec<String>,
        scheme: String,
        min_confidence: Option<f32>,
        repair_frameshifts: Option<bool>,
        reverse_complement: Option<bool>,
    ) -> Result<NucleotideAnnotator, JsValue> {
        let chains = Chain::parse_names(chains.iter().map(String::as_str)).map_err(to_js)?;
        let scheme: Scheme = scheme.parse().map_err(to_js)?;
        let annotator = nucleotide::Annotator::new(
            &chains,
            scheme,
            repair_frameshifts.unwrap_or(true),
            reverse_complement.unwrap_or(true),
            min_confidence,
        )
        .map_err(to_js)?;
        Ok(NucleotideAnnotator { annotator })
    }

    #[wasm_bindgen(skip_typescript)]
    pub fn number(&self, sequence: &str) -> JsValue {
        nucleotide_numbering_object(self.annotator.number(sequence))
    }

    #[wasm_bindgen(js_name = "numberDomains", skip_typescript)]
    pub fn number_domains(&self, sequence: &str) -> JsValue {
        domain_objects(
            self.annotator.number_domains(sequence),
            nucleotide_numbering_object,
        )
    }

    #[wasm_bindgen(skip_typescript)]
    pub fn segment(&self, sequence: &str) -> JsValue {
        nucleotide_segments(self.annotator.segment(sequence))
    }

    #[wasm_bindgen(js_name = "segmentDomains", skip_typescript)]
    pub fn segment_domains(&self, sequence: &str) -> JsValue {
        domain_objects(
            self.annotator.segment_domains(sequence),
            nucleotide_segments,
        )
    }
}

/// Whether `scheme` numbers `chain`: IMGT numbers every chain, the other schemes antibody chains
/// (IGH, IGK, IGL) only. Takes a scheme and a single chain by the names `Annotator` accepts.
///
/// @throws {ImmunumError} `invalid_scheme` or `invalid_chain` for an unknown scheme or chain.
#[wasm_bindgen(js_name = "schemeSupportsChain")]
pub fn wasm_scheme_supports_chain(scheme: &str, chain: &str) -> Result<bool, JsValue> {
    scheme_supports_chain(scheme, chain).map_err(to_js)
}

#[wasm_bindgen(js_name = "regionsFor", skip_typescript)]
pub fn wasm_regions_for(scheme: &str, chain: &str) -> Result<JsValue, JsValue> {
    let spans = Object::new();
    for (region, (start, end)) in region_spans(scheme, chain).map_err(to_js)? {
        let span = js_sys::Array::of2(&start.into(), &end.into());
        Reflect::set(&spans, &JsValue::from_str(region), &span).unwrap();
    }
    Ok(spans.into())
}

/// The version of immunum this module was built from, such as `"2.0.0"`.
#[wasm_bindgen]
pub fn version() -> String {
    env!("CARGO_PKG_VERSION").to_string()
}

#[cfg(test)]
mod tests {
    use super::*;
    use wasm_bindgen_test::wasm_bindgen_test;

    const IGH_SEQ: &str =
        "QVQLVQSGAEVKRPGSSVTVSCKASGGSFSTYALSWVRQAPGRGLEWMGGVIPLLTITNYAPRFQGRITITADRSTSTAYLELNSLRPEDTAVYYCAREGTTGKPIGAFAHWGQGTLVTVSS";

    #[wasm_bindgen_test]
    fn test_number_igh() {
        let ann = Annotator::wasm_new(
            vec!["IGH".to_string(), "IGK".to_string(), "IGL".to_string()],
            "IMGT".to_string(),
            None,
        )
        .unwrap();

        let result = ann.wasm_number(IGH_SEQ);
        let chain = Reflect::get(&result, &"chain".into()).unwrap();
        assert_eq!(chain.as_string().unwrap(), "H");
        let confidence = Reflect::get(&result, &"confidence".into()).unwrap();
        assert!(confidence.as_f64().unwrap() > 0.5);
    }

    #[wasm_bindgen_test]
    fn test_segment_igh() {
        let ann = Annotator::wasm_new(
            vec!["IGH".to_string(), "IGK".to_string(), "IGL".to_string()],
            "IMGT".to_string(),
            None,
        )
        .unwrap();

        let result = ann.wasm_segment(IGH_SEQ);
        let fr1 = Reflect::get(&result, &"fr1".into()).unwrap();
        assert!(!fr1.as_string().unwrap().is_empty());
    }

    #[wasm_bindgen_test]
    fn test_invalid_chain_errors() {
        let err = Annotator::wasm_new(vec!["INVALID".to_string()], "IMGT".to_string(), None);
        assert!(err.is_err());
    }

    #[wasm_bindgen_test]
    fn test_invalid_scheme_errors() {
        let err = Annotator::wasm_new(vec!["IGH".to_string()], "NOTASCHEME".to_string(), None);
        assert!(err.is_err());
    }
}
