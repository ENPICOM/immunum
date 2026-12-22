//! Nucleotide input
//!
//! The reads are synthetic naive human antibodies: IMGT germline V, D and J genes (the alleles the
//! consensus is built from) joined as in V(D)J recombination, with their ends trimmed and a few
//! random non-templated bases (TdT's N nucleotides) added at each join, from codon 1 to the end of
//! FR4. Each comes with its translation. A clean read must number exactly as protein mode numbers
//! that translation, with `query_start`/`query_end` counted in bases.
//!
//! The errors go where antibody genes have homopolymers, runs of 4+ identical bases, at the same
//! IMGT positions in most genes: Nanopore, Ion Torrent and 454 miscount them by one base, and
//! without frameshift repair such a frameshift makes immunum confidently wrong. Losing or doubling
//! one base of a run can be repaired exactly, so the read must number like its clean read, ending
//! that many bases earlier or later, at a lower but still accepted confidence. Inside the CDR3 a
//! frameshift may be a real out-of-frame join instead of an error: it is repaired all the same, and
//! reported inside the CDR3, so the caller can tell.
//!
//! Every frameshift is repaired and reported in `NumberingResult::frameshifts`, the CDR3
//! included. Its codon `codon_spans[idx]` holds the bases it consumed, 0-based and end-exclusive:
//! 2 for a lost base, 4 for a doubled one. A homopolymer error can't be placed within its run, so
//! the codon only has to touch the run (one base either side allowed, for placement at a codon
//! boundary), and `positions[idx]` has to be the position of a codon the run touches.

use super::helpers::{
    assert_codon_spans, assert_frameshift, frameshift_position, nt, protein_numbering, translate,
};
use crate::annotator::{
    Annotator as ProteinAnnotator, NumberingResult as ProteinNumberingResult,
    DEFAULT_MIN_CONFIDENCE,
};
use crate::nucleotide::annotator::reverse_complement;
use crate::nucleotide::*;
use crate::types::{Chain, Position, Scheme, IG_CHAINS};
use std::ops::Range;

// Synthetic naive antibodies, codon 1 through FR4 (bases: 0-based, end exclusive)
// Heavy chain: IGHV3-23*01, IGHD3-16*01, IGHJ4*01. Runs: GGGGG 21..26 (FR1 8-9), GGGGGG 42..48
// (FR1 16-17), GGGG 128..132 (FR2 48-49), GGGGG 310..315 (CDR3), GGGG 346..350 (118-119).
const HEAVY_DNA: &str = "GAGGTGCAGCTGTTGGAGTCTGGGGGAGGCTTGGTACAGCCTGGGGGGTCCCTGAGACTCTCCTGTGCAGCCTCTGGATTCACCTTTAGCAGCTATGCCATGAGCTGGGTCCGCCAGGCTCCAGGGAAGGGGCTGGAGTGGGTCTCAGCTATTAGTGGTAGTGGTGGTAGCACATACTACGCAGACTCCGTGAAGGGCCGGTTCACCATCTCCAGAGACAATTCCAAGAACACGCTGTATCTGCAAATGAACAGCCTGAGAGCCGAGGACACGGCCGTATATTACTGTGCGAAAGGGCATGATTACGTTTGGGGGAGTTATGCTTATACCAGGACAATTGACTACTGGGGCCAAGGAACCCTGGTCACCGTCTCCTCA";
const HEAVY_PROTEIN: &str = "EVQLLESGGGLVQPGGSLRLSCAASGFTFSSYAMSWVRQAPGKGLEWVSAISGSGGSTYYADSVKGRFTISRDNSKNTLYLQMNSLRAEDTAVYYCAKGHDYVWGSYAYTRTIDYWGQGTLVTVSS";
// Heavy chain: IGHV1-3*01, IGHD5-5*01, IGHJ6*01. Runs: GGGG 21..25 (FR1 8-9), GGGG 42..46 (FR1
// 16-17), CCCCC 118..123 (FR2 45-46), AAAA 173..177 (CDR2 end and 66), GGGGG 346..351 (118-119).
const HEAVY_IGHJ6_DNA: &str = "CAGGTCCAGCTTGTGCAGTCTGGGGCTGAGGTGAAGAAGCCTGGGGCCTCAGTGAAGGTTTCCTGCAAGGCTTCTGGATACACCTTCACTAGCTATGCTATGCATTGGGTGCGCCAGGCCCCCGGACAAAGGCTTGAGTGGATGGGATGGATCAACGCTGGCAATGGTAACACAAAATATTCACAGAAGTTCCAGGGCAGAGTCACCATTACCAGGGACACATCCGCGAGCACAGCCTACATGGAGCTGAGCAGCCTGAGATCTGAAGACACGGCTGTGTATTACTGTGCGAGAGACGAAGATACAGCTATGGTTAGCTACTACTACTACTACGGTATGGACGTCTGGGGGCAAGGGACCACGGTCACCGTCTCCTCA";
const HEAVY_IGHJ6_PROTEIN: &str = "QVQLVQSGAEVKKPGASVKVSCKASGYTFTSYAMHWVRQAPGQRLEWMGWINAGNGNTKYSQKFQGRVTITRDTSASTAYMELSSLRSEDTAVYYCARDEDTAMVSYYYYYGMDVWGQGTTVTVSS";
// Kappa chain: IGKV1-12*01, IGKJ2*01. Runs: CCCC 127..131 (FR2 49-50), GGGG 168..172 (FR3
// 70-71), TTTT 245..249 (FR3 98-99), TTTT 290..294 (CDR3 end and 118), GGGG 299..303 (120-121).
const KAPPA_DNA: &str = "GACATCCAGATGACCCAGTCTCCATCTTCCGTGTCTGCATCTGTAGGAGACAGAGTCACCATCACTTGTCGGGCGAGTCAGGGTATTAGCAGCTGGTTAGCCTGGTATCAGCAGAAACCAGGGAAAGCCCCTAAGCTCCTGATCTATGCTGCATCCAGTTTGCAAAGTGGGGTCCCATCAAGGTTCAGCGGCAGTGGATCTGGGACAGATTTCACTCTCACCATCAGCAGCCTGCAGCCTGAAGATTTTGCAACTTACTATTGTCAACAGGCTAACAGTTTCCCTCACACTTTTGGCCAGGGGACCAAGCTGGAGATCAAA";
const KAPPA_PROTEIN: &str = "DIQMTQSPSSVSASVGDRVTITCRASQGISSWLAWYQQKPGKAPKLLIYAASSLQSGVPSRFSGSGSGTDFTLTISSLQPEDFATYYCQQANSFPHTFGQGTKLEIK";
// Lambda chain: IGLV1-40*01, IGLJ2*01. Runs: GGGG 33..37 (FR1 13-14), CCCC 37..41 (FR1 14-15),
// GGGG 87..91 (CDR1), CCCCC 133..138 (FR2 49-50), GGGG 174..178 (FR3 70-71).
const LAMBDA_DNA: &str = "CAGTCTGTGCTGACGCAGCCGCCCTCAGTGTCTGGGGCCCCAGGGCAGAGGGTCACCATCTCCTGCACTGGGAGCAGCTCCAACATCGGGGCAGGTTATGATGTACACTGGTACCAGCAGCTTCCAGGAACAGCCCCCAAACTCCTCATCTATGGTAACAGCAATCGGCCCTCAGGGGTCCCTGACCGATTCTCTGGCTCCAAGTCTGGCACCTCAGCCTCCCTGGCCATCACTGGGCTCCAGGCTGAGGATGAGGCTGATTATTACTGCCAGTCCTATGACAGCAGCCTGAGTGGTTCGGTATTCGGCGGAGGGACCAAGCTGACCGTCCTA";
const LAMBDA_PROTEIN: &str = "QSVLTQPPSVSGAPGQRVTISCTGSSSNIGAGYDVHWYQQLPGTAPKLLIYGNSNRPSGVPDRFSGSKSGTSASLAITGLQAEDEADYYCQSYDSSLSGSVFGGGTKLTVL";
// IGHV3-23*01, IGHD6-6*01, IGHJ4*01 joined out of frame: 353 bases.
const OUT_OF_FRAME_HEAVY_DNA: &str = "GAGGTGCAGCTGTTGGAGTCTGGGGGAGGCTTGGTACAGCCTGGGGGGTCCCTGAGACTCTCCTGTGCAGCCTCTGGATTCACCTTTAGCAGCTATGCCATGAGCTGGGTCCGCCAGGCTCCAGGGAAGGGGCTGGAGTGGGTCTCAGCTATTAGTGGTAGTGGTGGTAGCACATACTACGCAGACTCCGTGAAGGGCCGGTTCACCATCTCCAGAGACAATTCCAAGAACACGCTGTATCTGCAAATGAACAGCCTGAGAGCCGAGGACACGGCCGTATATTACTGTGCGAAAGCAGGTATAGCAGCTCCTTTGACTACTGGGGCCAAGGAACCCTGGTCACCGTCTCCTCA";
// The first 60 bases of IGHM CH1 and of IGKC, in frame after FR4
const IGHM_CH1_START: &str = "GGGAGTGCATCCGCCCCAACCCTTTTCCCCCTCGTCTCCTGTGAGAATTCCCCGTCGGAT";
const IGKC_START: &str = "CGAACTGTGGCTGCACCATCTGTCTTCATCTTCCCGCCATCTGATGAGCAGTTGAAATCT";
// 360 random bases
const RANDOM_DNA: &str = "CAGATTTTCATATTATGCAGAAAATCTACTTCGCCTGATACGAGTCGGTTATCTTCGGATACTGTATAGTCCCACCTGGTGATCCTATGCTTGTGAGTACCCAGAAAATAGCGACGGACCGCGGTGTTAAGTGTCGAGCTACATCACTTCTCATGTAGCCAGAAGGCTGCAACTCATCGACTCTATGTAGTGACCGCGTCGATGTCAAACCCCGGGGGGAGCTCAGATATCCGATACAGGGATGAAGAAATAACCTCATCCCATTGGTGACGAAAGGTTGTAAGTAGCTGGCCGCCGAGATAGCTGAGCGGCGAACCACTAGAAAAGGTTCAGACCCCGGAGCCCAGCCGTCACGATTGT";
// Another 360 random bases. They end in CAA GTT (Gln-Val, how most heavy chains begin) and one
// more base, so those two codons alone can be read as heavy-chain IMGT 1-2, at confidence 1.0.
const RANDOM_DNA_ENDING_LIKE_FR1: &str = "AAAATATTCTCGCGTGAACAAGCACGGTTCAGTCCTTGAACGCCGGGAGGAGGGGGAAGTGTTTCTTCTGACCCTTGAGTACAAAGGGGTGCGATACAGCCTCCAACTGCCCAAAGCCTATATCACGACACTCTCGTCCGTAGATATCTTCCACGTAGACGGACTGTGGCATATTTGCACACGACATCAGGGCTCAACATTGTGAGAGGGCGTGTACCTAACCCCGTCACTCTAACTAATTTACCCGGAGAGTGCGAGGTCGGTGGCCTTGACATTTACGAACTGTATGGAGCAGCATTGCCTTATAAATCGCACCTTTCCGGCTTCAGTACCAAGTTCTCGCCTCTTAAATACAAGTTA";

const FIXTURES: [(&str, &str, &str); 4] = [
    (HEAVY_DNA, HEAVY_PROTEIN, "AKGHDYVWGSYAYTRTIDY"),
    (HEAVY_IGHJ6_DNA, HEAVY_IGHJ6_PROTEIN, "ARDEDTAMVSYYYYYGMDV"),
    (KAPPA_DNA, KAPPA_PROTEIN, "QQANSFPHT"),
    (LAMBDA_DNA, LAMBDA_PROTEIN, "QSYDSSLSGSV"),
];

fn deleted(dna: &str, at: usize, length: usize) -> String {
    format!("{}{}", &dna[..at], &dna[at + length..])
}

fn inserted(dna: &str, at: usize, bases: &str) -> String {
    format!("{}{bases}{}", &dna[..at], &dna[at..])
}

// `got` numbers like protein mode's `expected`, its domain spanning bases `span` of the
// forward read
fn assert_numbered_like(
    got: &NumberingResult,
    expected: &ProteinNumberingResult,
    span: (usize, usize),
) {
    assert_eq!(got.chain, expected.chain);
    assert_eq!(got.positions, expected.positions);
    assert_eq!(
        (got.query_start, got.query_end),
        span,
        "domain span in bases"
    );
    assert_eq!(got.strand, Strand::Forward);
    // One amino acid and codon per numbered position, codons in read order
    let residues = &got.translated;
    assert_eq!(residues.chars().count(), got.positions.len(), "{residues}");
    assert_codon_spans(got);
}

// The domain's amino acids are `protein`
#[track_caller]
fn assert_residues(got: &NumberingResult, protein: &str) {
    assert_eq!(got.translated, protein);
}

// Read in one frame from start to end: no frameshift reported
#[track_caller]
fn assert_in_frame(got: &NumberingResult) {
    let frameshifts = &got.frameshifts;
    assert!(frameshifts.is_empty(), "{frameshifts:?}");
}

// The IMGT positions of the clean read's codons that bases `bases` (of the clean read) touch,
// one base either side included
fn codon_positions(clean: &ProteinNumberingResult, bases: Range<usize>) -> &[Position] {
    let first = bases.start.saturating_sub(1) / 3;
    let last = (bases.end / 3).min(clean.positions.len() - 1);
    &clean.positions[first..=last]
}

// `read` is `clean_dna` with sequencing errors: it must number like the clean protein, its
// domain still spanning the whole read, and score below the clean read without falling under
// the default minimum confidence. Returns the read's numbering and the clean one, for the
// caller to check the frameshifts.
fn assert_repaired(
    read: &str,
    clean_dna: &str,
    clean_protein: &str,
) -> (NumberingResult, ProteinNumberingResult) {
    let clean = protein_numbering(clean_protein, Scheme::IMGT);
    assert_eq!(3 * clean_protein.len(), clean_dna.len());
    let got = nt(Scheme::IMGT).number(read).unwrap();
    assert_numbered_like(&got, &clean, (0, read.len() - 1));
    assert!(
        got.confidence < clean.confidence,
        "a repair must cost confidence: {} vs clean {}",
        got.confidence,
        clean.confidence
    );
    (got, clean)
}

// A homopolymer error in `dna[run]`: one base of the run lost. Every base of a run reads the
// same when lost, so the first one stands for all. Returns the read, its frameshift kind and
// the run's span in the read.
fn run_deletion(dna: &str, run: Range<usize>) -> (String, FrameshiftKind, Range<usize>) {
    (
        deleted(dna, run.start, 1),
        FrameshiftKind::Deletion(1),
        run.start..run.end - 1,
    )
}

// A homopolymer error in `dna[run]`: one base of the run doubled. Every base of a run reads
// the same when doubled, so the first one stands for all. Returns the read, its frameshift
// kind and the run's span in the read.
fn run_insertion(dna: &str, run: Range<usize>) -> (String, FrameshiftKind, Range<usize>) {
    let base = &dna[run.start..run.start + 1];
    (
        inserted(dna, run.start, base),
        FrameshiftKind::Insertion(1),
        run.start..run.end + 1,
    )
}

// `read`, `dna` with one homopolymer error in `dna[run]` (from `run_deletion` or
// `run_insertion`), is repaired, with one repaired frameshift of `kind` within `run_in_read`.
// The base the repair restores (or drops) is the run's own, so the amino acids come back
// exactly as in the clean protein, and `segment` gives the clean protein's regions while
// their bases still rebuild the read.
fn assert_run_error_repaired(
    read: &str,
    kind: FrameshiftKind,
    run_in_read: Range<usize>,
    dna: &str,
    protein: &str,
    run: Range<usize>,
) {
    let (got, clean) = assert_repaired(read, dna, protein);
    assert_residues(&got, protein);
    let segments = nt(Scheme::IMGT).segment(read).unwrap();
    assert_segmented(&segments, read, protein, got.strand);
    let [frameshift] = got.frameshifts.as_slice() else {
        panic!("one frameshift expected: {:?}", got.frameshifts);
    };
    let positions = codon_positions(&clean, run);
    assert_frameshift(&got, frameshift, kind, Some(true), run_in_read, positions);
}

// `segment` on nucleotide input: the regions' amino acids, frameshifts repaired, are exactly
// protein mode's regions of `protein`, and their bases rebuild `dna` (the domain's strand, which
// is `strand`)
fn assert_segmented(
    (bases, amino_acids, got_strand): &(SegmentResult, SegmentResult, Strand),
    dna: &str,
    protein: &str,
    strand: Strand,
) {
    assert_eq!(*got_strand, strand);
    let expected = ProteinAnnotator::new(IG_CHAINS, Scheme::IMGT, Some(0.0))
        .unwrap()
        .segment(protein)
        .unwrap();
    for ((name, got), (_, expected)) in amino_acids.regions().into_iter().zip(expected.regions()) {
        assert_eq!(got, expected, "{name}");
    }
    let read = bases.regions().map(|(_, bases)| bases).concat();
    assert_eq!(read, dna, "the regions' bases rebuild the read");
}

fn numbers(positions: &[Position], number: u8) -> bool {
    positions.contains(&Position::new(number))
}

// The fixtures themselves, checked in protein mode (no nucleotide input needed): each DNA
// translates to its protein, and protein mode numbers every residue of it with the expected CDR3.
// This is the reference every other test compares with.
#[test]
fn nt_fixtures_are_valid() {
    for (dna, protein, cdr3) in FIXTURES {
        assert_eq!(translate(dna), protein);
        let numbered = protein_numbering(protein, Scheme::IMGT);
        assert_eq!(
            (numbered.query_start, numbered.query_end),
            (0, protein.len() - 1)
        );
        let segments = numbered.segment(protein).unwrap();
        assert_eq!(segments.cdr3, cdr3);
    }
    // Out of frame: 353 bases, not a multiple of three
    assert_ne!(OUT_OF_FRAME_HEAVY_DNA.len() % 3, 0);
}

// DNA that holds no antibody isn't numbered: random bases, and a heavy chain read backwards (not
// complemented), which has its composition but no codons, fall below the default minimum
// confidence. Random bases whose last two codons read like the start of FR1 align confidently,
// but a domain of two codons is too short to be one.
#[test]
fn nt_dna_without_an_antibody_is_rejected() {
    let annotator = Annotator::new(IG_CHAINS, Scheme::IMGT, true, true, None).unwrap();
    let backwards: String = HEAVY_DNA.chars().rev().collect();
    for (read, kind) in [
        (RANDOM_DNA, "low_confidence"),
        (RANDOM_DNA_ENDING_LIKE_FR1, "domain_too_short"),
        (&backwards, "low_confidence"),
    ] {
        let error = annotator.number(read).unwrap_err();
        assert_eq!(error.kind(), kind, "{error}");
    }
}

// A clean read numbers exactly like its translation: same chain and positions, the domain
// spanning every base, and the same confidence, for heavy, kappa and lambda. The homopolymers
// in these reads are read as they are: no frameshift is reported.
#[test]
fn nt_clean_reads_number_like_their_protein() {
    for (dna, protein, _) in FIXTURES {
        let expected = protein_numbering(protein, Scheme::IMGT);
        let got = nt(Scheme::IMGT).number(dna).unwrap();
        assert_numbered_like(&got, &expected, (0, dna.len() - 1));
        assert_in_frame(&got);
        assert_residues(&got, protein);
        assert_eq!(
            (got.cons_start, got.cons_end),
            (expected.cons_start, expected.cons_end)
        );
        assert!((got.confidence - expected.confidence).abs() < 1e-6);
    }
}

// Every scheme numbers a read as it numbers its translation
#[test]
fn nt_every_scheme_numbers_like_the_protein() {
    for scheme in [
        Scheme::IMGT,
        Scheme::Kabat,
        Scheme::Chothia,
        Scheme::Martin,
        Scheme::Aho,
    ] {
        for (dna, protein, _) in [FIXTURES[0], FIXTURES[2]] {
            let got = nt(scheme).number(dna).unwrap();
            assert_numbered_like(
                &got,
                &protein_numbering(protein, scheme),
                (0, dna.len() - 1),
            );
            assert_in_frame(&got);
            assert_residues(&got, protein);
        }
    }
}

// Bases before the domain are free, which is how the alignment picks the reading frame: after
// 1, 2, 3 or 7 extra bases the domain numbers the same, starting that many bases later. A
// frame chosen at the start isn't a frameshift.
#[test]
fn nt_reading_frame_is_found_after_leading_bases() {
    for (dna, protein, _) in [FIXTURES[0], FIXTURES[3]] {
        let expected = protein_numbering(protein, Scheme::IMGT);
        for leader in ["A", "CA", "TCA", "GATTACA"] {
            let read = format!("{leader}{dna}");
            let got = nt(Scheme::IMGT).number(&read).unwrap();
            assert_numbered_like(&got, &expected, (leader.len(), read.len() - 1));
            assert_in_frame(&got);
            assert_residues(&got, protein);
        }
    }
}

// A read from the other strand, as primed in the constant region, numbers like the forward read
// and says it was numbered on the reverse strand. Its coordinates are on that strand, as the
// segment test of a reverse read checks.
#[test]
fn nt_reverse_strand_numbers_like_the_forward_read() {
    for (dna, protein, _) in FIXTURES {
        let expected = protein_numbering(protein, Scheme::IMGT);
        let got = nt(Scheme::IMGT).number(&reverse_complement(dna)).unwrap();
        assert_eq!(got.strand, Strand::Reverse);
        assert_eq!(got.chain, expected.chain);
        assert_eq!(got.positions, expected.positions);
        assert_in_frame(&got);
        assert_residues(&got, protein);
        assert!((got.confidence - expected.confidence).abs() < 1e-6);
    }
}

// An amplicon read continues from FR4 into the constant region (here the first 60 bases of IGHM
// CH1 and of IGKC, in frame). The constant region stays out of the domain, as in protein mode.
#[test]
fn nt_constant_region_after_fr4_stays_out_of_the_domain() {
    for read in [
        format!("{HEAVY_DNA}{IGHM_CH1_START}"),
        format!("{KAPPA_DNA}{IGKC_START}"),
    ] {
        let translation = translate(&read);
        let expected = protein_numbering(&translation, Scheme::IMGT);
        let span = (3 * expected.query_start, 3 * expected.query_end + 2);
        let got = nt(Scheme::IMGT).number(&read).unwrap();
        assert_numbered_like(&got, &expected, span);
        assert_in_frame(&got);
        let domain = expected.query_start..=expected.query_end;
        assert_residues(&got, &translation[domain]);
    }
}

// AHo numbers the residue after a light chain's FR4 as 149. When only 1 or 2 bases of the
// constant region follow, there is no whole codon to number there: the result must still hold
// one codon and one residue per position, and the domain must end on a codon boundary.
#[test]
fn nt_aho_light_tail_with_a_partial_codon_keeps_one_codon_per_position() {
    for tail in [&IGKC_START[..1], &IGKC_START[..2]] {
        let read = format!("{KAPPA_DNA}{tail}");
        let got = nt(Scheme::Aho).number(&read).unwrap();
        assert_eq!(
            got.translated.chars().count(),
            got.positions.len(),
            "tail {tail:?}: one residue per position, positions end {:?}",
            got.positions.last()
        );
        assert_codon_spans(&got);
        assert_eq!(
            (got.query_end + 1 - got.query_start) % 3,
            0,
            "tail {tail:?}"
        );
    }
}

// Lower case and RNA (U for T) are the same sequence, and give upper-case amino acids
#[test]
fn nt_lower_case_and_rna_number_like_dna() {
    let expected = protein_numbering(HEAVY_PROTEIN, Scheme::IMGT);
    for read in [HEAVY_DNA.to_ascii_lowercase(), HEAVY_DNA.replace('T', "U")] {
        let got = nt(Scheme::IMGT).number(&read).unwrap();
        assert_numbered_like(&got, &expected, (0, read.len() - 1));
        assert_in_frame(&got);
        assert_residues(&got, HEAVY_PROTEIN);
    }
}

// A reverse-strand RNA read (U for T), upper or lower case, numbers like the forward DNA read
#[test]
fn nt_reverse_strand_rna_numbers_like_the_forward_read() {
    let expected = protein_numbering(HEAVY_PROTEIN, Scheme::IMGT);
    let rna = reverse_complement(HEAVY_DNA).replace('T', "U");
    for read in [rna.clone(), rna.to_ascii_lowercase()] {
        let got = nt(Scheme::IMGT).number(&read).unwrap();
        assert_eq!(got.strand, Strand::Reverse);
        assert_eq!(got.chain, expected.chain);
        assert_eq!(got.positions, expected.positions);
        assert_in_frame(&got);
        assert_residues(&got, HEAVY_PROTEIN);
        assert!((got.confidence - expected.confidence).abs() < 1e-6);
    }
}

// An scFv as DNA, heavy chain, (G4S)3 linker, kappa chain, holds two domains, each numbered as
// on its own and spanning its own bases
#[test]
fn nt_scfv_holds_both_domains() {
    let linker = "GGTGGAGGCGGTTCA".repeat(3);
    let scfv = format!("{HEAVY_DNA}{linker}{KAPPA_DNA}");
    let domains = nt(Scheme::IMGT).domains(&scfv).unwrap();
    assert_eq!(domains.len(), 2);
    let kappa_start = HEAVY_DNA.len() + linker.len();
    for (domain, protein, span) in [
        (&domains[0], HEAVY_PROTEIN, (0, HEAVY_DNA.len() - 1)),
        (&domains[1], KAPPA_PROTEIN, (kappa_start, scfv.len() - 1)),
    ] {
        let got = domain.number(Scheme::IMGT).unwrap();
        assert_numbered_like(&got, &protein_numbering(protein, Scheme::IMGT), span);
        assert_in_frame(&got);
        assert_residues(&got, protein);
    }
}

// The same scFv the other way round, kappa chain, (G4S)3 linker, heavy chain. The kappa domain
// aligns best, so the heavy domain is found in the bases after it: its codons, like its span, are
// still bases of the whole read, each translating to its residue.
#[test]
fn nt_scfv_with_the_light_chain_first_holds_both_domains() {
    let linker = "GGTGGAGGCGGTTCA".repeat(3);
    let scfv = format!("{KAPPA_DNA}{linker}{HEAVY_DNA}");
    let domains = nt(Scheme::IMGT).domains(&scfv).unwrap();
    assert_eq!(domains.len(), 2);
    let heavy_start = KAPPA_DNA.len() + linker.len();
    for (domain, protein, span) in [
        (&domains[0], KAPPA_PROTEIN, (0, KAPPA_DNA.len() - 1)),
        (&domains[1], HEAVY_PROTEIN, (heavy_start, scfv.len() - 1)),
    ] {
        let got = domain.number(Scheme::IMGT).unwrap();
        assert_numbered_like(&got, &protein_numbering(protein, Scheme::IMGT), span);
        assert_in_frame(&got);
        assert_residues(&got, protein);
        let codons: String = got
            .codon_spans
            .iter()
            .map(|codon| translate(&scfv[codon.clone()]))
            .collect();
        assert_eq!(codons, protein, "the codons' bases in the read");
    }
}

// A kappa chain directly followed by a heavy chain, numbered under AHo. The kappa domain aligns
// best, and the codon after its FR4 is the heavy domain's first, so AHo's 149 can't take it: the
// kappa domain ends at 148, the domains don't overlap, and their segments rebuild the read.
#[test]
fn nt_aho_light_tail_stays_out_of_the_next_domain() {
    let read = format!("{KAPPA_DNA}{HEAVY_DNA}");
    let domains = nt(Scheme::Aho).number_domains(&read).unwrap();
    let [kappa, heavy] = domains.as_slice() else {
        panic!("two domains expected: {domains:?}");
    };
    assert_eq!((kappa.chain, heavy.chain), (Chain::IGK, Chain::IGH));
    assert!(
        kappa.query_end < heavy.query_start,
        "kappa ends at {}, heavy starts at {}",
        kappa.query_end,
        heavy.query_start
    );
    assert_eq!(kappa.positions.last(), Some(&Position::new(148)));
    let segments = nt(Scheme::Aho).segment_domains(&read).unwrap();
    let rebuilt: String = segments
        .iter()
        .map(|(bases, ..)| bases.regions().map(|(_, bases)| bases).concat())
        .collect();
    assert_eq!(rebuilt, read, "the domains' bases rebuild the read");
}

// A heavy chain, (G4S)3 linker and lambda chain, then the constant region, numbered under AHo.
// The heavy domain aligns best, so the lambda domain is found in the bases after it. As when it
// is read on its own, AHo numbers the codon after its FR4 as 149, and that residue is its codon's:
// the constant region's first, CGA (Arg). Also with random bases after the constant region, so
// the bases after the heavy domain run past the lambda domain's end in the read.
#[test]
fn nt_aho_light_tail_of_a_domain_after_the_best_one() {
    // At the default minimum confidence, so the random bases hold no domain
    let annotator = Annotator::new(IG_CHAINS, Scheme::Aho, true, true, None).unwrap();
    let linker = "GGTGGAGGCGGTTCA".repeat(3);
    // The first base after the lambda chain's FR4
    let lambda_end = HEAVY_DNA.len() + linker.len() + LAMBDA_DNA.len();
    for tail in [IGKC_START.to_string(), format!("{IGKC_START}{RANDOM_DNA}")] {
        let read = format!("{HEAVY_DNA}{linker}{LAMBDA_DNA}{tail}");
        let domains = annotator.number_domains(&read).unwrap();
        let [heavy, lambda] = domains.as_slice() else {
            panic!("two domains expected: {domains:?}");
        };
        assert_eq!((heavy.chain, lambda.chain), (Chain::IGH, Chain::IGL));
        assert_eq!(
            lambda.positions.last(),
            Some(&Position::new(149)),
            "tail of {} bases",
            tail.len()
        );
        assert_eq!(
            lambda.codon_spans.last(),
            Some(&(lambda_end..lambda_end + 3))
        );
        assert_eq!(
            lambda.translated.chars().last(),
            Some('R'),
            "tail of {} bases",
            tail.len()
        );
    }
}

// IGHV3 FR1: TCT GGG GGA at 7-9 holds GGGGG over 8-9, in most IGHV3 genes (about 60% of IGHV).
// Before frameshift repair, one G lost there left a single numbered residue at confidence 1.000.
#[test]
fn nt_heavy_fr1_8_9_homopolymer_error_is_repaired() {
    let run = 21..26;
    for (read, kind, run_in_read) in [
        run_deletion(HEAVY_DNA, run.clone()),
        run_insertion(HEAVY_DNA, run.clone()),
    ] {
        assert_run_error_repaired(
            &read,
            kind,
            run_in_read,
            HEAVY_DNA,
            HEAVY_PROTEIN,
            run.clone(),
        );
    }
}

// IGHV3-23 FR1: CCT GGG GGG TCC holds a run of six Gs over 16-17 (FR1 16-17 in half of IGHV)
#[test]
fn nt_heavy_fr1_16_17_homopolymer_error_is_repaired() {
    let run = 42..48;
    for (read, kind, run_in_read) in [
        run_deletion(HEAVY_DNA, run.clone()),
        run_insertion(HEAVY_DNA, run.clone()),
    ] {
        assert_run_error_repaired(
            &read,
            kind,
            run_in_read,
            HEAVY_DNA,
            HEAVY_PROTEIN,
            run.clone(),
        );
    }
}

// IGHV3-23 FR2: GGGG over 48-49. Before frameshift repair, one G lost there truncated the domain
// at 49.
#[test]
fn nt_heavy_fr2_48_49_homopolymer_error_is_repaired() {
    let run = 128..132;
    for (read, kind, run_in_read) in [
        run_deletion(HEAVY_DNA, run.clone()),
        run_insertion(HEAVY_DNA, run.clone()),
    ] {
        assert_run_error_repaired(
            &read,
            kind,
            run_in_read,
            HEAVY_DNA,
            HEAVY_PROTEIN,
            run.clone(),
        );
    }
}

// IGHV1-3 FR2: CCCCC over 45-46 (FR2 45-49 holds a run in about 40% of IGHV)
#[test]
fn nt_heavy_fr2_45_46_homopolymer_error_is_repaired() {
    let run = 118..123;
    for (read, kind, run_in_read) in [
        run_deletion(HEAVY_IGHJ6_DNA, run.clone()),
        run_insertion(HEAVY_IGHJ6_DNA, run.clone()),
    ] {
        assert_run_error_repaired(
            &read,
            kind,
            run_in_read,
            HEAVY_IGHJ6_DNA,
            HEAVY_IGHJ6_PROTEIN,
            run.clone(),
        );
    }
}

// Every IGHJ reads TGGGGC over the J-TRP 118 and G 119, so every heavy chain ends its CDR3 on a G
// run. Before frameshift repair, one G lost read FR4 as WAREPWSPSPQ, one doubled as WGPGNPGHRLL,
// both confidently. Next to the CDR3, but a sequencing error all the same: repaired. IGHJ4 here.
#[test]
fn nt_heavy_j_anchor_homopolymer_error_is_repaired() {
    let run = 346..350;
    for (read, kind, run_in_read) in [
        run_deletion(HEAVY_DNA, run.clone()),
        run_insertion(HEAVY_DNA, run.clone()),
    ] {
        assert_run_error_repaired(
            &read,
            kind,
            run_in_read,
            HEAVY_DNA,
            HEAVY_PROTEIN,
            run.clone(),
        );
    }
}

// The same run in IGHJ6, five Gs (TGGGGGC)
#[test]
fn nt_ighj6_anchor_homopolymer_error_is_repaired() {
    let run = 346..351;
    for (read, kind, run_in_read) in [
        run_deletion(HEAVY_IGHJ6_DNA, run.clone()),
        run_insertion(HEAVY_IGHJ6_DNA, run.clone()),
    ] {
        assert_run_error_repaired(
            &read,
            kind,
            run_in_read,
            HEAVY_IGHJ6_DNA,
            HEAVY_IGHJ6_PROTEIN,
            run.clone(),
        );
    }
}

// IGKV FR2: CCCC over 49-50 (about 40% of IGKV)
#[test]
fn nt_kappa_fr2_49_50_homopolymer_error_is_repaired() {
    let run = 127..131;
    for (read, kind, run_in_read) in [
        run_deletion(KAPPA_DNA, run.clone()),
        run_insertion(KAPPA_DNA, run.clone()),
    ] {
        assert_run_error_repaired(
            &read,
            kind,
            run_in_read,
            KAPPA_DNA,
            KAPPA_PROTEIN,
            run.clone(),
        );
    }
}

// IGKV FR3: GGGG over 70-71, the most common kappa hotspot (65% of IGKV)
#[test]
fn nt_kappa_fr3_70_71_homopolymer_error_is_repaired() {
    let run = 168..172;
    for (read, kind, run_in_read) in [
        run_deletion(KAPPA_DNA, run.clone()),
        run_insertion(KAPPA_DNA, run.clone()),
    ] {
        assert_run_error_repaired(
            &read,
            kind,
            run_in_read,
            KAPPA_DNA,
            KAPPA_PROTEIN,
            run.clone(),
        );
    }
}

// IGKV FR3: TTTT over 98-99, just before the Cys 104 (63% of IGKV)
#[test]
fn nt_kappa_fr3_98_99_homopolymer_error_is_repaired() {
    let run = 245..249;
    for (read, kind, run_in_read) in [
        run_deletion(KAPPA_DNA, run.clone()),
        run_insertion(KAPPA_DNA, run.clone()),
    ] {
        assert_run_error_repaired(
            &read,
            kind,
            run_in_read,
            KAPPA_DNA,
            KAPPA_PROTEIN,
            run.clone(),
        );
    }
}

// IGKJ2 reads ACT TTT GGC: a run of four Ts over the end of the CDR3 and the J-PHE 118. Like the
// heavy-chain G run, it overlaps the conserved 118: a sequencing error, repaired.
#[test]
fn nt_kappa_j_anchor_homopolymer_error_is_repaired() {
    let run = 290..294;
    for (read, kind, run_in_read) in [
        run_deletion(KAPPA_DNA, run.clone()),
        run_insertion(KAPPA_DNA, run.clone()),
    ] {
        assert_run_error_repaired(
            &read,
            kind,
            run_in_read,
            KAPPA_DNA,
            KAPPA_PROTEIN,
            run.clone(),
        );
    }
}

// IGKJ2 FR4: CAG GGG ACC holds GGGG over 120-121
#[test]
fn nt_kappa_fr4_120_121_homopolymer_error_is_repaired() {
    let run = 299..303;
    for (read, kind, run_in_read) in [
        run_deletion(KAPPA_DNA, run.clone()),
        run_insertion(KAPPA_DNA, run.clone()),
    ] {
        assert_run_error_repaired(
            &read,
            kind,
            run_in_read,
            KAPPA_DNA,
            KAPPA_PROTEIN,
            run.clone(),
        );
    }
}

// IGLV FR1: CCCC over 14-15 (40% of IGLV)
#[test]
fn nt_lambda_fr1_14_15_homopolymer_error_is_repaired() {
    let run = 37..41;
    for (read, kind, run_in_read) in [
        run_deletion(LAMBDA_DNA, run.clone()),
        run_insertion(LAMBDA_DNA, run.clone()),
    ] {
        assert_run_error_repaired(
            &read,
            kind,
            run_in_read,
            LAMBDA_DNA,
            LAMBDA_PROTEIN,
            run.clone(),
        );
    }
}

// IGLV1-40 CDR1: GGGG over 31-35. A CDR has a weaker profile than a framework, but an error in
// CDR1 or CDR2 is still most likely a sequencing error: repaired.
#[test]
fn nt_lambda_cdr1_homopolymer_error_is_repaired() {
    let run = 87..91;
    for (read, kind, run_in_read) in [
        run_deletion(LAMBDA_DNA, run.clone()),
        run_insertion(LAMBDA_DNA, run.clone()),
    ] {
        assert_run_error_repaired(
            &read,
            kind,
            run_in_read,
            LAMBDA_DNA,
            LAMBDA_PROTEIN,
            run.clone(),
        );
    }
}

// IGLV FR2: CCCCC over 49-50, the most common lambda hotspot (63-74% of IGLV)
#[test]
fn nt_lambda_fr2_49_50_homopolymer_error_is_repaired() {
    let run = 133..138;
    for (read, kind, run_in_read) in [
        run_deletion(LAMBDA_DNA, run.clone()),
        run_insertion(LAMBDA_DNA, run.clone()),
    ] {
        assert_run_error_repaired(
            &read,
            kind,
            run_in_read,
            LAMBDA_DNA,
            LAMBDA_PROTEIN,
            run.clone(),
        );
    }
}

// IGLV FR3: GGGG over 70-71 (about half of IGLV)
#[test]
fn nt_lambda_fr3_70_71_homopolymer_error_is_repaired() {
    let run = 174..178;
    for (read, kind, run_in_read) in [
        run_deletion(LAMBDA_DNA, run.clone()),
        run_insertion(LAMBDA_DNA, run.clone()),
    ] {
        assert_run_error_repaired(
            &read,
            kind,
            run_in_read,
            LAMBDA_DNA,
            LAMBDA_PROTEIN,
            run.clone(),
        );
    }
}

// Two errors in one read, a G lost in FR1 8-9 and one in FR2 48-49, 35 codons apart: both
// repaired to the clean protein, and both reported in read order. In the read the FR2 run
// starts a base earlier.
#[test]
fn nt_errors_in_two_frameworks_are_both_repaired() {
    let read = deleted(&deleted(HEAVY_DNA, 128, 1), 21, 1);
    let (got, clean) = assert_repaired(&read, HEAVY_DNA, HEAVY_PROTEIN);
    assert_residues(&got, HEAVY_PROTEIN);
    let [fr1, fr2] = got.frameshifts.as_slice() else {
        panic!("two frameshifts expected: {:?}", got.frameshifts);
    };
    let lost = FrameshiftKind::Deletion(1);
    assert_frameshift(
        &got,
        fr1,
        lost,
        Some(true),
        21..25,
        codon_positions(&clean, 21..26),
    );
    assert_frameshift(
        &got,
        fr2,
        lost,
        Some(true),
        127..130,
        codon_positions(&clean, 128..132),
    );
}

// Nanopore can miscount a long run by two: two Gs lost from the six over FR1 16-17. Reported as
// one event of two bases at the run, its residue imputed. Next to the run, a skipped position may
// compete with a second one-base repair, so the numbering is only asserted as a whole, not
// position by position: from 1 through 128 with its conserved Cys 23, Cys 104 and Trp 118, and
// spanning the whole read.
#[test]
fn nt_two_bases_lost_in_a_long_run_keep_the_domain_whole() {
    let read: String = deleted(HEAVY_DNA, 42, 2);
    let got = nt(Scheme::IMGT).number(&read).unwrap();
    assert_eq!(got.chain, Chain::IGH);
    for number in [1, 23, 104, 118, 128] {
        assert!(numbers(&got.positions, number), "{number} isn't numbered");
    }
    assert_eq!((got.query_start, got.query_end), (0, read.len() - 1));
    // One amino acid and codon per numbered position, codons in read order
    let residues = &got.translated;
    assert_eq!(residues.chars().count(), got.positions.len(), "{residues}");
    assert_codon_spans(&got);
    assert!(
        got.confidence >= DEFAULT_MIN_CONFIDENCE,
        "{}",
        got.confidence
    );
    let [frameshift] = got.frameshifts.as_slice() else {
        panic!("one two-base frameshift expected: {:?}", got.frameshifts);
    };
    let clean = protein_numbering(HEAVY_PROTEIN, Scheme::IMGT);
    let positions = codon_positions(&clean, 42..48);
    let lost = FrameshiftKind::Deletion(2);
    assert_frameshift(&got, frameshift, lost, Some(true), 42..46, positions);
}

// An error outside a homopolymer: the A of GAC (Asp 81, FR3) lost, or a T inserted before it.
// The frame is repaired: one frameshift is reported next to base 217 and everything downstream
// numbers like the clean protein. Outside a run the residue isn't predicted: that codon is X
// (so `imputed` is false), every other residue is the clean protein's.
#[test]
fn nt_single_base_error_outside_a_homopolymer_is_repaired() {
    for (read, kind) in [
        (deleted(HEAVY_DNA, 217, 1), FrameshiftKind::Deletion(1)),
        (inserted(HEAVY_DNA, 217, "T"), FrameshiftKind::Insertion(1)),
    ] {
        let (got, clean) = assert_repaired(&read, HEAVY_DNA, HEAVY_PROTEIN);
        let [frameshift] = got.frameshifts.as_slice() else {
            panic!("one frameshift expected: {:?}", got.frameshifts);
        };
        let positions = codon_positions(&clean, 217..218);
        assert_frameshift(&got, frameshift, kind, Some(false), 217..218, positions);
        let mut expected = HEAVY_PROTEIN.to_string();
        expected.replace_range(frameshift.idx..frameshift.idx + 1, "X");
        assert_residues(&got, &expected);
    }
}

// A whole codon lost (AGT, Ser 59 in CDR2) keeps the frame: a deletion in the protein, as B-cell
// mutation makes them, not three frameshifts. The read numbers like its own translation,
// at its translation's confidence.
#[test]
fn nt_codon_deletion_is_not_a_frameshift() {
    assert_eq!(&HEAVY_DNA[159..162], "AGT");
    let read = deleted(HEAVY_DNA, 159, 3);
    let expected = protein_numbering(&translate(&read), Scheme::IMGT);
    let got = nt(Scheme::IMGT).number(&read).unwrap();
    assert_numbered_like(&got, &expected, (0, read.len() - 1));
    assert_in_frame(&got);
    assert_residues(&got, &translate(&read));
    assert!((got.confidence - expected.confidence).abs() < 1e-6);
}

// V and J joined out of frame (IGHV3-23, IGHD6-6, IGHJ4, 353 bases): real biology, not a
// sequencing error, but a frameshift all the same. It is repaired like any other, so the V gene
// and FR4 both number in their own frames, and it is reported once, inside the CDR3, where the
// join is.
#[test]
fn nt_out_of_frame_join_is_repaired_and_reported_in_the_cdr3() {
    let read = OUT_OF_FRAME_HEAVY_DNA;
    let got = nt(Scheme::IMGT).number(read).unwrap();
    assert_eq!(got.chain, Chain::IGH);
    assert_eq!((got.query_start, got.query_end), (0, read.len() - 1));
    assert_codon_spans(&got);
    // The V gene through the Cys 104 reads as in the in-frame heavy chain (same IGHV3-23), and FR4
    // as IGHJ4 does in its own frame
    let v_gene = &HEAVY_PROTEIN[..HEAVY_PROTEIN.find("YCAK").unwrap() + 2];
    let residues = &got.translated;
    assert!(residues.starts_with(v_gene), "{residues}");
    assert!(residues.ends_with("WGQGTLVTVSS"), "{residues}");
    for number in [23, 104, 118, 128] {
        assert!(numbers(&got.positions, number), "{number} not numbered");
    }
    let [frameshift] = got.frameshifts.as_slice() else {
        panic!("one frameshift expected: {:?}", got.frameshifts);
    };
    // 353 bases are one short of a whole number of codons: one base lost, or two added
    assert!(
        [FrameshiftKind::Deletion(1), FrameshiftKind::Insertion(2)].contains(&frameshift.kind),
        "{frameshift:?}"
    );
    let position = frameshift_position(&got, frameshift);
    assert!(
        (105..=117).contains(&position.number),
        "{frameshift:?} at {position}: outside the CDR3"
    );
}

// A stop codon in the CDR3 (TAG for the Ile of ...TIDY) is kept, read as an unknown residue, and
// not avoided by inventing two frameshifts around it: the read numbers like its
// translation (numbered with X for the stop), * for the stop in its amino acids. The stop makes
// the read unproductive, as the annotator's tests check.
#[test]
fn nt_stop_codon_is_kept_not_avoided() {
    let codon = 3 * HEAVY_PROTEIN.find("IDYWGQG").unwrap();
    let read = format!("{}TAG{}", &HEAVY_DNA[..codon], &HEAVY_DNA[codon + 3..]);
    let expected = protein_numbering(&translate(&read), Scheme::IMGT);
    let got = nt(Scheme::IMGT).number(&read).unwrap();
    assert_numbered_like(&got, &expected, (0, read.len() - 1));
    assert_in_frame(&got);
    assert_residues(&got, &translate(&read));
}

// A clean read segments into its bases, which rebuild it, and its amino acids, as protein mode
// segments its translation
#[test]
fn nt_segment_gives_bases_and_amino_acids() {
    for (dna, protein, cdr3) in FIXTURES {
        let got = nt(Scheme::IMGT).segment(dna).unwrap();
        assert_segmented(&got, dna, protein, Strand::Forward);
        let (bases, amino_acids, _) = got;
        assert_eq!(amino_acids.cdr3, cdr3);
        assert_eq!((bases.prefix.as_str(), bases.postfix.as_str()), ("", ""));
    }
}

// Bases around the domain land in the prefix and postfix of the bases, untranslated
#[test]
fn nt_segment_keeps_flanking_bases_untranslated() {
    let read = format!("GATTACA{HEAVY_DNA}{IGHM_CH1_START}");
    let got = nt(Scheme::IMGT).segment(&read).unwrap();
    let (bases, ..) = &got;
    assert_eq!(bases.prefix, "GATTACA");
    assert_eq!(bases.postfix, IGHM_CH1_START);
    assert_segmented(&got, &read, HEAVY_PROTEIN, Strand::Forward);
}

// A reverse-strand read is numbered on its reverse complement, and the codon spans index that
// strand. So segment reports the reverse strand and gives the forward protein's regions, and their
// bases, joined, rebuild the reverse complement of the read passed in (the forward `dna`), not the
// read itself.
#[test]
fn nt_segment_of_a_reverse_read_is_in_the_domains_orientation() {
    for (dna, protein, _) in FIXTURES {
        let got = nt(Scheme::IMGT).segment(&reverse_complement(dna)).unwrap();
        assert_segmented(&got, dna, protein, Strand::Reverse);
    }
}

// An scFv's domains each segment into their own bases and amino acids; all regions in order
// rebuild the read, linker in the kappa domain's prefix
#[test]
fn nt_segment_domains_of_an_scfv() {
    let linker = "GGTGGAGGCGGTTCA".repeat(3);
    let scfv = format!("{HEAVY_DNA}{linker}{KAPPA_DNA}");
    let domains = nt(Scheme::IMGT).segment_domains(&scfv).unwrap();
    let [heavy, kappa] = domains.as_slice() else {
        panic!("two domains expected: {domains:?}");
    };
    assert_segmented(heavy, HEAVY_DNA, HEAVY_PROTEIN, Strand::Forward);
    let (kappa_bases, ..) = kappa;
    assert_eq!(kappa_bases.prefix, linker);
    assert_segmented(
        kappa,
        &format!("{linker}{KAPPA_DNA}"),
        KAPPA_PROTEIN,
        Strand::Forward,
    );
}

// A nucleotide result keeps its strand, frameshifts, amino acids and bases through JSON
#[test]
fn nt_result_with_frameshifts_round_trips_through_json() {
    let protein = protein_numbering(HEAVY_PROTEIN, Scheme::IMGT);
    let result = NumberingResult {
        chain: protein.chain,
        scheme: protein.scheme,
        positions: protein.positions,
        cons_start: protein.cons_start,
        cons_end: protein.cons_end,
        confidence: protein.confidence,
        query_start: protein.query_start,
        query_end: protein.query_end,
        strand: Strand::Reverse,
        frameshifts: vec![Frameshift {
            idx: 7,
            kind: FrameshiftKind::Deletion(1),
            imputed: true,
        }],
        codon_spans: (0..HEAVY_PROTEIN.len()).map(|i| 3 * i..3 * i + 3).collect(),
        translated: HEAVY_PROTEIN.to_string(),
        is_productive: false,
    };
    let json = serde_json::to_string(&result).unwrap();
    let back: NumberingResult = serde_json::from_str(&json).unwrap();
    assert_eq!(back.strand, Strand::Reverse);
    let [frameshift] = back.frameshifts.as_slice() else {
        panic!("{json}");
    };
    assert_eq!(frameshift.idx, 7);
    assert_eq!(frameshift.kind, FrameshiftKind::Deletion(1));
    assert_eq!(back.codon_spans[7], 21..24);
    assert!(frameshift.imputed);
    assert_eq!(back.translated, HEAVY_PROTEIN);
}
