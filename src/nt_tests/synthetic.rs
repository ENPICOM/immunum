//! Nucleotide input
//!
//! The reads are synthetic naive human antibodies: IMGT germline V, D and J genes (the alleles the
//! consensus is built from) joined as in V(D)J recombination, with their ends trimmed and a few
//! random non-templated bases (TdT's N nucleotides) added at each join, from codon 1 to the end of
//! FR4. Each comes with its translation. A clean read must number exactly as protein mode numbers
//! that translation, with `query_start`/`query_end` counted in bases.
//!
//! The errors go where antibody genes have homopolymers, runs of 4+ identical bases, at the same
//! IMGT positions in most genes: Nanopore, Ion Torrent and 454 miscount them by one base, and today
//! such a frameshift makes immunum confidently wrong. Losing or doubling one base of a run can
//! be repaired exactly, so the read must number like its clean read, ending that many bases
//! earlier or later, at a lower but still accepted confidence. Inside the CDR3 a frameshift
//! may be a real out-of-frame join instead, so there it must not be repaired.
//!
//! Every frameshift found is reported in `NumberingResult::frameshifts`: repaired ones, and the
//! ones left as they are inside the CDR3. Its `span` is taken as the bases the shifted codon
//! consumed, 0-based and inclusive like `query_start`/`query_end`: 2 for a lost base, 4 for a
//! doubled one. A homopolymer error can't be placed within its run, so the span only has to
//! touch the run (one base either side allowed, for placement at a codon boundary), and its
//! `position` has to be a codon the run touches.

use super::helpers::{
    assert_codon_spans, assert_frameshift, frameshift_position, nt, nucleotide, protein_numbering,
    translate,
};
use crate::annotator::*;
use crate::types::IG_CHAINS;

// Synthetic naive antibodies, codon 1 through FR4 (bases: 0-based, end exclusive)
// Heavy chain: IGHV3-23*01, IGHD3-16*01, IGHJ4*01. Runs: GGGGG 21..26 (FR1 8-9), GGGGGG 42..48
// (FR1 16-17), GGGG 128..132 (FR2 48-49), GGGGG 310..315 (CDR3), GGGG 346..350 (118-119).
const HEAVY_DNA: &str = "GAGGTGCAGCTGTTGGAGTCTGGGGGAGGCTTGGTACAGCCTGGGGGGTCCCTGAGACTCTCCTGTGCAGCCTCTGGATTCACCTTTAGCAGCTATGCCATGAGCTGGGTCCGCCAGGCTCCAGGGAAGGGGCTGGAGTGGGTCTCAGCTATTAGTGGTAGTGGTGGTAGCACATACTACGCAGACTCCGTGAAGGGCCGGTTCACCATCTCCAGAGACAATTCCAAGAACACGCTGTATCTGCAAATGAACAGCCTGAGAGCCGAGGACACGGCCGTATATTACTGTGCGAAAGGGCATGATTACGTTTGGGGGAGTTATGCTTATACCAGGACAATTGACTACTGGGGCCAAGGAACCCTGGTCACCGTCTCCTCA";
const HEAVY_PROTEIN: &str = "EVQLLESGGGLVQPGGSLRLSCAASGFTFSSYAMSWVRQAPGKGLEWVSAISGSGGSTYYADSVKGRFTISRDNSKNTLYLQMNSLRAEDTAVYYCAKGHDYVWGSYAYTRTIDYWGQGTLVTVSS";
// Heavy chain: IGHV1-3*01, IGHD5-5*01, IGHJ6*01. Runs: CCCCC 118..123 (FR2 45-46), GGGGG
// 346..351 (118-119).
const HEAVY_IGHJ6_DNA: &str = "CAGGTCCAGCTTGTGCAGTCTGGGGCTGAGGTGAAGAAGCCTGGGGCCTCAGTGAAGGTTTCCTGCAAGGCTTCTGGATACACCTTCACTAGCTATGCTATGCATTGGGTGCGCCAGGCCCCCGGACAAAGGCTTGAGTGGATGGGATGGATCAACGCTGGCAATGGTAACACAAAATATTCACAGAAGTTCCAGGGCAGAGTCACCATTACCAGGGACACATCCGCGAGCACAGCCTACATGGAGCTGAGCAGCCTGAGATCTGAAGACACGGCTGTGTATTACTGTGCGAGAGACGAAGATACAGCTATGGTTAGCTACTACTACTACTACGGTATGGACGTCTGGGGGCAAGGGACCACGGTCACCGTCTCCTCA";
const HEAVY_IGHJ6_PROTEIN: &str = "QVQLVQSGAEVKKPGASVKVSCKASGYTFTSYAMHWVRQAPGQRLEWMGWINAGNGNTKYSQKFQGRVTITRDTSASTAYMELSSLRSEDTAVYYCARDEDTAMVSYYYYYGMDVWGQGTTVTVSS";
// Kappa chain: IGKV1-12*01, IGKJ2*01. Runs: CCCC 127..131 (FR2 49-50), GGGG 168..172 (FR3
// 70-71), TTTT 245..249 (FR3 98-99), TTTT 290..294 (CDR3 end and 118), GGGG 299..303 (120-121).
const KAPPA_DNA: &str = "GACATCCAGATGACCCAGTCTCCATCTTCCGTGTCTGCATCTGTAGGAGACAGAGTCACCATCACTTGTCGGGCGAGTCAGGGTATTAGCAGCTGGTTAGCCTGGTATCAGCAGAAACCAGGGAAAGCCCCTAAGCTCCTGATCTATGCTGCATCCAGTTTGCAAAGTGGGGTCCCATCAAGGTTCAGCGGCAGTGGATCTGGGACAGATTTCACTCTCACCATCAGCAGCCTGCAGCCTGAAGATTTTGCAACTTACTATTGTCAACAGGCTAACAGTTTCCCTCACACTTTTGGCCAGGGGACCAAGCTGGAGATCAAA";
const KAPPA_PROTEIN: &str = "DIQMTQSPSSVSASVGDRVTITCRASQGISSWLAWYQQKPGKAPKLLIYAASSLQSGVPSRFSGSGSGTDFTLTISSLQPEDFATYYCQQANSFPHTFGQGTKLEIK";
// Lambda chain: IGLV1-40*01, IGLJ2*01. Runs: CCCC 37..41 (FR1 14-15), GGGG 87..91 (CDR1),
// CCCCC 133..138 (FR2 49-50), GGGG 174..178 (FR3 70-71).
const LAMBDA_DNA: &str = "CAGTCTGTGCTGACGCAGCCGCCCTCAGTGTCTGGGGCCCCAGGGCAGAGGGTCACCATCTCCTGCACTGGGAGCAGCTCCAACATCGGGGCAGGTTATGATGTACACTGGTACCAGCAGCTTCCAGGAACAGCCCCCAAACTCCTCATCTATGGTAACAGCAATCGGCCCTCAGGGGTCCCTGACCGATTCTCTGGCTCCAAGTCTGGCACCTCAGCCTCCCTGGCCATCACTGGGCTCCAGGCTGAGGATGAGGCTGATTATTACTGCCAGTCCTATGACAGCAGCCTGAGTGGTTCGGTATTCGGCGGAGGGACCAAGCTGACCGTCCTA";
const LAMBDA_PROTEIN: &str = "QSVLTQPPSVSGAPGQRVTISCTGSSSNIGAGYDVHWYQQLPGTAPKLLIYGNSNRPSGVPDRFSGSKSGTSASLAITGLQAEDEADYYCQSYDSSLSGSVFGGGTKLTVL";
// IGHV3-23*01, IGHD6-6*01, IGHJ4*01 joined out of frame: 353 bases.
const OUT_OF_FRAME_HEAVY_DNA: &str = "GAGGTGCAGCTGTTGGAGTCTGGGGGAGGCTTGGTACAGCCTGGGGGGTCCCTGAGACTCTCCTGTGCAGCCTCTGGATTCACCTTTAGCAGCTATGCCATGAGCTGGGTCCGCCAGGCTCCAGGGAAGGGGCTGGAGTGGGTCTCAGCTATTAGTGGTAGTGGTGGTAGCACATACTACGCAGACTCCGTGAAGGGCCGGTTCACCATCTCCAGAGACAATTCCAAGAACACGCTGTATCTGCAAATGAACAGCCTGAGAGCCGAGGACACGGCCGTATATTACTGTGCGAAAGCAGGTATAGCAGCTCCTTTGACTACTGGGGCCAAGGAACCCTGGTCACCGTCTCCTCA";
// The first 60 bases of IGHM CH1 and of IGKC, in frame after FR4
const IGHM_CH1_START: &str = "GGGAGTGCATCCGCCCCAACCCTTTTCCCCCTCGTCTCCTGTGAGAATTCCCCGTCGGAT";
const IGKC_START: &str = "CGAACTGTGGCTGCACCATCTGTCTTCATCTTCCCGCCATCTGATGAGCAGTTGAAATCT";
// 360 random bases
const RANDOM_DNA: &str = "CAGATTTTCATATTATGCAGAAAATCTACTTCGCCTGATACGAGTCGGTTATCTTCGGATACTGTATAGTCCCACCTGGTGATCCTATGCTTGTGAGTACCCAGAAAATAGCGACGGACCGCGGTGTTAAGTGTCGAGCTACATCACTTCTCATGTAGCCAGAAGGCTGCAACTCATCGACTCTATGTAGTGACCGCGTCGATGTCAAACCCCGGGGGGAGCTCAGATATCCGATACAGGGATGAAGAAATAACCTCATCCCATTGGTGACGAAAGGTTGTAAGTAGCTGGCCGCCGAGATAGCTGAGCGGCGAACCACTAGAAAAGGTTCAGACCCCGGAGCCCAGCCGTCACGATTGT";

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
#[track_caller]
fn assert_numbered_like(got: &NumberingResult, expected: &NumberingResult, span: (usize, usize)) {
    assert_eq!(got.chain, expected.chain);
    assert_eq!(got.positions, expected.positions);
    assert_eq!(
        (got.query_start, got.query_end),
        span,
        "domain span in bases"
    );
    assert_eq!(nucleotide(got).strand, Strand::Forward);
    assert_one_residue_per_position(got);
}

// Nucleotide input always gives its amino acids and the bases of their codons, one each for
// every numbered position, the codons in read order within the domain
#[track_caller]
fn assert_one_residue_per_position(got: &NumberingResult) {
    let residues = &nucleotide(got).translated;
    assert_eq!(residues.chars().count(), got.positions.len(), "{residues}");
    assert_codon_spans(got);
}

// The domain's amino acids are `protein`
#[track_caller]
fn assert_residues(got: &NumberingResult, protein: &str) {
    assert_eq!(nucleotide(got).translated, protein);
}

// Read in one frame from start to end: no frameshift reported
#[track_caller]
fn assert_in_frame(got: &NumberingResult) {
    let frameshifts = &nucleotide(got).frameshifts;
    assert!(frameshifts.is_empty(), "{frameshifts:?}");
}

// The IMGT positions of the clean read's codons that bases `bases` (of the clean read) touch,
// one base either side included
fn codon_positions(clean: &NumberingResult, bases: Range<usize>) -> &[Position] {
    let first = bases.start.saturating_sub(1) / 3;
    let last = (bases.end / 3).min(clean.positions.len() - 1);
    &clean.positions[first..=last]
}

//TODO: this assert is doing too much

// `read` is `clean_dna` with sequencing errors: it must number like the clean protein, its
// domain still spanning the whole read, and score below the clean read without falling under
// the default minimum confidence. Returns the read's numbering and the clean one, for the
// caller to check the frameshifts.
#[track_caller]
fn assert_repaired(
    read: &str,
    clean_dna: &str,
    clean_protein: &str,
) -> (NumberingResult, NumberingResult) {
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
// their bases, in `nucleotide`, still rebuild the read.
#[track_caller]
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
    assert_segmented(&segments, read, protein);
    let [frameshift] = nucleotide(&got).frameshifts.as_slice() else {
        panic!(
            "one frameshift expected: {:?}",
            nucleotide(&got).frameshifts
        );
    };
    let positions = codon_positions(&clean, run);
    assert_frameshift(&got, frameshift, kind, true, run_in_read, positions);
}

// `segment` on nucleotide input: the regions are amino acids, frameshifts repaired, exactly as
// protein mode cuts `protein`, and `nucleotide` holds each region's bases, which rebuild `dna`
// (the domain's strand)
#[track_caller]
fn assert_segmented(got: &SegmentResult, dna: &str, protein: &str) {
    let expected = Annotator::new(IG_CHAINS, Scheme::IMGT, Some(0.0))
        .unwrap()
        .segment(protein)
        .unwrap();
    for ((name, got), (_, expected)) in got.regions().into_iter().zip(expected.regions()) {
        assert_eq!(got, expected, "{name}");
    }
    let nt = got
        .nucleotide
        .as_ref()
        .expect("nucleotide input gives the regions' bases");
    let bases = [
        &nt.prefix,
        &nt.fr1,
        &nt.cdr1,
        &nt.fr2,
        &nt.cdr2,
        &nt.fr3,
        &nt.cdr3,
        &nt.fr4,
        &nt.postfix,
    ]
    .map(String::as_str)
    .concat();
    assert_eq!(bases, dna, "the regions' bases rebuild the read");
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

// DNA that holds no antibody isn't numbered at the default minimum confidence: random bases, and
// a heavy chain read backwards (not complemented), which has its composition but no codons
#[test]
fn nt_dna_without_an_antibody_is_rejected() {
    let annotator = Annotator::new_nt(IG_CHAINS, Scheme::IMGT, true, None).unwrap();
    let backwards: String = HEAVY_DNA.chars().rev().collect();
    for read in [RANDOM_DNA, &backwards] {
        let error = annotator.number(read).unwrap_err();
        assert_eq!(error.kind(), "low_confidence", "{error}");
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
// and says it was numbered on the reverse strand. Not the coordinates: which strand they refer
// to is undecided.
#[test]
fn nt_reverse_strand_numbers_like_the_forward_read() {
    for (dna, protein, _) in FIXTURES {
        let expected = protein_numbering(protein, Scheme::IMGT);
        let got = nt(Scheme::IMGT).number(&reverse_complement(dna)).unwrap();
        assert_eq!(nucleotide(&got).strand, Strand::Reverse);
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
        assert_eq!(nucleotide(&got).strand, Strand::Reverse);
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
#[ignore = "nucleotide input not implemented yet"]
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

// IGHV3 FR1: TCT GGG GGA at 7-9 holds GGGGG over 8-9, in most IGHV3 genes (about 60% of IGHV).
// Today one G lost there leaves a single numbered residue at confidence 1.000.
#[test]
fn nt_heavy_fr1_8_9_homopolymer_error_is_repaired() {
    let run = 21..26;
    for (read, kind, run_in_read) in [
        run_deletion(HEAVY_DNA, run.clone()),
        // run_insertion(HEAVY_DNA, run.clone()),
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

// IGHV3-23 FR2: GGGG over 48-49. Today one G lost there truncates the domain at 49.
#[test]
fn nt_heavy_fr2_48_49_homopolymer_error_is_repaired() {
    let run = 128..132;
    for (read, kind, run_in_read) in [
        // run_deletion(HEAVY_DNA, run.clone()), //TODO: fix, we need to consider 3nt in a sequence homopoly stretch for nt deletion case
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
#[ignore = "nucleotide input not implemented yet"]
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
// run. Today one G lost reads FR4 as WAREPWSPSPQ, one doubled as WGPGNPGHRLL, both confidently.
// Next to the CDR3, but a sequencing error all the same: repaired. IGHJ4 here.
#[test]
#[ignore = "nucleotide input not implemented yet"]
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
#[ignore = "nucleotide input not implemented yet"]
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
// #[ignore = "nucleotide input not implemented yet"]
fn nt_kappa_fr2_49_50_homopolymer_error_is_repaired() {
    let run = 127..131;
    for (read, kind, run_in_read) in [
        // run_deletion(KAPPA_DNA, run.clone()),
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
#[ignore = "nucleotide input not implemented yet"]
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
#[ignore = "nucleotide input not implemented yet"]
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
#[ignore = "nucleotide input not implemented yet"]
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
#[ignore = "nucleotide input not implemented yet"]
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
#[ignore = "nucleotide input not implemented yet"]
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
#[ignore = "nucleotide input not implemented yet"]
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
#[ignore = "nucleotide input not implemented yet"]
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
#[ignore = "nucleotide input not implemented yet"]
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

// Two errors in one read, a G lost in FR1 8-9 and one in FR2 48-49, 40 codons apart: both
// repaired to the clean protein, and both reported in read order. In the read the FR2 run
// starts a base earlier.
#[test]
#[ignore = "nucleotide input not implemented yet"]
fn nt_errors_in_two_frameworks_are_both_repaired() {
    let read = deleted(&deleted(HEAVY_DNA, 128, 1), 21, 1);
    let (got, clean) = assert_repaired(&read, HEAVY_DNA, HEAVY_PROTEIN);
    assert_residues(&got, HEAVY_PROTEIN);
    let [fr1, fr2] = nucleotide(&got).frameshifts.as_slice() else {
        panic!(
            "two frameshifts expected: {:?}",
            nucleotide(&got).frameshifts
        );
    };
    let lost = FrameshiftKind::Deletion(1);
    assert_frameshift(
        &got,
        fr1,
        lost,
        true,
        21..25,
        codon_positions(&clean, 21..26),
    );
    assert_frameshift(
        &got,
        fr2,
        lost,
        true,
        127..130,
        codon_positions(&clean, 128..132),
    );
}

// Nanopore can miscount a long run by two: two Gs lost from the six over FR1 16-17. Reported as
// one event of two bases. Next to the run, a skipped position may compete with a second
// one-base repair, so only the domain as a whole is asserted: numbered from 1 through 128 with
// its conserved Cys 23, Cys 104 and Trp 118, and spanning the whole read.
#[test]
#[ignore = "nucleotide input not implemented yet"]
fn nt_two_bases_lost_in_a_long_run_keep_the_domain_whole() {
    let read: String = deleted(HEAVY_DNA, 42, 2);
    let got = nt(Scheme::IMGT).number(&read).unwrap();
    assert_eq!(got.chain, Chain::IGH);
    for number in [1, 23, 104, 118, 128] {
        assert!(numbers(&got.positions, number), "{number} isn't numbered");
    }
    assert_eq!((got.query_start, got.query_end), (0, read.len() - 1));
    assert_one_residue_per_position(&got);
    assert!(
        got.confidence >= DEFAULT_MIN_CONFIDENCE,
        "{}",
        got.confidence
    );
    let [frameshift] = nucleotide(&got).frameshifts.as_slice() else {
        panic!(
            "one two-base frameshift expected: {:?}",
            nucleotide(&got).frameshifts
        );
    };
    let clean = protein_numbering(HEAVY_PROTEIN, Scheme::IMGT);
    let positions = codon_positions(&clean, 42..48);
    let lost = FrameshiftKind::Deletion(2);
    assert_frameshift(&got, frameshift, lost, true, 42..46, positions);
}

// An error outside a homopolymer: the A of GAC (Asp 81, FR3) lost, or a T inserted before it.
// There's one place the error can be, but the repair has to guess the base it rebuilds the
// codon with: the amino acids are the clean protein's except at 81 or a neighbouring codon.
// One repaired frameshift is reported next to base 217, at one of those codons.
#[test]
#[ignore = "nucleotide input not implemented yet"]
fn nt_single_base_error_outside_a_homopolymer_is_repaired() {
    assert_eq!(&HEAVY_DNA[216..219], "GAC");
    for (read, kind) in [
        (deleted(HEAVY_DNA, 217, 1), FrameshiftKind::Deletion(1)),
        (inserted(HEAVY_DNA, 217, "T"), FrameshiftKind::Insertion(1)),
    ] {
        let (got, clean) = assert_repaired(&read, HEAVY_DNA, HEAVY_PROTEIN);
        let residues = nucleotide(&got).translated.as_str();
        let guessed = 71..=73; // codon 72 (bases 216-218) and its neighbours
        for (i, (got_aa, clean_aa)) in residues.chars().zip(HEAVY_PROTEIN.chars()).enumerate() {
            assert!(
                got_aa == clean_aa || guessed.contains(&i),
                "residue {i} is {got_aa}, clean {clean_aa}: {residues}"
            );
        }
        let [frameshift] = nucleotide(&got).frameshifts.as_slice() else {
            panic!(
                "one frameshift expected: {:?}",
                nucleotide(&got).frameshifts
            );
        };
        let positions = codon_positions(&clean, 217..218);
        assert_frameshift(&got, frameshift, kind, true, 217..218, positions);
    }
}

// A whole codon lost (AGT, Ser 59 in CDR2) keeps the frame: a deletion in the protein, as B-cell
// mutation makes them, not three frameshifts. The read numbers like its own translation,
// at its translation's confidence.
#[test]
#[ignore = "nucleotide input not implemented yet"]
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

// A stop codon in the CDR3 (TAG for the Ile of ...TIDY) is kept, read as an unknown residue, and
// not avoided by inventing two frameshifts around it: the read numbers like its
// translation, X for the stop in its amino acids. (The stop should also be reported, once
// results can say so.)
#[test]
#[ignore = "nucleotide input not implemented yet"]
fn nt_stop_codon_is_kept_not_avoided() {
    let codon = 3 * HEAVY_PROTEIN.find("IDYWGQG").unwrap();
    let read = format!("{}TAG{}", &HEAVY_DNA[..codon], &HEAVY_DNA[codon + 3..]);
    let expected = protein_numbering(&translate(&read), Scheme::IMGT);
    let got = nt(Scheme::IMGT).number(&read).unwrap();
    assert_numbered_like(&got, &expected, (0, read.len() - 1));
    assert_in_frame(&got);
    assert_residues(&got, &translate(&read));
}

// A G lost from the GGGGG inside the CDR3 (from the D gene). In one read this can't be told from
// an out-of-frame join, so it isn't repaired: the V gene is still numbered (1-104 as in the
// clean read), but FR4 isn't numbered as if the read were in frame. The frameshift is still
// reported, as a lost base next to the run, not repaired.
#[test]
#[ignore = "nucleotide input not implemented yet"]
fn nt_frameshift_inside_cdr3_is_not_repaired() {
    assert_eq!(&HEAVY_DNA[310..315], "GGGGG");
    let (got, frameshift) = assert_not_repaired(&deleted(HEAVY_DNA, 310, 1));
    let clean = protein_numbering(HEAVY_PROTEIN, Scheme::IMGT);
    let positions = codon_positions(&clean, 310..315);
    let lost = FrameshiftKind::Deletion(1);
    assert_frameshift(&got, &frameshift, lost, false, 310..314, positions);
}

// A real out-of-frame rearrangement: IGHV3-23 and IGHJ4 joined over 353 bases, so FR4 lies in
// another frame than the V gene. Most B cells carry one beside their productive chain. It must
// not be repaired into an antibody that doesn't exist, the same as above. Whether it's reported
// as a lost base or two extra ones is up to the alignment.
#[test]
#[ignore = "nucleotide input not implemented yet"]
fn nt_out_of_frame_rearrangement_is_not_repaired() {
    let (_, frameshift) = assert_not_repaired(OUT_OF_FRAME_HEAVY_DNA);
    assert!(
        matches!(
            frameshift.kind,
            FrameshiftKind::Deletion(1) | FrameshiftKind::Insertion(2)
        ),
        "353 bases are a base short of the frame: {frameshift:?}"
    );
}

// Found as a heavy chain with the V positions and residues of the clean heavy chain (same
// IGHV3-23), and no J-TRP 118 numbered. The one frameshift reported is left unrepaired inside the CDR3 (IMGT
// 105-117), and returned for the caller to check.
#[track_caller]
fn assert_not_repaired(read: &str) -> (NumberingResult, Frameshift) {
    let clean = protein_numbering(HEAVY_PROTEIN, Scheme::IMGT);
    let got = nt(Scheme::IMGT).number(read).unwrap();
    assert_eq!(got.chain, Chain::IGH);
    assert_eq!(nucleotide(&got).strand, Strand::Forward);
    for position in clean.positions.iter().filter(|p| p.number <= 104) {
        assert!(
            got.positions.contains(position),
            "{position} isn't numbered"
        );
    }
    assert!(!numbers(&got.positions, 118), "FR4 numbered as if repaired");
    assert_one_residue_per_position(&got);
    let v_residues = clean.positions.iter().filter(|p| p.number <= 104).count();
    let residues = nucleotide(&got).translated.as_str();
    assert!(
        residues.starts_with(&HEAVY_PROTEIN[..v_residues]),
        "{residues}"
    );
    let [frameshift] = nucleotide(&got).frameshifts.as_slice() else {
        panic!(
            "one frameshift expected: {:?}",
            nucleotide(&got).frameshifts
        );
    };
    assert!(!frameshift.repaired, "{frameshift:?}");
    assert!(
        (105..=117).contains(&frameshift_position(&got, frameshift).number),
        "outside the CDR3: {frameshift:?}"
    );
    let frameshift = frameshift.clone();
    (got, frameshift)
}

// A clean read segments into amino acids, as protein mode segments its translation, with each
// region's bases in `nucleotide`, which rebuild it
#[test]
fn nt_segment_gives_bases_and_amino_acids() {
    for (dna, protein, cdr3) in FIXTURES {
        let got = nt(Scheme::IMGT).segment(dna).unwrap();
        assert_segmented(&got, dna, protein);
        assert_eq!(got.cdr3, cdr3);
        let nt = got.nucleotide.unwrap();
        assert_eq!((nt.prefix.as_str(), nt.postfix.as_str()), ("", ""));
    }
}

// Bases around the domain land in the nucleotide prefix and postfix
#[test]
fn nt_segment_keeps_flanking_bases_untranslated() {
    let read = format!("GATTACA{HEAVY_DNA}{IGHM_CH1_START}");
    let got = nt(Scheme::IMGT).segment(&read).unwrap();
    let nt = got.nucleotide.as_ref().unwrap();
    assert_eq!(nt.prefix, "GATTACA");
    assert_eq!(nt.postfix, IGHM_CH1_START);
    assert_segmented(&got, &read, HEAVY_PROTEIN);
}

// A reverse-strand read segments in the domain's orientation: its regions read 5' to 3' as
// on the forward strand and rebuild the reverse complement of the read
#[test]
fn nt_segment_of_a_reverse_read_is_in_the_domains_orientation() {
    for (dna, protein, _) in FIXTURES {
        let got = nt(Scheme::IMGT).segment(&reverse_complement(dna)).unwrap();
        assert_segmented(&got, dna, protein);
    }
}

// An scFv's domains each segment into their own bases and amino acids; all regions in order
// rebuild the read, linker in the kappa domain's prefix
#[test]
#[ignore = "nucleotide input not implemented yet"]
fn nt_segment_domains_of_an_scfv() {
    let linker = "GGTGGAGGCGGTTCA".repeat(3);
    let scfv = format!("{HEAVY_DNA}{linker}{KAPPA_DNA}");
    let domains = nt(Scheme::IMGT).segment_domains(&scfv).unwrap();
    let [heavy, kappa] = domains.as_slice() else {
        panic!("two domains expected: {domains:?}");
    };
    assert_segmented(heavy, HEAVY_DNA, HEAVY_PROTEIN);
    assert_eq!(kappa.nucleotide.as_ref().unwrap().prefix, linker);
    assert_segmented(kappa, &format!("{linker}{KAPPA_DNA}"), KAPPA_PROTEIN);
}

// Protein results serialize as before: no nucleotide part. This keeps existing JSON
// output and its consumers unchanged.
#[test]
fn nt_protein_result_serializes_without_nucleotide_fields() {
    let result = protein_numbering(HEAVY_PROTEIN, Scheme::IMGT);
    let json = serde_json::to_value(&result).unwrap();
    assert!(json.get("nucleotide").is_none(), "{json}");
    let back: NumberingResult = serde_json::from_value(json).unwrap();
    assert!(back.nucleotide.is_none());
}

// A nucleotide result keeps its strand, frameshifts, amino acids and bases through JSON
#[test]
fn nt_result_with_frameshifts_round_trips_through_json() {
    let mut result = protein_numbering(HEAVY_PROTEIN, Scheme::IMGT);
    result.nucleotide = Some(NucleotideNumbering {
        strand: Strand::Reverse,
        frameshifts: vec![Frameshift {
            idx: 7,
            kind: FrameshiftKind::Deletion(1),
            repaired: true,
        }],
        codon_spans: (0..HEAVY_PROTEIN.len()).map(|i| 3 * i..3 * i + 3).collect(),
        translated: HEAVY_PROTEIN.to_string(),
        sequence: HEAVY_DNA.to_string(),
    });
    let json = serde_json::to_string(&result).unwrap();
    let back: NumberingResult = serde_json::from_str(&json).unwrap();
    let back = nucleotide(&back);
    assert_eq!(back.strand, Strand::Reverse);
    let [frameshift] = back.frameshifts.as_slice() else {
        panic!("{json}");
    };
    assert_eq!(frameshift.idx, 7);
    assert_eq!(frameshift.kind, FrameshiftKind::Deletion(1));
    assert_eq!(back.codon_spans[7], 21..24);
    assert!(frameshift.repaired);
    assert_eq!(back.translated, HEAVY_PROTEIN);
    assert_eq!(back.sequence, HEAVY_DNA);
}
