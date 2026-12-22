# Rust

The `immunum` crate is the core every other interface wraps. Add it with `cargo add immunum`
([Getting started](../getting-started.md#rust)); the full API reference is on
[docs.rs/immunum](https://docs.rs/immunum).

## Features

| Feature | Default | What it adds |
|---|---|---|
| `cli` | yes | The `immunum` command-line tool (`immunum::cli`) and its `clap` dependency |
| `python`, `polars`, `wasm` | no | The Python, Polars and WebAssembly bindings; used to build those packages |
| `dev-tools` | no | The validation tools in `src/bin`, run from a checkout |

As a library dependency, leave out the CLI: `cargo add immunum --no-default-features`.

## Numbering and segmentation

```rust
use immunum::{Annotator, Chain, Scheme};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    // Chains to consider, the scheme, and the minimum confidence (None: 0.5)
    let annotator = Annotator::new(&[Chain::IGH, Chain::IGK, Chain::IGL], Scheme::IMGT, None)?;
    // Or from names as a user writes them, groups included
    let same = Annotator::from_names(["ig"], "imgt", None)?;

    let sequence = "QVQLVQSGAEVKRPGSSVTVSCKASGGSFSTYALSWVRQAPGRGLEWMGGVIPLLTITNYAPRFQGRITITADRSTSTAYLELNSLRPEDTAVYYCAREGTTGKPIGAFAHWGQGTLVTVSS";

    let result = annotator.number(sequence)?;
    println!("{} {:.2}", result.chain, result.confidence); // H 0.78
    for (position, residue) in result.residues(sequence)? {
        println!("{position} {residue}"); // 1 Q, 2 V, ... 111A K, ...
    }

    let segments = same.segment(sequence)?;
    println!("{}", segments.cdr3); // AREGTTGKPIGAFAH
    for (name, residues) in segments.regions() {
        println!("{name}: {residues}"); // prefix, fr1, cdr1, ... fr4, postfix in sequence order
    }
    Ok(())
}
```

`NumberingResult::segment(sequence)` splits a numbering you already have into regions without
aligning again.

## Multiple domains

`number_domains` and `segment_domains` return one result per variable domain, in sequence order,
such as both domains of an scFv. `domains` returns the found domains themselves; `Domain::number`
numbers one under any scheme from the alignment that found it, without aligning again:

```rust
use immunum::{Annotator, Scheme};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let heavy = "QVQLVQSGAEVKRPGSSVTVSCKASGGSFSTYALSWVRQAPGRGLEWMGGVIPLLTITNYAPRFQGRITITADRSTSTAYLELNSLRPEDTAVYYCAREGTTGKPIGAFAHWGQGTLVTVSS";
    let kappa = "DIQMTQSPSSLSASVGDRVTITCRASQDVNTAVAWYQQKPGKAPKLLIYSASFLYSGVPSRFSGSRSGTDFTLTISSLQPEDFATYYCQQHYTTPPTFGQGTKVEIK";
    let scfv = format!("{heavy}GGGGSGGGGSGGGGS{kappa}");

    let annotator = Annotator::from_names(["ig"], "imgt", None)?;
    for domain in annotator.domains(&scfv)? {
        let kabat = domain.number(Scheme::Kabat)?;
        println!("{} at {}..={}", domain.chain(), domain.query_start(), domain.query_end());
        println!("Kabat CDR3: {}", kabat.segment(&scfv)?.cdr3);
    }
    Ok(())
}
```

How domains are found, and how the residues between them are assigned, is in
[Multiple domains](../concepts.md#multiple-domains).

## Nucleotide sequences (experimental)

`immunum::nucleotide::Annotator` numbers DNA or RNA reads directly, with the same chains, scheme and
minimum confidence. It aligns a read codon by codon, both as given and as its reverse complement, and
repairs frameshifts as it aligns, so a read with a lost or extra base gets the positions its protein
would get. Its `NumberingResult` has public fields: each position's amino acid in `translated`
(`residues()` pairs them), its codon's bases in `codon_spans`, every repair in `frameshifts`, the
`strand` the domain was read on, and `is_productive`. `segment` returns each region's bases, its
amino acids and the strand:

```rust
use immunum::nucleotide::{Annotator, FrameshiftKind, Strand};
use immunum::{Chain, Scheme};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    // Chains, scheme, repair frameshifts, also try the reverse complement, minimum confidence
    let annotator = Annotator::new(
        &[Chain::IGH, Chain::IGK, Chain::IGL],
        Scheme::IMGT,
        true,
        true,
        None,
    )?;

    // IGHV3-23, IGHD3-16 and IGHJ4: codon 1 through FR4
    let read = "GAGGTGCAGCTGTTGGAGTCTGGGGGAGGCTTGGTACAGCCTGGGGGGTCCCTGAGACTCTCCTGTGCAGCCTCTGGATTCACCTTTAGCAGCTATGCCATGAGCTGGGTCCGCCAGGCTCCAGGGAAGGGGCTGGAGTGGGTCTCAGCTATTAGTGGTAGTGGTGGTAGCACATACTACGCAGACTCCGTGAAGGGCCGGTTCACCATCTCCAGAGACAATTCCAAGAACACGCTGTATCTGCAAATGAACAGCCTGAGAGCCGAGGACACGGCCGTATATTACTGTGCGAAAGGGCATGATTACGTTTGGGGGAGTTATGCTTATACCAGGACAATTGACTACTGGGGCCAAGGAACCCTGGTCACCGTCTCCTCA";

    let result = annotator.number(read)?;
    println!("{} {:?} {}", result.chain, result.strand, result.is_productive); // H Forward true
    for ((position, residue), codon) in result.residues().zip(&result.codon_spans) {
        println!("{position} {residue} {}", &read[codon.clone()]); // 1 E GAG, 2 V GTG, ...
    }

    // One base lost in FR3: the codon at position 81 has two bases, and the frame continues after it
    let damaged = format!("{}{}", &read[..217], &read[218..]);
    let result = annotator.number(&damaged)?;
    let frameshift = &result.frameshifts[0];
    println!("{} {:?}", result.positions[frameshift.idx], frameshift.kind); // 81 Deletion(1)
    assert_eq!(frameshift.kind, FrameshiftKind::Deletion(1));
    assert!(!result.is_productive);

    // Each region's bases and amino acids, and the strand the bases are on
    let (bases, amino_acids, strand) = annotator.segment(read)?;
    println!("{} {}", bases.cdr3, amino_acids.cdr3); // GCGAAAGGG... AKGHDYVWGSYAYTRTIDY
    assert_eq!(strand, Strand::Forward);
    assert_eq!(amino_acids.cdr3, "AKGHDYVWGSYAYTRTIDY");
    Ok(())
}
```

The codon spans, `query_start` and `query_end` are indexes into the read on `strand`: on
`Strand::Reverse`, into its reverse complement. The two bools of `Annotator::new` are
`repair_frameshifts` (false: every codon is three bases) and `reverse_complement` (false: only the
read as given is aligned). Without frameshift repair, frameshifts aren't detected either: a read with
a lost or extra base is numbered in the frame that aligns best, the codons after the error are read
in the wrong frame, `frameshifts` stays empty, and `is_productive` comes only from stop codons in that
frame. `number_domains`, `segment_domains` and `domains` work as in protein
mode, with every domain on one strand. A read must be 90 to 30,000 bases of A, C, G, T, U and N, upper
or lower case.

## Sharing an annotator

`Annotator` (and `nucleotide::Annotator`) is `Send`, `Sync` and `Clone`, so one can be shared between threads (for example behind
an `Arc`, or by reference in `std::thread::scope` or rayon). It also implements serde's
`Serialize` and `Deserialize`.

## Errors

`Annotator::new` and `from_names` return `immunum::Error`; numbering one sequence returns
`immunum::SequenceError`. Both have `kind()`, the code every other interface reports. See
[Errors](errors.md#rust).
