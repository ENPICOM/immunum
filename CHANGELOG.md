# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Highlights
- **Nucleotide input (experimental):** DNA and RNA reads are numbered and segmented directly in
  every interface: `--nucleotide` on the CLI, `NucleotideAnnotator` in Python and JavaScript, four
  `*_nucleotide` Polars expressions and `immunum::nucleotide` in Rust. A read is translated as it
  is aligned, on either strand, and a frameshift from a lost or extra base is repaired and
  reported, so the read gets the positions its protein would get.

### Added
- Nucleotide input (experimental). A read is aligned codon by codon, both as given and as its
  reverse complement, and each result says which `strand` (`forward` or `reverse`) its domain was
  read on; `query_start`, `query_end` and the codon spans index the read on that strand. Every
  domain of a read is on the same strand. Each result has the fields of an amino acid result,
  plus `codon_spans` (each position's bases), `translated` (the domain's amino acids) and
  `is_productive` (false when the domain has a repaired frameshift or a stop codon).
- Frameshift repair: where the read lost or gained one or two bases, a codon spans 1, 2, 4 or 5
  bases and the frame continues after it. Each repair is reported in `frameshifts` with its
  position, its kind (`insertion` or `deletion`), its length in bases, and `imputed`: true when its
  amino acid is a best guess rather than `X`. Repairs are preferred where germlines have runs of
  identical bases, where sequencers most often lose or double a base, and each repair lowers the
  confidence.
- `segment` on a read gives each region twice, as bases and as amino acids, plus the strand. The
  bases join back into the read on that strand; only they have a `prefix` and `postfix`, since the
  bases around a domain aren't translated.
- Two switches, both on by default: frameshift repair (`--no-repair` turns it off; every codon is
  then three bases and frameshifts aren't detected) and aligning the reverse complement
  (`--forward-only` turns it off).
- A read must be 90 to 30,000 bases of A, C, G, T, U and N, in either case; a codon holding N
  translates to `X`. Other IUPAC ambiguity codes make it `invalid_sequence`. A domain of fewer than
  30 residues (codons) is `domain_too_short` from every method, not only the `*_domains` ones.
- CLI: `--nucleotide` (`-n`) on `number` and `segment`, with `--no-repair` and `--forward-only`
  (exit status 2 without `--nucleotide`). `number` TSV adds `codon_start`, `codon_end`,
  `frameshift`, `strand` and `is_productive` after `residue`, so the first six columns are
  unchanged; `segment` TSV has the regions' bases, then their amino acids as `fr1_aa` … `fr4_aa`,
  then `strand`. JSON and JSONL records carry the same fields as Python results.
- Python: `NucleotideAnnotator` with `number`, `number_domains`, `segment` and `segment_domains`,
  and its `NucleotideNumberingResult` and `Frameshift`. Like `Annotator`, it is thread-safe and
  picklable.
- Polars: `number_nucleotide`, `number_domains_nucleotide`, `segment_nucleotide` and
  `segment_domains_nucleotide`, which take `chains`, `scheme`, `min_confidence`,
  `repair_frameshifts` and `reverse_complement`, or a prebuilt `NucleotideAnnotator` as
  `annotator=`.
- JavaScript: `NucleotideAnnotator`, with `repairFrameshifts` and `reverseComplement` as its
  fourth and fifth constructor arguments, and its TypeScript declarations.
- Rust: the `immunum::nucleotide` module: `Annotator` (`number`, `segment`, `number_domains`,
  `segment_domains`, `domains`), `NumberingResult`, `Domain`, `Frameshift`, `FrameshiftKind` and
  `Strand`. `io` gains `NucleotideNumberedRecord`, `NucleotideSegmentedRecord` and the
  `OutputFormat::write_nucleotide_*` writers the CLI uses.
- The consensus CSVs have a `homopolymer_run_freq` column, how often a germline has a run of 4 or
  more identical bases at each position, from the IMGT/GENE-DB nucleotide sequences of the same
  alleles; `scripts/generate_consensus.py` downloads those too. Amino acid scoring doesn't use it.
- `NOTICE` names the studies and licences (CC BY 4.0, through OAS and ENA) of the real antibody
  reads in the nucleotide tests. The published crate includes the tests' source, so it carries
  `NOTICE` too.

### Changed
- The `domain_too_short` message names its unit: `domain length 28 residues is below minimum 30
  residues` instead of `domain length 28 is below minimum 30`, in every interface. Match on
  `error_kind`, which is unchanged.
- Rust: the amino acid modules moved into `immunum::protein`. They are still re-exported as
  `immunum::annotator`, `immunum::alignment` and `immunum::scoring`, so existing paths keep
  working. `SegmentResult` is defined in `immunum::types` and re-exported from `annotator`.

### Fixed
- Documentation: the confidence examples on the Concepts page were out of date. Its heavy chain
  numbers at 0.781, not 0.779, and an `X` at IMGT position 6 lowers that to 0.765, not from 0.773
  to 0.756.

## [2.1.1] - 2026-12-14

### Fixed
- `immunum.polars.number` and `number_domains` use less memory. They no longer hold two strings per
  residue while a batch is numbered, so 100,000 sequences now peak at about 0.5 GB instead of 1.2 GB.
  What's left is mostly the output itself, about 4 KB per sequence; the Polars guide explains it.

### Changed
- Documentation: the Python guide shows a process pool, which numbers about 60,000 heavy chains a
  second with 10 workers, instead of a thread pool, which is no faster than one thread. The guides
  now recommend Polars for data that's already in a DataFrame or a Parquet or CSV file, rather than
  for every large batch. The Polars guide explains how a Parquet file's row groups affect memory
  when streaming `number`.

## [2.1.0] - 2026-11-07

### Added
- Documentation: a Getting started page (install for every interface, supported Python versions and
  wheel platforms, and which interface to use), a Concepts and FAQ page (chains and their aliases and
  groups, how the schemes' regions differ, what confidence measures and how to pick
  `min_confidence`, prefix and postfix, the domain search and input rules), guides for the command
  line (input formats, every TSV column and JSON field, how `--all-domains` shifts the columns, exit
  statuses), JavaScript and Rust, one Errors page for every interface, the TypeScript declarations
  as the JavaScript API reference, the per-scheme accuracy from `BENCHMARKS.toml` on the benchmarks
  page, and Citation and Contributing pages.
- `CITATION.cff`, so GitHub offers "Cite this repository", and `CONTRIBUTING.md` with the
  development setup and project layout that were in the README.
- The documentation's demo accepts pasted FASTA, re-numbers when a setting changes, runs on
  Ctrl/Cmd+Enter, copies and downloads results as TSV or JSON, makes a shareable link, compares the
  schemes' regions per domain, explains how to read the result, fits a phone screen and shows
  keyboard focus on its chain and scheme buttons.

### Changed
- The consensus sequences behind the scoring matrices are built from IMGT/GENE-DB germlines (release
  202641-7, CC BY 4.0) instead of RepSeqIO germlines numbered with AntPack. V genes keep IMGT's own
  gapping, the CDR3 of each V-J germline is placed by the IMGT rule, and the antibody germlines come from
  human, mouse, rat, rabbit, rhesus, pig and cow, plus alpaca for IGH; TCR germlines from human and mouse.
  `uv run --no-sync python -m scripts.generate_consensus` downloads the data and regenerates the files;
  `resources/consensus/README.md` describes the method and the IMGT publications to cite, and
  `resources/consensus/germlines.tsv` lists the alleles used.
- Alignment confidence values shift slightly for the same input, since the scoring matrices changed; for
  example IMGT 113 of IGL now counts towards the confidence score.
- TRD numbers the TRDV genes with IMGT's gapping: human TRDV1 has the CDR2-IMGT QGS (56, 57, 65) and
  residues at 69-72, as in IMGT's allele alignment of TRDV1 and the IMGT region boundaries IgBLAST ships.
  The TRD validation fixture (`fixtures/validation/tcr_D_imgt.csv`, all TRDV1) followed ANARCI, with the
  CDR2 at 56-59 and 63-65 and nothing at 69-73; its positions 56-74 now follow IMGT. Across the other
  chains and schemes, `BENCHMARKS.toml` moves by at most 0.27 percentage points of perfect sequences.
- The insertion penalty at the CDR centers (IMGT 32/33, 60/61, 111/112) is -1.9 instead of -2.0, which
  the IMGT-derived consensus needs to keep numbering bovine ultralong CDR3s (PDB 4k3e) through FR4.
- The README is a quickstart for each interface; the details moved to the documentation site, where
  each topic now lives on one page. The site has a description for link previews, "edit this page"
  links, and no previous/next links on the Demo, Benchmarks and Contributing tabs, where they led
  to other tabs' pages.
- The crate's `documentation` link points to docs.rs.
- Development needs Python 3.11 or newer (the package still supports 3.10): the `dev` and
  `benchmark` groups require it, so the lock only holds a filelock release with the fixes for its
  security advisories. CI runs the full checks on 3.11 and the test suite on 3.10.

### Removed
- `scripts/generate_vj_combinations.py` and `scripts/utils.py`, the RepSeqIO/AntPack consensus pipeline.

### Fixed
- Documentation: the Polars page's examples ran nothing but the error example; it now has a
  runnable example with its real output. The Polars advice to find successes by a null `error`
  counted null sequences as successes. The benchmarks page names the versions of the tools it
  compares and says how each plot's error bars are computed.
- IMGT: an antibody whose CDR2 has the conserved Ile 56 mutated got a gap at FR2 54 and an extra
  CDR2 residue. A mouse IGHV2 VH with G54V and Ile 56 to Asn numbered its CDR2 as `VNWAGGST` instead
  of `NWAGGST`. A gap anywhere in antibody FR2 now costs at least as much as one at a conserved
  position.
- A kappa chain with an extra FR1 residue was numbered from its second residue: the first went into
  the prefix and FR1 shifted by one. An insertion in FR1 now costs -40 instead of -50, so residue 1
  is numbered and the extra residue becomes an insertion.
- The alignment keeps the J motif that opens FR4: Trp or Phe at IMGT 118 and Gly at 121. A His
  tag after a short FR4 was numbered as FR4, with the domain's own FR4 in CDR3, and a VHH with a long
  CDR3 followed by a linker and a constant region stopped at IMGT 105, without its CDR3 and FR4.
  The lambda chain in the test suite had its J region in CDR3 and the constant region's `GQPKA` in
  FR4; it now has `FGGGTQLTV` as FR4 and `GQPKA` in the postfix. Matching the motif residues scores
  8 points more each, and trailing residues are clipped when that scores 42 points higher instead of
  50. Confidence rises slightly for chains that match the motif.

## [2.0.0] - 2026-10-12

### Highlights
- **Multiple domains per sequence:** `number_domains` and `segment_domains` in every interface, and
  `--all-domains` on the CLI, number and segment each variable domain, such as both domains of an scFv.
- **CLI:** a new `immunum segment` command, and the CLI now ships with the Python package, so
  `uvx immunum` or `pip install immunum` gets it without Rust.
- **Machine-readable errors:** every failed result carries an `error_kind`, and setup mistakes raise
  `immunum.Error` (Python) or an `Error` with a `kind` (JavaScript).
- **Polars:** results have the same fields as Python's, and every expression accepts a prebuilt
  `Annotator`.
- **Python:** wheels for Windows x64 and Intel macOS, support for Python 3.14 and 3.15, an
  `immunum[polars]` extra, and an `Annotator` that can be shared across threads.
- **Docs:** the demo page numbers every domain in a sequence, and a new "Upgrading to 2.0" guide covers
  the breaking changes.

### Fixed
- Polars: `number`, `segment`, `numbering_method` and `segmentation_method` paired the numbering with the
  sequence from its first residue instead of from `query_start`, so every residue after a leader or other
  leading flank was shifted by the length of that flank (#53).
- `segment` dropped the residues the aligner leaves out before and after the domain instead of putting
  them in `prefix` and `postfix`, in Rust, Python, Polars and JavaScript. The regions now always join
  back into the input sequence, as documented (#58).
- Python: an `Annotator` used from a thread other than the one that created it raised a `PanicException`
  ("unsendable, but sent to another thread"). It can now be shared across threads.
- The documentation's web tool upper-cased the sequence before numbering it, so it showed residues the
  user hadn't entered; it now numbers the sequence as given, like every other interface. It still drops
  whitespace from the text box, so a wrapped or spaced sequence can be pasted.
- CLI: an argument that wasn't an existing file was read as a sequence, so a mistyped file name gave one
  invalid-sequence record and exit status 0. An argument is now read as a sequence only when it is all
  letters; otherwise a missing file is an error (exit status 1).
- CLI: the `--min-confidence` help said sequences below it are skipped; they get an error record.
- Python: unpickling a corrupt `Annotator` raised `PanicException`; it raises `ValueError`.
- CLI: when the reader of its output stopped early, as in `immunum number seqs.fasta | head`, the
  command printed `error: write error: Broken pipe` and exited 1. It now stops quietly with status 0.
- Python wheels: `rand` 0.9.5 and `xxhash-rust` 0.8.19, which Polars compiles in, fix two
  low-severity advisories. CI tests against Polars 2.0, which `immunum[polars]` installs; the lockfile
  had the yanked Polars 1.39.2.
- `cargo install immunum` also installed the developer tools `benchmark` and `debug-validation`,
  which only work in a checkout of the repository. They now need the new `dev-tools` feature
  (`cargo run --features dev-tools --bin benchmark`), so only `immunum` is installed, and the `cli`
  feature no longer pulls in `chrono` and `toml`. The README says how to install the CLI.
- The comparison benchmark (`task benchmark`, `task benchmark-accuracy`) read the Polars `positions`
  and `residues` fields this release replaces, so it failed; it reads `numbering`.
- Documentation: corrected statements that no longer held, such as the Rust install line (`"1.3"`),
  the npm package working in browsers (it is built for Node.js), every scheme placing CDRs
  differently on heavy and light chains (only Kabat, Chothia and Martin do), and what makes a
  sequence `invalid_sequence`. The Python API reference renders return values as one entry, no
  longer lists private members, and describes every result field.
- Documentation site: a missing page showed the storage bucket's raw error instead of the site's 404
  page; the license badge and the contents links to the JavaScript and Rust sections went nowhere;
  and wasm-pack's copy of the README was published as a duplicate "Index" page. `task docs-build`,
  run by `task ci`, now fails on broken links.
- The docs are published by their own workflow, which the release runs and which can be run by hand
  for a release tag, so a docs fix no longer needs a new version. The release publishes them after
  the packages.

### Added
- Rust: `Annotator::domains(sequence)` finds every variable domain in a sequence, ordered by position.
  It keeps the best alignment's domain, then searches the residues before and after it the same way, each
  on its own, until a part is shorter than `MIN_SEQUENCE_LENGTH` or aligns with too little confidence.
  Each domain numbers like `Annotator::number` on the residues it was found in, so a domain missing its
  N-terminal residues after another domain is found as it would be at the start of a sequence. A domain
  shorter than `MIN_SEQUENCE_LENGTH` is not reported, but the residues around it are still searched.
- Rust: `Domain::number(scheme)` numbers a found domain under any scheme from the alignment that found it,
  without aligning again. The first domain of a single-domain sequence numbers exactly like
  `Annotator::number`, including AHo's light-chain position 149. A `Domain`'s span, chain and confidence
  are read through methods (`query_start()`, `chain()`, ...), so they can't drift from its alignment.
- Every interface numbers and segments every variable domain in a sequence, such as both domains of an
  scFv: `number_domains` and `segment_domains` in Rust (`Annotator`), Python (`Annotator`) and Polars,
  `numberDomains` and `segmentDomains` in JavaScript, and `--all-domains` on the CLI's `number` and
  `segment`. Each domain's result is what `number` or `segment` returns for that domain, in sequence
  order. The list is never empty: a sequence without a domain or an invalid one gives a single result
  with `error` set, as `number` and `segment` do, and the CLI writes one error record for it.
- `segment_domains` puts every residue in exactly one domain's regions: a domain's `prefix` holds the
  residues since the previous domain (or the start of the sequence), and only the last domain has the
  residues after it as its `postfix`, so all domains' regions in order rebuild the sequence.
- CLI: `immunum segment` splits sequences into FR/CDR regions, one record per sequence (or per domain
  with `--all-domains`) with a column or field per region. It takes the same options as `number`. With
  `--all-domains`, both commands add a 0-based `domain` column (TSV) or field (JSON).
- Polars: every expression (`number`, `number_domains`, `segment`, `segment_domains`) takes either
  `chains`, `scheme` and `min_confidence`, or a prebuilt `Annotator` as `annotator=`.
- Rust: `NumberedRecord` and the new `SegmentedRecord` have a `domain` field and `in_domain`, and
  `OutputFormat::write_header` and `write_record` take an `all_domains` switch, with
  `write_segment_header` and `write_segment_record` for segments.
- Rust: `NumberingResult::residues(sequence)` pairs each numbered position with its residue, and
  `NumberingResult::segment(sequence)` splits a numbering into FR/CDR regions, flanks included, without
  numbering again. `sequence` is the whole sequence that was numbered or searched; one too short for the
  numbering is an error. Python, JavaScript, Polars and the CLI now all use these.
- Rust: `numbering::SEGMENT_NAMES` lists the segments in sequence order by the names every interface
  uses, built from `Region::name()` and the new `numbering::PREFIX` and `numbering::POSTFIX`, and
  `SegmentResult::regions()` pairs each with its residues. Python, JavaScript, Polars and the
  documentation's web tool take their region names and order from these instead of their own lists.
- CLI: JSON and JSONL records carry `query_start` and `query_end`, as Python results do (`queryStart` and
  `queryEnd` in JavaScript).
- Python and JavaScript expose the same scheme lookups: `scheme_supports_chain(scheme, chain)`
  (`schemeSupportsChain` in JavaScript) tells whether a scheme numbers a chain, by the rule the
  `Annotator` constructor applies, and JavaScript gains `regionsFor(scheme, chain)`, which Python has as
  `regions_for`. Both take names and report unknown ones as every interface does; they are
  `immunum::scheme_supports_chain` and `numbering::region_spans` in Rust, with `Scheme::supports(chain)`
  and `Region::name()`. The documentation's web tool uses `schemeSupportsChain` to enable its chain
  checkboxes instead of keeping its own copy of the rule.
- Rust: `per_domain` turns what `number_domains` and `segment_domains` return into one result per
  domain, or the error as the single result. Python, JavaScript, Polars and the CLI all use it, so they
  report an invalid sequence the same way.
- Every result that failed carries `error_kind` next to `error` (`errorKind` in JavaScript), so failed
  rows can be filtered without matching messages: `invalid_sequence`, `low_confidence` or, from the
  `*_domains` methods only, `domain_too_short` (the best alignment is confident but shorter than a
  domain must be, so there is no domain to report). It is a field of Python's `NumberingResult` and
  `SegmentationResult`, of the Polars structs and of CLI JSON records, and a column of CLI TSV output.
- Python: `immunum.Error`, a `ValueError` subclass raised for every setup mistake, with a `kind`:
  `invalid_chain`, `invalid_scheme`, `unsupported_chain` or `invalid_min_confidence`. JavaScript throws
  `Error` objects with the same `kind` (`ImmunumError` in the TypeScript types).
- CLI: when any record has an error, a one-line summary goes to stderr.
- The Python package installs the `immunum` command, so `uvx immunum number seqs.fasta` runs the CLI
  without Rust or a separate install, and `pip install immunum` puts it on the path. It is the same
  CLI as `cargo install immunum`, now in the library as `immunum::cli::run`; Ctrl-C stops it as it
  stops the native binary.
- CLI: `immunum --version` prints the version.
- Python: the `polars` extra, `pip install "immunum[polars]"`, installs Polars for `immunum.polars`.
- Python: wheels for Windows x64 and Intel macOS, besides Linux and Apple Silicon, so `pip install`
  and `uvx immunum` there no longer compile from source. Python 3.14 and 3.15 are supported: `pip`
  refused them, as the package declared `requires-python` below 3.14. CI tests the oldest and the
  newest supported Python, macOS and Windows.
- Documentation: an "Upgrading to 2.0" guide with what can break in each interface, and the
  changelog as a page. The benchmarks page says which immunum versions its plots come from.
- Python: `immunum.__version__`, the installed version, which was only reachable as
  `immunum._internal.__version__`. JavaScript: `version()` returns the version of immunum the module
  was built from, as `immunum.__version__` does in Python.
- The documentation's demo page numbers and segments every domain in a sequence, with an scFv
  example. It colours the whole sequence by region, with flanks and linkers dimmed, and shows each
  domain's chain, query range, confidence, FR/CDR segments and numbering. It shows the immunum
  version it runs, read from the loaded WebAssembly module.

### Changed
- The crate declares `rust-version = "1.89"`, the oldest Rust that builds every feature, so an older
  toolchain is told what it needs instead of failing in a dependency.
- **Breaking:** error messages drop their category prefix, which `error_kind` and `kind` now carry, and
  read the same in every interface: `Invalid sequence: sequence length 4 is below minimum 30` is now
  `sequence length 4 is below minimum 30`, `Low confidence: 0.0416 < threshold 0.5000` is now
  `alignment confidence 0.0416 is below min_confidence 0.5000`, and `Invalid chain type: unknown chain
  'IGX' …` is now `unknown chain 'IGX' …`. A scheme asked for a chain it doesn't number names the chain.
- **Breaking:** JavaScript throws `Error` objects with `message` and `kind` instead of plain strings.
- **Breaking:** CLI TSV output has an `error_kind` column after `error`, and JSON records an
  `error_kind` field.
- **Breaking:** Rust errors are split by how they're reported. `immunum::Error` is a setup mistake,
  raised by every interface: `InvalidChain`, `InvalidScheme`, the new `UnsupportedChain` (a scheme asked
  for a chain it has no rules for, which was `InvalidScheme`), `InvalidMinConfidence`, `InvalidPosition`
  and the new `WrongSequence` (a numbering paired with another sequence, which was `InvalidSequence`).
  `immunum::SequenceError` is one sequence that couldn't be numbered, returned by every interface:
  `InvalidSequence`, `LowConfidence` and the new `DomainTooShort`. `Annotator::number`, `segment`,
  `domains`, `number_domains` and `segment_domains` return `Result<_, SequenceError>`, and `domains` is
  an error instead of an empty list when there is no domain. Both enums are `#[non_exhaustive]` and have
  `kind()`. `immunum::Result` takes the error type as a defaulted second parameter. `AlignmentError`,
  `ConsensusParseError`, `PositionMappingError` and `Io` are gone: none could happen through the
  library. `ScoringMatrix::load` returns the matrix itself, and the validation functions return a boxed
  `ValidationError`.
- **Breaking:** Rust `NumberedRecord` and `SegmentedRecord` hold `result: Result<_, SequenceError>` and
  are built with `new`, instead of `success`/`failure` and separate `result`/`error` options.
- **Breaking:** Python's `SegmenationResult` is renamed `SegmentationResult`, fixing its spelling.
  `Annotator.segment` and `segment_domains` return it as before; only code naming the class changes.
- **Breaking:** Python's `SegmentationResult` declares its regions in sequence order, `prefix` first
  and `postfix` last, as every other interface does, so `as_dict()` joined in order rebuilds the
  sequence. `prefix` and `postfix` came after `fr4`.
- **Breaking:** JavaScript uses camelCase throughout, as JavaScript and TypeScript code expects: `number`
  results have `queryStart` and `queryEnd` instead of `query_start` and `query_end`, and the
  constructor's third parameter is declared as `minConfidence`. Every other field name is the same as in
  Python, Polars and the CLI.
- **Breaking:** JavaScript `segment` and `segmentDomains` results that failed set every region to `null`,
  as Python, Polars and the CLI do, instead of leaving the region fields out.
- **Breaking:** Polars `number` and `numbering_method` return the same struct, with the fields Python's
  `Annotator.number` returns: `chain`, `scheme`, `confidence`, `numbering`, `query_start`,
  `query_end`, `error` and `error_kind`. `numbering` is a list of `{position, residue}` structs;
  explode and unnest it for one row per residue. `number` returned `positions` and `residues` lists
  instead of `numbering`, and had no `confidence` (#38); neither had `query_start` or `query_end`.
- Chain and scheme names are parsed once, in Rust, for every interface. Python drops its own alias
  tables, so Python, JavaScript, Polars and the CLI accept the same names and report the same error
  message for an unknown one. The chain groups `ig`, `tcr` and `all`, which only the CLI accepted, now
  work everywhere; a chain named twice (e.g. `["ig", "H"]`) is used once. An unknown chain or scheme
  name gets one message everywhere, listing every name the parser accepts (taken from the parser
  itself, the name results report first), plus the chain groups where groups are accepted.
- `min_confidence` outside `[0, 1]` is rejected by every interface. Only Python checked it; JavaScript,
  Polars and the CLI accepted any value.
- Polars builds the annotator when the expression is built, from `chains`, `scheme` and
  `min_confidence` or from `annotator=`, so an unknown name raises `immunum.Error` (a `ValueError`) right
  there. Both forms run through the same plugin function.
- Rust: `Chain` and `Scheme` parse errors are `immunum::Error` naming the accepted values, instead of
  `strum::ParseError`. New: `Chain::parse_names` and `Annotator::from_names`.
- Rust: `Annotator` is `Send + Sync`: its alignment buffer is per thread, so one annotator can serve many
  threads. A thread keeps at most about 650 KB of alignment buffer between calls, what a 1,000-residue
  sequence needs; a longer sequence's buffer is freed when its call returns. `Annotator::number` and
  `Annotator::segment` are built on the pieces above; apart from the flanks fixed above, their results
  are unchanged.

### Deprecated
- Polars `numbering_method` and `segmentation_method`. Use `number(expr, annotator=annotator)` and
  `segment(expr, annotator=annotator)`, which return the same.

### Removed
- Rust: `Chain::parse_chain_spec`. Use `Chain::parse_names(spec.split(','))`.

## [1.3.3] - 2026-10-01

### Fixed
- A sequence ending exactly one residue past a domain's last framework position no longer gets that
  residue numbered as part of the domain. A heavy chain + one residue numbered it as an insertion after
  the last position (IMGT `128A`, Kabat `113A`), and a kappa or lambda chain + one residue numbered it at
  IMGT 128, a position no light chain has. In both cases it also extended `query_end` and FR4. Two or more
  trailing residues were already left out. Numbering now matches ANARCI, including AHo's position 149
  after a light chain.
- The documentation release build failed because `task docs-build -- --strict` forwarded `--strict`
  through the `build-wasm-web` dependency into `cargo build`. The wasm-pack task no longer takes
  `CLI_ARGS`.

### Changed
- The TRB validation fixture no longer expects a residue at IMGT 128. The residue after a TRB J-region is
  the first residue of the constant region; TRB germline J genes and ANARCI end at 127.

## [1.3.2] - 2026-09-29

### Added
- The documentation footer now shows the version it was built from, linking to the matching
  GitHub release.

### Changed
- The release workflow builds the documentation site and publishes it to S3

## [1.3.1] - 2026-09-02

### Added
- `regions_for(scheme, chain)` in Python, returning a scheme's FR/CDR boundaries as
  `{region: (start, end)}` with both ends inclusive and keyed by the lowercase region names
  `segment()` uses. These are the same tables numbering assigns residues to, now readable without
  numbering a sequence. Raises `ValueError` for an unknown scheme or chain, and for a pair immunum
  cannot number (Kabat, Chothia, Martin and AHo on TCR chains).
- Rust: `RegionDefinition::spans()` reads the stored region ends back as inclusive `(start, end)`
  pairs, and `Scheme::validate_chain()` is the scheme/chain check `Annotator::new` previously did
  inline.

## [1.3.0] - 2026-08-28

### Added
- Chothia, Martin (extended Chothia) and AHo numbering schemes for antibody chains (IGH, IGK, IGL),
  each derived from the internal IMGT numbering like Kabat. Select them as `chothia` / `c`,
  `martin` / `m`, `aho` / `a` from the CLI (`-s`), Python (`Annotator(..., scheme=...)`, including the
  Polars plugin), WASM and Rust (`Scheme::Chothia`, `Scheme::Martin`, `Scheme::Aho`). Per-residue
  agreement against ANARCI-numbered reference sets is 99.98–100% for all three (see `BENCHMARKS.toml`);
  TCR chains remain IMGT-only.
- Validation fixtures for the new schemes: `fixtures/validation/ab_{H,K,L}_{chothia,martin,aho}.csv`.

### Changed
- **Segmentation breaking change for Kabat:** FR/CDR boundaries are now scheme *and* chain specific
  instead of one shared table, so `segment()` returns different region strings under Kabat.
  Heavy chains use CDR-H1 31–35 (plus 35A/35B), CDR-H2 50–65, CDR-H3 95–102; light chains use
  CDR-L1 24–34, CDR-L2 50–56, CDR-L3 89–97 with FR4 ending at 107. The previous table applied
  CDR1 26–35, CDR2 51–57, CDR3 93–100 to both chains. Position *numbers* are unchanged; only the
  region a residue is assigned to changes. IMGT segmentation is unaffected.
- The CDR-center insertion penalty dropped from -3.0 to -2.0. Ultralong CDR3 domains (e.g. bovine
  VHH-like heavy chains absorbing ~48 residues at IMGT 111/112) are no longer suffix-clipped before
  FR4, so `query_end` and the numbering now cover the full domain. Raised AHo heavy per-residue
  accuracy from 99.87% to 100% and IMGT TRB from 99.79% to 99.80%.
- AHo light chains now emit the trailing position 149 when a residue follows AHo 148, matching
  ANARCI's `number_aho` tail rule. Adds one residue to the numbered range for affected sequences.
- **Rust API breaking change:** `numbering::segment` takes an extra `chain: Chain` argument, and
  `Scheme` gained three variants, so exhaustive `match` arms on `Scheme` in downstream code need
  updating.

## [1.2.0] - 2026-08-04

### Fixed
- Kabat numbering no longer panics when a CDR aligns to a single residue. Heavy CDR1, heavy CDR3 and light CDR2 each had a `deletion_order` shorter than `base_len - 1`, so deleting every base position but one indexed past the end of the slice. The orders now follow ANARCI, which leaves position 23 for heavy CDR1 and 94 for heavy CDR3. Affected roughly 1 in 20 000 truncated but productive VHH reads, all of which numbered correctly under IMGT.

## [1.1.2] - 2026-05-21

### Added
- `py.typed` marker so downstream type checkers (mypy, pyright) pick up inline annotations and the bundled `_internal.pyi` stub per PEP 561.

## [1.1.1] - 2026-05-18

### Changed
- Increased maximum allowed input sequence length to 10000.

### Fixed
- Updated packages to address security vulnerabilities.

## [1.1.0] - 2026-04-09

### Added
- Interactive WASM numbering tool and demo page with UI for confidence settings.
- Sequence validation with length constraints and character checks.
- Error handling in numbering and segmentation processes.
- Logo in README and docs.

### Changed
- **WASM breaking change:** the `Numbering` output type is now `Map<string, string>` instead of `Record<string, string>`. Access residues with `numbering.get("112A")` instead of `numbering["112A"]`, and iterate with `for (const [pos, aa] of numbering)` or `numbering.entries()` instead of `Object.entries(numbering)`. This preserves insertion-code ordering (e.g. `"111A"` / `"112A"` stay between `"111"` and `"112"`).
- `number()` result now exposes `query_start` / `query_end` as inclusive 0-indexed integers marking the aligned region of the input sequence (both `null` on error).

### Fixed
- Clearer error message on numbering failure.
- macOS CI build.

## [1.0.0] - Prior release

See the [GitHub releases page](https://github.com/ENPICOM/immunum/releases) for history prior to 1.1.0.
