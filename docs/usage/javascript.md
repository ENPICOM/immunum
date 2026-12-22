# JavaScript

The npm package is the immunum core compiled to WebAssembly, built for Node.js, with TypeScript
types. Install with `npm install immunum` ([Getting started](../getting-started.md#javascript));
every type and function is in the [API reference](../api/javascript.md).

Results use camelCase: `queryStart`, `queryEnd` and `errorKind` are `query_start`, `query_end` and
`error_kind` in the other interfaces. Every other field name is the same.

## Numbering and segmentation

```js
const { Annotator } = require("immunum");

// Chains, scheme and an optional minimum confidence, as in Python
const annotator = new Annotator(["ig"], "imgt");

const sequence =
  "QVQLVQSGAEVKRPGSSVTVSCKASGGSFSTYALSWVRQAPGRGLEWMGGVIPLLTITNYAPRFQGRITITADRSTSTAYLELNSLRPEDTAVYYCAREGTTGKPIGAFAHWGQGTLVTVSS";

const result = annotator.number(sequence);
console.log(result.chain);                       // "H"
console.log(result.numbering.get("111A"));       // "K": a Map, in sequence order
console.log(result.queryStart, result.queryEnd); // 0 121

const segments = annotator.segment(sequence);
console.log(segments.cdr3); // "AREGTTGKPIGAFAH"

annotator.free();
```

An `Annotator` holds WebAssembly memory. The garbage collector frees it eventually, but not on any
schedule, so free it yourself when you're done: call `free()`, or declare it with `using` (explicit
resource management: Node.js 24 or newer, or TypeScript 5.2 or newer) to free it at the end of the
block:

```js
{
  using kabat = new Annotator(["H"], "kabat");
  kabat.segment(sequence).cdr1; // "TYALS"
}
```

Chain and scheme names, and what the minimum confidence does, are in
[Concepts](../concepts.md).

## Multiple domains

`numberDomains` and `segmentDomains` return one result per variable domain, such as both domains of
an scFv, in sequence order. Each is what `number` or `segment` returns for that domain, and the
residues between two domains are the second domain's `prefix`:

```js
const heavy =
  "QVQLVQSGAEVKRPGSSVTVSCKASGGSFSTYALSWVRQAPGRGLEWMGGVIPLLTITNYAPRFQGRITITADRSTSTAYLELNSLRPEDTAVYYCAREGTTGKPIGAFAHWGQGTLVTVSS";
const kappa =
  "DIQMTQSPSSLSASVGDRVTITCRASQDVNTAVAWYQQKPGKAPKLLIYSASFLYSGVPSRFSGSRSGTDFTLTISSLQPEDFATYYCQQHYTTPPTFGQGTKVEIK";
const scfv = heavy + "GGGGSGGGGSGGGGS" + kappa;

const annotator = new Annotator(["ig"], "imgt");
annotator.numberDomains(scfv).map((d) => d.chain);    // ["H", "K"]
annotator.segmentDomains(scfv).map((s) => s.prefix);  // ["", "GGGGSGGGGSGGGGS"]
annotator.free();
```

## Nucleotide sequences (experimental)

`NucleotideAnnotator` numbers DNA or RNA reads directly, with the same chains, scheme and
`minConfidence` as `Annotator`. It aligns a read codon by codon, both as given and as its reverse
complement, and repairs frameshifts as it aligns, so a read with a lost or extra base gets the
positions its protein would get. Each position's amino acid is in `numbering` and its codon's bases
in `codonSpans`; every repair is reported in `frameshifts`:

```js
const { NucleotideAnnotator } = require("immunum");

// IGHV3-23, IGHD3-16 and IGHJ4: codon 1 through FR4
const read =
  "GAGGTGCAGCTGTTGGAGTCTGGGGGAGGCTTGGTACAGCCTGGGGGGTCCCTGAGACTCTCCTGTGCAGCCTCTGGATTCACCTTTAGCAGCTATGCCATGAGCTGGGTCCGCCAGGCTCCAGGGAAGGGGCTGGAGTGGGTCTCAGCTATTAGTGGTAGTGGTGGTAGCACATACTACGCAGACTCCGTGAAGGGCCGGTTCACCATCTCCAGAGACAATTCCAAGAACACGCTGTATCTGCAAATGAACAGCCTGAGAGCCGAGGACACGGCCGTATATTACTGTGCGAAAGGGCATGATTACGTTTGGGGGAGTTATGCTTATACCAGGACAATTGACTACTGGGGCCAAGGAACCCTGGTCACCGTCTCCTCA";

const annotator = new NucleotideAnnotator(["ig"], "imgt");
const result = annotator.number(read);
result.strand;               // "forward"
result.numbering.get("1");   // "E"
result.codonSpans.get("1");  // [0, 3]: read.slice(0, 3), end exclusive
result.isProductive;         // true

// One base lost in FR3: the codon at position 81 has two bases, and the frame continues after it
const damaged = annotator.number(read.slice(0, 217) + read.slice(218));
damaged.frameshifts;  // [{ position: "81", kind: "deletion", length: 1, imputed: false }]
damaged.isProductive; // false: a repaired frameshift or a stop codon

// segment returns each region's bases, its amino acids, and the strand
const [bases, aminoAcids, strand] = annotator.segment(read);
strand;          // "forward"
aminoAcids.cdr3; // "AKGHDYVWGSYAYTRTIDY"
bases.cdr3;      // "GCGAAAGGGCATGATTACGTTTGGGGGAGTTATGCTTATACCAGGACAATTGACTAC"

annotator.free();
```

The strand is `"forward"` for the read as given or `"reverse"` for its reverse complement, and the
bases, `queryStart`, `queryEnd` and `codonSpans` are on that strand. Only the bases have a `prefix`
and `postfix`, since the bases around the domain aren't translated. `numberDomains` and
`segmentDomains` work as for `Annotator`; every domain is read on the same strand, and each
`segmentDomains` entry is a `[bases, aminoAcids, strand]` array as `segment` returns.

The fourth and fifth constructor arguments are `repairFrameshifts` and `reverseComplement`, both
`true` when omitted: `new NucleotideAnnotator(["ig"], "imgt", null, false)` keeps every codon at
three bases, and `new NucleotideAnnotator(["ig"], "imgt", null, true, false)` aligns only the read
as given. Without frameshift repair, frameshifts aren't detected either: a read with a lost or extra
base is numbered in the frame that aligns best, the codons after the error are read in the wrong
frame, `frameshifts` stays empty, and `isProductive` comes only from stop codons in that frame. A read must be 90 to 30,000 bases of A, C, G, T, U and N. Lowercase bases are accepted
too, but a read holding any is copied to uppercase first, so uppercase reads are a little faster.
A read that can't be numbered gives a result with `error` and `errorKind` set; from `segment` and
`segmentDomains`, both results have them and the strand is `null`. Free a `NucleotideAnnotator`
as you would an `Annotator`.

## Schemes and regions

`schemeSupportsChain(scheme, chain)` tells whether a scheme numbers a chain before you build an
annotator, e.g. to offer only valid choices in a UI. `regionsFor(scheme, chain)` returns the
scheme's FR/CDR boundaries for the chain, both ends inclusive, without numbering a sequence.
`version()` returns the version of immunum the module was built from:

```js
const { regionsFor, schemeSupportsChain, version } = require("immunum");

schemeSupportsChain("kabat", "H"); // true
schemeSupportsChain("kabat", "B"); // false: only IMGT numbers TCR chains
regionsFor("kabat", "H").cdr1;     // [31, 35]
version();                         // "2.0.0"
```

## Errors

A setup mistake throws an `Error` with a `kind`; a sequence that can't be numbered comes back with
`error` and `errorKind` set and every other field `null`. See [Errors](errors.md#javascript).
