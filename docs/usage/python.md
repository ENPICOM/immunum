# Python

Build an `Annotator` once, with the chains to consider, the scheme and optionally
`min_confidence`, then call it on each sequence. Install with `pip install immunum`
([Getting started](../getting-started.md#python)); every parameter and field is in the
[API reference](../api/immunum.md).

## Creating an annotator

```python
from immunum import Annotator

antibodies = Annotator(chains=["H", "K", "L"], scheme="imgt")
same = Annotator(chains=["ig"], scheme="IMGT")              # a group, any case
tcrs = Annotator(chains=["tcr"], scheme="imgt", min_confidence=0.6)
```

- `chains`: the chains each sequence is scored against; the best match wins. Codes (`"H"`), names
  (`"IGH"`, `"heavy"`) and the groups `"ig"`, `"tcr"` and `"all"` are accepted, in any case; see
  [Chains](../concepts.md#chains). Each chain costs one alignment per sequence, so pass only those
  you expect.
- `scheme`: `"imgt"`, `"kabat"`, `"chothia"`, `"martin"` or `"aho"`, or their first letter. Only
  IMGT numbers TCR chains; see [Numbering schemes](../concepts.md#numbering-schemes).
- `min_confidence`: sequences whose best alignment scores below it, `0.5` by default, get a
  `low_confidence` result instead of a numbering. `0.0` turns the check off; see
  [Confidence](../concepts.md#confidence).

## Numbering

`number` gives every residue of the domain a position label:

```python
from immunum import Annotator

annotator = Annotator(chains=["ig"], scheme="imgt")
sequence = "QVQLVQSGAEVKRPGSSVTVSCKASGGSFSTYALSWVRQAPGRGLEWMGGVIPLLTITNYAPRFQGRITITADRSTSTAYLELNSLRPEDTAVYYCAREGTTGKPIGAFAHWGQGTLVTVSS"

result = annotator.number(sequence)
print(result.chain)           # H
print(result.scheme)          # IMGT
print(result.numbering["1"])  # Q
print(result.numbering["111A"])  # K: insertions carry a letter, so positions are strings
print(result.query_start, result.query_end)  # 0 121: the numbered residues, 0-based inclusive
```

## Segmentation

`segment` splits the sequence into FR1–FR4 and CDR1–CDR3, with the residues before and after the
domain as `prefix` and `postfix`, so the regions always join back into the sequence:

```python
from immunum import Annotator

annotator = Annotator(chains=["ig"], scheme="imgt")
sequence = "QVQLVQSGAEVKRPGSSVTVSCKASGGSFSTYALSWVRQAPGRGLEWMGGVIPLLTITNYAPRFQGRITITADRSTSTAYLELNSLRPEDTAVYYCAREGTTGKPIGAFAHWGQGTLVTVSS"

result = annotator.segment(sequence)
assert result.fr1 == "QVQLVQSGAEVKRPGSSVTVSCKAS"
assert result.cdr1 == "GGSFSTYA"
assert result.cdr2 == "VIPLLTIT"
assert result.cdr3 == "AREGTTGKPIGAFAH"
assert result.fr4 == "WGQGTLVTVSS"
assert "".join(result.as_dict().values()) == sequence
```

The regions follow the scheme you chose: Kabat puts CDR-H1 at positions 31–35, so the same
sequence gives a shorter CDR1:

```python
from immunum import Annotator

kabat = Annotator(chains=["ig"], scheme="kabat")
sequence = "QVQLVQSGAEVKRPGSSVTVSCKASGGSFSTYALSWVRQAPGRGLEWMGGVIPLLTITNYAPRFQGRITITADRSTSTAYLELNSLRPEDTAVYYCAREGTTGKPIGAFAHWGQGTLVTVSS"
print(kabat.segment(sequence).cdr1)  # TYALS
```

## Multiple domains

`number` and `segment` work on the best-scoring domain. `number_domains` and `segment_domains` do
the same for every variable domain in a sequence, such as both domains of an scFv, in sequence
order. Each result is what `number` or `segment` returns for that domain:

```python
from immunum import Annotator

heavy = "QVQLVQSGAEVKRPGSSVTVSCKASGGSFSTYALSWVRQAPGRGLEWMGGVIPLLTITNYAPRFQGRITITADRSTSTAYLELNSLRPEDTAVYYCAREGTTGKPIGAFAHWGQGTLVTVSS"
kappa = "DIQMTQSPSSLSASVGDRVTITCRASQDVNTAVAWYQQKPGKAPKLLIYSASFLYSGVPSRFSGSRSGTDFTLTISSLQPEDFATYYCQQHYTTPPTFGQGTKVEIK"
linker = "GGGGSGGGGSGGGGS"

annotator = Annotator(chains=["ig"], scheme="imgt")
domains = annotator.number_domains(heavy + linker + kappa)
assert [d.chain for d in domains] == ["H", "K"]

heavy_regions, kappa_regions = annotator.segment_domains(heavy + linker + kappa)
assert kappa_regions.prefix == linker
assert kappa_regions.cdr3 == "QQHYTTPPT"
```

Every residue lands in exactly one domain's regions: a domain's `prefix` holds the residues since
the previous domain, and only the last domain has a `postfix`. How domains are found, and a caveat
about IMGT position 1 after a linker, are in [Multiple domains](../concepts.md#multiple-domains).

## Nucleotide sequences (experimental)

`NucleotideAnnotator` numbers DNA or RNA reads directly, with the same chains, scheme and
`min_confidence` as `Annotator`. It aligns a read codon by codon, both as given and as its reverse
complement, and repairs frameshifts as it aligns, so a read with a lost or extra base gets the
positions its protein would get. Each position's amino acid is in `numbering` and its codon's bases
in `codon_spans`; every repair is reported in `frameshifts`:

```python
from immunum import Frameshift, NucleotideAnnotator

# IGHV3-23, IGHD3-16 and IGHJ4: codon 1 through FR4
read = "GAGGTGCAGCTGTTGGAGTCTGGGGGAGGCTTGGTACAGCCTGGGGGGTCCCTGAGACTCTCCTGTGCAGCCTCTGGATTCACCTTTAGCAGCTATGCCATGAGCTGGGTCCGCCAGGCTCCAGGGAAGGGGCTGGAGTGGGTCTCAGCTATTAGTGGTAGTGGTGGTAGCACATACTACGCAGACTCCGTGAAGGGCCGGTTCACCATCTCCAGAGACAATTCCAAGAACACGCTGTATCTGCAAATGAACAGCCTGAGAGCCGAGGACACGGCCGTATATTACTGTGCGAAAGGGCATGATTACGTTTGGGGGAGTTATGCTTATACCAGGACAATTGACTACTGGGGCCAAGGAACCCTGGTCACCGTCTCCTCA"

annotator = NucleotideAnnotator(chains=["ig"], scheme="imgt")
result = annotator.number(read)
assert result.chain == "H"
assert result.strand == "forward"
assert result.numbering["1"] == "E"
assert result.codon_spans["1"] == (0, 3)  # read[0:3], end exclusive
assert result.is_productive

# One base lost in FR3: the codon at position 81 has two bases, and the frame continues after it
damaged = read[:217] + read[218:]
result = annotator.number(damaged)
assert result.frameshifts == [Frameshift(position="81", kind="deletion", length=1, imputed=False)]
assert not result.is_productive  # a repaired frameshift or a stop codon
```

`segment` returns three things: each region's bases, its amino acids, and the strand the domain was
read on, `"forward"` for the read as given or `"reverse"` for its reverse complement. The bases are
on that strand. Only the bases have a `prefix` and `postfix`, since the bases around the domain
aren't translated. `segment_domains` returns the same three for every domain, all on one strand:

```python
from immunum import NucleotideAnnotator

# IGHV3-23, IGHD3-16 and IGHJ4; IGKV1-12 and IGKJ2: codon 1 through FR4
heavy = "GAGGTGCAGCTGTTGGAGTCTGGGGGAGGCTTGGTACAGCCTGGGGGGTCCCTGAGACTCTCCTGTGCAGCCTCTGGATTCACCTTTAGCAGCTATGCCATGAGCTGGGTCCGCCAGGCTCCAGGGAAGGGGCTGGAGTGGGTCTCAGCTATTAGTGGTAGTGGTGGTAGCACATACTACGCAGACTCCGTGAAGGGCCGGTTCACCATCTCCAGAGACAATTCCAAGAACACGCTGTATCTGCAAATGAACAGCCTGAGAGCCGAGGACACGGCCGTATATTACTGTGCGAAAGGGCATGATTACGTTTGGGGGAGTTATGCTTATACCAGGACAATTGACTACTGGGGCCAAGGAACCCTGGTCACCGTCTCCTCA"
kappa = "GACATCCAGATGACCCAGTCTCCATCTTCCGTGTCTGCATCTGTAGGAGACAGAGTCACCATCACTTGTCGGGCGAGTCAGGGTATTAGCAGCTGGTTAGCCTGGTATCAGCAGAAACCAGGGAAAGCCCCTAAGCTCCTGATCTATGCTGCATCCAGTTTGCAAAGTGGGGTCCCATCAAGGTTCAGCGGCAGTGGATCTGGGACAGATTTCACTCTCACCATCAGCAGCCTGCAGCCTGAAGATTTTGCAACTTACTATTGTCAACAGGCTAACAGTTTCCCTCACACTTTTGGCCAGGGGACCAAGCTGGAGATCAAA"
linker = "GGTGGAGGCGGTTCA" * 3  # (G4S)3

annotator = NucleotideAnnotator(chains=["ig"], scheme="imgt")
bases, amino_acids, strand = annotator.segment(heavy)
assert strand == "forward"
assert amino_acids.cdr3 == "AKGHDYVWGSYAYTRTIDY"
assert bases.cdr3 == "GCGAAAGGGCATGATTACGTTTGGGGGAGTTATGCTTATACCAGGACAATTGACTAC"

# The scFv read from the other strand: both domains are read on its reverse complement, so their
# bases join back into the scFv as built
scfv = heavy + linker + kappa
read = scfv[::-1].translate(str.maketrans("ACGT", "TGCA"))
domains = annotator.segment_domains(read)
assert [strand for _, _, strand in domains] == ["reverse", "reverse"]
assert [amino_acids.cdr3 for _, amino_acids, _ in domains] == ["AKGHDYVWGSYAYTRTIDY", "QQANSFPHT"]
assert "".join("".join(bases.as_dict().values()) for bases, _, _ in domains) == scfv
```

`repair_frameshifts=False` keeps every codon at three bases, and `reverse_complement=False` aligns
only the read as given. Without frameshift repair, frameshifts aren't detected either: a read with a
lost or extra base is numbered in the frame that aligns best, the codons after the error are read in
the wrong frame, `frameshifts` stays empty, and `is_productive` comes only from stop codons in that
frame. A read must be 90 to 30,000 bases of A, C, G, T, U and N. Lowercase
bases are accepted too, but a read holding any is copied to uppercase first, so uppercase reads
are a little faster.
A read that can't be numbered gives a result with `error` and `error_kind` set, as with
`Annotator`; from `segment` and `segment_domains`, both results have them and the strand is
`None`. Like an `Annotator`, a `NucleotideAnnotator` can be shared between threads and pickled
with its settings, so it works with thread and process pools (see
[Batches, threads and processes](#batches-threads-and-processes)).

## Region boundaries

`regions_for` gives a scheme's FR/CDR boundaries for a chain, both ends inclusive, without numbering
a sequence; `scheme_supports_chain` tells whether a scheme numbers a chain before you build an
`Annotator`:

```python
from immunum import regions_for, scheme_supports_chain

print(regions_for("kabat", "H")["cdr1"])  # (31, 35)
print(regions_for("imgt", "H")["cdr3"])   # (105, 117)

assert scheme_supports_chain("kabat", "H")
assert not scheme_supports_chain("kabat", "B")  # only IMGT numbers TCR chains
```

## Batches, threads and processes

A process pool numbers large batches fast: with 10 workers on a laptop, about 60,000 heavy chains a
second, so a million sequences take under 20 seconds. You don't need Polars for that. If your data
is already in a DataFrame or a Parquet or CSV file, [Polars](polars.md) numbers it inside the query
instead.

Use a `ProcessPoolExecutor`, not a thread pool: a thread pool numbers no faster than one thread.

```python
from concurrent.futures import ProcessPoolExecutor

from immunum import Annotator

annotator = Annotator(chains=["ig"], scheme="imgt")
sequences = [
    "QVQLVQSGAEVKRPGSSVTVSCKASGGSFSTYALSWVRQAPGRGLEWMGGVIPLLTITNYAPRFQGRITITADRSTSTAYLELNSLRPEDTAVYYCAREGTTGKPIGAFAHWGQGTLVTVSS",
    "DIQMTQSPSSLSASVGDRVTITCRASQDVNTAVAWYQQKPGKAPKLLIYSASFLYSGVPSRFSGSRSGTDFTLTISSLQPEDFATYYCQQHYTTPPTFGQGTKVEIK",
]

with ProcessPoolExecutor() as pool:
    chains = [r.chain for r in pool.map(annotator.number, sequences, chunksize=2000)]
assert chains == ["H", "K"]
```

`chunksize` sends the sequences to the workers in batches, so most of the time goes to numbering
rather than to passing sequences and results between processes.

## Errors

A setup mistake raises `immunum.Error`; a sequence that can't be numbered returns a result with
`error` and `error_kind` set and every other field `None`. See [Errors](errors.md#python).
