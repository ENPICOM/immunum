# IMGT/3Dstructure-DB reference set

IMGT numbering of the V domains of IG and TR structures in the PDB, as assigned by
[IMGT/3Dstructure-DB](https://www.imgt.org/3Dstructure-DB/) (CC BY 4.0), placed in each chain's full SEQRES
sequence from the PDB. Built by `scripts/generate_imgt3d_fixtures.py`; the IMGT release, input checksums and
the reasons domains were dropped are in `manifest.json`.

`domains.tsv` has one row per unique domain:

| Column | Content |
|---|---|
| `id` | `<pdb>_<chain_id>_<domain_start>` |
| `pdb`, `chain_id` | PDB entry and author chain ID |
| `chain` | Chain type the domain is numbered as: H, K, L, A, B, G or D |
| `scheme` | Always `imgt` |
| `species` | Source organism from the RCSB entry |
| `corrections` | Corrections applied to IMGT's labels, comma-separated; empty for most domains |
| `domain_start` | 0-based offset of the domain in `full_seq` |
| `domain_seq` | The domain's residues |
| `full_seq` | The chain's SEQRES sequence, with tags and constant domains |
| `numbering` | IMGT label of each residue of `domain_seq`, space-separated |

IMGT's numbering is the reference, not the truth: it contains errors. Where IMGT's labels break its
own numbering rules in a way with only one fix, the generator corrects them; each correction is a
function in `CORRECTIONS` in the generator, with its reason, and `manifest.json` counts how often
each one applied.

## Reviewed disagreements

Patterns where every tool disagrees with IMGT, and what was decided. A pattern decided in IMGT's
favour stays in the reference as it is: the tools are wrong there.

| Pattern | Domains | Decision |
|---|---|---|
| Heavy CDR1 of 8 residues with its fifth residue at 35.1 and 35 empty | 28 | IMGT error, corrected (`cdr1_35_insertion`) |
| Heavy FR3 two residues short (mostly rabbit), IMGT gaps 84-85 | 17 | IMGT is right: IMGT/GENE-DB gaps rabbit IGHV germlines the same way. The tools all gap elsewhere (81-83, or 80 and 84) |
| Heavy FR3 one residue short (mostly rabbit), IMGT gaps 84 or 85 | 13 | IMGT is right to gap at 85, as its germlines do; the 84 cases are corrected (`fr3_single_gap_at_85`). The tools gap at 80 or 81 |
| Long shifts that move Cys 23, Trp 41 or Cys 104 off its position, with the residue close by (for example 6NM6, 5UEA, 6CK9) | 271 before removing duplicates | IMGT error that can't be corrected (the shift's start is unknown), dropped (`misplaced_anchor`). Domains with no such residue nearby are mutants and kept |
| CDR gaps in places IMGT's gap order doesn't allow, or labels past 128 (for example 3K74, 1GHF) | 50 before removing duplicates | IMGT error, dropped (`breaks_cdr_rules`). Checked only for CDRs at or below base length with both flanking residues present |
| Structure ends inside CDR3, so IMGT numbers the observed residues one after another (for example 5VJ6, 5KAN) | 80 before removing duplicates | Positions can't be known without the CDR3 length, dropped |
| CDR1 and CDR2 insertions all after 32 or 60 (for example 1I3U, 3K3Q) | 11 | Convention. IMGT's chart only gives an order for CDR3; ANARCI, AntPack, GRACER and immunum all apply it to CDR1 and CDR2 too (33.1, 32.1, 33.2, ... and 61.1, 60.1, 61.2, ...). That's the agreed standard, so the reference is relabelled to it (`cdr12_insertion_order`) |
| An extra framework 1 residue, which IMGT labels 4A (for example 1RHH, 1T2Q) | 8 | Kept as IMGT has it. No rule covers framework insertions and every tool numbers these differently; a stretch goal |
| Shark IgNAR V domains (VNAR) | 5 | Kept as IMGT has it. No tool here supports VNAR; a stretch goal |

The remaining domains where every tool disagrees with IMGT, about 110 in small groups of 1 to 8
across framework 3, CDR3 and FR4, haven't been reviewed yet one by one. Every tool loses the same
domains there, so they don't change how the tools compare.

## No held-out split

Scores are reported on the whole set. immunum learns nothing from it: its consensus comes from
IMGT/GENE-DB germlines, and its few tunable constants can't memorise 6,000 domains, so a held-out
half would only halve the sample (one TRA domain is worth 0.8 points). Instead, a change to immunum
has to be a general rule, never a fix aimed at particular structures, and it shouldn't lose
accuracy on the other validation sets. If something with many parameters is ever fitted to these
structures, such as a scoring matrix, it needs a held-out set first.

Kaas Q., Ruiz M., Lefranc M.-P. IMGT/3Dstructure-DB and IMGT/StructuralQuery. Nucleic Acids Res. 32, D208-D210
(2004). Ehrenmann F., Kaas Q., Lefranc M.-P. Nucleic Acids Res. 38, D301-D307 (2010).
