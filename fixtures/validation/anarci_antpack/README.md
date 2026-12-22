# ANARCI/AntPack reference set

immunum was validated against this set before the [IMGT/3Dstructure-DB set](../imgt3d/) was added, and
it's still the only reference for the Kabat, Chothia, Martin and AHo schemes. Its numbering comes from the
tools themselves, so it measures agreement with them rather than correctness:

- Antibody chains (H, K, L) are unique PDB structures where AntPack and ANARCI assign the same IMGT
  numbering. The Kabat, Chothia, Martin and AHo rows are ANARCI's numbering of the same structures, so
  their sequence sets differ slightly per scheme.
- TCR chains (A, B, G, D) are IMGT only, numbered by ANARCI. The TRD rows (all TRDV1) follow IMGT's
  gapping of TRDV1 at positions 56-74 instead of ANARCI's.

`domains.tsv` has one row per sequence and scheme:

| Column | Content |
|---|---|
| `id` | The structure's header: PDB entry, chain and chain type |
| `chain` | Chain type: H, K, L, A, B, G or D |
| `scheme` | `imgt`, `kabat`, `chothia`, `martin` or `aho` |
| `species` | `human` or `mouse` |
| `domain_seq` | The sequence |
| `numbering` | The reference label of each residue, space-separated; `-` for a residue it leaves unnumbered |

Until December 2026 the set was stored as one wide CSV per chain and scheme, with one column per
position; it was converted to this format without changing any sequence or label.
