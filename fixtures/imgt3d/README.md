# IMGT/3Dstructure-DB reference set

IMGT numbering of the V domains of IG and TR structures in the PDB, as assigned by
[IMGT/3Dstructure-DB](https://www.imgt.org/3Dstructure-DB/) (CC BY 4.0), placed in each chain's full SEQRES
sequence from the PDB. Built by `scripts/generate_imgt3d_fixtures.py`; the IMGT release, input checksums and
the reasons domains were dropped are in `manifest.json`.

`domains.tsv` has one row per unique domain:

| Column | Content |
|---|---|
| `id` | `<pdb>_<chain>_<domain_start>` |
| `pdb`, `chain_id` | PDB entry and author chain ID |
| `chain` | Chain type the domain is numbered as: H, K, L, A, B, G or D |
| `species` | Source organism from the RCSB entry |
| `split` | `dev` for tuning, `test` for reporting; from a hash of chain type and CDR3 |
| `corrections` | Corrections applied to IMGT's labels, comma-separated; empty for most domains |
| `domain_start` | 0-based offset of the domain in `full_seq` |
| `domain_seq` | The domain's residues |
| `full_seq` | The chain's SEQRES sequence, with tags and constant domains |
| `numbering` | IMGT label of each residue of `domain_seq`, space-separated |

IMGT's numbering is the reference, not the truth: it contains errors. Where IMGT's labels break its
own numbering rules in a way with only one fix, the generator corrects them; each correction is a
function in `CORRECTIONS` in the generator, with its reason, and `manifest.json` counts how often
each one applied.

Kaas Q., Ruiz M., Lefranc M.-P. IMGT/3Dstructure-DB and IMGT/StructuralQuery. Nucleic Acids Res. 32, D208-D210
(2004). Ehrenmann F., Kaas Q., Lefranc M.-P. Nucleic Acids Res. 38, D301-D307 (2010).
