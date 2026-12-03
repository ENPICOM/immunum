# Scripts

Python helper scripts. All commands should be run with `uv run` from the project root.

## generate_consensus.py

Builds the consensus CSVs in `resources/consensus/`, which `build.rs` compiles into the scoring matrices, from
the IMGT/GENE-DB germline reference sequences. It downloads the IMGT data into `.cache/imgt/`, numbers every V-J
germline combination per species and chain on the IMGT numbering, and writes per-position amino acid frequencies,
occupancy and region labels, plus `germlines.tsv` with the alleles used. The method and IMGT citations are in
[`resources/consensus/README.md`](../resources/consensus/README.md).

```bash
uv run --no-sync python -m scripts.generate_consensus
```

## generate_imgt3d_fixtures.py

Builds the IMGT-numbering reference set in `fixtures/imgt3d/` from IMGT/3Dstructure-DB, IMGT's own numbering of
the IG and TR structures in the PDB. It downloads IMGT's numbering files, the PDB SEQRES sequences and each
chain's source organism into `.cache/imgt3d/`, keeps every V domain that IMGT numbers completely and that sits
in one piece in its chain's SEQRES sequence, and splits the unique domains into dev and test halves by CDR3.
The inputs' checksums and the number of domains dropped for each reason are written to `manifest.json`.

```bash
uv run --no-sync python -m scripts.generate_imgt3d_fixtures
```

## imgt3d_compare.py

Numbers the `fixtures/imgt3d/` reference set with immunum, ANARCI, AntPack and GRACER, and reports where each
differs from IMGT. `predict` runs one tool (the others need their own environment); `report` prints accuracy
per chain, input and split, plus the residues where every tool disagrees with IMGT and those where only
immunum does.

```bash
uv run --no-sync python -m scripts.imgt3d_compare predict --tool immunum
uv run --no-sync python -m scripts.imgt3d_compare report
```
