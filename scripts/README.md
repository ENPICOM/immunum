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

Builds the IMGT-numbering reference set in `fixtures/validation/imgt3d/` from IMGT/3Dstructure-DB, IMGT's own numbering of
the IG and TR structures in the PDB. It downloads IMGT's numbering files, the PDB SEQRES sequences and each
chain's source organism into `.cache/imgt3d/`, keeps every V domain that IMGT numbers completely and that sits
in one piece in its chain's SEQRES sequence, and keeps one copy of each unique domain.
The inputs' checksums and the number of domains dropped for each reason are written to `manifest.json`.
`task benchmark-disputes` lists where the numbering tools disagree with it, to review it by.

```bash
uv run --no-sync python -m scripts.generate_imgt3d_fixtures
```

## plots.py

Makes the plots on the benchmarks page from the CSVs in `resources/benchmark_results/`, which
`benches/bench_comparison.py` writes (`task plots`).
