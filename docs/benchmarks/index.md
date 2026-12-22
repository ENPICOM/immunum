---
hide:
  # Previous/next would lead out of the tab, to the neighbouring tabs' pages
  - footer
---

# Benchmarks

## Current accuracy

immunum is validated against two reference sets in
[`fixtures/validation`](https://github.com/ENPICOM/immunum/tree/main/fixtures/validation) on every
change: each sequence is numbered and compared residue by residue with its reference numbering.
"Numbered exactly" counts sequences with every position right, "Residues correct" counts residues.
Every pull request lists the sequences it numbers better or worse, and fails if any gets worse
without being accepted.

### IMGT/3Dstructure-DB

IMGT's own IMGT numbering of the IG and TR structures in the PDB, curated by IMGT rather than taken
from a numbering tool: the [reference immunum is measured against](#ground-truth). Each domain is
numbered twice, alone and inside its full chain as deposited in the PDB, with tags and constant
domains.

<!-- validation-imgt3d -->

### ANARCI/AntPack agreement

The earlier reference, and the only one for the Kabat, Chothia, Martin and AHo schemes: antibody
structures where ANARCI and AntPack agree, and TCR chains numbered by ANARCI. It measures agreement
with those tools rather than correctness. Only IMGT numbers TCR chains (A, B, G, D).

<!-- validation-anarci-antpack -->

## Comparison with other tools

immunum is compared with [AntPack](https://github.com/jlparkI/AntPack) 0.3.8.6.2 (the last
release under the GPL), [ANARCI](https://github.com/oxpig/ANARCI) 2026.2.13.2 and
[GRACER](https://github.com/alchemab/gracer) 1.4.0. Every tool runs through its Python API with
its default settings (`benches/bench_comparison.py`); GRACER's germline database is built with
`gracer db build --preset vertebrate --preset tcr` first.

### Accuracy

Every tool numbers each domain of the [IMGT/3Dstructure-DB set](#ground-truth) on one core, alone
and inside its full chain, restricted to the domain's chain type (`task benchmark-accuracy`). In a
full chain, the domain a tool finds that overlaps the reference domain most is scored. The tools
keep their default cut-offs, immunum's `min_confidence` of 0.5 included, so a domain a tool rejects
counts as wrong. That's why immunum's TCR scores here are lower than in its own validation above,
which numbers every sequence however low its confidence.

<!-- comparison-accuracy -->

Residues numbered as IMGT, by IMGT region, for each domain numbered alone:

<iframe src="../assets/benchmark_plot2_correctness.html" width="100%" height="900px" frameborder="0" scrolling="yes"></iframe>

### Ground truth

The reference is [IMGT/3Dstructure-DB](https://www.imgt.org/3Dstructure-DB/), IMGT's own IMGT
numbering of the IG and TR structures in the PDB, so no compared tool is the source of the truth.
It isn't free of errors: where IMGT's labels break IMGT's own numbering rules, the set corrects
them if there's only one possible fix and drops the domain otherwise. Every correction and exclusion
is listed with its reason in the set's
[README](https://github.com/ENPICOM/immunum/tree/main/fixtures/validation/imgt3d). Where every
tool disagrees with IMGT but IMGT follows its own germline gapping, as in rabbit heavy chains with a
short framework 3, the reference keeps IMGT's numbering and every tool loses those domains.

TRD domains follow IMGT's gapping of TRDV1, with the CDR2 at 56, 57 and 65; AntPack and ANARCI put
it at 56–59 and 63–65.

### Speed

!!! note "These results predate immunum 2.0"
    The speed and scaling plots were produced with immunum 0.9.2 (March 2026), before GRACER was
    added, on a machine that wasn't recorded. They'll be re-run with the current tools.

Batch sizes from 100 to 1,000,000 heavy chains are timed 3 rounds each (`task benchmark-speed`),
on one core and on every core. Only the numbering is timed: building annotators and starting
immunum's and AntPack's thread or process pools happen before the clock starts. ANARCI's and
GRACER's parallel modes are the exception, because they start their own process pools on every
call. Plots are made from the saved CSV files with `task plots`.

#### Throughput at fixed batch size

Sequences numbered per second at a fixed batch size of 10,000 IGH sequences, shown
separately for single-threaded and multi-threaded execution. Error bars span half a standard
deviation above and below the mean across rounds. Higher is better.

<iframe src="../assets/benchmark_plot1_performance.html" width="100%" height="440px" frameborder="0" scrolling="no"></iframe>

#### Scaling with batch size

Mean wall-clock time (log scale) as a function of batch size, from 100 to 1,000,000
sequences. Separate panels for single-threaded and multi-threaded execution.
Error bars span half a standard deviation above and below the mean across rounds. Deviations
(especially in the multi-threaded panel) reflect parallelisation overhead and process-spawning
costs.

<iframe src="../assets/benchmark_plot3_scaling.html" width="100%" height="1000px" frameborder="0" scrolling="no"></iframe>

If you want to add another tool to the comparison, please open an issue on our
[issue tracker](https://github.com/ENPICOM/immunum/issues).
