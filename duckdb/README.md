# immunum DuckDB extension

Antibody and T-cell receptor numbering in SQL: the immunum library as a DuckDB extension, built
from [DuckDB's Rust extension template](https://github.com/duckdb/extension-template-rs) on the
C API v2 through [`duckdb-neo`](https://crates.io/crates/duckdb-neo).

```sql
LOAD '/path/to/immunum.duckdb_extension';

SELECT n.chain, n.confidence, n.numbering[1:3]
FROM (SELECT immunum_number(sequence, ['IGH', 'IGK', 'IGL'], 'IMGT') AS n FROM sequences);
```

## Functions

Every function takes the sequence and the settings of an immunum `Annotator`, which must be
constants; unknown chains or schemes fail when the query is bound, not per row:

```
immunum_number(sequence, chains, scheme, min_confidence := 0.5)
```

- `chains`: a `VARCHAR[]` of chain names as every immunum binding takes them (`IGH`, `H`,
  `heavy`, ..., or the groups `ig`, `tcr`, `all`)
- `scheme`: `IMGT`, `Kabat`, `Chothia`, `Martin` or `AHo`, in any case
- `min_confidence`: the minimum alignment confidence, from 0 to 1

Arguments can be named: `immunum_segment(sequence, chains := ['H'], scheme := 'kabat')`.

| Function | Returns | As in Python |
|---|---|---|
| `immunum_number` | `STRUCT(chain, scheme, confidence FLOAT, numbering STRUCT(position, residue)[], query_start UINTEGER, query_end UINTEGER, error, error_kind)` | `immunum.polars.number` |
| `immunum_segment` | `STRUCT(prefix, fr1, cdr1, fr2, cdr2, fr3, cdr3, fr4, postfix, error, error_kind)` | `immunum.polars.segment` |
| `immunum_number_domains` | a list of `immunum_number` structs, one per variable domain | `immunum.polars.number_domains` |
| `immunum_segment_domains` | a list of `immunum_segment` structs, one per variable domain | `immunum.polars.segment_domains` |

The structs are those of the Polars plugin, field for field. A sequence that can't be numbered
(too short, invalid characters, or below `min_confidence`) doesn't fail the query: its struct
holds only `error` and `error_kind` (`invalid_sequence`, `low_confidence` or `domain_too_short`).
A NULL sequence gives NULL.

```sql
-- One row per numbered residue
SELECT id, r.position, r.residue
FROM (SELECT id, unnest(immunum_number(sequence, ['ig'], 'IMGT').numbering) AS r FROM sequences);

-- CDR3s, keeping the sequences that couldn't be numbered apart
SELECT s.cdr3, s.error_kind
FROM (SELECT immunum_segment(sequence, ['H', 'K', 'L'], 'IMGT') AS s FROM sequences);

-- Both domains of an scFv
SELECT unnest(immunum_number_domains(sequence, ['H', 'K'], 'IMGT'), recursive := true)
FROM scfvs;
```

### Threads

DuckDB splits a scan between its threads by row group, about 122,880 rows, so it would number
a smaller input on a single thread. Numbering a sequence costs far more than DuckDB's own work
per row, so the extension splits each chunk between the threads DuckDB leaves free. It keeps to
the `threads` setting: `SET threads = 1` numbers on one thread, and an input large enough for
DuckDB to use every thread gets no extra ones.

## Building

You need Rust, Python 3 with `venv`, Make and Git, as for the template. From this directory:

```shell
git submodule update --init   # extension-ci-tools
make configure                # a venv with DuckDB and its SQLLogicTest runner, in ./configure
make release                  # or `make debug`
```

This builds `build/release/immunum.duckdb_extension`. The extension uses the unstable C API, so it
loads only in the DuckDB version of `TARGET_DUCKDB_VERSION` in the Makefile, v2.0.0.

### Trying it

`make cli` downloads the DuckDB CLI of that version into `./bin`, leaving any DuckDB on your PATH
alone. The extension isn't signed, so start DuckDB with `-unsigned`, and load it by absolute path:

```shell
make cli
./bin/duckdb -unsigned -cmd "LOAD '$PWD/build/release/immunum.duckdb_extension';"
```

From Python, with `duckdb==2.0.0`:

```python
import duckdb

con = duckdb.connect(config={"allow_unsigned_extensions": "true"})
con.execute("LOAD '/path/to/immunum.duckdb_extension'")
```

## Testing

```shell
make test_debug     # or test_release: the SQLLogicTests in test/sql
cargo test          # the Rust unit tests
```

## Benchmarks

[`bench/bench.py`](bench/bench.py) checks the extension on the sequences immunum's own benchmarks
use, for correctness and speed. From the repository root, with the Python package built
(`task build`) and after `make release` here:

```shell
uv run --with duckdb==2.0.0 --with pyarrow python duckdb/bench/bench.py
```

### Correctness

- **Accuracy**: numbering each of the 19 fixtures in `fixtures/validation` with its own chain and
  scheme, as `src/bin/benchmark.rs` does, gives the counts, perfect percentages and per-position
  accuracies of `BENCHMARKS.toml` exactly, for all five schemes and seven chains.
- **Agreement with the Polars plugin**: all four functions, over every fixture and
  `fixtures/SRR_HKL_10k.fasta`, with the default and a zero `min_confidence`, give the same
  schema and the same values as `immunum.polars`: 347,328 rows, none differing.

### Speed

On `fixtures/SRR_HKL_10k.fasta` (IGH, IGK and IGL; IMGT; `min_confidence` 0), a first, informal
measurement on a 10-core M-series Mac:

| | Threads | Time |
|---|---:|---:|
| `benches/speed_benchmark.rs` (criterion) | 1 | 2.61 s |
| DuckDB extension | 1 | 2.64 s |
| DuckDB extension | 10 | 0.44 s |
| Polars plugin | 10 | 0.37 to 0.46 s |

Numbering dominates, so on one thread the extension runs at the library's own speed, and on all
of them about as fast as the Polars plugin. The full comparison across the inputs of
`benches/bench_polars.py` is what `bench.py` prints.

## Layout

- `crates/core`: the functions; `function.rs` holds what they share (signature, bind, exec),
  `numbering.rs` and `segmentation.rs` the four functions, and `parallel.rs` how a chunk is split
  between threads
- `crates/native`: the loadable library, with the extension's entrypoint
- `test/sql`: SQLLogicTests
- `extension-ci-tools`: DuckDB's build and test makefiles, a submodule

The template's Wasm crate and GitHub workflow are left out for now.
