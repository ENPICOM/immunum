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
cargo test --workspace  # the Rust unit tests
```

The SQLLogicTests cover the functions (`immunum.test`), the SQL versions of the Polars examples in
`docs/usage` with their documented output (`docs_examples.test`), and a chunk numbered on one
thread against one numbered on eight (`threads.test`).

From the repository root, `task test-duckdb` runs what CI's `duckdb` job does: formatting, Clippy,
the Rust and SQL tests on a release build, and `bench/bench.py`'s checks against
`BENCHMARKS.toml` and the Polars plugin, with the Python package built in release.

## Benchmarks

Two of the repository's benchmarks are the extension's, run from the repository root; each builds
the Python package and the extension in release first:

```shell
task benchmark-duckdb-correctness  # results in resources/benchmark_results/results_duckdb_correctness.csv
task benchmark-duckdb-speed        # results in resources/benchmark_results/results_duckdb_speed.csv
```

- **Correctness** ([`bench/bench.py`](bench/bench.py) `--skip-speed`): the extension's accuracy
  on each of the 19 numbered fixtures must match `BENCHMARKS.toml`, and its four functions must
  give what the Polars plugin gives, field for field, on every fixture and
  `fixtures/SRR_HKL_10k.fasta`. It fails otherwise; the CSV holds a row per fixture and per
  comparison.
- **Speed** ([`bench/sizes.py`](bench/sizes.py)): the extension, the Polars plugin and the Python
  API, from 100 to 1,000,000 sequences, 7 rounds, with `IGH`, `IGH, IGK, IGL` and every chain.
  The CSV holds a row per round, in the format of `results_speed.csv`, and the task prints the
  tables. `sizes.py` also compares builds; its docstring shows how.

`task benchmark` runs both after the others. `bench/bench.py` without `--skip-speed` also times
`fixtures/SRR_HKL_10k.fasta` and the inputs of `benches/bench_polars.py`:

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

On a 48-core AWS Graviton3 (Neoverse V1, 92 GB, Ubuntu 26.04), with DuckDB 2.0.0 and Polars
2.1.0, and the immunum of this branch's base, which aligns against every chain in one SIMD pass.

**By input size** ([`bench/sizes.py`](bench/sizes.py), as `task benchmark-duckdb-speed` runs it but
from 10 to 10,000,000 sequences; the rounds are in
`resources/benchmark_results/results_duckdb_speed.csv`): heavy chains sampled from
`fixtures/validation/ab_H_imgt.csv`, as `benches/bench_comparison.py` times them, IMGT and
`min_confidence` 0, best of 7 rounds, in ms. Native is the Python API, one call per sequence, on
one thread, timed to 100,000 sequences; DuckDB and Polars use all 48. Polars runs out of the 92 GB
at 10,000,000 sequences, as it holds the whole result; DuckDB numbers them at a peak of 21 GB.

**`IGH`**

| Sequences | DuckDB | Polars | Native | DuckDB / Polars |
|---:|---:|---:|---:|---:|
| 10 | 2.65 | 0.46 | 1.10 | 5.79x |
| 100 | 9.93 | 0.99 | 11.0 | 10.03x |
| 1,000 | 33.1 | 4.67 | 110 | 7.09x |
| 10,000 | 274 | 42.3 | 1,100 | 6.47x |
| 100,000 | 2,667 | 416 | 10,991 | 6.41x |
| 1,000,000 | 5,604 | 5,219 | NA | 1.07x |
| 10,000,000 | 25,952 | NA | NA | NA |

**`IGH, IGK, IGL`**

| Sequences | DuckDB | Polars | Native | DuckDB / Polars |
|---:|---:|---:|---:|---:|
| 10 | 3.22 | 0.49 | 1.33 | 6.62x |
| 100 | 11.8 | 1.02 | 13.4 | 11.59x |
| 1,000 | 34.6 | 5.42 | 134 | 6.39x |
| 10,000 | 280 | 48.1 | 1,341 | 5.83x |
| 100,000 | 2,690 | 584 | 13,413 | 4.60x |
| 1,000,000 | 6,348 | 5,724 | NA | 1.11x |
| 10,000,000 | 32,344 | NA | NA | NA |

**All seven chains**

| Sequences | DuckDB | Polars | Native | DuckDB / Polars |
|---:|---:|---:|---:|---:|
| 10 | 5.28 | 0.69 | 2.71 | 7.66x |
| 100 | 20.9 | 1.57 | 27.1 | 13.30x |
| 1,000 | 43.7 | 8.75 | 273 | 5.00x |
| 10,000 | 305 | 76.3 | 2,731 | 4.00x |
| 100,000 | 2,999 | 807 | 27,282 | 3.72x |
| 1,000,000 | 10,844 | 8,543 | NA | 1.27x |
| 10,000,000 | 60,456 | NA | NA | NA |

**`fixtures/SRR_HKL_10k.fasta`** (IGH, IGK and IGL; IMGT; `min_confidence` 0), as
`benches/speed_benchmark.rs` times it, best of 5:

| | Threads | Time | Sequences/s |
|---|---:|---:|---:|
| DuckDB extension | 1 | 1.29 s | 7,751 |
| DuckDB extension | 48 | 0.26 s | 38,088 |
| Polars plugin | 48 | 0.046 s | 219,429 |

**The inputs of `benches/bench_polars.py`**, with the default `min_confidence`, best of 5 runs
(3 for the 10k sample):

| Input | Rows | DuckDB | Polars | DuckDB / Polars |
|---|---:|---:|---:|---:|
| ab_H_imgt | 2,452 | 78 ms | 9 ms | 8.29x |
| ab_K_imgt | 1,485 | 41 ms | 5 ms | 7.45x |
| ab_L_imgt | 371 | 16 ms | 2 ms | 7.33x |
| ab_H_kabat | 2,452 | 75 ms | 9 ms | 8.08x |
| ab_K_kabat | 1,485 | 39 ms | 5 ms | 7.22x |
| ab_L_kabat | 371 | 15 ms | 2 ms | 7.11x |
| tcr_A_imgt | 865 | 25 ms | 3 ms | 7.72x |
| tcr_B_imgt | 934 | 27 ms | 3 ms | 7.82x |
| tcr_G_imgt | 25 | 5 ms | 1 ms | 6.53x |
| tcr_D_imgt | 23 | 4 ms | 1 ms | 6.61x |
| 10k sample, IGH | 10,000 | 157 ms | 26 ms | 5.99x |
| 10k sample, IGH/IGK/IGL | 10,000 | 219 ms | 33 ms | 6.67x |
| 10k sample, TRA/TRB/TRG/TRD | 10,000 | 84 ms | 29 ms | 2.91x |
| 10k sample, all chains | 10,000 | 283 ms | 63 ms | 4.50x |

On 48 threads the extension is 4 to 13 times slower than the Polars plugin up to 100,000
sequences, 1.1 to 1.3 times at a million, and the only one of the two to number ten million. It
gains 4.9 times from 48 threads over one on `SRR_HKL_10k`, and numbering is no longer what limits
it. Not yet profiled; the likely causes, in `parallel.rs`: a chunk of 2,048 rows is split into
blocks of 64, so no more than 32 of the 48 threads number it; each chunk's output is written on
one thread while the others wait; and below DuckDB's row group size (about 122,880 rows) the
chunks run one after another. The smallest inputs also take a few ms however few their rows,
which looks like a fixed cost per query (planning, the `CREATE TABLE AS` the benchmarks write to,
building the annotator at bind).

## Platforms

The extension builds for every platform DuckDB's extensions ship for: `linux_amd64`, `linux_arm64`,
`linux_amd64_musl`, `linux_arm64_musl`, `osx_amd64`, `osx_arm64`, `windows_amd64`, `windows_arm64`
(MSVC, with the C runtime linked statically, in `.cargo/config.toml`) and `wasm_mvp`, `wasm_eh`,
`wasm_threads`. The library has no C or C++ dependencies, so only a Rust toolchain per target is
needed (and Emscripten for Wasm: `make release DUCKDB_PLATFORM=wasm_mvp` links the static library with
`emcc`). On musl the library links the C runtime dynamically, as a cdylib needs.

DuckDB-Wasm has no threads unless built with them, so there a chunk is numbered on the calling
thread: `parallel.rs` starts its helper threads fallibly and the threads that did start take their
blocks. `.github/workflows/duckdb-targets.yml` builds every platform, and runs the tests where the
runner can.

`task test-duckdb` (from the repository root) runs every test: the Rust tests, the SQLLogicTests in
`test/sql`, the fixtures and the Polars plugin (`bench/bench.py --skip-speed`), and the Wasm build in
DuckDB-Wasm. For that last one, `task test-duckdb-wasm` builds `wasm_eh`, serves it from a local
extension repository, `INSTALL`s and `LOAD`s it in DuckDB-Wasm under Node, and runs its functions
(`test/wasm/test_wasm.mjs`). It needs Emscripten and Node, and
`rustup target add wasm32-unknown-emscripten`. Two versions must agree:

- Emscripten: 6.0.9, the version DuckDB-Wasm is built with. A Wasm side module is linked to its main
  module, which the Emscripten version changes.
- `@duckdb/duckdb-wasm` in `test/wasm/package.json`: a build of exactly `TARGET_DUCKDB_VERSION`
  (`select version()` says which), since a C API extension only loads in the DuckDB it was built for.

When `TARGET_DUCKDB_VERSION` moves, move that pin to a DuckDB-Wasm build of the new version. Node runs
`wasm_eh`; `wasm_mvp` and `wasm_threads` are built in CI but not loaded.

## Layout

- `crates/core`: the functions; `function.rs` holds what they share (signature, bind, exec),
  `numbering.rs` and `segmentation.rs` the four functions, and `parallel.rs` how a chunk is split
  between threads
- `crates/native`: the loadable library, with the extension's entrypoint
- `crates/wasm`: the same entrypoint as a static library (`libimmunum.a`), which `emcc` links for DuckDB-Wasm
- `test/sql`: SQLLogicTests
- `extension-ci-tools`: DuckDB's build and test makefiles, a submodule
