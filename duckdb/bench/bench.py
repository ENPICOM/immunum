"""Correctness and speed of the immunum DuckDB extension, on the sequences immunum benchmarks on.

Correctness:
  1. Accuracy against the numbered fixtures, as `src/bin/benchmark.rs` reports it in
     BENCHMARKS.toml: each fixture numbered with its own chain and scheme, min_confidence 0.
  2. Agreement with the Polars plugin, field for field, for all four functions over every
     fixture and fixtures/SRR_HKL_10k.fasta.

Speed:
  3. fixtures/SRR_HKL_10k.fasta with IGH/IGK/IGL and IMGT, as benches/speed_benchmark.rs times it,
     on one thread and on all of them, next to the Polars plugin.
  4. Each fixture and the 10,000-sequence sample of benches/bench_polars.py, next to the Polars
     plugin.

Run from the repository root, after `make release` in duckdb/ and with the Python package built:

    uv run --with duckdb==2.0.0 --with pyarrow python duckdb/bench/bench.py

It exits with 1 when a correctness check fails. `--output` writes the correctness checks to a CSV,
a row per fixture and per comparison; `task benchmark-duckdb-correctness` writes
resources/benchmark_results/results_duckdb_correctness.csv.
"""

from __future__ import annotations

import argparse
import csv
import os
import statistics
import time
import tomllib
from pathlib import Path

import duckdb
import polars as pl

import immunum.polars as imp

ROOT = Path(__file__).resolve().parents[2]
FIXTURES = ROOT / "fixtures" / "validation"
SRR = ROOT / "fixtures" / "SRR_HKL_10k.fasta"
EXTENSION = ROOT / "duckdb" / "build" / "release" / "immunum.duckdb_extension"

# The columns of the correctness CSV; each check fills its own
CORRECTNESS_COLUMNS = [
    "check",
    "input",
    "chains",
    "scheme",
    "function",
    "min_confidence",
    "sequences",
    "perfect_sequences",
    "perfect_pct",
    "overall_accuracy",
    "expected_perfect_pct",
    "expected_overall_accuracy",
    "differing",
    "ok",
]

# As src/bin/benchmark.rs
ACCURACY_FIXTURES = {
    "imgt": ["H", "K", "L", "A", "B", "G", "D"],
    "kabat": ["H", "K", "L"],
    "martin": ["H", "K", "L"],
    "chothia": ["H", "K", "L"],
    "aho": ["H", "K", "L"],
}
CHAIN_NAMES = {
    "H": "IGH",
    "K": "IGK",
    "L": "IGL",
    "A": "TRA",
    "B": "TRB",
    "G": "TRG",
    "D": "TRD",
}

# As benches/bench_polars.py
SPEED_FIXTURES = [
    ("ab_H_imgt", ["IGH"], "IMGT"),
    ("ab_K_imgt", ["IGK"], "IMGT"),
    ("ab_L_imgt", ["IGL"], "IMGT"),
    ("ab_H_kabat", ["IGH"], "Kabat"),
    ("ab_K_kabat", ["IGK"], "Kabat"),
    ("ab_L_kabat", ["IGL"], "Kabat"),
    ("tcr_A_imgt", ["TRA"], "IMGT"),
    ("tcr_B_imgt", ["TRB"], "IMGT"),
    ("tcr_G_imgt", ["TRG"], "IMGT"),
    ("tcr_D_imgt", ["TRD"], "IMGT"),
]
SAMPLE_CHAINS = {
    "IGH-IMGT": ["IGH"],
    "all_IG-IMGT": ["IGH", "IGK", "IGL"],
    "all_TR-IMGT": ["TRA", "TRB", "TRG", "TRD"],
    "all-IMGT": ["IGH", "IGK", "IGL", "TRA", "TRB", "TRG", "TRD"],
}

FUNCTIONS = {
    "immunum_number": imp.number,
    "immunum_segment": imp.segment,
    "immunum_number_domains": imp.number_domains,
    "immunum_segment_domains": imp.segment_domains,
}


def connect(threads: int | None = None) -> duckdb.DuckDBPyConnection:
    # DuckDB's default is a thread per CPU
    con = duckdb.connect(
        config={
            "allow_unsigned_extensions": True,
            "threads": threads or os.cpu_count() or 1,
        }
    )
    con.execute(f"LOAD '{EXTENSION}'")
    return con


def sql_call(
    function: str, chains: list[str], scheme: str, min_confidence: float | None
) -> str:
    args = f"sequence, {chains!r}, '{scheme}'"
    if min_confidence is not None:
        args += f", {min_confidence}"
    return f"{function}({args})"


def fasta_sequences(path: Path) -> list[str]:
    return [
        line.strip()
        for line in path.open()
        if line.strip() and not line.startswith(">")
    ]


def load_fixture(path: Path) -> tuple[list[str], list[list[str]]]:
    """The sequences and expected positions of a fixture, read as `load_validation_csv` reads it."""
    lines = path.read_text().splitlines()
    headers = lines[0].split(",")[3:]
    sequences, expected = [], []
    for line in lines[1:]:
        fields = line.split(",")
        if len(fields) < 3:
            continue
        sequences.append(fields[1])
        expected.append(
            [
                headers[i]
                for i, field in enumerate(fields[3:])
                if field and i < len(headers)
            ]
        )
    return sequences, expected


# ── 1. Accuracy ──────────────────────────────────────────────────────────────


def accuracy(records: list[dict]) -> bool:
    print("## 1. Accuracy against the numbered fixtures (as BENCHMARKS.toml)\n")
    reference = tomllib.loads((ROOT / "BENCHMARKS.toml").read_text())
    con = connect()
    all_match = True
    started = time.perf_counter()
    print(
        "| Scheme | Chain | Sequences | Perfect % | Accuracy % | BENCHMARKS.toml | Match |"
    )
    print("|---|---|---:|---:|---:|---|---|")
    for scheme, chains in ACCURACY_FIXTURES.items():
        for chain in chains:
            prefix = "tcr" if chain in "ABGD" else "ab"
            sequences, expected = load_fixture(
                FIXTURES / f"{prefix}_{chain}_{scheme}.csv"
            )
            con.execute(
                "CREATE OR REPLACE TABLE s AS SELECT unnest(?) AS sequence", [sequences]
            )
            call = sql_call("immunum_number", [CHAIN_NAMES[chain]], scheme, 0.0)
            # `unnest(?)` keeps the list's order, and so does a projection over it
            rows = con.execute(
                f"SELECT n.error, list_transform(n.numbering, lambda r: r.position) "
                f"FROM (SELECT {call} AS n FROM s)"
            ).fetchall()
            assert len(rows) == len(sequences)
            total = correct = perfect = 0
            for (error, positions), want in zip(rows, expected):
                if error is not None:
                    raise RuntimeError(f"{scheme} {chain}: {error}")
                hits = sum(
                    1
                    for i, got in enumerate(positions)
                    if i < len(want) and got == want[i]
                )
                total += len(want)
                correct += hits
                perfect += hits == len(want)
            perfect_pct = round(perfect / len(sequences) * 100, 2)
            accuracy_pct = round(correct / total * 100, 2)
            ref = reference[scheme][chain]
            match = (
                ref["total_sequences"] == len(sequences)
                and ref["perfect_sequences"] == perfect
                and ref["perfect_pct"] == perfect_pct
                and ref["overall_accuracy"] == accuracy_pct
            )
            all_match &= match
            records.append(
                {
                    "check": "accuracy",
                    "input": f"{prefix}_{chain}_{scheme}",
                    "chains": CHAIN_NAMES[chain],
                    "scheme": scheme,
                    "function": "immunum_number",
                    "min_confidence": 0.0,
                    "sequences": len(sequences),
                    "perfect_sequences": perfect,
                    "perfect_pct": perfect_pct,
                    "overall_accuracy": accuracy_pct,
                    "expected_perfect_pct": ref["perfect_pct"],
                    "expected_overall_accuracy": ref["overall_accuracy"],
                    "ok": match,
                }
            )
            print(
                f"| {scheme} | {chain} | {len(sequences)} | {perfect_pct:.2f} | {accuracy_pct:.2f} "
                f"| {ref['perfect_pct']:.2f} / {ref['overall_accuracy']:.2f} | {'yes' if match else 'NO'} |"
            )
    elapsed = time.perf_counter() - started
    print(
        f"\nAll 19 fixtures in {elapsed:.2f}s on {os.cpu_count()} threads; every metric matches: {all_match}\n"
    )
    return all_match


# ── 2. Agreement with the Polars plugin ──────────────────────────────────────


def agreement(records: list[dict]) -> bool:
    print("## 2. Agreement with the Polars plugin, field for field\n")
    con = connect()
    inputs = []
    for scheme, chains in ACCURACY_FIXTURES.items():
        for chain in chains:
            stem = f"{'tcr' if chain in 'ABGD' else 'ab'}_{chain}_{scheme}"
            sequences = load_fixture(FIXTURES / f"{stem}.csv")[0]
            inputs.append((stem, sequences, [CHAIN_NAMES[chain]], scheme))
    srr = fasta_sequences(SRR)
    inputs += [
        ("SRR_HKL_10k, IG", srr, ["IGH", "IGK", "IGL"], "IMGT"),
        ("SRR_HKL_10k, all chains", srr, list(CHAIN_NAMES.values()), "IMGT"),
    ]
    all_equal = True
    rows = differing = 0
    for name, sequences, chains, scheme in inputs:
        df = pl.DataFrame({"sequence": sequences})
        con.execute("CREATE OR REPLACE TABLE s AS SELECT * FROM df")
        for function, polars_function in FUNCTIONS.items():
            for min_confidence in [None, 0.0]:
                theirs = df.select(
                    polars_function(
                        "sequence",
                        chains=chains,
                        scheme=scheme,
                        min_confidence=min_confidence,
                    ).alias("r")
                )
                ours = con.sql(
                    f"SELECT {sql_call(function, chains, scheme, min_confidence)} AS r FROM s"
                ).pl()
                equal = ours.schema == theirs.schema and ours.equals(theirs)
                bad = 0
                if not equal:
                    all_equal = False
                    bad = (
                        len(sequences)
                        if ours.schema != theirs.schema
                        else ours.with_row_index()
                        .filter(pl.col("r").ne_missing(theirs["r"]))
                        .height
                    )
                    differing += bad
                records.append(
                    {
                        "check": "agreement",
                        "input": name,
                        "chains": ",".join(chains),
                        "scheme": scheme,
                        "function": function,
                        "min_confidence": min_confidence,
                        "sequences": len(sequences),
                        "differing": bad,
                        "ok": equal,
                    }
                )
                if not equal:
                    print(
                        f"- DIFFERS: {name} {function} min_confidence={min_confidence}: {bad} rows"
                    )
                rows += len(sequences)
    print(
        f"{len(inputs)} inputs x {len(FUNCTIONS)} functions x 2 min_confidence: {rows} rows compared, "
        f"{differing} differ; schemas and values identical: {all_equal}\n"
    )
    return all_equal


# ── 3 & 4. Speed ─────────────────────────────────────────────────────────────


def timed(run, rounds: int) -> tuple[float, float]:
    run()  # warm-up, as the first call builds the annotator and loads matrices
    times = []
    for _ in range(rounds):
        started = time.perf_counter()
        run()
        times.append(time.perf_counter() - started)
    return min(times), statistics.mean(times)


def duckdb_run(con, chains, scheme, min_confidence):
    query = (
        "CREATE OR REPLACE TEMP TABLE out AS "
        f"SELECT {sql_call('immunum_number', chains, scheme, min_confidence)} AS numbered FROM s"
    )
    return lambda: con.execute(query)


def polars_run(df, chains, scheme, min_confidence):
    expr = imp.number(
        "sequence", chains=chains, scheme=scheme, min_confidence=min_confidence
    )
    return lambda: df.select(expr.alias("numbered"))


def fmt(t: tuple[float, float]) -> str:
    return f"{t[0] * 1000:,.0f} / {t[1] * 1000:,.0f}"


def speed_srr(rounds: int) -> None:
    print(
        "## 3. fixtures/SRR_HKL_10k.fasta, IGH/IGK/IGL, IMGT, min_confidence 0 (as speed_benchmark.rs)\n"
    )
    df = pl.DataFrame({"sequence": fasta_sequences(SRR)})
    print("| Engine | Threads | min / mean (ms) | Sequences/s |")
    print("|---|---:|---:|---:|")
    chains = ["IGH", "IGK", "IGL"]
    for threads in [1, os.cpu_count()]:
        con = connect(threads)
        con.execute("CREATE TABLE s AS SELECT * FROM df")
        t = timed(duckdb_run(con, chains, "IMGT", 0.0), rounds)
        print(f"| DuckDB extension | {threads} | {fmt(t)} | {df.height / t[0]:,.0f} |")
    t = timed(polars_run(df, chains, "IMGT", 0.0), rounds)
    print(f"| Polars plugin | {os.cpu_count()} | {fmt(t)} | {df.height / t[0]:,.0f} |")
    print()


def speed_polars_suite(fixture_rounds: int, sample_rounds: int) -> None:
    print("## 4. The benches/bench_polars.py inputs, min_confidence default (0.5)\n")
    con = connect()
    print(
        "| Input | Rows | DuckDB min / mean (ms) | Polars min / mean (ms) | DuckDB / Polars |"
    )
    print("|---|---:|---:|---:|---:|")

    def row(name, df, chains, scheme, rounds):
        con.execute("CREATE OR REPLACE TABLE s AS SELECT * FROM df")
        ours = timed(duckdb_run(con, chains, scheme, None), rounds)
        theirs = timed(polars_run(df, chains, scheme, None), rounds)
        print(
            f"| {name} | {df.height:,} | {fmt(ours)} | {fmt(theirs)} | {ours[0] / theirs[0]:.2f}x |"
        )

    for stem, chains, scheme in SPEED_FIXTURES:
        df = pl.read_csv(FIXTURES / f"{stem}.csv", columns=["sequence"])
        row(stem, df, chains, scheme, fixture_rounds)
    sample = pl.concat(
        [
            pl.read_csv(FIXTURES / f"{stem}.csv", columns=["sequence"])
            for stem, *_ in SPEED_FIXTURES
        ]
    ).sample(n=10_000, with_replacement=True, seed=42)
    for name, chains in SAMPLE_CHAINS.items():
        row(f"10k sample, {name}", sample, chains, "IMGT", sample_rounds)
    print()


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--skip-speed", action="store_true")
    parser.add_argument("--skip-correctness", action="store_true")
    parser.add_argument(
        "--output", type=Path, help="write the correctness checks to this CSV"
    )
    args = parser.parse_args()

    print(
        f"DuckDB {duckdb.__version__}, Polars {pl.__version__}, {os.cpu_count()} CPUs\n"
    )
    ok = True
    if not args.skip_correctness:
        records: list[dict] = []
        ok &= accuracy(records)
        ok &= agreement(records)
        if args.output:
            with args.output.open("w", newline="") as file:
                writer = csv.DictWriter(file, CORRECTNESS_COLUMNS, lineterminator="\n")
                writer.writeheader()
                writer.writerows(records)
            print(f"Wrote {len(records)} checks to {args.output}")
    if not args.skip_speed:
        speed_srr(rounds=5)
        speed_polars_suite(fixture_rounds=5, sample_rounds=3)
    raise SystemExit(0 if ok else 1)


if __name__ == "__main__":
    main()
