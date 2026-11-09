"""Speed by input size: 100 to 1,000,000 antibody heavy chains, immunum builds and engines side by side.

The sequences are those `benches/bench_comparison.py` times: `fixtures/validation/ab_H_imgt.csv`,
sampled with replacement to each size (one sample per size, seed 42, shared by every engine and
attempt). Each engine numbers them with IMGT and min_confidence 0, as there, with the chains `IGH`
and `IGH, IGK, IGL`, as numbering costs more the more chains it searches. The time is the best of
`--attempts` runs, after a warm-up run on 100 sequences.

Engines:
  native  the Python API, `Annotator.number` once per sequence, on one thread
  polars  the Polars plugin, `immunum.polars.number`, on every thread
  duckdb  the DuckDB extension at `--extension`, `immunum_number`, on every thread

An environment holds one immunum build, so run once per build, appending to one results file,
then print the table:

    venv-old/bin/python duckdb/bench/sizes.py run --label old --engines native,polars --out r.jsonl
    venv-new/bin/python duckdb/bench/sizes.py run --label new --engines native,polars,duckdb \\
        --extension duckdb/build/release/immunum.duckdb_extension --out r.jsonl
    python duckdb/bench/sizes.py report r.jsonl
"""

from __future__ import annotations

import argparse
import json
import os
import time
from collections import defaultdict
from collections.abc import Callable
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
FIXTURE = ROOT / "fixtures" / "validation" / "ab_H_imgt.csv"
SIZES = [100, 1_000, 10_000, 100_000, 1_000_000]
CHAIN_SETS = ["IGH", "IGH,IGK,IGL"]
ALL_CHAINS = "IGH,IGK,IGL,TRA,TRB,TRG,TRD"
SCHEME = "IMGT"
MIN_CONFIDENCE = 0.0
WARM_UP = 100


# Each engine takes the samples by size and the chains, prepares its input outside the timing, and
# returns what numbers the sample of a size.


def native(samples, chains):
    from immunum import Annotator

    annotator = Annotator(chains, SCHEME, MIN_CONFIDENCE)

    def run(size):
        for sequence in samples[size]:
            try:
                annotator.number(sequence)
            except ValueError:
                pass

    return run


def polars_engine(samples, chains):
    import polars as pl

    import immunum.polars as imp

    frames = {
        size: pl.DataFrame({"sequence": sequences})
        for size, sequences in samples.items()
    }
    expr = imp.number(
        "sequence", chains=chains, scheme=SCHEME, min_confidence=MIN_CONFIDENCE
    )
    return lambda size: frames[size].select(expr.alias("n"))


def duckdb_engine(extension: Path):
    import duckdb

    def make(samples, chains):
        con = duckdb.connect(config={"allow_unsigned_extensions": "true"})
        con.execute(f"LOAD '{extension}'")
        for size, sequences in samples.items():
            con.execute(
                f"CREATE TABLE s{size} AS SELECT unnest(?) AS sequence", [sequences]
            )
        call = f"immunum_number(sequence, {chains!r}, '{SCHEME}', {MIN_CONFIDENCE})"

        def run(size):
            con.execute(f"CREATE TEMP TABLE out AS SELECT {call} AS n FROM s{size}")

        # Drop the last result before the next attempt, outside the timing, so a million rows'
        # results aren't held twice
        run.reset = lambda: con.execute("DROP TABLE IF EXISTS out")
        return run

    return make


def run(args) -> None:
    import polars as pl

    import immunum

    # Each takes the samples and the chains, and returns what numbers the sample of a size
    engines: dict[
        str, Callable[[dict[int, list[str]], list[str]], Callable[[int], object]]
    ] = {
        "native": native,
        "polars": polars_engine,
    }
    if args.extension:
        engines["duckdb"] = duckdb_engine(Path(args.extension).resolve())
    full = pl.read_csv(FIXTURE, columns=["sequence"])
    samples = {
        size: full.sample(n=size, with_replacement=True, seed=42)["sequence"].to_list()
        for size in [WARM_UP, *args.sizes]
    }
    with open(args.out, "a") as out:
        for engine in args.engines.split(","):
            for chains in (chain_set.split(",") for chain_set in args.chains):
                runner = engines[engine](samples, chains)
                runner(WARM_UP)
                getattr(runner, "reset", lambda: None)()
                for size in args.sizes:
                    times = []
                    for _ in range(args.attempts):
                        getattr(runner, "reset", lambda: None)()
                        started = time.perf_counter()
                        runner(size)
                        times.append(time.perf_counter() - started)
                    record = {
                        "label": args.label,
                        "engine": engine,
                        "chains": ",".join(chains),
                        "size": size,
                        "times": times,
                        "immunum": immunum.__file__,
                        "cpus": os.cpu_count(),
                    }
                    out.write(json.dumps(record) + "\n")
                    out.flush()
                    print(
                        f"{args.label:>4} {engine:>6} {record['chains']:>11} {size:>7,}: "
                        f"min {min(times):.4f}s",
                        flush=True,
                    )


def report(args) -> None:
    records = [json.loads(line) for line in Path(args.results).read_text().splitlines()]
    columns = list(dict.fromkeys((r["label"], r["engine"]) for r in records))
    best = defaultdict(dict)
    for r in records:
        best[(r["chains"], r["size"])][(r["label"], r["engine"])] = min(r["times"])
    for chains in dict.fromkeys(r["chains"] for r in records):
        print(
            f"\nChains {chains}: best of {len(records[0]['times'])} attempts, ms "
            f"(sequences/s in brackets)\n"
        )
        print(
            "| Sequences | "
            + " | ".join(f"{engine} ({label})" for label, engine in columns)
            + " |"
        )
        print("|---:|" + "---:|" * len(columns))
        for size in sorted({r["size"] for r in records}):
            cells = []
            for column in columns:
                t = best[(chains, size)].get(column)
                cells.append(
                    "" if t is None else f"{t * 1000:,.1f} ({size / t:,.0f}/s)"
                )
            print(f"| {size:,} | " + " | ".join(cells) + " |")


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    commands = parser.add_subparsers(required=True)
    run_parser = commands.add_parser(
        "run", help="time the engines of this environment's build"
    )
    run_parser.add_argument(
        "--label", required=True, help="the build's name in the table, e.g. old"
    )
    run_parser.add_argument("--engines", default="native,polars")
    run_parser.add_argument("--extension", help="the immunum.duckdb_extension to time")
    run_parser.add_argument("--sizes", type=int, nargs="+", default=SIZES)
    run_parser.add_argument("--attempts", type=int, default=5)
    run_parser.add_argument(
        "--chains",
        nargs="+",
        default=CHAIN_SETS,
        help=f"chain sets, comma-separated, e.g. IGH {ALL_CHAINS}",
    )
    run_parser.add_argument("--out", required=True, help="results file, appended to")
    run_parser.set_defaults(func=run)
    report_parser = commands.add_parser("report", help="print the results as tables")
    report_parser.add_argument("results")
    report_parser.set_defaults(func=report)
    args = parser.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
