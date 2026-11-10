"""Speed by input size: the DuckDB extension, the Python API and the Polars plugin, 100 to 1M sequences.

The sequences are those `benches/bench_comparison.py` times: `fixtures/validation/ab_H_imgt.csv`,
sampled with replacement to each size (one sample per size, seed 42, shared by every tool and
attempt). Each tool numbers them with IMGT and min_confidence 0, as there, with each of
`--chains`: by default `IGH`, `IGH, IGK, IGL` and all seven chains, as numbering costs more the
more chains it searches. Every attempt follows a warm-up run on 100 sequences, and
the report gives the best of them.

Tools, named as in `bench_comparison.py`:
  immunum_singlethreaded  the Python API, `Annotator.number` once per sequence, on one thread
  immunum_multithreaded   the Polars plugin, `immunum.polars.number`, on every thread
  immunum_duckdb          the DuckDB extension at `--extension`, `immunum_number`, on every thread

The results file is a CSV of one row per attempt (`build, tool, chains, sample_size, round,
time_s`), appended to, so builds can be compared: an environment holds one immunum build, so run
once per build with its own `--build`, then print the tables. `task benchmark-duckdb-speed` runs
the current build into resources/benchmark_results/results_duckdb_speed.csv.

    venv-old/bin/python duckdb/bench/sizes.py run --build old --out r.csv
    venv-new/bin/python duckdb/bench/sizes.py run --build new \\
        --extension duckdb/build/release/immunum.duckdb_extension --out r.csv
    python duckdb/bench/sizes.py report r.csv
"""

from __future__ import annotations

import argparse
import csv
import time
from collections import defaultdict
from collections.abc import Callable
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
FIXTURE = ROOT / "fixtures" / "validation" / "ab_H_imgt.csv"
SIZES = [100, 1_000, 10_000, 100_000, 1_000_000]
ALL_CHAINS = "IGH,IGK,IGL,TRA,TRB,TRG,TRD"
CHAIN_SETS = ["IGH", "IGH,IGK,IGL", ALL_CHAINS]
SCHEME = "IMGT"
MIN_CONFIDENCE = 0.0
WARM_UP = 100
COLUMNS = ["build", "tool", "chains", "sample_size", "round", "time_s"]

# A tool takes the samples by size and the chains, prepares its input outside the timing, and
# returns what numbers the sample of a size. It may carry a `reset`, run before each attempt and
# outside the timing.
Tool = Callable[[dict[int, list[str]], list[str]], Callable[[int], object]]


def singlethreaded(samples, chains):
    from immunum import Annotator

    annotator = Annotator(chains, SCHEME, MIN_CONFIDENCE)

    def run(size):
        for sequence in samples[size]:
            try:
                annotator.number(sequence)
            except ValueError:
                pass

    return run


def multithreaded(samples, chains):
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


def in_duckdb(extension: Path) -> Tool:
    import duckdb

    def make(samples, chains):
        con = duckdb.connect(config={"allow_unsigned_extensions": True})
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

    tools: dict[str, Tool] = {
        "immunum_multithreaded": multithreaded,
        "immunum_singlethreaded": singlethreaded,
    }
    if args.extension:
        tools = {"immunum_duckdb": in_duckdb(Path(args.extension).resolve()), **tools}
    selected = args.tools or list(tools)
    full = pl.read_csv(FIXTURE, columns=["sequence"])
    samples = {
        size: full.sample(n=size, with_replacement=True, seed=42)["sequence"].to_list()
        for size in [WARM_UP, *args.sizes]
    }
    out = Path(args.out)
    new_file = not out.exists() or out.stat().st_size == 0
    with out.open("a", newline="") as file:
        writer = csv.writer(file, lineterminator="\n")
        if new_file:
            writer.writerow(COLUMNS)
        for tool in selected:
            for chains in (chain_set.split(",") for chain_set in args.chains):
                runner = tools[tool](samples, chains)
                reset = getattr(runner, "reset", lambda: None)
                runner(WARM_UP)
                for size in args.sizes:
                    times = []
                    for attempt in range(args.attempts):
                        reset()
                        started = time.perf_counter()
                        runner(size)
                        times.append(time.perf_counter() - started)
                        writer.writerow(
                            [
                                args.build,
                                tool,
                                ",".join(chains),
                                size,
                                attempt,
                                times[-1],
                            ]
                        )
                    file.flush()
                    print(
                        f"{args.build} {tool:>22} {','.join(chains):>27} {size:>9,}: "
                        f"best {min(times):.4f}s",
                        flush=True,
                    )
                reset()


def report(args) -> None:
    with open(args.results, newline="") as file:
        rows = list(csv.DictReader(file))
    columns = list(dict.fromkeys((r["build"], r["tool"]) for r in rows))
    attempts = defaultdict(list)
    for r in rows:
        key = (r["chains"], int(r["sample_size"]), (r["build"], r["tool"]))
        attempts[key].append(float(r["time_s"]))
    builds = {build for build, _ in columns}
    for chains in dict.fromkeys(r["chains"] for r in rows):
        print(f"\nChains {chains}: the best attempt, in ms (sequences/s in brackets)\n")
        names = [
            tool if len(builds) == 1 else f"{tool} ({build})" for build, tool in columns
        ]
        print("| Sequences | " + " | ".join(names) + " |")
        print("|---:|" + "---:|" * len(columns))
        for size in sorted({int(r["sample_size"]) for r in rows}):
            cells = []
            for column in columns:
                times = attempts.get((chains, size, column))
                best = min(times) if times else None
                cells.append(
                    "" if best is None else f"{best * 1000:,.1f} ({size / best:,.0f}/s)"
                )
            print(f"| {size:,} | " + " | ".join(cells) + " |")


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    commands = parser.add_subparsers(required=True)
    run_parser = commands.add_parser(
        "run", help="time the tools of this environment's build"
    )
    run_parser.add_argument(
        "--build", default="current", help="the build's name in the results, e.g. old"
    )
    run_parser.add_argument(
        "--tools",
        nargs="+",
        help="the tools to time: by default all, immunum_duckdb only with --extension",
    )
    run_parser.add_argument("--extension", help="the immunum.duckdb_extension to time")
    run_parser.add_argument("--sizes", type=int, nargs="+", default=SIZES)
    run_parser.add_argument("--attempts", type=int, default=7)
    run_parser.add_argument(
        "--chains",
        nargs="+",
        default=CHAIN_SETS,
        help="chain sets, each comma-separated",
    )
    run_parser.add_argument("--out", required=True, help="results CSV, appended to")
    run_parser.set_defaults(func=run)
    report_parser = commands.add_parser("report", help="print the results as tables")
    report_parser.add_argument("results")
    report_parser.set_defaults(func=report)
    args = parser.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
