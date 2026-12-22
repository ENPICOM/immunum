"""
Comparison of immunum with antpack, ANARCI and GRACER: accuracy and speed.

Every tool runs through its Python API with its default settings, once per runner:

- immunum: `Annotator.number` in a loop / the `immunum.polars` expression; `number_domains` for
  accuracy, so a full chain's domains are all found, as the other tools find them
- antpack: `SingleChainAnnotator.analyze_seqs` / the same, split over a process pool
- ANARCI: `anarci(..., ncpu=1)` / `run_anarci(..., ncpu=<cores>)`
- GRACER: `gracer.number(..., ncpu=1)` / `ncpu=<cores>`, with its default HMMER backend and, for
  speed, its NW backend too. Its germline database must be built first:
  `gracer db build --preset vertebrate --preset tcr`

`accuracy` numbers every domain of the IMGT/3Dstructure-DB reference set
(fixtures/validation/imgt3d) on one core, alone and inside its full chain, restricted to the
domain's chain type, and scores each tool residue by residue against IMGT's numbering. In a full
chain, the domain a tool finds that overlaps the reference domain most is scored. It writes one row
per tool, chain and input, and each tool's numbering of every domain for `disputes`, which groups
the residues where IMGT disagrees with the tools into patterns to review the reference by.

`speed` times every runner on one core and on every core. Only the numbering is timed: building
annotators and starting immunum's and antpack's thread or process pools happen before the clock
starts. ANARCI's and GRACER's parallel modes are the exception, because they start their own
process pools on every call.

Run with:
    task benchmark-accuracy      # accuracy on the IMGT/3Dstructure-DB set
    task benchmark-speed         # time against batch size, IGH
    task benchmark-headline      # 10,000 NGS sequences, mixed H/K/L
    task benchmark-disputes      # where IMGT disagrees with the tools
"""

from __future__ import annotations

import csv
import ctypes
import gc
import hashlib
import math
import multiprocessing
import multiprocessing.pool
import os
import platform
import re
import signal
import sys
import time
from collections import Counter, defaultdict
from collections.abc import Callable, Iterator
from contextlib import AbstractContextManager, contextmanager
from dataclasses import dataclass
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path
from typing import Annotated, Any, NamedTuple, Optional

import polars
import psutil
import typer

import immunum.polars as imp
from immunum import Annotator

ROOT = Path(__file__).parent.parent
VALIDATION = ROOT / "fixtures" / "validation"
IMGT3D = VALIDATION / "imgt3d" / "domains.tsv"
# The sequences the speed runs sample when no FASTA is given
SPEED_SEQUENCES = VALIDATION / "anarci_antpack" / "domains.tsv"
RESULTS = ROOT / "resources" / "benchmark_results"
PREDICTIONS = ROOT / ".cache" / "benchmark" / "predictions"
SEED = 42

AB_CHAINS = {"H", "K", "L"}
TOOLS = ("immunum", "antpack", "anarci", "gracer")

# Cores the benchmark may use: the affinity mask, not the machine, so `taskset` limits it
NCPU = (
    len(os.sched_getaffinity(0))
    if hasattr(os, "sched_getaffinity")
    else os.cpu_count() or 1
)

# IMGT regions, by the last position of each
IMGT_REGIONS = [
    ("FR1", 26),
    ("CDR1", 38),
    ("FR2", 55),
    ("CDR2", 65),
    ("FR3", 104),
    ("CDR3", 117),
    ("FR4", 128),
]


class Domain(NamedTuple):
    """A domain a tool found: its first and last residue in the input, and the label of each of
    its residues by index in the input"""

    start: int
    end: int
    labels: dict[int, str]


def _region(label: str) -> str:
    n = int(re.match(r"\d+", label).group())  # type: ignore[union-attr]
    return next((name for name, last in IMGT_REGIONS if n <= last), "FR4")


def _anarci_style_domain(numbering: list, start: int) -> Domain:
    """ANARCI and GRACER number as `((position, insertion), residue)` from `start`, `-` a gap."""
    labels, i = {}, start
    for (number, insertion), aa in numbering:
        if aa != "-":
            labels[i] = f"{number}{insertion.strip()}"
            i += 1
    return Domain(start, i - 1, labels)


def _immunum_domain(start: Optional[int], numbering: Optional[Any]) -> list[Domain]:
    """A Python result's `numbering` dict, or a Polars result's list of structs, in residue order"""
    if numbering is None or start is None:
        return []
    positions = (
        list(numbering)
        if isinstance(numbering, dict)
        else [r["position"] for r in numbering]
    )
    return [
        Domain(
            start,
            start + len(positions) - 1,
            {start + k: p for k, p in enumerate(positions)},
        )
    ]


# ---------------------------------------------------------------------------
# Runners
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class Runner:
    name: str
    """`<tool>_singlethreaded` / `<tool>` on one core, `_multithreaded` / `_parallel` on all."""
    prepare: Callable[[list[str]], AbstractContextManager[Callable[[], Any]]]
    """Untimed set-up for one batch; yields the call that is timed."""
    extract: Callable[[Any, list[str]], list[list[Domain]]]
    """Turns the call's result into the domains found in each sequence, none where it failed."""
    speed: bool = True
    """Whether `speed` times it"""
    accuracy: bool = False
    """Whether `accuracy` scores it: one runner per tool, on one core"""


def _immunum_runners(chains: set[str]) -> list[Runner]:
    chain_list = sorted(chains)

    @contextmanager
    def single(seqs: list[str]) -> Iterator[Callable[[], Any]]:
        annotator = Annotator(chains=chain_list, scheme="IMGT")
        yield lambda: [annotator.number(s) for s in seqs]

    @contextmanager
    def domains(seqs: list[str]) -> Iterator[Callable[[], Any]]:
        annotator = Annotator(chains=chain_list, scheme="IMGT")
        yield lambda: [annotator.number_domains(s) for s in seqs]

    @contextmanager
    def multi(seqs: list[str]) -> Iterator[Callable[[], Any]]:
        df = polars.DataFrame({"sequence": seqs})
        expr = imp.number(
            polars.col("sequence"), chains=chain_list, scheme="IMGT"
        ).alias("n")
        # Polars' thread pool started and its threads' alignment buffers allocated, as antpack's
        # workers are started and warmed before the clock starts
        df.head(NCPU * 4).select(expr)
        yield lambda: df.select(expr)

    def extract_multi(result: polars.DataFrame, _seqs: list[str]) -> list[list[Domain]]:
        rows = result.get_column("n").struct.unnest()
        return [
            _immunum_domain(start, numbering)
            for start, numbering in zip(rows["query_start"], rows["numbering"])
        ]

    return [
        Runner(
            "immunum_singlethreaded",
            single,
            lambda results, _seqs: [
                _immunum_domain(r.query_start, r.numbering) for r in results
            ],
        ),
        Runner("immunum_multithreaded", multi, extract_multi),
        Runner(
            "immunum",
            domains,
            lambda results, _seqs: [
                [d for r in found for d in _immunum_domain(r.query_start, r.numbering)]
                for found in results
            ],
            speed=False,
            accuracy=True,
        ),
    ]


_antpack_annotator: Any = None


def _antpack_init(chains: list[str]) -> None:
    from antpack import SingleChainAnnotator  # type: ignore[import]

    global _antpack_annotator
    _antpack_annotator = SingleChainAnnotator(chains, scheme="imgt")


def _antpack_number(seqs: list[str]) -> list:
    return _antpack_annotator.analyze_seqs(seqs)


@contextmanager
def _frozen_heap() -> Iterator[None]:
    """Keep the harness's objects out of a forked worker's garbage collection, so the worker shares
    their memory instead of copying it: a collection touches every object it tracks. Without this,
    AntPack's 32 workers on a million sequences ran a 125 GB machine out of memory."""
    gc.collect()
    gc.freeze()
    try:
        yield
    finally:
        gc.unfreeze()


def _antpack_runners(chains: set[str]) -> list[Runner]:
    from antpack import SingleChainAnnotator  # type: ignore[import]

    chain_list = sorted(chains)

    @contextmanager
    def single(seqs: list[str]) -> Iterator[Callable[[], Any]]:
        annotator = SingleChainAnnotator(chain_list, scheme="imgt")
        yield lambda: annotator.analyze_seqs(seqs)

    @contextmanager
    def parallel(seqs: list[str]) -> Iterator[Callable[[], Any]]:
        # Four chunks per worker, so the fast cores of a hybrid CPU don't wait on the slow ones
        size = max(1, math.ceil(len(seqs) / (NCPU * 4)))
        chunks = [seqs[i : i + size] for i in range(0, len(seqs), size)]
        # Forked workers, Python's default on Linux before 3.14 and what AntPack's users got:
        # forkserver workers averaged 0.19 s on the 10,000 headline sequences against fork's
        # 0.13 s. A forked worker inherits the harness's heap, which is why `speed` frees each
        # tool's results before the next tool runs.
        with (
            _frozen_heap(),
            multiprocessing.get_context("fork").Pool(
                NCPU, initializer=_antpack_init, initargs=(chain_list,)
            ) as pool,
        ):
            pool.map(
                _antpack_number, [["EVQLVESGGG"]] * NCPU * 4
            )  # workers up and ready
            yield lambda: [
                r for chunk in pool.map(_antpack_number, chunks) for r in chunk
            ]

    def extract(raw: list, _seqs: list[str]) -> list[list[Domain]]:
        # One label per residue of the input, "-" where the residue isn't numbered
        found: list[list[Domain]] = []
        for labels, _identity, chain, err in raw:
            numbered = {i: p for i, p in enumerate(labels) if p != "-"}
            found.append(
                []
                if err or chain not in chains or not numbered
                else [Domain(min(numbered), max(numbered), numbered)]
            )
        return found

    return [
        Runner("antpack", single, extract, accuracy=True),
        Runner("antpack_parallel", parallel, extract),
    ]


def _anarci_runners(chains: set[str]) -> list[Runner]:
    from anarci import anarci, run_anarci  # type: ignore[import]

    @contextmanager
    def single(seqs: list[str]) -> Iterator[Callable[[], Any]]:
        named = [(str(i), s) for i, s in enumerate(seqs)]
        # `ncpu` here is hmmscan's thread count
        yield lambda: anarci(named, scheme="imgt", allow=chains, ncpu=1)[0]

    @contextmanager
    def parallel(seqs: list[str]) -> Iterator[Callable[[], Any]]:
        named = [(str(i), s) for i, s in enumerate(seqs)]
        # Splits the sequences over a process pool it starts itself, one hmmscan per worker
        with _frozen_heap():
            yield lambda: run_anarci(named, scheme="imgt", allow=chains, ncpu=NCPU)[1]

    def extract(numbered: list, _seqs: list[str]) -> list[list[Domain]]:
        return [
            [_anarci_style_domain(num, start) for num, start, _end in domains or []]
            for domains in numbered
        ]

    return [
        Runner("anarci", single, extract, accuracy=True),
        Runner("anarci_parallel", parallel, extract),
    ]


def _gracer_runners(chains: set[str]) -> list[Runner]:
    from gracer import number  # type: ignore[import]

    def runner(
        backend: str, ncpu: int
    ) -> Callable[[list[str]], AbstractContextManager[Callable[[], Any]]]:
        @contextmanager
        def prepare(seqs: list[str]) -> Iterator[Callable[[], Any]]:
            # Its parallel mode starts a process pool on every call
            with _frozen_heap():
                yield lambda: list(
                    number(
                        seqs, scheme="imgt", restrict=chains, backend=backend, ncpu=ncpu
                    )
                )

        return prepare

    def extract(results: list, _seqs: list[str]) -> list[list[Domain]]:
        return [
            [
                _anarci_style_domain(d.numbering, d.start)
                for d in r.domains or []
                if d.start is not None
            ]
            for r in results
        ]

    return [
        Runner("gracer", runner("hmmer", 1), extract, accuracy=True),
        Runner("gracer_parallel", runner("hmmer", NCPU), extract),
        Runner("gracer_nw", runner("nw", 1), extract),
        Runner("gracer_nw_parallel", runner("nw", NCPU), extract),
    ]


def make_runners(chains: set[str], tools: Optional[list[str]] = None) -> list[Runner]:
    """Every runner for `chains` (one-letter codes) whose tool is installed.

    `tools` keeps the runners named exactly so or `<tool>_*`."""
    factories: list[tuple[str, Callable[[set[str]], list[Runner]]]] = [
        ("immunum", _immunum_runners),
        ("antpack", _antpack_runners),
        ("anarci", _anarci_runners),
        ("gracer", _gracer_runners),
    ]
    runners: list[Runner] = []
    for module, factory in factories:
        try:
            runners += factory(chains)
        except ImportError:
            typer.echo(f"  {module} not installed, skipping", err=True)
    if tools:
        available = [r.name for r in runners]
        runners = [
            r
            for r in runners
            if any(r.name == t or r.name.startswith(t + "_") for t in tools)
        ]
        if not runners:
            typer.echo(
                f"No runner matches --tools {' '.join(tools)}; available: "
                + ", ".join(available),
                err=True,
            )
            raise typer.Exit(1)
    return runners


def _versions() -> dict[str, str]:
    rv = {"python": platform.python_version(), "cores": str(NCPU)}
    for package in ["immunum", "antpack", "anarci", "gracer", "polars"]:
        try:
            rv[package] = version(package)
        except PackageNotFoundError:
            pass
    return rv


def _write(rows: list[dict], output: Path) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    result_df = polars.DataFrame(rows)
    if output.suffix == ".parquet":
        result_df.write_parquet(output)
    else:
        result_df.write_csv(output)


app = typer.Typer()


# ---------------------------------------------------------------------------
# Accuracy
# ---------------------------------------------------------------------------


def _load_imgt3d() -> list[dict]:
    with IMGT3D.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def _reference_sha256() -> str:
    """Checksum of the reference each tool's saved numbering was made against"""
    return hashlib.sha256(IMGT3D.read_bytes()).hexdigest()


def _labels_within(found: list[Domain], lo: int, hi: int) -> list[str]:
    """The label of each residue in [lo, hi) from the domain overlapping it most, `-` where none"""

    def overlap(d: Domain) -> int:
        return min(d.end + 1, hi) - max(d.start, lo)

    best = max(found, key=overlap, default=None)
    labels = best.labels if best and overlap(best) > 0 else {}
    return [labels.get(i, "-") for i in range(lo, hi)]


@app.command()
def accuracy(
    tools: Annotated[
        Optional[list[str]],
        typer.Option(
            help="Tools to score (repeatable): immunum, antpack, anarci, gracer"
        ),
    ] = None,
    output: Annotated[Path, typer.Option(help="Output CSV")] = RESULTS
    / "results_accuracy.csv",
) -> None:
    """Score every tool against IMGT/3Dstructure-DB, per chain and input."""
    reference = _load_imgt3d()
    by_chain: dict[str, list[dict]] = defaultdict(list)
    for row in reference:
        by_chain[row["chain"]].append(row)
    versions = _versions()
    typer.echo(", ".join(f"{k} {v}" for k, v in versions.items()))
    PREDICTIONS.mkdir(parents=True, exist_ok=True)
    reference_sha256 = _reference_sha256()
    rows: list[dict] = []

    for tool in tools or TOOLS:
        predictions: dict[tuple[str, str], list[str]] = {}
        for chain, domains in by_chain.items():
            runner = next(
                (r for r in make_runners({chain}, [tool]) if r.accuracy), None
            )
            if runner is None:
                continue
            for kind in ("domain", "full"):
                seqs = [
                    d["domain_seq" if kind == "domain" else "full_seq"] for d in domains
                ]
                starts = [
                    0 if kind == "domain" else int(d["domain_start"]) for d in domains
                ]
                typer.echo(f"{tool}: {len(seqs)} {chain} domains, {kind} input")
                with runner.prepare(seqs) as run:
                    found = runner.extract(run(), seqs)
                for d, start, f in zip(domains, starts, found):
                    predictions[(d["id"], kind)] = _labels_within(
                        f, start, start + len(d["domain_seq"])
                    )
        if not predictions:
            continue
        with (PREDICTIONS / f"{tool}.tsv").open("w") as out:
            out.write("id\tinput\tnumbering\n")
            for (id_, kind), labels in sorted(predictions.items()):
                out.write(f"{id_}\t{kind}\t{' '.join(labels)}\n")
        (PREDICTIONS / f"{tool}.reference").write_text(reference_sha256)

        # Per chain and input: domains, exact, residues, correct, and residues per region
        stats: dict[tuple[str, str], Counter] = defaultdict(Counter)
        for row in reference:
            truth = row["numbering"].split(" ")
            for kind in ("domain", "full"):
                labels = predictions.get((row["id"], kind))
                if labels is None:
                    continue
                s = stats[(row["chain"], kind)]
                same = [t == p for t, p in zip(truth, labels) if t != "-"]
                s["domains"] += 1
                s["exact"] += all(same)
                s["residues"] += len(same)
                s["correct"] += sum(same)
                for t, p in zip(truth, labels):
                    if t != "-":
                        s[f"{_region(t)}_total"] += 1
                        s[f"{_region(t)}_correct"] += t == p
        for (chain, kind), s in sorted(stats.items()):
            rows.append(
                {
                    "tool": tool,
                    "version": versions.get(tool, ""),
                    "chain": chain,
                    "input": kind,
                    "domains": s["domains"],
                    "exact": s["exact"],
                    "exact_pct": round(100 * s["exact"] / s["domains"], 2),
                    "residues_pct": round(100 * s["correct"] / s["residues"], 2),
                    **{
                        name: round(100 * s[f"{name}_correct"] / s[f"{name}_total"], 2)
                        for name, _ in IMGT_REGIONS
                        if s[f"{name}_total"]
                    },
                }
            )
            typer.echo(
                f"  {tool:8} {chain} {kind:6} {s['domains']:5} domains, "
                f"{rows[-1]['exact_pct']:6.2f}% exact, {rows[-1]['residues_pct']:6.2f}% residues"
            )
        _write(rows, output)
    typer.echo(f"\nSaved {len(rows)} rows to {output}")


@app.command()
def disputes(
    min_tools: Annotated[
        int, typer.Option(help="Tools that must agree against IMGT")
    ] = len(TOOLS),
) -> None:
    """Group the residues where IMGT disagrees with the tools into patterns, from the numbering
    `accuracy` saved, to review the reference by: residues where IMGT is outvoted by the tools
    (candidate IMGT errors or conventions), and residues where only immunum differs from IMGT and
    every other tool (immunum errors). Consecutive residues are one event, keyed on where the run
    starts."""
    rows = {r["id"]: r for r in _load_imgt3d()}
    reference_sha256 = _reference_sha256()
    preds: dict[str, dict[str, list[str]]] = {}
    for tool in TOOLS:
        path = PREDICTIONS / f"{tool}.tsv"
        if path.exists():
            made_against = PREDICTIONS / f"{tool}.reference"
            if (
                not made_against.exists()
                or made_against.read_text() != reference_sha256
            ):
                typer.echo(
                    f"The saved numbering of {tool} is from an older reference: "
                    f"run `accuracy --tools {tool}` again",
                    err=True,
                )
                raise typer.Exit(1)
            with path.open() as f:
                preds[tool] = {
                    p["id"]: p["numbering"].split(" ")
                    for p in csv.DictReader(f, delimiter="\t")
                    if p["input"] == "domain" and p["id"] in rows
                }
    tools = list(preds)
    if "immunum" not in preds:
        typer.echo("No saved numbering of immunum: run `accuracy` first", err=True)
        raise typer.Exit(1)
    others = [t for t in tools if t != "immunum"]
    if not others:
        typer.echo("No saved numbering of another tool: run `accuracy` first", err=True)
        raise typer.Exit(1)
    tables = {
        f"IMGT against at least {min_tools} tools": lambda t, calls: (
            sum(c != t for c in calls.values()) >= min_tools
            and len({c for c in calls.values() if c != t}) == 1
        ),
        "immunum alone against IMGT and the other tools": lambda t, calls: (
            calls["immunum"] != t and all(calls[o] == t for o in others)
        ),
    }
    typer.echo(f"tools: {', '.join(tools)}")
    for title, disputed in tables.items():
        events: Counter = Counter()
        examples: dict = defaultdict(list)
        domains: Counter = Counter()
        for id_, r in rows.items():
            truth = r["numbering"].split(" ")
            votes = {t: preds[t][id_] for t in tools if id_ in preds[t]}
            if len(votes) < len(tools):
                continue
            run_start, keys = None, set()
            for i, t in enumerate(truth + [None]):  # type: ignore[operator]
                hit = (
                    t is not None
                    and t != "-"
                    and disputed(t, {tool: v[i] for tool, v in votes.items()})
                )
                if hit and run_start is None:
                    run_start = i
                if not hit and run_start is not None:
                    first = truth[run_start]
                    call = Counter(
                        v[run_start] for v in votes.values() if v[run_start] != first
                    ).most_common(1)[0][0]
                    keys.add((r["chain"], _region(first), first, call, i - run_start))
                    run_start = None
            for key in keys:
                events[key] += 1
                examples[key].append(id_)
            domains[r["chain"]] += bool(keys)
        typer.echo(f"\n### {title}\n\nDomains: {dict(sorted(domains.items()))}\n")
        typer.echo(
            "| chain | region | IMGT at run start | tools | run length | domains | examples |"
        )
        typer.echo("|---|---|---|---|---:|---:|---|")
        for key, n in events.most_common(40):
            chain, reg, first, call, length = key
            typer.echo(
                f"| {chain} | {reg} | {first} | {call} | {length} | {n} "
                f"| {', '.join(examples[key][:3])} |"
            )


# ---------------------------------------------------------------------------
# Speed
# ---------------------------------------------------------------------------

_COL_W = [24, 5, 10, 9]  # tool, round, time_s, numbered


def _echo_row(vals: list[str]) -> None:
    typer.echo("  ".join(v.ljust(w) for v, w in zip(vals, _COL_W)).rstrip())


def _parse_duration(s: str) -> float:
    """Parse human-readable duration string to seconds (e.g. '1h', '30m', '90s')."""
    s = s.strip()
    for suffix, factor in (("h", 3600), ("m", 60), ("s", 1)):
        if s.endswith(suffix):
            return float(s[:-1]) * factor
    return float(s)


def _timed(fn: Callable[[], Any], timeout_s: float) -> tuple[float, Any]:
    def _handler(signum: int, frame: Any) -> None:
        raise TimeoutError

    old = signal.signal(signal.SIGALRM, _handler)
    signal.alarm(math.ceil(timeout_s))
    try:
        t0 = time.perf_counter()
        result = fn()
        elapsed = time.perf_counter() - t0
    finally:
        signal.alarm(0)
        signal.signal(signal.SIGALRM, old)
    return elapsed, result


def _kill_children() -> None:
    """Stop every process a timed-out run left behind, so none takes cores from the runs after it.

    `run_anarci` leaves its pool running: it goes on through its queued chunks and replaces any
    worker that dies, so pools are terminated first. Their workers' hmmscan processes outlive them
    and, as the harness is their subreaper (see `speed`), become its children; they are killed with
    whatever else is left, such as the hmmscan of ANARCI's single-core run."""
    for obj in gc.get_objects():
        if isinstance(obj, multiprocessing.pool.Pool):
            obj.terminate()
    children = psutil.Process().children(recursive=True)
    for child in children:
        try:
            child.kill()
        except psutil.NoSuchProcess:
            pass
    psutil.wait_procs(children)


def _read_fasta(path: Path) -> list[str]:
    seqs: list[str] = []
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            seqs.append("")
        elif seqs:
            seqs[-1] += line.strip()
    return seqs


@app.command()
def speed(
    chain: Annotated[
        str,
        typer.Option(
            help="Sample the ANARCI/AntPack validation sequences of this chain: H, K, L, A, B, G or D"
        ),
    ] = "H",
    fasta: Annotated[
        Optional[Path],
        typer.Option(
            help="Sample this FASTA of antibody sequences instead, with H, K and L allowed"
        ),
    ] = None,
    output: Annotated[Path, typer.Option(help="Output file (.csv or .parquet)")] = Path(
        "benchmark_results.csv"
    ),
    rounds: Annotated[int, typer.Option(help="Repeats per tool/size")] = 3,
    sizes: Annotated[
        Optional[list[int]], typer.Option(help="Sample sizes (repeatable)")
    ] = None,
    timeout: Annotated[
        str,
        typer.Option(
            help="Per-run timeout (e.g. 1h, 30m, 90s); a tool that times out skips larger sizes"
        ),
    ] = "1h",
    tools: Annotated[
        Optional[list[str]],
        typer.Option(
            help=(
                "Tools to run (repeatable). Matches exact name or '<tool>_*' prefix. "
                "E.g. --tools immunum --tools anarci. Available: immunum, antpack, anarci, "
                "gracer, and their _singlethreaded/_multithreaded or _parallel variants."
            )
        ),
    ] = None,
) -> None:
    """Time every runner on one core and on every core, per batch size."""
    if fasta is not None:
        chains, label = set(AB_CHAINS), "".join(sorted(AB_CHAINS))
        seqs_full = _read_fasta(fasta)
    else:
        chain = chain.upper()
        chains, label = {chain}, chain
        seqs_full = (
            polars.read_csv(SPEED_SEQUENCES, separator="\t", quote_char=None)
            .filter(polars.col("chain") == chain, polars.col("scheme") == "imgt")
            .get_column("domain_seq")
            .to_list()
        )
        if not seqs_full:
            typer.echo(f"No {chain} sequences in {SPEED_SEQUENCES}", err=True)
            raise typer.Exit(1)

    typer.echo(", ".join(f"{k} {v}" for k, v in _versions().items()))
    timeout_s = _parse_duration(timeout)
    if sys.platform == "linux":
        # A process orphaned by a timed-out run, such as hmmscan when its pool worker is killed,
        # becomes a child of the harness instead of init's, so `_kill_children` finds it.
        # 36 is PR_SET_CHILD_SUBREAPER.
        ctypes.CDLL(None, use_errno=True).prctl(36, 1, 0, 0, 0)
    runners = [r for r in make_runners(chains, tools) if r.speed]
    sample = polars.DataFrame({"sequence": seqs_full})
    rows: list[dict] = []
    timed_out: set[str] = set()

    for size in sorted(sizes or [len(seqs_full)]):
        typer.echo(f"\n=== size={size} ===")
        _echo_row(["tool", "round", "time_s", "numbered"])
        _echo_row(["-" * w for w in _COL_W])

        for r in range(rounds):
            seqs = (
                sample.sample(n=size, seed=SEED + r, with_replacement=True)
                .get_column("sequence")
                .to_list()
            )
            for runner in runners:
                if runner.name in timed_out:
                    continue
                timed_out_now = False
                with runner.prepare(seqs) as run:
                    try:
                        elapsed, raw = _timed(run, timeout_s)
                    except TimeoutError:
                        timed_out_now = True
                # After the runner's own clean-up, such as antpack closing its pool
                if timed_out_now:
                    _kill_children()
                    _echo_row([runner.name, str(r), f"TIMEOUT (>{timeout})"])
                    timed_out.add(runner.name)
                    continue
                numbered = sum(bool(f) for f in runner.extract(raw, seqs))
                # Freed before the next tool runs: a million sequences' results take gigabytes
                del raw
                rows.append(
                    {
                        "tool": runner.name,
                        "chain": label,
                        "sample_size": size,
                        "round": r,
                        "time_s": elapsed,
                        "numbered": numbered,
                    }
                )
                _echo_row([runner.name, str(r), f"{elapsed:.3f}s", str(numbered)])
                # After every run, so a run that dies keeps the ones it finished
                _write(rows, output)
    _write(rows, output)
    typer.echo(f"\nSaved {len(rows)} rows to {output}")


if __name__ == "__main__":
    app()
