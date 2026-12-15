"""Number the IMGT/3Dstructure-DB reference set with several tools and compare them with IMGT.

Usage:
    python -m scripts.imgt3d_compare predict --tool immunum    # in the project environment
    python -m scripts.imgt3d_compare predict --tool anarci     # in an environment with the tool installed
    python -m scripts.imgt3d_compare report

`predict` numbers every domain of fixtures/imgt3d/domains.tsv twice, alone and inside its full SEQRES
chain, restricted to the domain's chain type, and writes one label per domain residue ("-" where the
tool numbers nothing) to .cache/imgt3d/predictions/<tool>.tsv. Tools: immunum, anarci, antpack
(0.3.8.6.2, the last GPL release) and gracer (database built with
`gracer db build --preset vertebrate --preset tcr`).

`report` compares every tool with IMGT per chain, input and split, and groups the residues where
IMGT disagrees with the tools into patterns for review: the IMGT label against the label most tools
agree on.
"""

import argparse
import csv
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

DOMAINS = Path("fixtures/imgt3d/domains.tsv")
PREDICTIONS = Path(".cache/imgt3d/predictions")
TOOLS = ("immunum", "anarci", "antpack", "gracer")
UNNUMBERED = "-"


def load_domains() -> list[dict]:
    with DOMAINS.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def label(number: int, insertion: str) -> str:
    return f"{number}{insertion.strip()}"


def walk(numbering, start: int) -> dict[int, str]:
    """Input index -> label, from an ANARCI-style list of ((number, insertion), residue) from `start`."""
    out, i = {}, start
    for (number, insertion), aa in numbering:
        if aa != "-":
            out[i] = label(number, insertion)
            i += 1
    return out


def best_domain(domains, lo: int, hi: int):
    """The domain (start, end inclusive, payload) that overlaps [lo, hi) most, or None."""

    def overlap(d):
        return min(d[1] + 1, hi) - max(d[0], lo)

    best = max(domains, key=overlap, default=None)
    return best if best and overlap(best) > 0 else None


def run_immunum(seqs, chains, spans):
    import immunum

    annotators = {}
    out = []
    for seq, chain, (lo, hi) in zip(seqs, chains, spans):
        ann = annotators.setdefault(
            chain, immunum.Annotator(chains=[chain], scheme="imgt", min_confidence=0.0)
        )
        domains = [
            (r.query_start, r.query_end, r)
            for r in ann.number_domains(seq)
            if r.numbering
        ]
        d = best_domain(domains, lo, hi)
        out.append({d[0] + k: p for k, p in enumerate(d[2].numbering)} if d else {})
    return out


def run_anarci(seqs, chains, spans):
    from anarci import anarci

    out = []
    for seq, chain, (lo, hi) in zip(seqs, chains, spans):
        numbered, _, _ = anarci(
            [("q", seq)], scheme="imgt", allow={chain}, assign_germline=False
        )
        domains = [(start, end, num) for num, start, end in numbered[0] or []]
        d = best_domain(domains, lo, hi)
        out.append(walk(d[2], d[0]) if d else {})
    return out


def run_antpack(seqs, chains, spans):
    from antpack import SingleChainAnnotator

    out = []
    annotators = {}
    for seq, chain in zip(seqs, chains):
        ann = annotators.setdefault(
            chain, SingleChainAnnotator(chains=[chain], scheme="imgt")
        )
        numbering, _, _, error = ann.analyze_seq(seq)
        out.append({} if error else {i: p for i, p in enumerate(numbering) if p != "-"})
    return out


def run_gracer(seqs, chains, spans):
    from gracer import number

    results = number(seqs, scheme="imgt", ncpu=None)
    out = []
    for r, (lo, hi) in zip(results, spans):
        domains = [(d.start, d.end, d.numbering) for d in r.domains or []]
        d = best_domain(domains, lo, hi)
        out.append(walk(d[2], d[0]) if d else {})
    return out


def predict(tool: str) -> None:
    rows = load_domains()
    run = globals()[f"run_{tool}"]
    PREDICTIONS.mkdir(parents=True, exist_ok=True)
    with (PREDICTIONS / f"{tool}.tsv").open("w") as out:
        out.write("id\tinput\tnumbering\n")
        for kind in ("domain", "full"):
            seqs = [
                r["domain_seq"] if kind == "domain" else r["full_seq"] for r in rows
            ]
            offsets = [0 if kind == "domain" else int(r["domain_start"]) for r in rows]
            spans = [(o, o + len(r["domain_seq"])) for o, r in zip(offsets, rows)]
            print(f"{tool}: {len(seqs)} {kind} inputs", file=sys.stderr)
            got = run(seqs, [r["chain"] for r in rows], spans)
            for r, o, g in zip(rows, offsets, got):
                labels = [g.get(o + i, UNNUMBERED) for i in range(len(r["domain_seq"]))]
                out.write(f"{r['id']}\t{kind}\t{' '.join(labels)}\n")


def region(lab: str) -> str:
    n = int(re.match(r"\d+", lab).group())
    for name, end in (
        ("FR1", 26),
        ("CDR1", 38),
        ("FR2", 55),
        ("CDR2", 65),
        ("FR3", 104),
        ("CDR3", 117),
    ):
        if n <= end:
            return name
    return "FR4"


def report(min_tools: int) -> None:
    rows = {r["id"]: r for r in load_domains()}
    preds: dict[str, dict[tuple[str, str], list[str]]] = {}
    for tool in TOOLS:
        path = PREDICTIONS / f"{tool}.tsv"
        if path.exists():
            with path.open() as f:
                # Predictions of domains no longer in the reference set are ignored
                preds[tool] = {
                    (p["id"], p["input"]): p["numbering"].split(" ")
                    for p in csv.DictReader(f, delimiter="\t")
                    if p["id"] in rows
                }
    tools = list(preds)
    print(f"tools: {', '.join(tools)}\n")

    # Per tool, chain, input and split: share of domains with every residue as IMGT, and of residues
    print("| tool | chain | input | split | domains | all as IMGT | residues as IMGT |")
    print("|---|---|---|---|---:|---:|---:|")
    for tool in tools:
        stats = defaultdict(lambda: [0, 0, 0, 0])
        for (id_, kind), labels in preds[tool].items():
            r = rows[id_]
            truth = r["numbering"].split(" ")
            same = sum(a == b for a, b in zip(labels, truth))
            s = stats[(r["chain"], kind, r["split"])]
            s[0] += 1
            s[1] += same == len(truth)
            s[2] += len(truth)
            s[3] += same
        for (chain, kind, split), (n, perfect, res, same) in sorted(stats.items()):
            print(
                f"| {tool} | {chain} | {kind} | {split} | {n} | {perfect / n:.1%} | {same / res:.2%} |"
            )

    # On the domain input, residues where IMGT is outvoted by every tool (candidate IMGT errors or
    # conventions), and residues where only immunum differs from IMGT and every other tool (immunum
    # errors). Consecutive residues are one event, keyed on where the run starts.
    others = [t for t in tools if t != "immunum"]
    tables = {
        f"IMGT against at least {min_tools} tools": lambda t, calls: (
            sum(c != t for c in calls.values()) >= min_tools
            and len({c for c in calls.values() if c != t}) == 1
        ),
        "immunum alone against IMGT and the other tools": lambda t, calls: (
            calls["immunum"] != t and all(calls[o] == t for o in others)
        ),
    }
    for title, disputed in tables.items():
        events: Counter = Counter()
        examples: dict = {}
        domains: Counter = Counter()
        for id_, r in rows.items():
            truth = r["numbering"].split(" ")
            votes = {t: preds[t][(id_, "domain")] for t in tools}
            run_start, keys = None, set()
            for i, t in enumerate(truth + [None]):
                hit = t is not None and disputed(
                    t, {tool: v[i] for tool, v in votes.items()}
                )
                if hit and run_start is None:
                    run_start = i
                if not hit and run_start is not None:
                    first = truth[run_start]
                    call = Counter(
                        v[run_start] for v in votes.values() if v[run_start] != first
                    ).most_common(1)[0][0]
                    keys.add((r["chain"], region(first), first, call, i - run_start))
                    run_start = None
            for key in keys:
                events[key] += 1
                examples.setdefault(key, []).append(id_)
            domains[r["chain"]] += bool(keys)
        print(f"\n### {title}\n\nDomains: {dict(sorted(domains.items()))}\n")
        print(
            "| chain | region | IMGT at run start | tools | run length | domains | examples |"
        )
        print("|---|---|---|---|---:|---:|---|")
        for key, n in events.most_common(40):
            chain, reg, first, call, length = key
            print(
                f"| {chain} | {reg} | {first} | {call} | {length} | {n} | {', '.join(examples[key][:3])} |"
            )


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    sub = parser.add_subparsers(dest="command", required=True)
    p = sub.add_parser("predict")
    p.add_argument("--tool", choices=TOOLS, required=True)
    r = sub.add_parser("report")
    r.add_argument(
        "--min-tools", type=int, default=4, help="tools that must agree against IMGT"
    )
    args = parser.parse_args()
    if args.command == "predict":
        predict(args.tool)
    else:
        report(args.min_tools)


if __name__ == "__main__":
    main()
