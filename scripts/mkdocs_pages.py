"""MkDocs hook: fill in pages from files the build already has, so the site can't drift from them.

- `<!-- typescript-declarations -->` becomes the TypeScript declarations of the npm package: the
  web bundle's `immunum.d.ts` (built by `task build-wasm-web`, which `task docs-build` runs first)
  without wasm-bindgen's loader functions, which the Node.js package doesn't have.
- `<!-- validation-imgt3d -->` and `<!-- validation-anarci-antpack -->` become tables of immunum's
  accuracy on those reference sets, from BENCHMARKS.toml.
- `<!-- immunum-version -->` becomes the version the site documents, which mkdocs_version.py
  reads from Cargo.toml; that hook must run first.
- A page that only includes one file through pymdownx.snippets, such as the changelog, gets an
  "edit this page" link to that file instead of to its one-line wrapper.
"""

import re
import sys
from pathlib import Path

from mkdocs.config.defaults import MkDocsConfig
from mkdocs.structure.files import Files
from mkdocs.structure.pages import Page

if sys.version_info >= (3, 11):
    import tomllib
else:
    import tomli as tomllib

ROOT = Path(__file__).resolve().parents[1]
TYPESCRIPT = ROOT / "docs" / "assets" / "wasm" / "immunum.d.ts"
BENCHMARKS = ROOT / "BENCHMARKS.toml"

# wasm-bindgen appends its loader after the declarations from src/wasm.rs; it starts here
LOADER_START = "export type InitInput"
SNIPPET = re.compile(r'^--8<-- "([^":]+)(?::[^"]*)?"$')

SCHEMES = {
    "imgt": "IMGT",
    "kabat": "Kabat",
    "chothia": "Chothia",
    "martin": "Martin",
    "aho": "AHo",
}
CHAINS = "HKLABGD"


def typescript_declarations() -> str:
    if not TYPESCRIPT.exists():
        raise FileNotFoundError(
            f"{TYPESCRIPT} is missing; run `task build-wasm-web` first"
        )
    declarations = TYPESCRIPT.read_text()
    start = declarations.find(LOADER_START)
    if start == -1:
        raise ValueError(
            f"{TYPESCRIPT}: no `{LOADER_START}` to cut wasm-bindgen's loader at"
        )
    body = declarations[:start]
    # wasm-bindgen's lint pragmas mean nothing to a reader
    body = re.sub(r"^/\* (tslint|eslint)-disable \*/\n", "", body, flags=re.MULTILINE)
    return f"```ts\n{body.strip()}\n```"


def accuracy_cells(r: dict) -> str:
    return (
        f"{r['perfect_pct']:.2f}% ({r['perfect_sequences']:,}) "
        f"| {r['overall_accuracy']:.2f}%"
    )


def validation_imgt3d() -> str:
    results = tomllib.loads(BENCHMARKS.read_text())
    inputs = results["imgt3d"]["imgt"]
    rows = [
        "| Chain | Domains | Domain alone: numbered exactly | Residues correct "
        "| Full chain: numbered exactly | Residues correct |",
        "|---|---:|---:|---:|---:|---:|",
    ]
    for chain in CHAINS:
        if chain in inputs["domain"]:
            domain, full = inputs["domain"][chain], inputs["full"][chain]
            rows.append(
                f"| {chain} | {domain['total_sequences']:,} | {accuracy_cells(domain)} "
                f"| {accuracy_cells(full)} |"
            )
    return f"Last run: {results['last_updated']}.\n\n" + "\n".join(rows)


def validation_anarci_antpack() -> str:
    schemes = tomllib.loads(BENCHMARKS.read_text())["anarci_antpack"]
    rows = [
        "| Scheme | Chain | Sequences | Numbered exactly | Residues correct |",
        "|---|---|---:|---:|---:|",
    ]
    for scheme, label in SCHEMES.items():
        chains = schemes.get(scheme, {}).get("domain", {})
        for chain in CHAINS:
            if chain in chains:
                r = chains[chain]
                rows.append(
                    f"| {label} | {chain} | {r['total_sequences']:,} | {accuracy_cells(r)} |"
                )
    return "\n".join(rows)


def on_page_markdown(
    markdown: str, page: Page, config: MkDocsConfig, files: Files
) -> str:
    if "<!-- typescript-declarations -->" in markdown:
        markdown = markdown.replace(
            "<!-- typescript-declarations -->", typescript_declarations()
        )
    if "<!-- immunum-version -->" in markdown:
        markdown = markdown.replace(
            "<!-- immunum-version -->", config.extra["immunum_version"]
        )
    for marker, table in (
        ("<!-- validation-imgt3d -->", validation_imgt3d),
        ("<!-- validation-anarci-antpack -->", validation_anarci_antpack),
    ):
        if marker in markdown:
            markdown = markdown.replace(marker, table())

    lines = [line for line in markdown.splitlines() if line.strip()]
    included = {m.group(1) for line in lines if (m := SNIPPET.match(line.strip()))}
    if len(included) == 1 and all(SNIPPET.match(line.strip()) for line in lines):
        (source,) = included
        page.edit_url = f"{config.repo_url}/edit/main/{source}"
    return markdown
