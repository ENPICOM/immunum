"""Build an IMGT-numbering reference set from IMGT/3Dstructure-DB.

Usage:
    uv run python -m scripts.generate_imgt3d_fixtures [--cache-dir .cache/imgt3d] [--output-dir fixtures/imgt3d]

IMGT/3Dstructure-DB numbers the residues of every IG and TR structure in the PDB with the IMGT unique
numbering, curated by IMGT rather than taken from a numbering tool. This script downloads its
numbering files (IMGT3DNumComp.tgz, CC BY 4.0), takes every V domain of an IG or TR chain, and
places it in the chain's full SEQRES sequence from the PDB.

A domain is kept only if every residue IMGT lists for it is numbered and the residues form one
contiguous stretch of the SEQRES sequence, so there are no unobserved residues inside the domain.
Domains are deduplicated on chain type and sequence; a sequence that IMGT numbers in more than one
way is dropped. Each kept domain gets a dev or test split from a hash of its chain type and CDR3,
so that variants of one antibody land on the same side.

Writes `domains.tsv` (one row per domain) and `manifest.json` (input checksums and counts of every
reason a domain was dropped). IMGT serves only its latest release, so a rebuild reproduces the
fixtures only from the same cached inputs; their checksums are in the manifest.
"""

import argparse
import gzip
import hashlib
import json
import re
import tarfile
import urllib.request
from collections import Counter, defaultdict
from pathlib import Path
from typing import NamedTuple

IMGT_URL = "https://www.imgt.org/download/3Dstructure-DB/"
IMGT_ARCHIVE = "IMGT3DNumComp.tgz"
IMGT_RELEASE = "RELEASE"
SEQRES_URL = "https://files.wwpdb.org/pub/pdb/derived_data/pdb_seqres.txt.gz"
SEQRES_FILE = "pdb_seqres.txt.gz"
RCSB_GRAPHQL = "https://data.rcsb.org/graphql"
SPECIES_FILE = "species.json"

# IMGT domain descriptions of V domains, and the chain each one is numbered as
V_DOMAINS = {
    "VH": "H",
    "V-KAPPA": "K",
    "V-LAMBDA": "L",
    "V-ALPHA": "A",
    "V-BETA": "B",
    "V-GAMMA": "G",
    "V-DELTA": "D",
}
# IMGT CDR3 positions, used as the split key
CDR3_START, CDR3_END = 105, 117
TEST_FRACTION = 0.5

# Shorter "domains" are fragments: some entries interleave V-domain rows with rows of another type
MIN_DOMAIN_LENGTH = 70


def cdr1_35_insertion(labels: list[str]) -> list[str] | None:
    """IMGT labels the fifth residue of some 8-residue heavy CDR1s 35.1 (35A) and leaves 35 empty.

    IMGT's own rules put an 8-residue CDR1 at 27-30 and 35-38, gaps at the top of the loop
    (IMGT Scientific chart, CDR1-IMGT gaps), and an insertion needs its base position occupied.
    Seen in 27 heavy chains, 23 of them rat; every tool numbers the residue 35.
    """
    if "35A" in labels and "35" not in labels:
        return ["35" if label == "35A" else label for label in labels]
    return None


def fr3_single_gap_at_85(labels: list[str]) -> list[str] | None:
    """Put the gap of a heavy FR3 one residue short at 85, not 84, as IMGT's germlines do.

    IMGT/GENE-DB gaps rabbit IGHV germlines with a short FR3 at 84-85 when two residues are
    missing and at 85 when one is. IMGT/3Dstructure-DB follows that for two missing, but for one
    missing it leaves 84 empty in 7 heavy chains and 85 empty in 6, so the 84 ones are moved.
    """
    present = set(labels)
    if all(str(p) in present for p in (80, 81, 82, 83, 85, 86)) and "84" not in present:
        return ["84" if label == "85" else label for label in labels]
    return None


# IMGT fixes these residues at these positions. Where the residue isn't there but sits close by,
# IMGT has shifted its labels; where in the stretch the shift belongs can't be told, so the
# domain is dropped. A domain without the residue nearby is a mutant and is kept.
ANCHORS = {"23": "C", "41": "W", "104": "C"}
ANCHOR_WINDOW = 10


def misplaced_anchor(residues: str, labels: list[str]) -> bool:
    index = {label: i for i, label in enumerate(labels)}
    for position, residue in ANCHORS.items():
        i = index.get(position)
        if i is None or residues[i] == residue:
            continue
        if residue in residues[max(0, i - ANCHOR_WINDOW) : i + ANCHOR_WINDOW + 1]:
            return True
    return False


# IMGT's gap order for CDRs shorter than their base length (IMGT Scientific chart, IMGT unique
# numbering for V-DOMAIN): each list removes positions from the top of the loop first. The chart
# stops at CDR1 length 5 and CDR3 length 5; the rest continues its alternation.
CDR_GAP_ORDER = {
    "CDR1": (range(27, 39), [33, 32, 34, 31, 35, 30, 36, 29, 37, 28, 38, 27]),
    "CDR2": (range(56, 66), [61, 60, 62, 59, 63, 58, 64, 57, 65, 56]),
    "CDR3": (
        range(105, 118),
        [111, 112, 110, 113, 109, 114, 108, 115, 107, 116, 106, 117, 105],
    ),
}


def breaks_cdr_rules(labels: list[str]) -> bool:
    """True when a CDR's occupied positions differ from IMGT's rule for its length.

    Only CDRs at or below their base length are checked: IMGT's chart gives no order for CDR1 and
    CDR2 insertions. Labels past 128 mean FR4 runs on, which IMGT's numbering doesn't allow.
    """
    if any(int(label.rstrip("ABCDEFGHIJKLMNOPQRSTUVWXYZ")) > 128 for label in labels):
        return True
    present = set(labels)
    for positions, gap_order in CDR_GAP_ORDER.values():
        if (
            str(positions.start - 1) not in present
            or str(positions.stop) not in present
        ):
            continue  # the structure ends inside or next to this CDR
        base = {str(p) for p in positions}
        occupied = base & present
        insertions = [
            label for label in labels if label[-1].isalpha() and label[:-1] in base
        ]
        if insertions:
            continue
        missing = len(base) - len(occupied)
        if 0 < missing < len(base) and base - occupied != {
            str(p) for p in gap_order[:missing]
        }:
            return True
    return False


def cdr12_insertion_order(labels: list[str]) -> list[str] | None:
    """Spread CDR1 and CDR2 insertions over both top positions, as every numbering tool does.

    IMGT's chart gives an insertion order only for CDR3 (112.1, 111.1, 112.2, ...). For CDR1 and
    CDR2, IMGT/3Dstructure-DB puts every insertion after one position (32.1, 32.2, ... or 60.1,
    60.2, ...), while ANARCI, AntPack, GRACER and immunum all apply the CDR3 order at 32/33 and
    60/61 (33.1, 32.1, 33.2, ...). The reference follows the tools: that's the agreed standard.
    """
    out = list(labels)
    for low, high in (("32", "33"), ("60", "61")):
        idx = [
            i
            for i, label in enumerate(labels)
            if label[-1].isalpha() and label[:-1] in (low, high)
        ]
        if not idx:
            continue
        n_low = len(idx) // 2
        n_high = len(idx) - n_low
        new = [f"{low}{chr(65 + k)}" for k in range(n_low)]
        new += [f"{high}{chr(65 + k)}" for k in reversed(range(n_high))]
        for i, label in zip(idx, new):
            out[i] = label
    return out if out != labels else None


# Rule-based corrections of IMGT labels that break IMGT's own numbering rules, applied in order.
# Each kept domain records the corrections applied to it, and the manifest counts them.
CORRECTIONS = [cdr1_35_insertion, fr3_single_gap_at_85, cdr12_insertion_order]


class Domain(NamedTuple):
    pdb: str
    chain_id: str
    domain: str
    labels: list[str]  # IMGT label per residue, "" where IMGT gives none
    residues: str


def download(url: str, path: Path) -> None:
    if path.exists():
        return
    print(f"downloading {url}")
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".part")
    with urllib.request.urlopen(url) as response, tmp.open("wb") as out:
        while chunk := response.read(1 << 20):
            out.write(chunk)
    tmp.rename(path)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as f:
        while chunk := f.read(1 << 20):
            digest.update(chunk)
    return digest.hexdigest()


def imgt_label(number: str) -> str:
    """IMGT/3Dstructure-DB's domain numbering ('111.1V', '84AV', '23V') as immunum's ('111A', '84A', '23').

    Numeric insertions count up from the base position ('112.2' is the second insertion at 112), as
    immunum's letters do. Labels outside a V domain, or empty ones, give "".
    """
    if not number.endswith("V"):
        return ""
    number = number[:-1]
    if m := re.fullmatch(r"(\d+)\.(\d+)", number):
        return m.group(1) + chr(ord("A") + int(m.group(2)) - 1)
    return number if re.fullmatch(r"\d+[A-Z]?", number) else ""


def parse_numcomp(text: str) -> list[Domain]:
    """The V domains of one IMGT numbering comparison file."""
    pdb = re.search(r"^PDB\t(\S+)", text, re.MULTILINE).group(1).upper()
    domains = []
    # Each chain block starts with "CHAIN\t<pdb>_<chain>CHAIN DESCRIPTION\t<description>"
    for block in re.split(r"\nCHAIN\t", text)[1:]:
        chain_id = re.match(r"[^_]+_(\S+?)CHAIN DESCRIPTION", block).group(1)
        # Rows are in sequence order; a domain runs until a row of another domain type, so a
        # chain holding the same type twice (a VH-VH tandem) gives two domains.
        current: tuple[str, list[str], list[str]] | None = None
        for line in block.split("\n")[2:]:
            fields = line.split("\t")
            if len(fields) < 6:
                continue
            if current and fields[0] != current[0]:
                domains.append(
                    Domain(pdb, chain_id, current[0], current[1], "".join(current[2]))
                )
                current = None
            if fields[0] in V_DOMAINS:
                current = current or (fields[0], [], [])
                current[1].append(imgt_label(fields[1]))
                current[2].append(fields[5].strip())
        if current:
            domains.append(
                Domain(pdb, chain_id, current[0], current[1], "".join(current[2]))
            )
    return domains


def read_numcomp(archive: Path) -> list[Domain]:
    domains = []
    with tarfile.open(archive) as tar:
        for member in tar:
            if member.isfile() and member.name.endswith(".pdb.gz"):
                raw = gzip.decompress(tar.extractfile(member).read())
                domains.extend(parse_numcomp(raw.decode("latin-1")))
    return domains


def read_seqres(path: Path, pdb_ids: set[str]) -> dict[tuple[str, str], str]:
    """Protein SEQRES sequences of the given entries, keyed on (PDB ID, author chain ID)."""
    seqres = {}
    with gzip.open(path, "rt") as f:
        key = None
        for line in f:
            if line.startswith(">"):
                name, mol = line[1:].split()[:2]
                pdb, chain = name.split("_", 1)
                pdb = pdb.upper()
                key = (pdb, chain) if mol == "mol:protein" and pdb in pdb_ids else None
            elif key:
                seqres[key] = line.strip()
    return seqres


def fetch_species(pdb_ids: list[str], cache: Path) -> dict[str, dict[str, str]]:
    """Source organism per entry and author chain ID, from the RCSB data API (cached)."""
    species: dict[str, dict[str, str]] = (
        json.loads(cache.read_text()) if cache.exists() else {}
    )
    missing = [p for p in pdb_ids if p not in species]
    query = (
        "query($ids: [String!]!) { entries(entry_ids: $ids) { rcsb_id polymer_entities {"
        " rcsb_polymer_entity_container_identifiers { auth_asym_ids }"
        " rcsb_entity_source_organism { scientific_name } } } }"
    )
    for start in range(0, len(missing), 200):
        batch = missing[start : start + 200]
        print(f"fetching species {start + len(batch)}/{len(missing)}")
        request = urllib.request.Request(
            RCSB_GRAPHQL,
            data=json.dumps({"query": query, "variables": {"ids": batch}}).encode(),
            headers={"Content-Type": "application/json"},
        )
        with urllib.request.urlopen(request) as response:
            entries = json.load(response)["data"]["entries"] or []
        for pdb in batch:
            species.setdefault(pdb, {})
        for entry in entries:
            chains = species[entry["rcsb_id"]]
            for entity in entry["polymer_entities"] or []:
                organisms = entity["rcsb_entity_source_organism"] or []
                names = sorted(
                    {o["scientific_name"] for o in organisms if o["scientific_name"]}
                )
                for chain in entity["rcsb_polymer_entity_container_identifiers"][
                    "auth_asym_ids"
                ]:
                    chains[chain] = "/".join(names)
        cache.write_text(json.dumps(species, sort_keys=True))
    return species


def split_of(chain: str, labels: list[str], residues: str) -> str:
    """dev or test, from a hash of the chain type and the CDR3 residues."""
    cdr3 = "".join(
        aa
        for label, aa in zip(labels, residues)
        if CDR3_START <= int(re.match(r"\d+", label).group()) <= CDR3_END
    )
    bucket = (
        int(hashlib.sha256(f"{chain}:{cdr3}".encode()).hexdigest()[:8], 16) / 0xFFFFFFFF
    )
    return "test" if bucket < TEST_FRACTION else "dev"


def build(
    domains: list[Domain], seqres: dict, species: dict
) -> tuple[list[dict], Counter]:
    dropped: Counter = Counter()
    candidates: dict[tuple[str, str], list[dict]] = defaultdict(list)
    for d in domains:
        chain = V_DOMAINS[d.domain]
        if len(d.residues) < MIN_DOMAIN_LENGTH:
            dropped["fragment (domain rows interleaved with another type)"] += 1
            continue
        if "" in d.labels:
            dropped["residue without IMGT number"] += 1
            continue
        full = seqres.get((d.pdb, d.chain_id))
        if full is None:
            dropped["chain not in SEQRES"] += 1
            continue
        start = full.find(d.residues)
        if start < 0:
            dropped["not contiguous in SEQRES (unobserved or modified residues)"] += 1
            continue
        if full.find(d.residues, start + 1) >= 0:
            dropped["occurs twice in SEQRES"] += 1
            continue
        labels, applied = d.labels, []
        for correct in CORRECTIONS:
            if (corrected := correct(labels)) is not None:
                labels = corrected
                applied.append(correct.__name__)
        if misplaced_anchor(d.residues, labels):
            dropped["IMGT misplaces a conserved residue (23, 41 or 104)"] += 1
            continue
        if breaks_cdr_rules(labels):
            dropped["IMGT breaks its CDR gap rule or numbers past 128"] += 1
            continue
        if "118" not in labels and any(
            label[:3].isdigit() and 105 <= int(label[:3]) <= 117 for label in labels
        ):
            # CDR3 positions depend on its length, which IMGT can't see when the structure ends
            # inside it; IMGT then numbers the observed residues one after another
            dropped["structure ends inside CDR3"] += 1
            continue
        candidates[(chain, d.residues)].append(
            {
                "pdb": d.pdb,
                "chain_id": d.chain_id,
                "chain": chain,
                "species": species.get(d.pdb, {}).get(d.chain_id, ""),
                "domain_start": start,
                "domain_seq": d.residues,
                "full_seq": full,
                "numbering": " ".join(labels),
                "corrections": ",".join(applied),
            }
        )
    rows = []
    for (chain, residues), group in candidates.items():
        if len({g["numbering"] for g in group}) > 1:
            dropped["IMGT numbers the same sequence differently"] += len(group)
            continue
        dropped["duplicate sequence"] += len(group) - 1
        # The entry with the shortest full chain, then the lowest PDB ID, represents the sequence
        row = min(group, key=lambda g: (len(g["full_seq"]), g["pdb"], g["chain_id"]))
        row["split"] = split_of(chain, row["numbering"].split(" "), residues)
        rows.append(row)
    rows.sort(key=lambda r: (r["chain"], r["pdb"], r["chain_id"], r["domain_start"]))
    return rows, dropped


COLUMNS = [
    "id",
    "pdb",
    "chain_id",
    "chain",
    "species",
    "split",
    "corrections",
    "domain_start",
    "domain_seq",
    "full_seq",
    "numbering",
]


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--cache-dir", type=Path, default=Path(".cache/imgt3d"))
    parser.add_argument("--output-dir", type=Path, default=Path("fixtures/imgt3d"))
    args = parser.parse_args()

    archive, seqres_path = args.cache_dir / IMGT_ARCHIVE, args.cache_dir / SEQRES_FILE
    download(IMGT_URL + IMGT_RELEASE, args.cache_dir / IMGT_RELEASE)
    download(IMGT_URL + IMGT_ARCHIVE, archive)
    download(SEQRES_URL, seqres_path)
    release = (args.cache_dir / IMGT_RELEASE).read_text().strip()

    domains = read_numcomp(archive)
    pdb_ids = {d.pdb for d in domains}
    seqres = read_seqres(seqres_path, pdb_ids)
    species = fetch_species(sorted(pdb_ids), args.cache_dir / SPECIES_FILE)
    rows, dropped = build(domains, seqres, species)

    args.output_dir.mkdir(parents=True, exist_ok=True)
    with (args.output_dir / "domains.tsv").open("w") as out:
        out.write("\t".join(COLUMNS) + "\n")
        for row in rows:
            row["id"] = f"{row['pdb']}_{row['chain_id']}_{row['domain_start']}"
            out.write("\t".join(str(row[c]) for c in COLUMNS) + "\n")

    kept = Counter((r["chain"], r["split"]) for r in rows)
    manifest = {
        "imgt_release": release,
        "inputs": {
            IMGT_ARCHIVE: {"url": IMGT_URL + IMGT_ARCHIVE, "sha256": sha256(archive)},
            SEQRES_FILE: {"url": SEQRES_URL, "sha256": sha256(seqres_path)},
            SPECIES_FILE: {
                "url": RCSB_GRAPHQL,
                "sha256": sha256(args.cache_dir / SPECIES_FILE),
            },
        },
        "v_domains_read": len(domains),
        "dropped": dict(sorted(dropped.items())),
        "kept": {f"{c}_{s}": n for (c, s), n in sorted(kept.items())},
        "corrected": dict(
            sorted(
                Counter(
                    c for r in rows for c in r["corrections"].split(",") if c
                ).items()
            )
        ),
    }
    (args.output_dir / "manifest.json").write_text(
        json.dumps(manifest, indent=2) + "\n"
    )
    print(json.dumps(manifest, indent=2))


if __name__ == "__main__":
    main()
