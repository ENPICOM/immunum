from __future__ import annotations

import json
import rtoml
from pathlib import Path

import pytest

polars = pytest.importorskip("polars")

import immunum  # noqa: E402
import immunum.polars as imp  # noqa: E402

# The errors every interface reports, with their kinds and messages
ERROR_CASES = json.loads((Path(__file__).parent / "error_cases.json").read_text())

FIXTURES = Path(__file__).parent.parent / "fixtures" / "validation"
BENCHMARKS = Path(__file__).parent.parent / "BENCHMARKS.toml"
META_COLS = {"header", "sequence", "species"}

# (fixture_stem, chains, scheme, benchmark_key)
VALIDATION_FIXTURES = [
    ("ab_H_imgt", ["IGH"], "IMGT", "imgt.H"),
    ("ab_K_imgt", ["IGK"], "IMGT", "imgt.K"),
    ("ab_L_imgt", ["IGL"], "IMGT", "imgt.L"),
    ("ab_H_kabat", ["IGH"], "Kabat", "kabat.H"),
    ("ab_K_kabat", ["IGK"], "Kabat", "kabat.K"),
    ("ab_L_kabat", ["IGL"], "Kabat", "kabat.L"),
    ("ab_H_chothia", ["IGH"], "Chothia", "chothia.H"),
    ("ab_K_chothia", ["IGK"], "Chothia", "chothia.K"),
    ("ab_L_chothia", ["IGL"], "Chothia", "chothia.L"),
    ("ab_H_martin", ["IGH"], "Martin", "martin.H"),
    ("ab_K_martin", ["IGK"], "Martin", "martin.K"),
    ("ab_L_martin", ["IGL"], "Martin", "martin.L"),
    ("ab_H_aho", ["IGH"], "Aho", "aho.H"),
    ("ab_K_aho", ["IGK"], "Aho", "aho.K"),
    ("ab_L_aho", ["IGL"], "Aho", "aho.L"),
    # ("tcr_A_imgt", ["TRA"], "IMGT", "imgt.A"),
    # ("tcr_B_imgt", ["TRB"], "IMGT", "imgt.B"),
    ("tcr_G_imgt", ["TRG"], "IMGT", "imgt.G"),
    ("tcr_D_imgt", ["TRD"], "IMGT", "imgt.D"),
]


def get_benchmark_threshold(benchmark_key: str) -> float:
    """Return the known perfect_pct from BENCHMARKS.toml for the given key."""
    with open(BENCHMARKS) as f:
        data = rtoml.load(f)
    section, chain = benchmark_key.split(".")
    return data[section][chain]["perfect_pct"]


def compare_fixture(csv_path: Path, chains: list[str], scheme: str) -> tuple[int, int]:
    # no cover: start
    """Returns (mismatches, total) for a validation fixture."""
    df = polars.read_csv(csv_path, infer_schema=False)
    position_cols = [c for c in df.columns if c not in META_COLS]

    result = df.select(
        [
            "header",
            "sequence",
            *position_cols,
            imp.number(
                polars.col("sequence"), chains=chains, scheme=scheme, min_confidence=0.0
            ).alias("numbered"),
        ]
    )

    mismatches = 0
    for row in result.iter_rows(named=True):
        expected = {pos: aa for pos in position_cols if (aa := row[pos])}
        numbered = row["numbered"]
        if numbered is None or numbered["numbering"] is None:
            mismatches += 1
            continue
        got = {r["position"]: r["residue"] for r in numbered["numbering"]}
        if got != expected:
            mismatches += 1

    # no cover: stop
    return mismatches, result.height


SEQ = "SALTQPPAVSGTPGQRVTISCSGSDIGRRSVNWYQQFPGTAPKLLIYSNDQRPSVVPDRFSGSKSGTSASLAISGLQSEDEAEYYCAAWDDSLAVFGGGTQLTVGQPKA"
IGH_SEQ = "QVQLVQSGAEVKRPGSSVTVSCKASGGSFSTYALSWVRQAPGRGLEWMGGVIPLLTITNYAPRFQGRITITADRSTSTAYLELNSLRPEDTAVYYCAREGTTGKPIGAFAHWGQGTLVTVSS"


class TestPolarsNumber:
    def test_number_returns_expr(self):
        expr = imp.number(polars.col("sequence"), chains=["IGH"], scheme="IMGT")
        assert isinstance(expr, polars.Expr)

    def test_number_on_dataframe(self):
        df = polars.DataFrame({"sequence": [IGH_SEQ]})
        result = df.select(
            imp.number(polars.col("sequence"), chains=["IGH"], scheme="IMGT").alias(
                "numbered"
            )
        )
        assert "numbered" in result.columns
        assert result.height == 1

    def test_number_error_field_null_on_success(self):
        df = polars.DataFrame({"sequence": [IGH_SEQ]})
        result = df.select(
            imp.number(polars.col("sequence"), chains=["IGH"], scheme="IMGT").alias(
                "numbered"
            )
        ).unnest("numbered")
        assert result["error"][0] is None
        assert result["error_kind"][0] is None

    def test_number_multiple_sequences(self):
        df = polars.DataFrame({"sequence": [IGH_SEQ, SEQ]})
        result = df.select(
            imp.number(
                polars.col("sequence"), chains=["IGH", "IGK", "IGL"], scheme="IMGT"
            ).alias("numbered")
        )
        assert result.height == 2

    def test_number_accepts_aliases_and_groups(self):
        df = polars.DataFrame({"sequence": [IGH_SEQ]})

        def numbering(chains, scheme):
            row = df.select(
                imp.number(polars.col("sequence"), chains=chains, scheme=scheme).alias(
                    "n"
                )
            ).unnest("n")
            return {r["position"]: r["residue"] for r in row["numbering"][0]}

        canonical = numbering(["IGH", "IGK", "IGL"], "IMGT")
        assert numbering(["ig"], "i") == canonical
        assert numbering(["heavy", "k", "lambda"], "imgt") == canonical


@pytest.mark.slow
@pytest.mark.parametrize(
    "stem,chains,scheme,benchmark_key",
    VALIDATION_FIXTURES,
    ids=[s for s, *_ in VALIDATION_FIXTURES],
)
class TestValidationFixtures:
    def test_accuracy(self, stem, chains, scheme, benchmark_key):
        csv_path = FIXTURES / f"{stem}.csv"
        mismatches, total = compare_fixture(csv_path, chains, scheme)
        perfect = total - mismatches
        perfect_pct = 100 * perfect / total
        threshold = get_benchmark_threshold(benchmark_key)
        assert round(perfect_pct, 2) >= threshold, (
            f"{stem}: {mismatches}/{total} mismatched "
            f"({perfect_pct:.2f}% perfect, expected >= {threshold}%)"
        )


class TestPolarsSegment:
    def test_segment_returns_expr(self):
        expr = imp.segment(polars.col("sequence"), chains=["IGH"], scheme="IMGT")
        assert isinstance(expr, polars.Expr)

    def test_segment_on_dataframe(self):
        df = polars.DataFrame({"sequence": [IGH_SEQ]})
        result = df.select(
            imp.segment(polars.col("sequence"), chains=["IGH"], scheme="IMGT").alias(
                "segmented"
            )
        )
        assert "segmented" in result.columns
        assert result.height == 1

    def test_segment_struct_fields(self):
        df = polars.DataFrame({"sequence": [IGH_SEQ]})
        result = df.select(
            imp.segment(polars.col("sequence"), chains=["IGH"], scheme="IMGT").alias(
                "segmented"
            )
        ).unnest("segmented")
        expected_fields = {
            "fr1",
            "fr2",
            "fr3",
            "fr4",
            "cdr1",
            "cdr2",
            "cdr3",
            "prefix",
            "postfix",
            "error",
            "error_kind",
        }
        assert expected_fields.issubset(set(result.columns))

    def test_segment_error_field_null_on_success(self):
        df = polars.DataFrame({"sequence": [IGH_SEQ]})
        result = df.select(
            imp.segment(polars.col("sequence"), chains=["IGH"], scheme="IMGT").alias(
                "segmented"
            )
        ).unnest("segmented")
        assert result["error"][0] is None
        assert result["error_kind"][0] is None

    def test_segment_multiple_sequences(self):
        df = polars.DataFrame({"sequence": [IGH_SEQ, SEQ]})
        result = df.select(
            imp.segment(
                polars.col("sequence"), chains=["IGH", "IGK", "IGL"], scheme="IMGT"
            ).alias("segmented")
        )
        assert result.height == 2


# A signal peptide before the domain and a tag after it: residues the aligner leaves out.
FLANKED_SEQ = "MGWSCIILFLVATATGVHSX" + IGH_SEQ + "HHHHHHEPEA"
REGIONS = ("prefix", "fr1", "cdr1", "fr2", "cdr2", "fr3", "cdr3", "fr4", "postfix")


def as_numbering_result(row: dict) -> dict:
    """A Polars numbering row in the shape of `Annotator.number`'s result."""
    numbering = row["numbering"]
    if numbering is not None:
        numbering = {r["position"]: r["residue"] for r in numbering}
    return {**row, "numbering": numbering}


def expression(function: str, annotator, prebuilt: bool, chains: list[str]):
    """`function` on the sequence column, with `annotator` itself or with its names."""
    column = polars.col("sequence")
    if prebuilt:
        return getattr(imp, function)(column, annotator=annotator)
    return getattr(imp, function)(column, chains=chains, scheme="IMGT")


PREBUILT = pytest.mark.parametrize(
    "prebuilt", [False, True], ids=["names", "annotator"]
)


class TestPolarsMatchesAnnotator:
    """Issues #53 and #58: every Polars expression returns what `Annotator` returns for the same
    sequence, flanking residues included, with the same fields."""

    SEQUENCES = [FLANKED_SEQ, "A" * 40]

    @pytest.fixture
    def annotator(self):
        from immunum import Annotator

        return Annotator(["IGH"], "IMGT")

    @PREBUILT
    def test_number(self, annotator, prebuilt):
        from dataclasses import asdict, fields
        from immunum import NumberingResult

        expr = expression("number", annotator, prebuilt, ["IGH"])
        df = polars.DataFrame({"sequence": self.SEQUENCES})
        rows = df.select(expr.alias("n")).unnest("n").to_dicts()
        assert list(rows[0]) == [f.name for f in fields(NumberingResult)]
        assert [as_numbering_result(row) for row in rows] == [
            asdict(annotator.number(s)) for s in self.SEQUENCES
        ]

    @PREBUILT
    def test_segment(self, annotator, prebuilt):
        from dataclasses import asdict

        expr = expression("segment", annotator, prebuilt, ["IGH"])
        df = polars.DataFrame({"sequence": self.SEQUENCES})
        rows = df.select(expr.alias("s")).unnest("s").to_dicts()
        assert rows == [asdict(annotator.segment(s)) for s in self.SEQUENCES]
        assert "".join(rows[0][r] for r in REGIONS) == FLANKED_SEQ

    @PREBUILT
    @pytest.mark.parametrize("function", ["number_domains", "segment_domains"])
    def test_domains(self, function, prebuilt):
        from dataclasses import asdict
        from immunum import Annotator

        annotator = Annotator(["ig"], "IMGT")
        scfv = IGH_SEQ + "GGGGSGGGGSGGGGS" + SEQ
        sequences = [scfv, "AAAA", "A" * 40, None]
        expr = expression(function, annotator, prebuilt, ["ig"])
        rows = polars.DataFrame({"sequence": sequences}).select(expr.alias("d"))["d"]
        as_result = as_numbering_result if function == "number_domains" else dict
        got = [
            None if row is None else [as_result(d) for d in row]
            for row in rows.to_list()
        ]
        expected = [
            None if s is None else [asdict(d) for d in getattr(annotator, function)(s)]
            for s in sequences
        ]
        assert got == expected
        assert [len(row) for row in expected[:3]] == [2, 1, 1]


class TestPolarsAnnotatorArguments:
    def test_names_and_an_annotator_together_raise(self):
        from immunum import Annotator

        with pytest.raises(TypeError):
            imp.number(
                polars.col("sequence"),
                chains=["IGH"],
                scheme="IMGT",
                annotator=Annotator(["IGH"], "IMGT"),
            )

    def test_neither_names_nor_an_annotator_raise(self):
        with pytest.raises(TypeError):
            imp.segment(polars.col("sequence"))

    @pytest.mark.parametrize(
        "deprecated,replacement",
        [("numbering_method", "number"), ("segmentation_method", "segment")],
    )
    def test_method_functions_are_deprecated_aliases(self, deprecated, replacement):
        from immunum import Annotator

        annotator = Annotator(["IGH"], "IMGT")
        df = polars.DataFrame({"sequence": [FLANKED_SEQ]})
        with pytest.warns(DeprecationWarning):
            old = getattr(imp, deprecated)(polars.col("sequence"), annotator=annotator)
        new = getattr(imp, replacement)(polars.col("sequence"), annotator=annotator)
        assert df.select(old.alias("x")).equals(df.select(new.alias("x")))


FUNCTIONS = ["number", "number_domains", "segment", "segment_domains"]


class TestPolarsErrorCases:
    """Every case in tests/error_cases.json, reported with its kind and message."""

    @pytest.mark.parametrize("function", FUNCTIONS)
    @pytest.mark.parametrize("case", ERROR_CASES["setup"])
    def test_setup_raises_when_the_expression_is_built(self, case, function):
        with pytest.raises(immunum.Error) as raised:
            getattr(imp, function)(
                "sequence",
                chains=case["chains"],
                scheme=case["scheme"],
                min_confidence=case["min_confidence"],
            )
        assert isinstance(raised.value, ValueError)
        assert raised.value.kind == case["kind"]
        assert str(raised.value) == case["message"]

    @pytest.mark.parametrize("function", ["number", "segment"])
    @pytest.mark.parametrize("case", ERROR_CASES["sequences"])
    def test_sequence_error_is_returned(self, case, function):
        expr = getattr(imp, function)(
            "sequence", chains=case["chains"], scheme=case["scheme"]
        )
        [row] = (
            polars.DataFrame({"sequence": [case["sequence"]]})
            .select(expr.alias("r"))
            .unnest("r")
            .to_dicts()
        )
        assert (row.pop("error"), row.pop("error_kind")) == (
            case["message"],
            case["kind"],
        )
        assert list(row.values()) == [None] * len(row)

    @pytest.mark.parametrize("function", ["number_domains", "segment_domains"])
    @pytest.mark.parametrize(
        "case", ERROR_CASES["sequences"] + ERROR_CASES["domain_errors"]
    )
    def test_domains_return_the_error_as_their_only_result(self, case, function):
        expr = getattr(imp, function)(
            "sequence", chains=case["chains"], scheme=case["scheme"]
        )
        [[domain]] = (
            polars.DataFrame({"sequence": [case["sequence"]]})
            .select(expr.alias("d"))["d"]
            .to_list()
        )
        assert (domain.pop("error"), domain.pop("error_kind")) == (
            case["message"],
            case["kind"],
        )
        assert list(domain.values()) == [None] * len(domain)

    @pytest.mark.parametrize("function", ["number", "segment"])
    @pytest.mark.parametrize("case", ERROR_CASES["domain_errors"])
    def test_a_domain_error_numbers_fine_on_its_own(self, case, function):
        expr = getattr(imp, function)(
            "sequence", chains=case["chains"], scheme=case["scheme"]
        )
        [row] = (
            polars.DataFrame({"sequence": [case["sequence"]]})
            .select(expr.alias("r"))
            .unnest("r")
            .to_dicts()
        )
        assert row["error"] is None


# Nucleotide input: these tests check that each expression returns what `NucleotideAnnotator`
# returns, field for field, not how reads are aligned, which src/nucleotide/tests covers.
#
# A synthetic naive heavy chain, codon 1 through FR4: IGHV3-23*01, IGHD3-16*01, IGHJ4*01.
HEAVY_DNA = "GAGGTGCAGCTGTTGGAGTCTGGGGGAGGCTTGGTACAGCCTGGGGGGTCCCTGAGACTCTCCTGTGCAGCCTCTGGATTCACCTTTAGCAGCTATGCCATGAGCTGGGTCCGCCAGGCTCCAGGGAAGGGGCTGGAGTGGGTCTCAGCTATTAGTGGTAGTGGTGGTAGCACATACTACGCAGACTCCGTGAAGGGCCGGTTCACCATCTCCAGAGACAATTCCAAGAACACGCTGTATCTGCAAATGAACAGCCTGAGAGCCGAGGACACGGCCGTATATTACTGTGCGAAAGGGCATGATTACGTTTGGGGGAGTTATGCTTATACCAGGACAATTGACTACTGGGGCCAAGGAACCCTGGTCACCGTCTCCTCA"
# IGKV1-12*01 and IGKJ2*01, codon 1 through FR4
KAPPA_DNA = "GACATCCAGATGACCCAGTCTCCATCTTCCGTGTCTGCATCTGTAGGAGACAGAGTCACCATCACTTGTCGGGCGAGTCAGGGTATTAGCAGCTGGTTAGCCTGGTATCAGCAGAAACCAGGGAAAGCCCCTAAGCTCCTGATCTATGCTGCATCCAGTTTGCAAAGTGGGGTCCCATCAAGGTTCAGCGGCAGTGGATCTGGGACAGATTTCACTCTCACCATCAGCAGCCTGCAGCCTGAAGATTTTGCAACTTACTATTGTCAACAGGCTAACAGTTTCCCTCACACTTTTGGCCAGGGGACCAAGCTGGAGATCAAA"
# HEAVY_DNA with one base lost at 217, in the codon of IMGT position 81 (FR3)
HEAVY_DNA_LOST_BASE = HEAVY_DNA[:217] + HEAVY_DNA[218:]
SCFV_DNA = HEAVY_DNA + "GGTGGAGGCGGTTCA" * 3 + KAPPA_DNA


def reverse_complement(dna):
    return dna[::-1].translate(str.maketrans("ACGT", "TGCA"))


# A forward read, a reverse one, a frameshifted one, an scFv read on its reverse strand, one too
# short to number and one with no domain
NUCLEOTIDE_READS = [
    HEAVY_DNA,
    reverse_complement(HEAVY_DNA),
    HEAVY_DNA_LOST_BASE,
    reverse_complement(SCFV_DNA),
    "ACGT",
    "A" * 120,
]
NUCLEOTIDE_FUNCTIONS = [
    "number_nucleotide",
    "number_domains_nucleotide",
    "segment_nucleotide",
    "segment_domains_nucleotide",
]


def as_nucleotide_numbering(row: dict) -> dict:
    """A Polars nucleotide numbering row in the shape of `asdict` of
    `NucleotideAnnotator.number`'s result: its lists of structs back into dicts."""
    if row["numbering"] is None:
        return row
    return {
        **row,
        "numbering": {r["position"]: r["residue"] for r in row["numbering"]},
        "codon_spans": {
            s["position"]: (s["start"], s["end"]) for s in row["codon_spans"]
        },
    }


def as_nucleotide_segmentation(segments) -> dict:
    """`NucleotideAnnotator.segment`'s `(bases, amino_acids, strand)` in the shape of a Polars
    nucleotide segmentation row."""
    from dataclasses import asdict

    bases, amino_acids, strand = segments
    return {
        "bases": asdict(bases),
        "amino_acids": asdict(amino_acids),
        "strand": strand,
    }


def nucleotide_expression(function: str, annotator, prebuilt: bool):
    """`function` on the read column, with `annotator` itself or with the names it was built
    from."""
    if prebuilt:
        return getattr(imp, function)("read", annotator=annotator)
    return getattr(imp, function)("read", chains=["ig"], scheme="IMGT")


@pytest.fixture(scope="module")
def nucleotide_annotator():
    return immunum.NucleotideAnnotator(["ig"], "IMGT")


class TestPolarsNucleotideMatchesAnnotator:
    """Every nucleotide expression returns what `NucleotideAnnotator` returns for the same read,
    with the same fields."""

    @PREBUILT
    def test_number(self, nucleotide_annotator, prebuilt):
        from dataclasses import asdict, fields
        from immunum import NucleotideNumberingResult

        expr = nucleotide_expression(
            "number_nucleotide", nucleotide_annotator, prebuilt
        )
        rows = (
            polars.DataFrame({"read": NUCLEOTIDE_READS})
            .select(expr.alias("n"))
            .unnest("n")
            .to_dicts()
        )
        assert list(rows[0]) == [f.name for f in fields(NucleotideNumberingResult)]
        assert [as_nucleotide_numbering(row) for row in rows] == [
            asdict(nucleotide_annotator.number(read)) for read in NUCLEOTIDE_READS
        ]

    @PREBUILT
    def test_segment(self, nucleotide_annotator, prebuilt):
        expr = nucleotide_expression(
            "segment_nucleotide", nucleotide_annotator, prebuilt
        )
        rows = (
            polars.DataFrame({"read": NUCLEOTIDE_READS})
            .select(expr.alias("s"))
            .unnest("s")
            .to_dicts()
        )
        assert rows == [
            as_nucleotide_segmentation(nucleotide_annotator.segment(read))
            for read in NUCLEOTIDE_READS
        ]

    @PREBUILT
    @pytest.mark.parametrize(
        "function", ["number_domains_nucleotide", "segment_domains_nucleotide"]
    )
    def test_domains(self, nucleotide_annotator, function, prebuilt):
        from dataclasses import asdict

        reads = [*NUCLEOTIDE_READS, None]
        expr = nucleotide_expression(function, nucleotide_annotator, prebuilt)
        rows = polars.DataFrame({"read": reads}).select(expr.alias("d"))["d"].to_list()
        if function == "number_domains_nucleotide":
            got = [
                None if row is None else [as_nucleotide_numbering(d) for d in row]
                for row in rows
            ]
            expected = [
                None
                if read is None
                else [asdict(d) for d in nucleotide_annotator.number_domains(read)]
                for read in reads
            ]
        else:
            got = rows
            expected = [
                None
                if read is None
                else [
                    as_nucleotide_segmentation(d)
                    for d in nucleotide_annotator.segment_domains(read)
                ]
                for read in reads
            ]
        assert got == expected
        assert [None if row is None else len(row) for row in got] == [
            1,
            1,
            1,
            2,
            1,
            1,
            None,
        ]


class TestPolarsNucleotide:
    def test_number_dtype(self):
        df = polars.DataFrame({"read": [HEAVY_DNA]}).select(
            imp.number_nucleotide("read", chains=["ig"], scheme="IMGT").alias("n")
        )
        assert df["n"].dtype == polars.Struct(
            {
                "chain": polars.String,
                "scheme": polars.String,
                "confidence": polars.Float32,
                "numbering": polars.List(
                    polars.Struct({"position": polars.String, "residue": polars.String})
                ),
                "query_start": polars.UInt32,
                "query_end": polars.UInt32,
                "strand": polars.String,
                "codon_spans": polars.List(
                    polars.Struct(
                        {
                            "position": polars.String,
                            "start": polars.UInt32,
                            "end": polars.UInt32,
                        }
                    )
                ),
                "frameshifts": polars.List(
                    polars.Struct(
                        {
                            "position": polars.String,
                            "kind": polars.String,
                            "length": polars.UInt32,
                            "imputed": polars.Boolean,
                        }
                    )
                ),
                "translated": polars.String,
                "is_productive": polars.Boolean,
                "error": polars.String,
                "error_kind": polars.String,
            }
        )

    def test_segment_dtype(self):
        df = polars.DataFrame({"read": [HEAVY_DNA]}).select(
            imp.segment_nucleotide("read", chains=["ig"], scheme="IMGT").alias("s"),
            imp.segment("read", chains=["ig"], scheme="IMGT").alias("protein"),
        )
        assert df["s"].dtype == polars.Struct(
            {
                "bases": df["protein"].dtype,
                "amino_acids": df["protein"].dtype,
                "strand": polars.String,
            }
        )

    @pytest.mark.parametrize("function", ["number_nucleotide", "segment_nucleotide"])
    def test_a_null_read_gives_a_null_row(self, function):
        expr = getattr(imp, function)("read", chains=["ig"], scheme="IMGT")
        [row] = (
            polars.DataFrame({"read": [None]}, schema={"read": polars.String})
            .select(expr.alias("r"))
            .unnest("r")
            .to_dicts()
        )

        def leaves(value):
            if isinstance(value, dict):
                return [leaf for v in value.values() for leaf in leaves(v)]
            return [value]

        assert set(leaves(row)) == {None}

    def test_repair_frameshifts_is_passed_on(self):
        expr = imp.number_nucleotide(
            "read",
            chains=["ig"],
            scheme="IMGT",
            min_confidence=0.0,
            repair_frameshifts=False,
        )
        [row] = (
            polars.DataFrame({"read": [HEAVY_DNA_LOST_BASE]})
            .select(expr.alias("n"))["n"]
            .to_list()
        )
        assert row["frameshifts"] == []
        assert {s["end"] - s["start"] for s in row["codon_spans"]} == {3}

    def test_reverse_complement_is_passed_on(self):
        expr = imp.number_nucleotide(
            "read", chains=["ig"], scheme="IMGT", reverse_complement=False
        )
        [row] = (
            polars.DataFrame({"read": [reverse_complement(HEAVY_DNA)]})
            .select(expr.alias("n"))["n"]
            .to_list()
        )
        assert row["error_kind"] == "low_confidence"

    @pytest.mark.parametrize(
        "options",
        [
            {"chains": ["ig"], "scheme": "IMGT"},
            {"min_confidence": 0.3},
            {"repair_frameshifts": False},
            {"reverse_complement": True},
        ],
        ids=["names", "min_confidence", "repair_frameshifts", "reverse_complement"],
    )
    def test_options_and_an_annotator_together_raise(
        self, nucleotide_annotator, options
    ):
        with pytest.raises(TypeError):
            imp.number_nucleotide("read", annotator=nucleotide_annotator, **options)

    @pytest.mark.parametrize("function", NUCLEOTIDE_FUNCTIONS)
    def test_neither_names_nor_an_annotator_raise(self, function):
        with pytest.raises(TypeError):
            getattr(imp, function)("read")

    @pytest.mark.parametrize("function", NUCLEOTIDE_FUNCTIONS)
    @pytest.mark.parametrize("case", ERROR_CASES["setup"])
    def test_setup_raises_when_the_expression_is_built(self, case, function):
        with pytest.raises(immunum.Error) as raised:
            getattr(imp, function)(
                "read",
                chains=case["chains"],
                scheme=case["scheme"],
                min_confidence=case["min_confidence"],
            )
        assert raised.value.kind == case["kind"]
        assert str(raised.value) == case["message"]
