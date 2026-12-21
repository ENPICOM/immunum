from __future__ import annotations

import json
from pathlib import Path

import pytest

polars = pytest.importorskip("polars")

import immunum  # noqa: E402
import immunum.polars as imp  # noqa: E402

# The errors every interface reports, with their kinds and messages
ERROR_CASES = json.loads((Path(__file__).parent / "error_cases.json").read_text())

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
