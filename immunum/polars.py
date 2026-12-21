from __future__ import annotations

import warnings
from pathlib import Path
from typing import TYPE_CHECKING

try:
    import polars as pl
    from polars.plugins import register_plugin_function
except ImportError as e:
    raise ImportError(
        'polars is required to use immunum.polars. Install it with: pip install "immunum[polars]"'
    ) from e

from immunum._internal import _Annotator  # noqa: F401
from immunum import Annotator, NucleotideAnnotator

if TYPE_CHECKING:
    from immunum.typing import IntoExprColumn


LIB = Path(__file__).parent


def _plugin(
    expr: IntoExprColumn,
    function: str,
    chains: list[str] | None,
    scheme: str | None,
    min_confidence: float | None,
    annotator: Annotator | None,
) -> pl.Expr:
    """The plugin `function` with `annotator`, or with one built from the names now.

    Building it here raises `immunum.Error` for a bad name when the expression is built, not
    when the query runs.
    """
    if annotator is not None:
        if chains is not None or scheme is not None or min_confidence is not None:
            raise TypeError(
                "pass either `annotator` or `chains`, `scheme` and `min_confidence`, not both"
            )
    elif chains is None or scheme is None:
        raise TypeError("pass `chains` and `scheme`, or a prebuilt `annotator`")
    else:
        annotator = Annotator(chains, scheme, min_confidence)
    return register_plugin_function(
        args=[expr],
        plugin_path=LIB,
        function_name=f"{function}_class_struct_expr",
        is_elementwise=True,
        kwargs={"annotator": annotator._annotator},
    )


def number(
    expr: IntoExprColumn,
    *,
    chains: list[str] | None = None,
    scheme: str | None = None,
    min_confidence: float | None = None,
    annotator: Annotator | None = None,
) -> pl.Expr:
    """Number sequences as a Polars expression.

    Each row gets the fields `Annotator.number` returns: `chain`, `scheme`, `confidence`,
    `numbering` (a list of `{position, residue}` structs), `query_start`, `query_end`, `error`
    and `error_kind`. On failure, `error` and `error_kind` are set and every other field is null.

    Pass either `chains` and `scheme` (and optionally `min_confidence`), or a prebuilt
    `annotator`; both give the same result and run as fast. Either way the names are checked
    when the expression is built, so a bad one raises `immunum.Error` straight away.

    Example:

    ```python
    import polars as pl
    import immunum.polars as imp

    df = pl.DataFrame(
        {
            "sequence": [
                "QVQLVQSGAEVKRPGSSVTVSCKASGGSFSTYALSWVRQAPGRGLEWMGGVIPLLTITNYAPRFQGRITITADRSTSTAYLELNSLRPEDTAVYYCAREGTTGKPIGAFAHWGQGTLVTVSS",
                "DIQMTQSPSSLSASVGDRVTITCRASQDVNTAVAWYQQKPGKAPKLLIYSASFLYSGVPSRFSGSRSGTDFTLTISSLQPEDFATYYCQQHYTTPPTFGQGTKVEIK",
            ]
        }
    ).select(
        imp.number(
            "sequence",
            chains=["h", "k"],
            scheme="imgt",
        ).alias("numbering")
    )
    assert df.dtypes == [
        pl.Struct(
            {
                "chain": pl.String,
                "scheme": pl.String,
                "confidence": pl.Float32,
                "numbering": pl.List(
                    pl.Struct(
                        {
                            "position": pl.String,
                            "residue": pl.String,
                        }
                    )
                ),
                "query_start": pl.UInt32,
                "query_end": pl.UInt32,
                "error": pl.String,
                "error_kind": pl.String,
            }
        )
    ]
    print(
        df.select(
            pl.col(
                "numbering"
            ).struct.unnest()
        )
    )

    # shape: (2, 8)
    # ┌───────┬────────┬────────────┬─────────────────────────────────┬─────────────┬───────────┬───────┬────────────┐
    # │ chain ┆ scheme ┆ confidence ┆ numbering                       ┆ query_start ┆ query_end ┆ error ┆ error_kind │
    # │ ---   ┆ ---    ┆ ---        ┆ ---                             ┆ ---         ┆ ---       ┆ ---   ┆ ---        │
    # │ str   ┆ str    ┆ f32        ┆ list[struct[2]]                 ┆ u32         ┆ u32       ┆ str   ┆ str        │
    # ╞═══════╪════════╪════════════╪═════════════════════════════════╪═════════════╪═══════════╪═══════╪════════════╡
    # │ H     ┆ IMGT   ┆ 0.772661   ┆ [{"1","Q"}, {"2","V"}, … {"128… ┆ 0           ┆ 121       ┆ null  ┆ null       │
    # │ K     ┆ IMGT   ┆ 0.898609   ┆ [{"1","D"}, {"2","I"}, … {"127… ┆ 0           ┆ 106       ┆ null  ┆ null       │
    # └───────┴────────┴────────────┴─────────────────────────────────┴─────────────┴───────────┴───────┴────────────┘

    # One row per numbered residue
    print(
        df.select(
            pl.col(
                "numbering"
            ).struct.field(
                "chain",
                "numbering",
            )
        )
        .explode("numbering")
        .unnest("numbering")
        .head(3)
    )

    # shape: (3, 3)
    # ┌───────┬──────────┬─────────┐
    # │ chain ┆ position ┆ residue │
    # │ ---   ┆ ---      ┆ ---     │
    # │ str   ┆ str      ┆ str     │
    # ╞═══════╪══════════╪═════════╡
    # │ H     ┆ 1        ┆ Q       │
    # │ H     ┆ 2        ┆ V       │
    # │ H     ┆ 3        ┆ Q       │
    # └───────┴──────────┴─────────┘
    ```

    Args:
        expr (IntoExprColumn): input polars expression (e.g. `pl.col('sequence')`)
        chains (list[str] | None): chains to consider, as for `Annotator`. Required unless
            `annotator` is given.
        scheme (str | None): numbering scheme, as for `Annotator`. Required unless
            `annotator` is given.
        min_confidence (float | None, optional): minimum alignment confidence, as for
            `Annotator`. Defaults to None (corresponds to 0.5).
        annotator (Annotator | None, optional): a prebuilt `Annotator` to use instead of
            `chains`, `scheme` and `min_confidence`.

    Returns:
        A struct expression with the fields above, every one null for a null sequence.

    Raises:
        immunum.Error: If `chains`, `scheme` or `min_confidence` is wrong, as for `Annotator`.
        TypeError: If both or neither of `annotator` and the names are given.
    """
    return _plugin(expr, "numbering", chains, scheme, min_confidence, annotator)


def number_domains(
    expr: IntoExprColumn,
    *,
    chains: list[str] | None = None,
    scheme: str | None = None,
    min_confidence: float | None = None,
    annotator: Annotator | None = None,
) -> pl.Expr:
    """Number every variable domain in each sequence, such as both domains of an scFv.

    Each row gets a list with one struct per domain, ordered by position, each with the fields
    `number` returns for that domain; the list is never empty. A sequence without a domain gets
    a single struct with `error` and `error_kind` set and every other field null: `low_confidence`
    when no alignment reaches `min_confidence`, as `number` reports it, or `domain_too_short` when
    the best alignment is confident but shorter than a domain must be. So does an invalid sequence
    (shorter than 30 or longer than 10,000 residues, or holding a character that isn't a letter),
    with `invalid_sequence`.

    A domain that lacks its first IMGT positions (a light chain starting at position 2, say) and
    directly follows other residues, such as a linker, can have the residue just before it
    numbered as its first position: IMGT position 1 is so variable that the sequence alone can't
    tell a linker residue from the domain's own first residue.

    Pass either `chains` and `scheme`, or a prebuilt `annotator`, as for `number`.

    Example:

    ```python
    import polars as pl
    import immunum.polars as imp

    heavy = "QVQLVQSGAEVKRPGSSVTVSCKASGGSFSTYALSWVRQAPGRGLEWMGGVIPLLTITNYAPRFQGRITITADRSTSTAYLELNSLRPEDTAVYYCAREGTTGKPIGAFAHWGQGTLVTVSS"
    kappa = "DIQMTQSPSSLSASVGDRVTITCRASQDVNTAVAWYQQKPGKAPKLLIYSASFLYSGVPSRFSGSRSGTDFTLTISSLQPEDFATYYCQQHYTTPPTFGQGTKVEIK"

    df = pl.DataFrame(
        {
            "sequence": [
                heavy
                + "GGGGSGGGGSGGGGS"
                + kappa,
                heavy,
            ]
        }
    ).select(
        imp.number_domains(
            "sequence",
            chains=["ig"],
            scheme="imgt",
        ).alias("domains")
    )

    # One row per domain
    print(
        df.with_row_index("sequence")
        .explode("domains")
        .unnest("domains")
        .select(
            "sequence",
            "chain",
            "confidence",
            "query_start",
            "query_end",
        )
    )
    ```

    Args:
        expr (IntoExprColumn): input polars expression (e.g. `pl.col('sequence')`)
        chains (list[str] | None): chains to consider, as for `Annotator`. Required unless
            `annotator` is given.
        scheme (str | None): numbering scheme, as for `Annotator`. Required unless
            `annotator` is given.
        min_confidence (float | None, optional): minimum alignment confidence, as for
            `Annotator`. Defaults to None (corresponds to 0.5).
        annotator (Annotator | None, optional): a prebuilt `Annotator` to use instead of
            `chains`, `scheme` and `min_confidence`.

    Returns:
        A list-of-struct expression with one struct per domain; null for a null sequence.

    Raises:
        immunum.Error: If `chains`, `scheme` or `min_confidence` is wrong, as for `Annotator`.
        TypeError: If both or neither of `annotator` and the names are given.
    """
    return _plugin(expr, "number_domains", chains, scheme, min_confidence, annotator)


def segment(
    expr: IntoExprColumn,
    *,
    chains: list[str] | None = None,
    scheme: str | None = None,
    min_confidence: float | None = None,
    annotator: Annotator | None = None,
) -> pl.Expr:
    """Split sequences into FR/CDR regions as a Polars expression.

    Each row gets `prefix`, `fr1`, `cdr1`, `fr2`, `cdr2`, `fr3`, `cdr3`, `fr4`, `postfix`,
    `error` and `error_kind`. The segments join back into the sequence. On failure, `error` and
    `error_kind` are set and every segment is null.

    Pass either `chains` and `scheme`, or a prebuilt `annotator`, as for `number`.

    Example:

    ```python
    import polars as pl
    import immunum.polars as imp

    df = pl.DataFrame(
        {
            "sequence": [
                "QVQLVQSGAEVKRPGSSVTVSCKASGGSFSTYALSWVRQAPGRGLEWMGGVIPLLTITNYAPRFQGRITITADRSTSTAYLELNSLRPEDTAVYYCAREGTTGKPIGAFAHWGQGTLVTVSS",
                "DIQMTQSPSSLSASVGDRVTITCRASQDVNTAVAWYQQKPGKAPKLLIYSASFLYSGVPSRFSGSRSGTDFTLTISSLQPEDFATYYCQQHYTTPPTFGQGTKVEIK",
            ]
        }
    ).select(
        imp.segment(
            "sequence",
            chains=["h", "k", "l"],
            scheme="imgt",
            min_confidence=0.0,
        ).alias("segmentation")
    )
    assert df[
        "segmentation"
    ].dtype == pl.Struct(
        {
            "prefix": pl.String,
            "fr1": pl.String,
            "cdr1": pl.String,
            "fr2": pl.String,
            "cdr2": pl.String,
            "fr3": pl.String,
            "cdr3": pl.String,
            "fr4": pl.String,
            "postfix": pl.String,
            "error": pl.String,
            "error_kind": pl.String,
        }
    )
    print(
        df.select(
            pl.col(
                "segmentation"
            ).struct.unnest()
        )
    )
    ```

    Args:
        expr (IntoExprColumn): input polars expression (e.g. `pl.col('sequence')`)
        chains (list[str] | None): chains to consider, as for `Annotator`. Required unless
            `annotator` is given.
        scheme (str | None): numbering scheme, as for `Annotator`. Required unless
            `annotator` is given.
        min_confidence (float | None, optional): minimum alignment confidence, as for
            `Annotator`. Defaults to None (corresponds to 0.5).
        annotator (Annotator | None, optional): a prebuilt `Annotator` to use instead of
            `chains`, `scheme` and `min_confidence`.

    Returns:
        A struct expression with the regions above, every field null for a null sequence.

    Raises:
        immunum.Error: If `chains`, `scheme` or `min_confidence` is wrong, as for `Annotator`.
        TypeError: If both or neither of `annotator` and the names are given.
    """
    return _plugin(expr, "segmentation", chains, scheme, min_confidence, annotator)


def segment_domains(
    expr: IntoExprColumn,
    *,
    chains: list[str] | None = None,
    scheme: str | None = None,
    min_confidence: float | None = None,
    annotator: Annotator | None = None,
) -> pl.Expr:
    """Split every variable domain in each sequence into FR/CDR regions.

    Each row gets a list with one struct per domain, ordered by position, each with the fields
    `segment` returns. Every residue lands in exactly one domain's regions: a domain's `prefix`
    holds the residues since the previous domain (or the start of the sequence), and only the
    last domain has the residues after it as its `postfix`, so all domains' regions in order
    rebuild the sequence. The list is never empty: a sequence without a domain, or an invalid one,
    gets a single struct with `error` and `error_kind` set and every segment null, as for
    `number_domains`.

    Pass either `chains` and `scheme`, or a prebuilt `annotator`, as for `number`.

    Example:

    ```python
    import polars as pl
    import immunum.polars as imp

    heavy = "QVQLVQSGAEVKRPGSSVTVSCKASGGSFSTYALSWVRQAPGRGLEWMGGVIPLLTITNYAPRFQGRITITADRSTSTAYLELNSLRPEDTAVYYCAREGTTGKPIGAFAHWGQGTLVTVSS"
    kappa = "DIQMTQSPSSLSASVGDRVTITCRASQDVNTAVAWYQQKPGKAPKLLIYSASFLYSGVPSRFSGSRSGTDFTLTISSLQPEDFATYYCQQHYTTPPTFGQGTKVEIK"

    df = pl.DataFrame(
        {
            "sequence": [
                heavy
                + "GGGGSGGGGSGGGGS"
                + kappa
            ]
        }
    ).select(
        imp.segment_domains(
            "sequence",
            chains=["ig"],
            scheme="imgt",
        ).alias("domains")
    )

    # One row per domain
    print(
        df.explode("domains")
        .unnest("domains")
        .select(
            "prefix",
            "cdr1",
            "cdr2",
            "cdr3",
        )
    )
    ```

    Args:
        expr (IntoExprColumn): input polars expression (e.g. `pl.col('sequence')`)
        chains (list[str] | None): chains to consider, as for `Annotator`. Required unless
            `annotator` is given.
        scheme (str | None): numbering scheme, as for `Annotator`. Required unless
            `annotator` is given.
        min_confidence (float | None, optional): minimum alignment confidence, as for
            `Annotator`. Defaults to None (corresponds to 0.5).
        annotator (Annotator | None, optional): a prebuilt `Annotator` to use instead of
            `chains`, `scheme` and `min_confidence`.

    Returns:
        A list-of-struct expression with one struct per domain; null for a null sequence.

    Raises:
        immunum.Error: If `chains`, `scheme` or `min_confidence` is wrong, as for `Annotator`.
        TypeError: If both or neither of `annotator` and the names are given.
    """
    return _plugin(expr, "segment_domains", chains, scheme, min_confidence, annotator)


def _nucleotide_plugin(
    expr: IntoExprColumn,
    function: str,
    chains: list[str] | None,
    scheme: str | None,
    min_confidence: float | None,
    repair_frameshifts: bool | None,
    reverse_complement: bool | None,
    annotator: NucleotideAnnotator | None,
) -> pl.Expr:
    """The nucleotide plugin `function` with `annotator`, or with one built from the
    arguments now, as `_plugin` does for protein."""
    options = (min_confidence, repair_frameshifts, reverse_complement)
    if annotator is not None:
        if chains is not None or scheme is not None or options != (None, None, None):
            raise TypeError(
                "pass either `annotator` or `chains`, `scheme`, `min_confidence`, "
                "`repair_frameshifts` and `reverse_complement`, not both"
            )
    elif chains is None or scheme is None:
        raise TypeError("pass `chains` and `scheme`, or a prebuilt `annotator`")
    else:
        annotator = NucleotideAnnotator(
            chains,
            scheme,
            min_confidence,
            repair_frameshifts=True
            if repair_frameshifts is None
            else repair_frameshifts,
            reverse_complement=True
            if reverse_complement is None
            else reverse_complement,
        )
    return register_plugin_function(
        args=[expr],
        plugin_path=LIB,
        function_name=f"{function}_nucleotide_class_struct_expr",
        is_elementwise=True,
        kwargs={"annotator": annotator._annotator._state()},
    )


def number_nucleotide(
    expr: IntoExprColumn,
    *,
    chains: list[str] | None = None,
    scheme: str | None = None,
    min_confidence: float | None = None,
    repair_frameshifts: bool | None = None,
    reverse_complement: bool | None = None,
    annotator: NucleotideAnnotator | None = None,
) -> pl.Expr:
    """Number nucleotide reads as a Polars expression (experimental).

    Each row gets the fields `NucleotideAnnotator.number` returns, in its order, with its dicts
    as lists of structs, as `number` does for `Annotator`: `chain`, `scheme`, `confidence`,
    `numbering` (a list of `{position, residue}` structs, the residue each codon translates
    to), `query_start`, `query_end`, `strand` (`"forward"` or `"reverse"`), `codon_spans` (a
    list of `{position, start, end}` structs, each codon's bases on `strand`, end exclusive, in
    the order of `numbering`), `frameshifts` (a list of `{position, kind, length, imputed}`
    structs, one per repaired frameshift), `translated`, `is_productive`, `error` and
    `error_kind`. On failure, `error` and `error_kind` are set and every other field is null.

    Pass either `chains` and `scheme` (and optionally `min_confidence`, `repair_frameshifts`
    and `reverse_complement`), or a prebuilt `NucleotideAnnotator` as `annotator`, as for
    `number`.

    Example:

    ```python
    import polars as pl
    import immunum.polars as imp

    # IGHV3-23, IGHD3-16 and IGHJ4: codon 1 through FR4
    read = "GAGGTGCAGCTGTTGGAGTCTGGGGGAGGCTTGGTACAGCCTGGGGGGTCCCTGAGACTCTCCTGTGCAGCCTCTGGATTCACCTTTAGCAGCTATGCCATGAGCTGGGTCCGCCAGGCTCCAGGGAAGGGGCTGGAGTGGGTCTCAGCTATTAGTGGTAGTGGTGGTAGCACATACTACGCAGACTCCGTGAAGGGCCGGTTCACCATCTCCAGAGACAATTCCAAGAACACGCTGTATCTGCAAATGAACAGCCTGAGAGCCGAGGACACGGCCGTATATTACTGTGCGAAAGGGCATGATTACGTTTGGGGGAGTTATGCTTATACCAGGACAATTGACTACTGGGGCCAAGGAACCCTGGTCACCGTCTCCTCA"

    df = pl.DataFrame(
        {
            "read": [
                read,
                # One base lost in FR3
                read[:217] + read[218:],
            ]
        }
    ).select(
        imp.number_nucleotide(
            "read",
            chains=["ig"],
            scheme="imgt",
        ).alias("numbering")
    )
    rows = df["numbering"].to_list()
    assert [
        row["strand"] for row in rows
    ] == [
        "forward",
        "forward",
    ]
    assert rows[0]["codon_spans"][0] == {
        "position": "1",
        "start": 0,
        "end": 3,
    }
    assert rows[1]["frameshifts"] == [
        {
            "position": "81",
            "kind": "deletion",
            "length": 1,
            "imputed": False,
        }
    ]
    assert [
        row["is_productive"] for row in rows
    ] == [
        True,
        False,
    ]
    ```

    Args:
        expr (IntoExprColumn): input polars expression (e.g. `pl.col('read')`)
        chains (list[str] | None): chains to consider, as for `NucleotideAnnotator`. Required
            unless `annotator` is given.
        scheme (str | None): numbering scheme, as for `NucleotideAnnotator`. Required unless
            `annotator` is given.
        min_confidence (float | None, optional): minimum alignment confidence, as for
            `NucleotideAnnotator`. Defaults to None (corresponds to 0.5).
        repair_frameshifts (bool | None, optional): whether frameshifts are repaired, as for
            `NucleotideAnnotator`. Defaults to None (corresponds to True).
        reverse_complement (bool | None, optional): whether a read is also aligned on its
            reverse complement, as for `NucleotideAnnotator`. Defaults to None (corresponds
            to True).
        annotator (NucleotideAnnotator | None, optional): a prebuilt `NucleotideAnnotator` to
            use instead of the other arguments.

    Returns:
        A struct expression with the fields above, every one null for a null read.

    Raises:
        immunum.Error: If `chains`, `scheme` or `min_confidence` is wrong, as for
            `NucleotideAnnotator`.
        TypeError: If both or neither of `annotator` and the names are given.
    """
    return _nucleotide_plugin(
        expr,
        "numbering",
        chains,
        scheme,
        min_confidence,
        repair_frameshifts,
        reverse_complement,
        annotator,
    )


def number_domains_nucleotide(
    expr: IntoExprColumn,
    *,
    chains: list[str] | None = None,
    scheme: str | None = None,
    min_confidence: float | None = None,
    repair_frameshifts: bool | None = None,
    reverse_complement: bool | None = None,
    annotator: NucleotideAnnotator | None = None,
) -> pl.Expr:
    """Number every variable domain in each nucleotide read, such as both domains of an
    scFv (experimental).

    Each row gets a list with one struct per domain, ordered by position on their strand, each
    with the fields `number_nucleotide` returns for that domain; the list is never empty. The
    domains after the first are searched for on the first domain's strand. A read without a
    domain, or an invalid one, gets a single struct with `error` and `error_kind` set and every
    other field null, as for `number_domains`.

    Pass either the names or a prebuilt `annotator`, as for `number_nucleotide`.

    Example:

    ```python
    import polars as pl
    import immunum.polars as imp

    # IGHV3-23, IGHD3-16 and IGHJ4; IGKV1-12 and IGKJ2: codon 1 through FR4
    heavy = "GAGGTGCAGCTGTTGGAGTCTGGGGGAGGCTTGGTACAGCCTGGGGGGTCCCTGAGACTCTCCTGTGCAGCCTCTGGATTCACCTTTAGCAGCTATGCCATGAGCTGGGTCCGCCAGGCTCCAGGGAAGGGGCTGGAGTGGGTCTCAGCTATTAGTGGTAGTGGTGGTAGCACATACTACGCAGACTCCGTGAAGGGCCGGTTCACCATCTCCAGAGACAATTCCAAGAACACGCTGTATCTGCAAATGAACAGCCTGAGAGCCGAGGACACGGCCGTATATTACTGTGCGAAAGGGCATGATTACGTTTGGGGGAGTTATGCTTATACCAGGACAATTGACTACTGGGGCCAAGGAACCCTGGTCACCGTCTCCTCA"
    kappa = "GACATCCAGATGACCCAGTCTCCATCTTCCGTGTCTGCATCTGTAGGAGACAGAGTCACCATCACTTGTCGGGCGAGTCAGGGTATTAGCAGCTGGTTAGCCTGGTATCAGCAGAAACCAGGGAAAGCCCCTAAGCTCCTGATCTATGCTGCATCCAGTTTGCAAAGTGGGGTCCCATCAAGGTTCAGCGGCAGTGGATCTGGGACAGATTTCACTCTCACCATCAGCAGCCTGCAGCCTGAAGATTTTGCAACTTACTATTGTCAACAGGCTAACAGTTTCCCTCACACTTTTGGCCAGGGGACCAAGCTGGAGATCAAA"
    linker = "GGTGGAGGCGGTTCA" * 3  # (G4S)3

    df = pl.DataFrame(
        {
            "read": [
                heavy + linker + kappa,
                heavy,
            ]
        }
    ).select(
        imp.number_domains_nucleotide(
            "read",
            chains=["ig"],
            scheme="imgt",
        ).alias("domains")
    )

    # One row per domain
    domains = (
        df.with_row_index("read")
        .explode("domains")
        .unnest("domains")
        .select("read", "chain", "strand")
    )
    assert domains.rows() == [
        (0, "H", "forward"),
        (0, "K", "forward"),
        (1, "H", "forward"),
    ]
    ```

    Args:
        expr (IntoExprColumn): input polars expression (e.g. `pl.col('read')`)
        chains (list[str] | None): chains to consider, as for `NucleotideAnnotator`. Required
            unless `annotator` is given.
        scheme (str | None): numbering scheme, as for `NucleotideAnnotator`. Required unless
            `annotator` is given.
        min_confidence (float | None, optional): minimum alignment confidence, as for
            `NucleotideAnnotator`. Defaults to None (corresponds to 0.5).
        repair_frameshifts (bool | None, optional): whether frameshifts are repaired, as for
            `NucleotideAnnotator`. Defaults to None (corresponds to True).
        reverse_complement (bool | None, optional): whether a read is also aligned on its
            reverse complement, as for `NucleotideAnnotator`. Defaults to None (corresponds
            to True).
        annotator (NucleotideAnnotator | None, optional): a prebuilt `NucleotideAnnotator` to
            use instead of the other arguments.

    Returns:
        A list-of-struct expression with one struct per domain; null for a null read.

    Raises:
        immunum.Error: If `chains`, `scheme` or `min_confidence` is wrong, as for
            `NucleotideAnnotator`.
        TypeError: If both or neither of `annotator` and the names are given.
    """
    return _nucleotide_plugin(
        expr,
        "number_domains",
        chains,
        scheme,
        min_confidence,
        repair_frameshifts,
        reverse_complement,
        annotator,
    )


def segment_nucleotide(
    expr: IntoExprColumn,
    *,
    chains: list[str] | None = None,
    scheme: str | None = None,
    min_confidence: float | None = None,
    repair_frameshifts: bool | None = None,
    reverse_complement: bool | None = None,
    annotator: NucleotideAnnotator | None = None,
) -> pl.Expr:
    """Split nucleotide reads into FR/CDR regions as a Polars expression (experimental).

    Each row gets what `NucleotideAnnotator.segment` returns, `(bases, amino_acids, strand)`,
    as a struct with those three fields. `bases` and `amino_acids` each have the fields
    `segment` gives for protein: `prefix`, `fr1`, `cdr1`, `fr2`, `cdr2`, `fr3`, `cdr3`, `fr4`,
    `postfix`, `error` and `error_kind`. `bases` holds each region's bases on `strand`, and they
    join back into the read on that strand; `amino_acids` holds their amino acids, frameshifts
    repaired. The bases around the domain aren't translated, so only `bases` has them, in
    `prefix` and `postfix`. On `"reverse"` the bases come from the reverse complement, which is
    written with T: an RNA read gets T there, not U. On failure, `bases` and `amino_acids` both have `error` and
    `error_kind` set and every region null, and `strand` is null.

    Pass either the names or a prebuilt `annotator`, as for `number_nucleotide`.

    Example:

    ```python
    import polars as pl
    import immunum.polars as imp

    # IGHV3-23, IGHD3-16 and IGHJ4: codon 1 through FR4
    read = "GAGGTGCAGCTGTTGGAGTCTGGGGGAGGCTTGGTACAGCCTGGGGGGTCCCTGAGACTCTCCTGTGCAGCCTCTGGATTCACCTTTAGCAGCTATGCCATGAGCTGGGTCCGCCAGGCTCCAGGGAAGGGGCTGGAGTGGGTCTCAGCTATTAGTGGTAGTGGTGGTAGCACATACTACGCAGACTCCGTGAAGGGCCGGTTCACCATCTCCAGAGACAATTCCAAGAACACGCTGTATCTGCAAATGAACAGCCTGAGAGCCGAGGACACGGCCGTATATTACTGTGCGAAAGGGCATGATTACGTTTGGGGGAGTTATGCTTATACCAGGACAATTGACTACTGGGGCCAAGGAACCCTGGTCACCGTCTCCTCA"

    df = pl.DataFrame(
        {"read": [read]}
    ).select(
        imp.segment_nucleotide(
            "read",
            chains=["ig"],
            scheme="imgt",
        ).alias("segmentation")
    )
    cdr3 = df.select(
        bases=pl.col("segmentation")
        .struct.field("bases")
        .struct.field("cdr3"),
        amino_acids=pl.col("segmentation")
        .struct.field("amino_acids")
        .struct.field("cdr3"),
    )
    assert cdr3.row(0) == (
        "GCGAAAGGGCATGATTACGTTTGGGGGAGTTATGCTTATACCAGGACAATTGACTAC",
        "AKGHDYVWGSYAYTRTIDY",
    )
    ```

    Args:
        expr (IntoExprColumn): input polars expression (e.g. `pl.col('read')`)
        chains (list[str] | None): chains to consider, as for `NucleotideAnnotator`. Required
            unless `annotator` is given.
        scheme (str | None): numbering scheme, as for `NucleotideAnnotator`. Required unless
            `annotator` is given.
        min_confidence (float | None, optional): minimum alignment confidence, as for
            `NucleotideAnnotator`. Defaults to None (corresponds to 0.5).
        repair_frameshifts (bool | None, optional): whether frameshifts are repaired, as for
            `NucleotideAnnotator`. Defaults to None (corresponds to True).
        reverse_complement (bool | None, optional): whether a read is also aligned on its
            reverse complement, as for `NucleotideAnnotator`. Defaults to None (corresponds
            to True).
        annotator (NucleotideAnnotator | None, optional): a prebuilt `NucleotideAnnotator` to
            use instead of the other arguments.

    Returns:
        A struct expression with the fields above, every one null for a null read.

    Raises:
        immunum.Error: If `chains`, `scheme` or `min_confidence` is wrong, as for
            `NucleotideAnnotator`.
        TypeError: If both or neither of `annotator` and the names are given.
    """
    return _nucleotide_plugin(
        expr,
        "segmentation",
        chains,
        scheme,
        min_confidence,
        repair_frameshifts,
        reverse_complement,
        annotator,
    )


def segment_domains_nucleotide(
    expr: IntoExprColumn,
    *,
    chains: list[str] | None = None,
    scheme: str | None = None,
    min_confidence: float | None = None,
    repair_frameshifts: bool | None = None,
    reverse_complement: bool | None = None,
    annotator: NucleotideAnnotator | None = None,
) -> pl.Expr:
    """Split every variable domain in each nucleotide read into FR/CDR regions
    (experimental).

    Each row gets a list with one struct per domain, ordered by position, each with the fields
    `segment_nucleotide` returns. Every domain is read on the same strand, the best domain's,
    and every base lands in exactly one domain's `bases`: a domain's `prefix` holds the bases
    since the previous domain (or the start of the read), and only the last domain has the bases
    after it as its `postfix`, so all domains' `bases` in order rebuild the read on that strand.
    The list is never empty: a read without a domain, or an invalid one, gets a single struct
    whose `bases` and `amino_acids` have `error` and `error_kind` set and whose `strand` is
    null, as for `number_domains_nucleotide`.

    Pass either the names or a prebuilt `annotator`, as for `number_nucleotide`.

    Example:

    ```python
    import polars as pl
    import immunum.polars as imp

    # IGHV3-23, IGHD3-16 and IGHJ4; IGKV1-12 and IGKJ2: codon 1 through FR4
    heavy = "GAGGTGCAGCTGTTGGAGTCTGGGGGAGGCTTGGTACAGCCTGGGGGGTCCCTGAGACTCTCCTGTGCAGCCTCTGGATTCACCTTTAGCAGCTATGCCATGAGCTGGGTCCGCCAGGCTCCAGGGAAGGGGCTGGAGTGGGTCTCAGCTATTAGTGGTAGTGGTGGTAGCACATACTACGCAGACTCCGTGAAGGGCCGGTTCACCATCTCCAGAGACAATTCCAAGAACACGCTGTATCTGCAAATGAACAGCCTGAGAGCCGAGGACACGGCCGTATATTACTGTGCGAAAGGGCATGATTACGTTTGGGGGAGTTATGCTTATACCAGGACAATTGACTACTGGGGCCAAGGAACCCTGGTCACCGTCTCCTCA"
    kappa = "GACATCCAGATGACCCAGTCTCCATCTTCCGTGTCTGCATCTGTAGGAGACAGAGTCACCATCACTTGTCGGGCGAGTCAGGGTATTAGCAGCTGGTTAGCCTGGTATCAGCAGAAACCAGGGAAAGCCCCTAAGCTCCTGATCTATGCTGCATCCAGTTTGCAAAGTGGGGTCCCATCAAGGTTCAGCGGCAGTGGATCTGGGACAGATTTCACTCTCACCATCAGCAGCCTGCAGCCTGAAGATTTTGCAACTTACTATTGTCAACAGGCTAACAGTTTCCCTCACACTTTTGGCCAGGGGACCAAGCTGGAGATCAAA"
    linker = "GGTGGAGGCGGTTCA" * 3  # (G4S)3

    df = pl.DataFrame(
        {"read": [heavy + linker + kappa]}
    ).select(
        imp.segment_domains_nucleotide(
            "read",
            chains=["ig"],
            scheme="imgt",
        ).alias("domains")
    )

    # One row per domain, with its CDR3s
    cdr3 = (
        df.explode("domains")
        .unnest("domains")
        .select(
            pl.col("bases")
            .struct.field("cdr3")
            .alias("bases"),
            pl.col("amino_acids")
            .struct.field("cdr3")
            .alias("amino_acids"),
        )
    )
    assert cdr3[
        "amino_acids"
    ].to_list() == [
        "AKGHDYVWGSYAYTRTIDY",
        "QQANSFPHT",
    ]
    ```

    Args:
        expr (IntoExprColumn): input polars expression (e.g. `pl.col('read')`)
        chains (list[str] | None): chains to consider, as for `NucleotideAnnotator`. Required
            unless `annotator` is given.
        scheme (str | None): numbering scheme, as for `NucleotideAnnotator`. Required unless
            `annotator` is given.
        min_confidence (float | None, optional): minimum alignment confidence, as for
            `NucleotideAnnotator`. Defaults to None (corresponds to 0.5).
        repair_frameshifts (bool | None, optional): whether frameshifts are repaired, as for
            `NucleotideAnnotator`. Defaults to None (corresponds to True).
        reverse_complement (bool | None, optional): whether a read is also aligned on its
            reverse complement, as for `NucleotideAnnotator`. Defaults to None (corresponds
            to True).
        annotator (NucleotideAnnotator | None, optional): a prebuilt `NucleotideAnnotator` to
            use instead of the other arguments.

    Returns:
        A list-of-struct expression with one struct per domain; null for a null read.

    Raises:
        immunum.Error: If `chains`, `scheme` or `min_confidence` is wrong, as for
            `NucleotideAnnotator`.
        TypeError: If both or neither of `annotator` and the names are given.
    """
    return _nucleotide_plugin(
        expr,
        "segment_domains",
        chains,
        scheme,
        min_confidence,
        repair_frameshifts,
        reverse_complement,
        annotator,
    )


def numbering_method(expr: IntoExprColumn, *, annotator: Annotator) -> pl.Expr:
    """Deprecated: use `number(expr, annotator=annotator)`, which returns the same."""
    warnings.warn(
        "numbering_method is deprecated; use number(expr, annotator=annotator)",
        DeprecationWarning,
        stacklevel=2,
    )
    return number(expr, annotator=annotator)


def segmentation_method(expr: IntoExprColumn, *, annotator: Annotator) -> pl.Expr:
    """Deprecated: use `segment(expr, annotator=annotator)`, which returns the same."""
    warnings.warn(
        "segmentation_method is deprecated; use segment(expr, annotator=annotator)",
        DeprecationWarning,
        stacklevel=2,
    )
    return segment(expr, annotator=annotator)
