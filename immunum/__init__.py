from immunum._internal import (  # noqa: F401
    Error,
    __version__,
    _Annotator,
    _NucleotideAnnotator,
    _regions_for,
    _scheme_supports_chain,
)
from dataclasses import dataclass, fields
from typing import Any, Optional


@dataclass(frozen=True)
class SegmentationResult:
    """
    FR/CDR regions of a sequence, plus the residues before and after the domain. Read a
    region as an attribute, such as `result.fr1`, or all of them in sequence order with
    `as_dict()`:

    ```python
    from immunum import Annotator

    annotator = Annotator(
        chains=["H", "K", "L"],
        scheme="imgt",
    )

    sequence = "QVQLVQSGAEVKRPGSSVTVSCKASGGSFSTYALSWVRQAPGRGLEWMGGVIPLLTITNYAPRFQGRITITADRSTSTAYLELNSLRPEDTAVYYCAREGTTGKPIGAFAHWGQGTLVTVSS"

    result = annotator.segment(sequence)
    assert (
        result.fr1
        == "QVQLVQSGAEVKRPGSSVTVSCKAS"
    )
    assert result.cdr1 == "GGSFSTYA"
    assert result.fr2 == "LSWVRQAPGRGLEWMGG"
    assert result.cdr2 == "VIPLLTIT"
    assert (
        result.fr3
        == "NYAPRFQGRITITADRSTSTAYLELNSLRPEDTAVYYC"
    )
    assert result.cdr3 == "AREGTTGKPIGAFAH"
    assert result.fr4 == "WGQGTLVTVSS"
    assert (
        "".join(result.as_dict().values())
        == sequence
    )

    for (
        segment,
        aminoacids,
    ) in result.as_dict().items():
        print(f"{segment}: {aminoacids}")

    # prefix:
    # fr1: QVQLVQSGAEVKRPGSSVTVSCKAS
    # cdr1: GGSFSTYA
    # fr2: LSWVRQAPGRGLEWMGG
    # cdr2: VIPLLTIT
    # fr3: NYAPRFQGRITITADRSTSTAYLELNSLRPEDTAVYYC
    # cdr3: AREGTTGKPIGAFAH
    # fr4: WGQGTLVTVSS
    # postfix:
    ```
    """

    # The regions are declared in sequence order, which `as_dict` keeps, as every interface does.
    prefix: Optional[str]
    """Residues before FR1, such as a leader or the linker after a previous domain; often
    empty. ``None`` on failure."""
    fr1: Optional[str]
    """Framework region 1. ``None`` on failure."""
    cdr1: Optional[str]
    """CDR1. ``None`` on failure."""
    fr2: Optional[str]
    """Framework region 2. ``None`` on failure."""
    cdr2: Optional[str]
    """CDR2. ``None`` on failure."""
    fr3: Optional[str]
    """Framework region 3. ``None`` on failure."""
    cdr3: Optional[str]
    """CDR3. ``None`` on failure."""
    fr4: Optional[str]
    """Framework region 4. ``None`` on failure."""
    postfix: Optional[str]
    """Residues after FR4, such as a constant region; often empty. ``None`` on failure."""
    error: Optional[str]
    """Why the sequence couldn't be segmented, or ``None`` on success."""
    error_kind: Optional[str]
    """What went wrong, as a stable code, or ``None`` on success: ``"invalid_sequence"``
    (shorter than 30 or longer than 10,000 residues, or holding a character that isn't a
    letter), ``"low_confidence"`` (no alignment reached ``min_confidence``) or, from
    ``segment_domains`` only, ``"domain_too_short"`` (the best alignment is confident but
    too short to be a domain). From ``NucleotideAnnotator.segment`` and
    ``segment_domains``, a read is ``"invalid_sequence"`` outside 90 to 30,000 bases, and
    both give ``"domain_too_short"`` for a domain of fewer than 30 residues."""

    def as_dict(self) -> dict[str, Optional[str]]:
        """Map each region name to its residues, in sequence order.

        Returns:
            ``prefix``, ``fr1`` … ``fr4`` and ``postfix`` with their residues; the error
            fields are left out. On success, the values joined in order are the sequence.
        """
        return {
            f.name: getattr(self, f.name)
            for f in fields(self)
            if f.name not in ("error", "error_kind")
        }


@dataclass(frozen=True)
class NumberingResult:
    """The numbering of a sequence. Read a field as an attribute, such as `result.chain`
    or `result.numbering`:

    ```python
    from immunum import Annotator

    annotator = Annotator(
        chains=["H", "K", "L"],
        scheme="imgt",
    )

    sequence = "QVQLVQSGAEVKRPGSSVTVSCKASGGSFSTYALSWVRQAPGRGLEWMGGVIPLLTITNYAPRFQGRITITADRSTSTAYLELNSLRPEDTAVYYCAREGTTGKPIGAFAHWGQGTLVTVSS"

    result = annotator.number(sequence)
    assert result.chain == "H"
    assert result.scheme == "IMGT"
    assert isinstance(
        result.confidence, float
    )
    assert result.numbering["1"] == "Q"

    for (
        position,
        amino_acid,
    ) in result.numbering.items():
        print(f"{position}: {amino_acid}")

    # 1: Q
    # 2: V
    # 3: Q
    # ...
    ```
    """

    chain: Optional[str]
    """Detected chain: ``"H"``, ``"K"``, ``"L"``, ``"A"``, ``"B"``, ``"G"`` or ``"D"``.
    ``None`` on failure."""
    scheme: Optional[str]
    """Scheme the positions are in: ``"IMGT"``, ``"Kabat"``, ``"Chothia"``, ``"Martin"``
    or ``"Aho"``. ``None`` on failure."""
    confidence: Optional[float]
    """Alignment confidence, between 0 and 1. ``None`` on failure."""
    numbering: Optional[dict[str, str]]
    """Position to residue, in sequence order. Positions are strings because insertions
    carry a letter, such as ``"111A"``. ``None`` on failure."""
    query_start: Optional[int]
    """0-based index of the first numbered residue in the sequence. ``None`` on failure."""
    query_end: Optional[int]
    """0-based index of the last numbered residue in the sequence, inclusive: the
    numbered residues are ``sequence[query_start : query_end + 1]``. ``None`` on
    failure."""
    error: Optional[str]
    """Why the sequence couldn't be numbered, or ``None`` on success."""
    error_kind: Optional[str]
    """What went wrong, as a stable code, or ``None`` on success: ``"invalid_sequence"``
    (shorter than 30 or longer than 10,000 residues, or holding a character that isn't a
    letter), ``"low_confidence"`` (no alignment reached ``min_confidence``) or, from
    ``number_domains`` only, ``"domain_too_short"`` (the best alignment is confident but
    too short to be a domain)."""


class Annotator:
    """Annotates antibody and T-cell receptor sequences with scheme-specific position numbers.

    Args:
        chains: Chain types to consider during auto-detection. Each entry is a
            case-insensitive string. Accepted values:

            - Antibody heavy chain: ``"IGH"`` / ``"H"`` / ``"heavy"``
            - Antibody kappa chain: ``"IGK"`` / ``"K"`` / ``"kappa"``
            - Antibody lambda chain: ``"IGL"`` / ``"L"`` / ``"lambda"``
            - TCR alpha chain:       ``"TRA"`` / ``"A"`` / ``"alpha"``
            - TCR beta chain:        ``"TRB"`` / ``"B"`` / ``"beta"``
            - TCR gamma chain:       ``"TRG"`` / ``"G"`` / ``"gamma"``
            - TCR delta chain:       ``"TRD"`` / ``"D"`` / ``"delta"``

            A group of chains is accepted too: ``"ig"`` (IGH, IGK, IGL), ``"tcr"``
            (TRA, TRB, TRG, TRD) or ``"all"``. Pass all chains you want to consider;
            the annotator scores each and picks the best-matching one.

        scheme: Numbering scheme to use for output positions. Accepted values
            (case-insensitive):

            - ``"IMGT"`` / ``"i"`` — IMGT numbering (recommended; used internally)
            - ``"Kabat"`` / ``"k"`` — Kabat numbering (derived from IMGT)
            - ``"Chothia"`` / ``"c"`` — Chothia numbering (derived from IMGT)
            - ``"Martin"`` / ``"m"`` — Martin / extended Chothia numbering (derived from IMGT)
            - ``"Aho"`` / ``"a"`` — AHo numbering (derived from IMGT)

            Note: only IMGT supports TCR chains. Kabat, Chothia, Martin and AHo are
            restricted to antibody chains (IGH, IGK, IGL).

        min_confidence: Minimum alignment confidence threshold in the range ``[0, 1]``.
            Sequences scoring below this value get a result with ``error`` set and
            ``error_kind`` ``"low_confidence"``. Defaults to ``0.5``, which filters
            non-immunoglobulin sequences while retaining all validated antibody
            sequences. Pass ``0.0`` to disable filtering.

    Raises:
        immunum.Error: A ``ValueError`` raised when the arguments are wrong. Its
            ``kind`` attribute names what went wrong: ``"invalid_chain"`` (an unknown
            chain, or no chains), ``"invalid_scheme"``, ``"unsupported_chain"`` (a
            non-IMGT scheme for TCR chains) or ``"invalid_min_confidence"``.
    """

    def __init__(
        self,
        chains: list[str],
        scheme: str,
        min_confidence: float | None = None,
    ):
        self._annotator = _Annotator(
            chains=chains, scheme=scheme, min_confidence=min_confidence
        )

    def number(self, sequence: str) -> NumberingResult:
        """Assign scheme-specific position numbers to the residues of the variable domain
        that aligns best in a sequence. Residues outside the domain aren't numbered.

        Args:
            sequence: Amino-acid sequence string (single-letter codes).

        Returns:
            A `NumberingResult` with the detected chain, scheme, confidence score,
            and a ``{position: residue}`` numbering dict. On failure, ``error`` and
            ``error_kind`` are set and all other fields are ``None``.
        """
        return NumberingResult(**self._annotator.number(sequence))

    def number_domains(self, sequence: str) -> list[NumberingResult]:
        """Number every variable domain in a sequence, such as both domains of an scFv.

        A domain that lacks its first IMGT positions (a light chain starting at position 2,
        say) and directly follows other residues, such as a linker, can have the residue just
        before it numbered as its first position: IMGT position 1 is so variable that the
        sequence alone can't tell a linker residue from the domain's own first residue.

        ```python
        from immunum import Annotator

        heavy = "QVQLVQSGAEVKRPGSSVTVSCKASGGSFSTYALSWVRQAPGRGLEWMGGVIPLLTITNYAPRFQGRITITADRSTSTAYLELNSLRPEDTAVYYCAREGTTGKPIGAFAHWGQGTLVTVSS"
        kappa = "DIQMTQSPSSLSASVGDRVTITCRASQDVNTAVAWYQQKPGKAPKLLIYSASFLYSGVPSRFSGSRSGTDFTLTISSLQPEDFATYYCQQHYTTPPTFGQGTKVEIK"
        scfv = heavy + "GGGGSGGGGSGGGGS" + kappa

        annotator = Annotator(
            chains=["ig"], scheme="imgt"
        )
        domains = annotator.number_domains(scfv)
        assert [d.chain for d in domains] == [
            "H",
            "K",
        ]
        assert (
            domains[1].query_start
            == len(heavy) + 15
        )
        assert domains[1].numbering["1"] == "D"
        ```

        Args:
            sequence: Amino-acid sequence string (single-letter codes).

        Returns:
            One `NumberingResult` per domain, ordered by position, each what `number`
            returns for that domain; never empty. A sequence without a domain gives a
            single result with ``error`` and ``error_kind`` set: ``"low_confidence"``
            when no alignment reaches ``min_confidence``, as `number` reports it, or
            ``"domain_too_short"`` when the best alignment is confident but shorter
            than a domain must be. So does an invalid sequence, with
            ``"invalid_sequence"``.
        """
        return [NumberingResult(**d) for d in self._annotator.number_domains(sequence)]

    def segment(self, sequence: str) -> SegmentationResult:
        """Split a sequence into FR/CDR regions.

        Args:
            sequence: Amino-acid sequence string (single-letter codes).

        Returns:
            A `SegmentationResult` with the residues before the domain as ``prefix``,
            ``fr1``–``fr4`` and ``cdr1``–``cdr3``, and the residues after it as
            ``postfix``, so the regions in order rebuild the sequence. On failure,
            ``error`` and ``error_kind`` are set and all region fields are ``None``.
        """
        return SegmentationResult(**self._annotator.segment(sequence))

    def segment_domains(self, sequence: str) -> list[SegmentationResult]:
        """Split every variable domain in a sequence into FR/CDR regions.

        Every residue lands in exactly one domain's regions: a domain's ``prefix`` holds
        the residues since the previous domain (or the start of the sequence), and only
        the last domain has the residues after it as its ``postfix``. All domains'
        regions in order rebuild the sequence.

        ```python
        from immunum import Annotator

        heavy = "QVQLVQSGAEVKRPGSSVTVSCKASGGSFSTYALSWVRQAPGRGLEWMGGVIPLLTITNYAPRFQGRITITADRSTSTAYLELNSLRPEDTAVYYCAREGTTGKPIGAFAHWGQGTLVTVSS"
        kappa = "DIQMTQSPSSLSASVGDRVTITCRASQDVNTAVAWYQQKPGKAPKLLIYSASFLYSGVPSRFSGSRSGTDFTLTISSLQPEDFATYYCQQHYTTPPTFGQGTKVEIK"
        linker = "GGGGSGGGGSGGGGS"

        annotator = Annotator(
            chains=["ig"], scheme="imgt"
        )
        heavy_regions, kappa_regions = (
            annotator.segment_domains(
                heavy + linker + kappa
            )
        )
        assert (
            heavy_regions.cdr3
            == "AREGTTGKPIGAFAH"
        )
        assert kappa_regions.prefix == linker
        assert kappa_regions.cdr3 == "QQHYTTPPT"
        ```

        Args:
            sequence: Amino-acid sequence string (single-letter codes).

        Returns:
            One `SegmentationResult` per domain, ordered by position; never empty. A
            sequence without a domain or an invalid one gives a single result with
            ``error`` and ``error_kind`` set, as `number_domains` describes.
        """
        return [
            SegmentationResult(**d) for d in self._annotator.segment_domains(sequence)
        ]


@dataclass(frozen=True)
class Frameshift:
    """A frameshift `NucleotideAnnotator` found in a read and repaired: the codon at
    ``position`` has 1, 2, 4 or 5 bases instead of 3, and the reading frame continues after
    it."""

    position: str
    """Position of the frameshift's codon, a key of ``numbering`` and ``codon_spans``."""
    kind: str
    """``"insertion"`` when the read gained bases there, so the codon is longer than 3, or
    ``"deletion"`` when it lost them, so the codon is shorter."""
    length: int
    """How many bases the read gained or lost: 1 or 2."""
    imputed: bool
    """``True`` when the codon's amino acid is a best guess; ``False`` when it is unknown and
    reads ``"X"``."""


@dataclass(frozen=True)
class NucleotideNumberingResult:
    """The numbering of a domain in a nucleotide read, from `NucleotideAnnotator`. Read a
    field as an attribute, such as `result.strand` or `result.frameshifts`:

    ```python
    from immunum import (
        Frameshift,
        NucleotideAnnotator,
    )

    # IGHV3-23, IGHD3-16 and IGHJ4: codon 1 through FR4
    read = "GAGGTGCAGCTGTTGGAGTCTGGGGGAGGCTTGGTACAGCCTGGGGGGTCCCTGAGACTCTCCTGTGCAGCCTCTGGATTCACCTTTAGCAGCTATGCCATGAGCTGGGTCCGCCAGGCTCCAGGGAAGGGGCTGGAGTGGGTCTCAGCTATTAGTGGTAGTGGTGGTAGCACATACTACGCAGACTCCGTGAAGGGCCGGTTCACCATCTCCAGAGACAATTCCAAGAACACGCTGTATCTGCAAATGAACAGCCTGAGAGCCGAGGACACGGCCGTATATTACTGTGCGAAAGGGCATGATTACGTTTGGGGGAGTTATGCTTATACCAGGACAATTGACTACTGGGGCCAAGGAACCCTGGTCACCGTCTCCTCA"

    annotator = NucleotideAnnotator(
        chains=["ig"], scheme="imgt"
    )
    result = annotator.number(read)
    assert result.chain == "H"
    assert result.strand == "forward"
    assert result.numbering["1"] == "E"
    assert result.codon_spans["1"] == (
        0,
        3,
    )
    assert result.is_productive

    # One base lost in FR3 shifts the frame: the codon at position 81 is repaired
    damaged = read[:217] + read[218:]
    result = annotator.number(damaged)
    assert result.frameshifts == [
        Frameshift(
            position="81",
            kind="deletion",
            length=1,
            imputed=False,
        )
    ]
    assert result.numbering["81"] == "X"
    assert result.codon_spans["81"] == (
        216,
        218,
    )
    assert not result.is_productive
    ```
    """

    chain: Optional[str]
    """Detected chain: ``"H"``, ``"K"``, ``"L"``, ``"A"``, ``"B"``, ``"G"`` or ``"D"``.
    ``None`` on failure."""
    scheme: Optional[str]
    """Scheme the positions are in: ``"IMGT"``, ``"Kabat"``, ``"Chothia"``, ``"Martin"``
    or ``"Aho"``. ``None`` on failure."""
    confidence: Optional[float]
    """Alignment confidence, between 0 and 1. ``None`` on failure."""
    numbering: Optional[dict[str, str]]
    """Position to amino acid, in sequence order: each position's codon translated,
    frameshifts repaired. Positions are strings because insertions carry a letter, such as
    ``"111A"``. ``None`` on failure."""
    query_start: Optional[int]
    """0-based index of the domain's first base, on ``strand``. ``None`` on failure."""
    query_end: Optional[int]
    """0-based index of the domain's last base, on ``strand``, inclusive. ``None`` on
    failure."""
    strand: Optional[str]
    """``"forward"`` when the domain was read on the sequence as given, ``"reverse"`` when
    on its reverse complement. ``query_start``, ``query_end`` and ``codon_spans`` index
    into that strand. ``None`` on failure."""
    codon_spans: Optional[dict[str, tuple[int, int]]]
    """Position to its codon's bases as ``(start, end)``, end exclusive, on ``strand``, so
    a forward read's codon is ``read[start:end]``. A codon has 3 bases, or 1, 2, 4 or 5
    where a frameshift was repaired. ``None`` on failure."""
    frameshifts: Optional[list[Frameshift]]
    """The repaired frameshifts, in read order; empty when there are none. ``None`` on
    failure."""
    translated: Optional[str]
    """The domain's amino acids, one per position, in order, frameshifts repaired: ``*``
    for a stop codon, ``X`` for a codon that can't be translated. ``None`` on failure."""
    is_productive: Optional[bool]
    """``False`` when the domain has a repaired frameshift or a stop codon. Without
    frameshift repair, frameshifts aren't detected, so only stop codons count. ``None`` on
    failure."""
    error: Optional[str]
    """Why the sequence couldn't be numbered, or ``None`` on success."""
    error_kind: Optional[str]
    """What went wrong, as a stable code, or ``None`` on success: ``"invalid_sequence"``
    (shorter than 90 or longer than 30,000 bases, or holding a character other than A, C,
    G, T, U or N, in either case), ``"low_confidence"`` (no alignment reached
    ``min_confidence``) or ``"domain_too_short"`` (the best alignment is confident but
    has fewer than 30 residues)."""


def _nucleotide_numbering_result(result: dict[str, Any]) -> NucleotideNumberingResult:
    """The `NucleotideNumberingResult` for a dict `_NucleotideAnnotator.number` returns"""
    if result["frameshifts"] is not None:
        result["frameshifts"] = [Frameshift(**f) for f in result["frameshifts"]]
    return NucleotideNumberingResult(**result)


def _nucleotide_segments(
    segments: tuple[dict[str, Any], dict[str, Any], Optional[str]],
) -> tuple[SegmentationResult, SegmentationResult, Optional[str]]:
    """The bases, amino acids and strand for a triple `_NucleotideAnnotator.segment`
    returns"""
    bases, amino_acids, strand = segments
    return SegmentationResult(**bases), SegmentationResult(**amino_acids), strand


class NucleotideAnnotator:
    """Annotates antibody and T-cell receptor nucleotide sequences (experimental). A read is
    aligned codon by codon, on both strands, and frameshifts are repaired as it aligns, so
    the positions are those its protein would get.

    Args:
        chains: Chain types to consider during auto-detection, as for `Annotator`.
        scheme: Numbering scheme to use for output positions, as for `Annotator`.
        min_confidence: Minimum alignment confidence threshold in the range ``[0, 1]``,
            as for `Annotator`. Defaults to ``0.5``.
        repair_frameshifts: Whether a codon may have 1, 2, 4 or 5 bases, which repairs a
            frameshift and reports it in ``frameshifts``. Without it, every codon has 3
            bases and frameshifts aren't detected: a read with a lost or extra base is
            numbered in the frame that aligns best, and ``is_productive`` comes only from
            stop codons. Defaults to ``True``.
        reverse_complement: Whether a read is aligned on its reverse complement as well
            as on the read as given, keeping the strand that aligns best. Without it, only
            the read as given is aligned. Defaults to ``True``.

    Raises:
        immunum.Error: A ``ValueError`` raised when the arguments are wrong, as for
            `Annotator`.
    """

    def __init__(
        self,
        chains: list[str],
        scheme: str,
        min_confidence: float | None = None,
        repair_frameshifts: bool = True,
        reverse_complement: bool = True,
    ):
        self._annotator = _NucleotideAnnotator(
            chains=chains,
            scheme=scheme,
            min_confidence=min_confidence,
            repair_frameshifts=repair_frameshifts,
            reverse_complement=reverse_complement,
        )

    def number(self, sequence: str) -> NucleotideNumberingResult:
        """Assign scheme-specific position numbers to the codons of a read's domain.

        Args:
            sequence: Nucleotide sequence: A, C, G, T, U and N. Lowercase works
                too, but a read holding any is copied to uppercase first, so
                uppercase is faster.

        Returns:
            A `NucleotideNumberingResult` with the detected chain, scheme, confidence
            score, the strand the domain was read on, a ``{position: amino acid}``
            numbering dict, each position's codon and the frameshifts repaired. On
            failure, ``error`` and ``error_kind`` are set and all other fields are
            ``None``.
        """
        return _nucleotide_numbering_result(self._annotator.number(sequence))

    def number_domains(self, sequence: str) -> list[NucleotideNumberingResult]:
        """Number every variable domain in a nucleotide read, such as both domains of an
        scFv. The domains after the first are searched for on the first domain's strand.

        Args:
            sequence: Nucleotide sequence: A, C, G, T, U and N. Lowercase works
                too, but a read holding any is copied to uppercase first, so
                uppercase is faster.

        Returns:
            One `NucleotideNumberingResult` per domain, ordered by position on their
            strand, each what `number` returns for that domain; never empty. A read
            without a domain or an invalid one gives a single result with ``error`` and
            ``error_kind`` set, as `Annotator.number_domains` describes.
        """
        return [
            _nucleotide_numbering_result(d)
            for d in self._annotator.number_domains(sequence)
        ]

    def segment(
        self, sequence: str
    ) -> tuple[SegmentationResult, SegmentationResult, Optional[str]]:
        """Split a nucleotide read into FR/CDR regions, twice: the regions' bases, and their
        amino acids. The strand the domain was read on comes with them.

        ```python
        from immunum import NucleotideAnnotator

        # IGHV3-23, IGHD3-16 and IGHJ4: codon 1 through FR4
        read = "GAGGTGCAGCTGTTGGAGTCTGGGGGAGGCTTGGTACAGCCTGGGGGGTCCCTGAGACTCTCCTGTGCAGCCTCTGGATTCACCTTTAGCAGCTATGCCATGAGCTGGGTCCGCCAGGCTCCAGGGAAGGGGCTGGAGTGGGTCTCAGCTATTAGTGGTAGTGGTGGTAGCACATACTACGCAGACTCCGTGAAGGGCCGGTTCACCATCTCCAGAGACAATTCCAAGAACACGCTGTATCTGCAAATGAACAGCCTGAGAGCCGAGGACACGGCCGTATATTACTGTGCGAAAGGGCATGATTACGTTTGGGGGAGTTATGCTTATACCAGGACAATTGACTACTGGGGCCAAGGAACCCTGGTCACCGTCTCCTCA"

        annotator = NucleotideAnnotator(
            chains=["ig"], scheme="imgt"
        )
        bases, amino_acids, strand = (
            annotator.segment(read)
        )
        assert strand == "forward"
        assert (
            amino_acids.cdr3
            == "AKGHDYVWGSYAYTRTIDY"
        )
        assert (
            bases.cdr3
            == "GCGAAAGGGCATGATTACGTTTGGGGGAGTTATGCTTATACCAGGACAATTGACTAC"
        )
        assert (
            "".join(bases.as_dict().values())
            == read
        )
        ```

        Args:
            sequence: Nucleotide sequence: A, C, G, T, U and N. Lowercase works
                too, but a read holding any is copied to uppercase first, so
                uppercase is faster.

        Returns:
            ``(bases, amino_acids, strand)``: two `SegmentationResult`, each region's
            bases on ``strand`` and its amino acids, frameshifts repaired, and the strand
            the domain was read on, ``"forward"`` for the read as given or ``"reverse"``
            for its reverse complement, as `NucleotideNumberingResult.strand`. The bases
            before and after the domain aren't translated, so only ``bases`` has them, as
            ``prefix`` and ``postfix``; the regions of ``bases`` in order rebuild the read
            on ``strand``. On ``"reverse"`` the bases come from the reverse complement,
            which is written with T: an RNA read gets T there, not U. On failure, both results have ``error`` and ``error_kind`` set
            and all region fields ``None``, and ``strand`` is ``None``.
        """
        return _nucleotide_segments(self._annotator.segment(sequence))

    def segment_domains(
        self, sequence: str
    ) -> list[tuple[SegmentationResult, SegmentationResult, Optional[str]]]:
        """Split every variable domain in a nucleotide read into FR/CDR regions, as
        `segment` does for one.

        Every base lands in exactly one domain's regions: a domain's ``prefix`` holds the
        bases since the previous domain (or the start of the read), and only the last
        domain has the bases after it as its ``postfix``. Every domain is read on the same
        strand, the best domain's, and all domains' bases in order rebuild the read on it.

        Args:
            sequence: Nucleotide sequence: A, C, G, T, U and N. Lowercase works
                too, but a read holding any is copied to uppercase first, so
                uppercase is faster.

        Returns:
            One ``(bases, amino_acids, strand)`` per domain, as `segment` returns it,
            ordered by position; never empty. A read without a domain or an invalid one
            gives a single result with ``error`` and ``error_kind`` set in both
            `SegmentationResult` and ``strand`` ``None``, as `number_domains` describes.
        """
        return [
            _nucleotide_segments(segments)
            for segments in self._annotator.segment_domains(sequence)
        ]


def regions_for(scheme: str, chain: str) -> dict[str, tuple[int, int]]:
    """Look up the FR/CDR region boundaries a scheme uses for a chain.

    ```python
    from immunum import regions_for

    kabat_heavy = regions_for("kabat", "H")
    assert kabat_heavy["cdr1"] == (31, 35)
    assert kabat_heavy["fr4"] == (103, 113)
    ```

    Args:
        scheme: Numbering scheme — ``"imgt"``, ``"kabat"``, ``"chothia"``,
            ``"martin"`` or ``"aho"``. See `Annotator` for aliases.
        chain: A single chain (not a group such as ``"ig"``) — ``"IGH"`` / ``"H"`` /
            ``"heavy"`` and so on. See `Annotator` for accepted values.

    Returns:
        ``{region: (start, end)}`` with both bounds inclusive, in N- to C-terminal order
        (``fr1``, ``cdr1``, … ``fr4``). IMGT and AHo number every chain alike; Kabat,
        Chothia and Martin place their CDRs differently on heavy and light chains.

    Raises:
        immunum.Error: If the scheme or chain is unrecognised (``kind``
            ``"invalid_scheme"`` or ``"invalid_chain"``), or if the scheme has no
            rules for the chain (``"unsupported_chain"``) — only IMGT covers TCR
            chains, so there is no Kabat, Chothia, Martin or AHo table to return for one.
    """
    return _regions_for(scheme=scheme, chain=chain)


def scheme_supports_chain(scheme: str, chain: str) -> bool:
    """Tell whether a scheme numbers a chain, before building an `Annotator` for them.

    ```python
    from immunum import (
        scheme_supports_chain,
    )

    assert scheme_supports_chain(
        "kabat", "H"
    )
    assert not scheme_supports_chain(
        "kabat", "B"
    )  # only IMGT numbers TCR chains
    ```

    Args:
        scheme: Numbering scheme, as for `Annotator`.
        chain: A single chain, as for `Annotator`.

    Returns:
        ``True`` when `Annotator` accepts the pair. IMGT numbers every chain; Kabat,
        Chothia, Martin and AHo number antibody chains (IGH, IGK, IGL) only.

    Raises:
        immunum.Error: If the scheme or chain is unrecognised (``kind``
            ``"invalid_scheme"`` or ``"invalid_chain"``).
    """
    return _scheme_supports_chain(scheme=scheme, chain=chain)
