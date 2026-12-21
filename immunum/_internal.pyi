__version__: str

class Error(ValueError):
    """immunum was set up or called wrongly, such as with an unknown chain name."""

    kind: str
    """What went wrong, as a stable code: ``"invalid_chain"``, ``"invalid_scheme"``,
    ``"unsupported_chain"`` or ``"invalid_min_confidence"``."""

class _Annotator:
    def __init__(
        self,
        chains: list[str],
        scheme: str,
        min_confidence: float | None = None,
    ) -> None:
        """Create an _Annotator for the given chains and numbering scheme.

        Args:
            chains: Chain types to consider during auto-detection.
                Antibody: ``"H"`` (heavy), ``"K"`` (kappa), ``"L"`` (lambda).
                TCR: ``"A"``, ``"B"``, ``"G"``, ``"D"``.
                Pass multiple to enable auto-detection across them.
            scheme: Numbering scheme. Supported: ``"imgt"``, ``"kabat"``,
                ``"chothia"``, ``"martin"``, ``"aho"``. Only ``"imgt"`` supports
                TCR chains.
            min_confidence: Minimum confidence score (0.0–1.0) below which
                sequences are treated as unrecognized.
        """
        ...
    def number(self, sequence: str): ...
    def number_domains(self, sequence: str): ...
    def segment(self, sequence: str): ...
    def segment_domains(self, sequence: str): ...

class _NucleotideAnnotator:
    def __init__(
        self,
        chains: list[str],
        scheme: str,
        min_confidence: float | None = None,
        repair_frameshifts: bool = True,
        reverse_complement: bool = True,
    ) -> None:
        """Create a _NucleotideAnnotator for the given chains and numbering scheme.

        Args:
            chains: Chain types to consider during auto-detection, as for `_Annotator`.
            scheme: Numbering scheme, as for `_Annotator`.
            min_confidence: Minimum confidence score (0.0–1.0) below which
                sequences are treated as unrecognized.
            repair_frameshifts: Whether codons of 1, 2, 4 or 5 bases repair
                frameshifts; without it every codon has 3 bases and frameshifts
                aren't detected.
            reverse_complement: Whether a read is aligned on its reverse complement
                as well as on the read as given.
        """
        ...
    def number(self, sequence: str): ...
    def number_domains(self, sequence: str): ...
    def segment(self, sequence: str): ...
    def segment_domains(self, sequence: str): ...
    def _state(self) -> bytes: ...

def _regions_for(scheme: str, chain: str) -> dict[str, tuple[int, int]]: ...
def _scheme_supports_chain(scheme: str, chain: str) -> bool: ...
def _run_cli() -> int: ...
