import immunum
import json
import pytest
import pickle
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

# The errors every interface reports, with their kinds and messages
ERROR_CASES = json.loads((Path(__file__).parent / "error_cases.json").read_text())


ALL_CHAINS = ["IGH", "IGK", "IGL", "TRA", "TRB", "TRG", "TRD"]
AB_CHAINS = ["IGH", "IGK", "IGL"]
TCR_CHAINS = ["TRA", "TRB", "TRG", "TRD"]

IGL_SEQ = "SALTQPPAVSGTPGQRVTISCSGSDIGRRSVNWYQQFPGTAPKLLIYSNDQRPSVVPDRFSGSKSGTSASLAISGLQSEDEAEYYCAAWDDSLAVFGGGTQLTVGQPKA"
IGH_SEQ = "QVQLVQSGAEVKRPGSSVTVSCKASGGSFSTYALSWVRQAPGRGLEWMGGVIPLLTITNYAPRFQGRITITADRSTSTAYLELNSLRPEDTAVYYCAREGTTGKPIGAFAHWGQGTLVTVSS"
TRA_SEQ = "DSVTQTEGQVALSEEDFLTIHCNYSASGYPALFWYVQYPGEGPQFLFRASRDKEKGSSRGFEATYNKEATSFHLQKASVQESDSAVYYCALSGGNNKLTFGAGTKLTIKP"
TRB_SEQ = "GVTQTPKFQVLKTGQSMTLQCAQDMNHEYMSWYRQDPGMGLRLIHYSVGAGITDQGEVPNGYNVSRSTTEDFPLRLLSAAPSQTSVYFCASRPGLAGGRPEQYFGPGTRLTVTE"
TRG_SEQ = "AGHLEQPQISSTKTLSKTARLECVVSGITISATSVYWYRERPGEVIQFLVSISYDGTVRKESGIPSGKFEVDRIPETSTSTLTIHNVEKQDIATYYCALWEAQQEGLKKIKVFGPGTKLIITD"
TRD_SEQ = "QKVTQAQSSVSMPVRKAVTLNCLYETSWWSYYIFWYKQLPSKEMIFLIRQGSDEQNAKSGRYSVNFKKAAKSVALTISALQLEDSAKYFCALGDPGGNLTDKLIFGKGTRVTVEP"


@pytest.fixture(
    params=[
        # (chains, scheme, seq) — all valid initialization scenarios
        pytest.param((["IGH"], "IMGT", IGH_SEQ), id="single_IGH_imgt"),
        pytest.param((["IGK"], "IMGT", IGL_SEQ), id="single_IGK_imgt"),
        pytest.param((["IGL"], "IMGT", IGL_SEQ), id="single_IGL_imgt"),
        pytest.param((["TRA"], "IMGT", TRA_SEQ), id="single_TRA_imgt"),
        pytest.param((["TRB"], "IMGT", TRB_SEQ), id="single_TRB_imgt"),
        pytest.param((["TRG"], "IMGT", TRG_SEQ), id="single_TRG_imgt"),
        pytest.param((["TRD"], "IMGT", TRD_SEQ), id="single_TRD_imgt"),
        pytest.param((AB_CHAINS, "IMGT", IGL_SEQ), id="all_ab_chains_imgt"),
        pytest.param((TCR_CHAINS, "IMGT", TRB_SEQ), id="all_tcr_chains_imgt"),
        pytest.param((ALL_CHAINS, "IMGT", IGL_SEQ), id="all_chains_imgt"),
        pytest.param((["IGH"], "Kabat", IGH_SEQ), id="single_IGH_kabat"),
        pytest.param((AB_CHAINS, "Kabat", IGL_SEQ), id="all_ab_chains_kabat"),
        pytest.param((["IGH"], "Chothia", IGH_SEQ), id="single_IGH_chothia"),
        pytest.param((AB_CHAINS, "Chothia", IGL_SEQ), id="all_ab_chains_chothia"),
        pytest.param((["IGH"], "Martin", IGH_SEQ), id="single_IGH_martin"),
        pytest.param((AB_CHAINS, "Martin", IGL_SEQ), id="all_ab_chains_martin"),
        pytest.param((["IGH"], "Aho", IGH_SEQ), id="single_IGH_aho"),
        pytest.param((AB_CHAINS, "Aho", IGL_SEQ), id="all_ab_chains_aho"),
        # Case-insensitive chain/scheme aliases
        pytest.param((["igh"], "imgt", IGH_SEQ), id="lowercase_chain_and_scheme"),
        pytest.param((["H"], "IMGT", IGH_SEQ), id="short_chain_alias_H"),
        pytest.param((["K"], "IMGT", IGL_SEQ), id="short_chain_alias_K"),
        pytest.param((["L"], "IMGT", IGL_SEQ), id="short_chain_alias_L"),
        pytest.param((["heavy"], "IMGT", IGH_SEQ), id="named_chain_alias_heavy"),
        pytest.param((["kappa"], "IMGT", IGL_SEQ), id="named_chain_alias_kappa"),
        pytest.param((["lambda"], "IMGT", IGL_SEQ), id="named_chain_alias_lambda"),
        pytest.param((["alpha"], "IMGT", TRA_SEQ), id="named_chain_alias_alpha"),
        pytest.param((["beta"], "IMGT", TRB_SEQ), id="named_chain_alias_beta"),
        pytest.param((["A"], "IMGT", TRA_SEQ), id="short_chain_alias_A"),
        pytest.param((["B"], "IMGT", TRB_SEQ), id="short_chain_alias_B"),
        pytest.param((["G"], "IMGT", TRG_SEQ), id="short_chain_alias_G"),
        pytest.param((["D"], "IMGT", TRD_SEQ), id="short_chain_alias_D"),
        pytest.param((["gamma"], "IMGT", TRG_SEQ), id="named_chain_alias_gamma"),
        pytest.param((["delta"], "IMGT", TRD_SEQ), id="named_chain_alias_delta"),
        pytest.param((["IGH"], "i", IGH_SEQ), id="scheme_alias_i"),
        pytest.param((AB_CHAINS, "k", IGL_SEQ), id="scheme_alias_k"),
        pytest.param((AB_CHAINS, "c", IGL_SEQ), id="scheme_alias_c"),
        pytest.param((AB_CHAINS, "m", IGL_SEQ), id="scheme_alias_m"),
        pytest.param((AB_CHAINS, "a", IGL_SEQ), id="scheme_alias_a"),
    ]
)
def annotator_and_seq(request):
    chains, scheme, seq = request.param
    return immunum.Annotator(chains, scheme), seq


class TestAnnotatorInit:
    def test_valid_init(self, annotator_and_seq):
        annotator, _ = annotator_and_seq
        assert annotator is not None

    @pytest.mark.parametrize(
        "chains,scheme",
        [
            (["TRA"], "Kabat"),
            (["TRB"], "Kabat"),
            (["IGH", "TRA"], "Kabat"),
            (ALL_CHAINS, "Kabat"),
            (["TRA"], "Chothia"),
            (ALL_CHAINS, "Chothia"),
            (["TRA"], "Martin"),
            (ALL_CHAINS, "Martin"),
            (["TRA"], "Aho"),
            (ALL_CHAINS, "Aho"),
        ],
    )
    def test_non_imgt_tcr_raises(self, chains, scheme):
        with pytest.raises(
            immunum.Error, match=f"{scheme} scheme only supported for antibody chains"
        ) as raised:
            immunum.Annotator(chains, scheme)
        assert raised.value.kind == "unsupported_chain"

    def test_min_confidence_below_zero_raises(self):
        with pytest.raises(immunum.Error) as raised:
            immunum.Annotator(["IGH"], "IMGT", -0.1)
        assert raised.value.kind == "invalid_min_confidence"

    def test_number_smoke(self, annotator_and_seq):
        annotator, seq = annotator_and_seq
        annotator.number(seq)

    def test_pickle(self, annotator_and_seq):
        annotator, seq = annotator_and_seq
        re_annotator = pickle.loads(pickle.dumps(annotator))
        re_annotator.number(seq)

    def test_corrupt_pickle_state_raises_value_error(self):
        annotator = immunum.Annotator(["IGH"], "IMGT")
        with pytest.raises(ValueError, match="invalid Annotator state"):
            annotator._annotator.__setstate__(b"\xff")

    def test_shared_across_threads(self):
        # One annotator, used from threads other than the one that made it
        annotator = immunum.Annotator(ALL_CHAINS, "IMGT")
        expected = annotator.number(IGH_SEQ)
        with ThreadPoolExecutor(max_workers=4) as pool:
            results = list(pool.map(annotator.number, [IGH_SEQ] * 8))
        assert results == [expected] * 8


class TestNumbering:
    def test_number_igh_sequence(self):
        annotator = immunum.Annotator(ALL_CHAINS, "IMGT")
        result = annotator.number(IGH_SEQ)
        assert result.chain == "H"
        assert result.scheme == "IMGT"
        assert result.error is None

    def test_number_with_single_chain(self):
        annotator = immunum.Annotator(["IGH"], "IMGT")
        result = annotator.number(IGH_SEQ)
        assert result.chain == "H"

    def test_query_start_end_on_success(self):
        annotator = immunum.Annotator(["IGH"], "IMGT")
        result = annotator.number(IGH_SEQ)
        assert isinstance(result.query_start, int)
        assert isinstance(result.query_end, int)
        assert 0 <= result.query_start <= result.query_end < len(IGH_SEQ)
        assert result.query_end - result.query_start + 1 == len(result.numbering)

    def test_confidence_is_float(self, annotator_and_seq):
        annotator, seq = annotator_and_seq
        result = annotator.number(seq)
        assert isinstance(result.confidence, float)

    def test_segmentation(self, annotator_and_seq):
        annotator, seq = annotator_and_seq
        result = annotator.segment(seq)
        assert set(result.as_dict()) == {f"cdr{i}" for i in (1, 2, 3)} | {
            f"fr{i}" for i in (1, 2, 3, 4)
        } | {"prefix", "postfix"}
        assert result.error is None

    def test_segmentation_keeps_flanking_residues(self):
        """Issue #58: residues before and after the domain land in prefix and postfix."""
        annotator = immunum.Annotator(["IGH"], "IMGT")
        sequence = "MGWSCIILFLVATATGVHSX" + IGH_SEQ + "HHHHHHEPEA"
        result = annotator.segment(sequence)
        assert result.error is None
        assert result.prefix == "MGWSCIILFLVATATGVHSX"
        assert result.postfix == "HHHHHHEPEA"
        regions = (
            "prefix",
            "fr1",
            "cdr1",
            "fr2",
            "cdr2",
            "fr3",
            "cdr3",
            "fr4",
            "postfix",
        )
        assert "".join(getattr(result, r) for r in regions) == sequence


LINKER = "GGGGSGGGGSGGGGS"
# Starts at IMGT position 1. A light chain missing its first positions takes linker residues for
# them when it follows a linker, so it wouldn't number as it does on its own.
KAPPA_SEQ = "DIQMTQSPSSLSASVGDRVTITCRASQDVNTAVAWYQQKPGKAPKLLIYSASFLYSGVPSRFSGSRSGTDFTLTISSLQPEDFATYYCQQHYTTPPTFGQGTKVEIK"


class TestDomains:
    def test_each_domain_numbers_like_number_on_its_own(self):
        annotator = immunum.Annotator(["ig"], "IMGT")
        domains = annotator.number_domains(IGH_SEQ + LINKER + KAPPA_SEQ)
        heavy, light = annotator.number(IGH_SEQ), annotator.number(KAPPA_SEQ)
        assert [d.chain for d in domains] == [heavy.chain, light.chain]
        assert [d.numbering for d in domains] == [heavy.numbering, light.numbering]
        offset = len(IGH_SEQ + LINKER)
        assert (domains[1].query_start, domains[1].query_end) == (
            offset + light.query_start,
            offset + light.query_end,
        )

    def test_segment_domains_puts_every_residue_in_exactly_one_domain(self):
        annotator = immunum.Annotator(["ig"], "IMGT")
        sequence = "MKYLL" + IGH_SEQ + LINKER + KAPPA_SEQ + "HHHHHH"
        domains = annotator.segment_domains(sequence)
        regions = (
            "prefix",
            "fr1",
            "cdr1",
            "fr2",
            "cdr2",
            "fr3",
            "cdr3",
            "fr4",
            "postfix",
        )
        assert "".join(getattr(d, r) for d in domains for r in regions) == sequence
        assert [(d.prefix, d.postfix) for d in domains] == [
            ("MKYLL", ""),
            (LINKER, "HHHHHH"),
        ]
        for domain, alone in zip(domains, (IGH_SEQ, KAPPA_SEQ)):
            expected = annotator.segment(alone)
            assert [getattr(domain, r) for r in regions[1:-1]] == [
                getattr(expected, r) for r in regions[1:-1]
            ]

    @pytest.mark.parametrize("method", ["number", "segment"])
    def test_a_single_domain_is_what_the_single_method_returns(self, method):
        annotator = immunum.Annotator(["ig"], "IMGT")
        single = getattr(annotator, method)
        domains = getattr(annotator, f"{method}_domains")
        assert domains(IGH_SEQ) == [single(IGH_SEQ)]


class TestNormalization:
    @pytest.mark.parametrize(
        "alias_chains,canonical_chains,scheme,canonical_scheme,seq",
        [
            (["H"], ["IGH"], "IMGT", "IMGT", IGH_SEQ),
            (["K"], ["IGK"], "IMGT", "IMGT", IGL_SEQ),
            (["L"], ["IGL"], "IMGT", "IMGT", IGL_SEQ),
            (["A"], ["TRA"], "IMGT", "IMGT", TRA_SEQ),
            (["B"], ["TRB"], "IMGT", "IMGT", TRB_SEQ),
            (["G"], ["TRG"], "IMGT", "IMGT", TRG_SEQ),
            (["D"], ["TRD"], "IMGT", "IMGT", TRD_SEQ),
            (["heavy"], ["IGH"], "IMGT", "IMGT", IGH_SEQ),
            (["kappa"], ["IGK"], "IMGT", "IMGT", IGL_SEQ),
            (["lambda"], ["IGL"], "IMGT", "IMGT", IGL_SEQ),
            (["alpha"], ["TRA"], "IMGT", "IMGT", TRA_SEQ),
            (["beta"], ["TRB"], "IMGT", "IMGT", TRB_SEQ),
            (["gamma"], ["TRG"], "IMGT", "IMGT", TRG_SEQ),
            (["delta"], ["TRD"], "IMGT", "IMGT", TRD_SEQ),
            (["igh"], ["IGH"], "imgt", "IMGT", IGH_SEQ),
            (["IGH"], ["IGH"], "i", "IMGT", IGH_SEQ),
            (AB_CHAINS, AB_CHAINS, "k", "Kabat", IGL_SEQ),
            (AB_CHAINS, AB_CHAINS, "c", "Chothia", IGL_SEQ),
            (AB_CHAINS, AB_CHAINS, "m", "Martin", IGL_SEQ),
            (AB_CHAINS, AB_CHAINS, "a", "Aho", IGL_SEQ),
            (["igh"], ["IGH"], "chothia", "Chothia", IGH_SEQ),
            (["igh"], ["IGH"], "martin", "Martin", IGH_SEQ),
            (["igh"], ["IGH"], "aho", "Aho", IGH_SEQ),
            (["ig"], AB_CHAINS, "IMGT", "IMGT", IGL_SEQ),
            (["tcr"], ["TRA", "TRB", "TRG", "TRD"], "IMGT", "IMGT", TRB_SEQ),
            (["all"], ALL_CHAINS, "IMGT", "IMGT", TRA_SEQ),
        ],
    )
    def test_alias_produces_identical_result(
        self, alias_chains, canonical_chains, scheme, canonical_scheme, seq
    ):
        alias_result = immunum.Annotator(alias_chains, scheme).number(seq)
        canonical_result = immunum.Annotator(canonical_chains, canonical_scheme).number(
            seq
        )
        assert alias_result.chain == canonical_result.chain
        assert alias_result.scheme == canonical_scheme
        assert alias_result.scheme == canonical_result.scheme
        assert alias_result.numbering == canonical_result.numbering


# Region boundaries per scheme and chain, inclusive on both ends. Pinned literals on purpose:
# these are the numbers downstream code diffs its own FR/CDR definitions against, so they have to
# fail loudly when a table moves rather than track it.
IMGT_REGIONS = {
    "fr1": (1, 26),
    "cdr1": (27, 38),
    "fr2": (39, 55),
    "cdr2": (56, 65),
    "fr3": (66, 104),
    "cdr3": (105, 117),
    "fr4": (118, 128),
}
AHO_REGIONS = {
    "fr1": (1, 24),
    "cdr1": (25, 42),
    "fr2": (43, 56),
    "cdr2": (57, 77),
    "fr3": (78, 108),
    "cdr3": (109, 138),
    "fr4": (139, 149),
}
KABAT_HEAVY_REGIONS = {
    "fr1": (1, 30),
    "cdr1": (31, 35),
    "fr2": (36, 49),
    "cdr2": (50, 65),
    "fr3": (66, 94),
    "cdr3": (95, 102),
    "fr4": (103, 113),
}
KABAT_LIGHT_REGIONS = {
    "fr1": (1, 23),
    "cdr1": (24, 34),
    "fr2": (35, 49),
    "cdr2": (50, 56),
    "fr3": (57, 88),
    "cdr3": (89, 97),
    "fr4": (98, 107),
}
CHOTHIA_HEAVY_REGIONS = {
    "fr1": (1, 25),
    "cdr1": (26, 32),
    "fr2": (33, 51),
    "cdr2": (52, 56),
    "fr3": (57, 95),
    "cdr3": (96, 101),
    "fr4": (102, 113),
}
CHOTHIA_LIGHT_REGIONS = {
    "fr1": (1, 25),
    "cdr1": (26, 32),
    "fr2": (33, 49),
    "cdr2": (50, 52),
    "fr3": (53, 90),
    "cdr3": (91, 96),
    "fr4": (97, 107),
}
MARTIN_HEAVY_REGIONS = {
    "fr1": (1, 25),
    "cdr1": (26, 35),
    "fr2": (36, 49),
    "cdr2": (50, 58),
    "fr3": (59, 94),
    "cdr3": (95, 102),
    "fr4": (103, 113),
}
MARTIN_LIGHT_REGIONS = {
    "fr1": (1, 23),
    "cdr1": (24, 34),
    "fr2": (35, 49),
    "cdr2": (50, 56),
    "fr3": (57, 88),
    "cdr3": (89, 97),
    "fr4": (98, 107),
}

REGION_ORDER = ["fr1", "cdr1", "fr2", "cdr2", "fr3", "cdr3", "fr4"]

AB_SCHEMES = ["IMGT", "Kabat", "Chothia", "Martin", "Aho"]
NON_IMGT_SCHEMES = ["Kabat", "Chothia", "Martin", "Aho"]


class TestSchemeSupportsChain:
    @pytest.mark.parametrize("scheme", AB_SCHEMES)
    @pytest.mark.parametrize("chain", ALL_CHAINS)
    def test_agrees_with_annotator_and_regions_for(self, scheme, chain):
        supported = immunum.scheme_supports_chain(scheme, chain)
        assert supported == (scheme == "IMGT" or chain in AB_CHAINS)
        if supported:
            immunum.Annotator([chain], scheme)
            immunum.regions_for(scheme, chain)
        else:
            with pytest.raises(immunum.Error):
                immunum.Annotator([chain], scheme)
            with pytest.raises(immunum.Error):
                immunum.regions_for(scheme, chain)


class TestRegionsFor:
    @pytest.mark.parametrize(
        "scheme,chain,expected",
        [
            ("IMGT", "IGH", IMGT_REGIONS),
            ("IMGT", "IGK", IMGT_REGIONS),
            ("IMGT", "IGL", IMGT_REGIONS),
            ("Aho", "IGH", AHO_REGIONS),
            ("Aho", "IGK", AHO_REGIONS),
            ("Aho", "IGL", AHO_REGIONS),
            ("Kabat", "IGH", KABAT_HEAVY_REGIONS),
            ("Kabat", "IGK", KABAT_LIGHT_REGIONS),
            ("Kabat", "IGL", KABAT_LIGHT_REGIONS),
            ("Chothia", "IGH", CHOTHIA_HEAVY_REGIONS),
            ("Chothia", "IGK", CHOTHIA_LIGHT_REGIONS),
            ("Chothia", "IGL", CHOTHIA_LIGHT_REGIONS),
            ("Martin", "IGH", MARTIN_HEAVY_REGIONS),
            ("Martin", "IGK", MARTIN_LIGHT_REGIONS),
            ("Martin", "IGL", MARTIN_LIGHT_REGIONS),
        ],
    )
    def test_boundaries_match_pinned_table(self, scheme, chain, expected):
        assert immunum.regions_for(scheme, chain) == expected

    @pytest.mark.parametrize("scheme", AB_SCHEMES)
    @pytest.mark.parametrize("chain", AB_CHAINS)
    def test_regions_are_contiguous_from_position_one(self, scheme, chain):
        regions = immunum.regions_for(scheme, chain)
        assert list(regions) == REGION_ORDER
        starts = [start for start, _ in regions.values()]
        ends = [end for _, end in regions.values()]
        assert starts[0] == 1
        assert starts[1:] == [end + 1 for end in ends[:-1]]

    @pytest.mark.parametrize("scheme", ["IMGT", "Aho"])
    def test_chain_agnostic_schemes_share_one_table(self, scheme):
        heavy = immunum.regions_for(scheme, "IGH")
        assert immunum.regions_for(scheme, "IGK") == heavy
        assert immunum.regions_for(scheme, "IGL") == heavy

    @pytest.mark.parametrize("scheme", ["Kabat", "Chothia", "Martin"])
    def test_chain_specific_schemes_differ_between_heavy_and_light(self, scheme):
        assert immunum.regions_for(scheme, "IGH") != immunum.regions_for(scheme, "IGK")

    @pytest.mark.parametrize("scheme", NON_IMGT_SCHEMES)
    @pytest.mark.parametrize("chain", TCR_CHAINS)
    def test_non_imgt_tcr_raises(self, scheme, chain):
        with pytest.raises(
            immunum.Error, match=f"{scheme} scheme only supported for antibody chains"
        ) as raised:
            immunum.regions_for(scheme, chain)
        assert raised.value.kind == "unsupported_chain"

    @pytest.mark.parametrize("chain", TCR_CHAINS)
    def test_imgt_covers_tcr_chains(self, chain):
        assert immunum.regions_for("IMGT", chain) == IMGT_REGIONS

    @pytest.mark.parametrize(
        "scheme,chain",
        [
            ("INVALID", "IGH"),
            ("Z", "IGH"),
            ("", "IGH"),
            ("IMGT", "INVALID"),
            ("IMGT", "IGX"),
            ("IMGT", ""),
        ],
    )
    def test_unknown_scheme_or_chain_raises(self, scheme, chain):
        with pytest.raises(immunum.Error) as raised:
            immunum.regions_for(scheme, chain)
        expected = "invalid_scheme" if scheme != "IMGT" else "invalid_chain"
        assert raised.value.kind == expected

    @pytest.mark.parametrize(
        "alias_scheme,alias_chain,scheme,chain",
        [
            ("k", "h", "Kabat", "IGH"),
            ("kabat", "heavy", "Kabat", "IGH"),
            ("c", "kappa", "Chothia", "IGK"),
            ("m", "l", "Martin", "IGL"),
            ("a", "lambda", "Aho", "IGL"),
            ("i", "b", "IMGT", "TRB"),
        ],
    )
    def test_aliases_resolve_to_the_same_table(
        self, alias_scheme, alias_chain, scheme, chain
    ):
        assert immunum.regions_for(alias_scheme, alias_chain) == immunum.regions_for(
            scheme, chain
        )


class TestErrorCases:
    """Every case in tests/error_cases.json, reported with its kind and message."""

    def test_error_is_a_value_error_from_immunum(self):
        assert issubclass(immunum.Error, ValueError)
        assert immunum.Error.__module__ == "immunum"

    @pytest.mark.parametrize("case", ERROR_CASES["setup"])
    def test_setup_raises(self, case):
        with pytest.raises(immunum.Error) as raised:
            immunum.Annotator(case["chains"], case["scheme"], case["min_confidence"])
        assert isinstance(raised.value, ValueError)
        assert raised.value.kind == case["kind"]
        assert str(raised.value) == case["message"]

    @pytest.mark.parametrize("case", ERROR_CASES["lookups"])
    def test_regions_for_raises(self, case):
        with pytest.raises(immunum.Error) as raised:
            immunum.regions_for(case["scheme"], case["chain"])
        assert raised.value.kind == case["regions_for"]["kind"]
        assert str(raised.value) == case["regions_for"]["message"]

    @pytest.mark.parametrize("case", ERROR_CASES["lookups"])
    def test_scheme_supports_chain(self, case):
        expected = case["scheme_supports_chain"]
        if isinstance(expected, bool):
            assert (
                immunum.scheme_supports_chain(case["scheme"], case["chain"]) is expected
            )
            return
        with pytest.raises(immunum.Error) as raised:
            immunum.scheme_supports_chain(case["scheme"], case["chain"])
        assert raised.value.kind == expected["kind"]
        assert str(raised.value) == expected["message"]

    @pytest.mark.parametrize("case", ERROR_CASES["sequences"])
    @pytest.mark.parametrize("method", ["number", "segment"])
    def test_sequence_error_is_returned(self, case, method):
        annotator = immunum.Annotator(case["chains"], case["scheme"])
        result = getattr(annotator, method)(case["sequence"])
        assert (result.error, result.error_kind) == (case["message"], case["kind"])
        others = [
            v for k, v in vars(result).items() if k not in ("error", "error_kind")
        ]
        assert others == [None] * len(others)

    @pytest.mark.parametrize(
        "case", ERROR_CASES["sequences"] + ERROR_CASES["domain_errors"]
    )
    @pytest.mark.parametrize("method", ["number", "segment"])
    def test_domains_return_the_error_as_their_only_result(self, case, method):
        annotator = immunum.Annotator(case["chains"], case["scheme"])
        [domain] = getattr(annotator, f"{method}_domains")(case["sequence"])
        assert (domain.error, domain.error_kind) == (case["message"], case["kind"])
        others = [
            v for k, v in vars(domain).items() if k not in ("error", "error_kind")
        ]
        assert others == [None] * len(others)

    @pytest.mark.parametrize("case", ERROR_CASES["domain_errors"])
    @pytest.mark.parametrize("method", ["number", "segment"])
    def test_a_domain_error_numbers_fine_on_its_own(self, case, method):
        annotator = immunum.Annotator(case["chains"], case["scheme"])
        assert getattr(annotator, method)(case["sequence"]).error is None


# The nucleotide binding: these tests check that every field reaches Python as documented, not
# how reads are aligned, which src/nucleotide/tests covers.
#
# A synthetic naive heavy chain, codon 1 through FR4, from src/nucleotide/tests/synthetic.rs:
# IGHV3-23*01, IGHD3-16*01, IGHJ4*01.
HEAVY_DNA = "GAGGTGCAGCTGTTGGAGTCTGGGGGAGGCTTGGTACAGCCTGGGGGGTCCCTGAGACTCTCCTGTGCAGCCTCTGGATTCACCTTTAGCAGCTATGCCATGAGCTGGGTCCGCCAGGCTCCAGGGAAGGGGCTGGAGTGGGTCTCAGCTATTAGTGGTAGTGGTGGTAGCACATACTACGCAGACTCCGTGAAGGGCCGGTTCACCATCTCCAGAGACAATTCCAAGAACACGCTGTATCTGCAAATGAACAGCCTGAGAGCCGAGGACACGGCCGTATATTACTGTGCGAAAGGGCATGATTACGTTTGGGGGAGTTATGCTTATACCAGGACAATTGACTACTGGGGCCAAGGAACCCTGGTCACCGTCTCCTCA"
HEAVY_PROTEIN = "EVQLLESGGGLVQPGGSLRLSCAASGFTFSSYAMSWVRQAPGKGLEWVSAISGSGGSTYYADSVKGRFTISRDNSKNTLYLQMNSLRAEDTAVYYCAKGHDYVWGSYAYTRTIDYWGQGTLVTVSS"
# HEAVY_DNA with one base lost at 217, in the codon of IMGT position 81 (FR3), which shifts the
# reading frame
HEAVY_DNA_LOST_BASE = HEAVY_DNA[:217] + HEAVY_DNA[218:]


def reverse_complement(dna):
    return dna[::-1].translate(str.maketrans("ACGT", "TGCA"))


@pytest.fixture(scope="module")
def nucleotide_annotator():
    return immunum.NucleotideAnnotator(AB_CHAINS, "IMGT")


class TestNucleotideAnnotator:
    @pytest.mark.parametrize("case", ERROR_CASES["setup"])
    def test_setup_raises_as_annotator_does(self, case):
        with pytest.raises(immunum.Error) as raised:
            immunum.NucleotideAnnotator(
                case["chains"], case["scheme"], case["min_confidence"]
            )
        assert raised.value.kind == case["kind"]
        assert str(raised.value) == case["message"]

    def test_number_fills_every_field(self, nucleotide_annotator):
        got = nucleotide_annotator.number(HEAVY_DNA)
        assert (got.chain, got.scheme, got.strand) == ("H", "IMGT", "forward")
        assert isinstance(got.confidence, float)
        assert got.numbering["1"] == "E"
        assert "".join(got.numbering.values()) == got.translated
        assert (got.query_start, got.query_end) == (0, len(HEAVY_DNA) - 1)
        assert got.frameshifts == []
        assert got.is_productive is True
        assert (got.error, got.error_kind) == (None, None)

    def test_codon_spans_hold_each_positions_codon(self, nucleotide_annotator):
        got = nucleotide_annotator.number(HEAVY_DNA)
        assert list(got.codon_spans) == list(got.numbering)
        assert [HEAVY_DNA[start:end] for start, end in got.codon_spans.values()] == [
            HEAVY_DNA[i : i + 3] for i in range(0, len(HEAVY_DNA), 3)
        ]

    def test_a_frameshift_is_reported_at_its_position(self, nucleotide_annotator):
        got = nucleotide_annotator.number(HEAVY_DNA_LOST_BASE)
        assert got.frameshifts == [
            immunum.Frameshift(position="81", kind="deletion", length=1, imputed=False)
        ]
        start, end = got.codon_spans["81"]
        assert end - start == 2
        assert got.numbering["81"] == "X"
        assert got.is_productive is False

    def test_repair_frameshifts_is_passed_on(self):
        annotator = immunum.NucleotideAnnotator(
            AB_CHAINS, "IMGT", min_confidence=0.0, repair_frameshifts=False
        )
        got = annotator.number(HEAVY_DNA_LOST_BASE)
        assert got.frameshifts == []
        assert {end - start for start, end in got.codon_spans.values()} == {3}

    def test_a_reverse_read_reports_the_reverse_strand(self, nucleotide_annotator):
        got = nucleotide_annotator.number(reverse_complement(HEAVY_DNA))
        assert got.strand == "reverse"

    def test_reverse_complement_is_passed_on(self):
        annotator = immunum.NucleotideAnnotator(
            AB_CHAINS, "IMGT", reverse_complement=False
        )
        got = annotator.number(reverse_complement(HEAVY_DNA))
        assert got.error_kind == "low_confidence"

    @pytest.mark.parametrize(
        "read,strand",
        [(HEAVY_DNA, "forward"), (reverse_complement(HEAVY_DNA), "reverse")],
        ids=["forward", "reverse"],
    )
    def test_segment_returns_bases_amino_acids_and_strand(
        self, nucleotide_annotator, read, strand
    ):
        bases, amino_acids, got_strand = nucleotide_annotator.segment(read)
        assert isinstance(bases, immunum.SegmentationResult)
        assert isinstance(amino_acids, immunum.SegmentationResult)
        assert got_strand == strand
        regions = list(amino_acids.as_dict().values())[1:-1]
        assert "".join(regions) == nucleotide_annotator.number(read).translated
        assert len(bases.cdr3) == 3 * len(amino_acids.cdr3)

    @pytest.mark.parametrize("method", ["number", "segment"])
    def test_a_single_domain_is_what_the_single_method_returns(
        self, nucleotide_annotator, method
    ):
        single = getattr(nucleotide_annotator, method)
        domains = getattr(nucleotide_annotator, f"{method}_domains")
        assert domains(HEAVY_DNA) == [single(HEAVY_DNA)]

    @pytest.mark.parametrize(
        "sequence,kind,message",
        [
            ("ACGT", "invalid_sequence", "sequence length 4 is below minimum 90"),
            (
                HEAVY_PROTEIN,
                "invalid_sequence",
                "invalid character 'E' at position 0",
            ),
        ],
        ids=["too_short", "protein"],
    )
    def test_sequence_error_is_returned(
        self, nucleotide_annotator, sequence, kind, message
    ):
        def assert_failed(result):
            assert (result.error, result.error_kind) == (message, kind)
            others = [
                v for k, v in vars(result).items() if k not in ("error", "error_kind")
            ]
            assert others == [None] * len(others)

        assert_failed(nucleotide_annotator.number(sequence))
        [numbered] = nucleotide_annotator.number_domains(sequence)
        assert_failed(numbered)
        [segmented] = nucleotide_annotator.segment_domains(sequence)
        for bases, amino_acids, strand in (
            nucleotide_annotator.segment(sequence),
            segmented,
        ):
            assert_failed(bases)
            assert_failed(amino_acids)
            assert strand is None

    def test_pickle_keeps_every_argument(self):
        annotator = immunum.NucleotideAnnotator(
            ["H"], "kabat", 0.3, repair_frameshifts=False, reverse_complement=False
        )
        clone = pickle.loads(pickle.dumps(annotator))
        assert clone._annotator.__reduce__() == annotator._annotator.__reduce__()
        for read in (HEAVY_DNA, HEAVY_DNA_LOST_BASE, reverse_complement(HEAVY_DNA)):
            assert clone.number(read) == annotator.number(read)

    def test_shared_across_threads(self, nucleotide_annotator):
        reads = [HEAVY_DNA, reverse_complement(HEAVY_DNA), HEAVY_DNA_LOST_BASE] * 4
        expected = [nucleotide_annotator.number(read) for read in reads]
        with ThreadPoolExecutor(max_workers=4) as pool:
            assert list(pool.map(nucleotide_annotator.number, reads)) == expected
