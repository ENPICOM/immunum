/**
 * WASM integration tests
 *
 * Prerequisites:
 *   wasm-pack build --target nodejs --features wasm --no-default-features
 *
 * Run:
 *   node --test tests/test_wasm.mjs
 */

import { strict as assert } from "node:assert";
import { readFileSync } from "node:fs";
import { describe, it } from "node:test";
import { Annotator, NucleotideAnnotator, regionsFor, schemeSupportsChain } from "../pkg/immunum.js";

// The errors every interface reports, with their kind and message
const ERROR_CASES = JSON.parse(readFileSync(new URL("./error_cases.json", import.meta.url)));

// Asserts that `fn` throws an `Error` with the `kind` and `message` of `expected`
function assertThrowsCase(fn, expected) {
  assert.throws(fn, (err) => {
    assert.ok(err instanceof Error, `expected an Error, got ${err}`);
    assert.equal(err.kind, expected.kind);
    assert.equal(err.message, expected.message);
    return true;
  });
}

const ALL_CHAINS = ["H", "K", "L", "A", "B", "G", "D"];
const AB_CHAINS = ["H", "K", "L"];

const IGH_SEQ =
  "QVQLVQSGAEVKRPGSSVTVSCKASGGSFSTYALSWVRQAPGRGLEWMGGVIPLLTITNYAPRFQGRITITADRSTSTAYLELNSLRPEDTAVYYCAREGTTGKPIGAFAHWGQGTLVTVSS";
const IGL_SEQ =
  "SALTQPPAVSGTPGQRVTISCSGSDIGRRSVNWYQQFPGTAPKLLIYSNDQRPSVVPDRFSGSKSGTSASLAISGLQSEDEAEYYCAAWDDSLAVFGGGTQLTVGQPKA";
const TRB_SEQ =
  "GVTQTPKFQVLKTGQSMTLQCAQDMNHEYMSWYRQDPGMGLRLIHYSVGAGITDQGEVPNGYNVSRSTTEDFPLRLLSAAPSQTSVYFCASRPGLAGGRPEQYFGPGTRLTVTE";

describe("Annotator init", () => {
  it("constructs with short-form chains", () => {
    const annotator = new Annotator(["H"], "imgt");
    assert.ok(annotator);
  });

  it("constructs with long-form chains (IGH)", () => {
    const annotator = new Annotator(["IGH"], "imgt");
    assert.ok(annotator);
  });

  it("constructs with name-form chains (heavy)", () => {
    const annotator = new Annotator(["heavy"], "imgt");
    assert.ok(annotator);
  });

  for (const c of ERROR_CASES.setup) {
    it(`throws ${c.kind} for chains ${JSON.stringify(c.chains)}, scheme ${c.scheme}, minConfidence ${c.min_confidence}`, () => {
      assertThrowsCase(() => new Annotator(c.chains, c.scheme, c.min_confidence ?? undefined), c);
    });
  }

  it("throws unsupported_chain on antibody-only scheme + TCR", () => {
    for (const scheme of ["kabat", "chothia", "martin", "aho"]) {
      assert.throws(() => new Annotator(["A"], scheme), { kind: "unsupported_chain" });
    }
  });

  it("accepts every scheme name and its short alias", () => {
    for (const [scheme, alias, canonical] of [
      ["imgt", "i", "IMGT"],
      ["kabat", "k", "Kabat"],
      ["chothia", "c", "Chothia"],
      ["martin", "m", "Martin"],
      ["aho", "a", "Aho"],
    ]) {
      const byName = new Annotator(AB_CHAINS, scheme).number(IGH_SEQ);
      const byAlias = new Annotator(AB_CHAINS, alias).number(IGH_SEQ);
      assert.equal(byName.scheme, canonical);
      assert.equal(byAlias.scheme, canonical);
      assert.deepEqual([...byAlias.numbering], [...byName.numbering]);
    }
  });

  it("accepts chain groups like every other interface", () => {
    const byGroup = new Annotator(["ig"], "imgt").number(IGH_SEQ);
    const byChains = new Annotator(AB_CHAINS, "imgt").number(IGH_SEQ);
    assert.deepEqual([...byGroup.numbering], [...byChains.numbering]);
  });

  it("throws invalid_min_confidence below 0", () => {
    assert.throws(() => new Annotator(["H"], "imgt", -0.1), { kind: "invalid_min_confidence" });
  });
});

describe("schemeSupportsChain()", () => {
  it("allows every chain under IMGT and only antibody chains otherwise", () => {
    for (const chain of ALL_CHAINS) {
      assert.equal(schemeSupportsChain("imgt", chain), true);
    }
    for (const scheme of ["kabat", "chothia", "martin", "aho"]) {
      for (const chain of ALL_CHAINS) {
        assert.equal(schemeSupportsChain(scheme, chain), AB_CHAINS.includes(chain));
      }
    }
  });

  it("agrees with what the Annotator constructor accepts", () => {
    for (const scheme of ["imgt", "kabat", "chothia", "martin", "aho"]) {
      for (const chain of ALL_CHAINS) {
        let constructs = true;
        try {
          new Annotator([chain], scheme).free();
        } catch {
          constructs = false;
        }
        assert.equal(schemeSupportsChain(scheme, chain), constructs);
      }
    }
  });

  for (const c of ERROR_CASES.lookups) {
    const expected = c.scheme_supports_chain;
    it(`${typeof expected === "boolean" ? `returns ${expected}` : `throws ${expected.kind}`} for ${c.scheme}, ${c.chain}`, () => {
      if (typeof expected === "boolean") {
        assert.equal(schemeSupportsChain(c.scheme, c.chain), expected);
      } else {
        assertThrowsCase(() => schemeSupportsChain(c.scheme, c.chain), expected);
      }
    });
  }
});

describe("regionsFor()", () => {
  it("returns inclusive bounds in N- to C-terminal order", () => {
    const kabatHeavy = regionsFor("kabat", "H");
    assert.deepEqual(Object.keys(kabatHeavy), ["fr1", "cdr1", "fr2", "cdr2", "fr3", "cdr3", "fr4"]);
    assert.deepEqual(kabatHeavy.cdr1, [31, 35]);
    assert.deepEqual(kabatHeavy.fr4, [103, 113]);
    assert.notDeepEqual(regionsFor("kabat", "K"), kabatHeavy);
  });

  it("throws exactly for the pairs schemeSupportsChain rejects", () => {
    for (const scheme of ["imgt", "kabat", "chothia", "martin", "aho"]) {
      for (const chain of ALL_CHAINS) {
        if (schemeSupportsChain(scheme, chain)) {
          assert.doesNotThrow(() => regionsFor(scheme, chain));
        } else {
          assert.throws(() => regionsFor(scheme, chain), { kind: "unsupported_chain" });
        }
      }
    }
  });

  for (const c of ERROR_CASES.lookups) {
    it(`throws ${c.regions_for.kind} for ${c.scheme}, ${c.chain}`, () => {
      assertThrowsCase(() => regionsFor(c.scheme, c.chain), c.regions_for);
    });
  }
});

describe("number()", () => {
  it("returns correct chain and scheme for IGH", () => {
    const annotator = new Annotator(ALL_CHAINS, "imgt");
    const result = annotator.number(IGH_SEQ);
    assert.equal(result.chain, "H");
    assert.equal(result.scheme, "IMGT");
  });

  it("returns confidence as a number between 0 and 1", () => {
    const annotator = new Annotator(["H"], "imgt");
    const result = annotator.number(IGH_SEQ);
    assert.equal(typeof result.confidence, "number");
    assert.ok(result.confidence > 0 && result.confidence <= 1);
  });

  it("returns numbering as an ordered Map of string→residue", () => {
    const annotator = new Annotator(["H"], "imgt");
    const result = annotator.number(IGH_SEQ);
    assert.ok(result.numbering instanceof Map);
    assert.ok(result.numbering.size > 0);
    for (const [pos, aa] of result.numbering) {
      assert.equal(typeof pos, "string");
      assert.equal(typeof aa, "string");
      assert.equal(aa.length, 1);
    }
  });

  it("iterates numbering in IMGT order with insertions between base positions", () => {
    const annotator = new Annotator(["H"], "imgt");
    const result = annotator.number(IGH_SEQ);
    const keys = Array.from(result.numbering.keys());
    const idx111 = keys.indexOf("111");
    assert.ok(idx111 >= 0, "expected base position 111 to be present");
    const insertionKeys = keys.filter((k) => /^11[12][A-Z]$/.test(k));
    for (const ins of insertionKeys) {
      const insIdx = keys.indexOf(ins);
      assert.ok(insIdx > idx111, `insertion ${ins} must appear after 111`);
      const after = keys.slice(insIdx + 1);
      for (const k of after) {
        const m = /^(\d+)$/.exec(k);
        if (m) {
          assert.ok(
            parseInt(m[1], 10) >= 112,
            `insertion ${ins} should not precede base position ${k}`,
          );
          break;
        }
      }
    }
  });

  it("returns queryStart/queryEnd as inclusive 0-indexed ints on success", () => {
    const annotator = new Annotator(["H"], "imgt");
    const result = annotator.number(IGH_SEQ);
    assert.equal(typeof result.queryStart, "number");
    assert.equal(typeof result.queryEnd, "number");
    assert.ok(Number.isInteger(result.queryStart));
    assert.ok(Number.isInteger(result.queryEnd));
    assert.ok(result.queryStart >= 0);
    assert.ok(result.queryEnd >= result.queryStart);
    assert.ok(result.queryEnd < IGH_SEQ.length);
    // Aligned length should match the number of numbered residues.
    assert.equal(
      result.queryEnd - result.queryStart + 1,
      result.numbering.size,
    );
  });

  for (const c of ERROR_CASES.sequences) {
    it(`returns ${c.kind} with every other field null for ${c.sequence} (does not throw)`, () => {
      const result = new Annotator(c.chains, c.scheme).number(c.sequence);
      assert.deepEqual(result, {
        chain: null,
        scheme: null,
        confidence: null,
        numbering: null,
        queryStart: null,
        queryEnd: null,
        error: c.message,
        errorKind: c.kind,
      });
    });
  }

  it("returns null error and errorKind on success", () => {
    const annotator = new Annotator(["H"], "imgt");
    const result = annotator.number(IGH_SEQ);
    assert.equal(result.error, null);
    assert.equal(result.errorKind, null);
  });

  it("detects kappa or lambda for IGL sequence", () => {
    const annotator = new Annotator(AB_CHAINS, "imgt");
    const result = annotator.number(IGL_SEQ);
    assert.ok(["K", "L"].includes(result.chain));
  });

  it("returns kabat scheme label for kabat annotator", () => {
    const annotator = new Annotator(["H"], "kabat");
    const result = annotator.number(IGH_SEQ);
    assert.equal(result.scheme, "Kabat");
  });
});

describe("numberDomains() and segmentDomains()", () => {
  const LINKER = "GGGGSGGGGSGGGGS";
  // Starts at IMGT position 1. A light chain missing its first positions takes linker residues for
  // them when it follows a linker, so it wouldn't number as it does on its own.
  const KAPPA_SEQ =
    "DIQMTQSPSSLSASVGDRVTITCRASQDVNTAVAWYQQKPGKAPKLLIYSASFLYSGVPSRFSGSRSGTDFTLTISSLQPEDFATYYCQQHYTTPPTFGQGTKVEIK";
  const REGIONS = ["prefix", "fr1", "cdr1", "fr2", "cdr2", "fr3", "cdr3", "fr4", "postfix"];

  it("numbers each domain like number() on its own", () => {
    const annotator = new Annotator(["ig"], "imgt");
    const domains = annotator.numberDomains(IGH_SEQ + LINKER + KAPPA_SEQ);
    const heavy = annotator.number(IGH_SEQ);
    const light = annotator.number(KAPPA_SEQ);
    assert.deepEqual(
      domains.map((d) => d.chain),
      [heavy.chain, light.chain],
    );
    assert.deepEqual([...domains[0].numbering], [...heavy.numbering]);
    assert.deepEqual([...domains[1].numbering], [...light.numbering]);
    assert.equal(domains[1].queryStart, IGH_SEQ.length + LINKER.length + light.queryStart);
  });

  it("segments with every residue in exactly one domain", () => {
    const annotator = new Annotator(["ig"], "imgt");
    const sequence = "MKYLL" + IGH_SEQ + LINKER + KAPPA_SEQ + "HHHHHH";
    const domains = annotator.segmentDomains(sequence);
    assert.equal(domains.map((d) => REGIONS.map((r) => d[r]).join("")).join(""), sequence);
    assert.deepEqual(
      domains.map((d) => [d.prefix, d.postfix]),
      [
        ["MKYLL", ""],
        [LINKER, "HHHHHH"],
      ],
    );
    assert.equal(domains[1].cdr3, annotator.segment(KAPPA_SEQ).cdr3);
  });

  for (const method of ["numberDomains", "segmentDomains"]) {
    for (const c of [...ERROR_CASES.sequences, ...ERROR_CASES.domain_errors]) {
      it(`${method} returns one ${c.kind} result for ${c.sequence}`, () => {
        const domains = new Annotator(c.chains, c.scheme)[method](c.sequence);
        assert.equal(domains.length, 1);
        assert.equal(domains[0].error, c.message);
        assert.equal(domains[0].errorKind, c.kind);
      });
    }
  }

  for (const c of ERROR_CASES.domain_errors) {
    it(`number() and segment() succeed for ${c.sequence}, which holds no domain`, () => {
      const annotator = new Annotator(c.chains, c.scheme);
      assert.equal(annotator.number(c.sequence).error, null);
      assert.equal(annotator.segment(c.sequence).error, null);
    });
  }
});

describe("segment()", () => {
  it("returns all expected region keys", () => {
    const annotator = new Annotator(ALL_CHAINS, "IMGT");
    const result = annotator.segment(IGH_SEQ);
    const expected = ["fr1", "cdr1", "fr2", "cdr2", "fr3", "cdr3", "fr4", "prefix", "postfix"];
    for (const key of expected) {
      assert.ok(key in result, `missing key: ${key}`);
      assert.equal(typeof result[key], "string");
    }
  });

  it("fr1 is non-empty for a full sequence", () => {
    const annotator = new Annotator(["IGH"], "IMGT");
    const result = annotator.segment(IGH_SEQ);
    assert.ok(result.fr1.length > 0);
  });

  it("works for TCR sequences", () => {
    const annotator = new Annotator(["TRB"], "IMGT");
    const result = annotator.segment(TRB_SEQ);
    assert.ok(result.cdr3.length > 0);
  });

  it("returns null error and errorKind on success", () => {
    const annotator = new Annotator(["H"], "IMGT");
    const result = annotator.segment(IGH_SEQ);
    assert.equal(result.error, null);
    assert.equal(result.errorKind, null);
  });

  for (const c of ERROR_CASES.sequences) {
    it(`returns ${c.kind} with every region null for ${c.sequence} (does not throw)`, () => {
      const result = new Annotator(c.chains, c.scheme).segment(c.sequence);
      assert.equal(result.error, c.message);
      assert.equal(result.errorKind, c.kind);
      for (const key of ["prefix", "fr1", "cdr1", "fr2", "cdr2", "fr3", "cdr3", "fr4", "postfix"]) {
        assert.equal(result[key], null, `${key} should be null`);
      }
    });
  }

  it("keeps flanking residues in prefix and postfix (#58)", () => {
    const annotator = new Annotator(["H"], "IMGT");
    const sequence = "MGWSCIILFLVATATGVHSX" + IGH_SEQ + "HHHHHHEPEA";
    const result = annotator.segment(sequence);
    assert.equal(result.prefix, "MGWSCIILFLVATATGVHSX");
    assert.equal(result.postfix, "HHHHHHEPEA");
    const regions = ["prefix", "fr1", "cdr1", "fr2", "cdr2", "fr3", "cdr3", "fr4", "postfix"];
    assert.equal(regions.map((r) => result[r]).join(""), sequence);
  });
});

// The nucleotide binding: these tests check that every field reaches JavaScript as documented, not
// how reads are aligned, which src/nucleotide/tests covers.
//
// A synthetic naive heavy chain, codon 1 through FR4, from src/nucleotide/tests/synthetic.rs:
// IGHV3-23*01, IGHD3-16*01, IGHJ4*01.
const HEAVY_DNA =
  "GAGGTGCAGCTGTTGGAGTCTGGGGGAGGCTTGGTACAGCCTGGGGGGTCCCTGAGACTCTCCTGTGCAGCCTCTGGATTCACCTTTAGCAGCTATGCCATGAGCTGGGTCCGCCAGGCTCCAGGGAAGGGGCTGGAGTGGGTCTCAGCTATTAGTGGTAGTGGTGGTAGCACATACTACGCAGACTCCGTGAAGGGCCGGTTCACCATCTCCAGAGACAATTCCAAGAACACGCTGTATCTGCAAATGAACAGCCTGAGAGCCGAGGACACGGCCGTATATTACTGTGCGAAAGGGCATGATTACGTTTGGGGGAGTTATGCTTATACCAGGACAATTGACTACTGGGGCCAAGGAACCCTGGTCACCGTCTCCTCA";
// HEAVY_DNA with one base lost at 217, in the codon of IMGT position 81 (FR3), which shifts the
// reading frame
const HEAVY_DNA_LOST_BASE = HEAVY_DNA.slice(0, 217) + HEAVY_DNA.slice(218);

const COMPLEMENT = { A: "T", T: "A", C: "G", G: "C" };
const reverseComplement = (dna) => [...dna].reverse().map((b) => COMPLEMENT[b]).join("");

const NUCLEOTIDE_FIELDS = [
  "chain",
  "scheme",
  "confidence",
  "numbering",
  "queryStart",
  "queryEnd",
  "strand",
  "codonSpans",
  "frameshifts",
  "translated",
  "isProductive",
];
const REGIONS = ["prefix", "fr1", "cdr1", "fr2", "cdr2", "fr3", "cdr3", "fr4", "postfix"];

describe("NucleotideAnnotator", () => {
  const annotator = new NucleotideAnnotator(AB_CHAINS, "imgt");

  for (const c of ERROR_CASES.setup) {
    it(`throws ${c.kind} for chains ${JSON.stringify(c.chains)}, scheme ${c.scheme}, minConfidence ${c.min_confidence}`, () => {
      assertThrowsCase(
        () => new NucleotideAnnotator(c.chains, c.scheme, c.min_confidence ?? undefined),
        c,
      );
    });
  }

  it("number fills every field", () => {
    const got = annotator.number(HEAVY_DNA);
    assert.deepEqual([got.chain, got.scheme, got.strand], ["H", "IMGT", "forward"]);
    assert.equal(typeof got.confidence, "number");
    assert.ok(got.numbering instanceof Map);
    assert.equal(got.numbering.get("1"), "E");
    assert.equal([...got.numbering.values()].join(""), got.translated);
    assert.deepEqual([got.queryStart, got.queryEnd], [0, HEAVY_DNA.length - 1]);
    assert.deepEqual(got.frameshifts, []);
    assert.equal(got.isProductive, true);
    assert.deepEqual([got.error, got.errorKind], [null, null]);
  });

  it("codonSpans hold each position's codon", () => {
    const got = annotator.number(HEAVY_DNA);
    assert.ok(got.codonSpans instanceof Map);
    assert.deepEqual([...got.codonSpans.keys()], [...got.numbering.keys()]);
    const codons = [...got.codonSpans.values()].map(([start, end]) => HEAVY_DNA.slice(start, end));
    assert.deepEqual(codons, HEAVY_DNA.match(/.{3}/g));
  });

  it("reports a frameshift at its position", () => {
    const got = annotator.number(HEAVY_DNA_LOST_BASE);
    assert.deepEqual(got.frameshifts, [
      { position: "81", kind: "deletion", length: 1, imputed: false },
    ]);
    const [start, end] = got.codonSpans.get("81");
    assert.equal(end - start, 2);
    assert.equal(got.numbering.get("81"), "X");
    assert.equal(got.isProductive, false);
  });

  it("passes repairFrameshifts on", () => {
    const unrepaired = new NucleotideAnnotator(AB_CHAINS, "imgt", 0.0, false);
    const got = unrepaired.number(HEAVY_DNA_LOST_BASE);
    assert.deepEqual(got.frameshifts, []);
    assert.deepEqual(new Set([...got.codonSpans.values()].map(([s, e]) => e - s)), new Set([3]));
    unrepaired.free();
  });

  it("reports the reverse strand for a reverse read", () => {
    assert.equal(annotator.number(reverseComplement(HEAVY_DNA)).strand, "reverse");
  });

  it("passes reverseComplement on", () => {
    const forwardOnly = new NucleotideAnnotator(AB_CHAINS, "imgt", null, null, false);
    assert.equal(forwardOnly.number(reverseComplement(HEAVY_DNA)).errorKind, "low_confidence");
    forwardOnly.free();
  });

  for (const [read, strand] of [
    [HEAVY_DNA, "forward"],
    [reverseComplement(HEAVY_DNA), "reverse"],
  ]) {
    it(`segment returns [bases, aminoAcids, strand] (${strand})`, () => {
      const got = annotator.segment(read);
      assert.equal(got.length, 3);
      const [bases, aminoAcids, gotStrand] = got;
      assert.equal(gotStrand, strand);
      for (const segments of [bases, aminoAcids]) {
        assert.deepEqual(Object.keys(segments).sort(), [...REGIONS, "error", "errorKind"].sort());
      }
      const regions = REGIONS.slice(1, -1).map((r) => aminoAcids[r]).join("");
      assert.equal(regions, annotator.number(read).translated);
      assert.equal(bases.cdr3.length, 3 * aminoAcids.cdr3.length);
    });
  }

  it("numberDomains and segmentDomains of one domain are what number and segment return", () => {
    assert.deepEqual(annotator.numberDomains(HEAVY_DNA), [annotator.number(HEAVY_DNA)]);
    assert.deepEqual(annotator.segmentDomains(HEAVY_DNA), [annotator.segment(HEAVY_DNA)]);
  });

  for (const [name, sequence, message] of [
    ["too short", "ACGT", "sequence length 4 is below minimum 90"],
    ["a protein", IGH_SEQ, "invalid character 'Q' at position 0"],
  ]) {
    it(`returns the error for ${name} from all four methods`, () => {
      const assertFailed = (result, fields) => {
        assert.deepEqual([result.error, result.errorKind], [message, "invalid_sequence"]);
        for (const field of fields) {
          assert.equal(result[field], null, field);
        }
      };
      assertFailed(annotator.number(sequence), NUCLEOTIDE_FIELDS);
      const [numbered] = annotator.numberDomains(sequence);
      assertFailed(numbered, NUCLEOTIDE_FIELDS);
      const [segmented] = annotator.segmentDomains(sequence);
      for (const [bases, aminoAcids, strand] of [annotator.segment(sequence), segmented]) {
        assertFailed(bases, REGIONS);
        assertFailed(aminoAcids, REGIONS);
        assert.equal(strand, null);
      }
    });
  }
});
