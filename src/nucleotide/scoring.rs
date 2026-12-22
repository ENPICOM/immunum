//! Scoring matrices for nucleotide alignment: protein mode's position-specific scoring matrices,
//! with the penalties and bonuses of repairing a frameshift at each position

use serde::{Deserialize, Serialize};

use crate::scoring::{
    PositionScores as ProteinPositionScores, ScoringMatrix as ProteinScoringMatrix,
};
use crate::types::Chain;

// A 1-nt indel costs a third of the amino acid gap/insertion penalty, plus a tiny amount so the
// backtrace gaps a full codon rather than 3 nts. With the cap below, this only matters where the
// amino acid penalty is below about -41 (-14 / (1/3 + 0.01)).
const NT_BASE_GAP_PENALTY_MULTIPLIER: f32 = 1. / 3. + 0.01;

const NT_BASE_INSERTION_PENALTY_MULTIPLIER: f32 = 1. / 3. + 0.01;

// A 1-nt indel outside a hotspot costs at least this: slightly more than the cheapest FR gap
// (FR_BASE_GAP_PENALTY in build.rs, -12, a variable and fully occupied position). A cheaper cap lets
// CDR centres, whose gaps are nearly free, pull frameshift repairs away from the homopolymer run.
const NT_INDEL_PENALTY_CAP: f32 = -14.;

// Prevents the homopoly discount making penalty positive
const NT_INDEL_PENALTY_CAP_AFTER_DISCOUNT: f32 = -4.;

// Areas with increased occurrence of homopolymers in the consensus get discount to their penalty
const NT_MAX_INDEL_DISCOUNT_IN_HOMOPOLYMER_HOTSPOTS: f32 = 20.;

// When repairing a frameshift we should have lower confidence
const NT_FRAMESHIFT_CONFIDENCE_PENALTY_PERCENTAGE: f32 = 2.5;

// If we impute a residue from homopoly run we add fixed bonus to incentivize the aligner.
// Only applies to 4nt and 5nt quasicodons
const NT_IMPUTATION_BONUS_ON_HOMOPOLY_RUN: f32 = 2.;

/// Default score for unknown amino acids, as in protein mode
const DEFAULT_SCORE: f32 = -4.0;

/// A position-specific scoring matrix for a chain type
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ScoringMatrix {
    /// Scoring data for each position
    pub positions: Vec<PositionScores>,
    /// Penalty to confidence when matching repaired residue from frameshift
    pub nt_frameshift_confidence_penalty_percentage: f32,
    /// Bonus to score when imputing residue from homopoly run per nt
    /// Only applies to 4nt and 5nt quasicodons
    pub nt_imputation_bonus_on_homopoly_run: f32,
}

/// Scores and penalties for a single position: protein mode's, and those of a frameshift repair
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PositionScores {
    /// IMGT position number
    pub position: u8,
    /// Scores indexed by (amino_acid_byte - b'A'), 26 slots for A-Z
    /// Non-amino-acid letters default to DEFAULT_SCORE
    pub scores: [f32; 26],
    /// Penalty for gap in query sequence (skipping this consensus position)
    pub gap_penalty: f32,
    /// Penalty for gap in consensus (insertion in query at this position)
    pub insertion_penalty: f32,
    /// Best possible score at this position (max of all amino acid scores)
    pub max_score: f32,
    /// Whether this position counts toward the confidence score (occupancy > 0.9)
    pub counts_for_confidence: bool,

    //NT additions
    /// Penalty for deleting 1 nt to repair frameshift
    pub nt_deletion_penalty: f32,
    /// Penalty for inserting 1 nt to repair frameshift
    pub nt_insertion_penalty: f32,
}

impl PositionScores {
    /// Get score for an amino acid byte (must be uppercase A-Z)
    #[inline(always)]
    pub fn score_for(&self, aa: u8) -> f32 {
        let idx = aa.wrapping_sub(b'A') as usize;
        if idx < 26 {
            self.scores[idx]
        } else {
            DEFAULT_SCORE
        }
    }

    /// Protein mode's `protein`, with the frameshift penalties of its consensus `row`
    fn new(protein: ProteinPositionScores, row: &ConsensusRow) -> Self {
        // Penalty for insertion in most cdrs is cheap already, we do not want even more discount
        let is_cdr = matches!(row.region, "CDR1" | "CDR2" | "CDR3");
        let homopoly_discount = if !is_cdr {
            NT_MAX_INDEL_DISCOUNT_IN_HOMOPOLYMER_HOTSPOTS * row.homopolymer_run_freq
        } else {
            0.
        };

        let nt_insertion_penalty = ((protein.gap_penalty * NT_BASE_GAP_PENALTY_MULTIPLIER)
            .min(NT_INDEL_PENALTY_CAP)
            + homopoly_discount)
            .min(NT_INDEL_PENALTY_CAP_AFTER_DISCOUNT);
        let nt_deletion_penalty = ((protein.insertion_penalty
            * NT_BASE_INSERTION_PENALTY_MULTIPLIER)
            .min(NT_INDEL_PENALTY_CAP)
            + homopoly_discount)
            .min(NT_INDEL_PENALTY_CAP_AFTER_DISCOUNT);

        Self {
            position: protein.position,
            scores: protein.scores,
            gap_penalty: protein.gap_penalty,
            insertion_penalty: protein.insertion_penalty,
            max_score: protein.max_score,
            counts_for_confidence: protein.counts_for_confidence,
            nt_deletion_penalty,
            nt_insertion_penalty,
        }
    }
}

impl ScoringMatrix {
    /// The built-in scoring matrix for a chain type: protein mode's, with the frameshift penalties
    /// of the consensus it was built from
    pub fn load(chain: Chain) -> Self {
        let rows = consensus_rows(consensus_csv(chain));
        let positions = ProteinScoringMatrix::load(chain)
            .positions
            .into_iter()
            .map(|protein| {
                let row = rows
                    .iter()
                    .find(|row| row.position == protein.position)
                    .expect("the built-in consensus has every position of the built-in matrix");
                PositionScores::new(protein, row)
            })
            .collect();
        Self {
            positions,
            nt_frameshift_confidence_penalty_percentage:
                NT_FRAMESHIFT_CONFIDENCE_PENALTY_PERCENTAGE,
            nt_imputation_bonus_on_homopoly_run: NT_IMPUTATION_BONUS_ON_HOMOPOLY_RUN,
        }
    }
}

/// What a frameshift repair needs from a position of the consensus, besides protein mode's scores
struct ConsensusRow {
    /// IMGT position number
    position: u8,
    /// IMGT region (FR1, CDR1, ..., FR4)
    region: &'static str,
    /// Fraction of V-J germline combinations whose codon here touches a run of 4 or more
    /// identical bases; 0 when below 0.1
    homopolymer_run_freq: f32,
}

/// The consensus CSV `build.rs` builds the protein matrix of `chain` from
fn consensus_csv(chain: Chain) -> &'static str {
    match chain {
        Chain::IGH => include_str!(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/resources/consensus/IGH.csv"
        )),
        Chain::IGK => include_str!(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/resources/consensus/IGK.csv"
        )),
        Chain::IGL => include_str!(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/resources/consensus/IGL.csv"
        )),
        Chain::TRA => include_str!(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/resources/consensus/TRA.csv"
        )),
        Chain::TRB => include_str!(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/resources/consensus/TRB.csv"
        )),
        Chain::TRG => include_str!(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/resources/consensus/TRG.csv"
        )),
        Chain::TRD => include_str!(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/resources/consensus/TRD.csv"
        )),
    }
}

/// The rows of a consensus CSV, read as `build.rs` reads them
fn consensus_rows(csv: &'static str) -> Vec<ConsensusRow> {
    csv.lines()
        // Skip header
        .skip(1)
        .filter_map(|line| {
            let parts: Vec<&str> = line.split(',').collect();
            if parts.len() < 6 {
                return None;
            }
            Some(ConsensusRow {
                position: parts[0].parse().ok()?,
                region: parts[4],
                homopolymer_run_freq: parts[5].parse().unwrap_or(0.),
            })
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::types::ALL_CHAINS;

    // Every chain's matrix is protein mode's, position for position, and no indel of a base costs
    // less than the cap after the homopolymer discount
    #[test]
    fn test_load_all_matrices() {
        for &chain in ALL_CHAINS {
            let protein = ProteinScoringMatrix::load(chain);
            let matrix = ScoringMatrix::load(chain);
            assert_eq!(matrix.positions.len(), protein.positions.len(), "{chain}");
            for (nt, aa) in matrix.positions.iter().zip(&protein.positions) {
                assert_eq!(
                    (nt.position, nt.scores, nt.gap_penalty, nt.insertion_penalty),
                    (aa.position, aa.scores, aa.gap_penalty, aa.insertion_penalty)
                );
                assert_eq!(
                    (nt.max_score, nt.counts_for_confidence),
                    (aa.max_score, aa.counts_for_confidence)
                );
                for penalty in [nt.nt_deletion_penalty, nt.nt_insertion_penalty] {
                    assert!(
                        penalty <= NT_INDEL_PENALTY_CAP_AFTER_DISCOUNT,
                        "{chain} {}: {penalty}",
                        nt.position
                    );
                }
            }
        }
    }

    // IGH 118 has a homopolymer run in every germline (TGGGGC), so a base indel there costs only
    // the cap after the discount. IGK 114 has runs in 10% of germlines, but it's in CDR3, which
    // gets no discount, and IGH 1 has none: both cost at least the full cap.
    #[test]
    fn homopolymer_hotspots_outside_cdrs_are_discounted() {
        let at = |chain, position| {
            ScoringMatrix::load(chain)
                .positions
                .into_iter()
                .find(|p| p.position == position)
                .unwrap()
        };
        let hotspot = at(Chain::IGH, 118);
        assert_eq!(
            (hotspot.nt_deletion_penalty, hotspot.nt_insertion_penalty),
            (
                NT_INDEL_PENALTY_CAP_AFTER_DISCOUNT,
                NT_INDEL_PENALTY_CAP_AFTER_DISCOUNT
            )
        );
        for (chain, position) in [(Chain::IGK, 114), (Chain::IGH, 1)] {
            let p = at(chain, position);
            assert!(
                p.nt_deletion_penalty <= NT_INDEL_PENALTY_CAP,
                "{chain} {position}"
            );
            assert!(
                p.nt_insertion_penalty <= NT_INDEL_PENALTY_CAP,
                "{chain} {position}"
            );
        }
    }
}
