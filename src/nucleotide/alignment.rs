//! Alignment of nucleotide reads: semi-global Needleman-Wunsch over the bases, against protein
//! mode's consensus positions, translating codons on the fly. Matches of 1, 2, 4 or 5 bases repair
//! frameshifts.
use std::{ops::Range, vec};

use super::annotator::translate_codon;
use super::scoring::PositionScores;
use crate::alignment::AlignedPosition;
use crate::nucleotide::scoring::ScoringMatrix;

enum CodonType {
    Nt3,
    Nt1,
    Nt2,
    Nt4,
    Nt5,
}

/// Direction in the alignment traceback matrix
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[repr(u8)]
enum Direction {
    Match = 0,
    GapInQuery = 1,
    GapInConsensus = 2,
    MatchPartial2nt = 3,
    MatchPartial4nt = 4,
    MatchPartial1nt = 5,
    MatchPartial5nt = 6,
}

impl Direction {
    #[inline(always)]
    fn as_u8(self) -> u8 {
        self as u8
    }

    #[inline(always)]
    fn from_u8(v: u8) -> Self {
        match v {
            0 => Direction::Match,
            1 => Direction::GapInQuery,
            2 => Direction::GapInConsensus,
            3 => Direction::MatchPartial2nt,
            4 => Direction::MatchPartial4nt,
            5 => Direction::MatchPartial1nt,
            6 => Direction::MatchPartial5nt,
            _ => panic!("Should never happen"),
        }
    }
}

/// Result of aligning a nucleotide query to a consensus
#[derive(Debug, Clone)]
pub struct Alignment {
    /// Alignment score
    pub score: f32,
    /// Aligned positions, one per codon from `query_start` through `query_end`; the bases around
    /// the domain have none
    pub positions: Vec<AlignedPosition>,
    /// First aligned consensus position (IMGT position number)
    pub cons_start: u8,
    /// Last aligned consensus position (IMGT position number)
    pub cons_end: u8,
    /// Sum of scores at confidence-relevant positions (occupancy > 0.9)
    pub confidence_score: f32,
    /// Sum of max possible scores at confidence-relevant positions
    pub max_confidence_score: f32,
    /// 0-based index of the first base of the domain in the query (0 when no prefix)
    pub query_start: usize,
    /// 0-based index of the last base of the domain in the query (query.len()-1 when no suffix)
    pub query_end: usize,
    /// The bases of each position's codon in the query
    pub codon_spans: Vec<Range<usize>>,
    /// Each position's amino acid
    pub translated: String,
}

/// Reusable buffer for alignment DP matrix to avoid repeated allocation
pub struct AlignBuffer {
    dp_scores: Vec<f32>,
    dp_traceback: Vec<u8>,
}

impl Default for AlignBuffer {
    fn default() -> Self {
        Self::new()
    }
}

impl AlignBuffer {
    pub fn new() -> Self {
        Self {
            dp_scores: Vec::new(),
            dp_traceback: Vec::new(),
        }
    }

    fn ensure_capacity(&mut self, total: usize) {
        if self.dp_scores.len() < total {
            // Exactly `total`, so the memory held is what the longest query needed. The old contents
            // aren't copied: `align` writes every cell before reading it.
            self.dp_scores = vec![0.0; total];
            self.dp_traceback = vec![0; total];
        }
    }

    /// Free the matrices if they take more than `cells` cells
    pub(crate) fn release_above(&mut self, cells: usize) {
        if self.dp_scores.capacity() > cells {
            *self = Self::new();
        }
    }
}

/// Marks if a nucleotide is part of homopoly stretch.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum HomopolyRun {
    None,
    TwoOrMore,
    ThreeOrMore,
    FourOrMore,
}

impl HomopolyRun {
    fn is_four_or_more_run(self) -> bool {
        matches!(self, HomopolyRun::FourOrMore)
    }
    fn is_three_or_more_run(self) -> bool {
        matches!(self, HomopolyRun::ThreeOrMore | HomopolyRun::FourOrMore)
    }
    fn is_two_or_more_run(self) -> bool {
        !matches!(self, HomopolyRun::None)
    }
}

/// Builds a mask over the query sequence marking nucleotide that are part of a homopoly run.
fn build_homopoly_mask(query: &str) -> Vec<HomopolyRun> {
    let query_len = query.len();
    if query_len == 0 {
        return vec![HomopolyRun::None; 0];
    }
    let mut in_homopoly_run: Vec<HomopolyRun> = vec![HomopolyRun::None; query_len];

    let mut mark_run = |start: usize, end: usize| {
        let kind = match end - start {
            n if n >= 4 => HomopolyRun::FourOrMore,
            3 => HomopolyRun::ThreeOrMore,
            2 => HomopolyRun::TwoOrMore,
            _ => HomopolyRun::None,
        };
        if kind != HomopolyRun::None {
            in_homopoly_run[start..end].fill(kind);
        }
    };

    let mut index_start = 0;
    let mut last_base: char = query.as_bytes()[0] as char;
    for (i, base) in query.chars().enumerate().skip(1) {
        if base != last_base {
            mark_run(index_start, i);
            index_start = i;
        }

        last_base = base;
    }

    mark_run(index_start, query_len);
    in_homopoly_run
}

/// Tries to infer missing nt based on homopoly mask.
/// Returns unknown residue X if it cannot infer it.
fn translate_quasicodon_1nt(
    query_bytes: &[u8],
    codon_start: usize,
    homopoly_run_mask: &[HomopolyRun],
) -> u8 {
    let nt = query_bytes[codon_start];
    let run = homopoly_run_mask[codon_start];
    if run.is_two_or_more_run() {
        return translate_codon(&[nt, nt, nt]);
    }
    b'X'
}

/// Tries to infer missing nt based on homopoly mask.
/// Returns unknown residue X if it cannot infer it.
fn translate_quasicodon_2nt(
    query_bytes: &[u8],
    codon_start: usize,
    homopoly_run_mask: &[HomopolyRun],
) -> u8 {
    let first = query_bytes[codon_start];
    let second = query_bytes[codon_start + 1];
    let first_run = homopoly_run_mask[codon_start];
    let second_run = homopoly_run_mask[codon_start + 1];
    // Both are in homopoly run
    if first_run.is_three_or_more_run() && second_run.is_three_or_more_run() {
        // We can only infer nt if both of the nts are in the same run
        if first == second {
            return translate_codon(&[first, second, second]);
        }
    } else if first_run.is_three_or_more_run() {
        return translate_codon(&[first, first, second]);
    } else if second_run.is_three_or_more_run() {
        return translate_codon(&[first, second, second]);
    }
    b'X'
}

/// The residue every candidate translates to, or unknown residue X when they disagree or there are
/// none
fn unique_residue(mut residues: impl Iterator<Item = u8>) -> u8 {
    let Some(first) = residues.next() else {
        return b'X';
    };
    if residues.all(|residue| residue == first) {
        first
    } else {
        b'X'
    }
}

/// The codon left from `bases` after removing the bases at the  indices in `removed`
fn codon_without_nts(bases: &[u8], removed_idx: &[usize]) -> [u8; 3] {
    let mut kept = bases
        .iter()
        .enumerate()
        .filter(|(i, _)| !removed_idx.contains(i))
        .map(|(_, &base)| base);
    // An iterator can't be collected into an array on stable Rust, so fill the array from it instead
    std::array::from_fn(|_| kept.next().expect("removing the nts leaves 3 bases"))
}

/// Tries to infer codon by deleting a nt in homopoly run.
///
/// It builds every possible translation of resulting codon.
/// Returns unknown residue X if it cannot infer it.
fn translate_quasicodon_4nt(
    query_bytes: &[u8],
    codon_start: usize,
    homopoly_run_mask: &[HomopolyRun],
) -> u8 {
    let bases = &query_bytes[codon_start..codon_start + 4];
    let runs = &homopoly_run_mask[codon_start..codon_start + 4];
    let residues = (0..4)
        .filter(|&i| runs[i].is_four_or_more_run())
        .map(|i| translate_codon(&codon_without_nts(bases, &[i])));
    unique_residue(residues)
}

/// Tries to infer codon by deleting two nts in homopoly run.
///
/// It builds every possible translation of resulting codon.
/// Returns unknown residue X if it cannot infer it.
fn translate_quasicodon_5nt(
    query_bytes: &[u8],
    codon_start: usize,
    homopoly_run_mask: &[HomopolyRun],
) -> u8 {
    let bases = &query_bytes[codon_start..codon_start + 5];
    let runs = &homopoly_run_mask[codon_start..codon_start + 5];
    let residues = (0..5)
        .flat_map(|i| (i + 1..5).map(move |j| (i, j))) // Creates every possible pair of nucleotides to consider removing
        .filter(|&(i, j)| runs[i].is_four_or_more_run() && runs[j].is_four_or_more_run()) // Makes sure each of the candidates are part of homopoly run
        .map(|(i, j)| translate_codon(&codon_without_nts(bases, &[i, j])));
    unique_residue(residues)
}

/// The best scoring direction offered so far
struct BestDirection {
    score: f32,
    direction: Direction,
}

impl BestDirection {
    #[inline(always)]
    fn new() -> Self {
        Self {
            score: f32::NEG_INFINITY,
            direction: Direction::Match,
        }
    }

    #[inline(always)]
    fn keep_if_best(&mut self, score: f32, direction: Direction) {
        if score > self.score {
            self.score = score;
            self.direction = direction;
        }
    }

    #[inline(always)]
    fn best(&self) -> (f32, Direction) {
        (self.score, self.direction)
    }
}

/// Performs semi-global Needleman-Wunsch alignment of a query nucleotide sequence
/// against position-specific scoring matrices derived from consensus sequences.
/// Nucleotides translated on the fly.
///
/// Leading/trailing gaps in the consensus and query are free (semi-global).
/// Returns the optimal [`Alignment`] with scored positions.
///
/// # Panics
///
/// If `query` has fewer than 2 bases. A query too short for a codon isn't checked for, to keep
/// the check out of every alignment; [`crate::nucleotide::Annotator`] only aligns reads of 90 bases
/// or more.
pub fn align(
    query: &str,
    repair_frameshifts: bool,
    matrix: &ScoringMatrix,
    align_buffer: Option<&mut AlignBuffer>,
) -> Alignment {
    if repair_frameshifts {
        align_internal::<5>(query, matrix, align_buffer)
    } else {
        align_internal::<1>(query, matrix, align_buffer)
    }
}

fn align_internal<const CODONS: usize>(
    query: &str,
    matrix: &ScoringMatrix,
    align_buffer: Option<&mut AlignBuffer>,
) -> Alignment {
    let positions: &[PositionScores] = matrix.positions.as_slice();
    let query_bytes = query.as_bytes();
    let query_len = query_bytes.len();
    let cons_len = positions.len();
    let stride = cons_len + 1;

    // Use provided buffer or allocate a local one
    let mut local_buf;
    let buf = match align_buffer {
        Some(buf) => buf,
        None => {
            local_buf = AlignBuffer::new();
            &mut local_buf
        }
    };

    // Reuse buffer, growing only if needed
    let total = (query_len + 1) * stride;
    buf.ensure_capacity(total);
    let dp_scores = &mut buf.dp_scores[..total];
    let dp_traceback = &mut buf.dp_traceback[..total];

    // Initialize first, second and third row: all zeros for scores, gaps in query are free (semi-global)
    dp_scores[0] = 0.0;
    dp_traceback[0] = Direction::Match.as_u8();
    for j in 1..stride {
        dp_scores[j] = 0.0;
        dp_traceback[j] = Direction::GapInQuery.as_u8();
        dp_scores[j + stride] = 0.0;
        dp_traceback[j + stride] = Direction::GapInQuery.as_u8();
        dp_scores[j + stride * 2] = 0.0;
        dp_traceback[j + stride * 2] = Direction::GapInQuery.as_u8();
    }

    // Initialize first column: gaps in consensus are free (semi-global)
    for i in 1..=query_len {
        dp_scores[i * stride] = 0.0;
        dp_traceback[i * stride] = Direction::GapInConsensus.as_u8();
    }

    let homopoly_run_mask_opt: Option<Vec<HomopolyRun>> = if CODONS == 5 {
        Some(build_homopoly_mask(query))
    } else {
        None
    };

    // Track per-row maximum score and its column index during the fill.
    // This enables true semi-global alignment with free end gaps on all four ends:
    // - Free leading query/consensus gaps: via first row/column = 0 initialization
    // - Free trailing consensus gaps: by picking best j per row (not forcing j = cons_len)
    // - Free trailing query gaps: by picking the row i with the highest per-row max score
    //   (if trailing query residues degrade the score, best_i < query_len)
    let mut row_max_score = vec![f32::NEG_INFINITY; query_len + 1];
    let mut row_best_column = vec![0usize; query_len + 1];

    // Caching for translated codons
    const NUL: u8 = b'\0';
    let mut codon_cache = Vec::<[u8; CODONS]>::with_capacity(query_len + 1);
    codon_cache.extend([[NUL; CODONS], [NUL; CODONS], [NUL; CODONS]]);

    // Fill DP matrix
    for row in 3..=query_len {
        let aa_3nt = translate_codon(&query_bytes[row - 3..row]);
        if CODONS == 5 {
            let homopoly_run_mask = homopoly_run_mask_opt.as_ref().unwrap();
            let mut entry = [aa_3nt; CODONS];
            entry[CodonType::Nt1 as usize] = if row > 3 {
                translate_quasicodon_1nt(query_bytes, row - 1, homopoly_run_mask)
            } else {
                NUL
            };
            entry[CodonType::Nt2 as usize] = if row >= 5 {
                translate_quasicodon_2nt(query_bytes, row - 2, homopoly_run_mask)
            } else {
                NUL
            };
            entry[CodonType::Nt3 as usize] = aa_3nt;
            entry[CodonType::Nt4 as usize] = if row >= 7 {
                translate_quasicodon_4nt(query_bytes, row - 4, homopoly_run_mask)
            } else {
                NUL
            };
            entry[CodonType::Nt5 as usize] = if row >= 8 {
                translate_quasicodon_5nt(query_bytes, row - 5, homopoly_run_mask)
            } else {
                NUL
            };
            codon_cache.push(entry);
        } else {
            codon_cache.push([aa_3nt; CODONS]);
        }
        let codons = codon_cache[row];

        // Each row the cells need, sliced once to exactly `stride` cells, so the column loop indexes
        // short slices instead of the whole matrix.
        //
        // The cells read earlier rows while writing the current one, all in `dp_scores`. Rust
        // doesn't allow shared borrows (the earlier rows) alongside a mutable borrow (the current
        // row) of the same buffer, so split it at the current row: `before` holds rows
        // 0..row and is only read, `rest` starts at the current row and is only written. Knowing
        // the two can't overlap also lets the compiler keep earlier rows' values in registers
        // rather than reload them after every write.
        let curr_row = row * stride;
        let (before, rest) = dp_scores.split_at_mut(curr_row);
        let row_current = &mut rest[..stride];
        let traceback: &mut [u8] = &mut dp_traceback[curr_row..curr_row + stride];
        // Scores of the row `k` bases back. Before row k it gives row 0 instead, which is never
        // read: a partial match isn't offered until its whole quasicodon fits (its codon cache
        // entry is NUL).
        let row_back = |k: usize| {
            let start = row.saturating_sub(k) * stride;
            &before[start..start + stride]
        };
        let row_1nt_back = row_back(1);
        let row_2nt_back = row_back(2);
        let row_3nt_back = row_back(3);
        let row_4nt_back = row_back(4);
        let row_5nt_back = row_back(5);

        let mut row_max = f32::NEG_INFINITY;
        let mut row_best = 0;

        for column in 1..=cons_len {
            let mut best_direction = BestDirection::new();
            let cons_pos = &positions[column - 1];

            // 3nt match
            let aa = codons[CodonType::Nt3 as usize];
            best_direction.keep_if_best(
                row_3nt_back[column - 1] + cons_pos.score_for(aa),
                Direction::Match,
            );

            // 3nt gap in query
            best_direction.keep_if_best(
                row_current[column - 1] + cons_pos.gap_penalty,
                Direction::GapInQuery,
            );

            // 3nt insertion in query sequence
            best_direction.keep_if_best(
                row_3nt_back[column] + cons_pos.insertion_penalty,
                Direction::GapInConsensus,
            );

            if CODONS == 5 {
                // Partial matches (1, 2, 4 and 5 nt) repair a frameshift, which needs bases on both
                // sides of it, so none may step back onto a free start cell:
                // - `row >= k + 3`: the predecessor row (`row - k`) is not one of rows 0-2. Those
                //   rows are free at every column so that the leading partial codon (0-2 bases)
                //   is skipped at no cost; a partial match from them would instead swallow those
                //   bases as a cheap edge "repair", e.g. CGGG -> R at the IGH 16-17 hotspot.
                // - `column >= 2`: the predecessor column (`column - 1`) is not column 0, which is
                //   free at every row (leading bases skipped before consensus position 1).

                // 1nt partial match
                let aa = codons[CodonType::Nt1 as usize];
                if column >= 2 && aa != NUL {
                    best_direction.keep_if_best(
                        row_1nt_back[column - 1]
                            + (cons_pos.nt_insertion_penalty * 2.)
                            + cons_pos.score_for(aa),
                        Direction::MatchPartial1nt,
                    );
                }

                // 2nt partial match
                let aa = codons[CodonType::Nt2 as usize];
                if column >= 2 && aa != NUL {
                    best_direction.keep_if_best(
                        row_2nt_back[column - 1]
                            + cons_pos.nt_insertion_penalty
                            + cons_pos.score_for(aa),
                        Direction::MatchPartial2nt,
                    );
                }

                // 4nt partial match
                let aa = codons[CodonType::Nt4 as usize];
                if column >= 2 && aa != NUL {
                    let imputed = aa != b'X';
                    let bonus = if imputed {
                        matrix.nt_imputation_bonus_on_homopoly_run
                    } else {
                        0.
                    };

                    best_direction.keep_if_best(
                        row_4nt_back[column - 1]
                            + cons_pos.nt_deletion_penalty
                            + cons_pos.score_for(aa)
                            + bonus,
                        Direction::MatchPartial4nt,
                    );
                }

                // 5nt partial match
                let aa = codons[CodonType::Nt5 as usize];
                if column >= 2 && aa != NUL {
                    let imputed = aa != b'X';
                    let bonus = if imputed {
                        matrix.nt_imputation_bonus_on_homopoly_run * 2.
                    } else {
                        0.
                    };

                    best_direction.keep_if_best(
                        row_5nt_back[column - 1]
                            + (cons_pos.nt_deletion_penalty * 2.)
                            + cons_pos.score_for(aa)
                            + bonus,
                        Direction::MatchPartial5nt,
                    );
                }
            }

            let (best_score, best_dir) = best_direction.best();

            row_current[column] = best_score;
            traceback[column] = best_dir.as_u8();

            // Frameshifts at the end of domain do not make sense
            // The alignment cannot end on a frameshift (or begin with)
            // row_best_column is used to find best cell to end alignment
            let partial = matches!(
                best_dir,
                Direction::MatchPartial1nt
                    | Direction::MatchPartial2nt
                    | Direction::MatchPartial4nt
                    | Direction::MatchPartial5nt
            );
            if best_score > row_max && !partial {
                row_max = best_score;
                row_best = column;
            }
        }
        row_max_score[row] = row_max;
        row_best_column[row] = row_best;
    }

    // Default: full or partial query consumption (standard semi-global behavior).
    // Override only if early termination gives meaningfully better score (clips suffix).
    // The threshold prevents clipping valid antibody endings that score slightly negative.
    // Protein mode pins it at 42 with J_MOTIF_BONUS in build.rs: at 35 the bovine ultralong CDR3
    // (4k3e, `test_ultralong_cdr3_is_not_clipped`) is clipped before its FR4, and at 48 the lambda
    // chain in the Python tests numbered as kappa keeps the constant region's VGQPKA as FR4. Lower
    // here, so the alignment drops trailing bases more readily.
    const SUFFIX_CLIP_THRESHOLD: f32 = 38.0;

    // When we are clipping the nt sequence we do not know which of the last 3 nts
    // will have the best score. We consider 3 positions for default end.
    let mut best_row = query_len;
    for row in query_len - 2..query_len {
        if row_max_score[row] > row_max_score[best_row] {
            best_row = row;
        }
    }
    let mut best_column = row_best_column[best_row];
    let default_score = row_max_score[best_row];

    for i in 1..query_len - 2 {
        if row_max_score[i] > default_score + SUFFIX_CLIP_THRESHOLD
            && row_max_score[i] > row_max_score[best_row]
        {
            best_row = i;
            best_column = row_best_column[i];
        }
    }

    let mut best_score = row_max_score[best_row];

    // Drop trailing residues inserted after the last position or matched to an unoccupied one
    // (gap_penalty == 0): a single such residue costs < SUFFIX_CLIP_THRESHOLD and would otherwise
    // be numbered. Take the score from where the walk stops so it matches the kept alignment.
    {
        let (mut i, mut j) = (best_row, best_column);
        while i > 0 && j > 0 {
            let unoccupied = positions[j - 1].gap_penalty == 0.0;
            match Direction::from_u8(dp_traceback[i * stride + j]) {
                Direction::GapInConsensus if j == cons_len => i -= 3,
                Direction::Match if unoccupied => {
                    i -= 3;
                    j -= 1;
                }
                Direction::GapInQuery if unoccupied => j -= 1,
                Direction::MatchPartial2nt if unoccupied => {
                    i -= 2;
                    j -= 1;
                }
                Direction::MatchPartial4nt if unoccupied => {
                    i -= 4;
                    j -= 1;
                }
                Direction::MatchPartial1nt if unoccupied => {
                    i -= 1;
                    j -= 1;
                }
                Direction::MatchPartial5nt if unoccupied => {
                    i -= 5;
                    j -= 1;
                }
                _ => break,
            }
        }
        if i != best_row {
            best_row = i;
            best_column = j;
            best_score = dp_scores[i * stride + j];
        }
    }

    build_traceback(
        dp_traceback,
        query_bytes,
        matrix,
        best_row,
        best_column,
        best_score,
        codon_cache,
    )
}

/// The alignment of `score` that ends at row `traceback_end_row` and column `cons_end` of the DP
/// matrix, traced back from there
fn build_traceback<const CODONS: usize>(
    dp_traceback: &[u8],
    query_bytes: &[u8],
    matrix: &ScoringMatrix,
    traceback_end_row: usize,
    cons_end: usize,
    score: f32,
    codon_cache: Vec<[u8; CODONS]>,
) -> Alignment {
    let positions: &[PositionScores] = matrix.positions.as_slice();
    let stride = positions.len() + 1;
    let query_len = query_bytes.len();
    let mut aligned_positions: Vec<AlignedPosition> = Vec::with_capacity(query_len / 3 + 1);
    let mut codon_spans: Vec<Range<usize>> = Vec::with_capacity(query_len / 3 + 1);
    let mut translated: Vec<u8> = Vec::with_capacity(query_len / 3 + 1);

    let mut confidence_score = 0.0f32;
    let mut max_confidence_score = 0.0f32;
    let mut nt_indels_count: u32 = 0;

    // Tracked during backward traversal: first Aligned seen = cons_end, last = cons_start
    let mut cons_start: u8 = 1;
    let mut cons_end_pos: u8 = 128;
    let mut found_aligned = false;

    let mut row = traceback_end_row;
    let mut column = cons_end;

    while row >= 3 && column > 0 {
        match Direction::from_u8(dp_traceback[row * stride + column]) {
            Direction::Match => {
                let pos = &positions[column - 1];
                aligned_positions.push(AlignedPosition::Aligned(pos.position));
                let codon_span = row - 3..row;
                let aa = codon_cache[row][CodonType::Nt3 as usize];
                codon_spans.push(codon_span);
                translated.push(aa);

                if pos.counts_for_confidence {
                    confidence_score += pos.score_for(aa);
                    max_confidence_score += pos.max_score;
                }

                // Going backwards: first Aligned = cons_end, every Aligned updates cons_start
                if !found_aligned {
                    cons_end_pos = pos.position;
                    found_aligned = true;
                }
                cons_start = pos.position;

                row -= 3;
                column -= 1;
            }

            Direction::GapInQuery => {
                let pos = &positions[column - 1];

                if pos.counts_for_confidence {
                    confidence_score += pos.gap_penalty;
                    max_confidence_score += pos.max_score;
                }

                // No query residue consumed — do not push to aligned_positions
                column -= 1;
            }

            Direction::GapInConsensus => {
                aligned_positions.push(AlignedPosition::Insertion());

                let codon_span = row - 3..row;
                let aa = translate_codon(&query_bytes[codon_span.clone()]);
                codon_spans.push(codon_span);
                translated.push(aa);

                row -= 3;
            }
            Direction::MatchPartial2nt => {
                let pos: &PositionScores = &positions[column - 1];
                aligned_positions.push(AlignedPosition::Aligned(pos.position));
                let codon_span = row - 2..row;
                let aa = codon_cache[row][CodonType::Nt2 as usize];
                codon_spans.push(codon_span);
                translated.push(aa);

                if pos.counts_for_confidence {
                    confidence_score += pos.score_for(aa);
                    max_confidence_score += pos.max_score;
                }
                nt_indels_count += 1;

                // Going backwards: first Aligned = cons_end, every Aligned updates cons_start
                if !found_aligned {
                    cons_end_pos = pos.position;
                    found_aligned = true;
                }
                cons_start = pos.position;

                row -= 2;
                column -= 1;
            }
            Direction::MatchPartial4nt => {
                let pos: &PositionScores = &positions[column - 1];
                aligned_positions.push(AlignedPosition::Aligned(pos.position));
                let codon_span = row - 4..row;
                let aa = codon_cache[row][CodonType::Nt4 as usize];
                codon_spans.push(codon_span);
                translated.push(aa);

                if pos.counts_for_confidence {
                    confidence_score += pos.score_for(aa);
                    max_confidence_score += pos.max_score;
                }
                nt_indels_count += 1;

                // Going backwards: first Aligned = cons_end, every Aligned updates cons_start
                if !found_aligned {
                    cons_end_pos = pos.position;
                    found_aligned = true;
                }
                cons_start = pos.position;

                row -= 4;
                column -= 1;
            }
            Direction::MatchPartial1nt => {
                let pos: &PositionScores = &positions[column - 1];
                aligned_positions.push(AlignedPosition::Aligned(pos.position));
                let codon_span = row - 1..row;
                let aa = codon_cache[row][CodonType::Nt1 as usize];
                codon_spans.push(codon_span);
                translated.push(aa);

                if pos.counts_for_confidence {
                    confidence_score += pos.score_for(aa);
                    max_confidence_score += pos.max_score;
                }
                nt_indels_count += 2;

                // Going backwards: first Aligned = cons_end, every Aligned updates cons_start
                if !found_aligned {
                    cons_end_pos = pos.position;
                    found_aligned = true;
                }
                cons_start = pos.position;

                row -= 1;
                column -= 1;
            }
            Direction::MatchPartial5nt => {
                let pos: &PositionScores = &positions[column - 1];
                aligned_positions.push(AlignedPosition::Aligned(pos.position));
                let codon_span = row - 5..row;
                let aa = codon_cache[row][CodonType::Nt5 as usize];
                codon_spans.push(codon_span);
                translated.push(aa);

                if pos.counts_for_confidence {
                    confidence_score += pos.score_for(aa);
                    max_confidence_score += pos.max_score;
                }
                nt_indels_count += 2;

                // Going backwards: first Aligned = cons_end, every Aligned updates cons_start
                if !found_aligned {
                    cons_end_pos = pos.position;
                    found_aligned = true;
                }
                cons_start = pos.position;

                row -= 5;
                column -= 1;
            }
        }
    }

    let query_start = row;

    aligned_positions.reverse();
    codon_spans.reverse();
    translated.reverse();

    if nt_indels_count > 0 {
        let lost_confidence =
            (matrix.nt_frameshift_confidence_penalty_percentage * nt_indels_count as f32 / 100.)
                * max_confidence_score;
        confidence_score -= lost_confidence;
    }

    let query_end = traceback_end_row.saturating_sub(1);
    Alignment {
        score,
        positions: aligned_positions,
        cons_start,
        cons_end: cons_end_pos,
        confidence_score,
        max_confidence_score,
        query_start,
        query_end,
        codon_spans,
        translated: translated.into_iter().map(char::from).collect(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A consensus position that scores `aa` at 10 and every other residue at -5. Its NT penalties
    /// are the hotspot ones if `in_homopolymer_hotspot`.
    fn nt_test_position(position: u8, aa: u8, in_homopolymer_hotspot: bool) -> PositionScores {
        /// The amino acid gap and insertion penalty of every test position: the cost of skipping or
        /// inserting a whole codon
        const NT_TEST_CODON_GAP_PENALTY: f32 = -10.0;
        /// The cost of a two-base codon. Three of them cost more than skipping a codon, so a frame is
        /// only repaired where a base was lost, not to dodge a mismatch.
        const NT_TEST_INSERTION_PENALTY: f32 = -4.0;
        /// The cost of a two-base codon where a homopolymer run is expected: slightly less, so the
        /// repair lands there when several splits translate the same
        const NT_TEST_HOTSPOT_INSERTION_PENALTY: f32 = -3.5;
        let mut scores = [-5.0f32; 26];
        scores[(aa - b'A') as usize] = 10.0;
        let nt_penalty = if in_homopolymer_hotspot {
            NT_TEST_HOTSPOT_INSERTION_PENALTY
        } else {
            NT_TEST_INSERTION_PENALTY
        };
        PositionScores {
            position,
            scores,
            gap_penalty: NT_TEST_CODON_GAP_PENALTY,
            insertion_penalty: NT_TEST_CODON_GAP_PENALTY,
            max_score: 10.0,
            counts_for_confidence: true,
            nt_deletion_penalty: nt_penalty,
            nt_insertion_penalty: nt_penalty,
        }
    }

    /// A matrix with one consensus position per residue of `consensus`, at IMGT positions 1, 2, ...
    /// The positions in `homopolymer_hotspots` get the lower NT penalties of a homopolymer hotspot.
    fn nt_test_matrix(consensus: &[u8], homopolymer_hotspots: &[u8]) -> ScoringMatrix {
        /// The bonus per base for an imputed residue. Smaller than the hotspot's 0.5 off the
        /// penalty, as in production (scoring.rs) the bonus is smaller than a hotspot's discount
        /// (20 times its run frequency), so an imputing split elsewhere doesn't outscore the
        /// hotspot.
        const NT_TEST_IMPUTATION_BONUS: f32 = 0.25;
        /// The share of the maximum confidence score lost to a repaired frameshift
        const NT_TEST_FRAMESHIFT_CONFIDENCE_PENALTY: f32 = 0.01;

        ScoringMatrix {
            positions: consensus
                .iter()
                .zip(1u8..)
                .map(|(&aa, pos)| nt_test_position(pos, aa, homopolymer_hotspots.contains(&pos)))
                .collect(),
            nt_frameshift_confidence_penalty_percentage: NT_TEST_FRAMESHIFT_CONFIDENCE_PENALTY,
            nt_imputation_bonus_on_homopoly_run: NT_TEST_IMPUTATION_BONUS,
        }
    }

    #[test]
    fn test_align_nt_codon_spans_and_translation() {
        // Consensus QVQLV at IMGT positions 1..=5
        let matrix = nt_test_matrix(b"QVQLV", &[]);

        // 2 flanking bases, the codons CAG GTG CAG CTG GTG (QVQLV), 1 flanking base
        let query = "GGCAGGTGCAGCTGGTGT";

        let alignment = align(query, true, &matrix, None);

        assert_eq!(alignment.cons_start, 1);
        assert_eq!(alignment.cons_end, 5);
        assert_eq!(alignment.query_start, 2);
        assert_eq!(alignment.query_end, 16);
        assert_eq!(alignment.score, 50.0);

        // Half-open base ranges of each aligned codon in the query
        assert_eq!(
            alignment.codon_spans,
            vec![2..5, 5..8, 8..11, 11..14, 14..17]
        );
        for span in &alignment.codon_spans {
            assert_eq!(span.len(), 3);
        }
        assert_eq!(alignment.translated, "QVQLV");
    }

    // A codon the consensus has no position for (W between QVQ and LV) is an Insertion, and it
    // still has its bases and its residue: positions, codon spans and translation stay one-to-one
    #[test]
    fn test_align_nt_inserted_codon_has_span_and_residue() {
        // Consensus QVQLV at IMGT positions 1..=5
        let matrix = nt_test_matrix(b"QVQLV", &[]);

        // CAG GTG CAG TGG CTG GTG: QVQ, an extra W, LV
        let query = "CAGGTGCAGTGGCTGGTG";

        let alignment = align(query, true, &matrix, None);

        // 5 matches (+50) and one inserted codon (-10)
        assert_eq!(alignment.score, 40.0);
        assert_eq!(
            alignment.positions,
            vec![
                AlignedPosition::Aligned(1),
                AlignedPosition::Aligned(2),
                AlignedPosition::Aligned(3),
                AlignedPosition::Insertion(),
                AlignedPosition::Aligned(4),
                AlignedPosition::Aligned(5),
            ]
        );
        assert_eq!(
            alignment.codon_spans,
            vec![0..3, 3..6, 6..9, 9..12, 12..15, 15..18]
        );
        assert_eq!(alignment.translated, "QVQWLV");
        assert_eq!(alignment.codon_spans.len(), alignment.positions.len());
    }

    /// Aligns `read`, which has one frameshift (a base lost or gained), against `consensus` and
    /// checks that every position is numbered, that exactly one codon is a quasi-codon (not three
    /// bases long), and that it is `quasicodon_span`. `homopolymer_hotspots` are the IMGT
    /// positions where the repair is expected; they get the lower NT penalties of a homopolymer
    /// hotspot.
    fn assert_frameshift_repaired(
        consensus: &[u8],
        homopolymer_hotspots: &[u8],
        read: &str,
        expected_translation: &str,
        quasicodon_span: Range<usize>,
    ) -> Alignment {
        let matrix = nt_test_matrix(consensus, homopolymer_hotspots);
        let alignment = align(read, true, &matrix, None);

        let expected_positions: Vec<AlignedPosition> = (1..=consensus.len() as u8)
            .map(AlignedPosition::Aligned)
            .collect();
        assert_eq!(alignment.positions, expected_positions, "{read}");
        assert_eq!(alignment.translated, expected_translation, "{read}");
        assert_eq!(alignment.codon_spans.len(), consensus.len());

        let quasicodons: Vec<&Range<usize>> = alignment
            .codon_spans
            .iter()
            .filter(|span| span.len() != 3)
            .collect();
        assert_eq!(quasicodons.len(), 1, "{:?}", alignment.codon_spans);
        assert_eq!(quasicodons[0], &quasicodon_span, "quasi-codon");
        // The spans tile the read without gaps or overlaps
        for pair in alignment.codon_spans.windows(2) {
            assert_eq!(pair[0].end, pair[1].start);
        }
        alignment
    }

    // Each test below lost one base, so the read has a two-base codon. In the first three the base
    // came from a run of at least 5, so the read still has a run of at least 3, the minimum for
    // completing a two-base codon: several splits of the read repair it, and the hotspot position
    // picks the one whose two-base codon XY is the case under test. In the last two it didn't, so
    // the codon is X.

    // XY with only X in the run is completed as XXY. True CAG GTG AAA AAC TTC CAG GTG (QVKNFQV)
    // has AAAAA; the read has AAAA at 6..10. AC at 9..11 becomes AAC (Asn).
    #[test]
    fn test_align_nt_deletion_first_base_in_run_completes_xxy() {
        let alignment =
            assert_frameshift_repaired(b"QVKNFQV", &[4], "CAGGTGAAAACTTCCAGGTG", "QVKNFQV", 9..11);
        assert_eq!(
            alignment.codon_spans,
            vec![0..3, 3..6, 6..9, 9..11, 11..14, 14..17, 17..20]
        );
    }

    // XY with only Y in the run is completed as XYY. True CAG GTG AGG GGG TTC CAG GTG (QVRGFQV)
    // has GGGGG; the read has GGGG at 7..11. AG at 6..8 becomes AGG (Arg).
    #[test]
    fn test_align_nt_deletion_second_base_in_run_completes_xyy() {
        let alignment =
            assert_frameshift_repaired(b"QVRGFQV", &[3], "CAGGTGAGGGGTTCCAGGTG", "QVRGFQV", 6..8);
        assert_eq!(
            alignment.codon_spans,
            vec![0..3, 3..6, 6..8, 8..11, 11..14, 14..17, 17..20]
        );
    }

    // XY with both in the same run: XXY and XYY are the same codon. True CAG GTG GGG GGG GTC TTC
    // CAG (QVGGVFQ) has eight Gs; the read has seven at 5..12. GG at 9..11 becomes GGG (Gly).
    #[test]
    fn test_align_nt_deletion_inside_run_completes_xxx() {
        let alignment =
            assert_frameshift_repaired(b"QVGGVFQ", &[4], "CAGGTGGGGGGGTCTTCCAG", "QVGGVFQ", 9..11);
        assert_eq!(
            alignment.codon_spans,
            vec![0..3, 3..6, 6..9, 9..11, 11..14, 14..17, 17..20]
        );
    }

    // XY with X and Y in two different runs: it is not known which run lost the base, so the
    // codon is X. True CAG GTG AAA ACG GGG TTC CAG (QVKTGFQ) lost the C between AAAA and GGGG;
    // the read has AAAAGGGG at 6..14. AG at 9..11 is X.
    #[test]
    fn test_align_nt_deletion_between_two_runs_is_x() {
        let alignment =
            assert_frameshift_repaired(b"QVKTGFQ", &[4], "CAGGTGAAAAGGGGTTCCAG", "QVKXGFQ", 9..11);
        assert_eq!(
            alignment.codon_spans,
            vec![0..3, 3..6, 6..9, 9..11, 11..14, 14..17, 17..20]
        );
    }

    // No run. True CAG GTG ACG TTC CAG GTG ATC (QVTFQVI); the read lost the C of ACG and has no
    // run longer than 2. The frame is repaired at AG (6..8), but the missing base can't be
    // inferred, so that codon is X. There is no run, so there is no hotspot.
    #[test]
    fn test_align_nt_deletion_outside_run_is_x() {
        let alignment =
            assert_frameshift_repaired(b"QVTFQVI", &[], "CAGGTGAGTTCCAGGTGATC", "QVXFQVI", 6..8);
        assert_eq!(
            alignment.codon_spans,
            vec![0..3, 3..6, 6..8, 8..11, 11..14, 14..17, 17..20]
        );
    }

    // Each test below gained one base, so the read has a four-base codon. Only a base in a run of
    // at least 4 may be dropped from it: if every such drop gives the same
    // residue that is the residue, otherwise X. Several splits of the read repair it; the hotspot
    // position picks the one whose four-base codon is the case under test.

    // All four bases in the run. True CAG GTG ACC GGG TTC CAG GTG (QVTGFQV) has GGG; the read
    // gained a G and has GGGG at 9..13. Dropping any G gives GGG (Gly).
    #[test]
    fn test_align_nt_insertion_inside_run_drops_run_base() {
        let alignment = assert_frameshift_repaired(
            b"QVTGFQV",
            &[4],
            "CAGGTGACCGGGGTTCCAGGTG",
            "QVTGFQV",
            9..13,
        );
        assert_eq!(
            alignment.codon_spans,
            vec![0..3, 3..6, 6..9, 9..13, 13..16, 16..19, 19..22]
        );
    }

    // The run ends inside the codon. True CAG GTG ACG GGA TTC CAG GTG (QVTGFQV) has GGG across
    // ACG|GGA; the read gained a G and has GGGG at 8..12. GGGA at 9..13: dropping any of its
    // three Gs gives GGA (Gly), and A is not in the run, so it is never dropped.
    #[test]
    fn test_align_nt_insertion_run_ends_in_codon_drops_run_base() {
        let alignment = assert_frameshift_repaired(
            b"QVTGFQV",
            &[4],
            "CAGGTGACGGGGATTCCAGGTG",
            "QVTGFQV",
            9..13,
        );
        assert_eq!(
            alignment.codon_spans,
            vec![0..3, 3..6, 6..9, 9..13, 13..16, 16..19, 19..22]
        );
    }

    // The run starts inside the codon. True CAG GTG ACC AGG GTC TTC CAG (QVTRVFQ) has GGG across
    // AGG|GTC; the read gained a G and has GGGG at 10..14. AGGG at 9..13: dropping any of its
    // three Gs gives AGG (Arg), and A is not in the run, so it is never dropped.
    #[test]
    fn test_align_nt_insertion_run_starts_in_codon_drops_run_base() {
        let alignment = assert_frameshift_repaired(
            b"QVTRVFQ",
            &[4],
            "CAGGTGACCAGGGGTCTTCCAG",
            "QVTRVFQ",
            9..13,
        );
        assert_eq!(
            alignment.codon_spans,
            vec![0..3, 3..6, 6..9, 9..13, 13..16, 16..19, 19..22]
        );
    }

    // Two runs meet inside the codon: it is not known which run gained the base, so the codon is
    // X. The read has AAAAGGGG at 7..15; AAGG at 9..13 gives AGG (Arg) when an A is dropped and
    // AAG (Lys) when a G is. Checked on the translation, not a whole alignment: there a codon
    // beside the junction can take the extra base within one run (CAAA at 6..10 is Gln whichever
    // A is dropped), an imputed repair that explains the read as well and outscores X.
    #[test]
    fn test_quasicodon_4nt_between_two_runs_is_x() {
        let read = "CAGGTGCAAAAGGGGTACCGTG";
        let mask = build_homopoly_mask(read);
        assert_eq!(translate_quasicodon_4nt(read.as_bytes(), 9, &mask), b'X');
        // Within one run every dropped base gives the same codon, so the residue is imputed
        assert_eq!(translate_quasicodon_4nt(read.as_bytes(), 6, &mask), b'Q');
        assert_eq!(translate_quasicodon_4nt(read.as_bytes(), 11, &mask), b'G');
    }

    // No run. True CAG GTG ACC TTC CAG GTG ATC (QVTFQVI); the read gained a G inside ACC and has
    // no run longer than 2. The frame is repaired at AGCC (6..10), but no base may be dropped, so
    // that codon is X. There is no run, so there is no hotspot.
    #[test]
    fn test_align_nt_insertion_outside_run_is_x() {
        let alignment =
            assert_frameshift_repaired(b"QVTFQVI", &[], "CAGGTGAGCCTTCCAGGTGATC", "QVXFQVI", 6..10);
        assert_eq!(
            alignment.codon_spans,
            vec![0..3, 3..6, 6..10, 10..13, 13..16, 16..19, 19..22]
        );
    }

    // Each test below lost two bases, so the read has a one-base codon. A base in a run of at
    // least 2 is completed as XXX; any other base is X.

    // The base is in the run. True CAG GTG GGG GGG GTC TTC CAG (QVGGVFQ) has eight Gs; the read
    // has six at 5..11. G at 9..10 becomes GGG (Gly).
    #[test]
    fn test_align_nt_two_base_deletion_inside_run_completes_xxx() {
        let alignment =
            assert_frameshift_repaired(b"QVGGVFQ", &[4], "CAGGTGGGGGGTCTTCCAG", "QVGGVFQ", 9..10);
        assert_eq!(
            alignment.codon_spans,
            vec![0..3, 3..6, 6..9, 9..10, 10..13, 13..16, 16..19]
        );
    }

    // The base is in a run of exactly 2. True CAG GTG GGG TTC CAG GTG ATC (QVGFQVI); the read lost
    // two Gs of GGG and has GG at 5..7. G at 6..7 becomes GGG (Gly).
    #[test]
    fn test_align_nt_two_base_deletion_in_run_of_two_completes_xxx() {
        let alignment =
            assert_frameshift_repaired(b"QVGFQVI", &[3], "CAGGTGGTTCCAGGTGATC", "QVGFQVI", 6..7);
        assert_eq!(
            alignment.codon_spans,
            vec![0..3, 3..6, 6..7, 7..10, 10..13, 13..16, 16..19]
        );
    }

    // No run. True CAG GTG ACG TTC CAG GTG ATC (QVTFQVI); the read lost the CG of ACG. The frame
    // is repaired at A (6..7), but the missing bases can't be inferred, so that codon is X.
    #[test]
    fn test_align_nt_two_base_deletion_outside_run_is_x() {
        let alignment =
            assert_frameshift_repaired(b"QVTFQVI", &[], "CAGGTGATTCCAGGTGATC", "QVXFQVI", 6..7);
        assert_eq!(
            alignment.codon_spans,
            vec![0..3, 3..6, 6..7, 7..10, 10..13, 13..16, 16..19]
        );
    }

    // Each test below gained two bases, so the read has a five-base codon. Only bases in a run of
    // at least 4 may be dropped from it: if every drop of two such bases
    // gives the same residue that is the residue, otherwise X.

    // All five bases in the run. True CAG GTG ACC GGG TTC CAG GTG (QVTGFQV) has GGG; the read
    // gained GG and has GGGGG at 9..14. Dropping any two Gs gives GGG (Gly).
    #[test]
    fn test_align_nt_two_base_insertion_inside_run_drops_run_bases() {
        let alignment = assert_frameshift_repaired(
            b"QVTGFQV",
            &[4],
            "CAGGTGACCGGGGGTTCCAGGTG",
            "QVTGFQV",
            9..14,
        );
        assert_eq!(
            alignment.codon_spans,
            vec![0..3, 3..6, 6..9, 9..14, 14..17, 17..20, 20..23]
        );
    }

    // The run ends inside the codon. True CAG GTG ACG GGA TTC CAG GTG (QVTGFQV) has GGG across
    // ACG|GGA; the read gained GG and has GGGGG at 8..13. GGGGA at 9..14: dropping any two of its
    // four Gs gives GGA (Gly), and A is not in the run, so it is never dropped.
    #[test]
    fn test_align_nt_two_base_insertion_run_ends_in_codon_drops_run_bases() {
        let alignment = assert_frameshift_repaired(
            b"QVTGFQV",
            &[4],
            "CAGGTGACGGGGGATTCCAGGTG",
            "QVTGFQV",
            9..14,
        );
        assert_eq!(
            alignment.codon_spans,
            vec![0..3, 3..6, 6..9, 9..14, 14..17, 17..20, 20..23]
        );
    }

    // Two runs meet inside the codon: it is not known which run gained the bases, so the codon is
    // X. The read has AAAAGGGGG at 7..16; AAGGG at 9..14 gives GGG (Gly), AGG (Arg) or AAG (Lys)
    // depending on which two bases are dropped. Checked on the translation, as for one base above.
    #[test]
    fn test_quasicodon_5nt_between_two_runs_is_x() {
        let read = "CAGGTGCAAAAGGGGGTACCGTG";
        let mask = build_homopoly_mask(read);
        assert_eq!(translate_quasicodon_5nt(read.as_bytes(), 9, &mask), b'X');
        // Within one run every dropped pair gives the same codon, so the residue is imputed
        assert_eq!(translate_quasicodon_5nt(read.as_bytes(), 6, &mask), b'Q');
        assert_eq!(translate_quasicodon_5nt(read.as_bytes(), 11, &mask), b'G');
    }

    // No run. True CAG GTG ACC TTC CAG GTG ATC (QVTFQVI); the read gained GT inside ACC and has
    // no run longer than 2. The frame is repaired at AGTCC (6..11), but no base may be dropped,
    // so that codon is X.
    #[test]
    fn test_align_nt_two_base_insertion_outside_run_is_x() {
        let alignment = assert_frameshift_repaired(
            b"QVTFQVI",
            &[],
            "CAGGTGAGTCCTTCCAGGTGATC",
            "QVXFQVI",
            6..11,
        );
        assert_eq!(
            alignment.codon_spans,
            vec![0..3, 3..6, 6..11, 11..14, 14..17, 17..20, 20..23]
        );
    }

    #[test]
    fn test_build_homopoly_mask() {
        use HomopolyRun::{FourOrMore as Four, None as No, ThreeOrMore as Three, TwoOrMore as Two};
        let segments: [(&str, HomopolyRun); 15] = [
            ("AAAA", Four), // run of exactly 4 at the very start
            ("C", No),      // single base between runs
            ("GGG", Three), // exactly 3: short run, not a four-run
            ("T", No),
            ("G", No),
            ("CCCCC", Four),    // longer than the minimum
            ("GGGG", Four),     // run directly after another run, no base between
            ("TT", Two),        // exactly 2: shortest run
            ("ACAC", No),       // alternating, never two alike
            ("GGGGGGGG", Four), // long run
            ("CC", Two),        // two-run directly before a longer run
            ("AAA", Three),     // short run directly before the final run
            ("TTTT", Four),     // run of exactly 4
            ("G", No),
            ("CC", Two), // run of exactly 2 at the very end
        ];

        let query: String = segments.iter().map(|(run, _)| *run).collect();
        let expected: Vec<HomopolyRun> = segments
            .iter()
            .flat_map(|(run, marked)| std::iter::repeat_n(*marked, run.len()))
            .collect();

        assert_eq!(build_homopoly_mask(&query), expected, "{query}");
    }

    // Sequences too short to hold the start and end cases separately
    #[test]
    fn test_build_homopoly_mask_whole_sequence() {
        use HomopolyRun::{FourOrMore, None as No, ThreeOrMore, TwoOrMore};
        assert_eq!(build_homopoly_mask(""), Vec::<HomopolyRun>::new());
        assert_eq!(build_homopoly_mask("A"), vec![No]);
        assert_eq!(build_homopoly_mask("AA"), vec![TwoOrMore; 2]);
        assert_eq!(build_homopoly_mask("AAA"), vec![ThreeOrMore; 3]);
        // The whole sequence is one run: it starts and ends at the sequence's ends
        assert_eq!(build_homopoly_mask("AAAA"), vec![FourOrMore; 4]);
        assert_eq!(build_homopoly_mask("AAAAAA"), vec![FourOrMore; 6]);
    }
}
