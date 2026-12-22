//! Validate immunum's numbering against the reference sets in `fixtures/validation`.
//!
//! Every reference set is a directory with a `domains.tsv`: one row per domain and scheme, with the
//! columns `id`, `chain`, `scheme`, `domain_seq` and `numbering` (one label per residue of
//! `domain_seq`, space-separated, `-` for a residue the reference leaves unnumbered), and optionally
//! `full_seq` and `domain_start` when the domain can also be numbered inside its full chain.
//!
//! ```text
//! cargo run --release --features dev-tools --bin validate -- run       # results per sequence
//! cargo run --release --features dev-tools --bin validate -- summary   # BENCHMARKS.toml
//! cargo run --release --features dev-tools --bin validate -- diff BASE # what changed against BASE
//! cargo run --release --features dev-tools --bin validate -- show imgt3d 1AC6_A_0 --input full
//! ```

mod show;

use chrono::Local;
use clap::{Parser, Subcommand, ValueEnum};
use immunum::{Annotator, Chain, NumberingResult, Position, Scheme};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use std::error::Error;
use std::fmt;
use std::fs;
use std::ops::Range;
use std::path::{Path, PathBuf};
use std::process::ExitCode;

const SETS_DIR: &str = "fixtures/validation";
const BENCHMARKS_FILE: &str = "BENCHMARKS.toml";
const DEFAULT_RESULTS: &str = "target/validation/results.tsv";
const RESULTS_HEADER: &str = "set\tscheme\tinput\tchain\tid\tcorrect\ttotal";
/// The most sequences `diff` lists for each direction; the counts always cover all of them
const MAX_LISTED: usize = 200;

type Res<T> = Result<T, Box<dyn Error>>;

#[derive(Parser)]
#[command(about = "Validate immunum's numbering against the reference sets in fixtures/validation")]
struct Cli {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand)]
enum Command {
    /// Number every reference set and write one row per sequence and input
    Run {
        #[arg(short, long, default_value = DEFAULT_RESULTS)]
        output: PathBuf,
    },
    /// Write the per-chain summary of a run to BENCHMARKS.toml
    Summary {
        #[arg(default_value = DEFAULT_RESULTS)]
        results: PathBuf,
        /// Don't write; exit with 1 if BENCHMARKS.toml doesn't match the run
        #[arg(long)]
        check: bool,
    },
    /// List the sequences numbered better or worse in HEAD than in BASE, as Markdown; exits with 1
    /// if any got worse
    Diff {
        base: PathBuf,
        #[arg(default_value = DEFAULT_RESULTS)]
        head: PathBuf,
    },
    /// Show immunum's numbering of reference sequences next to the reference's: one sequence, or
    /// every sequence it doesn't number exactly
    Show {
        /// Reference set, the directory name in fixtures/validation
        set: String,
        id: Option<String>,
        #[arg(long, default_value = "imgt")]
        scheme: String,
        #[arg(long, value_enum, default_value_t = Input::Domain)]
        input: Input,
        /// Only domains of this chain type, such as H or TRA
        #[arg(long)]
        chain: Option<String>,
    },
}

/// What a domain is numbered from
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, ValueEnum)]
enum Input {
    /// The domain alone
    Domain,
    /// The domain's full chain, with tags and constant domains
    Full,
}

impl fmt::Display for Input {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Input::Domain => "domain",
            Input::Full => "full",
        })
    }
}

/// A domain of a reference set and its reference numbering
struct Domain {
    id: String,
    chain: Chain,
    scheme: Scheme,
    /// The scheme as the reference set names it, which keys the results
    scheme_name: String,
    residues: String,
    numbering: Vec<Option<Position>>,
    /// The full chain and the domain's offset in it
    full: Option<(String, usize)>,
}

impl Domain {
    /// The sequence to number for `input` and where the domain sits in it; `None` when the set has
    /// no full chains
    fn input(&self, input: Input) -> Option<(&str, Range<usize>)> {
        match (input, &self.full) {
            (Input::Domain, _) => Some((&self.residues, 0..self.residues.len())),
            (Input::Full, Some((full, start))) => {
                Some((full, *start..*start + self.residues.len()))
            }
            (Input::Full, None) => None,
        }
    }
}

/// Every reference set in `fixtures/validation`, by name
fn reference_sets() -> Res<Vec<String>> {
    let mut sets: Vec<String> = fs::read_dir(SETS_DIR)?
        .filter_map(|entry| entry.ok())
        .filter(|entry| entry.path().join("domains.tsv").exists())
        .map(|entry| entry.file_name().to_string_lossy().into_owned())
        .collect();
    sets.sort();
    Ok(sets)
}

fn load_set(set: &str) -> Res<Vec<Domain>> {
    let path = Path::new(SETS_DIR).join(set).join("domains.tsv");
    let content = fs::read_to_string(&path).map_err(|e| format!("{}: {e}", path.display()))?;
    let mut lines = content.lines();
    let header: Vec<&str> = lines.next().ok_or("empty file")?.split('\t').collect();
    let column = |name: &str| header.iter().position(|h| *h == name);
    let required = |name: &str| column(name).ok_or_else(|| format!("{set}: no `{name}` column"));
    let (id_col, chain_col, scheme_col) =
        (required("id")?, required("chain")?, required("scheme")?);
    let (seq_col, numbering_col) = (required("domain_seq")?, required("numbering")?);
    let full_cols = column("full_seq").zip(column("domain_start"));

    let mut domains = Vec::new();
    for (row, line) in lines.enumerate() {
        let fields: Vec<&str> = line.split('\t').collect();
        let context = |e: &dyn fmt::Display| format!("{set} row {}: {e}", row + 2);
        if fields.len() != header.len() {
            return Err(context(&format!(
                "{} fields, expected {}",
                fields.len(),
                header.len()
            ))
            .into());
        }
        let numbering = fields[numbering_col]
            .split(' ')
            .map(|label| (label != "-").then(|| label.parse()).transpose())
            .collect::<Result<Vec<Option<Position>>, _>>()
            .map_err(|e| context(&e))?;
        let residues = fields[seq_col].to_string();
        if numbering.len() != residues.len() {
            return Err(context(&"one label per residue expected").into());
        }
        let full = match full_cols {
            Some((seq, start)) => Some((
                fields[seq].to_string(),
                fields[start].parse().map_err(|e| context(&e))?,
            )),
            None => None,
        };
        domains.push(Domain {
            id: fields[id_col].to_string(),
            chain: fields[chain_col].parse().map_err(|e| context(&e))?,
            scheme: fields[scheme_col].parse().map_err(|e| context(&e))?,
            scheme_name: fields[scheme_col].to_string(),
            residues,
            numbering,
            full,
        });
    }
    Ok(domains)
}

/// Annotators by chain and scheme, built on first use. No confidence cut-off: every sequence is
/// scored, however low its confidence.
#[derive(Default)]
struct Annotators(BTreeMap<(String, String), Annotator>);

impl Annotators {
    fn get(&mut self, chain: Chain, scheme: Scheme) -> Res<&Annotator> {
        let key = (chain.to_string(), scheme.to_string());
        if !self.0.contains_key(&key) {
            self.0
                .insert(key.clone(), Annotator::new(&[chain], scheme, Some(0.0))?);
        }
        Ok(&self.0[&key])
    }
}

/// The position immunum gives each residue of `span` in `sequence`, from the domain it finds there
/// that overlaps `span` most (the first one on a tie), with that domain; `None` for a residue it
/// leaves unnumbered.
fn numbering_within(
    annotator: &Annotator,
    sequence: &str,
    span: Range<usize>,
) -> (Vec<Option<Position>>, Option<NumberingResult>) {
    let mut out = vec![None; span.len()];
    let Ok(domains) = annotator.number_domains(sequence) else {
        return (out, None);
    };
    let overlap = |d: &NumberingResult| {
        (d.query_end + 1)
            .min(span.end)
            .saturating_sub(d.query_start.max(span.start))
    };
    // max_by_key keeps the last maximum, so search from the end for the first
    let best = domains
        .into_iter()
        .rev()
        .filter(|d| overlap(d) > 0)
        .max_by_key(|d| overlap(d));
    if let Some(d) = &best {
        for (k, position) in d.positions.iter().enumerate() {
            let q = d.query_start + k;
            if span.contains(&q) {
                out[q - span.start] = Some(*position);
            }
        }
    }
    (out, best)
}

/// Residues the reference numbers, and those numbered as it does
fn score(expected: &[Option<Position>], got: &[Option<Position>]) -> (usize, usize) {
    let total = expected.iter().flatten().count();
    let correct = expected
        .iter()
        .zip(got)
        .filter(|(e, g)| e.is_some() && e == g)
        .count();
    (correct, total)
}

/// One sequence numbered from one input, as `run` writes it
struct Row {
    key: (String, String, String, String, String),
    correct: usize,
    total: usize,
}

impl Row {
    fn perfect(&self) -> bool {
        self.correct == self.total
    }
}

fn run(output: &Path) -> Res<()> {
    let mut annotators = Annotators::default();
    let mut out = String::from(RESULTS_HEADER);
    out.push('\n');
    for set in reference_sets()? {
        for domain in load_set(&set)? {
            let annotator = annotators.get(domain.chain, domain.scheme)?;
            for input in [Input::Domain, Input::Full] {
                let Some((sequence, span)) = domain.input(input) else {
                    continue;
                };
                let (got, _) = numbering_within(annotator, sequence, span);
                let (correct, total) = score(&domain.numbering, &got);
                out.push_str(&format!(
                    "{set}\t{}\t{input}\t{}\t{}\t{correct}\t{total}\n",
                    domain.scheme_name, domain.chain, domain.id
                ));
            }
        }
    }
    if let Some(dir) = output.parent() {
        fs::create_dir_all(dir)?;
    }
    fs::write(output, &out)?;
    let rows = read_results(output)?;
    print_summary(&summarise(&rows), None);
    println!("Wrote {} ({} rows)", output.display(), rows.len());
    Ok(())
}

fn read_results(path: &Path) -> Res<Vec<Row>> {
    let content = fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
    let mut lines = content.lines();
    if lines.next() != Some(RESULTS_HEADER) {
        return Err(format!("{}: not a `validate run` results file", path.display()).into());
    }
    lines
        .map(|line| {
            let f: Vec<&str> = line.split('\t').collect();
            let [set, scheme, input, chain, id, correct, total] = f[..] else {
                return Err(format!("{}: bad row: {line}", path.display()).into());
            };
            Ok(Row {
                key: (
                    set.into(),
                    scheme.into(),
                    input.into(),
                    chain.into(),
                    id.into(),
                ),
                correct: correct.parse()?,
                total: total.parse()?,
            })
        })
        .collect()
}

#[derive(Debug, Serialize, Deserialize, Clone, PartialEq)]
struct ChainEntry {
    total_sequences: usize,
    perfect_sequences: usize,
    perfect_pct: f64,
    overall_accuracy: f64,
}

/// Per set, scheme, input and chain
type Summary = BTreeMap<String, BTreeMap<String, BTreeMap<String, BTreeMap<String, ChainEntry>>>>;

#[derive(Debug, Serialize, Deserialize)]
struct BenchmarkReport {
    last_updated: String,
    #[serde(flatten)]
    sets: Summary,
}

fn summarise(rows: &[Row]) -> Summary {
    // sequences, perfect, residues, correct residues
    let mut counts: BTreeMap<_, [usize; 4]> = BTreeMap::new();
    for row in rows {
        let (set, scheme, input, chain, _) = &row.key;
        let c = counts
            .entry((set.clone(), scheme.clone(), input.clone(), chain.clone()))
            .or_default();
        c[0] += 1;
        c[1] += usize::from(row.perfect());
        c[2] += row.total;
        c[3] += row.correct;
    }
    let round2 = |v: f64| (v * 100.0).round() / 100.0;
    let mut summary = Summary::new();
    for ((set, scheme, input, chain), [n, perfect, residues, correct]) in counts {
        summary
            .entry(set)
            .or_default()
            .entry(scheme)
            .or_default()
            .entry(input)
            .or_default()
            .insert(
                chain,
                ChainEntry {
                    total_sequences: n,
                    perfect_sequences: perfect,
                    perfect_pct: round2(100.0 * perfect as f64 / n as f64),
                    overall_accuracy: round2(100.0 * correct as f64 / residues as f64),
                },
            );
    }
    summary
}

fn print_summary(summary: &Summary, previous: Option<&Summary>) {
    let delta = |new: f64, old: Option<f64>| match old {
        None => "(new)".to_string(),
        Some(old) if (new - old).abs() < 0.005 => String::new(),
        Some(old) => format!("({:+.2})", new - old),
    };
    for (set, schemes) in summary {
        for (scheme, inputs) in schemes {
            for (input, chains) in inputs {
                println!("{set}, {scheme}, {input} input");
                println!(
                    "  {:5}  {:>9}  {:>9}  {:>9}  {:>9}  {:>9}",
                    "Chain", "Sequences", "Perfect", "Δ", "Residues", "Δ"
                );
                for (chain, e) in chains {
                    let old = previous
                        .and_then(|p| p.get(set)?.get(scheme)?.get(input)?.get(chain))
                        .cloned();
                    println!(
                        "  {:5}  {:>9}  {:>8.2}%  {:>9}  {:>8.2}%  {:>9}",
                        chain,
                        e.total_sequences,
                        e.perfect_pct,
                        delta(e.perfect_pct, old.as_ref().map(|o| o.perfect_pct)),
                        e.overall_accuracy,
                        delta(e.overall_accuracy, old.as_ref().map(|o| o.overall_accuracy)),
                    );
                }
                println!();
            }
        }
    }
}

fn summary(results: &Path, check: bool) -> Res<ExitCode> {
    let summary = summarise(&read_results(results)?);
    let previous: Option<BenchmarkReport> = fs::read_to_string(BENCHMARKS_FILE)
        .ok()
        .and_then(|c| toml::from_str(&c).ok());
    print_summary(&summary, previous.as_ref().map(|p| &p.sets));
    if check {
        if previous.as_ref().map(|p| &p.sets) == Some(&summary) {
            println!("{BENCHMARKS_FILE} matches the run");
            return Ok(ExitCode::SUCCESS);
        }
        println!("{BENCHMARKS_FILE} doesn't match the run: update it with `validate summary`");
        return Ok(ExitCode::FAILURE);
    }
    let report = BenchmarkReport {
        last_updated: Local::now().format("%Y-%m-%d").to_string(),
        sets: summary,
    };
    fs::write(BENCHMARKS_FILE, toml::to_string_pretty(&report)?)?;
    println!("Wrote {BENCHMARKS_FILE}");
    Ok(ExitCode::SUCCESS)
}

fn diff(base: &Path, head: &Path) -> Res<ExitCode> {
    let base: BTreeMap<_, _> = read_results(base)?
        .into_iter()
        .map(|r| (r.key.clone(), r))
        .collect();
    let head = read_results(head)?;

    // Per set, scheme, input and chain: better, worse, now perfect, no longer perfect
    let mut groups: BTreeMap<_, [usize; 4]> = BTreeMap::new();
    let (mut better, mut worse) = (Vec::new(), Vec::new());
    let (mut added, mut changed_reference) = (0, 0);
    let mut seen = 0;
    for row in &head {
        let Some(old) = base.get(&row.key) else {
            added += 1;
            continue;
        };
        seen += 1;
        if old.total != row.total {
            changed_reference += 1;
            continue;
        }
        if old.correct == row.correct {
            continue;
        }
        let (set, scheme, input, chain, _) = &row.key;
        let g = groups.entry((set, scheme, input, chain)).or_default();
        if row.correct > old.correct {
            g[0] += 1;
            g[2] += usize::from(row.perfect());
            better.push((old, row));
        } else {
            g[1] += 1;
            g[3] += usize::from(old.perfect());
            worse.push((old, row));
        }
    }
    let removed = base.len() - seen;

    println!("## Validation against the base\n");
    if groups.is_empty() {
        println!("No sequence is numbered differently.\n");
    } else {
        println!("| Set | Scheme | Input | Chain | Better | Worse | Now exact | No longer exact |");
        println!("|---|---|---|---|---:|---:|---:|---:|");
        for ((set, scheme, input, chain), [b, w, p, l]) in &groups {
            println!("| {set} | {scheme} | {input} | {chain} | {b} | {w} | {p} | {l} |");
        }
        println!();
    }
    for (title, rows) in [("Worse", &worse), ("Better", &better)] {
        if rows.is_empty() {
            continue;
        }
        println!("### {title} ({})\n", rows.len());
        println!("| Set | Scheme | Input | Chain | ID | Residues correct |");
        println!("|---|---|---|---|---|---|");
        for (old, new) in rows.iter().take(MAX_LISTED) {
            let (set, scheme, input, chain, id) = &new.key;
            println!(
                "| {set} | {scheme} | {input} | {chain} | {} | {}/{} → {}/{} |",
                id.replace('|', "\\|"),
                old.correct,
                old.total,
                new.correct,
                new.total
            );
        }
        if rows.len() > MAX_LISTED {
            println!("\n{} more not listed.", rows.len() - MAX_LISTED);
        }
        println!();
    }
    if added + removed + changed_reference > 0 {
        println!(
            "Reference changes, not compared: {added} sequences added, {removed} removed, \
             {changed_reference} with a different number of reference residues.\n"
        );
    }
    Ok(if worse.is_empty() {
        ExitCode::SUCCESS
    } else {
        ExitCode::FAILURE
    })
}

fn main() -> ExitCode {
    let cli = Cli::parse();
    let result = match cli.command {
        Command::Run { output } => run(&output).map(|()| ExitCode::SUCCESS),
        Command::Summary { results, check } => summary(&results, check),
        Command::Diff { base, head } => diff(&base, &head),
        Command::Show {
            set,
            id,
            scheme,
            input,
            chain,
        } => show::show(&set, id.as_deref(), &scheme, input, chain.as_deref())
            .map(|()| ExitCode::SUCCESS),
    };
    result.unwrap_or_else(|e| {
        eprintln!("Error: {e}");
        ExitCode::from(2)
    })
}
