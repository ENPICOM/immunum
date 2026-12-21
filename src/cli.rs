//! The `immunum` command-line tool, shared by the native binary and the `immunum` command the
//! Python package installs.

use std::ffi::OsString;
use std::fs::File;
use std::io::{self, BufWriter, IsTerminal, Write};
use std::str::FromStr;

use clap::{Args, Parser, Subcommand};

use crate::io::{NucleotideNumberedRecord, NucleotideSegmentedRecord};
use crate::{
    nucleotide, per_domain, read_input, Annotator, Chain, NumberedRecord, OutputFormat, Record,
    SegmentedRecord, DEFAULT_MIN_CONFIDENCE,
};

#[derive(Parser)]
#[command(name = "immunum", version, about = "Immune receptor sequence numbering")]
struct Cli {
    #[command(subcommand)]
    command: Commands,
}

#[derive(Subcommand)]
enum Commands {
    /// Number sequences using a specified scheme and chain type
    Number(AnnotateArgs),
    /// Split sequences into FR/CDR regions, one row per sequence
    Segment(AnnotateArgs),
}

#[derive(Args)]
struct AnnotateArgs {
    /// Input sequence string, FASTA file path, or "-" for stdin (default)
    input: Option<String>,
    /// Output file path (default: stdout)
    output: Option<String>,
    /// Numbering scheme: imgt (i), kabat (k), chothia (c), martin (m), aho (a)
    #[arg(short, long, default_value = "imgt")]
    scheme: String,
    /// Chain filter: h,k,l,a,b,g,d or groups: ig, tcr, all
    #[arg(short, long, default_value = "ig")]
    chain: String,
    /// Output format: tsv, json, jsonl
    #[arg(short, long, default_value = "tsv")]
    format: String,
    /// Minimum confidence threshold (0.0-1.0). A sequence below it gets an error record with
    /// `error_kind` `low_confidence`.
    #[arg(long, default_value_t = DEFAULT_MIN_CONFIDENCE)]
    min_confidence: f32,
    /// Process every variable domain in each sequence (e.g. both domains of an scFv), one record
    /// per domain with its 0-based `domain` index. A sequence without a domain gets one error record.
    #[arg(long)]
    all_domains: bool,
    /// Read the sequences as nucleotides (DNA or RNA) and number them codon by codon, on both
    /// strands, repairing frameshifts
    #[arg(short, long)]
    nucleotide: bool,
    /// With --nucleotide: read every codon as three bases, without repairing or detecting frameshifts
    #[arg(long, requires = "nucleotide")]
    no_repair: bool,
    /// With --nucleotide: align only the sequence as given, not its reverse complement
    #[arg(long, requires = "nucleotide")]
    forward_only: bool,
}

/// Runs the command line `args`, whose first item is the program name, and returns the exit
/// status: 0 on success, even when some sequences couldn't be numbered (they get error records);
/// 1 for a setup or input error, printed to stderr; 2 for a usage error.
pub fn run<I, T>(args: I) -> i32
where
    I: IntoIterator<Item = T>,
    T: Into<OsString> + Clone,
{
    let cli = match Cli::try_parse_from(args) {
        Ok(cli) => cli,
        Err(e) => {
            // Help goes to stdout with status 0; a usage error to stderr with status 2
            let _ = e.print();
            return e.exit_code();
        }
    };
    let result = match &cli.command {
        Commands::Number(args) => run_number(args),
        Commands::Segment(args) => run_segment(args),
    };
    match result {
        Ok(()) => 0,
        // The reader stopped early, as `immunum number seqs.fasta | head` does: nothing is wrong
        Err(Failure::BrokenPipe) => 0,
        Err(Failure::Message(e)) => {
            eprintln!("error: {}", e);
            1
        }
    }
}

enum Failure {
    Message(String),
    BrokenPipe,
}

impl From<String> for Failure {
    fn from(message: String) -> Self {
        Failure::Message(message)
    }
}

fn write_error(e: io::Error) -> Failure {
    match e.kind() {
        io::ErrorKind::BrokenPipe => Failure::BrokenPipe,
        _ => Failure::Message(format!("write error: {}", e)),
    }
}

// The annotator a command numbers with: protein mode's, or with --nucleotide the nucleotide one
enum AnyAnnotator {
    Protein(Annotator),
    Nucleotide(nucleotide::Annotator),
}

type Output = BufWriter<Box<dyn Write>>;

// What every command needs besides its annotator: the output format, the input records and the
// output
struct Run {
    format: OutputFormat,
    records: Vec<Record>,
    writer: Output,
}

impl Run {
    fn new(args: &AnnotateArgs, command: &str) -> Result<(AnyAnnotator, Self), String> {
        if args.input.is_none() && io::stdin().is_terminal() {
            return Err(format!(
                "no input provided. Usage: immunum {command} <sequence|file.fasta> or pipe via stdin"
            ));
        }

        let chains = args.chain.split(',');
        let min_confidence = Some(args.min_confidence);
        let annotator = if args.nucleotide {
            let chains = Chain::parse_names(chains).map_err(|e| e.to_string())?;
            let scheme = args
                .scheme
                .parse()
                .map_err(|e: crate::Error| e.to_string())?;
            AnyAnnotator::Nucleotide(
                nucleotide::Annotator::new(
                    &chains,
                    scheme,
                    !args.no_repair,
                    !args.forward_only,
                    min_confidence,
                )
                .map_err(|e| e.to_string())?,
            )
        } else {
            AnyAnnotator::Protein(
                Annotator::from_names(chains, &args.scheme, min_confidence)
                    .map_err(|e| e.to_string())?,
            )
        };
        let format = OutputFormat::from_str(&args.format)?;
        let records = read_input(args.input.as_deref())?;
        let writer: Output = match &args.output {
            Some(path) => {
                let file =
                    File::create(path).map_err(|e| format!("cannot create '{}': {}", path, e))?;
                BufWriter::new(Box::new(file))
            }
            None => BufWriter::new(Box::new(io::stdout().lock())),
        };
        Ok((
            annotator,
            Self {
                format,
                records,
                writer,
            },
        ))
    }

    // Writes the records `annotate` makes of each input record with `write`, then the format's
    // footer, and warns about the input records that got an error record
    fn write_all<T>(
        self,
        mut annotate: impl FnMut(Record) -> Vec<T>,
        failed: impl Fn(&T) -> bool,
        mut write: impl FnMut(&mut Output, &T, usize) -> io::Result<()>,
    ) -> Result<(), Failure> {
        let Run {
            format,
            records,
            mut writer,
        } = self;
        let total = records.len();
        let mut written = 0;
        let mut failures = 0;
        for rec in records {
            let annotated = annotate(rec);
            if annotated.iter().any(&failed) {
                failures += 1;
            }
            for record in &annotated {
                write(&mut writer, record, written).map_err(write_error)?;
                written += 1;
            }
        }
        format.write_footer(&mut writer).map_err(write_error)?;
        writer.flush().map_err(write_error)?;
        report_failures(failures, total);
        Ok(())
    }
}

// One record per domain of a sequence that has domains, or the one error record of one that hasn't
fn per_domain_records<T, R>(
    results: Result<Vec<T>, crate::SequenceError>,
    record: impl Fn(Result<T, crate::SequenceError>) -> R,
    in_domain: impl Fn(R, usize) -> R,
) -> Vec<R> {
    per_domain(results)
        .into_iter()
        .enumerate()
        .map(|(domain, result)| match result {
            Ok(_) => in_domain(record(result), domain),
            Err(_) => record(result),
        })
        .collect()
}

fn run_number(args: &AnnotateArgs) -> Result<(), Failure> {
    let (annotator, mut run) = Run::new(args, "number")?;
    let (format, all_domains) = (run.format, args.all_domains);
    match annotator {
        AnyAnnotator::Protein(annotator) => {
            format
                .write_header(&mut run.writer, all_domains)
                .map_err(write_error)?;
            run.write_all(
                |rec| {
                    if all_domains {
                        per_domain_records(
                            annotator.number_domains(&rec.sequence),
                            |result| {
                                NumberedRecord::new(rec.id.clone(), rec.sequence.clone(), result)
                            },
                            NumberedRecord::in_domain,
                        )
                    } else {
                        let result = annotator.number(&rec.sequence);
                        vec![NumberedRecord::new(rec.id, rec.sequence, result)]
                    }
                },
                |numbered| numbered.result.is_err(),
                |writer, numbered, index| format.write_record(writer, numbered, index, all_domains),
            )
        }
        AnyAnnotator::Nucleotide(annotator) => {
            format
                .write_nucleotide_header(&mut run.writer, all_domains)
                .map_err(write_error)?;
            run.write_all(
                |rec| {
                    if all_domains {
                        per_domain_records(
                            annotator.number_domains(&rec.sequence),
                            |result| NucleotideNumberedRecord::new(rec.id.clone(), result),
                            NucleotideNumberedRecord::in_domain,
                        )
                    } else {
                        let result = annotator.number(&rec.sequence);
                        vec![NucleotideNumberedRecord::new(rec.id, result)]
                    }
                },
                |numbered| numbered.result.is_err(),
                |writer, numbered, index| {
                    format.write_nucleotide_record(writer, numbered, index, all_domains)
                },
            )
        }
    }
}

fn run_segment(args: &AnnotateArgs) -> Result<(), Failure> {
    let (annotator, mut run) = Run::new(args, "segment")?;
    let (format, all_domains) = (run.format, args.all_domains);
    match annotator {
        AnyAnnotator::Protein(annotator) => {
            format
                .write_segment_header(&mut run.writer, all_domains)
                .map_err(write_error)?;
            run.write_all(
                |rec| {
                    if all_domains {
                        per_domain_records(
                            annotator.segment_domains(&rec.sequence),
                            |result| SegmentedRecord::new(rec.id.clone(), result),
                            SegmentedRecord::in_domain,
                        )
                    } else {
                        let result = annotator.segment(&rec.sequence);
                        vec![SegmentedRecord::new(rec.id, result)]
                    }
                },
                |segmented| segmented.result.is_err(),
                |writer, segmented, index| {
                    format.write_segment_record(writer, segmented, index, all_domains)
                },
            )
        }
        AnyAnnotator::Nucleotide(annotator) => {
            format
                .write_nucleotide_segment_header(&mut run.writer, all_domains)
                .map_err(write_error)?;
            run.write_all(
                |rec| {
                    if all_domains {
                        per_domain_records(
                            annotator.segment_domains(&rec.sequence),
                            |result| NucleotideSegmentedRecord::new(rec.id.clone(), result),
                            NucleotideSegmentedRecord::in_domain,
                        )
                    } else {
                        let result = annotator.segment(&rec.sequence);
                        vec![NucleotideSegmentedRecord::new(rec.id, result)]
                    }
                },
                |segmented| segmented.result.is_err(),
                |writer, segmented, index| {
                    format.write_nucleotide_segment_record(writer, segmented, index, all_domains)
                },
            )
        }
    }
}

// Per-sequence errors don't stop the batch or change the exit code, but shouldn't go unnoticed
fn report_failures(failed: usize, total: usize) {
    if failed > 0 {
        eprintln!(
            "warning: {failed} of {total} sequences had errors; see the error and error_kind columns"
        );
    }
}
