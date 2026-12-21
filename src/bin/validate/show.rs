//! `validate show`: immunum's numbering of reference sequences next to the reference's

use crate::{load_set, numbering_within, score, Annotators, Input, Res};
use immunum::numbering::region_for_position;
use immunum::{Chain, Position, Scheme};

/// Residues per block of the alignment view
const BLOCK: usize = 20;

pub fn show(
    set: &str,
    id: Option<&str>,
    scheme: &str,
    input: Input,
    chain: Option<&str>,
) -> Res<()> {
    let scheme: Scheme = scheme.parse()?;
    let chain: Option<Chain> = chain.map(str::parse).transpose()?;
    let mut annotators = Annotators::default();
    let (mut shown, mut considered) = (0, 0);
    for domain in load_set(set)? {
        if domain.scheme != scheme
            || chain.is_some_and(|c| c != domain.chain)
            || id.is_some_and(|id| id != domain.id)
        {
            continue;
        }
        let Some((sequence, span)) = domain.input(input) else {
            return Err(format!("{set} has no full chains").into());
        };
        considered += 1;
        let annotator = annotators.get(domain.chain, scheme)?;
        let (got, found) = numbering_within(annotator, sequence, span.clone());
        let (correct, total) = score(&domain.numbering, &got);
        if id.is_none() && correct == total {
            continue;
        }
        shown += 1;
        println!("{}", "=".repeat(80));
        println!(
            "{set} {} ({}, {scheme}, {input} input)",
            domain.id, domain.chain
        );
        match &found {
            Some(d) => println!(
                "Domain found at residues {}-{} of {}, confidence {:.2}",
                d.query_start,
                d.query_end,
                sequence.len(),
                d.confidence
            ),
            None => println!("No domain found"),
        }
        println!("Residues correct: {correct}/{total}");
        print_alignment(
            &domain.residues,
            &domain.numbering,
            &got,
            scheme,
            domain.chain,
        );
        println!();
    }
    match (id, considered, shown) {
        (Some(id), 0, _) => Err(format!("{id} isn't in {set} for {scheme}").into()),
        (None, n, 0) => {
            println!("All {n} sequences are numbered exactly");
            Ok(())
        }
        (None, n, shown) => {
            println!("{shown} of {n} sequences aren't numbered exactly");
            Ok(())
        }
        _ => Ok(()),
    }
}

/// The residues in blocks, each with its region, the reference position, a match marker (`|` same,
/// `X` different) and immunum's position
fn print_alignment(
    residues: &str,
    expected: &[Option<Position>],
    got: &[Option<Position>],
    scheme: Scheme,
    chain: Chain,
) {
    let width = expected
        .iter()
        .chain(got)
        .flatten()
        .map(|p| p.to_string().len())
        .max()
        .unwrap_or(0)
        .max(4); // fits region names such as CDR1
    let label = |p: Option<&Position>| p.map_or("-".to_string(), Position::to_string);
    let residues: Vec<char> = residues.chars().collect();
    for start in (0..residues.len()).step_by(BLOCK) {
        let end = (start + BLOCK).min(residues.len());
        let [mut rgn, mut seq, mut exp, mut mark, mut act]: [String; 5] = Default::default();
        let mut previous = String::new();
        for i in start..end {
            let (e, g) = (expected[i].as_ref(), got[i].as_ref());
            let region = e
                .or(g)
                .and_then(|p| region_for_position(p.number, scheme, chain))
                .map_or("?".to_string(), |r| r.to_string());
            let cell = |s: &str| format!("{s:^width$} ");
            let rgn_cell = if region != previous {
                format!("<{:<w$} ", region, w = width - 1)
            } else {
                format!("{:-<width$} ", "")
            };
            previous = region;
            let marker = match (e, g) {
                (Some(e), g) if Some(e) == g => "|",
                (Some(_), _) => "X",
                (None, _) => " ",
            };
            rgn.push_str(&rgn_cell);
            seq.push_str(&cell(&residues[i].to_string()));
            exp.push_str(&cell(&label(e)));
            mark.push_str(&cell(marker));
            act.push_str(&cell(&label(g)));
        }
        println!("\nResidues {start}-{}:", end - 1);
        println!("Rgn:  {rgn}");
        println!("Seq:  {seq}");
        println!("Exp:  {exp}");
        println!("      {mark}");
        println!("Act:  {act}");
    }
}
