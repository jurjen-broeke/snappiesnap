//! Base editing: changing one base without a double-strand break.
//!
//! # The mechanism
//!
//! A base editor is a Cas9 nickase fused to a deaminase. The guide opens an R-loop; the
//! displaced strand — the protospacer strand, the one the spacer matches — is single-stranded
//! over a short stretch, and the deaminase acts on it there. A cytosine base editor turns C
//! into U, read as T (Komor A. C., Kim Y. B., Packer M. S., Zuris J. A., Liu D. R. (2016)
//! Nature 533:420-424); an adenine base editor turns A into inosine, read as G (Gaudelli
//! N. M., Komor A. C., Rees H. A., Packer M. S., Badran A. H., Bryson D. I., Liu D. R. (2017)
//! Nature 551:464-471). No break is made, so there is no indel and no donor.
//!
//! # The window, and why every edit in it is reported
//!
//! The deaminase reaches only part of the R-loop. That **activity window** is a few bases
//! wide, at protospacer positions 4-8 for BE3 and 4-7 for ABE7.10, counted from the PAM-distal
//! end of the spacer with the PAM at 21-23. An editor cannot be aimed at one base inside its
//! window: **every** target base in the window is edited, and the extra ones — bystanders —
//! are the usual reason a base edit gives the wrong protein. So every change in the window is
//! listed, with its consequence for any coding sequence it falls in, and none is hidden.
//!
//! The window is a model with a stated range, not an efficiency prediction. Editing falls off
//! towards the window's edges and varies with sequence context and cell type; a base just
//! outside it is sometimes edited too. [`Options::window`] overrides the range for an editor
//! whose published window differs, and the report always names the window it used.
//!
//! # What is not modelled
//!
//! Editing efficiency, indel by-products from the nick, RNA off-target deamination, and
//! editing at off-target sites (use [`super::offtarget`] for where else the guide binds).

use std::collections::BTreeMap;
use std::sync::OnceLock;

use serde::Serialize;
use snappiesnap_doc::{Molecule, Range, Strand};

use super::CrisprError;
use super::guide::{Candidate, is_acgt, overlapping};
use super::nuclease::PamSide;
use crate::translate::{STANDARD, code, translate};

/// Longest window that may be asked for, in bases.
pub const MAX_WINDOW: usize = 40;

/// One base editor, as a row of data: what it changes, where it reaches, and what it is built
/// on. Everything else reads this row, so adding an editor is adding a row.
#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct Editor {
    pub name: String,
    /// The base it changes, read on the protospacer strand.
    pub from: char,
    /// What it becomes.
    pub to: char,
    /// The activity window: first and last position, 1-based and inclusive, counted from the
    /// PAM-distal end of the spacer.
    pub window: (usize, usize),
    /// The nuclease it targets with, which fixes which end of the spacer is PAM-distal.
    pub nuclease: String,
    pub reference: String,
    pub notes: String,
}

/// The editors that come with SnappieSnap, by name.
///
/// Only editors whose window could be checked against the published literature are here.
/// An editor with a different window is used by naming the nearest row and overriding
/// [`Options::window`]; the report then says what window it actually used.
pub fn builtin() -> &'static BTreeMap<String, Editor> {
    static TABLE: OnceLock<BTreeMap<String, Editor>> = OnceLock::new();
    TABLE.get_or_init(|| {
        let rows = [
            Editor {
                name: "BE3".to_string(),
                from: 'C',
                to: 'T',
                window: (4, 8),
                nuclease: "SpCas9-D10A".to_string(),
                reference: "Komor A. C. et al. (2016) Nature 533:420-424".to_string(),
                notes: "cytosine base editor: rAPOBEC1 on a SpCas9 D10A nickase with UGI. \
                        C->T on the protospacer strand, G->A on the other"
                    .to_string(),
            },
            Editor {
                name: "ABE7.10".to_string(),
                from: 'A',
                to: 'G',
                window: (4, 7),
                nuclease: "SpCas9-D10A".to_string(),
                reference: "Gaudelli N. M. et al. (2017) Nature 551:464-471".to_string(),
                notes: "adenine base editor: an evolved TadA on a SpCas9 D10A nickase. \
                        A->G on the protospacer strand, T->C on the other"
                    .to_string(),
            },
        ];
        rows.into_iter().map(|e| (e.name.clone(), e)).collect()
    })
}

/// An editor by name, ignoring case.
pub fn lookup(name: &str) -> Option<&'static Editor> {
    let table = builtin();
    table
        .get(name)
        .or_else(|| table.values().find(|e| e.name.eq_ignore_ascii_case(name)))
}

/// What to edit.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct Options {
    /// Override the editor's window: first and last position, 1-based and inclusive, from the
    /// PAM-distal end of the spacer.
    pub window: Option<(usize, usize)>,
    /// The position in the spacer the edit is wanted at, 1-based from the PAM-distal end.
    /// Every other change in the window is then marked a bystander.
    pub intended: Option<usize>,
}

/// What a change does to a protein.
#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct ProteinChange {
    /// The coding feature it falls in.
    pub feature: String,
    /// Which codon, 1-based from the start of that feature's coding sequence.
    pub codon: usize,
    pub from_codon: String,
    pub to_codon: String,
    pub from_amino_acid: char,
    pub to_amino_acid: char,
    /// The codon changed but the amino acid didn't.
    pub silent: bool,
    /// The change makes a stop codon: for a knockout, the result to aim for.
    pub stop_gained: bool,
    /// The change removes a stop codon, so translation would read through.
    pub stop_lost: bool,
}

/// One base the editor would change.
#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct Change {
    /// Where in the spacer, 1-based from the PAM-distal end.
    pub position: usize,
    /// Where in the molecule, as a 0-based top-strand coordinate.
    pub at: usize,
    /// The base before and after, read on the protospacer strand (the spacer's own strand).
    pub from: char,
    pub to: char,
    /// The same change read on the molecule's top strand.
    pub top_from: char,
    pub top_to: char,
    /// Whether this is the change that was asked for. Without [`Options::intended`] no change
    /// is singled out: the editor does not aim.
    pub intended: bool,
    /// Features the position falls in.
    pub in_features: Vec<String>,
    /// What it does to a protein, for each single-segment coding feature it falls in.
    pub protein: Vec<ProteinChange>,
}

/// Everything one base edit would do.
#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct Report {
    pub editor: String,
    /// The guide, by the name the caller gave it.
    pub guide: String,
    pub spacer: String,
    /// The window used, 1-based and inclusive from the PAM-distal end.
    pub window: (usize, usize),
    /// The sequence of the window itself, 5'->3' on the protospacer strand.
    pub window_sequence: String,
    /// Every base the editor would change, in spacer order.
    pub changes: Vec<Change>,
    /// Changes other than the one [`Options::intended`] asked for. These are why a base edit
    /// gives the wrong protein. Zero when no position was asked for: nothing is a bystander
    /// of an edit that aimed at nothing.
    pub bystanders: usize,
    pub notes: Vec<String>,
}

/// What `e` would change in `m` with the guide `c`.
pub fn edits(
    m: &Molecule,
    c: &Candidate,
    guide: &str,
    e: &Editor,
    o: &Options,
) -> Result<Report, CrisprError> {
    let len = m.len();
    if len == 0 {
        return Err(CrisprError::Invalid("the molecule is empty".to_string()));
    }
    if !m.seq().alphabet().is_nucleotide() {
        return Err(CrisprError::Invalid(
            "base editing changes DNA, not a protein sequence".to_string(),
        ));
    }
    let spacer: Vec<u8> = c.spacer.bytes().map(|b| b.to_ascii_uppercase()).collect();
    let spacer_len = spacer.len();
    if spacer_len == 0 {
        return Err(CrisprError::Invalid("the guide has no spacer".to_string()));
    }
    let (first, last) = o.window.unwrap_or(e.window);
    if first == 0 || last < first {
        return Err(CrisprError::Invalid(format!(
            "the window runs from {first} to {last}: it starts at position 1 and ends at or \
             after where it starts"
        )));
    }
    if last.saturating_sub(first) >= MAX_WINDOW {
        return Err(CrisprError::Invalid(format!(
            "a window of {} bases is wider than any base editor reaches",
            last - first + 1
        )));
    }
    // The nuclease fixes which end of the spacer the window is counted from: a PAM 3' of the
    // protospacer makes the spacer's 5' end PAM-distal, a 5' PAM makes its 3' end so.
    let pam_side = super::nuclease::lookup(&e.nuclease).map(|n| n.pam_side);
    let from_five_prime = pam_side != Some(PamSide::FivePrime);

    let from = e.from.to_ascii_uppercase();
    let to = e.to.to_ascii_uppercase();
    if !is_acgt(from as u8) || !is_acgt(to as u8) {
        return Err(CrisprError::Invalid(format!(
            "{} changes {from} to {to}, which are not both DNA bases",
            e.name
        )));
    }

    let mut changes = Vec::new();
    let mut window_sequence = String::new();
    for position in first..=last.min(spacer_len) {
        // The spacer index this position names, and the top-strand coordinate it sits at.
        let i = if from_five_prime {
            position - 1
        } else {
            spacer_len - position
        };
        let Some(&base) = spacer.get(i) else { continue };
        window_sequence.push(base as char);
        if base != from as u8 {
            continue;
        }
        let Some(at) = top_position(c, i, spacer_len, len) else {
            continue;
        };
        let top_from = top_base(m, at)?;
        let top_to = if c.strand == Strand::Reverse {
            complement_char(to)
        } else {
            to
        };
        changes.push(Change {
            position,
            at,
            from,
            to,
            top_from,
            top_to,
            intended: o.intended == Some(position),
            in_features: overlapping(m, Range::new(at, (at + 1) % len.max(1)))
                .into_iter()
                .map(str::to_string)
                .collect(),
            protein: protein_changes(m, at, top_to),
        });
    }

    // Without an intended position nothing is a bystander: the editor did not aim, so
    // calling one of the changes the real one and the rest mistakes would be arbitrary.
    let bystanders = match o.intended {
        Some(_) => changes.iter().filter(|c| !c.intended).count(),
        None => 0,
    };

    let mut notes = vec![format!(
        "the window is a stated range, not an efficiency prediction: editing falls off towards \
         its edges, varies with sequence and cell type, and a base just outside it is \
         sometimes edited too ({})",
        e.reference
    )];
    if o.window.is_some() {
        notes.push(format!(
            "the window {first}-{last} was given, not {}'s published {}-{}",
            e.name, e.window.0, e.window.1
        ));
    }
    if last > spacer_len {
        notes.push(format!(
            "the window reaches position {last} but the spacer is {spacer_len} bases: only the \
             part inside it was looked at"
        ));
    }
    if changes.is_empty() {
        notes.push(format!(
            "no {from} in the window ({window_sequence}): {} would change nothing with this \
             guide",
            e.name
        ));
    } else if changes.len() > 1 {
        notes.push(format!(
            "{} bases in the window would be changed: an editor cannot be aimed at one of them",
            changes.len()
        ));
    }
    if let (Some(p), false) = (o.intended, changes.iter().any(|c| c.intended)) {
        notes.push(format!(
            "position {p} was asked for, but it is not a {from} inside the window: nothing \
             there would be edited"
        ));
    }
    if let Some(n) = pam_side.is_none().then_some(&e.nuclease) {
        notes.push(format!(
            "{n} is not a nuclease SnappieSnap knows, so the window was counted from the 5' end \
             of the spacer"
        ));
    }
    notes.push(
        "no double-strand break is made, so there is no indel and no donor; editing efficiency \
         and off-target deamination are not modelled"
            .to_string(),
    );

    Ok(Report {
        editor: e.name.clone(),
        guide: guide.to_string(),
        spacer: c.spacer.clone(),
        window: (first, last),
        window_sequence,
        changes,
        bystanders,
        notes,
    })
}

/// Carry a report's changes into a copy of the molecule.
///
/// Each change is a one-base substitution, so the length never alters and every feature,
/// primer and note stays exactly where it was.
pub fn apply(m: &Molecule, r: &Report) -> Result<Molecule, CrisprError> {
    if r.changes.is_empty() {
        return Err(CrisprError::Invalid(format!(
            "{} would change nothing with this guide: there is no product to make",
            r.editor
        )));
    }
    let len = m.len();
    let mut out = m.clone();
    for c in &r.changes {
        if c.at >= len {
            return Err(CrisprError::Invalid(format!(
                "the change at {} is past the end of the molecule",
                c.at + 1
            )));
        }
        out.replace(Range::new(c.at, c.at + 1), &[c.top_to as u8])?;
    }
    Ok(out)
}

/// One line saying what the edit does, for a status bar or a history entry.
pub fn describe(r: &Report) -> String {
    let what: Vec<String> = r
        .changes
        .iter()
        .map(|c| format!("{}{}{}", c.top_from, c.at + 1, c.top_to))
        .collect();
    match (r.changes.len(), r.bystanders) {
        (0, _) => format!("{} would change nothing with {}", r.editor, r.guide),
        (_, 0) => format!("{} with {}: {}", r.editor, r.guide, what.join(", ")),
        (n, 1) => format!(
            "{} with {}: {n} bases changed ({}), one of them a bystander",
            r.editor,
            r.guide,
            what.join(", ")
        ),
        (n, b) => format!(
            "{} with {}: {n} bases changed ({}), {b} of them bystanders",
            r.editor,
            r.guide,
            what.join(", ")
        ),
    }
}

/// The top-strand coordinate of spacer index `i`.
fn top_position(c: &Candidate, i: usize, spacer_len: usize, len: usize) -> Option<usize> {
    if len == 0 {
        return None;
    }
    let start = c.protospacer.start;
    let offset = if c.strand == Strand::Reverse {
        spacer_len.checked_sub(1)?.checked_sub(i)?
    } else {
        i
    };
    Some(start.checked_add(offset)? % len)
}

fn top_base(m: &Molecule, at: usize) -> Result<char, CrisprError> {
    let b = m
        .seq()
        .as_bytes()
        .get(at)
        .copied()
        .ok_or_else(|| CrisprError::Invalid(format!("no base at {}", at + 1)))?;
    Ok(b.to_ascii_uppercase() as char)
}

fn complement_char(b: char) -> char {
    match b.to_ascii_uppercase() {
        'A' => 'T',
        'T' | 'U' => 'A',
        'C' => 'G',
        'G' => 'C',
        other => other,
    }
}

/// What changing the top-strand base at `at` to `to` does to each single-segment coding
/// feature it falls in.
///
/// A coding feature spliced into several segments is passed over rather than guessed at: its
/// reading frame depends on the join, and a wrong amino acid here would be worse than none.
fn protein_changes(m: &Molecule, at: usize, to: char) -> Vec<ProteinChange> {
    let len = m.len();
    let Some(gc) = code(STANDARD) else {
        return Vec::new();
    };
    let mut out = Vec::new();
    for f in m.features() {
        if !f.kind.eq_ignore_ascii_case("CDS") {
            continue;
        }
        let [segment] = f.segments.as_slice() else {
            continue;
        };
        let r = segment.range;
        let (a, b) = r.segments(len);
        if !a.chain(b.into_iter().flatten()).any(|p| p == at) {
            continue;
        }
        let Some(coding) = crate::translate::strand_residues(m, r, f.strand) else {
            continue;
        };
        // Where the edited base sits in the coding sequence, read 5'->3' on its own strand.
        let span = r.len_on(len);
        let forward = f.strand != Strand::Reverse;
        let from_start = (at + len - r.start) % len.max(1);
        let Some(offset) = (if forward {
            Some(from_start)
        } else {
            span.checked_sub(1).and_then(|e| e.checked_sub(from_start))
        }) else {
            continue;
        };
        let start = codon_start(f);
        let Some(within) = offset.checked_sub(start) else {
            // The base is in the bases a /codon_start skips before the first codon.
            continue;
        };
        let codon_index = within / 3;
        let codon_at = start + codon_index * 3;
        let Some(from_codon) = coding.get(codon_at..codon_at + 3) else {
            continue;
        };
        // The new base, read on the coding strand.
        let new = if forward { to } else { complement_char(to) };
        let mut to_codon = from_codon.to_vec();
        if let Some(slot) = to_codon.get_mut(within % 3) {
            *slot = new as u8;
        }
        let before = translate(from_codon, gc, false);
        let after = translate(&to_codon, gc, false);
        let (Some(&from_aa), Some(&to_aa)) = (before.first(), after.first()) else {
            continue;
        };
        out.push(ProteinChange {
            feature: f.name.clone(),
            codon: codon_index + 1,
            from_codon: String::from_utf8_lossy(from_codon).to_ascii_uppercase(),
            to_codon: String::from_utf8_lossy(&to_codon).to_ascii_uppercase(),
            from_amino_acid: from_aa as char,
            to_amino_acid: to_aa as char,
            silent: from_aa == to_aa,
            stop_gained: to_aa == b'*' && from_aa != b'*',
            stop_lost: from_aa == b'*' && to_aa != b'*',
        });
    }
    out
}

/// A feature's `/codon_start`, as an offset of 0, 1 or 2 into its coding sequence.
fn codon_start(f: &snappiesnap_doc::Feature) -> usize {
    f.qualifiers
        .iter()
        .find(|q| q.name.eq_ignore_ascii_case("codon_start"))
        .and_then(|q| q.values.first())
        .and_then(|v| v.trim().parse::<usize>().ok())
        .filter(|v| (1..=3).contains(v))
        .map(|v| v - 1)
        .unwrap_or(0)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::crispr::guide::{Options as GuideOptions, candidates};
    use crate::crispr::nuclease;
    use snappiesnap_doc::{Alphabet, NewFeature, Qualifier, Segment, Seq, Topology};

    fn mol(s: &str, topology: Topology) -> Molecule {
        Molecule::new("m", Seq::new(Alphabet::Dna, s).unwrap(), topology).unwrap()
    }

    /// The guide whose spacer is `spacer`, found on `m`.
    fn guide_for(m: &Molecule, spacer: &str) -> Candidate {
        let n = nuclease::lookup("SpCas9").unwrap();
        let o = GuideOptions {
            spacer_len: Some(spacer.len()),
            count: 500,
            u6: false,
            ..GuideOptions::default()
        };
        candidates(m, n, &o)
            .unwrap()
            .candidates
            .into_iter()
            .find(|c| c.spacer == spacer)
            .unwrap_or_else(|| panic!("{spacer} is not a target"))
    }

    fn report(m: &Molecule, spacer: &str, editor: &str, o: Options) -> Report {
        let c = guide_for(m, spacer);
        edits(m, &c, "g", lookup(editor).unwrap(), &o).unwrap()
    }

    fn text(m: &Molecule) -> String {
        String::from_utf8_lossy(m.seq().as_bytes()).to_ascii_uppercase()
    }

    // --- the table ----------------------------------------------------------------------

    #[test]
    fn the_built_in_editors_carry_their_published_window_and_reference() {
        let be3 = lookup("BE3").unwrap();
        assert_eq!((be3.from, be3.to), ('C', 'T'));
        assert_eq!(be3.window, (4, 8));
        assert!(be3.reference.contains("Komor"), "{}", be3.reference);
        let abe = lookup("abe7.10").unwrap();
        assert_eq!((abe.from, abe.to), ('A', 'G'));
        assert_eq!(abe.window, (4, 7));
        assert!(abe.reference.contains("Gaudelli"), "{}", abe.reference);
        // Both sit on a nickase: a base editor makes no double-strand break.
        for e in builtin().values() {
            assert!(e.nuclease.contains("D10A"), "{}", e.nuclease);
            assert!(nuclease::lookup(&e.nuclease).is_some(), "{}", e.nuclease);
        }
        assert!(lookup("BE9000").is_none());
    }

    // --- the window ---------------------------------------------------------------------

    #[test]
    fn only_the_bases_inside_the_window_are_changed() {
        // Spacer         1234567890
        //                CCCCCCCCCCGGGGGGGGGG, so every position is a C up to 10.
        let spacer = "CCCCCCCCCCGGGGGGGGGG";
        let m = mol(
            &format!("TTAGTTGTGCCGCAGCGAAGT{spacer}AGGTAAGTAGGAGCGTATGCG"),
            Topology::Linear,
        );
        let r = report(&m, spacer, "BE3", Options::default());
        // BE3's window is 4-8, so exactly those five Cs change and no others.
        assert_eq!(
            r.changes.iter().map(|c| c.position).collect::<Vec<_>>(),
            vec![4, 5, 6, 7, 8]
        );
        assert_eq!(r.window, (4, 8));
        assert_eq!(r.window_sequence, "CCCCC");
        for c in &r.changes {
            assert_eq!((c.from, c.to), ('C', 'T'));
            assert_eq!((c.top_from, c.top_to), ('C', 'T'));
        }
        // ABE's window is narrower and there is no A in it, so it would do nothing.
        let abe = report(&m, spacer, "ABE7.10", Options::default());
        assert!(abe.changes.is_empty());
        assert!(
            abe.notes.iter().any(|n| n.contains("would change nothing")),
            "{:?}",
            abe.notes
        );
    }

    #[test]
    fn a_given_window_overrides_the_published_one_and_the_report_says_so() {
        let spacer = "CCCCCCCCCCGGGGGGGGGG";
        let m = mol(
            &format!("TTAGTTGTGCCGCAGCGAAGT{spacer}AGGTAAGTAGGAGCGTATGCG"),
            Topology::Linear,
        );
        let r = report(
            &m,
            spacer,
            "BE3",
            Options {
                window: Some((1, 3)),
                ..Options::default()
            },
        );
        assert_eq!(
            r.changes.iter().map(|c| c.position).collect::<Vec<_>>(),
            vec![1, 2, 3]
        );
        assert!(
            r.notes
                .iter()
                .any(|n| n.contains("was given, not BE3's published 4-8")),
            "{:?}",
            r.notes
        );
    }

    #[test]
    fn a_window_that_runs_past_the_spacer_is_clipped_and_noted() {
        let spacer = "CCCCCCCCCCGGGGGGGGGG";
        let m = mol(
            &format!("TTAGTTGTGCCGCAGCGAAGT{spacer}AGGTAAGTAGGAGCGTATGCG"),
            Topology::Linear,
        );
        let r = report(
            &m,
            spacer,
            "BE3",
            Options {
                window: Some((18, 30)),
                ..Options::default()
            },
        );
        assert!(r.changes.is_empty());
        assert!(
            r.notes.iter().any(|n| n.contains("the spacer is 20 bases")),
            "{:?}",
            r.notes
        );
    }

    #[test]
    fn an_upside_down_window_is_refused_rather_than_silently_swapped() {
        let spacer = "CCCCCCCCCCGGGGGGGGGG";
        let m = mol(
            &format!("TTAGTTGTGCCGCAGCGAAGT{spacer}AGGTAAGTAGGAGCGTATGCG"),
            Topology::Linear,
        );
        let c = guide_for(&m, spacer);
        for window in [(8, 4), (0, 5), (1, 500)] {
            assert!(
                matches!(
                    edits(
                        &m,
                        &c,
                        "g",
                        lookup("BE3").unwrap(),
                        &Options {
                            window: Some(window),
                            ..Options::default()
                        }
                    ),
                    Err(CrisprError::Invalid(_))
                ),
                "{window:?}"
            );
        }
    }

    // --- bystanders ---------------------------------------------------------------------

    #[test]
    fn every_change_in_the_window_is_listed_and_the_extra_ones_are_bystanders() {
        let spacer = "GGGCACACTGGGGGGGGGGG";
        let m = mol(
            &format!("TTAGTTGTGCCGCAGCGAAGT{spacer}AGGTAAGTAGGAGCGTATGCG"),
            Topology::Linear,
        );
        // Positions 4-8 are CACAC, so three Cs: 4, 6 and 8.
        let r = report(
            &m,
            spacer,
            "BE3",
            Options {
                intended: Some(6),
                ..Options::default()
            },
        );
        assert_eq!(
            r.changes.iter().map(|c| c.position).collect::<Vec<_>>(),
            vec![4, 6, 8]
        );
        assert_eq!(r.changes.iter().filter(|c| c.intended).count(), 1);
        assert_eq!(r.bystanders, 2);
        assert!(
            r.notes
                .iter()
                .any(|n| n.contains("cannot be aimed at one of them")),
            "{:?}",
            r.notes
        );
    }

    #[test]
    fn asking_for_a_position_the_editor_cannot_reach_is_said_rather_than_ignored() {
        let spacer = "GGGCACACTGGGGGGGGGGG";
        let m = mol(
            &format!("TTAGTTGTGCCGCAGCGAAGT{spacer}AGGTAAGTAGGAGCGTATGCG"),
            Topology::Linear,
        );
        let r = report(
            &m,
            spacer,
            "BE3",
            Options {
                intended: Some(5),
                ..Options::default()
            },
        );
        assert!(r.changes.iter().all(|c| !c.intended));
        assert!(
            r.notes
                .iter()
                .any(|n| n.contains("position 5 was asked for")),
            "{:?}",
            r.notes
        );
    }

    // --- strands ------------------------------------------------------------------------

    #[test]
    fn a_guide_on_the_reverse_strand_edits_the_other_strand_of_the_molecule() {
        // CCA + revcomp(spacer) puts the same protospacer on the bottom strand.
        let spacer = "CCCCCCCCCCGGGGGGGGGG";
        let rc = "CCCCCCCCCCGGGGGGGGGG"
            .chars()
            .rev()
            .map(|c| match c {
                'C' => 'G',
                _ => 'C',
            })
            .collect::<String>();
        let m = mol(
            &format!("TTAGTTGTGCCGCAGCGAAGTCCT{rc}TAAGTAGGAGCGTATGCG"),
            Topology::Linear,
        );
        let r = report(&m, spacer, "BE3", Options::default());
        let c = r.changes.first().unwrap();
        // The editor changes C to T on the protospacer strand, which is G to A on the top one.
        assert_eq!((c.from, c.to), ('C', 'T'));
        assert_eq!((c.top_from, c.top_to), ('G', 'A'));
        // And the product really carries that.
        let product = apply(&m, &r).unwrap();
        assert_eq!(product.len(), m.len());
        assert_eq!(
            text(&product).as_bytes().get(c.at).copied(),
            Some(b'A'),
            "{}",
            text(&product)
        );
    }

    #[test]
    fn a_protospacer_across_the_origin_is_edited_in_the_right_place() {
        let spacer = "CCCCCCCCCCGGGGGGGGGG";
        let (head, tail) = spacer.split_at(8);
        let m = mol(
            &format!("{tail}AGGTTAGTTGTGCCGCAGCGAAGTTAAGTAGGAGCG{head}"),
            Topology::Circular,
        );
        let r = report(&m, spacer, "BE3", Options::default());
        assert_eq!(
            r.changes.iter().map(|c| c.position).collect::<Vec<_>>(),
            vec![4, 5, 6, 7, 8]
        );
        let product = apply(&m, &r).unwrap();
        assert_eq!(product.len(), m.len());
        // Positions 4-8 of the spacer sit in the piece at the end of the sequence, so the
        // last five bases of the product are the edited ones.
        assert!(text(&product).ends_with("TTTTT"), "{}", text(&product));
    }

    // --- proteins -----------------------------------------------------------------------

    #[test]
    fn a_change_in_a_coding_feature_reports_the_amino_acid_it_makes() {
        // CDS starting at 21: CAA GGG ... , so codon 1 is CAA = Q. BE3 at position 4 of the
        // spacer hits the C of codon 2.
        let spacer = "AAGCAATGGGCTAGGCTTAC";
        let seq = format!("TTAGTTGTGCCGCAGCGAAGT{spacer}AGGTAAGTAGGAGCGTATGCG");
        let mut m = mol(&seq, Topology::Linear);
        m.add_feature(NewFeature {
            color: None,
            name: "orf".into(),
            kind: "CDS".into(),
            strand: Strand::Forward,
            segments: vec![Segment {
                range: Range::new(21, 42),
            }],
            qualifiers: vec![],
        })
        .unwrap();
        let r = report(&m, spacer, "BE3", Options::default());
        let change = r.changes.first().unwrap();
        assert_eq!(change.position, 4);
        let p = change.protein.first().unwrap();
        assert_eq!(p.feature, "orf");
        // Codon 2 of the feature is CAA; its first base is the edited C, giving TAA: a stop.
        assert_eq!(p.codon, 2);
        assert_eq!(p.from_codon, "CAA");
        assert_eq!(p.to_codon, "TAA");
        assert_eq!(p.from_amino_acid, 'Q');
        assert_eq!(p.to_amino_acid, '*');
        assert!(p.stop_gained);
        assert!(!p.silent);
        assert_eq!(change.in_features, vec!["orf".to_string()]);
    }

    #[test]
    fn a_change_outside_any_coding_feature_claims_no_protein_consequence() {
        let spacer = "CCCCCCCCCCGGGGGGGGGG";
        let m = mol(
            &format!("TTAGTTGTGCCGCAGCGAAGT{spacer}AGGTAAGTAGGAGCGTATGCG"),
            Topology::Linear,
        );
        let r = report(&m, spacer, "BE3", Options::default());
        assert!(r.changes.iter().all(|c| c.protein.is_empty()));
    }

    #[test]
    fn a_spliced_coding_feature_is_passed_over_rather_than_guessed_at() {
        let spacer = "AAGCAATGGGCTAGGCTTAC";
        let seq = format!("TTAGTTGTGCCGCAGCGAAGT{spacer}AGGTAAGTAGGAGCGTATGCG");
        let mut m = mol(&seq, Topology::Linear);
        m.add_feature(NewFeature {
            color: None,
            name: "spliced".into(),
            kind: "CDS".into(),
            strand: Strand::Forward,
            segments: vec![
                Segment {
                    range: Range::new(21, 30),
                },
                Segment {
                    range: Range::new(33, 42),
                },
            ],
            qualifiers: vec![],
        })
        .unwrap();
        let r = report(&m, spacer, "BE3", Options::default());
        let change = r.changes.first().unwrap();
        assert!(change.protein.is_empty(), "{:?}", change.protein);
        // The feature is still named as one the edit falls in, so it isn't invisible.
        assert_eq!(change.in_features, vec!["spliced".to_string()]);
    }

    #[test]
    fn codon_start_shifts_the_reading_frame_the_report_uses() {
        let spacer = "AAGCAATGGGCTAGGCTTAC";
        let seq = format!("TTAGTTGTGCCGCAGCGAAGT{spacer}AGGTAAGTAGGAGCGTATGCG");
        let mut m = mol(&seq, Topology::Linear);
        m.add_feature(NewFeature {
            color: None,
            name: "orf".into(),
            kind: "CDS".into(),
            strand: Strand::Forward,
            segments: vec![Segment {
                range: Range::new(21, 42),
            }],
            qualifiers: vec![Qualifier {
                name: "codon_start".into(),
                values: vec!["2".into()],
            }],
        })
        .unwrap();
        let r = report(&m, spacer, "BE3", Options::default());
        let p = r.changes.first().unwrap().protein.first().unwrap();
        // One base in, the codons are AGC AAT GGG...: the edited C is the third base of
        // codon 1, AGC -> AGT, which is still serine.
        assert_eq!(p.codon, 1);
        assert_eq!(p.from_codon, "AGC");
        assert_eq!(p.to_codon, "AGT");
        assert_eq!(p.from_amino_acid, 'S');
        assert_eq!(p.to_amino_acid, 'S');
        assert!(p.silent);
        assert!(!p.stop_gained);
    }

    // --- making the product -------------------------------------------------------------

    #[test]
    fn the_product_is_the_same_length_and_keeps_every_feature() {
        let spacer = "AAGCAATGGGCTAGGCTTAC";
        let seq = format!("TTAGTTGTGCCGCAGCGAAGT{spacer}AGGTAAGTAGGAGCGTATGCG");
        let mut m = mol(&seq, Topology::Linear);
        m.add_feature(NewFeature {
            color: None,
            name: "orf".into(),
            kind: "CDS".into(),
            strand: Strand::Forward,
            segments: vec![Segment {
                range: Range::new(21, 42),
            }],
            qualifiers: vec![],
        })
        .unwrap();
        let r = report(&m, spacer, "BE3", Options::default());
        let product = apply(&m, &r).unwrap();
        assert_eq!(product.len(), m.len());
        assert_eq!(product.features().len(), m.features().len());
        assert_eq!(
            product.features().first().map(|f| f.segments.clone()),
            m.features().first().map(|f| f.segments.clone())
        );
        // One base differs, and it is the one the report named.
        let (before, after) = (text(&m), text(&product));
        let differ: Vec<usize> = (0..before.len())
            .filter(|&i| before.as_bytes().get(i) != after.as_bytes().get(i))
            .collect();
        assert_eq!(differ, r.changes.iter().map(|c| c.at).collect::<Vec<_>>());
        assert!(describe(&r).contains("BE3"), "{}", describe(&r));
        // Nothing was aimed at, so nothing is a bystander, and the line names the change.
        assert_eq!(r.bystanders, 0);
        assert!(describe(&r).contains("C25T"), "{}", describe(&r));
    }

    #[test]
    fn a_report_that_changes_nothing_makes_no_product() {
        let spacer = "GGGGGGGGGGGGGGGGGGGG";
        let m = mol(
            &format!("TTAGTTGTGCCGCAGCGAAGT{spacer}AGGTAAGTAGGAGCGTATGCG"),
            Topology::Linear,
        );
        let r = report(&m, spacer, "BE3", Options::default());
        assert!(r.changes.is_empty());
        assert!(matches!(apply(&m, &r), Err(CrisprError::Invalid(_))));
        assert!(describe(&r).contains("would change nothing"));
    }

    #[test]
    fn hostile_input_does_not_panic() {
        let spacer = "CCCCCCCCCCGGGGGGGGGG";
        let m = mol(
            &format!("TTAGTTGTGCCGCAGCGAAGT{spacer}AGGTAAGTAGGAGCGTATGCG"),
            Topology::Linear,
        );
        let c = guide_for(&m, spacer);
        for window in [None, Some((1, 1)), Some((20, 20)), Some((1, usize::MAX))] {
            for intended in [None, Some(0), Some(1), Some(usize::MAX)] {
                let r = edits(
                    &m,
                    &c,
                    "g",
                    lookup("BE3").unwrap(),
                    &Options { window, intended },
                );
                if let Ok(r) = r {
                    let _ = apply(&m, &r);
                    let _ = describe(&r);
                }
            }
        }
        // A protein molecule is refused, not mangled.
        let p = Molecule::new(
            "p",
            Seq::new(Alphabet::Protein, "MKVLAST*").unwrap(),
            Topology::Linear,
        )
        .unwrap();
        assert!(matches!(
            edits(&p, &c, "g", lookup("BE3").unwrap(), &Options::default()),
            Err(CrisprError::Invalid(_))
        ));
    }
}
