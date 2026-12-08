//! What the nuclease does to the molecule: the break it makes, and what the cell leaves behind
//! when it repairs it.
//!
//! The break reuses the cloning machinery ([`crate::cloning::fragments_at`]): a Cas9 break is a
//! pair of strand cuts exactly as a restriction enzyme's is, so it leaves the same kind of
//! double-stranded fragment with the same kind of end, and Cas12a's 5' overhang anneals by the
//! same rules as any other. Features travel with the sequence and a feature the break runs
//! through is clipped and marked partial, as in a digest.
//!
//! Repair outcomes are **predictions, and labelled as such**. Four are modelled:
//!
//! - [`Repair::Precise`] - the break is rejoined as it was. The control: a product identical to
//!   the starting molecule, which is also the outcome a nuclease keeps re-cutting.
//! - [`Repair::Indel`] - a stated deletion and insertion at the break. This is the one to use
//!   when sequencing has shown what a clone actually carries: the numbers are the user's
//!   observation, not our guess.
//! - [`Repair::Excision`] - two breaks, and the stretch between them is lost (Canver M. C. et
//!   al. (2014) J. Biol. Chem. 289:21312-21324, for the deletions a guide pair makes).
//! - [`Repair::Hdr`] - homology-directed repair from a donor. The homology arms are **found**,
//!   by matching the donor's two ends against the sequence around the break, not taken on
//!   trust: a donor whose arms are too short, ambiguous, out of order, or that doesn't reach
//!   the break is refused with a reason, because a half-correct construct is worse than none
//!   (Elliott B. et al. (1998) Mol. Cell. Biol. 18:93-101, for why the break must be close to
//!   the edit).
//!
//! Where a nuclease leaves an overhang, the deletion and excision outcomes are modelled as a
//! join of the two top-strand cut positions, and a note says so: the cell's end-joining fills
//! in or chews back an overhang, so the real product can differ from the prediction by the
//! length of that overhang.

use serde::Serialize;
use snappiesnap_doc::{Molecule, Range, Strand, Topology};

use super::CrisprError;
use super::guide::Candidate;
use super::nuclease::{CutSite, Nuclease, Overhang};
use crate::cloning::{Cut, DsFragment, End, Part, extract, fragments_at};

/// How far apart two nicks may be and still count as one staggered break made by a nickase
/// pair, in bases.
pub const MAX_NICK_OFFSET: usize = 100;
/// Shortest homology arm accepted by default, in bases.
pub const DEFAULT_MIN_ARM: usize = 20;
/// Shortest stretch of a donor end used to find where it sits on the target.
const ARM_SEED: usize = 15;
/// Most breaks handled at once.
pub const MAX_BREAKS: usize = 50;

/// One double-strand break, and the guides that made it.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Break {
    /// The guides responsible: one, or two for a nickase pair.
    pub guides: Vec<String>,
    /// Where each strand is cut, and what overhang that leaves.
    pub cut: CutSite,
    /// Top-strand cut, as the number of residues before it: where the break is counted from.
    pub at: usize,
    /// The protospacers, in top-strand coordinates.
    pub protospacers: Vec<Range>,
    pub strands: Vec<Strand>,
}

/// A fragment of a cut molecule, as it would run on a gel or ligate.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct FragmentInfo {
    pub length: usize,
    pub left: End,
    pub right: End,
    /// The guide that made each end (`None` at the end of a linear molecule).
    pub left_cut_by: Option<String>,
    pub right_cut_by: Option<String>,
    /// Features wholly or partly on this fragment.
    pub features: Vec<String>,
}

/// What a set of guides does to a molecule.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct CutReport {
    pub nuclease: String,
    pub breaks: Vec<Break>,
    /// Nicks that aren't part of a pair, so they don't break the molecule.
    pub lone_nicks: Vec<Break>,
    pub fragments: Vec<FragmentInfo>,
    /// `true` if a circular molecule has been opened into a linear one.
    pub linearised: bool,
    pub notes: Vec<String>,
}

/// A guide to cut with: the candidate as [`super::guide::candidates`] found it, under a name.
#[derive(Debug, Clone)]
pub struct Guide<'a> {
    pub name: String,
    pub candidate: &'a Candidate,
}

/// Where `guides` break `m`, and the fragments that leaves.
pub fn cut(m: &Molecule, n: &Nuclease, guides: &[Guide<'_>]) -> Result<CutReport, CrisprError> {
    if guides.is_empty() {
        return Err(CrisprError::Invalid("no guides to cut with".to_string()));
    }
    if guides.len() > MAX_BREAKS {
        return Err(CrisprError::Invalid(format!(
            "more than {MAX_BREAKS} guides at once"
        )));
    }
    if n.targets_rna() {
        return Err(CrisprError::Invalid(format!(
            "{} cuts the transcript, not this molecule: there is no break in the DNA to \
             simulate",
            n.name
        )));
    }
    let len = m.len();
    let mut notes = Vec::new();
    let mut breaks: Vec<Break> = Vec::new();
    let mut nicks: Vec<(&Guide<'_>, usize, bool)> = Vec::new(); // (guide, position, on top)

    for g in guides {
        let c = &g.candidate;
        match (c.cut.top, c.cut.bottom) {
            (Some(top), Some(_)) => breaks.push(Break {
                guides: vec![g.name.clone()],
                cut: c.cut,
                at: top,
                protospacers: vec![c.protospacer],
                strands: vec![c.strand],
            }),
            (Some(at), None) => nicks.push((g, at, true)),
            (None, Some(at)) => nicks.push((g, at, false)),
            (None, None) => notes.push(format!(
                "{}: {} doesn't cut, so this guide only binds",
                g.name, n.name
            )),
        }
    }

    // A pair of nickases on opposite strands, close together, makes one staggered break
    // (Ran F. A. et al. (2013) Cell 154:1380-1389). Each nick is used at most once.
    let circular = m.topology() == Topology::Circular;
    let mut used = vec![false; nicks.len()];
    for i in 0..nicks.len() {
        if used.get(i).copied().unwrap_or(true) {
            continue;
        }
        let Some(&(gi, ai, top_i)) = nicks.get(i) else {
            continue;
        };
        let partner = (i + 1..nicks.len()).find(|&j| match (used.get(j), nicks.get(j)) {
            (Some(false), Some(&(_, aj, top_j))) => {
                top_j != top_i && gap(ai, aj, len, circular) <= MAX_NICK_OFFSET
            }
            _ => false,
        });
        let Some(j) = partner else { continue };
        let Some(&(gj, aj, _)) = nicks.get(j) else {
            continue;
        };
        for k in [i, j] {
            if let Some(u) = used.get_mut(k) {
                *u = true;
            }
        }
        let (top, bottom) = if top_i { (ai, aj) } else { (aj, ai) };
        let span = gap(ai, aj, len, circular);
        let overhang = if span == 0 {
            Overhang::Blunt
        } else if ahead(top, bottom, len, circular) {
            Overhang::FivePrime { bases: span }
        } else {
            Overhang::ThreePrime { bases: span }
        };
        breaks.push(Break {
            guides: vec![gi.name.clone(), gj.name.clone()],
            cut: CutSite {
                top: Some(top),
                bottom: Some(bottom),
                overhang,
                outside: false,
            },
            at: top,
            protospacers: vec![gi.candidate.protospacer, gj.candidate.protospacer],
            strands: vec![gi.candidate.strand, gj.candidate.strand],
        });
        notes.push(format!(
            "{} and {} nick opposite strands {span} bases apart: together they make one break",
            gi.name, gj.name
        ));
    }

    let lone_nicks: Vec<Break> = nicks
        .iter()
        .enumerate()
        .filter(|(i, _)| !used.get(*i).copied().unwrap_or(false))
        .map(|(_, &(g, at, _))| Break {
            guides: vec![g.name.clone()],
            cut: g.candidate.cut,
            at,
            protospacers: vec![g.candidate.protospacer],
            strands: vec![g.candidate.strand],
        })
        .collect();
    for b in &lone_nicks {
        notes.push(format!(
            "{}: a nick on one strand only, so the molecule isn't broken{}",
            b.guides.first().map_or("", String::as_str),
            if nicks.len() > 1 {
                " (no nick on the other strand is close enough to pair with it)"
            } else {
                ""
            }
        ));
    }

    breaks.sort_by_key(|b| b.at);
    let cuts: Vec<Cut> = breaks
        .iter()
        .filter_map(|b| {
            Some(Cut {
                top: b.cut.top?,
                bottom: b.cut.bottom?,
                label: b.guides.join(" + "),
            })
        })
        .collect();
    let fragments = fragments_at(m, cuts);
    let linearised = circular && !fragments.is_empty();
    Ok(CutReport {
        nuclease: n.name.clone(),
        breaks,
        lone_nicks,
        fragments: fragments.iter().map(info).collect(),
        linearised,
        notes,
    })
}

fn info(f: &DsFragment) -> FragmentInfo {
    FragmentInfo {
        length: f.len(),
        left: f.left.clone(),
        right: f.right.clone(),
        left_cut_by: f.left_enzyme.clone(),
        right_cut_by: f.right_enzyme.clone(),
        features: f.part.features.iter().map(|x| x.name.clone()).collect(),
    }
}

/// Distance between two positions, the short way round a circle.
fn gap(a: usize, b: usize, len: usize, circular: bool) -> usize {
    let direct = a.abs_diff(b);
    if circular {
        direct.min(len.saturating_sub(direct))
    } else {
        direct
    }
}

/// Whether `top` comes before `bottom` along the top strand (the short way round a circle), so
/// the break leaves a 5' overhang.
fn ahead(top: usize, bottom: usize, len: usize, circular: bool) -> bool {
    if !circular {
        return top < bottom;
    }
    let forward = (bottom + len - top) % len.max(1);
    forward <= len / 2 && forward != 0
}

/// How the break is repaired.
#[derive(Debug, Clone, PartialEq)]
pub enum Repair {
    /// Rejoined as it was: the control.
    Precise,
    /// A deletion and an insertion at the break, as sequencing showed them.
    Indel {
        /// Bases lost on the 5' side of the break (lower top-strand coordinates).
        delete_before: usize,
        /// Bases lost on the 3' side.
        delete_after: usize,
        /// Bases gained at the break, 5'→3' on the top strand.
        insert: String,
    },
    /// The deletion microhomology predicts, by its place in the ranked list of
    /// [`super::mmej::patterns`].
    Mmej {
        /// Which predicted deletion: 0 is the one with the longest microhomology.
        pattern: usize,
        /// Shortest microhomology considered.
        min_microhomology: usize,
        /// How far either side of the break to look.
        window: usize,
    },
    /// Two breaks, and the stretch between them is lost.
    Excision,
    /// Homology-directed repair from a donor.
    Hdr {
        /// Shortest arm accepted.
        min_arm: usize,
    },
}

/// What the repair leaves.
#[derive(Debug, Clone, PartialEq)]
pub struct Outcome {
    pub part: Part,
    pub topology: Topology,
    /// How it was made, in words.
    pub description: String,
    pub notes: Vec<String>,
    /// Where the donor's own sequence sits in the product, for annotating it.
    pub inserted: Option<Range>,
}

/// Repair `m`, broken at `breaks`, and return the product.
pub fn repair(
    m: &Molecule,
    breaks: &[Break],
    repair: &Repair,
    donor: Option<&Molecule>,
) -> Result<Outcome, CrisprError> {
    let len = m.len();
    if len == 0 {
        return Err(CrisprError::Invalid("the molecule is empty".to_string()));
    }
    let circular = m.topology() == Topology::Circular;
    match repair {
        Repair::Precise => {
            let b = one(breaks)?;
            Ok(Outcome {
                part: extract(m, 0, len),
                topology: m.topology(),
                description: format!(
                    "the break at {} rejoined exactly: the sequence is unchanged",
                    b.at + 1
                ),
                notes: vec![
                    "a precise rejoin leaves the target intact, so the nuclease can cut it again"
                        .to_string(),
                ],
                inserted: None,
            })
        }
        Repair::Indel {
            delete_before,
            delete_after,
            insert,
        } => {
            let b = one(breaks)?;
            let removed = delete_before
                .checked_add(*delete_after)
                .ok_or_else(|| CrisprError::Invalid("the deletion is too large".to_string()))?;
            if removed >= len {
                return Err(CrisprError::Invalid(format!(
                    "deleting {removed} bases from a molecule of {len} leaves nothing"
                )));
            }
            let inserted = residues(insert)?;
            if removed == 0 && inserted.is_empty() {
                return Err(CrisprError::Invalid(
                    "the indel deletes and inserts nothing: use `precise` for an exact rejoin"
                        .to_string(),
                ));
            }
            let from = sub(b.at, *delete_before, len, circular).ok_or_else(|| {
                CrisprError::Invalid(format!(
                    "deleting {delete_before} bases before the break at {} runs off the start of \
                     this linear molecule",
                    b.at + 1
                ))
            })?;
            let to = add(b.at, *delete_after, len, circular).ok_or_else(|| {
                CrisprError::Invalid(format!(
                    "deleting {delete_after} bases after the break at {} runs off the end of this \
                     linear molecule",
                    b.at + 1
                ))
            })?;
            let kept = len - removed;
            let middle = Part {
                seq: inserted.clone(),
                features: Vec::new(),
            };
            // On a circle the product starts just after the break, so the new bases end the
            // sequence; on a linear molecule they sit between the two flanks.
            let (part, inserted_at) = if circular {
                let keep = extract(m, to, kept);
                let start = keep.seq.len();
                (keep.join(&middle), start)
            } else {
                let left = extract(m, 0, from);
                let start = left.seq.len();
                (left.join(&middle).join(&extract(m, to, len - to)), start)
            };
            let inserted_at = (!inserted.is_empty())
                .then(|| Range::new(inserted_at, inserted_at + inserted.len()));
            let mut notes = overhang_note(b);
            if removed > 0 && !inserted.is_empty() {
                notes.push(format!(
                    "{removed} bases lost and {} gained at the break",
                    inserted.len()
                ));
            }
            Ok(Outcome {
                part,
                topology: m.topology(),
                description: format!(
                    "{} at the break at {}{}",
                    describe_indel(*delete_before, *delete_after, inserted.len()),
                    b.at + 1,
                    b.guides
                        .first()
                        .map(|g| format!(" ({g})"))
                        .unwrap_or_default()
                ),
                notes,
                inserted: inserted_at,
            })
        }
        Repair::Mmej {
            pattern,
            min_microhomology,
            window,
        } => {
            // Microhomology-mediated end joining is a deletion with endpoints the sequence
            // chooses, so it is applied through the same path as any other indel.
            let b = one(breaks)?;
            let o = super::mmej::Options {
                min_microhomology: *min_microhomology,
                window: *window,
                count: super::mmej::MAX_PATTERNS,
            };
            let found = super::mmej::patterns(m, b.at, &o)?;
            let p = found.patterns.get(*pattern).ok_or_else(|| {
                CrisprError::Invalid(match found.found {
                    0 => format!(
                        "no microhomology of {} bases or more within {} of the break at {}: \
                         there is no deletion to predict here",
                        found.min_microhomology,
                        found.window,
                        b.at + 1
                    ),
                    n => format!(
                        "there are {n} predicted deletions, so there is no number {pattern}"
                    ),
                })
            })?;
            let (before, after, mh, length, frameshift) = (
                p.delete_before,
                p.delete_after,
                p.microhomology.clone(),
                p.deleted_length,
                p.frameshift,
            );
            let mut outcome = self::repair(
                m,
                breaks,
                &Repair::Indel {
                    delete_before: before,
                    delete_after: after,
                    insert: String::new(),
                },
                donor,
            )?;
            outcome.description = format!(
                "{length} bases lost between the two copies of {mh} at the break at {}{}",
                b.at + 1,
                if frameshift {
                    ", shifting the reading frame"
                } else {
                    ", keeping the reading frame"
                }
            );
            outcome.notes.extend(found.notes);
            Ok(outcome)
        }
        Repair::Excision => {
            let (first, second) = two(breaks)?;
            let (a, b) = (first.at, second.at);
            if a == b {
                return Err(CrisprError::Invalid(
                    "both guides cut in the same place, so there is nothing between them"
                        .to_string(),
                ));
            }
            let between = (b + len - a) % len;
            let (kept_from, kept_len, lost) = if circular {
                // Keep the longer arc; the shorter one is what the cell loses.
                if between * 2 <= len {
                    (b, len - between, between)
                } else {
                    (a, between, len - between)
                }
            } else {
                (0, 0, between)
            };
            let part = if circular {
                extract(m, kept_from, kept_len)
            } else {
                extract(m, 0, a).join(&extract(m, b, len - b))
            };
            if part.seq.is_empty() {
                return Err(CrisprError::Invalid(
                    "the excision would leave nothing".to_string(),
                ));
            }
            let mut notes = overhang_note(first);
            notes.extend(overhang_note(second));
            Ok(Outcome {
                part,
                topology: m.topology(),
                description: format!(
                    "{lost} bases between the breaks at {} and {} excised, and the ends joined ({})",
                    a + 1,
                    b + 1,
                    breaks
                        .iter()
                        .flat_map(|x| x.guides.iter().cloned())
                        .collect::<Vec<_>>()
                        .join(" and ")
                ),
                notes,
                inserted: None,
            })
        }
        Repair::Hdr { min_arm } => {
            let b = one(breaks)?;
            let donor = donor.ok_or_else(|| {
                CrisprError::Invalid("homology-directed repair needs a donor".to_string())
            })?;
            hdr(m, b, donor, *min_arm)
        }
    }
}

fn describe_indel(before: usize, after: usize, inserted: usize) -> String {
    let removed = before + after;
    match (removed, inserted) {
        (0, n) => format!("{n} bases inserted"),
        (d, 0) => format!("{d} bases deleted"),
        (d, n) => format!("{d} bases deleted and {n} inserted"),
    }
}

/// A warning where the break leaves an overhang, because end-joining resolves it and the
/// product may differ from the prediction by that much.
fn overhang_note(b: &Break) -> Vec<String> {
    match b.cut.overhang {
        Overhang::FivePrime { bases } | Overhang::ThreePrime { bases } => vec![format!(
            "the break at {} leaves a {bases}-base overhang: this product joins the top-strand \
             cut positions, and end-joining that fills in or chews back the overhang gives a \
             product differing by up to {bases} bases",
            b.at + 1
        )],
        _ => Vec::new(),
    }
}

fn one(breaks: &[Break]) -> Result<&Break, CrisprError> {
    match breaks {
        [b] => Ok(b),
        [] => Err(CrisprError::Invalid("nothing is cut".to_string())),
        more => Err(CrisprError::Invalid(format!(
            "this outcome needs one break, but {} guides cut: name one guide, or use `excision` \
             to lose the stretch between two",
            more.len()
        ))),
    }
}

fn two(breaks: &[Break]) -> Result<(&Break, &Break), CrisprError> {
    match breaks {
        [a, b] => Ok((a, b)),
        [] => Err(CrisprError::Invalid(
            "an excision needs two breaks, but nothing is cut".to_string(),
        )),
        [_] => Err(CrisprError::Invalid(
            "an excision needs two breaks, but only one guide cuts".to_string(),
        )),
        more => Err(CrisprError::Invalid(format!(
            "an excision needs two breaks, but {} were made",
            more.len()
        ))),
    }
}

fn residues(s: &str) -> Result<Vec<u8>, CrisprError> {
    let v: Vec<u8> = s
        .bytes()
        .filter(|b| !b.is_ascii_whitespace())
        .map(|b| b.to_ascii_uppercase())
        .collect();
    if let Some(&bad) = v
        .iter()
        .find(|b| !matches!(b, b'A' | b'C' | b'G' | b'T' | b'N'))
    {
        return Err(CrisprError::Invalid(format!(
            "'{}' isn't a DNA base",
            bad as char
        )));
    }
    Ok(v)
}

fn sub(at: usize, n: usize, len: usize, circular: bool) -> Option<usize> {
    if n <= at {
        Some(at - n)
    } else if circular {
        len.checked_sub(n - at)
    } else {
        None
    }
}

fn add(at: usize, n: usize, len: usize, circular: bool) -> Option<usize> {
    let raw = at.checked_add(n)?;
    if raw <= len {
        Some(if circular && raw == len { 0 } else { raw })
    } else if circular {
        Some(raw % len)
    } else {
        None
    }
}

/// Where a donor's homology arms sit on the target.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Arms {
    /// Left arm: target `[left..left + left_len)`, donor `[0..left_len)`.
    left: usize,
    left_len: usize,
    /// Right arm: target ends at `right` (exclusive), donor `[donor_len - right_len..]`.
    right: usize,
    right_len: usize,
    /// The donor was found reverse-complemented.
    flipped: bool,
}

fn hdr(m: &Molecule, b: &Break, donor: &Molecule, min_arm: usize) -> Result<Outcome, CrisprError> {
    let len = m.len();
    let circular = m.topology() == Topology::Circular;
    let min_arm = min_arm.max(ARM_SEED);
    if donor.len() < min_arm.saturating_mul(2) {
        return Err(CrisprError::Invalid(format!(
            "the donor is {} bases: too short for two arms of {min_arm}",
            donor.len()
        )));
    }
    let target = m.seq().as_bytes();
    let forward = donor.seq().as_bytes().to_vec();
    let reversed = crate::cloning::revcomp(&forward);
    let mut found: Vec<Arms> = Vec::new();
    for (flipped, d) in [(false, &forward), (true, &reversed)] {
        if let Some(a) = find_arms(target, d, len, circular, min_arm, flipped)? {
            found.push(a);
        }
    }
    let mut arms = match found.as_slice() {
        [a] => *a,
        [a, _] => *a, // The donor matches either way round: the forward one is the intended.
        [] => {
            return Err(CrisprError::Invalid(format!(
                "the donor's ends don't both match this construct: no homology arm of at least \
                 {min_arm} bases was found at one or both ends. \
                 Check the donor is the right way round and that its arms match this construct \
                 exactly"
            )));
        }
        _ => {
            return Err(CrisprError::Invalid(
                "the donor matches this construct in more than one way".to_string(),
            ));
        }
    };
    // Each arm is extended as far as the sequence matches, so where a cassette's first base
    // happens to equal the target's base at the junction the left arm claims it and the two
    // arms overlap. The shared base is real homology either way, so give it to the right arm
    // and shorten the left one: the product is the same, and the arms stay consistent.
    let span = match (arms.right + len - arms.left) % len.max(1) {
        0 => len,
        n => n,
    };
    let total = arms.left_len.saturating_add(arms.right_len);
    if total > span {
        let overlap = total - span;
        arms.left_len = arms.left_len.checked_sub(overlap).ok_or_else(|| {
            CrisprError::Invalid(
                "the donor's two homology arms cover the same stretch of this construct"
                    .to_string(),
            )
        })?;
    }
    if arms.left_len < min_arm || arms.right_len < min_arm {
        return Err(CrisprError::Invalid(format!(
            "the homology arms are {} and {} bases: both must be at least {min_arm}",
            arms.left_len, arms.right_len
        )));
    }
    // The stretch of the target the donor replaces, between the arms' inner edges.
    let inner_left = (arms.left + arms.left_len) % len.max(1);
    let inner_right = arms.right.checked_sub(arms.right_len).ok_or_else(|| {
        CrisprError::Invalid("the donor's right arm runs past the start".to_string())
    })? % len.max(1);
    // The break must lie inside the stretch the donor covers, or repair isn't templated.
    let covered = Range::new(arms.left, arms.right % len.max(1));
    if !covers(covered, b.at, len) {
        return Err(CrisprError::Invalid(format!(
            "the break at {} isn't inside the stretch the donor covers ({}..{}): \
             homology-directed repair falls off steeply with distance from the break",
            b.at + 1,
            arms.left + 1,
            arms.right
        )));
    }
    let donor_len = forward.len();
    let middle_len = donor_len
        .checked_sub(arms.left_len + arms.right_len)
        .ok_or_else(|| CrisprError::Invalid("the donor's arms overlap each other".to_string()))?;
    let source = if arms.flipped {
        reversed_molecule(donor)?
    } else {
        donor.clone()
    };
    let middle = extract(&source, arms.left_len, middle_len);
    let replaced = (inner_right + len - inner_left) % len.max(1);
    let (part, inserted_at) = if circular {
        let keep = extract(m, inner_right, len - replaced);
        let start = keep.seq.len();
        let joined = keep.join(&middle);
        (joined, Range::new(start, start + middle_len))
    } else {
        let left = extract(m, 0, inner_left);
        let right = extract(m, inner_right, len.saturating_sub(inner_right));
        let start = left.seq.len();
        (
            left.join(&middle).join(&right),
            Range::new(start, start + middle_len),
        )
    };
    let mut notes = Vec::new();
    if arms.flipped {
        notes.push(
            "the donor matched the other way round, so it was reverse-complemented".to_string(),
        );
    }
    if middle_len == 0 {
        notes.push(
            "the donor carries no sequence of its own between its arms: this repair only \
             removes what lay between them"
                .to_string(),
        );
    }
    notes.push(format!(
        "homology arms of {} and {} bases, with the break {} bases inside the left arm's end",
        arms.left_len,
        arms.right_len,
        gap(b.at, inner_left, len, circular)
    ));
    Ok(Outcome {
        part,
        topology: m.topology(),
        description: format!(
            "{} bases of {} knocked in at the break at {}, replacing {replaced} bases, between \
             homology arms of {} and {}",
            middle_len,
            donor.name(),
            b.at + 1,
            arms.left_len,
            arms.right_len
        ),
        notes,
        inserted: Some(inserted_at),
    })
}

/// `m` reverse-complemented, features and all.
fn reversed_molecule(m: &Molecule) -> Result<Molecule, CrisprError> {
    let mut out = m.clone();
    out.reverse_complement()?;
    Ok(out)
}

/// Whether `pos` is inside `r` (treated as running from start to end along the top strand).
fn covers(r: Range, pos: usize, len: usize) -> bool {
    if r.start == r.end {
        return pos == r.start;
    }
    r.contains(pos, len) || pos == r.end
}

/// Find where a donor's two ends sit on the target, extending each match as far as it goes.
fn find_arms(
    target: &[u8],
    donor: &[u8],
    len: usize,
    circular: bool,
    min_arm: usize,
    flipped: bool,
) -> Result<Option<Arms>, CrisprError> {
    let seed = ARM_SEED.min(min_arm);
    let (Some(head), Some(tail)) = (
        donor.get(..seed),
        donor.len().checked_sub(seed).and_then(|i| donor.get(i..)),
    ) else {
        return Ok(None);
    };
    let at = |i: usize| -> Option<u8> {
        if circular {
            target.get(i % len.max(1)).copied()
        } else {
            target.get(i).copied()
        }
    };
    let matches_at = |start: usize, pattern: &[u8]| -> bool {
        pattern
            .iter()
            .enumerate()
            .all(|(k, &p)| at(start + k).is_some_and(|b| b.eq_ignore_ascii_case(&p)))
    };
    let starts = if circular {
        len
    } else {
        len.saturating_sub(seed).saturating_add(1)
    };
    // The left arm: where the donor's first bases sit, extended 3'-ward.
    let mut left: Vec<(usize, usize)> = Vec::new();
    for s in 0..starts {
        if !matches_at(s, head) {
            continue;
        }
        let mut n = seed;
        while n < donor.len()
            && n < len
            && donor
                .get(n)
                .zip(at(s + n))
                .is_some_and(|(&d, b)| b.eq_ignore_ascii_case(&d))
        {
            n += 1;
        }
        left.push((s, n));
        if left.len() > 8 {
            break;
        }
    }
    // The right arm: where the donor's last bases sit, extended 5'-ward.
    let mut right: Vec<(usize, usize)> = Vec::new();
    for s in 0..starts {
        if !matches_at(s, tail) {
            continue;
        }
        let end = s + seed;
        let mut n = seed;
        while n < donor.len()
            && n < len
            && donor
                .len()
                .checked_sub(n + 1)
                .zip(end.checked_sub(n + 1))
                .and_then(|(di, ti)| donor.get(di).zip(at(ti)))
                .is_some_and(|(&d, b)| b.eq_ignore_ascii_case(&d))
        {
            n += 1;
        }
        right.push((end, n));
        if right.len() > 8 {
            break;
        }
    }
    let long_left: Vec<&(usize, usize)> = left.iter().filter(|(_, n)| *n >= min_arm).collect();
    let long_right: Vec<&(usize, usize)> = right.iter().filter(|(_, n)| *n >= min_arm).collect();
    match (long_left.as_slice(), long_right.as_slice()) {
        ([(ls, ln)], [(re, rn)]) => Ok(Some(Arms {
            left: *ls,
            left_len: *ln,
            right: *re,
            right_len: *rn,
            flipped,
        })),
        ([], _) | (_, []) => Ok(None),
        _ => Err(CrisprError::Invalid(
            "the donor's arms match this construct in more than one place, so where it would \
             land is ambiguous"
                .to_string(),
        )),
    }
}

/// Whether the product can still be cut by the same nuclease at the same spacer: an edit that
/// leaves the target intact is cut again.
pub fn still_a_target(
    product: &Molecule,
    n: &Nuclease,
    spacer: &str,
) -> Result<Vec<Range>, CrisprError> {
    let o = super::guide::Options {
        spacer_len: Some(spacer.chars().count()),
        count: super::guide::MAX_COUNT,
        u6: false,
        ..super::guide::Options::default()
    };
    if !n.accepts_spacer(spacer.chars().count()) || product.len() < spacer.chars().count() + 4 {
        return Ok(Vec::new());
    }
    let report = super::guide::candidates(product, n, &o)?;
    Ok(report
        .candidates
        .iter()
        .filter(|c| c.spacer.eq_ignore_ascii_case(spacer))
        .map(|c| c.protospacer)
        .collect())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::crispr::guide::{Options, candidates};
    use crate::crispr::nuclease::lookup;
    use snappiesnap_doc::{Alphabet, NewFeature, Segment, Seq};

    fn mol(name: &str, s: &str, topology: Topology) -> Molecule {
        Molecule::new(name, Seq::new(Alphabet::Dna, s).unwrap(), topology).unwrap()
    }

    /// The guide whose spacer is `spacer`, found on `m`.
    fn guide_for(m: &Molecule, n: &Nuclease, spacer: &str, name: &str) -> Candidate {
        let o = Options {
            spacer_len: Some(spacer.len()),
            count: 500,
            u6: false,
            ..Options::default()
        };
        candidates(m, n, &o)
            .unwrap()
            .candidates
            .into_iter()
            .find(|c| c.spacer == spacer)
            .unwrap_or_else(|| panic!("{name}: {spacer} is not a target"))
    }

    fn cut_at(m: &Molecule, n: &Nuclease, spacers: &[&str]) -> CutReport {
        let cands: Vec<Candidate> = spacers.iter().map(|s| guide_for(m, n, s, "g")).collect();
        let guides: Vec<Guide<'_>> = cands
            .iter()
            .enumerate()
            .map(|(i, c)| Guide {
                name: format!("g{}", i + 1),
                candidate: c,
            })
            .collect();
        cut(m, n, &guides).unwrap()
    }

    /// A linear construct whose SpCas9 cut at 57 falls between two copies of TTACGTCA, one
    /// ending at the cut and one starting nine bases past it.
    fn microhomology_construct() -> Molecule {
        mol(
            "mh",
            "TTAGTTGTGCCGCAGCGAAGTAGTGCTTGAAATATGCGACCAGCTGATCTTACGTCAACCAGGCCCTTACGTCACCCTAAGTAGGAGCGTATGCGCCCAGTAA",
            Topology::Linear,
        )
    }

    #[test]
    fn microhomology_repair_applies_the_deletion_the_sequence_predicts() {
        let m = microhomology_construct();
        let n = lookup("SpCas9").unwrap();
        let report = cut_at(&m, n, &["CAGCTGATCTTACGTCAACC"]);
        assert_eq!(report.breaks.first().map(|b| b.at), Some(57));
        let out = self::repair(
            &m,
            &report.breaks,
            &Repair::Mmej {
                pattern: 0,
                min_microhomology: 6,
                window: 40,
            },
            None,
        )
        .unwrap();
        // The 17 bases between the end of the left copy and the end of the right one go,
        // keeping one copy of TTACGTCA.
        assert_eq!(text(&out.part).len(), 103 - 17);
        assert_eq!(
            text(&out.part),
            "TTAGTTGTGCCGCAGCGAAGTAGTGCTTGAAATATGCGACCAGCTGATCTTACGTCACCCTAAGTAGGAGCGTATGCGCCCAGTAA"
        );
        assert!(
            out.description.contains("17 bases lost"),
            "{}",
            out.description
        );
        assert!(out.description.contains("TTACGTCA"), "{}", out.description);
        assert!(
            out.description.contains("shifting the reading frame"),
            "{}",
            out.description
        );
        assert!(
            out.notes.iter().any(|n| n.contains("not a guarantee")),
            "{:?}",
            out.notes
        );
    }

    #[test]
    fn microhomology_repair_refuses_a_pattern_that_was_not_predicted() {
        let m = microhomology_construct();
        let n = lookup("SpCas9").unwrap();
        let report = cut_at(&m, n, &["CAGCTGATCTTACGTCAACC"]);
        let out_of_range = self::repair(
            &m,
            &report.breaks,
            &Repair::Mmej {
                pattern: 9_999,
                min_microhomology: 6,
                window: 40,
            },
            None,
        );
        assert!(
            matches!(out_of_range, Err(CrisprError::Invalid(_))),
            "{out_of_range:?}"
        );
        // And where there is no microhomology at all, it says that rather than deleting
        // something arbitrary.
        let none = self::repair(
            &m,
            &report.breaks,
            &Repair::Mmej {
                pattern: 0,
                min_microhomology: 20,
                window: 40,
            },
            None,
        );
        match none {
            Err(CrisprError::Invalid(e)) => {
                assert!(e.contains("no microhomology"), "{e}");
            }
            other => panic!("{other:?}"),
        }
    }

    /// Reverse complement, for building a reverse-strand target in a test.
    fn rc(s: &str) -> String {
        String::from_utf8_lossy(&crate::cloning::revcomp(s.as_bytes())).into_owned()
    }

    fn text(p: &Part) -> String {
        String::from_utf8_lossy(&p.seq).into_owned()
    }

    const PROTO: &str = "GCATCAGTACGTGCATTCAG";

    /// `n` bases of filler that don't repeat, so a homology arm drawn from them sits in
    /// exactly one place. Deterministic, so every run sees the same molecule.
    fn fill(n: usize, seed: u32) -> String {
        let mut x = seed.wrapping_mul(2_654_435_761).wrapping_add(1);
        (0..n)
            .map(|_| {
                x = x.wrapping_mul(1_103_515_245).wrapping_add(12_345);
                match (x >> 16) % 4 {
                    0 => 'A',
                    1 => 'C',
                    2 => 'G',
                    _ => 'T',
                }
            })
            .collect()
    }

    /// A circular plasmid with one SpCas9 target at a known place.
    fn plasmid() -> Molecule {
        let mut m = mol(
            "p",
            &format!("{}{PROTO}AGG{}", fill(100, 1), fill(200, 2)),
            Topology::Circular,
        );
        m.add_feature(NewFeature {
            color: None,
            name: "EGFP".into(),
            kind: "CDS".into(),
            strand: Strand::Forward,
            segments: vec![Segment {
                range: Range::new(90, 140),
            }],
            qualifiers: vec![],
        })
        .unwrap();
        m
    }

    #[test]
    fn a_blunt_break_opens_a_plasmid_into_one_fragment() {
        let m = plasmid();
        let n = lookup("SpCas9").unwrap();
        let r = cut_at(&m, n, &[PROTO]);
        assert_eq!(r.breaks.len(), 1);
        // The protospacer starts at 100, so the blunt cut is 3 before its end at 120.
        assert_eq!(r.breaks.first().map(|b| b.at), Some(117));
        assert!(r.linearised);
        assert_eq!(r.fragments.len(), 1, "one cut opens a circle");
        assert_eq!(r.fragments.first().map(|f| f.length), Some(m.len()));
        assert_eq!(
            r.fragments.first().map(|f| f.left.clone()),
            Some(End::Blunt)
        );
        assert_eq!(
            r.fragments.first().and_then(|f| f.left_cut_by.clone()),
            Some("g1".to_string())
        );
    }

    #[test]
    fn cas12a_leaves_fragments_with_matching_overhangs() {
        let proto = "GCATCAGTACGTGCATTCAGTCA";
        let m = mol(
            "p",
            &format!("{}TTTA{proto}{}", fill(24, 3), fill(48, 4)),
            Topology::Circular,
        );
        let n = lookup("AsCas12a").unwrap();
        let r = cut_at(&m, n, &[proto]);
        let f = r.fragments.first().expect("one fragment");
        // A 5' overhang of 5 bases, and the two ends of an opened circle are the same end.
        assert_eq!(f.left, f.right, "the opened circle's ends re-anneal");
        assert!(
            matches!(&f.left, End::Overhang5(s) if s.len() == 5),
            "{:?}",
            f.left
        );
    }

    #[test]
    fn a_precise_rejoin_changes_nothing() {
        let m = plasmid();
        let n = lookup("SpCas9").unwrap();
        let r = cut_at(&m, n, &[PROTO]);
        let out = repair(&m, &r.breaks, &Repair::Precise, None).unwrap();
        assert_eq!(text(&out.part), m.seq().as_str());
        assert_eq!(out.topology, Topology::Circular);
        assert!(out.notes.iter().any(|x| x.contains("cut it again")));
    }

    #[test]
    fn an_indel_deletes_and_inserts_at_the_break() {
        let m = plasmid();
        let n = lookup("SpCas9").unwrap();
        let r = cut_at(&m, n, &[PROTO]);
        let at = r.breaks.first().unwrap().at;

        // A pure deletion after the break.
        let out = repair(
            &m,
            &r.breaks,
            &Repair::Indel {
                delete_before: 0,
                delete_after: 4,
                insert: String::new(),
            },
            None,
        )
        .unwrap();
        assert_eq!(out.part.seq.len(), m.len() - 4);
        let expected: String = {
            let s = m.seq().as_str();
            format!("{}{}", &s[at + 4..], &s[..at])
        };
        assert_eq!(
            text(&out.part),
            expected,
            "the product starts after the break"
        );

        // A deletion either side plus an insertion.
        let out = repair(
            &m,
            &r.breaks,
            &Repair::Indel {
                delete_before: 3,
                delete_after: 2,
                insert: "TTT".into(),
            },
            None,
        )
        .unwrap();
        assert_eq!(out.part.seq.len(), m.len() - 5 + 3);
        assert!(text(&out.part).ends_with("TTT"));
        assert_eq!(out.inserted.map(|r| r.len_on(out.part.seq.len())), Some(3));

        // Deleting everything is refused, not wrapped round.
        assert!(
            repair(
                &m,
                &r.breaks,
                &Repair::Indel {
                    delete_before: m.len(),
                    delete_after: 1,
                    insert: String::new()
                },
                None
            )
            .is_err()
        );
        // So is an indel that does nothing.
        assert!(
            repair(
                &m,
                &r.breaks,
                &Repair::Indel {
                    delete_before: 0,
                    delete_after: 0,
                    insert: String::new()
                },
                None
            )
            .is_err()
        );
        // And a base that isn't DNA.
        assert!(
            repair(
                &m,
                &r.breaks,
                &Repair::Indel {
                    delete_before: 0,
                    delete_after: 0,
                    insert: "ACGZ".into()
                },
                None
            )
            .is_err()
        );
    }

    #[test]
    fn an_indel_on_a_linear_molecule_keeps_both_flanks() {
        let m = mol(
            "l",
            &format!("{}{PROTO}AGG{}", fill(24, 5), fill(24, 6)),
            Topology::Linear,
        );
        let n = lookup("SpCas9").unwrap();
        let r = cut_at(&m, n, &[PROTO]);
        let at = r.breaks.first().unwrap().at;
        let out = repair(
            &m,
            &r.breaks,
            &Repair::Indel {
                delete_before: 2,
                delete_after: 2,
                insert: "GG".into(),
            },
            None,
        )
        .unwrap();
        let s = m.seq().as_str();
        assert_eq!(
            text(&out.part),
            format!("{}GG{}", &s[..at - 2], &s[at + 2..])
        );
        assert_eq!(out.topology, Topology::Linear);
        // Running off the end is refused rather than wrapped.
        assert!(
            repair(
                &m,
                &r.breaks,
                &Repair::Indel {
                    delete_before: at + 1,
                    delete_after: 0,
                    insert: String::new()
                },
                None
            )
            .is_err()
        );
    }

    #[test]
    fn an_indel_works_across_the_origin() {
        // The break sits two bases into the molecule, so deleting before it wraps.
        let m = mol(
            "p",
            &format!("CAGAGG{}GCATCAGTACGTGCATT", fill(48, 7)),
            Topology::Circular,
        );
        let n = lookup("SpCas9").unwrap();
        let r = cut_at(&m, n, &[PROTO]);
        let at = r.breaks.first().unwrap().at;
        assert_eq!(at, 0, "the cut lands on the origin");
        let out = repair(
            &m,
            &r.breaks,
            &Repair::Indel {
                delete_before: 3,
                delete_after: 1,
                insert: String::new(),
            },
            None,
        )
        .unwrap();
        assert_eq!(out.part.seq.len(), m.len() - 4);
        // The three bases before the origin and the one after it are the ones lost.
        let s = m.seq().as_str();
        assert_eq!(text(&out.part), s[1..s.len() - 3].to_string());
    }

    #[test]
    fn two_guides_excise_the_stretch_between_them() {
        let second = "GTCAGACTGATCGTACGGAT";
        let m = mol(
            "p",
            &format!(
                "{}{PROTO}AGG{}{second}TGG{}",
                fill(24, 8),
                fill(24, 9),
                fill(72, 10)
            ),
            Topology::Circular,
        );
        let n = lookup("SpCas9").unwrap();
        let r = cut_at(&m, n, &[PROTO, second]);
        assert_eq!(r.breaks.len(), 2);
        assert_eq!(r.fragments.len(), 2);
        let (a, b) = (r.breaks[0].at, r.breaks[1].at);
        let out = repair(&m, &r.breaks, &Repair::Excision, None).unwrap();
        // The shorter arc between the two cuts is what is lost.
        let between = b - a;
        assert_eq!(out.part.seq.len(), m.len() - between.min(m.len() - between));
        assert!(out.description.contains("excised"));

        // One break is not an excision.
        let one = cut_at(&m, n, &[PROTO]);
        assert!(repair(&m, &one.breaks, &Repair::Excision, None).is_err());
    }

    #[test]
    fn excision_on_a_linear_molecule_joins_the_flanks() {
        let second = "GTCAGACTGATCGTACGGAT";
        let m = mol(
            "l",
            &format!(
                "{}{PROTO}AGG{}{second}TGG{}",
                fill(24, 11),
                fill(24, 12),
                fill(24, 13)
            ),
            Topology::Linear,
        );
        let n = lookup("SpCas9").unwrap();
        let r = cut_at(&m, n, &[PROTO, second]);
        let (a, b) = (r.breaks[0].at, r.breaks[1].at);
        let out = repair(&m, &r.breaks, &Repair::Excision, None).unwrap();
        let s = m.seq().as_str();
        assert_eq!(text(&out.part), format!("{}{}", &s[..a], &s[b..]));
    }

    /// A donor: `arm` bases of the target either side of the break, with `cassette` between.
    fn donor_for(m: &Molecule, at: usize, arm: usize, cassette: &str) -> Molecule {
        let s = m.seq().as_str();
        let left = &s[at - arm..at];
        let right = &s[at..at + arm];
        mol(
            "donor",
            &format!("{left}{cassette}{right}"),
            Topology::Linear,
        )
    }

    #[test]
    fn hdr_knocks_a_cassette_in_at_the_break() {
        let m = plasmid();
        let n = lookup("SpCas9").unwrap();
        let r = cut_at(&m, n, &[PROTO]);
        let at = r.breaks.first().unwrap().at;
        let cassette = "GGGGCCCCGGGGCCCCTTTT";
        let d = donor_for(&m, at, 30, cassette);
        let out = repair(
            &m,
            &r.breaks,
            &Repair::Hdr {
                min_arm: DEFAULT_MIN_ARM,
            },
            Some(&d),
        )
        .unwrap();
        // The product is the plasmid with the cassette in it, and nothing else changed.
        assert_eq!(out.part.seq.len(), m.len() + cassette.len());
        let product = text(&out.part);
        // The product is circular, so the cassette may sit across the start of the string.
        let twice = format!("{product}{product}");
        assert!(twice.contains(cassette), "the cassette is in the product");
        assert_eq!(
            twice
                .replacen(cassette, "", 1)
                .len()
                .saturating_sub(product.len()),
            m.len(),
            "the rest of the plasmid is unchanged"
        );
        // And what is left, read round the circle, is the plasmid it started as.
        let without = twice.replacen(cassette, "", 1);
        assert!(
            without.contains(m.seq().as_str()),
            "the plasmid reads as it did before"
        );
    }

    #[test]
    fn hdr_takes_the_donor_the_other_way_round() {
        let m = plasmid();
        let n = lookup("SpCas9").unwrap();
        let r = cut_at(&m, n, &[PROTO]);
        let at = r.breaks.first().unwrap().at;
        let cassette = "GGGGCCCCGGGGCCCCTTTT";
        let forward = donor_for(&m, at, 30, cassette);
        let mut flipped = forward.clone();
        flipped.reverse_complement().unwrap();
        let out = repair(
            &m,
            &r.breaks,
            &Repair::Hdr {
                min_arm: DEFAULT_MIN_ARM,
            },
            Some(&flipped),
        )
        .unwrap();
        assert_eq!(out.part.seq.len(), m.len() + cassette.len());
        let p = text(&out.part);
        assert!(format!("{p}{p}").contains(cassette));
        assert!(out.notes.iter().any(|x| x.contains("other way round")));
    }

    #[test]
    fn hdr_refuses_a_donor_it_cannot_place() {
        let m = plasmid();
        let n = lookup("SpCas9").unwrap();
        let r = cut_at(&m, n, &[PROTO]);
        let at = r.breaks.first().unwrap().at;
        let hdr = Repair::Hdr {
            min_arm: DEFAULT_MIN_ARM,
        };
        let why = |d: &Molecule| match repair(&m, &r.breaks, &hdr, Some(d)) {
            Err(CrisprError::Invalid(e)) => e,
            other => panic!("expected a refusal, got {other:?}"),
        };

        // No donor at all.
        assert!(repair(&m, &r.breaks, &hdr, None).is_err());
        // Arms too short.
        assert!(why(&donor_for(&m, at, 16, "GGGGCCCC")).contains("arm"));
        // A donor of unrelated sequence.
        let unrelated = mol("d", &"ACGTACGTAC".repeat(12), Topology::Linear);
        assert!(why(&unrelated).contains("don't both match"));
        // A donor whose arms sit far from the break: homology is real but the break isn't in it.
        let far = {
            let s = m.seq().as_str();
            let o = at + 100;
            mol(
                "far",
                &format!("{}GGGGCCCCGGGG{}", &s[o..o + 30], &s[o + 30..o + 60]),
                Topology::Linear,
            )
        };
        let e = why(&far);
        assert!(
            e.contains("isn't inside the stretch the donor covers"),
            "{e}"
        );
        // A donor that is all homology arm and nothing else, placed twice in the molecule, is
        // ambiguous: FILL repeats, so arms made of it match in several places.
        // A donor whose two arms are the same stretch of the target matches ambiguously.
        let s = m.seq().as_str();
        let twice = mol(
            "rep",
            &format!("{}GGGGCCCCGGGG{}", &s[at - 30..at], &s[at - 30..at]),
            Topology::Linear,
        );
        assert!(repair(&m, &r.breaks, &hdr, Some(&twice)).is_err());
    }

    #[test]
    fn hdr_replaces_the_stretch_between_the_arms() {
        // Arms that sit apart, so the donor replaces what lies between them.
        let m = plasmid();
        let n = lookup("SpCas9").unwrap();
        let r = cut_at(&m, n, &[PROTO]);
        let at = r.breaks.first().unwrap().at;
        let s = m.seq().as_str();
        let cassette = "GGGGCCCCGGGGCCCCTTTT";
        // Left arm ends 5 before the break, right arm starts 5 after it: 10 bases replaced.
        let d = mol(
            "d",
            &format!("{}{cassette}{}", &s[at - 35..at - 5], &s[at + 5..at + 35]),
            Topology::Linear,
        );
        let out = repair(
            &m,
            &r.breaks,
            &Repair::Hdr {
                min_arm: DEFAULT_MIN_ARM,
            },
            Some(&d),
        )
        .unwrap();
        // 10 bases of the target lie between the arms and are replaced by the cassette.
        // Where the cassette's first base happens to match the target at the junction, that
        // base counts as homology instead, so assert the product, which is the same either way.
        assert_eq!(out.part.seq.len(), m.len() - 10 + cassette.len());
        let p = text(&out.part);
        assert!(format!("{p}{p}").contains(cassette));
    }

    #[test]
    fn a_product_that_is_still_a_target_is_reported() {
        let m = plasmid();
        let n = lookup("SpCas9").unwrap();
        let r = cut_at(&m, n, &[PROTO]);
        // A precise rejoin leaves the target intact.
        let out = repair(&m, &r.breaks, &Repair::Precise, None).unwrap();
        let product = crate::cloning::assemble(&[out.part], Topology::Circular, "x").unwrap();
        assert_eq!(still_a_target(&product, n, PROTO).unwrap().len(), 1);
        // An indel through the protospacer destroys it.
        let out = repair(
            &m,
            &r.breaks,
            &Repair::Indel {
                delete_before: 6,
                delete_after: 0,
                insert: String::new(),
            },
            None,
        )
        .unwrap();
        let product = crate::cloning::assemble(&[out.part], Topology::Circular, "x").unwrap();
        assert!(still_a_target(&product, n, PROTO).unwrap().is_empty());
    }

    #[test]
    fn two_nickases_on_opposite_strands_make_one_break() {
        // Two protospacers on opposite strands, close together.
        // A second target on the bottom strand: its PAM (CCA, read as TGG on that strand)
        // comes before the reverse complement of its protospacer along the top strand.
        let second = "GCATTCAGTCAGACTGATCG";
        let seq = format!(
            "{}{PROTO}AGGACGTCCA{}{}",
            fill(24, 14),
            rc(second),
            fill(24, 15)
        );
        let m = mol("p", &seq, Topology::Circular);
        let n = lookup("SpCas9-D10A").unwrap();
        let a = guide_for(&m, n, PROTO, "a");
        let b = guide_for(&m, n, second, "b");
        assert_ne!(a.strand, b.strand, "the two guides are on opposite strands");
        let guides = vec![
            Guide {
                name: "nickA".into(),
                candidate: &a,
            },
            Guide {
                name: "nickB".into(),
                candidate: &b,
            },
        ];
        let r = cut(&m, n, &guides).unwrap();
        assert_eq!(r.breaks.len(), 1, "the pair makes one break");
        assert_eq!(r.lone_nicks.len(), 0);
        assert_eq!(r.breaks[0].guides.len(), 2);
        assert!(r.notes.iter().any(|x| x.contains("one break")));

        // A single nickase on its own does not break the molecule.
        let alone = vec![Guide {
            name: "nickA".into(),
            candidate: &a,
        }];
        let r = cut(&m, n, &alone).unwrap();
        assert_eq!(r.breaks.len(), 0);
        assert_eq!(r.lone_nicks.len(), 1);
        assert!(r.fragments.is_empty(), "a nick leaves the molecule whole");
        assert!(r.notes.iter().any(|x| x.contains("isn't broken")));
    }

    #[test]
    fn a_nuclease_that_does_not_cut_breaks_nothing() {
        let m = plasmid();
        let n = lookup("dSpCas9").unwrap();
        let c = guide_for(&m, n, PROTO, "d");
        let r = cut(
            &m,
            n,
            &[Guide {
                name: "g".into(),
                candidate: &c,
            }],
        )
        .unwrap();
        assert!(r.breaks.is_empty() && r.fragments.is_empty());
        assert!(r.notes.iter().any(|x| x.contains("only binds")));
        assert!(repair(&m, &r.breaks, &Repair::Precise, None).is_err());
    }

    #[test]
    fn hostile_repairs_do_not_panic() {
        let n = lookup("SpCas9").unwrap();
        for (seq, topo) in [
            ("", Topology::Linear),
            ("A", Topology::Circular),
            (PROTO, Topology::Circular),
        ] {
            let m = mol("x", seq, topo);
            let fake = Break {
                guides: vec!["g".into()],
                cut: CutSite {
                    top: Some(0),
                    bottom: Some(0),
                    overhang: Overhang::Blunt,
                    outside: false,
                },
                at: 0,
                protospacers: vec![Range::new(0, 0)],
                strands: vec![Strand::Forward],
            };
            for r in [
                Repair::Precise,
                Repair::Excision,
                Repair::Indel {
                    delete_before: usize::MAX,
                    delete_after: usize::MAX,
                    insert: "A".into(),
                },
                Repair::Indel {
                    delete_before: 0,
                    delete_after: 1,
                    insert: String::new(),
                },
                Repair::Hdr { min_arm: 0 },
                Repair::Hdr {
                    min_arm: usize::MAX,
                },
            ] {
                let _ = repair(&m, std::slice::from_ref(&fake), &r, Some(&m));
                let _ = repair(&m, &[], &r, None);
                let _ = repair(&m, &[fake.clone(), fake.clone()], &r, Some(&m));
            }
            let _ = still_a_target(&m, n, PROTO);
            let _ = still_a_target(&m, n, "");
        }
    }
}
