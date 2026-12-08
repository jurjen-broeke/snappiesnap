//! Searching a space the user chooses for the other places a guide could cut.
//!
//! # What this is, and what it is not
//!
//! A real off-target analysis needs the genome being edited. SnappieSnap ships no genomes and
//! must not, so the search space is **explicit and chosen by the caller**: the molecules open
//! in tabs, or a FASTA or GenBank file pointed at. Every report carries a [`SpaceSummary`]
//! saying what was actually searched and how many bases it held, because a specificity score
//! computed against one plasmid is not a genome-wide claim, and a number printed without that
//! context will be read as one.
//!
//! # How the search works
//!
//! Every PAM occurrence in the space, on either strand, is a possible cut site. The
//! protospacer beside it is compared with the spacer position by position over the 4-bit IUPAC
//! base sets of [`crate::search`]; a position counts as a mismatch when the two base sets do
//! not overlap. A site is reported when it differs in at most `max_mismatches` positions
//! (default [`DEFAULT_MISMATCHES`]). Protospacers containing anything but A, C, G or T are
//! skipped and counted: a run of `N` in an assembly would otherwise match everything.
//!
//! Bulges (a DNA or RNA loop-out, which some guides tolerate) are **not** searched. The report
//! says so rather than letting their absence read as their absence in the lab.
//!
//! # Scoring
//!
//! Two numbers are always available and need no dataset: how many positions differ, and which
//! ones. Which ones matters more than how many — Cas9 tolerates mismatches at the PAM-distal
//! end far better than in the PAM-proximal seed (Jinek M. et al. (2012) Science 337:816-821;
//! Hsu P. D. et al. (2013) Nat. Biotechnol. 31:827-832) — so each hit reports its mismatch
//! positions twice, counted from the 5' end of the spacer and counted out from the PAM, and
//! flags whether any falls in the [`SEED`]-base PAM-proximal seed.
//!
//! On top of that, for 20-base spacers on a nuclease whose PAM is 3' of the protospacer
//! (SpCas9 and its PAM variants), each hit gets the **MIT/Hsu score** of Hsu P. D. et al.
//! (2013) Nat. Biotechnol. 31:827-832: the product of the per-position mismatch weights
//! published there, a term for how spread out the mismatches are, and a 1/m² penalty for their
//! number (see [`mit_hit_score`]). The guide's **specificity** aggregates those over the
//! off-targets found, as `100 x 100/(100 + Σ)`, the form the MIT server used: 100 % is a guide
//! with nothing else to cut in the space searched.
//!
//! Honesty about that table: the twenty weights are those published by Hsu et al. and used by
//! every implementation of this score, but they come from a supplementary table this
//! implementation could not obtain directly, so they are reproduced from the agreement between
//! independent published implementations. That is why the mismatch count and positions, which
//! depend on no dataset at all, are reported beside every score, and why the score is `None`
//! for any nuclease or spacer length the published weights do not cover rather than being
//! stretched to fit.
//!
//! The CFD score (Doench J. G. et al. (2016) Nat. Biotechnol. 34:184-191) is **not** computed:
//! its matrix is a supplementary table whose licence has not been settled, and SnappieSnap
//! vendors no dataset it cannot attribute. A note in the report says so, so its absence is
//! never mistaken for a perfect result.

use std::collections::BTreeSet;

use serde::Serialize;
use snappiesnap_doc::{Molecule, Range, Strand, Topology};

use super::CrisprError;
use super::guide::{is_acgt, overlapping, revcomp, span};
use super::nuclease::{Nuclease, PamSide};
use crate::search::{bases, complement};

/// Most mismatches a search may be asked to allow. Beyond this the hits are noise and the scan
/// is slow for nothing.
pub const MAX_MISMATCHES: usize = 6;
/// Mismatches allowed when the caller doesn't say.
pub const DEFAULT_MISMATCHES: usize = 4;
/// Most hits kept, however many were found.
pub const MAX_HITS: usize = 10_000;
/// Hits returned when the caller doesn't say.
pub const DEFAULT_HITS: usize = 200;
/// The PAM-proximal seed region, in bases: mismatches here are the ones that matter.
pub const SEED: usize = 12;
/// Most bases searched in one call, over the whole space.
pub const MAX_SPACE: usize = 500_000_000;
/// Spacer length the MIT/Hsu weights are published for.
const HSU_LEN: usize = 20;

/// Per-position mismatch weights of Hsu P. D. et al. (2013) Nat. Biotechnol. 31:827-832, from
/// the PAM-distal end of a 20-base spacer (index 0) to the PAM-proximal end (index 19). A
/// higher weight means a mismatch there costs more. See the module docs on their provenance.
const HSU_WEIGHTS: [f64; HSU_LEN] = [
    0.0, 0.0, 0.014, 0.0, 0.0, 0.395, 0.317, 0.0, 0.389, 0.079, 0.445, 0.508, 0.613, 0.851, 0.732,
    0.828, 0.615, 0.804, 0.685, 0.583,
];

/// What to search for.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Params {
    /// Positions that may differ from the spacer. Capped at [`MAX_MISMATCHES`].
    pub max_mismatches: usize,
    /// Hits returned, best (fewest mismatches) first. Capped at [`MAX_HITS`].
    pub max_hits: usize,
}

impl Default for Params {
    fn default() -> Self {
        Params {
            max_mismatches: DEFAULT_MISMATCHES,
            max_hits: DEFAULT_HITS,
        }
    }
}

/// One molecule of the search space, under the name the report will show.
#[derive(Debug, Clone, Copy)]
pub struct Target<'a> {
    pub name: &'a str,
    pub molecule: &'a Molecule,
}

/// Where a hit is.
#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct Locus {
    /// The molecule or record it was found in.
    pub source: String,
    /// The protospacer, in that molecule's top-strand coordinates; wraps on circular ones.
    pub range: Range,
    /// Which strand carries the protospacer and its PAM.
    pub strand: Strand,
}

/// One place the guide could cut.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct OffTarget {
    #[serde(rename = "where")]
    pub locus: Locus,
    /// The protospacer as read on its own strand, 5'->3', so it lines up with the spacer.
    pub protospacer: String,
    /// The PAM beside it, on the same strand.
    pub pam: String,
    /// How many positions differ.
    pub mismatches: usize,
    /// Which positions differ, 1-based from the 5' end of the spacer.
    pub positions: Vec<usize>,
    /// The same positions counted out from the PAM: 1 is the base nearest it.
    pub from_pam: Vec<usize>,
    /// Whether any mismatch falls in the PAM-proximal seed ([`SEED`] bases). A hit with none
    /// is the kind that cuts.
    pub in_seed: bool,
    /// The MIT/Hsu score of this site, 0-100, where available. See [`mit_hit_score`].
    pub score: Option<f64>,
    /// Features of the source molecule the protospacer overlaps.
    pub in_features: Vec<String>,
    /// Whether this is the guide's intended site: no mismatches at all.
    pub exact: bool,
}

/// What was searched. Printed beside every score, so a number is never read as a genome-wide
/// claim when the space was one plasmid.
#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct SpaceSummary {
    /// The molecules searched, by name.
    pub sources: Vec<String>,
    /// How many bases they hold in total.
    pub bases: usize,
    /// Set when the scan stopped at [`MAX_SPACE`] and part of the space was not searched.
    pub truncated: bool,
}

/// Everything one search found.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Report {
    /// The guide searched for, by the name the caller gave it.
    pub guide: String,
    pub spacer: String,
    pub nuclease: String,
    pub pam: String,
    pub max_mismatches: usize,
    /// The guide's aggregate specificity as a percentage, 0-100: `100 x 100/(100 + the sum of
    /// the off-target scores)`.
    /// `None` when the scores aren't available, or when the search was cut short and a partial
    /// sum would flatter the guide.
    pub specificity: Option<f64>,
    /// Hits, fewest mismatches first.
    pub hits: Vec<OffTarget>,
    /// How many were found before the list was cut to `max_hits`.
    pub found: usize,
    /// How many hits had 0, 1, 2 ... mismatches, indexed by that count.
    pub by_mismatches: Vec<usize>,
    /// Exact matches found: usually 1, the intended site.
    pub exact: usize,
    pub space: SpaceSummary,
    /// Set when the hit list was cut short.
    pub truncated: bool,
    /// Protospacers passed over because the sequence there isn't plain A/C/G/T.
    pub skipped_ambiguous: usize,
    pub notes: Vec<String>,
}

/// The MIT/Hsu score of one site, 0-100: how likely Cas9 is to cut it, given which positions
/// of a 20-base spacer differ.
///
/// `positions` are 1-based from the PAM-distal end, as Hsu P. D. et al. (2013)
/// Nat. Biotechnol. 31:827-832 number them. The score is the product of three terms:
///
/// 1. `∏ (1 - W[p])` over the mismatched positions, with `W` the published per-position
///    weights: a mismatch where Cas9 is tolerant costs little, one in the seed costs most.
/// 2. `1 / (((19 - d) / 19) × 4 + 1)`, where `d` is the mean distance between mismatches
///    (`(last - first) / (m - 1)`): mismatches spread along the spacer disrupt binding more
///    than mismatches side by side. For fewer than two mismatches this term is 1.
/// 3. `1 / m²` for `m` mismatches.
///
/// A perfect match scores 100. Returns `None` if a position is outside 1..=20.
pub fn mit_hit_score(positions: &[usize]) -> Option<f64> {
    let m = positions.len();
    let mut product = 1.0f64;
    for &p in positions {
        let w = HSU_WEIGHTS.get(p.checked_sub(1)?)?;
        product *= 1.0 - w;
    }
    let spread = if m < 2 {
        1.0
    } else {
        let (lo, hi) = (
            positions.iter().copied().min().unwrap_or(1),
            positions.iter().copied().max().unwrap_or(1),
        );
        // m >= 2 here, so the divisor is at least 1.
        let d = (hi.saturating_sub(lo)) as f64 / (m - 1) as f64;
        1.0 / (((19.0 - d) / 19.0) * 4.0 + 1.0)
    };
    let count = if m == 0 {
        1.0
    } else {
        1.0 / (m as f64 * m as f64)
    };
    Some((product * spread * count * 100.0).clamp(0.0, 100.0))
}

/// Search `space` for the places `spacer` could direct `n` to cut.
pub fn search(
    guide: &str,
    spacer: &str,
    n: &Nuclease,
    space: &[Target<'_>],
    p: &Params,
) -> Result<Report, CrisprError> {
    let spacer: Vec<u8> = spacer.bytes().map(|b| b.to_ascii_uppercase()).collect();
    if spacer.is_empty() || !spacer.iter().all(|b| is_acgt(*b)) {
        return Err(CrisprError::Invalid(
            "a spacer to search for is a sequence of A, C, G and T".to_string(),
        ));
    }
    let spacer_len = spacer.len();
    if !n.accepts_spacer(spacer_len) {
        return Err(CrisprError::Invalid(format!(
            "{} uses a spacer of {} to {} bases, not {spacer_len}",
            n.name, n.min_spacer, n.max_spacer
        )));
    }
    if space.is_empty() {
        return Err(CrisprError::Invalid(
            "name at least one molecule to search: off-targets are only ever found in a space \
             you choose"
                .to_string(),
        ));
    }
    let max_mismatches = p.max_mismatches.min(MAX_MISMATCHES);
    let max_hits = p.max_hits.clamp(1, MAX_HITS);
    // The spacer as base sets, so an ambiguity code in the space is compared properly.
    let wanted: Vec<u8> = spacer.iter().map(|&b| bases(b)).collect();

    let mut hits: Vec<OffTarget> = Vec::new();
    let mut by_mismatches = vec![0usize; max_mismatches + 1];
    let mut sources = Vec::new();
    let mut skipped_ambiguous = 0usize;
    let mut bases_seen = 0usize;
    let mut space_truncated = false;

    for t in space {
        sources.push(t.name.to_string());
        if space_truncated {
            continue;
        }
        let len = t.molecule.len();
        bases_seen = bases_seen.saturating_add(len);
        if bases_seen > MAX_SPACE {
            space_truncated = true;
            continue;
        }
        if !t.molecule.seq().alphabet().is_nucleotide() {
            continue;
        }
        scan(
            t,
            n,
            &wanted,
            spacer_len,
            max_mismatches,
            &mut hits,
            &mut by_mismatches,
            &mut skipped_ambiguous,
        )?;
    }

    let found = hits.len();
    // Fewest mismatches first, then by position, so the order never depends on how the hits
    // happened to be collected.
    hits.sort_by(|a, b| {
        a.mismatches
            .cmp(&b.mismatches)
            .then(a.locus.source.cmp(&b.locus.source))
            .then(a.locus.range.start.cmp(&b.locus.range.start))
            .then(a.protospacer.cmp(&b.protospacer))
    });
    let truncated = found > max_hits;
    hits.truncate(max_hits);
    let exact = by_mismatches.first().copied().unwrap_or(0);

    // Specificity only has a meaning when every off-target found could be scored and the
    // search ran to the end: a partial sum makes a guide look better than it is.
    let scorable = n.pam_side == PamSide::ThreePrime && spacer_len == HSU_LEN;
    let specificity = if !scorable || truncated || space_truncated {
        None
    } else {
        let sum: f64 = hits
            .iter()
            .filter(|h| !h.exact)
            .filter_map(|h| h.score)
            .sum();
        // Expressed as a percentage, so 100 is a guide with no off-target in the space.
        Some(10_000.0 / (100.0 + sum))
    };

    let mut notes = vec![
        "off-targets are only ever found in the space searched: this is not a genome-wide claim \
         unless a genome was searched"
            .to_string(),
    ];
    if !scorable {
        notes.push(format!(
            "no MIT/Hsu score: its weights are published for a 20-base spacer with the PAM 3' \
             of the protospacer, and this is a {spacer_len}-base spacer on {}. The mismatch \
             count and positions below need no such table",
            n.name
        ));
    }
    notes.push(
        "no CFD score: its matrix is a supplementary table whose licence is unsettled, so it is \
         not shipped"
            .to_string(),
    );
    notes.push(
        "bulges are not searched: only sites of the same length as the spacer are compared"
            .to_string(),
    );
    if exact == 0 {
        notes.push(
            "no exact match in the space searched: the guide's own site is somewhere else"
                .to_string(),
        );
    } else if exact > 1 {
        notes.push(format!(
            "{exact} exact matches: the guide cuts in more than one place in this space"
        ));
    }
    if truncated {
        notes.push(format!(
            "more than {max_hits} hits: the list was cut short, so the specificity is not given"
        ));
    }
    if space_truncated {
        notes.push(format!(
            "the space is larger than {MAX_SPACE} bases: the scan stopped and part of it was \
             not searched"
        ));
    }
    if skipped_ambiguous > 0 {
        notes.push(format!(
            "{skipped_ambiguous} sites were passed over: the sequence there has ambiguity codes \
             or gaps"
        ));
    }

    Ok(Report {
        guide: guide.to_string(),
        spacer: String::from_utf8_lossy(&spacer).to_string(),
        nuclease: n.name.clone(),
        pam: n.pam.clone(),
        max_mismatches,
        specificity,
        hits,
        found,
        by_mismatches,
        exact,
        space: SpaceSummary {
            sources,
            bases: bases_seen.min(MAX_SPACE),
            truncated: space_truncated,
        },
        truncated,
        skipped_ambiguous,
        notes,
    })
}

/// One place the nuclease's PAM occurs, with the protospacer beside it.
#[derive(Debug, Clone, Copy)]
pub(super) struct Site {
    /// The protospacer in top-strand coordinates; wraps on a circular molecule.
    pub range: Range,
    /// Where it starts in top-strand coordinates, which is where reading begins for a
    /// forward-strand site and where it ends for a reverse-strand one.
    pub start: usize,
    pub pam_range: Range,
    pub strand: Strand,
}

/// Call `f` for every place `n`'s PAM occurs in `m`, on either strand, with the protospacer of
/// `spacer_len` bases beside it. Stops when `f` says to.
///
/// This is the one place PAM sites are enumerated: the direct scan and
/// [`crate::crispr::index`] both walk a molecule through it, so an index can never find a
/// different set of sites from a scan of the same sequence.
pub(super) fn walk_sites(
    m: &Molecule,
    n: &Nuclease,
    spacer_len: usize,
    mut f: impl FnMut(Site) -> bool,
) {
    let len = m.len();
    let pam = n.pam.as_bytes();
    let pam_len = pam.len();
    if len < spacer_len.saturating_add(pam_len) {
        return;
    }
    let circular = m.topology() == Topology::Circular;
    let seq = m.seq().as_bytes();
    // The PAM as base sets, read along the top strand in each direction.
    let forward_pam: Vec<u8> = pam.iter().map(|&b| bases(b)).collect();
    let reverse_pam: Vec<u8> = pam.iter().rev().map(|&b| complement(b)).collect();
    let at =
        |i: usize| -> Option<u8> { seq.get(if circular { i % len.max(1) } else { i }).copied() };
    let starts = if circular {
        len
    } else {
        len.saturating_sub(pam_len).saturating_add(1)
    };
    for start in 0..starts {
        for strand in [Strand::Forward, Strand::Reverse] {
            let pattern = if strand == Strand::Forward {
                &forward_pam
            } else {
                &reverse_pam
            };
            if !pattern
                .iter()
                .enumerate()
                .all(|(i, &p)| at(start + i).is_some_and(|b| bases(b) & p != 0))
            {
                continue;
            }
            // The protospacer sits on the side of the PAM the nuclease says, which in
            // top-strand coordinates depends on the strand as well.
            let before = matches!(
                (strand, n.pam_side),
                (Strand::Forward, PamSide::ThreePrime) | (Strand::Reverse, PamSide::FivePrime)
            );
            let proto_start = if before {
                match super::guide::back(start, spacer_len, len, circular) {
                    Some(v) => v,
                    None => continue,
                }
            } else {
                let past = start.saturating_add(pam_len);
                if past < len {
                    past
                } else if circular {
                    past % len.max(1)
                } else {
                    continue;
                }
            };
            let (Some(range), Some(pam_range)) = (
                span(proto_start, spacer_len, len, circular),
                span(start, pam_len, len, circular),
            ) else {
                continue;
            };
            if !f(Site {
                range,
                start: proto_start,
                pam_range,
                strand,
            }) {
                return;
            }
        }
    }
}

/// The base of a protospacer at position `i` of the spacer, 5'->3' on its own strand, as a
/// base set; `None` where the sequence runs out.
pub(super) fn proto_base(
    seq: &[u8],
    len: usize,
    circular: bool,
    site: &Site,
    spacer_len: usize,
    i: usize,
) -> Option<u8> {
    let idx = if site.strand == Strand::Forward {
        site.start.checked_add(i)?
    } else {
        site.start
            .checked_add(spacer_len.checked_sub(1)?)?
            .checked_sub(i)?
    };
    let b = seq
        .get(if circular { idx % len.max(1) } else { idx })
        .copied()?;
    if !is_acgt(b) {
        return None;
    }
    Some(if site.strand == Strand::Forward {
        bases(b)
    } else {
        complement(b)
    })
}

/// Build the hit for a site that matched, with the numbers that depend on no dataset
/// (mismatch count and positions) and the MIT/Hsu score where the published weights apply.
///
/// `in_features` is empty for a search through an index, which keeps no features.
pub(super) struct Found<'a> {
    pub source: &'a str,
    /// The protospacer as read on its own strand, 5'->3'.
    pub protospacer: Vec<u8>,
    /// The PAM beside it, on the same strand.
    pub pam: Vec<u8>,
    /// Which positions differ, 1-based from the 5' end of the spacer.
    pub positions: Vec<usize>,
    pub in_features: Vec<String>,
}

pub(super) fn assemble(site: &Site, n: &Nuclease, spacer_len: usize, f: Found<'_>) -> OffTarget {
    let Found {
        source,
        protospacer: proto_text,
        pam: pam_text,
        positions,
        in_features,
    } = f;
    // Counted out from the PAM: for a 3' PAM the last base of the spacer is nearest it, for a
    // 5' PAM the first is.
    let from_pam: Vec<usize> = positions
        .iter()
        .map(|&p| match n.pam_side {
            PamSide::ThreePrime => spacer_len.saturating_sub(p).saturating_add(1),
            PamSide::FivePrime => p,
        })
        .collect();
    let in_seed = from_pam.iter().any(|&d| d <= SEED);
    let score = if n.pam_side == PamSide::ThreePrime && spacer_len == HSU_LEN {
        mit_hit_score(&positions)
    } else {
        None
    };
    OffTarget {
        locus: Locus {
            source: source.to_string(),
            range: site.range,
            strand: site.strand,
        },
        protospacer: String::from_utf8_lossy(&proto_text).to_ascii_uppercase(),
        pam: String::from_utf8_lossy(&pam_text).to_ascii_uppercase(),
        mismatches: positions.len(),
        positions,
        from_pam,
        in_seed,
        score,
        in_features,
        exact: false,
    }
}

/// Walk one molecule, adding every site within `max_mismatches` of the spacer.
#[allow(clippy::too_many_arguments)]
fn scan(
    t: &Target<'_>,
    n: &Nuclease,
    wanted: &[u8],
    spacer_len: usize,
    max_mismatches: usize,
    hits: &mut Vec<OffTarget>,
    by_mismatches: &mut [usize],
    skipped_ambiguous: &mut usize,
) -> Result<(), CrisprError> {
    let m = t.molecule;
    let len = m.len();
    let circular = m.topology() == Topology::Circular;
    let seq = m.seq().as_bytes();
    let mut failed: Option<CrisprError> = None;
    walk_sites(m, n, spacer_len, |site| {
        // Compare without allocating: a 5 Mb space has over a million PAM sites, and all but a
        // handful are thrown away.
        let mut positions: Vec<usize> = Vec::new();
        let mut ambiguous = false;
        for i in 0..spacer_len {
            let Some(got) = proto_base(seq, len, circular, &site, spacer_len, i) else {
                ambiguous = true;
                break;
            };
            if wanted.get(i).is_some_and(|&w| w & got == 0) {
                positions.push(i + 1);
                if positions.len() > max_mismatches {
                    break;
                }
            }
        }
        if ambiguous {
            *skipped_ambiguous += 1;
            return true;
        }
        if positions.len() > max_mismatches {
            return true;
        }
        if hits.len() >= MAX_HITS {
            return false;
        }
        let read = |r: Range| -> Result<Vec<u8>, CrisprError> {
            let bytes = m.seq().slice(r, m.topology())?;
            // Only Forward and Reverse are ever walked; anything else reads as written.
            Ok(match site.strand {
                Strand::Reverse => revcomp(&bytes),
                _ => bytes,
            })
        };
        let (proto_text, pam_text) = match (read(site.range), read(site.pam_range)) {
            (Ok(a), Ok(b)) => (a, b),
            (Err(e), _) | (_, Err(e)) => {
                failed = Some(e);
                return false;
            }
        };
        let mismatches = positions.len();
        if let Some(c) = by_mismatches.get_mut(mismatches) {
            *c += 1;
        }
        let mut hit = assemble(
            &site,
            n,
            spacer_len,
            Found {
                source: t.name,
                protospacer: proto_text,
                pam: pam_text,
                positions,
                in_features: overlapping(m, site.range)
                    .into_iter()
                    .map(str::to_string)
                    .collect(),
            },
        );
        hit.exact = mismatches == 0;
        hits.push(hit);
        true
    });
    match failed {
        Some(e) => Err(e),
        None => Ok(()),
    }
}

/// Names of every molecule a report searched, without repeats, for a one-line summary.
pub fn space_line(s: &SpaceSummary) -> String {
    let unique: BTreeSet<&str> = s.sources.iter().map(String::as_str).collect();
    let names: Vec<&str> = unique.into_iter().collect();
    let what = match names.len() {
        0 => "nothing".to_string(),
        1 => names.join(""),
        2..=3 => names.join(", "),
        n => format!("{} molecules", n),
    };
    format!(
        "{what} ({} bases){}",
        s.bases,
        if s.truncated { ", cut short" } else { "" }
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::crispr::nuclease::lookup;
    use snappiesnap_doc::{Alphabet, NewFeature, Segment, Seq};

    fn mol(name: &str, s: &str, topology: Topology) -> Molecule {
        Molecule::new(name, Seq::new(Alphabet::Dna, s).unwrap(), topology).unwrap()
    }

    /// Deterministic filler that doesn't repeat, so a hit is a hit and not an accident of the
    /// fixture. A plain LCG over the four bases, with the seed recorded in the call.
    fn fill(n: usize, seed: u64) -> String {
        let mut x = seed.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1);
        (0..n)
            .map(|_| {
                x = x
                    .wrapping_mul(6_364_136_223_846_793_005)
                    .wrapping_add(1_442_695_040_888_963_407);
                match (x >> 33) % 4 {
                    0 => 'A',
                    1 => 'C',
                    2 => 'G',
                    _ => 'T',
                }
            })
            .collect()
    }

    fn report(m: &Molecule, spacer: &str, mismatches: usize) -> Report {
        search(
            "g",
            spacer,
            lookup("SpCas9").unwrap(),
            &[Target {
                name: m.name(),
                molecule: m,
            }],
            &Params {
                max_mismatches: mismatches,
                ..Params::default()
            },
        )
        .unwrap()
    }

    // --- the score itself, worked out by hand from Hsu 2013 -----------------------------

    #[test]
    fn a_perfect_match_scores_100() {
        assert_eq!(mit_hit_score(&[]), Some(100.0));
    }

    #[test]
    fn a_pam_proximal_mismatch_costs_more_than_a_pam_distal_one() {
        // Position 20 is the base beside the PAM, weight 0.583: 1 - 0.583 = 0.417.
        let near = mit_hit_score(&[20]).unwrap();
        assert!((near - 41.7).abs() < 0.001, "{near}");
        // Position 1 has weight 0: under this published table a single mismatch at the far
        // end costs nothing at all. That is the score's behaviour, not a bug here, which is
        // why the mismatch positions are always reported beside it.
        assert_eq!(mit_hit_score(&[1]), Some(100.0));
        assert!(near < mit_hit_score(&[1]).unwrap());
    }

    #[test]
    fn two_seed_mismatches_worked_out_by_hand() {
        // (1-0.685)(1-0.583) = 0.131355; d = (20-19)/1 = 1;
        // spread = 1/(((19-1)/19)*4+1) = 0.2087912; count = 1/4.
        let got = mit_hit_score(&[19, 20]).unwrap();
        let want = 0.315 * 0.417 * (1.0 / (((19.0 - 1.0) / 19.0) * 4.0 + 1.0)) * 0.25 * 100.0;
        assert!((got - want).abs() < 1e-9, "{got} vs {want}");
        assert!(got < 1.0, "{got}");
    }

    #[test]
    fn a_position_outside_the_spacer_is_refused_rather_than_guessed() {
        assert_eq!(mit_hit_score(&[0]), None);
        assert_eq!(mit_hit_score(&[21]), None);
    }

    // --- the search ---------------------------------------------------------------------

    #[test]
    fn the_guides_own_site_is_found_as_an_exact_match() {
        let spacer = "GCATCAGTACGTGCATTCAG";
        let m = mol(
            "c",
            &format!("{}{spacer}AGG{}", fill(40, 1), fill(40, 2)),
            Topology::Linear,
        );
        let r = report(&m, spacer, 4);
        assert_eq!(r.exact, 1);
        let hit = r.hits.iter().find(|h| h.exact).unwrap();
        assert_eq!(hit.protospacer, spacer);
        assert_eq!(hit.pam, "AGG");
        assert_eq!(hit.locus.strand, Strand::Forward);
        assert_eq!(hit.locus.range, Range::new(40, 60));
        assert!(hit.positions.is_empty());
        assert_eq!(hit.score, Some(100.0));
        // An exact match doesn't count against the guide: nothing else to cut is 100 %.
        assert_eq!(r.specificity, Some(100.0));
    }

    #[test]
    fn a_mismatched_site_reports_which_positions_differ_and_how_far_from_the_pam() {
        let spacer = "GCATCAGTACGTGCATTCAG";
        // The same site with position 2 (C->A) and position 20 (G->T) changed.
        let off = "GAATCAGTACGTGCATTCAT";
        let m = mol(
            "c",
            &format!(
                "{}{spacer}AGG{}{off}TGG{}",
                fill(30, 3),
                fill(30, 4),
                fill(30, 5)
            ),
            Topology::Linear,
        );
        let r = report(&m, spacer, 4);
        let hit = r.hits.iter().find(|h| !h.exact).unwrap();
        assert_eq!(hit.mismatches, 2);
        assert_eq!(hit.positions, vec![2, 20]);
        // SpCas9's PAM is 3', so position 20 is the base beside it and position 2 is far away.
        assert_eq!(hit.from_pam, vec![19, 1]);
        assert!(
            hit.in_seed,
            "a mismatch one base from the PAM is in the seed"
        );
        assert_eq!(hit.protospacer, off);
        // Two mismatches cost more than none, so the guide is no longer perfectly specific.
        let s = r.specificity.unwrap();
        assert!(s > 0.0 && s < 100.0, "{s}");
    }

    #[test]
    fn a_site_on_the_reverse_strand_is_found_and_read_on_its_own_strand() {
        let spacer = "GCATCAGTACGTGCATTCAG";
        // CCT + revcomp(spacer) on the top strand is the same site on the bottom one.
        let rc: String = spacer
            .chars()
            .rev()
            .map(|c| match c {
                'A' => 'T',
                'T' => 'A',
                'C' => 'G',
                _ => 'C',
            })
            .collect();
        let m = mol(
            "c",
            &format!("{}CCT{rc}{}", fill(40, 6), fill(40, 7)),
            Topology::Linear,
        );
        let r = report(&m, spacer, 2);
        let hit = r.hits.first().unwrap();
        assert_eq!(hit.locus.strand, Strand::Reverse);
        assert_eq!(hit.mismatches, 0);
        assert_eq!(hit.protospacer, spacer);
        assert_eq!(hit.pam, "AGG");
    }

    #[test]
    fn a_site_across_the_origin_of_a_plasmid_is_found() {
        let spacer = "GCATCAGTACGTGCATTCAG";
        // The first 8 bases of the spacer at the end of the sequence and the last 12 with
        // the PAM at the start, so the protospacer runs across the origin.
        let (head, tail) = spacer.split_at(8);
        let m = mol(
            "p",
            &format!("{tail}AGG{}{head}", fill(60, 8)),
            Topology::Circular,
        );
        let r = report(&m, spacer, 0);
        assert_eq!(r.exact, 1, "{:?}", r.hits);
        let hit = r.hits.first().unwrap();
        assert_eq!(hit.protospacer, spacer);
        assert!(hit.locus.range.start > hit.locus.range.end, "it wraps");
    }

    #[test]
    fn a_run_of_ns_is_passed_over_and_counted_rather_than_matching_everything() {
        let m = mol(
            "n",
            &format!("{}AGG{}", "N".repeat(60), fill(40, 9)),
            Topology::Linear,
        );
        let r = report(&m, "GCATCAGTACGTGCATTCAG", 4);
        assert_eq!(r.hits.len(), 0);
        assert!(r.skipped_ambiguous > 0);
        assert!(
            r.notes.iter().any(|n| n.contains("passed over")),
            "{:?}",
            r.notes
        );
    }

    #[test]
    fn features_at_a_hit_are_named_so_a_user_sees_what_would_be_cut() {
        let spacer = "GCATCAGTACGTGCATTCAG";
        let mut m = mol(
            "c",
            &format!("{}{spacer}AGG{}", fill(40, 10), fill(40, 11)),
            Topology::Linear,
        );
        m.add_feature(NewFeature {
            color: None,
            name: "an important gene".into(),
            kind: "CDS".into(),
            strand: Strand::Forward,
            segments: vec![Segment {
                range: Range::new(30, 70),
            }],
            qualifiers: vec![],
        })
        .unwrap();
        let r = report(&m, spacer, 0);
        assert_eq!(
            r.hits.first().unwrap().in_features,
            vec!["an important gene".to_string()]
        );
    }

    #[test]
    fn searching_several_molecules_names_each_one_in_the_space() {
        let spacer = "GCATCAGTACGTGCATTCAG";
        let a = mol(
            "plasmid",
            &format!("{}{spacer}AGG{}", fill(30, 12), fill(30, 13)),
            Topology::Linear,
        );
        let b = mol("donor", &fill(200, 14), Topology::Linear);
        let r = search(
            "grX",
            spacer,
            lookup("SpCas9").unwrap(),
            &[
                Target {
                    name: a.name(),
                    molecule: &a,
                },
                Target {
                    name: b.name(),
                    molecule: &b,
                },
            ],
            &Params::default(),
        )
        .unwrap();
        assert_eq!(r.space.sources, vec!["plasmid", "donor"]);
        assert_eq!(r.space.bases, a.len() + b.len());
        assert_eq!(r.hits.first().unwrap().locus.source, "plasmid");
        assert!(space_line(&r.space).contains("bases"));
        // The warning that this is not a genome-wide claim is always there.
        assert!(
            r.notes
                .iter()
                .any(|n| n.contains("not a genome-wide claim")),
            "{:?}",
            r.notes
        );
    }

    #[test]
    fn a_five_prime_pam_counts_its_seed_from_the_other_end_and_is_not_scored() {
        let n = lookup("AsCas12a").unwrap();
        let spacer = "GCATCAGTACGTGCATTCAGACG";
        let m = mol(
            "c",
            &format!("{}TTTA{spacer}{}", fill(30, 15), fill(30, 16)),
            Topology::Linear,
        );
        let r = search(
            "g",
            spacer,
            n,
            &[Target {
                name: m.name(),
                molecule: &m,
            }],
            &Params::default(),
        )
        .unwrap();
        let hit = r.hits.first().unwrap();
        assert_eq!(hit.mismatches, 0);
        assert_eq!(hit.pam, "TTTA");
        // No published weights for a 23-base spacer with a 5' PAM, so no score and no
        // specificity: the count and positions carry the answer instead.
        assert_eq!(hit.score, None);
        assert_eq!(r.specificity, None);
        assert!(
            r.notes.iter().any(|n| n.contains("no MIT/Hsu score")),
            "{:?}",
            r.notes
        );
    }

    #[test]
    fn the_absence_of_cfd_and_of_bulges_is_said_out_loud() {
        let m = mol("c", &fill(200, 17), Topology::Linear);
        let r = report(&m, "GCATCAGTACGTGCATTCAG", 1);
        assert!(r.notes.iter().any(|n| n.contains("no CFD score")));
        assert!(
            r.notes
                .iter()
                .any(|n| n.contains("bulges are not searched"))
        );
        assert!(r.notes.iter().any(|n| n.contains("no exact match")));
    }

    #[test]
    fn more_mismatches_than_asked_for_are_not_reported() {
        let spacer = "GCATCAGTACGTGCATTCAG";
        let off = "AAATCAGTACGTGCATTCAA"; // positions 1, 2 and 20 differ
        let m = mol(
            "c",
            &format!("{}{off}AGG{}", fill(30, 18), fill(30, 19)),
            Topology::Linear,
        );
        assert_eq!(report(&m, spacer, 2).hits.len(), 0);
        assert_eq!(report(&m, spacer, 3).hits.len(), 1);
        assert_eq!(report(&m, spacer, 3).by_mismatches, vec![0, 0, 0, 1]);
    }

    #[test]
    fn the_hit_list_is_capped_and_says_so_rather_than_flattering_the_guide() {
        // A tandem repeat of one site: hundreds of identical hits.
        let spacer = "GCATCAGTACGTGCATTCAG";
        let unit = format!("{spacer}AGG");
        let m = mol("r", &unit.repeat(40), Topology::Linear);
        let r = search(
            "g",
            spacer,
            lookup("SpCas9").unwrap(),
            &[Target {
                name: m.name(),
                molecule: &m,
            }],
            &Params {
                max_mismatches: 4,
                max_hits: 5,
            },
        )
        .unwrap();
        assert_eq!(r.hits.len(), 5);
        assert!(r.found > 5);
        assert!(r.truncated);
        // A partial sum would make this guide look specific. It is not given at all.
        assert_eq!(r.specificity, None);
        assert!(r.notes.iter().any(|n| n.contains("cut short")));
        assert!(r.notes.iter().any(|n| n.contains("exact matches")));
    }

    #[test]
    fn a_spacer_the_nuclease_cannot_use_is_refused() {
        let m = mol("c", &fill(200, 20), Topology::Linear);
        let n = lookup("SpCas9").unwrap();
        let t = [Target {
            name: m.name(),
            molecule: &m,
        }];
        assert!(matches!(
            search("g", "ACGT", n, &t, &Params::default()),
            Err(CrisprError::Invalid(_))
        ));
        assert!(matches!(
            search("g", "GCATCAGTACGTGCATTCAN", n, &t, &Params::default()),
            Err(CrisprError::Invalid(_))
        ));
        assert!(matches!(
            search("g", "", n, &t, &Params::default()),
            Err(CrisprError::Invalid(_))
        ));
        // An empty space is a mistake worth naming: it would silently score 100.
        assert!(matches!(
            search("g", "GCATCAGTACGTGCATTCAG", n, &[], &Params::default()),
            Err(CrisprError::Invalid(_))
        ));
    }

    #[test]
    fn hostile_molecules_do_not_panic() {
        let n = lookup("SpCas9").unwrap();
        let spacer = "GCATCAGTACGTGCATTCAG";
        for text in [
            "",
            "A",
            "AC",
            "ACGT",
            "NNNNNNNNNNNNNNNNNNNNNNNNN",
            &fill(25, 21),
        ] {
            for topology in [Topology::Linear, Topology::Circular] {
                let Ok(seq) = Seq::new(Alphabet::Dna, text) else {
                    continue;
                };
                let Ok(m) = Molecule::new("x", seq, topology) else {
                    continue;
                };
                for mm in [0usize, 4, 99] {
                    let _ = search(
                        "g",
                        spacer,
                        n,
                        &[Target {
                            name: m.name(),
                            molecule: &m,
                        }],
                        &Params {
                            max_mismatches: mm,
                            max_hits: 0,
                        },
                    );
                }
            }
        }
        // A protein molecule in the space is skipped, not a panic.
        let p = Molecule::new(
            "p",
            Seq::new(Alphabet::Protein, "MKVLAST*").unwrap(),
            Topology::Linear,
        )
        .unwrap();
        let r = search(
            "g",
            spacer,
            n,
            &[Target {
                name: p.name(),
                molecule: &p,
            }],
            &Params::default(),
        )
        .unwrap();
        assert!(r.hits.is_empty());
    }
}
