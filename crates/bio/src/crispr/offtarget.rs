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
//! # Bulges
//!
//! Cas9 also cuts sites that differ from the guide by a single-base insertion or deletion
//! rather than a substitution: Lin Y., Cradick T. J., Brown M. T. et al. (2014) "CRISPR/Cas9
//! systems have off-target activity with insertions or deletions between target DNA and guide
//! RNA sequences", Nucleic Acids Res. 42:7473-7485 confirmed 15 such sites among 114 candidates
//! for 27 guides, each with one bulged base and one to three mismatches. Following that paper's
//! naming, an extra base in the DNA is a **DNA bulge** and an extra base in the guide (a base
//! missing from the DNA) is an **RNA bulge**.
//!
//! Bulges are searched only when [`Params::bulges`] asks for them, because the alignment is no
//! longer one-to-one and the hit list grows: every PAM site gains a window one base longer and
//! one base shorter than the spacer, each tried with the loop-out at every position, and the
//! best alignment of each kind is kept. They carry their own mismatch budget
//! ([`Params::bulge_mismatches`], default [`DEFAULT_BULGE_MISMATCHES`]) because a bulge plus
//! four mismatches is noise. The report always says which way it was run, so a search without
//! bulges never reads as a search that found none.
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
//! The CFD score of Doench J. G. et al. (2016) Nat. Biotechnol. 34:184-191 is computed only
//! when the user has installed its weight matrix themselves: it is a measured dataset whose
//! licence has not been settled, and SnappieSnap vendors no dataset it cannot attribute. See
//! [`crate::crispr::cfd`], which holds the algorithm and reads a table the user installs, and
//! scores a report with [`crate::crispr::cfd::annotate`]. Until one is installed a note in the
//! report says CFD was not computed, so its absence is never mistaken for a perfect result.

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
/// Mismatches allowed alongside a bulge when the caller doesn't say. Lin 2014 confirmed
/// bulged off-targets with one to three mismatches.
pub const DEFAULT_BULGE_MISMATCHES: usize = 2;
/// Most bulged bases a search may be asked to allow. One is what is published; a second has no
/// evidence behind it and would swamp the list.
pub const MAX_BULGES: usize = 1;
/// The PAM-proximal seed region, in bases: mismatches here are the ones that matter.
pub const SEED: usize = 12;
/// Most bases searched in one call, over the whole space.
pub const MAX_SPACE: usize = 500_000_000;
/// Spacer length the MIT/Hsu weights are published for.
const HSU_LEN: usize = 20;

/// Said in every report that has no CFD score, so its absence is never read as a clean result.
/// [`crate::crispr::cfd::annotate`] replaces it with a note naming the matrix it used.
pub(super) const CFD_ABSENT: &str = "no CFD score: its weights are a measured dataset whose licence is unsettled, so \
     SnappieSnap ships none. Install the matrix from Doench 2016 yourself to have this column";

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
    /// Bulged bases allowed: 0 (the default) searches sites of the spacer's own length only,
    /// 1 also searches one-base DNA and RNA bulges. Capped at [`MAX_BULGES`].
    pub bulges: usize,
    /// Mismatches allowed in a bulged alignment, which has its own budget. Capped at
    /// [`MAX_MISMATCHES`].
    pub bulge_mismatches: usize,
}

impl Default for Params {
    fn default() -> Self {
        Params {
            max_mismatches: DEFAULT_MISMATCHES,
            max_hits: DEFAULT_HITS,
            bulges: 0,
            bulge_mismatches: DEFAULT_BULGE_MISMATCHES,
        }
    }
}

/// Which side of a bulged alignment carries the extra base (Lin 2014).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum BulgeKind {
    /// An extra base in the DNA, which loops out of the duplex: the site is one base longer
    /// than the spacer.
    Dna,
    /// An extra base in the guide, missing from the DNA: the site is one base shorter than the
    /// spacer.
    Rna,
}

/// A single looped-out base in a hit's alignment.
#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct Bulge {
    pub kind: BulgeKind,
    /// Which base loops out, 1-based and read 5'→3' on its own strand: a position in the site
    /// for a DNA bulge, a position in the spacer for an RNA bulge.
    pub at: usize,
    /// The same position counted out from the PAM: 1 is nearest it.
    pub from_pam: usize,
    /// The looped-out DNA base, for a DNA bulge. `None` for an RNA bulge, where the base that
    /// loops out is the spacer's own and `at` names it.
    pub base: Option<char>,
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
    /// The base that loops out, when this hit was found by allowing a bulge. `None` for an
    /// ordinary hit, where the site and the spacer are the same length.
    pub bulge: Option<Bulge>,
    /// The MIT/Hsu score of this site, 0-100, where available. See [`mit_hit_score`]. `None`
    /// for a bulged hit: the published weights are for substitutions.
    pub score: Option<f64>,
    /// The CFD score of this site, 0-1, when the user has installed the matrix it needs (see
    /// [`crate::crispr::cfd`]). `None` when none is installed, when the matrix lacks a weight
    /// this site needs, or where CFD does not apply: SnappieSnap ships no CFD weights.
    pub cfd: Option<f64>,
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
    /// The same aggregate, from the CFD scores instead: `100/(1 + Σ CFD)`. `None` unless a
    /// CFD matrix is installed and every off-target found could be scored with it.
    pub cfd_specificity: Option<f64>,
    /// Hits, fewest mismatches first.
    pub hits: Vec<OffTarget>,
    /// Bulged bases the search allowed: 0, or 1 when bulges were searched.
    pub bulges: usize,
    /// How many were found before the list was cut to `max_hits`.
    pub found: usize,
    /// How many unbulged hits had 0, 1, 2 ... mismatches, indexed by that count.
    pub by_mismatches: Vec<usize>,
    /// How many hits needed a bulge. 0 when bulges were not searched.
    pub bulge_hits: usize,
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
    // A bulge needs a base to spare on either side of the spacer's own length.
    let bulges = if spacer_len > 1 {
        p.bulges.min(MAX_BULGES)
    } else {
        0
    };
    let limits = Limits {
        max_mismatches,
        bulges,
        bulge_mismatches: p.bulge_mismatches.min(MAX_MISMATCHES),
    };
    // The spacer as base sets, so an ambiguity code in the space is compared properly.
    let wanted: Vec<u8> = spacer.iter().map(|&b| bases(b)).collect();

    let mut hits: Vec<OffTarget> = Vec::new();
    let mut by_mismatches = vec![0usize; max_mismatches + 1];
    let mut sources = Vec::new();
    let mut skipped_ambiguous = 0usize;
    let mut bulge_hits = 0usize;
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
            limits,
            &mut Tally {
                hits: &mut hits,
                by_mismatches: &mut by_mismatches,
                bulge_hits: &mut bulge_hits,
                skipped_ambiguous: &mut skipped_ambiguous,
            },
        )?;
    }

    let found = hits.len();
    // Fewest mismatches first, then by position, so the order never depends on how the hits
    // happened to be collected.
    // An unbulged hit comes before a bulged one with the same number of mismatches: it is the
    // better match of the two.
    hits.sort_by(|a, b| {
        a.mismatches
            .cmp(&b.mismatches)
            .then(a.bulge.is_some().cmp(&b.bulge.is_some()))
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
    notes.push(CFD_ABSENT.to_string());
    if bulges == 0 {
        notes.push(
            "bulges were not searched: only sites of the same length as the spacer were \
             compared, so a site Cas9 reaches by looping a base out would not appear here"
                .to_string(),
        );
    } else {
        notes.push(format!(
            "bulges were searched, one base, with up to {} mismatches beside it (Lin Y. et al. \
             (2014) Nucleic Acids Res. 42:7473-7485): {bulge_hits} of the hits need one, and \
             they carry no MIT/Hsu score because its weights are for substitutions",
            limits.bulge_mismatches
        ));
    }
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
        // No CFD weight ships with SnappieSnap: `cfd::annotate` fills this in when the user
        // has installed a matrix.
        cfd_specificity: None,
        hits,
        bulges,
        found,
        by_mismatches,
        bulge_hits,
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
    // A transcript has only one strand to bind: a type VI nuclease pairs its spacer with the
    // molecule as written, and the other strand of the DNA it was transcribed from is not a
    // target. Walking both strands would invent half the hits.
    let strands: &[Strand] = if n.targets_rna() {
        &[Strand::Forward]
    } else {
        &[Strand::Forward, Strand::Reverse]
    };
    for start in 0..starts {
        for &strand in strands {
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

/// Whether a site's protospacer lies before its PAM in top-strand coordinates. The PAM is 3'
/// of the protospacer on its own strand, or 5' of it, and which way round that falls on the top
/// strand depends on the strand as well.
pub(super) fn proto_before_pam(strand: Strand, pam_side: PamSide) -> bool {
    matches!(
        (strand, pam_side),
        (Strand::Forward, PamSide::ThreePrime) | (Strand::Reverse, PamSide::FivePrime)
    )
}

/// The base at position `j` of a window of `width` bases starting at top-strand coordinate
/// `start`, read 5'->3' on `strand`, as a base set; `None` where the sequence runs out or is
/// not plain A/C/G/T.
pub(super) fn window_base(
    seq: &[u8],
    len: usize,
    circular: bool,
    strand: Strand,
    start: usize,
    width: usize,
    j: usize,
) -> Option<u8> {
    let idx = if strand == Strand::Forward {
        start.checked_add(j)?
    } else {
        start.checked_add(width.checked_sub(1)?)?.checked_sub(j)?
    };
    let b = seq
        .get(if circular { idx % len.max(1) } else { idx })
        .copied()?;
    if !is_acgt(b) {
        return None;
    }
    Some(if strand == Strand::Forward {
        bases(b)
    } else {
        complement(b)
    })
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
    window_base(seq, len, circular, site.strand, site.start, spacer_len, i)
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
    /// The looped-out base, for a bulged alignment.
    pub bulge: Option<Bulge>,
}

impl<'a> Found<'a> {
    /// A hit with no bulge: the site and the spacer are the same length.
    pub fn new(
        source: &'a str,
        protospacer: Vec<u8>,
        pam: Vec<u8>,
        positions: Vec<usize>,
        in_features: Vec<String>,
    ) -> Found<'a> {
        Found {
            source,
            protospacer,
            pam,
            positions,
            in_features,
            bulge: None,
        }
    }
}

pub(super) fn assemble(site: &Site, n: &Nuclease, spacer_len: usize, f: Found<'_>) -> OffTarget {
    let Found {
        source,
        protospacer: proto_text,
        pam: pam_text,
        positions,
        in_features,
        bulge,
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
    // The seed is the PAM-proximal end of a Cas9 or Cas12a protospacer. A nuclease with no PAM
    // has no such end, so it has no seed to report either.
    let in_seed = n.pam_required
        && (from_pam.iter().any(|&d| d <= SEED)
            || bulge.as_ref().is_some_and(|b| b.from_pam <= SEED));
    // The published weights are for substitutions in an ungapped alignment, so a bulged hit
    // gets no score rather than a score the table cannot support.
    let score = if bulge.is_none() && n.pam_side == PamSide::ThreePrime && spacer_len == HSU_LEN {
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
        bulge,
        score,
        // Filled in afterwards by `cfd::annotate`, and only when the user has installed a
        // matrix: no CFD weight ships with SnappieSnap.
        cfd: None,
        in_features,
        exact: false,
    }
}

/// Step `delta` bases along the top strand from `start`, keeping a window of `width` bases
/// inside a linear molecule and wrapping it on a circular one.
fn shift(start: usize, delta: i64, width: usize, len: usize, circular: bool) -> Option<usize> {
    let raw = i64::try_from(start).ok()?.checked_add(delta)?;
    let len64 = i64::try_from(len).ok()?;
    if circular {
        if len == 0 {
            return None;
        }
        usize::try_from(raw.rem_euclid(len64)).ok()
    } else {
        let end = raw.checked_add(i64::try_from(width).ok()?)?;
        if raw < 0 || end > len64 {
            return None;
        }
        usize::try_from(raw).ok()
    }
}

/// The single base a 4-bit base set stands for, or `None` if it stands for more than one.
fn base_of(set: u8) -> Option<char> {
    (*b"ACGT")
        .into_iter()
        .find(|&b| bases(b) == set)
        .map(|b| b as char)
}

/// One bulged alignment of a spacer against the DNA beside a PAM.
struct Bulged {
    /// The site in top-strand coordinates: one base longer than the spacer for a DNA bulge,
    /// one shorter for an RNA bulge.
    range: Range,
    /// Which positions differ, 1-based from the 5' end of the spacer.
    positions: Vec<usize>,
    bulge: Bulge,
}

/// The best single-base bulged alignment of `wanted` against the DNA beside `site`, for one
/// bulge kind, or `None` if none fits `budget` mismatches.
///
/// The window shares its PAM-proximal end with the protospacer and runs one base further (a DNA
/// bulge) or one base shorter (an RNA bulge) away from the PAM, because the PAM is what anchors
/// the alignment. Positions are worked out counted out from the PAM, so a 3' and a 5' PAM share
/// one code path, and converted back at the end.
///
/// Where two bulge positions give the same number of mismatches — which happens in a
/// homopolymer run, where they describe the same duplex — the one nearest the PAM is reported,
/// so the answer never depends on the order the positions were tried in.
#[allow(clippy::too_many_arguments)]
fn best_bulge(
    seq: &[u8],
    len: usize,
    circular: bool,
    site: &Site,
    n: &Nuclease,
    wanted: &[u8],
    kind: BulgeKind,
    budget: usize,
) -> Option<Bulged> {
    let spacer_len = wanted.len();
    let width = match kind {
        BulgeKind::Dna => spacer_len.checked_add(1)?,
        BulgeKind::Rna => spacer_len.checked_sub(1)?,
    };
    if width == 0 || width > len {
        return None;
    }
    // Where the window starts in top-strand coordinates, keeping its PAM-proximal end fixed.
    let start = if proto_before_pam(site.strand, n.pam_side) {
        // The protospacer runs up to the PAM, so the high end is the fixed one.
        let delta = i64::try_from(spacer_len).ok()? - i64::try_from(width).ok()?;
        shift(site.start, delta, width, len, circular)?
    } else {
        shift(site.start, 0, width, len, circular)?
    };
    let range = span(start, width, len, circular)?;
    let three_prime = n.pam_side == PamSide::ThreePrime;
    // The window and the spacer, both indexed from the PAM-proximal end outwards.
    let at_window = |k: usize| -> Option<u8> {
        let j = if three_prime { width - 1 - k } else { k };
        window_base(seq, len, circular, site.strand, start, width, j)
    };
    let mut d: Vec<u8> = Vec::with_capacity(width);
    for k in 0..width {
        d.push(at_window(k)?);
    }
    let s: Vec<u8> = (0..spacer_len)
        .map(|k| {
            let i = if three_prime { spacer_len - 1 - k } else { k };
            wanted.get(i).copied().unwrap_or(0)
        })
        .collect();
    let differs = |a: u8, b: u8| a & b == 0;
    // A base of the spacer paired with a base of the window, both in these coordinates.
    let pair = |k: usize, w: usize| -> bool {
        match (s.get(k), d.get(w)) {
            (Some(&a), Some(&b)) => differs(a, b),
            // The window is as long as the alignment needs, so this cannot happen; counting a
            // missing base as a mismatch keeps the function total either way.
            _ => true,
        }
    };
    // `bulge_at` is the index, counted out from the PAM, of the base that loops out: a window
    // base for a DNA bulge, a spacer base for an RNA bulge. Either way the alignment runs
    // straight up to it and is shifted by one after it.
    let positions_of = |b: usize| -> Vec<usize> {
        let mut out = Vec::new();
        for k in 0..spacer_len {
            let mismatch = match kind {
                BulgeKind::Dna => {
                    if k < b {
                        pair(k, k)
                    } else {
                        pair(k, k + 1)
                    }
                }
                BulgeKind::Rna => {
                    if k < b {
                        pair(k, k)
                    } else if k == b {
                        continue;
                    } else {
                        pair(k, k - 1)
                    }
                }
            };
            if mismatch {
                out.push(k);
            }
        }
        out
    };
    // Prefix and suffix counts, so every bulge position costs O(1) after an O(spacer) pass.
    let mut prefix: Vec<usize> = Vec::with_capacity(spacer_len + 1);
    prefix.push(0);
    for k in 0..spacer_len {
        let add = usize::from(k < width && pair(k, k));
        prefix.push(prefix.last().copied().unwrap_or(0) + add);
    }
    let last = match kind {
        BulgeKind::Dna => spacer_len,
        BulgeKind::Rna => spacer_len.checked_sub(1)?,
    };
    let mut suffix = vec![0usize; last + 2];
    for k in (0..=last).rev() {
        let shifted = match kind {
            // Only spacer bases from `k` to the far end are shifted by the bulge; past the
            // spacer's own end there is nothing to pair.
            BulgeKind::Dna if k >= spacer_len => 0,
            BulgeKind::Dna => usize::from(pair(k, k + 1)),
            BulgeKind::Rna => {
                if k + 1 > last {
                    0
                } else {
                    usize::from(pair(k + 1, k))
                }
            }
        };
        let total = suffix.get(k + 1).copied().unwrap_or(0) + shifted;
        if let Some(slot) = suffix.get_mut(k) {
            *slot = total;
        }
    }
    // A bulged base has to have pairs on both sides of it, or it is not looping out of
    // anything: an unpaired base at either end of the duplex is a dangling end, and the
    // alignment it describes is the unbulged one with a base hanging off it. Without this, the
    // guide's own site would be reported three times over.
    let (lo, hi) = match kind {
        BulgeKind::Dna => (1, spacer_len.checked_sub(1)?),
        BulgeKind::Rna => (1, spacer_len.checked_sub(2)?),
    };
    if lo > hi || hi > last {
        return None;
    }
    let mut best: Option<(usize, usize)> = None;
    for b in lo..=hi {
        let total = prefix.get(b).copied().unwrap_or(0) + suffix.get(b).copied().unwrap_or(0);
        if total <= budget && best.is_none_or(|(t, _)| total < t) {
            best = Some((total, b));
        }
    }
    let (_, b) = best?;
    let primed = positions_of(b);
    if primed.len() > budget {
        return None;
    }
    // Back to 1-based positions from the 5' end of the spacer, ascending, as every other hit
    // reports them: for a 3' PAM, counting out from the PAM runs the other way.
    let mut positions: Vec<usize> = primed
        .iter()
        .map(|&k| if three_prime { spacer_len - k } else { k + 1 })
        .collect();
    positions.sort_unstable();
    let (at, base) = match kind {
        BulgeKind::Dna => {
            let j = if three_prime { width - 1 - b } else { b };
            (j + 1, d.get(b).copied().and_then(base_of))
        }
        BulgeKind::Rna => (if three_prime { spacer_len - b } else { b + 1 }, None),
    };
    Some(Bulged {
        range,
        positions,
        bulge: Bulge {
            kind,
            at,
            from_pam: b + 1,
            base,
        },
    })
}

/// Limits one scan runs under.
#[derive(Debug, Clone, Copy)]
struct Limits {
    max_mismatches: usize,
    bulges: usize,
    bulge_mismatches: usize,
}

/// What a scan accumulates, so the counts and the hit list stay together.
struct Tally<'a> {
    hits: &'a mut Vec<OffTarget>,
    by_mismatches: &'a mut [usize],
    bulge_hits: &'a mut usize,
    skipped_ambiguous: &'a mut usize,
}

/// Walk one molecule, adding every site within the limits of the spacer.
fn scan(
    t: &Target<'_>,
    n: &Nuclease,
    wanted: &[u8],
    l: Limits,
    acc: &mut Tally<'_>,
) -> Result<(), CrisprError> {
    let m = t.molecule;
    let len = m.len();
    let spacer_len = wanted.len();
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
                if positions.len() > l.max_mismatches {
                    break;
                }
            }
        }
        if ambiguous {
            *acc.skipped_ambiguous += 1;
            return true;
        }
        // The text of a range, read 5'->3' on the site's own strand.
        let read = |r: Range| -> Result<Vec<u8>, CrisprError> {
            let bytes = m.seq().slice(r, m.topology())?;
            // Only Forward and Reverse are ever walked; anything else reads as written.
            Ok(match site.strand {
                Strand::Reverse => revcomp(&bytes),
                _ => bytes,
            })
        };
        let pam_text = match read(site.pam_range) {
            Ok(b) => b,
            Err(e) => {
                failed = Some(e);
                return false;
            }
        };
        let features = |r: Range| -> Vec<String> {
            overlapping(m, r).into_iter().map(str::to_string).collect()
        };
        if positions.len() <= l.max_mismatches {
            if acc.hits.len() >= MAX_HITS {
                return false;
            }
            let proto_text = match read(site.range) {
                Ok(b) => b,
                Err(e) => {
                    failed = Some(e);
                    return false;
                }
            };
            let mismatches = positions.len();
            if let Some(c) = acc.by_mismatches.get_mut(mismatches) {
                *c += 1;
            }
            let mut hit = assemble(
                &site,
                n,
                spacer_len,
                Found::new(
                    t.name,
                    proto_text,
                    pam_text.clone(),
                    positions,
                    features(site.range),
                ),
            );
            hit.exact = mismatches == 0;
            acc.hits.push(hit);
        }
        // The same site, aligned with one base looped out of either strand. A site that
        // matched above is still tried: a bulged alignment of it is a different duplex, and
        // which one the enzyme makes is not ours to decide.
        if l.bulges > 0 {
            for kind in [BulgeKind::Dna, BulgeKind::Rna] {
                let Some(b) = best_bulge(
                    seq,
                    len,
                    circular,
                    &site,
                    n,
                    wanted,
                    kind,
                    l.bulge_mismatches,
                ) else {
                    continue;
                };
                if acc.hits.len() >= MAX_HITS {
                    return false;
                }
                let text = match read(b.range) {
                    Ok(x) => x,
                    Err(e) => {
                        failed = Some(e);
                        return false;
                    }
                };
                let mut found = Found::new(
                    t.name,
                    text,
                    pam_text.clone(),
                    b.positions,
                    features(b.range),
                );
                found.bulge = Some(b.bulge);
                let mut hit = assemble(&site, n, spacer_len, found);
                hit.locus.range = b.range;
                *acc.bulge_hits += 1;
                acc.hits.push(hit);
            }
        }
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

    /// As [`report`], with one-base bulges searched.
    fn bulged(m: &Molecule, spacer: &str, mismatches: usize, bulge_mismatches: usize) -> Report {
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
                bulges: 1,
                bulge_mismatches,
                ..Params::default()
            },
        )
        .unwrap()
    }

    // --- bulges (Lin 2014) ---------------------------------------------------------------

    /// A site built by hand with one base more than the spacer: the spacer pairs with it
    /// perfectly once that base loops out, so a bulge-less search finds nothing and a bulged
    /// one finds exactly this site.
    #[test]
    fn a_dna_bulge_is_found_and_a_plain_scan_misses_it() {
        let spacer = "GCATCAGTACGTGCATTCAG";
        // The same spacer with one extra C after its first six bases, so the DNA stretch
        // beside the PAM is 21 bases long and the spacer pairs with it only if that C loops
        // out.
        let site = "GCATCACGTACGTGCATTCAG";
        assert_eq!(site.len(), spacer.len() + 1);
        let m = mol(
            "c",
            &format!("{}{site}TGG{}", fill(60, 3), fill(60, 4)),
            Topology::Linear,
        );
        // Without bulges there is no hit at all: 21 bases beside the PAM means the 20 nearest
        // it differ from the spacer by a one-base frameshift, far more than 4 substitutions.
        let plain = report(&m, spacer, 4);
        assert_eq!(plain.exact, 0, "{:?}", plain.hits);
        assert_eq!(plain.bulges, 0);
        assert_eq!(plain.bulge_hits, 0);
        // With a bulge allowed and no mismatch budget beside it, the site appears.
        let r = bulged(&m, spacer, 4, 0);
        let hit = r
            .hits
            .iter()
            .find(|h| h.bulge.as_ref().is_some_and(|b| b.kind == BulgeKind::Dna))
            .expect("the bulged site");
        assert_eq!(hit.mismatches, 0);
        assert_eq!(hit.protospacer, site);
        let b = hit.bulge.clone().expect("a bulge");
        // The looped-out base is the C, the 7th base of the 21-base site read 5'->3', which
        // is 15 bases out from the PAM.
        assert_eq!((b.at, b.from_pam, b.base), (7, 15, Some('C')));
        // A bulged hit gets no MIT/Hsu score, because its weights are for substitutions.
        assert_eq!(hit.score, None);
        // Nothing else in the molecule is a bulged match, and the guide's own site is not
        // reported as one: an unpaired base at the end of a duplex is a dangling end.
        assert_eq!(r.bulge_hits, 1);
        assert_eq!(r.bulges, 1);
        assert!(
            r.notes.iter().any(|n| n.contains("bulges were searched")),
            "{:?}",
            r.notes
        );
    }

    /// The other way round: the DNA is one base shorter than the spacer, so a base of the
    /// guide loops out.
    #[test]
    fn an_rna_bulge_is_found() {
        let spacer = "GCATCAGTACGTGCATTCAG";
        // The spacer without its 8th base (the T of ...AGT...), so 19 bases beside the PAM.
        let site = "GCATCAGACGTGCATTCAG";
        assert_eq!(site.len(), spacer.len() - 1);
        let m = mol(
            "c",
            &format!("{}{site}TGG{}", fill(60, 5), fill(60, 6)),
            Topology::Linear,
        );
        let r = bulged(&m, spacer, 4, 0);
        let hit = r
            .hits
            .iter()
            .find(|h| h.bulge.as_ref().is_some_and(|b| b.kind == BulgeKind::Rna))
            .expect("the bulged site");
        assert_eq!(hit.mismatches, 0);
        assert_eq!(hit.protospacer, site);
        let b = hit.bulge.clone().expect("a bulge");
        // The spacer base that loops out is its 8th, which is 13 out from the PAM; an RNA
        // bulge names a base of the spacer, so no DNA base is reported.
        assert_eq!((b.at, b.from_pam, b.base), (8, 13, None));
    }

    /// Mismatches beside a bulge are counted and budgeted separately, as Lin 2014's confirmed
    /// sites each had one bulge and one to three mismatches.
    #[test]
    fn a_bulge_with_mismatches_obeys_its_own_budget() {
        let spacer = "GCATCAGTACGTGCATTCAG";
        // The DNA-bulge site above, with its first two bases changed.
        let site = "TTATCACGTACGTGCATTCAG";
        let m = mol(
            "c",
            &format!("{}{site}TGG{}", fill(60, 7), fill(60, 8)),
            Topology::Linear,
        );
        let find = |budget| -> Option<OffTarget> {
            bulged(&m, spacer, 4, budget)
                .hits
                .into_iter()
                .find(|h| h.bulge.is_some())
        };
        assert!(find(0).is_none(), "two mismatches is over a budget of 0");
        assert!(find(1).is_none());
        let hit = find(2).expect("found within a budget of 2");
        assert_eq!(hit.mismatches, 2);
        // Counted from the 5' end of the spacer, as every other hit's are.
        assert_eq!(hit.positions, vec![1, 2]);
        assert_eq!(hit.from_pam, vec![20, 19]);
        assert!(!hit.in_seed, "both mismatches are PAM-distal");
    }

    /// A bulge in a homopolymer run can be placed in several positions that all describe the
    /// same duplex. The one nearest the PAM is reported, so the answer is the same every run.
    #[test]
    fn a_bulge_in_a_run_is_reported_in_one_place() {
        let spacer = "GCATCAGTAAAAGCATTCAG";
        // One more A in the run: the bulge could be any of the five.
        let site = "GCATCAGTAAAAAGCATTCAG";
        let m = mol(
            "c",
            &format!("{}{site}TGG{}", fill(60, 9), fill(60, 10)),
            Topology::Linear,
        );
        let runs: Vec<Option<Bulge>> = (0..3)
            .map(|_| {
                bulged(&m, spacer, 4, 0)
                    .hits
                    .into_iter()
                    .find(|h| h.bulge.is_some())
                    .and_then(|h| h.bulge)
            })
            .collect();
        let first = runs.first().cloned().flatten().expect("a bulged hit");
        assert!(runs.iter().all(|b| b.as_ref() == Some(&first)), "{runs:?}");
        // The run ends 9 bases out from the PAM, and that is the position reported.
        assert_eq!(first.from_pam, 9);
    }

    /// The origin of a circular molecule is the usual trap: a bulged window is one base wider
    /// than the protospacer, so it can wrap where the protospacer does not.
    #[test]
    fn a_bulged_site_may_wrap_the_origin() {
        let spacer = "GCATCAGTACGTGCATTCAG";
        let site = "GCATCACGTACGTGCATTCAG";
        // Put the site's start right at the end of the sequence, so the window's extra base
        // and the site itself straddle the origin.
        let filler = fill(60, 11);
        let seq = format!("{}TGG{}{}", &site[6..], filler, &site[..6]);
        let m = mol("p", &seq, Topology::Circular);
        let r = bulged(&m, spacer, 4, 0);
        let hit = r
            .hits
            .iter()
            .find(|h| h.bulge.is_some() && h.mismatches == 0)
            .expect("the wrapped bulged site");
        assert_eq!(hit.protospacer, site);
        assert!(hit.locus.range.start > hit.locus.range.end);
    }

    /// The guide's own site pairs perfectly with no base left over, so it must not also be
    /// reported as a bulged hit: the alignment that "finds" one there is the same duplex with a
    /// base dangling off its end.
    #[test]
    fn an_exact_site_is_not_also_a_bulged_site() {
        let spacer = "GCATCAGTACGTGCATTCAG";
        let m = mol(
            "c",
            &format!("{}{spacer}TGG{}", fill(60, 21), fill(60, 22)),
            Topology::Linear,
        );
        let r = bulged(&m, spacer, 0, 0);
        assert_eq!(r.exact, 1);
        assert_eq!(r.bulge_hits, 0, "{:?}", r.hits);
        assert_eq!(r.hits.len(), 1);
    }

    #[test]
    fn bulged_searches_do_not_panic_on_hostile_input() {
        for (len, topology) in [
            (0, Topology::Linear),
            (1, Topology::Circular),
            (20, Topology::Circular),
            (23, Topology::Circular),
            (24, Topology::Linear),
        ] {
            let m = mol("x", &fill(len, 13), topology);
            for budget in [0, 6, usize::MAX] {
                let _ = search(
                    "g",
                    "GCATCAGTACGTGCATTCAG",
                    lookup("SpCas9").unwrap(),
                    &[Target {
                        name: m.name(),
                        molecule: &m,
                    }],
                    &Params {
                        max_mismatches: 4,
                        max_hits: 50,
                        bulges: usize::MAX,
                        bulge_mismatches: budget,
                    },
                );
            }
        }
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
                .any(|n| n.contains("bulges were not searched"))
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
                ..Params::default()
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
                            ..Params::default()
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
