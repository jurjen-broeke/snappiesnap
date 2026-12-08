//! Finding and scoring guide RNA spacers, naming them, and writing the oligos to order.
//!
//! Every PAM on either strand is a possible guide. The spacer beside it is scored against the
//! design rules that the literature agrees on, each one costing points out of 100, so a score
//! can always be explained by the warnings beside it rather than coming out of a trained
//! model:
//!
//! - GC content 40-70 % of the spacer (Wang T. et al. (2014) Science 343:80-84; Doench J. G.
//!   et al. (2014) Nat. Biotechnol. 32:1262-1267): guides outside that band work less often.
//! - No `TTTT`: four or more T in a row is a termination signal for RNA polymerase III, so a
//!   guide expressed from a U6 promoter is cut short (Nielsen S. et al. (2013) and the
//!   standard U6 cloning protocols).
//! - No long single-base run or dinucleotide repeat: they are harder to synthesise, prone to
//!   slippage, and score badly in every published model.
//! - A G at the 5' end, for guides expressed from U6, whose transcription starts best with G
//!   (Ran F. A. et al. (2013) Nat. Protoc. 8:2281-2308). Where there is none, the oligos add
//!   one and say so.
//! - No site of the enzyme used to clone the guide into its vector, which would cut the
//!   spacer in half.
//! - For a knock-in, the cut must fall close to the edit: homology-directed repair falls off
//!   steeply with distance from the break (Elliott B. et al. (1998) Mol. Cell. Biol.
//!   18:93-101).
//! - No hairpin in the spacer. The free energy comes from [`crate::structure::hairpin_rna`],
//!   which uses RNA nearest-neighbour parameters (Xia 1998 for the helix, Mathews 2004 for the
//!   loop) because the guide is RNA: G·U wobbles pair, and an RNA stem is more stable than the
//!   DNA stem of the same sequence. The threshold it is flagged against is a screening cutoff
//!   of our own, not a published one, and [`crate::structure::RNA_HAIRPIN_WARN`] says so.
//!
//! A score here is sequence-based only. It says nothing about chromatin, expression or
//! delivery, and a well-scoring guide can still fail in cells.

use std::collections::BTreeSet;

use serde::Serialize;
use snappiesnap_doc::{Molecule, Range, Strand, Topology};

use super::CrisprError;
use super::nuclease::{CutSite, Nuclease};
use crate::enzymes::Enzyme;
use crate::search::{bases, complement};
use crate::structure;
use crate::tm::{TmConditions, gc_fraction};

/// Feature type a kept guide is annotated with. `misc_binding` is an INSDC feature key, so the
/// annotation survives export to GenBank, EMBL and `.dna`.
pub const FEATURE_KIND: &str = "misc_binding";
/// Every guide's name starts with this, so guides are recognisable in a feature list.
pub const NAME_PREFIX: &str = "gr";
/// Longest stem taken from a feature's name when naming a guide.
const MAX_STEM: usize = 24;
/// Most names tried before giving up on making one unique.
const MAX_NAME_TRIES: usize = 1_000;
/// Most candidates examined in one scan, however long the molecule.
pub const MAX_CANDIDATES: usize = 200_000;
/// Most candidates returned.
pub const MAX_COUNT: usize = 500;
/// Longest vector overhang accepted in an ordering format.
const MAX_ADAPTER: usize = 32;
/// Points a perfect guide scores.
const FULL_SCORE: f64 = 100.0;

/// How far from the edit a cut may be before homology-directed repair suffers, in bases.
pub const HDR_WINDOW: usize = 10;

/// What to design.
#[derive(Debug, Clone, PartialEq)]
pub struct Options {
    /// Where to look. The cut must fall inside this range; for a nuclease that doesn't cut,
    /// the protospacer must overlap it. `None`: the whole molecule.
    pub target: Option<Range>,
    /// Spacer length; `None`: the nuclease's default.
    pub spacer_len: Option<usize>,
    /// Candidates to return, best first.
    pub count: usize,
    /// For a knock-in: the position the edit is wanted at, so guides cutting near it win.
    pub edit_at: Option<usize>,
    /// The guide will be expressed from a U6 promoter, so the poly-T and 5'-G rules apply.
    pub u6: bool,
    /// Enzymes used to clone the guide into its vector: a spacer containing one of their sites
    /// is penalised.
    pub avoid: Vec<Enzyme>,
    pub conditions: TmConditions,
}

impl Default for Options {
    fn default() -> Self {
        Options {
            target: None,
            spacer_len: None,
            count: 20,
            edit_at: None,
            u6: true,
            avoid: Vec::new(),
            conditions: TmConditions::default(),
        }
    }
}

/// One possible guide.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Candidate {
    /// The spacer, 5'→3', as it would be ordered (the protospacer read on its own strand).
    pub spacer: String,
    /// The PAM, 5'→3' on the protospacer's strand.
    pub pam: String,
    /// The protospacer, in top-strand coordinates; wraps on circular molecules.
    pub protospacer: Range,
    /// The PAM, in the same coordinates.
    pub pam_range: Range,
    /// Which strand carries the protospacer and its PAM.
    pub strand: Strand,
    pub cut: CutSite,
    pub gc_percent: f64,
    /// 0-100: 100 breaks no rule. Sequence-based only.
    pub score: f64,
    /// Features the protospacer overlaps, so a user doesn't cut through one unawares.
    pub in_features: Vec<String>,
    /// The rules this guide doesn't meet, in words.
    pub warnings: Vec<String>,
    /// Points lost; the sort key, lowest first.
    pub penalty: f64,
}

/// Everything one scan found.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Report {
    pub nuclease: String,
    pub pam: String,
    pub spacer_len: usize,
    /// Candidates, best first.
    pub candidates: Vec<Candidate>,
    /// How many were found before the list was cut to `count`.
    pub found: usize,
    /// Protospacers skipped because the sequence there isn't plain A/C/G/T (an ambiguity code
    /// can't be ordered as an oligo).
    pub skipped_ambiguous: usize,
    /// Set when the scan hit [`MAX_CANDIDATES`] and stopped early.
    pub truncated: bool,
    pub notes: Vec<String>,
}

/// Find and score the guides for `m`.
pub fn candidates(m: &Molecule, n: &Nuclease, o: &Options) -> Result<Report, CrisprError> {
    let len = m.len();
    if !m.seq().alphabet().is_nucleotide() {
        return Err(CrisprError::Invalid(
            "guides are designed against DNA or RNA, not a protein sequence".to_string(),
        ));
    }
    if n.targets_rna() {
        return Err(CrisprError::Invalid(format!(
            "{} is a type VI nuclease: it cuts a transcript, not this DNA. Design its guides \
             with the RNA guide command instead",
            n.name
        )));
    }
    let spacer_len = o.spacer_len.unwrap_or(n.default_spacer);
    if !n.accepts_spacer(spacer_len) {
        return Err(CrisprError::Invalid(format!(
            "{} uses a spacer of {} to {} bases, not {spacer_len}",
            n.name, n.min_spacer, n.max_spacer
        )));
    }
    let pam = n.pam.as_bytes();
    let (pam_len, count) = (pam.len(), o.count.min(MAX_COUNT));
    let needed = spacer_len.saturating_add(pam_len);
    if len < needed {
        return Err(CrisprError::Invalid(format!(
            "the molecule is {len} bases: too short for a {spacer_len}-base spacer and a \
             {pam_len}-base PAM"
        )));
    }
    let circular = m.topology() == Topology::Circular;
    let target = match o.target {
        Some(t) => Some(t.validate(len, m.topology())?),
        None => None,
    };
    let seq = m.seq().as_bytes();
    // The PAM as base sets, read along the top strand in each direction.
    let forward: Vec<u8> = pam.iter().map(|&b| bases(b)).collect();
    let reverse: Vec<u8> = pam.iter().rev().map(|&b| complement(b)).collect();
    let matches = |pattern: &[u8], start: usize| -> bool {
        pattern.iter().enumerate().all(|(i, &p)| {
            seq.get(if circular {
                (start + i) % len
            } else {
                start + i
            })
            .is_some_and(|&b| bases(b) & p != 0)
        })
    };
    let starts = if circular {
        len
    } else {
        len.saturating_sub(pam_len).saturating_add(1)
    };
    let mut out: Vec<Candidate> = Vec::new();
    let mut skipped_ambiguous = 0usize;
    let mut truncated = false;
    let mut examined = 0usize;
    'scan: for start in 0..starts {
        for strand in [Strand::Forward, Strand::Reverse] {
            let pattern = if strand == Strand::Forward {
                &forward
            } else {
                &reverse
            };
            if !matches(pattern, start) {
                continue;
            }
            examined += 1;
            if examined > MAX_CANDIDATES {
                truncated = true;
                break 'scan;
            }
            let Some(pam_range) = span(start, pam_len, len, circular) else {
                continue;
            };
            // The protospacer sits on the side of the PAM the nuclease says, which in
            // top-strand coordinates depends on the strand as well.
            let before = matches!(
                (strand, n.pam_side),
                (Strand::Forward, super::nuclease::PamSide::ThreePrime)
                    | (Strand::Reverse, super::nuclease::PamSide::FivePrime)
            );
            let protospacer = if before {
                let Some(from) = back(start, spacer_len, len, circular) else {
                    continue;
                };
                let Some(r) = span(from, spacer_len, len, circular) else {
                    continue;
                };
                r
            } else {
                let Some(from) = forward_of(pam_range, len, circular) else {
                    continue;
                };
                let Some(r) = span(from, spacer_len, len, circular) else {
                    continue;
                };
                r
            };
            let top = m.seq().slice(protospacer, m.topology())?;
            if top.iter().any(|b| !is_acgt(*b)) {
                skipped_ambiguous += 1;
                continue;
            }
            let spacer = if strand == Strand::Forward {
                top
            } else {
                revcomp(&top)
            };
            let pam_bytes = m.seq().slice(pam_range, m.topology())?;
            let pam_text = if strand == Strand::Forward {
                pam_bytes
            } else {
                revcomp(&pam_bytes)
            };
            let cut = n.cut_site(protospacer, strand, len, m.topology());
            if !in_target(target, &cut, protospacer, len) {
                continue;
            }
            out.push(score(
                m,
                n,
                o,
                &spacer,
                &pam_text,
                protospacer,
                pam_range,
                strand,
                cut,
            ));
        }
    }
    let found = out.len();
    out.sort_by(|a, b| {
        a.penalty
            .partial_cmp(&b.penalty)
            .unwrap_or(std::cmp::Ordering::Equal)
            // Ties break on position and then strand, so the order never depends on how the
            // candidates happened to be collected.
            .then(a.protospacer.start.cmp(&b.protospacer.start))
            .then(a.spacer.cmp(&b.spacer))
    });
    out.truncate(count);
    let mut notes = Vec::new();
    if truncated {
        notes.push(format!(
            "more than {MAX_CANDIDATES} possible guides: the scan stopped early, so narrow the \
             target range"
        ));
    }
    if skipped_ambiguous > 0 {
        notes.push(format!(
            "{skipped_ambiguous} possible guides were skipped: the sequence there has ambiguity \
             codes, which can't be ordered as an oligo"
        ));
    }
    if matches!(n.cut, super::nuclease::CutGeometry::None) {
        notes.push(format!(
            "{} does not cut: these are binding sites, scored as guides",
            n.name
        ));
    }
    Ok(Report {
        nuclease: n.name.clone(),
        pam: n.pam.clone(),
        spacer_len,
        candidates: out,
        found,
        skipped_ambiguous,
        truncated,
        notes,
    })
}

/// Whether a candidate falls in the target: by its cut where there is one, otherwise by its
/// protospacer overlapping.
fn in_target(target: Option<Range>, cut: &CutSite, protospacer: Range, len: usize) -> bool {
    let Some(t) = target else { return true };
    match cut.top.or(cut.bottom) {
        Some(at) => {
            // A cut is a boundary between residues: it is in the target when either of the
            // residues it separates is.
            t.contains(at, len) || (at > 0 && t.contains(at - 1, len))
        }
        None => {
            let (a, b) = protospacer.segments(len);
            a.chain(b.into_iter().flatten()).any(|p| t.contains(p, len))
        }
    }
}

pub(super) fn is_acgt(b: u8) -> bool {
    matches!(b.to_ascii_uppercase(), b'A' | b'C' | b'G' | b'T')
}

pub(super) fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|&b| match b.to_ascii_uppercase() {
            b'A' => b'T',
            b'T' | b'U' => b'A',
            b'C' => b'G',
            b'G' => b'C',
            other => other,
        })
        .collect()
}

/// The range of `length` residues from `start`, wrapping on a circular molecule.
pub(super) fn span(start: usize, length: usize, len: usize, circular: bool) -> Option<Range> {
    if len == 0 || length == 0 || length >= len || start >= len {
        return None;
    }
    let end = start.checked_add(length)?;
    if end <= len {
        Some(Range::new(start, end))
    } else if circular {
        Some(Range::new(start, end - len))
    } else {
        None
    }
}

/// The position `n` residues before `start`.
pub(super) fn back(start: usize, n: usize, len: usize, circular: bool) -> Option<usize> {
    if n <= start {
        Some(start - n)
    } else if circular {
        len.checked_sub(n - start)
    } else {
        None
    }
}

/// The position just past a range's end.
pub(super) fn forward_of(r: Range, len: usize, circular: bool) -> Option<usize> {
    if r.end < len {
        Some(r.end)
    } else if circular {
        Some(0)
    } else {
        None
    }
}

/// Longest run of one base.
fn longest_run(s: &[u8]) -> usize {
    let (mut best, mut run) = (0usize, 0usize);
    let mut prev = None;
    for &b in s {
        run = if Some(b) == prev { run + 1 } else { 1 };
        prev = Some(b);
        best = best.max(run);
    }
    best
}

/// Longest dinucleotide repeat, counted in units (ATATAT is 3).
fn longest_dinucleotide(s: &[u8]) -> usize {
    let mut best = 0usize;
    for i in 0..s.len().saturating_sub(1) {
        let (Some(&a), Some(&b)) = (s.get(i), s.get(i + 1)) else {
            break;
        };
        if a == b {
            continue;
        }
        let mut units = 1usize;
        let mut j = i + 2;
        while s.get(j) == Some(&a) && s.get(j + 1) == Some(&b) {
            units += 1;
            j += 2;
        }
        best = best.max(units);
    }
    best
}

/// Whether `spacer` contains `e`'s recognition site on either strand.
fn has_site(spacer: &[u8], e: &Enzyme) -> bool {
    let site = e.site.as_bytes();
    if site.is_empty() || site.len() > spacer.len() {
        return false;
    }
    let fwd: Vec<u8> = site.iter().map(|&b| bases(b)).collect();
    let rev: Vec<u8> = site.iter().rev().map(|&b| complement(b)).collect();
    (0..=spacer.len() - site.len()).any(|i| {
        [&fwd, &rev].iter().any(|pattern| {
            pattern
                .iter()
                .enumerate()
                .all(|(k, &p)| spacer.get(i + k).is_some_and(|&b| bases(b) & p != 0))
        })
    })
}

/// How far a cut is from `edit`, the short way round a circular molecule.
fn distance(cut: usize, edit: usize, len: usize, circular: bool) -> usize {
    let direct = cut.abs_diff(edit);
    if circular {
        direct.min(len.saturating_sub(direct))
    } else {
        direct
    }
}

#[allow(clippy::too_many_arguments)]
fn score(
    m: &Molecule,
    _n: &Nuclease,
    o: &Options,
    spacer: &[u8],
    pam: &[u8],
    protospacer: Range,
    pam_range: Range,
    strand: Strand,
    cut: CutSite,
) -> Candidate {
    let len = m.len();
    let circular = m.topology() == Topology::Circular;
    let mut penalty = 0.0f64;
    let mut warnings = Vec::new();
    let gc = gc_fraction(spacer).unwrap_or(0.0);
    let gc_percent = gc * 100.0;

    // GC content: 2 points per percentage point outside 40-70 %, and 10 more when it is far
    // outside, where guides are markedly less active.
    let outside = if gc_percent < 40.0 {
        40.0 - gc_percent
    } else if gc_percent > 70.0 {
        gc_percent - 70.0
    } else {
        0.0
    };
    if outside > 0.0 {
        penalty += (2.0 * outside).min(30.0);
        warnings.push(format!(
            "GC content {gc_percent:.0} %: guides work best between 40 and 70 %"
        ));
        if !(25.0..=80.0).contains(&gc_percent) {
            penalty += 10.0;
        }
    }

    // Poly-T: a Pol III terminator inside the guide.
    if o.u6 && spacer.windows(4).any(|w| w.eq_ignore_ascii_case(b"TTTT")) {
        penalty += 25.0;
        warnings.push(
            "TTTT in the spacer: RNA polymerase III stops there, so a guide expressed from a U6 \
             promoter is cut short"
                .to_string(),
        );
    }

    // Runs and repeats.
    let run = longest_run(spacer);
    if run >= 5 {
        penalty += 20.0;
        warnings.push(format!("{run} identical bases in a row"));
    } else if run == 4 {
        penalty += 10.0;
        warnings.push("four identical bases in a row".to_string());
    }
    let repeat = longest_dinucleotide(spacer);
    if repeat >= 4 {
        penalty += 10.0;
        warnings.push(format!("a dinucleotide repeated {repeat} times"));
    }

    // U6 transcription starts best with G.
    if o.u6
        && spacer
            .first()
            .is_some_and(|b| !b.eq_ignore_ascii_case(&b'G'))
    {
        penalty += 5.0;
        warnings.push(
            "the spacer doesn't start with G: the ordering oligos add one, making the guide one \
             base longer"
                .to_string(),
        );
    }

    // A cloning enzyme's site inside the spacer.
    for e in &o.avoid {
        if has_site(spacer, e) {
            penalty += 20.0;
            warnings.push(format!(
                "the spacer contains a {} site ({}), which would cut it during cloning",
                e.name, e.site
            ));
        }
    }

    // Distance from the intended edit.
    if let (Some(edit), Some(at)) = (o.edit_at, cut.top.or(cut.bottom)) {
        let d = distance(at, edit, len, circular);
        if d > HDR_WINDOW {
            penalty += ((d - HDR_WINDOW) as f64).min(30.0);
            warnings.push(format!(
                "the cut is {d} bases from the edit: homology-directed repair drops off quickly \
                 beyond about {HDR_WINDOW}"
            ));
        }
    }

    // A hairpin in the spacer, by the RNA model: the guide is RNA, and an RNA helix of the
    // same sequence is more stable than the DNA one.
    if let Some(h) = structure::hairpin_rna(spacer, &o.conditions)
        && h.dg <= structure::RNA_HAIRPIN_WARN
    {
        penalty += (2.0 * (structure::RNA_HAIRPIN_WARN - h.dg)).min(15.0);
        warnings.push(format!(
            "the spacer folds on itself (RNA ΔG {:.1} kcal/mol over {} base pairs)",
            h.dg, h.stem
        ));
    }

    if cut.outside {
        warnings.push(
            "the cut falls outside this linear molecule: it would need the sequence that \
             continues past the end"
                .to_string(),
        );
    }

    let in_features = overlapping(m, protospacer)
        .into_iter()
        .map(|f| f.to_string())
        .collect();

    Candidate {
        spacer: String::from_utf8_lossy(spacer).to_ascii_uppercase(),
        pam: String::from_utf8_lossy(pam).to_ascii_uppercase(),
        protospacer,
        pam_range,
        strand,
        cut,
        gc_percent,
        score: (FULL_SCORE - penalty).max(0.0),
        in_features,
        warnings,
        penalty,
    }
}

/// Names of the features a range overlaps, in order, without repeats.
pub(super) fn overlapping(m: &Molecule, r: Range) -> Vec<&str> {
    let len = m.len();
    let mut seen = BTreeSet::new();
    let mut out = Vec::new();
    for f in m.features() {
        let hit = f.segments.iter().any(|s| {
            let (a, b) = s.range.segments(len);
            a.chain(b.into_iter().flatten()).any(|p| r.contains(p, len))
        });
        if hit && seen.insert(f.name.as_str()) {
            out.push(f.name.as_str());
        }
    }
    out
}

/// A name for a guide: `gr` followed by the feature it targets, or by where it cuts.
///
/// The feature is the smallest one containing the cut, so a guide inside a CDS is named after
/// the CDS rather than the plasmid-wide feature around it; guides already kept on the molecule
/// are not used as stems. Where no feature contains the cut, the name carries the 1-based
/// position of the base just after it, as the sequence view numbers bases. A name already in
/// `taken` gets `-2`, `-3` and so on, and the user can rename it afterwards like any feature.
pub fn suggested_name(m: &Molecule, c: &Candidate, taken: &[String]) -> String {
    let at = c.cut.top.or(c.cut.bottom);
    let stem = feature_stem(m, c, at).unwrap_or_else(|| {
        let pos = at.unwrap_or(c.protospacer.start).saturating_add(1);
        pos.to_string()
    });
    let base = format!("{NAME_PREFIX}{stem}");
    if !taken.iter().any(|t| t == &base) {
        return base;
    }
    for n in 2..=MAX_NAME_TRIES {
        let candidate = format!("{base}-{n}");
        if !taken.iter().any(|t| t == &candidate) {
            return candidate;
        }
    }
    base
}

/// The smallest feature containing the cut (or overlapping the protospacer when nothing is
/// cut), as a name stem fit to go in an oligo name.
fn feature_stem(m: &Molecule, c: &Candidate, at: Option<usize>) -> Option<String> {
    let len = m.len();
    let mut best: Option<(usize, String)> = None;
    for f in m.features() {
        // Don't name a guide after another guide.
        if f.kind == FEATURE_KIND && f.name.starts_with(NAME_PREFIX) {
            continue;
        }
        let covers = f.segments.iter().any(|s| match at {
            Some(at) => s.range.contains(at, len) || (at > 0 && s.range.contains(at - 1, len)),
            None => {
                let (a, b) = s.range.segments(len);
                a.chain(b.into_iter().flatten())
                    .any(|p| c.protospacer.contains(p, len))
            }
        });
        if !covers {
            continue;
        }
        let size: usize = f.segments.iter().map(|s| s.range.len_on(len)).sum();
        let stem = sanitise(&f.name);
        if stem.is_empty() {
            continue;
        }
        if best.as_ref().is_none_or(|(b, _)| size < *b) {
            best = Some((size, stem));
        }
    }
    best.map(|(_, stem)| stem)
}

/// A feature name reduced to what belongs in an oligo name: letters, digits, `-` and `_`.
fn sanitise(name: &str) -> String {
    name.chars()
        .filter(|c| c.is_ascii_alphanumeric() || *c == '-' || *c == '_')
        .take(MAX_STEM)
        .collect()
}

/// How the guide is cloned, and so what has to be ordered.
#[derive(Debug, Clone, PartialEq)]
pub struct OrderFormat {
    /// Overhang added to the 5' end of the top oligo.
    pub forward_prefix: String,
    /// Overhang added to the 5' end of the bottom oligo.
    pub reverse_prefix: String,
    /// Add a G at the 5' end when the spacer hasn't got one (U6 transcription starts with G).
    pub prepend_g: bool,
}

impl Default for OrderFormat {
    /// The overhangs of the common U6 guide vectors, cut with BbsI or BsmBI (as in the
    /// published pX330 and lentiCRISPRv2 cloning protocols, Ran F. A. et al. (2013) Nat.
    /// Protoc. 8:2281-2308). They are a default, not a fact about a user's vector.
    fn default() -> Self {
        OrderFormat {
            forward_prefix: "CACC".to_string(),
            reverse_prefix: "AAAC".to_string(),
            prepend_g: true,
        }
    }
}

/// The two oligos to order, which anneal into the insert for a guide vector.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Oligos {
    /// Top oligo, 5'→3'.
    pub forward: String,
    /// Bottom oligo, 5'→3'.
    pub reverse: String,
    /// The guide as it will be transcribed, after any added G.
    pub guide: String,
    pub notes: Vec<String>,
}

/// The oligos to order for `spacer`.
pub fn order(spacer: &str, f: &OrderFormat) -> Result<Oligos, CrisprError> {
    let spacer: Vec<u8> = spacer
        .bytes()
        .filter(|b| !b.is_ascii_whitespace())
        .map(|b| b.to_ascii_uppercase())
        .collect();
    if spacer.is_empty() {
        return Err(CrisprError::Invalid("the spacer is empty".to_string()));
    }
    if let Some(&bad) = spacer.iter().find(|b| !is_acgt(**b)) {
        return Err(CrisprError::Invalid(format!(
            "'{}' isn't A, C, G or T: a spacer with ambiguity codes can't be ordered",
            bad as char
        )));
    }
    let mut notes = Vec::new();
    let mut guide = spacer.clone();
    if f.prepend_g && guide.first() != Some(&b'G') {
        guide.insert(0, b'G');
        notes.push(format!(
            "a G was added at the 5' end, so the guide is {} bases: U6 transcription starts best \
             with G",
            guide.len()
        ));
    }
    let prefix = |s: &str, what: &str| -> Result<Vec<u8>, CrisprError> {
        let v: Vec<u8> = s.bytes().map(|b| b.to_ascii_uppercase()).collect();
        if v.len() > MAX_ADAPTER {
            return Err(CrisprError::Invalid(format!(
                "the {what} overhang is longer than {MAX_ADAPTER} bases"
            )));
        }
        if let Some(&bad) = v.iter().find(|b| !is_acgt(**b)) {
            return Err(CrisprError::Invalid(format!(
                "'{}' in the {what} overhang isn't A, C, G or T",
                bad as char
            )));
        }
        Ok(v)
    };
    let fwd = prefix(&f.forward_prefix, "forward")?;
    let rev = prefix(&f.reverse_prefix, "reverse")?;
    notes.push(
        "the overhangs are those of the common U6 guide vectors cut with BbsI or BsmBI: check \
         them against the vector you use"
            .to_string(),
    );
    let forward: Vec<u8> = fwd.iter().chain(guide.iter()).copied().collect();
    let reverse: Vec<u8> = rev.iter().chain(revcomp(&guide).iter()).copied().collect();
    Ok(Oligos {
        forward: String::from_utf8_lossy(&forward).into_owned(),
        reverse: String::from_utf8_lossy(&reverse).into_owned(),
        guide: String::from_utf8_lossy(&guide).into_owned(),
        notes,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::crispr::nuclease::{Overhang, lookup};
    use snappiesnap_doc::{Alphabet, NewFeature, Qualifier, Segment, Seq};

    fn mol(s: &str, topology: Topology) -> Molecule {
        Molecule::new("m", Seq::new(Alphabet::Dna, s).unwrap(), topology).unwrap()
    }

    fn spcas9() -> &'static Nuclease {
        lookup("SpCas9").unwrap()
    }

    #[test]
    fn a_single_site_is_found_on_the_right_strand() {
        // One 20-base protospacer followed by AGG.
        let proto = "GTCAGACTGATCGTACGGAT";
        let seq = format!("TTTT{proto}AGGTTTT");
        let m = mol(&seq, Topology::Linear);
        let o = Options {
            spacer_len: Some(20),
            ..Options::default()
        };
        let r = candidates(&m, spcas9(), &o).unwrap();
        let hit = r
            .candidates
            .iter()
            .find(|c| c.spacer == proto)
            .expect("the protospacer is found");
        assert_eq!(hit.strand, Strand::Forward);
        assert_eq!(hit.pam, "AGG");
        assert_eq!(hit.protospacer, Range::new(4, 24));
        assert_eq!(hit.pam_range, Range::new(24, 27));
        // Blunt, 3 bases from the PAM: 24 - 3 = 21.
        assert_eq!((hit.cut.top, hit.cut.bottom), (Some(21), Some(21)));
        assert_eq!(hit.cut.overhang, Overhang::Blunt);

        // The reverse complement of the same construct gives the same guide on the other
        // strand, with the same spacer sequence.
        let rc = String::from_utf8(revcomp(seq.as_bytes())).unwrap();
        let m = mol(&rc, Topology::Linear);
        let r = candidates(&m, spcas9(), &o).unwrap();
        let hit = r
            .candidates
            .iter()
            .find(|c| c.spacer == proto)
            .expect("the same guide on the reverse strand");
        assert_eq!(hit.strand, Strand::Reverse);
        assert_eq!(hit.pam, "AGG");
    }

    #[test]
    fn cas12a_takes_the_spacer_on_the_other_side_of_its_pam() {
        let proto = "GTCAGACTGATCGTACGGATCAG";
        let m = mol(&format!("CCCCTTTA{proto}CCCC"), Topology::Linear);
        let o = Options {
            spacer_len: Some(23),
            ..Options::default()
        };
        let r = candidates(&m, lookup("AsCas12a").unwrap(), &o).unwrap();
        let hit = r
            .candidates
            .iter()
            .find(|c| c.spacer == proto)
            .expect("the protospacer is found");
        assert_eq!((hit.pam.as_str(), hit.strand), ("TTTA", Strand::Forward));
        assert_eq!(hit.protospacer, Range::new(8, 31));
        // Staggered: 18 and 23 from the PAM-proximal end (8), so 26 and 31.
        assert_eq!((hit.cut.top, hit.cut.bottom), (Some(26), Some(31)));
        assert_eq!(hit.cut.overhang, Overhang::FivePrime { bases: 5 });
    }

    #[test]
    fn guides_are_found_across_the_origin() {
        // A protospacer ending at the origin, with its PAM at the very start.
        let proto = "GTCAGACTGATCGTACGGAT";
        let seq = format!("{}{proto}", "AGGCCCCCCCCCCCCCCCCCCCCCCCC");
        // The molecule starts with AGG, so the protospacer at its end wraps round to it.
        let m = mol(&seq, Topology::Circular);
        let o = Options {
            spacer_len: Some(20),
            ..Options::default()
        };
        let r = candidates(&m, spcas9(), &o).unwrap();
        let hit = r
            .candidates
            .iter()
            .find(|c| c.spacer == proto)
            .expect("a guide across the origin");
        assert_eq!(hit.pam, "AGG");
        assert!(hit.protospacer.is_wrapping() || hit.protospacer.end == m.len());
        // The cut is 3 bases before the origin.
        assert_eq!(hit.cut.top, Some(m.len() - 3));
    }

    #[test]
    fn the_rules_cost_points_and_say_why() {
        let m = mol("AAAA", Topology::Linear);
        assert!(
            candidates(&m, spcas9(), &Options::default()).is_err(),
            "too short"
        );

        // A spacer full of T, with poly-T, a long run and low GC.
        let bad = "TTTTTTTTTTTTTTTTTTTT";
        let m = mol(&format!("CC{bad}TGGCC"), Topology::Linear);
        let o = Options {
            spacer_len: Some(20),
            ..Options::default()
        };
        let r = candidates(&m, spcas9(), &o).unwrap();
        let hit = r.candidates.iter().find(|c| c.spacer == bad).unwrap();
        assert!(hit.score < 40.0, "score {}", hit.score);
        let why = hit.warnings.join(" | ");
        assert!(why.contains("TTTT"), "{why}");
        assert!(why.contains("GC content"), "{why}");
        assert!(why.contains("identical bases"), "{why}");

        // A balanced spacer starting with G breaks nothing.
        let good = "GTCAGACTGATCGTACGGAT";
        let m = mol(&format!("CC{good}TGGCC"), Topology::Linear);
        let r = candidates(&m, spcas9(), &o).unwrap();
        let hit = r.candidates.iter().find(|c| c.spacer == good).unwrap();
        assert_eq!(hit.warnings, Vec::<String>::new());
        assert_eq!(hit.score, 100.0);
    }

    #[test]
    fn a_cloning_site_in_the_spacer_is_penalised() {
        let spacer = "GTCAGAAGACGATCGTACGG"; // contains GAAGAC, the BbsI site
        let m = mol(&format!("CC{spacer}TGGCC"), Topology::Linear);
        let bbsi = Enzyme::parse("BbsI", "GAAGAC(2/6)", true).unwrap();
        let o = Options {
            spacer_len: Some(20),
            avoid: vec![bbsi],
            ..Options::default()
        };
        let r = candidates(&m, spcas9(), &o).unwrap();
        let hit = r.candidates.iter().find(|c| c.spacer == spacer).unwrap();
        assert!(
            hit.warnings.iter().any(|w| w.contains("BbsI")),
            "{:?}",
            hit.warnings
        );
    }

    #[test]
    fn the_target_range_keeps_the_cut_where_it_is_wanted() {
        let seq = "GTCAGACTGATCGTACGGATAGGTCAGACTGATCGTACGGATAGGTCAGACTGATCGTACGGATAGG";
        let m = mol(seq, Topology::Linear);
        let all = candidates(
            &m,
            spcas9(),
            &Options {
                spacer_len: Some(20),
                ..Options::default()
            },
        )
        .unwrap();
        let narrow = candidates(
            &m,
            spcas9(),
            &Options {
                spacer_len: Some(20),
                target: Some(Range::new(0, 25)),
                ..Options::default()
            },
        )
        .unwrap();
        assert!(narrow.found < all.found && narrow.found > 0);
        for c in &narrow.candidates {
            let at = c.cut.top.unwrap();
            assert!(at <= 25, "cut at {at} is outside the target");
        }
    }

    #[test]
    fn guides_are_named_after_a_feature_or_a_position() {
        let proto = "GTCAGACTGATCGTACGGAT";
        let mut m = mol(&format!("CCCC{proto}AGGCCCC"), Topology::Linear);
        let r = candidates(
            &m,
            spcas9(),
            &Options {
                spacer_len: Some(20),
                ..Options::default()
            },
        )
        .unwrap();
        let hit = r.candidates.iter().find(|c| c.spacer == proto).unwrap();
        // No feature there: the name carries the position just after the cut (0-based 21).
        assert_eq!(suggested_name(&m, hit, &[]), "gr22");
        // A feature over the cut names it, with the spaces taken out.
        m.add_feature(NewFeature {
            name: "EGFP 1".to_string(),
            kind: "CDS".to_string(),
            strand: Strand::Forward,
            segments: vec![Segment {
                range: Range::new(2, 28),
            }],
            qualifiers: vec![Qualifier {
                name: "note".to_string(),
                values: vec!["x".to_string()],
            }],
            color: None,
        })
        .unwrap();
        assert_eq!(suggested_name(&m, hit, &[]), "grEGFP1");
        // A name already taken gets a number.
        assert_eq!(
            suggested_name(&m, hit, &["grEGFP1".to_string()]),
            "grEGFP1-2"
        );
        assert_eq!(
            suggested_name(&m, hit, &["grEGFP1".to_string(), "grEGFP1-2".to_string()]),
            "grEGFP1-3"
        );
        // A guide already on the molecule is not used as a stem: the smallest other feature
        // wins, and a guide feature is skipped.
        m.add_feature(NewFeature {
            name: "grEGFP1".to_string(),
            kind: FEATURE_KIND.to_string(),
            strand: Strand::Forward,
            segments: vec![Segment {
                range: Range::new(4, 24),
            }],
            qualifiers: Vec::new(),
            color: None,
        })
        .unwrap();
        assert_eq!(suggested_name(&m, hit, &[]), "grEGFP1");
    }

    #[test]
    fn ordering_oligos_anneal() {
        let o = order("GTCAGACTGATCGTACGGAT", &OrderFormat::default()).unwrap();
        assert_eq!(o.forward, "CACCGTCAGACTGATCGTACGGAT");
        assert_eq!(o.reverse, "AAACATCCGTACGATCAGTCTGAC");
        assert_eq!(o.guide, "GTCAGACTGATCGTACGGAT");
        // The oligos' variable parts are each other's reverse complement, so they anneal.
        let f = o.forward.as_bytes().get(4..).unwrap().to_vec();
        let r = o.reverse.as_bytes().get(4..).unwrap().to_vec();
        assert_eq!(revcomp(&f), r);

        // A spacer without a 5' G gets one, and says so.
        let o = order("ATCAGACTGATCGTACGGAT", &OrderFormat::default()).unwrap();
        assert_eq!(o.guide, "GATCAGACTGATCGTACGGAT");
        assert!(o.notes.iter().any(|n| n.contains("added at the 5' end")));

        // Refusals, not panics.
        assert!(order("", &OrderFormat::default()).is_err());
        assert!(order("ACGTN", &OrderFormat::default()).is_err());
        assert!(
            order(
                "ACGT",
                &OrderFormat {
                    forward_prefix: "XX".to_string(),
                    ..OrderFormat::default()
                }
            )
            .is_err()
        );
    }

    #[test]
    fn hostile_molecules_do_not_panic() {
        let o = Options::default();
        for (seq, topology) in [
            ("", Topology::Linear),
            ("A", Topology::Linear),
            ("A", Topology::Circular),
            ("ACGT", Topology::Circular),
            ("NNNNNNNNNNNNNNNNNNNNNNNNNN", Topology::Circular),
            ("GGGGGGGGGGGGGGGGGGGGGGGGGGGG", Topology::Circular),
            ("AGGAGGAGGAGGAGGAGGAGGAGGAGGAGG", Topology::Circular),
        ] {
            let m = mol(seq, topology);
            let _ = candidates(&m, spcas9(), &o);
            for n in super::super::nuclease::builtin().values() {
                let _ = candidates(&m, n, &o);
            }
        }
        // Every spacer length the nuclease allows, on a molecule just long enough.
        let m = mol(&"ACGT".repeat(50), Topology::Circular);
        for n in super::super::nuclease::builtin().values() {
            for spacer in n.min_spacer..=n.max_spacer {
                let _ = candidates(
                    &m,
                    n,
                    &Options {
                        spacer_len: Some(spacer),
                        count: 0,
                        ..Options::default()
                    },
                );
            }
        }
    }
}
