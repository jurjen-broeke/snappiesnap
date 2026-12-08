//! Designing guides for a type VI nuclease: knocking a transcript down rather than editing DNA.
//!
//! Cas13 binds RNA. There is no PAM to find, no break in a construct and no repair to simulate,
//! so this is a different job from [`crate::crispr::guide`] and has its own module: every
//! window of the chosen length along the transcript is a possible target, and the crRNA spacer
//! is its reverse complement, written as RNA.
//!
//! # What the score is made of
//!
//! Each candidate starts at 100 and loses points for the things a lab can see in the sequence:
//!
//! - **GC content** outside [`MIN_GC`]-[`MAX_GC`]. Very low GC binds weakly and very high GC
//!   folds; the window is the one usually recommended for RNA-targeting guides and is a rule of
//!   thumb, not a measurement.
//! - **A long homopolymer run.** Four or more identical bases in a row are penalised. A run of
//!   T in the DNA template terminates RNA polymerase III, which is what a U6 cassette uses, so
//!   a spacer with `UUUU` in it may never be made in the first place. This is a constraint of
//!   the expression cassette, not of Cas13.
//! - **The spacer folding on itself**, by the RNA model of [`crate::structure::hairpin_rna`]
//!   (Xia 1998, Mathews 2004). A spacer paired with itself is not available to pair with the
//!   transcript.
//! - **The target folding on itself**, by the same model over the window alone. Cas13d is
//!   reported to be sensitive to structure in its target, and a window that is itself a hairpin
//!   is a poorer bet than an open one.
//!
//! # What it deliberately does not do
//!
//! - **No protospacer flanking site.** See [`crate::crispr::nuclease::builtin`]: the reported
//!   preferences disagree between sources, so none is applied.
//! - **No accessibility of the whole transcript.** The fold computed here is of the target
//!   window on its own. Real accessibility depends on the fold of the entire message, and on
//!   the proteins bound to it, and this is not that number.
//! - **No knockdown efficiency, and no collateral activity.** Nothing here predicts how far a
//!   message will drop, or what else is cut once the enzyme is activated.
//! - **No direct repeat.** The crRNA is the spacer fused to the ortholog's repeat, which is not
//!   shipped, so the spacer is reported alone and must be fused by whoever orders it.
//!
//! # Which strand
//!
//! The spacer is complementary to the transcript, and the transcript is a single strand. By
//! default the molecule is read as the message itself, 5'→3' along the top strand; pass
//! [`Options::strand`] as [`Strand::Reverse`] when the document holds the gene the other way
//! round. Nothing here guesses which it is: a gene has a direction the sequence alone does not
//! show, and guessing it wrong would design every guide against the wrong strand.

use serde::Serialize;
use snappiesnap_doc::{Molecule, Range, Strand, Topology};

use super::CrisprError;
use super::guide::{is_acgt, overlapping, revcomp, span};
use super::nuclease::Nuclease;
use crate::structure;
use crate::tm::TmConditions;

/// Lowest GC fraction of a spacer that goes unpenalised, as a percentage.
pub const MIN_GC: f64 = 30.0;
/// Highest GC fraction of a spacer that goes unpenalised, as a percentage.
pub const MAX_GC: f64 = 70.0;
/// A run of this many identical bases is penalised.
pub const MAX_RUN: usize = 4;
/// Candidates examined in one call, however long the transcript.
pub const MAX_WINDOWS: usize = 2_000_000;
/// Candidates returned when the caller doesn't say.
pub const DEFAULT_COUNT: usize = 20;

/// A full score, before penalties.
const FULL_SCORE: f64 = 100.0;

/// What to design.
#[derive(Debug, Clone, PartialEq)]
pub struct Options {
    /// Where to look along the transcript; `None` is all of it.
    pub target: Option<Range>,
    /// Spacer length; `None` is the nuclease's default.
    pub spacer_len: Option<usize>,
    /// Which strand of the molecule is the message. See the module docs.
    pub strand: Strand,
    /// Candidates to return, best first.
    pub count: usize,
    pub conditions: TmConditions,
}

impl Default for Options {
    fn default() -> Self {
        Options {
            target: None,
            spacer_len: None,
            strand: Strand::Forward,
            count: DEFAULT_COUNT,
            conditions: TmConditions::default(),
        }
    }
}

/// One possible guide against a transcript.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Candidate {
    /// The crRNA spacer, 5'→3', written as RNA: the reverse complement of the target window.
    pub spacer: String,
    /// The stretch of the message it pairs with, 5'→3' along the message, as RNA.
    pub target: String,
    /// Where that stretch is, in the molecule's top-strand coordinates; wraps on a circular
    /// molecule.
    pub range: Range,
    /// Which strand of the molecule the message is on.
    pub strand: Strand,
    pub gc_percent: f64,
    /// ΔG°37 of the most stable fold of the spacer itself, kcal/mol. `None` where it has no
    /// stem, or where the best one it has would cost energy to form.
    pub spacer_fold: Option<f64>,
    /// ΔG°37 of the most stable fold of the target window itself, kcal/mol, on the same terms.
    pub target_fold: Option<f64>,
    /// 0-100: 100 breaks no rule. Sequence-based only.
    pub score: f64,
    /// Features the target window overlaps, so a user can see which exon or domain it hits.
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
    /// The molecule the guides were designed against.
    pub transcript: String,
    pub spacer_len: usize,
    pub strand: Strand,
    /// Candidates, best first.
    pub candidates: Vec<Candidate>,
    /// How many windows were usable, before the list was cut to `count`.
    pub found: usize,
    /// Windows skipped because the sequence there isn't plain A/C/G/U.
    pub skipped_ambiguous: usize,
    /// Set when the scan hit [`MAX_WINDOWS`] and stopped early.
    pub truncated: bool,
    pub notes: Vec<String>,
}

/// Write `s` as RNA: upper case, with T read as U.
fn as_rna(s: &[u8]) -> String {
    s.iter()
        .map(|b| match b.to_ascii_uppercase() {
            b'T' => 'U',
            o => o as char,
        })
        .collect()
}

/// The longest run of one base in `s`.
fn longest_run(s: &[u8]) -> usize {
    let mut best = 0;
    let mut run = 0;
    let mut prev = None;
    for &b in s {
        if Some(b) == prev {
            run += 1;
        } else {
            run = 1;
            prev = Some(b);
        }
        best = best.max(run);
    }
    best
}

/// Design guides for `n` against the transcript in `m`.
pub fn candidates(m: &Molecule, n: &Nuclease, o: &Options) -> Result<Report, CrisprError> {
    if !n.targets_rna() {
        return Err(CrisprError::Invalid(format!(
            "{} cuts DNA, not RNA: design its guides with the DNA guide command, which finds \
             its PAM and its cut",
            n.name
        )));
    }
    if !m.seq().alphabet().is_nucleotide() {
        return Err(CrisprError::Invalid(
            "a transcript is a nucleotide sequence, not a protein".to_string(),
        ));
    }
    let len = m.len();
    let spacer_len = o.spacer_len.unwrap_or(n.default_spacer);
    if !n.accepts_spacer(spacer_len) {
        return Err(CrisprError::Invalid(format!(
            "{} uses a spacer of {} to {} bases, not {spacer_len}",
            n.name, n.min_spacer, n.max_spacer
        )));
    }
    if len <= spacer_len {
        return Err(CrisprError::Invalid(format!(
            "the transcript is {len} bases, too short for a {spacer_len}-base guide"
        )));
    }
    let reverse = o.strand == Strand::Reverse;
    let circular = m.topology() == Topology::Circular;
    let count = o.count.clamp(1, MAX_WINDOWS);

    let mut candidates: Vec<Candidate> = Vec::new();
    let mut skipped_ambiguous = 0usize;
    let mut truncated = false;
    let starts = if circular {
        len
    } else {
        len.saturating_sub(spacer_len).saturating_add(1)
    };
    for start in 0..starts {
        if candidates.len() >= MAX_WINDOWS {
            truncated = true;
            break;
        }
        let Some(range) = span(start, spacer_len, len, circular) else {
            continue;
        };
        // Only windows inside the region asked for.
        if let Some(t) = o.target
            && !inside(range, t, len, circular)
        {
            continue;
        }
        let window = m.seq().slice(range, m.topology())?;
        if !window.iter().all(|&b| is_acgt(b)) {
            skipped_ambiguous += 1;
            continue;
        }
        // The message read 5'→3', then the spacer that pairs with it.
        let message = if reverse { revcomp(&window) } else { window };
        let spacer = revcomp(&message);
        candidates.push(judge(m, range, o, n, &message, &spacer));
    }

    let found = candidates.len();
    // Best first, then by where it sits, so the order never depends on the scan.
    candidates.sort_by(|a, b| {
        a.penalty
            .partial_cmp(&b.penalty)
            .unwrap_or(std::cmp::Ordering::Equal)
            .then(a.range.start.cmp(&b.range.start))
            .then(a.spacer.cmp(&b.spacer))
    });
    candidates.truncate(count);

    let mut notes = vec![
        format!(
            "{} cuts the transcript, not the DNA: these guides knock a message down and leave \
             the construct as it is",
            n.name
        ),
        "no flanking-site requirement is applied: the reported preferences disagree between \
         sources, so none would be safe to rule guides out with"
            .to_string(),
        "the score is sequence-based: the fold shown for a target is of that window alone, not \
         of the whole message, and nothing here predicts how far the message will drop or what \
         else the enzyme cuts once it is active"
            .to_string(),
        format!(
            "the spacer is reported alone: the {} direct repeat it has to be fused to is not \
             shipped, because no reference checked gives one to the standard a reagent needs",
            n.name
        ),
    ];
    notes.push(match o.strand {
        Strand::Reverse => "the bottom strand was read as the message".to_string(),
        _ => "the top strand was read as the message: say so if the gene runs the other way"
            .to_string(),
    });
    if skipped_ambiguous > 0 {
        notes.push(format!(
            "{skipped_ambiguous} windows were passed over: the sequence there has ambiguity \
             codes or gaps"
        ));
    }
    if truncated {
        notes.push(format!(
            "the scan stopped at {MAX_WINDOWS} windows, so part of the transcript was not \
             looked at"
        ));
    }

    Ok(Report {
        nuclease: n.name.clone(),
        transcript: m.name().to_string(),
        spacer_len,
        strand: o.strand,
        candidates,
        found,
        skipped_ambiguous,
        truncated,
        notes,
    })
}

/// Whether `r` lies wholly inside `t`, both possibly wrapping the origin.
fn inside(r: Range, t: Range, len: usize, circular: bool) -> bool {
    let holds = |p: usize| -> bool {
        if t.start <= t.end {
            p >= t.start && p < t.end
        } else if circular {
            p >= t.start || p < t.end
        } else {
            false
        }
    };
    let n = if r.start <= r.end {
        r.end - r.start
    } else if circular {
        len - r.start + r.end
    } else {
        return false;
    };
    (0..n).all(|i| holds((r.start + i) % len.max(1)))
}

/// Score one window.
fn judge(
    m: &Molecule,
    range: Range,
    o: &Options,
    n: &Nuclease,
    message: &[u8],
    spacer: &[u8],
) -> Candidate {
    let mut penalty = 0.0f64;
    let mut warnings: Vec<String> = Vec::new();

    let gc = spacer.iter().filter(|b| matches!(b, b'G' | b'C')).count() as f64;
    let gc_percent = if spacer.is_empty() {
        0.0
    } else {
        100.0 * gc / spacer.len() as f64
    };
    if gc_percent < MIN_GC {
        penalty += (MIN_GC - gc_percent) / 2.0;
        warnings.push(format!(
            "GC is {gc_percent:.0}%, below the {MIN_GC:.0}% a spacer usually wants"
        ));
    } else if gc_percent > MAX_GC {
        penalty += (gc_percent - MAX_GC) / 2.0;
        warnings.push(format!(
            "GC is {gc_percent:.0}%, above the {MAX_GC:.0}% a spacer usually wants"
        ));
    }

    let run = longest_run(spacer);
    if run >= MAX_RUN {
        penalty += 5.0 * (run - MAX_RUN + 1) as f64;
        let base = spacer
            .iter()
            .copied()
            .map(|b| if b == b'T' { 'U' } else { b as char })
            .next()
            .unwrap_or('?');
        let what = if run >= MAX_RUN && spacer.windows(run).any(|w| w.iter().all(|&b| b == b'T')) {
            format!(
                "a run of {run} U: RNA polymerase III stops at a T tract, so a U6 cassette may \
                 never transcribe this crRNA"
            )
        } else {
            let _ = base;
            format!("a run of {run} identical bases")
        };
        warnings.push(what);
    }

    // The spacer paired with itself is not available to pair with the message. A fold whose
    // free energy is positive does not form, so it is reported as no fold rather than as a
    // number a reader would take for one.
    let spacer_fold = structure::hairpin_rna(spacer, &o.conditions)
        .map(|h| h.dg)
        .filter(|dg| *dg < 0.0);
    if let Some(dg) = spacer_fold
        && dg <= structure::RNA_HAIRPIN_WARN
    {
        penalty += (2.0 * (structure::RNA_HAIRPIN_WARN - dg)).min(15.0);
        warnings.push(format!(
            "the spacer folds on itself (RNA ΔG {dg:.1} kcal/mol)"
        ));
    }
    // A target window that is itself a hairpin is a poorer bet than an open one.
    let target_fold = structure::hairpin_rna(message, &o.conditions)
        .map(|h| h.dg)
        .filter(|dg| *dg < 0.0);
    if let Some(dg) = target_fold
        && dg <= structure::RNA_HAIRPIN_WARN
    {
        penalty += (1.0 * (structure::RNA_HAIRPIN_WARN - dg)).min(10.0);
        warnings.push(format!(
            "the target folds on itself (RNA ΔG {dg:.1} kcal/mol over this window alone)"
        ));
    }

    Candidate {
        spacer: as_rna(spacer),
        target: as_rna(message),
        range,
        strand: o.strand,
        gc_percent,
        spacer_fold,
        target_fold,
        score: (FULL_SCORE - penalty).max(0.0),
        in_features: overlapping(m, range)
            .into_iter()
            .map(str::to_string)
            .collect(),
        warnings,
        penalty,
    }
    .with_nuclease(n)
}

impl Candidate {
    /// Nothing about a type VI row changes a candidate today; this keeps the nuclease in the
    /// signature so a future row-dependent rule has somewhere to go without changing callers.
    fn with_nuclease(self, _n: &Nuclease) -> Candidate {
        self
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::crispr::nuclease::lookup;
    use snappiesnap_doc::{Alphabet, NewFeature, Segment, Seq};

    fn mol(name: &str, s: &str, topology: Topology) -> Molecule {
        Molecule::new(name, Seq::new(Alphabet::Dna, s).unwrap(), topology).unwrap()
    }

    fn cas13() -> &'static Nuclease {
        lookup("RfxCas13d").expect("RfxCas13d is built in")
    }

    fn opts(count: usize) -> Options {
        Options {
            count,
            ..Options::default()
        }
    }

    #[test]
    fn the_spacer_is_the_reverse_complement_of_the_message_written_as_rna() {
        // 23 bases, so there are two windows of the 22 RfxCas13d designs at.
        let m = mol("mrna", "ACGTACCAGTACCAGTACGTAGG", Topology::Linear);
        let r = candidates(&m, cas13(), &opts(5)).expect("designed");
        assert_eq!(r.spacer_len, 22);
        assert_eq!(r.found, 2);
        let c = r
            .candidates
            .iter()
            .find(|c| c.range == Range::new(0, 22))
            .expect("the first window");
        assert_eq!(c.target, "ACGUACCAGUACCAGUACGUAG");
        assert_eq!(c.spacer, "CUACGUACUGGUACUGGUACGU");
        assert_eq!(c.range, Range::new(0, 22));
        assert_eq!(c.strand, Strand::Forward);
        // Every claim and omission is written down beside the answer.
        let notes = r.notes.join(" ");
        for said in [
            "cuts the transcript",
            "no flanking-site requirement",
            "direct repeat",
            "top strand was read as the message",
        ] {
            assert!(notes.contains(said), "{said} missing from {notes}");
        }
    }

    #[test]
    fn the_message_may_be_the_other_strand() {
        let m = mol("gene", "ACGTACCAGTACCAGTACGTAGG", Topology::Linear);
        let o = Options {
            strand: Strand::Reverse,
            ..opts(5)
        };
        let r = candidates(&m, cas13(), &o).expect("designed");
        let c = r
            .candidates
            .iter()
            .find(|c| c.range == Range::new(0, 22))
            .expect("the first window");
        // Read the other way round, the message is the reverse complement and the spacer is
        // the sequence as written.
        assert_eq!(c.target, "CUACGUACUGGUACUGGUACGU");
        assert_eq!(c.spacer, "ACGUACCAGUACCAGUACGUAG");
        assert!(
            r.notes
                .iter()
                .any(|n| n.contains("bottom strand was read as the message"))
        );
    }

    #[test]
    fn a_poly_u_run_and_a_folded_spacer_are_penalised_and_said_out_loud() {
        // A window whose spacer carries UUUUU: the message has AAAAA in it.
        let m = mol("mrna", "ACGTACCAGTAAAAAGTACGTAG", Topology::Linear);
        let r = candidates(&m, cas13(), &opts(5)).expect("designed");
        let worst = r
            .candidates
            .iter()
            .max_by(|a, b| a.penalty.total_cmp(&b.penalty))
            .expect("a candidate");
        assert!(
            worst.warnings.iter().any(|w| w.contains("run of 5 U")),
            "{:?}",
            worst.warnings
        );
        assert!(worst.score < 100.0);
        // A spacer that folds hard on itself loses points and says so.
        let folded = mol("mrna", "AAGGGGGGCCCCCCAATTTTTTAA", Topology::Linear);
        let r = candidates(&folded, cas13(), &opts(5)).expect("designed");
        assert!(
            r.candidates
                .iter()
                .any(|c| c.warnings.iter().any(|w| w.contains("folds on itself"))),
            "{:?}",
            r.candidates
                .iter()
                .map(|c| c.warnings.clone())
                .collect::<Vec<_>>()
        );
    }

    #[test]
    fn candidates_are_ranked_and_say_which_features_they_hit() {
        let mut m = mol(
            "mrna",
            "ACGTACCAGTACCAGTACGTAGCTAGCTTACGATCAGCATCAGCATCAGC",
            Topology::Linear,
        );
        m.add_feature(NewFeature {
            color: None,
            name: "domain".to_string(),
            kind: "misc_feature".to_string(),
            strand: Strand::Forward,
            segments: vec![Segment {
                range: Range::new(0, 25),
            }],
            qualifiers: vec![],
        })
        .expect("a feature");
        let r = candidates(&m, cas13(), &opts(50)).expect("designed");
        assert!(r.found > 10);
        // Best first.
        let scores: Vec<f64> = r.candidates.iter().map(|c| c.penalty).collect();
        assert!(
            scores.windows(2).all(|w| w[0] <= w[1]),
            "not sorted: {scores:?}"
        );
        assert!(
            r.candidates
                .iter()
                .any(|c| c.in_features.iter().any(|f| f == "domain"))
        );
    }

    #[test]
    fn a_region_narrows_the_search_and_a_circular_window_wraps() {
        let m = mol(
            "mrna",
            &"ACGTACCAGTACCAGTACGTAGCT".repeat(4),
            Topology::Circular,
        );
        let all = candidates(&m, cas13(), &opts(500)).expect("designed");
        // Every position of a circular molecule starts a window.
        assert_eq!(all.found, m.len());
        assert!(
            all.candidates.iter().any(|c| c.range.start > c.range.end),
            "no window wrapped the origin"
        );
        let o = Options {
            target: Some(Range::new(10, 40)),
            ..opts(500)
        };
        let some = candidates(&m, cas13(), &o).expect("designed");
        assert!(some.found < all.found && some.found > 0, "{}", some.found);
        assert!(
            some.candidates
                .iter()
                .all(|c| c.range.start >= 10 && c.range.start < 40)
        );
    }

    #[test]
    fn a_dna_nuclease_is_refused_and_so_is_an_impossible_length() {
        let m = mol("mrna", "ACGTACCAGTACCAGTACGTAG", Topology::Linear);
        let spcas9 = lookup("SpCas9").expect("built in");
        let err = candidates(&m, spcas9, &opts(5)).expect_err("refused");
        assert!(format!("{err}").contains("cuts DNA, not RNA"), "{err}");
        // The other way round, a DNA design refuses a type VI nuclease.
        let err = crate::crispr::guide::candidates(
            &m,
            cas13(),
            &crate::crispr::guide::Options::default(),
        )
        .expect_err("refused");
        assert!(format!("{err}").contains("type VI"), "{err}");
        let o = Options {
            spacer_len: Some(3),
            ..opts(5)
        };
        assert!(candidates(&m, cas13(), &o).is_err());
        let short = mol("t", "ACGTACGT", Topology::Linear);
        assert!(candidates(&short, cas13(), &opts(5)).is_err());
    }

    #[test]
    fn hostile_molecules_do_not_panic() {
        for s in ["", "A", "N", &"N".repeat(40), &"ACGTN".repeat(10)] {
            for topology in [Topology::Linear, Topology::Circular] {
                let Ok(seq) = Seq::new(Alphabet::Dna, s) else {
                    continue;
                };
                let Ok(m) = Molecule::new("x", seq, topology) else {
                    continue;
                };
                for len in [None, Some(0), Some(20), Some(usize::MAX)] {
                    let o = Options {
                        spacer_len: len,
                        target: Some(Range::new(usize::MAX - 1, 3)),
                        count: usize::MAX,
                        ..Options::default()
                    };
                    let _ = candidates(&m, cas13(), &o);
                }
            }
        }
    }
}
