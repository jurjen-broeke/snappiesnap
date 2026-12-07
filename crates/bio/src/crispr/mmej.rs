//! Microhomology-mediated end joining: the deletions a break is likely to heal into.
//!
//! # The mechanism
//!
//! When a double-strand break is resected, the single strands either side are free to anneal
//! wherever they match. A pair of identical short sequences flanking the break — a
//! **microhomology** — can pair up; the DNA between them, and one of the two copies, is then
//! lost. The result is a deletion whose endpoints are set by the sequence itself, not by
//! chance, which is why two clones from the same guide so often carry the *same* deletion
//! (Bae S., Kweon J., Kim H. S., Kim J.-S. (2014) Nat. Methods 11:705-706,
//! "Microhomology-based choice of Cas9 nuclease target sites").
//!
//! For a knockout that matters: a deletion whose length is not a multiple of three shifts the
//! reading frame and is far more likely to destroy the protein. Picking a guide whose likely
//! deletions are frameshifting is the whole point of looking at this before ordering oligos.
//!
//! # What is computed, and what is not
//!
//! Every pair of identical stretches flanking the break, within [`DEFAULT_WINDOW`] bases
//! either side, is enumerated. Each gives one predicted deletion: the sequence from the end of
//! the left copy to the end of the right copy is lost, keeping the left copy. Each is reported
//! with its microhomology, its length, the deletion and whether that deletion shifts the frame.
//!
//! **No efficiency score is given.** Bae et al. define a pattern score and an out-of-frame
//! score, but their equation lives in a figure of the paper that this implementation could not
//! obtain, and independent re-implementations disagree on its constants. Inventing a number
//! here would be worse than having none: it would be read as a prediction of which deletion a
//! clone will carry. Instead the patterns are ranked by the two things the mechanism itself
//! says matter — a longer microhomology anneals more readily, and a shorter deletion needs
//! less resection — and the frameshift count is reported so a guide can be judged on it.
//!
//! These are predictions about a repair pathway, not a guarantee. A real clone may carry any
//! of them, a plain blunt rejoin, or something else entirely; [`super::Repair::Indel`] exists
//! so what sequencing actually showed can be entered instead.

use std::collections::BTreeSet;

use serde::Serialize;
use snappiesnap_doc::{Molecule, Range, Topology};

use super::CrisprError;

/// Shortest microhomology reported unless the caller says otherwise. Two bases pair by chance
/// every sixteen positions; three is where a pattern starts to mean something.
pub const DEFAULT_MIN_MICROHOMOLOGY: usize = 3;
/// Shortest microhomology that may be asked for.
pub const MIN_MICROHOMOLOGY: usize = 2;
/// How far either side of the break is searched, unless the caller says otherwise. Resection
/// at a Cas9 break is short, and patterns further out are not reached.
pub const DEFAULT_WINDOW: usize = 40;
/// Furthest either side that may be asked for.
pub const MAX_WINDOW: usize = 500;
/// Most patterns returned.
pub const MAX_PATTERNS: usize = 1_000;

/// What to look for.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Options {
    /// Shortest microhomology to report.
    pub min_microhomology: usize,
    /// How far either side of the break to look.
    pub window: usize,
    /// Patterns returned, best first.
    pub count: usize,
}

impl Default for Options {
    fn default() -> Self {
        Options {
            min_microhomology: DEFAULT_MIN_MICROHOMOLOGY,
            window: DEFAULT_WINDOW,
            count: 50,
        }
    }
}

/// One deletion a microhomology pair would leave.
#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct Pattern {
    /// The repeated sequence, 5'->3' on the top strand.
    pub microhomology: String,
    /// How long it is.
    pub length: usize,
    /// What is lost: from the end of the left copy to the end of the right copy. Wraps on a
    /// circular molecule.
    pub deleted: Range,
    /// How many bases that is.
    pub deleted_length: usize,
    /// Bases lost on the 5' side of the break, for [`super::Repair::Indel`].
    pub delete_before: usize,
    /// Bases lost on the 3' side.
    pub delete_after: usize,
    /// Whether the deletion is not a multiple of three, so the reading frame shifts.
    pub frameshift: bool,
    /// How long the product would be.
    pub product_length: usize,
}

/// Every deletion the sequence around one break makes likely.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Report {
    /// Where the break is, as a count of residues before it.
    pub at: usize,
    pub window: usize,
    pub min_microhomology: usize,
    /// The patterns, longest microhomology first.
    pub patterns: Vec<Pattern>,
    /// How many were found before the list was cut to `count`.
    pub found: usize,
    /// How many of those found shift the reading frame.
    pub frameshifting: usize,
    /// The share of patterns found that shift the frame, 0-100. A guide whose deletions mostly
    /// frameshift is the one to pick for a knockout. This counts patterns, and makes no claim
    /// about how often each one actually happens.
    pub frameshift_share: Option<f64>,
    pub notes: Vec<String>,
}

/// The deletions microhomology predicts for a break at `at` in `m`.
///
/// `at` is a count of residues before the break, as [`super::Break::at`] gives it.
pub fn patterns(m: &Molecule, at: usize, o: &Options) -> Result<Report, CrisprError> {
    let len = m.len();
    if len == 0 {
        return Err(CrisprError::Invalid("the molecule is empty".to_string()));
    }
    if !m.seq().alphabet().is_nucleotide() {
        return Err(CrisprError::Invalid(
            "end joining is predicted for DNA, not for a protein sequence".to_string(),
        ));
    }
    if at > len {
        return Err(CrisprError::Invalid(format!(
            "the break at {} is past the end of a molecule of {len} bases",
            at.saturating_add(1)
        )));
    }
    // Both are clamped before either is used as the other's bound: a caller asking for a
    // microhomology longer than any window would otherwise invert the range.
    let min_mh = o.min_microhomology.clamp(MIN_MICROHOMOLOGY, MAX_WINDOW);
    let window = o.window.clamp(min_mh, MAX_WINDOW);
    let circular = m.topology() == Topology::Circular;
    let seq = m.seq().as_bytes();
    // How far either side the search really reaches: a linear molecule has ends.
    let left_reach = if circular {
        window.min(len)
    } else {
        window.min(at)
    };
    let right_reach = if circular {
        window.min(len)
    } else {
        window.min(len.saturating_sub(at))
    };
    let at_mod = |i: isize| -> Option<u8> {
        let idx = if circular {
            let n = len as isize;
            (((i % n) + n) % n) as usize
        } else if i < 0 {
            return None;
        } else {
            i as usize
        };
        seq.get(idx).copied()
    };
    let base = at as isize;

    let mut found: Vec<Pattern> = Vec::new();
    // `l` is how far left of the break the left copy ends, `r` how far right of it the right
    // copy ends. Each (l, r) pair is one deletion, so patterns never duplicate each other.
    'outer: for l in 0..=left_reach {
        for r in 1..=right_reach {
            let left_end = base - l as isize;
            let right_end = base + r as isize;
            if right_end <= left_end {
                continue;
            }
            let deleted_length = (right_end - left_end) as usize;
            if deleted_length >= len {
                continue;
            }
            // Extend the repeat backwards from both ends while the bases agree. The right
            // copy may not reach back past the break — it has to be on the other side of it —
            // and neither may run outside the window or off a linear end.
            let cap = r.min(left_reach.saturating_sub(l)).min(window);
            let mut k = 0usize;
            while k < cap {
                let t = k as isize + 1;
                match (at_mod(left_end - t), at_mod(right_end - t)) {
                    (Some(a), Some(b)) if a.eq_ignore_ascii_case(&b) => k += 1,
                    _ => break,
                }
            }
            if k < min_mh {
                continue;
            }
            let Some(mh) = residues(m, left_end - k as isize, k, len, circular) else {
                continue;
            };
            let Some(deleted) = range_from(left_end, deleted_length, len, circular) else {
                continue;
            };
            if found.len() >= MAX_PATTERNS {
                break 'outer;
            }
            found.push(Pattern {
                microhomology: mh,
                length: k,
                deleted,
                deleted_length,
                delete_before: l,
                delete_after: r,
                frameshift: !deleted_length.is_multiple_of(3),
                product_length: len - deleted_length,
            });
        }
    }

    // One annealing event, one pattern. Sliding both copies one base towards the break
    // describes the *same* event with a shorter microhomology and gives an identical product,
    // so only the longest member of each register is kept.
    let emitted: BTreeSet<(usize, usize)> = found
        .iter()
        .map(|p| (p.delete_before, p.delete_after))
        .collect();
    found.retain(|p| {
        let Some(l) = p.delete_before.checked_sub(1) else {
            return true;
        };
        let Some(r) = p.delete_after.checked_add(1) else {
            return true;
        };
        !emitted.contains(&(l, r))
    });

    let total = found.len();
    let frameshifting = found.iter().filter(|p| p.frameshift).count();
    // A longer microhomology anneals more readily, and a shorter deletion needs less
    // resection. Ties break on position, so the order never depends on how the patterns
    // happened to be collected.
    found.sort_by(|a, b| {
        b.length
            .cmp(&a.length)
            .then(a.deleted_length.cmp(&b.deleted_length))
            .then(a.delete_before.cmp(&b.delete_before))
            .then(a.microhomology.cmp(&b.microhomology))
    });
    let count = o.count.clamp(1, MAX_PATTERNS);
    found.truncate(count);

    let mut notes = vec![
        "these are predictions about a repair pathway, not a guarantee: a clone may carry any \
         of them, a plain rejoin, or something else"
            .to_string(),
        "no efficiency score is given: the published scoring equation could not be checked, and \
         a number invented here would be read as a prediction of which deletion you will get"
            .to_string(),
    ];
    if total == 0 {
        notes.push(format!(
            "no microhomology of {min_mh} bases or more within {window} bases of the break: end \
             joining here is more likely to leave a short random indel"
        ));
    }
    if !circular && (left_reach < window || right_reach < window) {
        notes.push(
            "the molecule ends inside the window, so less of it was searched than asked for"
                .to_string(),
        );
    }
    if total > count {
        notes.push(format!(
            "{total} patterns found; the best {count} are listed"
        ));
    }

    Ok(Report {
        at,
        window,
        min_microhomology: min_mh,
        patterns: found,
        found: total,
        frameshifting,
        frameshift_share: if total == 0 {
            None
        } else {
            Some(frameshifting as f64 * 100.0 / total as f64)
        },
        notes,
    })
}

/// `length` residues starting at `from`, as text.
fn residues(
    m: &Molecule,
    from: isize,
    length: usize,
    len: usize,
    circular: bool,
) -> Option<String> {
    let r = range_from(from, length, len, circular)?;
    let bytes = m.seq().slice(r, m.topology()).ok()?;
    Some(String::from_utf8_lossy(&bytes).to_ascii_uppercase())
}

/// The range of `length` residues starting at `from`, wrapping where the molecule is circular.
fn range_from(from: isize, length: usize, len: usize, circular: bool) -> Option<Range> {
    if len == 0 || length == 0 || length > len {
        return None;
    }
    let start = if circular {
        let n = len as isize;
        (((from % n) + n) % n) as usize
    } else if from < 0 {
        return None;
    } else {
        from as usize
    };
    let end = start.checked_add(length)?;
    if end <= len {
        Some(Range::new(start, end))
    } else if circular {
        Some(Range::new(start, end - len))
    } else {
        None
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use snappiesnap_doc::{Alphabet, Seq};

    fn mol(s: &str, topology: Topology) -> Molecule {
        Molecule::new("m", Seq::new(Alphabet::Dna, s).unwrap(), topology).unwrap()
    }

    fn only<'a>(r: &'a Report, mh: &str) -> Vec<&'a Pattern> {
        r.patterns
            .iter()
            .filter(|p| p.microhomology == mh)
            .collect()
    }

    #[test]
    fn a_microhomology_either_side_of_the_break_predicts_its_deletion() {
        //            0....5....10...15...20...25
        // GGGGG TTACGT AAAAAAAA TTACGT CCCCC, break between the two TTACGT blocks.
        let m = mol("GGGGGTTACGTAAAAAAAATTACGTCCCCC", Topology::Linear);
        // The break sits in the middle of the A run, 15 bases in.
        let r = patterns(&m, 15, &Options::default()).unwrap();
        let hit = only(&r, "TTACGT");
        assert_eq!(hit.len(), 1, "{:?}", r.patterns);
        let p = hit[0];
        // The left copy ends at 11, the right at 25: the 14 bases between are lost.
        assert_eq!(p.length, 6);
        assert_eq!(p.deleted, Range::new(11, 25));
        assert_eq!(p.deleted_length, 14);
        assert_eq!(p.delete_before, 4);
        assert_eq!(p.delete_after, 10);
        assert_eq!(p.product_length, 30 - 14);
        // 14 is not a multiple of three.
        assert!(p.frameshift);
        // The longest microhomology is listed first.
        assert_eq!(r.patterns.first().map(|p| p.length), Some(6));
    }

    #[test]
    fn the_product_is_the_two_outer_pieces_joined_keeping_one_copy() {
        let m = mol("GGGGGTTACGTAAAAAAAATTACGTCCCCC", Topology::Linear);
        let r = patterns(&m, 15, &Options::default()).unwrap();
        let p = only(&r, "TTACGT")[0];
        let s = "GGGGGTTACGTAAAAAAAATTACGTCCCCC";
        let product = format!("{}{}", &s[..p.deleted.start], &s[p.deleted.end..]);
        // One copy of the repeat survives, and the product is as long as it said.
        assert_eq!(product, "GGGGGTTACGTCCCCC");
        assert_eq!(product.len(), p.product_length);
    }

    #[test]
    fn a_deletion_that_is_a_multiple_of_three_is_not_a_frameshift() {
        // CAT ... CAT with exactly 9 bases between the copies' ends.
        let m = mol("TTTTTTCATGGGGGGCATTTTTTT", Topology::Linear);
        let r = patterns(&m, 12, &Options::default()).unwrap();
        let p = only(&r, "CAT");
        assert_eq!(p.len(), 1, "{:?}", r.patterns);
        assert_eq!(p[0].deleted_length, 9);
        assert!(!p[0].frameshift);
    }

    #[test]
    fn the_frameshift_share_counts_patterns_and_says_what_it_counts() {
        let m = mol("GGGGGTTACGTAAAAAAAATTACGTCCCCC", Topology::Linear);
        let r = patterns(&m, 15, &Options::default()).unwrap();
        let share = r.frameshift_share.unwrap();
        assert!((0.0..=100.0).contains(&share));
        assert_eq!(
            r.frameshifting,
            r.patterns.iter().filter(|p| p.frameshift).count()
        );
        assert!(
            r.notes.iter().any(|n| n.contains("no efficiency score")),
            "{:?}",
            r.notes
        );
        assert!(
            r.notes.iter().any(|n| n.contains("not a guarantee")),
            "{:?}",
            r.notes
        );
    }

    #[test]
    fn one_annealing_event_gives_one_pattern() {
        // Sliding both copies one base towards the break describes the same event with a
        // shorter repeat and the same product; only the longest member is kept.
        let m = mol("GGGGGTTACGTAAAAAAAATTACGTCCCCC", Topology::Linear);
        let r = patterns(
            &m,
            15,
            &Options {
                min_microhomology: 2,
                ..Options::default()
            },
        )
        .unwrap();
        let mut products: Vec<(usize, usize)> = r
            .patterns
            .iter()
            .map(|p| (p.deleted.start, p.deleted.end))
            .collect();
        let before = products.len();
        products.sort_unstable();
        products.dedup();
        assert_eq!(products.len(), before, "{:?}", r.patterns);
        // The TTACGT event is reported once, at its full length, not six times.
        assert_eq!(only(&r, "TTACGT").len(), 1);
        assert_eq!(only(&r, "TTACG").len(), 0);
        assert_eq!(only(&r, "TACGT").len(), 0);
    }

    #[test]
    fn a_shorter_microhomology_than_asked_for_is_not_reported() {
        let m = mol("GGGGGTTACGTAAAAAAAATTACGTCCCCC", Topology::Linear);
        let strict = patterns(
            &m,
            15,
            &Options {
                min_microhomology: 6,
                ..Options::default()
            },
        )
        .unwrap();
        assert!(strict.patterns.iter().all(|p| p.length >= 6));
        let loose = patterns(
            &m,
            15,
            &Options {
                min_microhomology: 2,
                ..Options::default()
            },
        )
        .unwrap();
        assert!(loose.found > strict.found);
    }

    #[test]
    fn a_sequence_with_no_repeat_near_the_break_says_so_rather_than_inventing_one() {
        let m = mol("ACGTTGCAAGCCTTAGGACTCAGTCCATGAACGTAAC", Topology::Linear);
        let r = patterns(
            &m,
            18,
            &Options {
                min_microhomology: 6,
                window: 8,
                ..Options::default()
            },
        )
        .unwrap();
        assert_eq!(r.found, 0);
        assert_eq!(r.frameshift_share, None);
        assert!(
            r.notes.iter().any(|n| n.contains("no microhomology")),
            "{:?}",
            r.notes
        );
    }

    #[test]
    fn the_window_bounds_the_search_and_a_linear_end_bounds_it_further() {
        let m = mol("GGGGGTTACGTAAAAAAAATTACGTCCCCC", Topology::Linear);
        // A window too small to reach the right-hand copy finds nothing of length 6.
        let near = patterns(
            &m,
            15,
            &Options {
                window: 5,
                ..Options::default()
            },
        )
        .unwrap();
        assert!(only(&near, "TTACGT").is_empty());
        // A break near the end: the molecule stops inside the window and the report says so.
        let edge = patterns(&m, 2, &Options::default()).unwrap();
        assert!(
            edge.notes
                .iter()
                .any(|n| n.contains("molecule ends inside")),
            "{:?}",
            edge.notes
        );
    }

    #[test]
    fn a_deletion_across_the_origin_of_a_plasmid_is_found() {
        // One copy of the repeat at the very start, one near the end, and the break after
        // the second: the stretch lost runs across the origin.
        // The filler between the copies is deliberately not a homopolymer: a run of one base
        // is itself a microhomology, and would bury the pattern under its own nested ones.
        let m = mol("TTACGTGCAGTCTAGCATCGTAGCTATTACGTCC", Topology::Circular);
        assert_eq!(m.len(), 34);
        let r = patterns(&m, 33, &Options::default()).unwrap();
        let hit = only(&r, "TTACGT");
        assert_eq!(hit.len(), 1, "{:?}", r.patterns);
        let p = hit[0];
        // The left copy ends at 32, the right at 6 past the origin: 8 bases are lost.
        assert_eq!(p.deleted, Range::new(32, 6));
        assert_eq!(p.deleted_length, 8);
        assert_eq!(p.product_length, 26);
        assert!(p.deleted.start > p.deleted.end, "it wraps: {:?}", p.deleted);
    }

    #[test]
    fn a_break_at_the_origin_of_a_plasmid_looks_both_ways() {
        let m = mol("TTACGTCCCCCCCCCCGGGGGTTACGTAAAAAAAA", Topology::Circular);
        let r = patterns(&m, 0, &Options::default()).unwrap();
        // Looking left from 0 wraps to the end of the sequence, so patterns are still found.
        assert!(r.found > 0);
        assert!(r.patterns.iter().all(|p| p.deleted_length < m.len()));
    }

    #[test]
    fn hostile_input_does_not_panic() {
        for text in ["", "A", "AC", "ACGT", "ATATATATATATATATATAT", "NNNNNNNNNN"] {
            for topology in [Topology::Linear, Topology::Circular] {
                let Ok(seq) = Seq::new(Alphabet::Dna, text) else {
                    continue;
                };
                let Ok(m) = Molecule::new("x", seq, topology) else {
                    continue;
                };
                for at in [0usize, 1, 5, m.len(), m.len() + 10, usize::MAX] {
                    for o in [
                        Options::default(),
                        Options {
                            min_microhomology: 0,
                            window: 0,
                            count: 0,
                        },
                        Options {
                            min_microhomology: usize::MAX,
                            window: usize::MAX,
                            count: usize::MAX,
                        },
                    ] {
                        let _ = patterns(&m, at, &o);
                    }
                }
            }
        }
        // A protein sequence is refused, not mangled.
        let p = Molecule::new(
            "p",
            Seq::new(Alphabet::Protein, "MKVLAST*").unwrap(),
            Topology::Linear,
        )
        .unwrap();
        assert!(matches!(
            patterns(&p, 3, &Options::default()),
            Err(CrisprError::Invalid(_))
        ));
    }

    #[test]
    fn a_repeat_run_does_not_produce_a_deletion_longer_than_the_molecule() {
        let m = mol("ATATATATATATATATATATATATATATATAT", Topology::Circular);
        let r = patterns(&m, 16, &Options::default()).unwrap();
        for p in &r.patterns {
            assert!(p.deleted_length < m.len(), "{p:?}");
            assert!(p.product_length > 0, "{p:?}");
            assert_eq!(p.product_length + p.deleted_length, m.len());
        }
    }
}
