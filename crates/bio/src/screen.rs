//! Screening primers: a PCR that tells an edited clone from an unedited one.
//!
//! # What a screen has to do
//!
//! After a knock-in, a CRISPR edit or a ligation, most colonies are wrong. The way to find the
//! right ones is a PCR across the place that changed, read on a gel. For that band to mean
//! anything, three things have to be true, and all three are checked here rather than assumed.
//!
//! 1. **It spans the junction.** Both primers sit outside the stretch that changed, by a
//!    margin ([`Options::flank`]), so the band covers the new sequence and can be sequenced
//!    across it.
//! 2. **It gives one band on the construct.** A pair with a second binding site gives a ladder
//!    nobody can read.
//! 3. **It tells the clones apart.** The pair is run — in simulation, with the same code as
//!    [`crate::pcr`] — against every other template that will be in the tube: the construct
//!    before the edit, the donor plasmid, the empty vector. A pair that amplifies the donor is
//!    worthless, because a colony carrying only the donor gives the same band; a pair whose
//!    edited and unedited bands are the same size is worthless on a gel, whatever else it
//!    does. Both are reported, and such pairs sort last.
//!
//! The third point is why the donor is given as a template rather than as a coordinate. The
//! usual advice is to put one primer outside the homology arm; that is a rule of thumb for
//! making the check come out right. Running the PCR on the donor **is** the check.
//!
//! # Two junctions, not one
//!
//! A knock-in cassette is often longer than a band worth running. When the stretch that
//! changed won't fit inside [`Options::max_product`], the screen is split: one amplicon across
//! the left junction and one across the right, which is how the two ends of an insert are
//! checked at the bench anyway. A short edit gets a single amplicon across the whole of it.
//!
//! # What this does not do
//!
//! Band sizes are the lengths of the products, not what a particular gel will resolve;
//! [`Options::resolve`] is a rule of thumb for how different two bands must be, not a
//! measurement. Nothing here models PCR efficiency, GC-rich templates, polymerase processivity
//! or the chance that a clone is a mixture. A single-base change never alters the band size, so
//! the screen says so and asks for sequencing or a diagnostic digest instead of pretending a
//! gel could see it.

use serde::Serialize;
use snappiesnap_doc::{Molecule, Range, Topology};

use crate::design::{DesignError, DesignOptions, Designed, design};
use crate::pcr::{Product, pcr};

/// Bases either side of the changed stretch that the primers keep clear of, unless the caller
/// asks for another margin. Enough that a Sanger read of the band is clean over the junction.
pub const DEFAULT_FLANK: usize = 40;
/// Most margin that may be asked for.
pub const MAX_FLANK: usize = 1_000;
/// How far beyond that margin a primer may be placed, unless the caller asks for another.
pub const DEFAULT_SEARCH: usize = 300;
/// Most search that may be asked for.
pub const MAX_SEARCH: usize = 1_000;
/// Shortest band the screen designs for.
pub const DEFAULT_MIN_PRODUCT: usize = 200;
/// Longest band the screen designs for.
pub const DEFAULT_MAX_PRODUCT: usize = 1_500;
/// Most pairs reported per junction.
pub const MAX_COUNT: usize = 20;
/// Pairs considered per junction before the ones that can't tell clones apart are pushed down.
const CONSIDER: usize = 12;
/// Distances out from the junction that candidates are taken at.
///
/// [`crate::design`] keeps only its best candidates per side, and its score prefers a primer
/// as close in as it can sit — but the pair that tells a real clone from the donor is usually
/// the further one, because it has to reach outside the donor's homology arm. Sampling the
/// search range in bands instead of one sweep keeps candidates from every distance, for the
/// same total work.
const BANDS: usize = 4;
/// How much two bands must differ to count as telling clones apart, as a fraction of the
/// longer one, unless the caller asks for another.
pub const DEFAULT_RESOLVE: f64 = 0.1;
/// Longest band looked for on a counter-template. A band longer than this would not be run.
const MAX_COUNTER_PRODUCT: usize = 20_000;
/// Most counter-templates accepted.
pub const MAX_COUNTERS: usize = 16;

/// What it means when a template amplifies.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Role {
    /// The construct before the edit. A clone that didn't take gives this band, so the screen
    /// works when this band is a different size from the edited one.
    Unedited,
    /// The donor, the empty vector, anything in the tube that must give no band at all: if it
    /// does, a colony carrying only that gives the same band as a real one.
    MustNotAmplify,
    /// Report what it gives and judge nothing.
    Other,
}

/// A template the pair is tried against besides the construct being screened.
#[derive(Debug, Clone)]
pub struct Counter<'a> {
    pub name: String,
    pub molecule: &'a Molecule,
    pub role: Role,
}

/// What to design.
#[derive(Debug, Clone, PartialEq)]
pub struct Options {
    /// Bases either side of the changed stretch that no primer may touch.
    pub flank: usize,
    /// How far beyond that a primer may be placed.
    pub search: usize,
    pub min_product: usize,
    pub max_product: usize,
    /// Pairs reported per junction.
    pub count: usize,
    /// How much two bands must differ, as a fraction of the longer one, to be told apart.
    pub resolve: f64,
    /// Passed through to [`crate::design`]; its `search` and `count` are set from the fields
    /// above.
    pub design: DesignOptions,
}

impl Default for Options {
    fn default() -> Self {
        Options {
            flank: DEFAULT_FLANK,
            search: DEFAULT_SEARCH,
            min_product: DEFAULT_MIN_PRODUCT,
            max_product: DEFAULT_MAX_PRODUCT,
            count: 5,
            resolve: DEFAULT_RESOLVE,
            design: DesignOptions::default(),
        }
    }
}

/// What one template gives with one pair.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Band {
    pub template: String,
    pub role: Role,
    /// Every band, shortest first; empty when the pair gives nothing, which for a donor is the
    /// wanted answer.
    pub lengths: Vec<usize>,
}

/// One screening pair.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Pair {
    pub forward: Designed,
    pub reverse: Designed,
    /// The band on the construct being screened. `None` when the pair makes none, which only
    /// happens when a second binding site swallows it.
    pub product: Option<usize>,
    /// How many bands it makes there: one is what a screen needs.
    pub bands_here: usize,
    /// Bases between the forward primer's 3' end and the changed stretch, and between that
    /// stretch and the reverse primer's 3' end.
    pub margin: (usize, usize),
    /// Every other template, in the order they were given.
    pub bands: Vec<Band>,
    /// One band here, no band from anything that must not amplify, and a different size from
    /// the unedited construct.
    pub distinguishes: bool,
    pub penalty: f64,
    pub warnings: Vec<String>,
}

/// One place a band has to cross.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Junction {
    /// What to call it: the edit itself, or its left or right end.
    pub name: String,
    /// The stretch no primer touches: the junction plus [`Options::flank`] either side. The
    /// band covers this and more, because each primer sits beyond it.
    pub spans: Range,
    pub pairs: Vec<Pair>,
    /// Set when no pair could be designed here, with the reason.
    pub problem: Option<String>,
}

/// Everything one screen found.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Report {
    /// The stretch that changed, as the caller gave it.
    pub region: Range,
    pub junctions: Vec<Junction>,
    pub notes: Vec<String>,
}

#[derive(Debug, Clone, PartialEq, Eq, thiserror::Error)]
pub enum ScreenError {
    #[error("{0}")]
    Invalid(String),
    #[error(transparent)]
    Design(#[from] DesignError),
    #[error(transparent)]
    Seq(#[from] snappiesnap_seq::SeqError),
}

/// Design screening primers across `region` of `m`, checked against `counters`.
pub fn screen(
    m: &Molecule,
    region: Range,
    counters: &[Counter],
    o: &Options,
) -> Result<Report, ScreenError> {
    let invalid = |s: String| ScreenError::Invalid(s);
    let len = m.len();
    if len == 0 {
        return Err(invalid("the construct is empty".to_string()));
    }
    if !m.seq().alphabet().is_nucleotide() {
        return Err(invalid("primers can only be designed on DNA".to_string()));
    }
    if counters.len() > MAX_COUNTERS {
        return Err(invalid(format!(
            "{MAX_COUNTERS} other templates at most, not {}",
            counters.len()
        )));
    }
    if o.flank > MAX_FLANK || o.search > MAX_SEARCH {
        return Err(invalid(format!(
            "the margin may be up to {MAX_FLANK} bases and the search {MAX_SEARCH}"
        )));
    }
    if o.count == 0 || o.count > MAX_COUNT {
        return Err(invalid(format!("ask for 1 to {MAX_COUNT} pairs")));
    }
    if o.min_product > o.max_product {
        return Err(invalid(format!(
            "the shortest band asked for, {}, is longer than the longest, {}",
            o.min_product, o.max_product
        )));
    }
    if !o.resolve.is_finite() || !(0.0..1.0).contains(&o.resolve) {
        return Err(invalid(
            "two bands must differ by a fraction between 0 and 1 to be told apart".to_string(),
        ));
    }
    let topology = m.topology();
    let circular = topology == Topology::Circular;
    let region = region.validate(len, topology)?;
    let changed = region.len_on(len);

    let mut notes = Vec::new();
    // One amplicon over the whole of a short change; two, one per end, when the change is too
    // long to sit inside a band worth running.
    let clear = o.flank.saturating_add(o.design.max_len);
    let room = o.max_product.saturating_sub(2usize.saturating_mul(clear));
    let places: Vec<(String, Range)> = if changed <= room {
        vec![("the edit".to_string(), region)]
    } else {
        notes.push(format!(
            "the stretch that changed is {changed} bases, too long for one band of at most {}: \
             each end is screened on its own, which is how the two junctions of an insert are \
             checked anyway",
            o.max_product
        ));
        vec![
            (
                "the left junction".to_string(),
                Range::new(region.start, region.start),
            ),
            (
                "the right junction".to_string(),
                Range::new(region.end, region.end),
            ),
        ]
    };

    let mut junctions = Vec::new();
    for (name, place) in places {
        // A primer designed at the edge of a region reaches inward by its own length, so
        // the region designed on is widened by that as well: `flank` is then bases genuinely
        // kept clear, and `spans` reports those.
        let (Some(spans), Some(outer)) = (
            widen(place, o.flank, len, circular),
            widen(place, clear, len, circular),
        ) else {
            junctions.push(Junction {
                name,
                spans: place,
                pairs: Vec::new(),
                problem: Some(format!(
                    "a margin of {} bases either side, plus room for the primers themselves, \
                     is more than this {len}-base construct has",
                    o.flank
                )),
            });
            continue;
        };
        let step = o.search.div_ceil(BANDS).max(1);
        let mut found = Vec::new();
        let mut problem = None;
        for band in 0..BANDS {
            let extra = band.saturating_mul(step);
            if band > 0 && extra >= o.search {
                break;
            }
            let Some(from) = widen(outer, extra, len, circular) else {
                break;
            };
            let opts = DesignOptions {
                search: step.min(o.search.saturating_sub(extra)),
                count: CONSIDER,
                ..o.design
            };
            match design(m, from, &opts) {
                Ok(v) => found.extend(v),
                Err(e) => {
                    problem.get_or_insert_with(|| e.to_string());
                }
            }
        }
        if found.is_empty() {
            junctions.push(Junction {
                name,
                spans,
                pairs: Vec::new(),
                problem: Some(problem.unwrap_or_else(|| {
                    "no primers could be designed around this junction".to_string()
                })),
            });
            continue;
        }
        let mut seen = std::collections::BTreeSet::new();
        let mut pairs: Vec<Pair> = Vec::new();
        for p in &found {
            if !seen.insert((p.forward.seq.clone(), p.reverse.seq.clone())) {
                continue;
            }
            if !(o.min_product..=o.max_product).contains(&p.product) {
                continue;
            }
            match judge(m, place, &p.forward, &p.reverse, counters, o) {
                Some(mut made) => {
                    made.penalty = p.penalty;
                    made.warnings.extend(p.warnings.iter().cloned());
                    pairs.push(made);
                }
                None => continue,
            }
        }
        // A pair that can't tell the clones apart is still shown — sometimes there is no
        // other — but never above one that can.
        pairs.sort_by(|a, b| {
            b.distinguishes
                .cmp(&a.distinguishes)
                .then(a.penalty.total_cmp(&b.penalty))
        });
        pairs.truncate(o.count);
        let problem = pairs.is_empty().then(|| {
            format!(
                "no pair gives a band of {}-{} bases here; widen those limits or the search",
                o.min_product, o.max_product
            )
        });
        junctions.push(Junction {
            name,
            spans,
            pairs,
            problem,
        });
    }

    if counters.is_empty() {
        notes.push(
            "no other template was given, so the band was not checked against the construct \
             before the edit or against a donor: a pair that amplifies either is no screen"
                .to_string(),
        );
    }
    if changed == 0 {
        notes.push(
            "the stretch given has no length, so the band is only a way to sequence across the \
             place it names, not a way to tell clones apart on a gel"
                .to_string(),
        );
    }
    notes.push(format!(
        "band sizes are product lengths, not what a gel will resolve: two are called \
         distinguishable when they differ by more than {:.0}% of the longer, which is a rule of \
         thumb",
        o.resolve * 100.0
    ));
    notes.push(
        "PCR efficiency, GC-rich templates and mixed clones are not modelled; every pair is \
         worth checking against the template it will really be run on"
            .to_string(),
    );
    Ok(Report {
        region,
        junctions,
        notes,
    })
}

/// Run one pair on the construct and on every counter-template, and say what it proves.
fn judge(
    m: &Molecule,
    place: Range,
    forward: &Designed,
    reverse: &Designed,
    counters: &[Counter],
    o: &Options,
) -> Option<Pair> {
    let len = m.len();
    let f = forward.seq.as_bytes();
    let r = reverse.seq.as_bytes();
    let here = pcr(m, [f, r], None, o.max_product.max(1));
    let mut warnings = Vec::new();
    let product = here.first().map(|p: &Product| p.length);
    if here.len() > 1 {
        warnings.push(format!(
            "the pair makes {} bands on this construct, so the gel can't be read",
            here.len()
        ));
    }
    if here.is_empty() {
        // Designed but not amplifying means another binding site took over; it is no screen.
        return None;
    }

    let mut distinguishes = here.len() == 1;
    let mut bands = Vec::new();
    for c in counters {
        let got = pcr(c.molecule, [f, r], None, MAX_COUNTER_PRODUCT);
        let lengths: Vec<usize> = got.iter().map(|p| p.length).collect();
        match c.role {
            Role::MustNotAmplify if !lengths.is_empty() => {
                distinguishes = false;
                warnings.push(format!(
                    "the pair also amplifies {} ({}), so a colony carrying only that gives a \
                     band too",
                    c.name,
                    sizes(&lengths)
                ));
            }
            Role::Unedited => match lengths.as_slice() {
                [] => warnings.push(format!(
                    "{} gives no band at all, so a clone that didn't take shows nothing rather \
                     than a band of its own: the screen works, but a failed PCR looks the same",
                    c.name
                )),
                got => {
                    if let Some(here) = product
                        && got.iter().any(|&x| !apart(here, x, o.resolve))
                    {
                        distinguishes = false;
                        warnings.push(format!(
                            "{} gives {}, too close to this construct's {here} bp to tell apart \
                             on a gel: sequence the band, or find an enzyme that cuts one and \
                             not the other",
                            c.name,
                            sizes(got)
                        ));
                    }
                }
            },
            Role::MustNotAmplify | Role::Other => {}
        }
        bands.push(Band {
            template: c.name.clone(),
            role: c.role,
            lengths,
        });
    }

    Some(Pair {
        forward: forward.clone(),
        reverse: reverse.clone(),
        product,
        bands_here: here.len(),
        margin: (
            gap(forward.range.end, place.start, len),
            gap(place.end, reverse.range.start, len),
        ),
        bands,
        distinguishes,
        penalty: 0.0,
        warnings,
    })
}

/// Whether two band sizes differ by more than `resolve` of the longer.
fn apart(a: usize, b: usize, resolve: f64) -> bool {
    let (lo, hi) = (a.min(b), a.max(b));
    if hi == 0 {
        return false;
    }
    (hi - lo) as f64 / hi as f64 > resolve
}

/// Bases from `from` forward to `to`, the way round the molecule that doesn't wrap twice.
fn gap(from: usize, to: usize, len: usize) -> usize {
    if len == 0 {
        return 0;
    }
    (to + len - from % len) % len
}

/// `r` grown by `pad` residues either side, or `None` when that is the whole molecule.
fn widen(r: Range, pad: usize, len: usize, circular: bool) -> Option<Range> {
    if len == 0 {
        return None;
    }
    if r.len_on(len).saturating_add(pad.saturating_mul(2)) >= len {
        return None;
    }
    let start = if circular {
        (r.start + len - pad % len) % len
    } else {
        r.start.checked_sub(pad)?
    };
    let end = if circular {
        (r.end + pad) % len
    } else {
        let e = r.end.checked_add(pad)?;
        if e > len {
            return None;
        }
        e
    };
    Some(Range::new(start, end))
}

/// Band sizes in words.
fn sizes(lengths: &[usize]) -> String {
    match lengths {
        [] => "no band".to_string(),
        [one] => format!("{one} bp"),
        many => format!(
            "{} bp",
            many.iter()
                .map(usize::to_string)
                .collect::<Vec<_>>()
                .join(" and ")
        ),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use snappiesnap_doc::{Alphabet, Seq};

    /// Deterministic filler, so every run designs the same primers.
    fn bases(seed: u32, n: usize) -> String {
        let mut x = seed;
        (0..n)
            .map(|_| {
                x = x.wrapping_mul(1_103_515_245).wrapping_add(12345);
                match (x >> 16) % 4 {
                    0 => 'A',
                    1 => 'C',
                    2 => 'G',
                    _ => 'T',
                }
            })
            .collect()
    }

    fn mol(name: &str, s: &str, topology: Topology) -> Molecule {
        Molecule::new(name, Seq::new(Alphabet::Dna, s).unwrap(), topology).unwrap()
    }

    /// A knock-in, laid out so the donor trap is real.
    ///
    /// - `parent`: 900 bases, circular.
    /// - `product`: the same with a 300-base cassette at 450, so the cassette is 450-749 and
    ///   the junctions are at 450 and 750.
    /// - `donor`: 150 bases of homology either side of the cassette plus a backbone. In the
    ///   product's coordinates the donor covers 300-899, so only a primer outside that can
    ///   tell a real clone from a colony carrying the donor alone.
    struct Fixture {
        parent: Molecule,
        product: Molecule,
        donor: Molecule,
    }

    fn fixture() -> Fixture {
        let parent = bases(7, 900);
        let cassette = bases(99, 300);
        let backbone = bases(1234, 200);
        let product = format!("{}{cassette}{}", &parent[..450], &parent[450..]);
        let donor = format!(
            "{}{cassette}{}{backbone}",
            &parent[300..450],
            &parent[450..600]
        );
        Fixture {
            parent: mol("parent", &parent, Topology::Circular),
            product: mol("product", &product, Topology::Circular),
            donor: mol("donor", &donor, Topology::Circular),
        }
    }

    fn counters(f: &Fixture) -> Vec<Counter<'_>> {
        vec![
            Counter {
                name: "parent".to_string(),
                molecule: &f.parent,
                role: Role::Unedited,
            },
            Counter {
                name: "donor".to_string(),
                molecule: &f.donor,
                role: Role::MustNotAmplify,
            },
        ]
    }

    /// The whole point: the best pair gives one band here, nothing from the donor, and a band
    /// of a clearly different size from the construct before the edit.
    #[test]
    fn the_best_pair_tells_a_real_clone_from_the_donor() {
        let f = fixture();
        let o = Options {
            search: 300,
            min_product: 200,
            max_product: 1200,
            ..Options::default()
        };
        let r = screen(&f.product, Range::new(450, 750), &counters(&f), &o).unwrap();
        assert_eq!(r.junctions.len(), 1, "a 300-base cassette fits in one band");
        let j = r.junctions.first().unwrap();
        assert_eq!(j.name, "the edit");
        assert_eq!(
            j.spans,
            Range::new(410, 790),
            "the edit plus 40 either side"
        );
        assert!(j.problem.is_none(), "{:?}", j.problem);
        let p = j.pairs.first().expect("a pair");
        assert!(p.distinguishes, "{:?}", p.warnings);
        assert_eq!(p.bands_here, 1);

        // No band from the donor, so a colony carrying only the donor stays blank.
        let donor = p.bands.iter().find(|b| b.template == "donor").unwrap();
        assert_eq!(donor.lengths, Vec::<usize>::new(), "{:?}", p.warnings);
        // Both primers really are outside the stretch the donor covers, 300-899.
        assert!(p.forward.range.start < 300, "{:?}", p.forward.range);
        assert!(p.reverse.range.end >= 900, "{:?}", p.reverse.range);

        // The unedited construct gives a band 300 bases shorter: that is the read-out.
        let parent = p.bands.iter().find(|b| b.template == "parent").unwrap();
        let [unedited] = parent.lengths.as_slice() else {
            panic!("one band from the parent, got {:?}", parent.lengths)
        };
        assert_eq!(p.product, Some(unedited + 300));

        // Both primers clear the changed stretch by the margin asked for.
        assert!(p.margin.0 >= o.flank, "{:?}", p.margin);
        assert!(p.margin.1 >= o.flank, "{:?}", p.margin);
    }

    /// With no room to reach outside the donor's homology arms, every pair amplifies the
    /// donor, and the screen says so instead of offering one anyway.
    #[test]
    fn a_pair_that_amplifies_the_donor_is_called_out() {
        let f = fixture();
        let o = Options {
            search: 40,
            min_product: 200,
            max_product: 1200,
            ..Options::default()
        };
        let r = screen(&f.product, Range::new(450, 750), &counters(&f), &o).unwrap();
        let j = r.junctions.first().unwrap();
        let p = j.pairs.first().expect("a pair, even a poor one");
        assert!(
            !p.distinguishes,
            "every primer here sits inside the donor's arms"
        );
        assert!(
            p.warnings
                .iter()
                .any(|w| w.contains("also amplifies donor")),
            "{:?}",
            p.warnings
        );
        let donor = p.bands.iter().find(|b| b.template == "donor").unwrap();
        assert!(!donor.lengths.is_empty());
        assert!(
            j.pairs.iter().all(|p| !p.distinguishes),
            "no pair can reach outside the arms"
        );
    }

    /// A single-base change never alters the band, so the screen says to sequence it rather
    /// than pretending a gel could see it.
    #[test]
    fn a_one_base_change_gives_the_same_band() {
        let parent = bases(7, 900);
        let mut edited: Vec<char> = parent.chars().collect();
        edited[450] = if edited[450] == 'A' { 'G' } else { 'A' };
        let edited: String = edited.into_iter().collect();
        let p = mol("product", &edited, Topology::Circular);
        let before = mol("parent", &parent, Topology::Circular);
        let counters = [Counter {
            name: "parent".to_string(),
            molecule: &before,
            role: Role::Unedited,
        }];
        let r = screen(&p, Range::new(450, 451), &counters, &Options::default()).unwrap();
        let pair = r.junctions.first().unwrap().pairs.first().expect("a pair");
        assert!(!pair.distinguishes);
        assert!(
            pair.warnings.iter().any(|w| w.contains("too close")
                && w.contains("Sequence the band")
                || w.contains("too close") && w.contains("sequence the band")),
            "{:?}",
            pair.warnings
        );
        let parent_band = pair.bands.first().unwrap();
        assert_eq!(parent_band.lengths, vec![pair.product.unwrap()]);
    }

    /// A cassette longer than one band is screened at each end instead.
    #[test]
    fn a_long_insert_is_screened_at_both_ends() {
        let f = fixture();
        let o = Options {
            search: 300,
            min_product: 150,
            max_product: 350,
            ..Options::default()
        };
        let r = screen(&f.product, Range::new(450, 750), &counters(&f), &o).unwrap();
        assert_eq!(r.junctions.len(), 2);
        assert_eq!(r.junctions[0].name, "the left junction");
        assert_eq!(r.junctions[0].spans, Range::new(410, 490));
        assert_eq!(r.junctions[1].name, "the right junction");
        assert_eq!(r.junctions[1].spans, Range::new(710, 790));
        assert!(
            r.notes.iter().any(|n| n.contains("each end is screened")),
            "{:?}",
            r.notes
        );
        for j in &r.junctions {
            let p = j
                .pairs
                .first()
                .unwrap_or_else(|| panic!("{}: {:?}", j.name, j.problem));
            assert!((150..=350).contains(&p.product.unwrap()));
            // The band crosses the junction, so it can be sequenced over it.
            assert!(p.margin.0 >= o.flank && p.margin.1 >= o.flank);
        }
    }

    /// An edit across the origin of a circular construct is screened like any other.
    #[test]
    fn the_screen_wraps_the_origin() {
        let parent = bases(7, 900);
        let cassette = bases(99, 100);
        // The cassette sits at the very end, so the edit runs 850..50 once it is in place.
        let product = format!("{}{}{}", &cassette[50..], &parent[..], &cassette[..50]);
        let p = mol("product", &product, Topology::Circular);
        let before = mol("parent", &parent, Topology::Circular);
        let counters = [Counter {
            name: "parent".to_string(),
            molecule: &before,
            role: Role::Unedited,
        }];
        let region = Range::new(product.len() - 50, 50);
        assert!(region.is_wrapping());
        let r = screen(&p, region, &counters, &Options::default()).unwrap();
        let j = r.junctions.first().unwrap();
        let pair = j.pairs.first().unwrap_or_else(|| panic!("{:?}", j.problem));
        assert!(pair.bands_here == 1);
        assert!(pair.margin.0 >= DEFAULT_FLANK && pair.margin.1 >= DEFAULT_FLANK);
        // The parent is 100 bases shorter, and the screen sees it.
        assert!(pair.distinguishes, "{:?}", pair.warnings);
    }

    /// Without a counter-template the screen still designs, and says plainly that nothing was
    /// checked: a band that proves nothing is worse than no band.
    #[test]
    fn with_no_other_template_the_screen_says_it_proves_nothing() {
        let f = fixture();
        let r = screen(&f.product, Range::new(450, 750), &[], &Options::default()).unwrap();
        assert!(
            r.notes
                .iter()
                .any(|n| n.contains("no other template was given")),
            "{:?}",
            r.notes
        );
        let p = r.junctions.first().unwrap().pairs.first().unwrap();
        assert!(p.bands.is_empty());
    }

    /// Hostile options and sizes: every one an error or an empty answer, none a panic.
    #[test]
    fn absurd_inputs_give_errors_not_panics() {
        let f = fixture();
        let bad = [
            Options {
                count: 0,
                ..Options::default()
            },
            Options {
                count: MAX_COUNT + 1,
                ..Options::default()
            },
            Options {
                flank: usize::MAX,
                ..Options::default()
            },
            Options {
                search: usize::MAX,
                ..Options::default()
            },
            Options {
                min_product: 900,
                max_product: 100,
                ..Options::default()
            },
            Options {
                resolve: f64::NAN,
                ..Options::default()
            },
            Options {
                resolve: 1.5,
                ..Options::default()
            },
        ];
        for o in bad {
            assert!(
                screen(&f.product, Range::new(450, 750), &[], &o).is_err(),
                "{o:?}"
            );
        }
        // A margin bigger than the construct is a problem on the junction, not a panic.
        let o = Options {
            flank: 800,
            ..Options::default()
        };
        let r = screen(&f.product, Range::new(450, 750), &[], &o).unwrap();
        assert!(r.junctions.iter().all(|j| j.problem.is_some()));
        // Tiny and empty molecules.
        for (s, t) in [
            ("", Topology::Linear),
            ("A", Topology::Linear),
            ("ACGTACGTAC", Topology::Circular),
        ] {
            let tiny = mol("t", s, t);
            let _ = screen(&tiny, Range::new(0, 0), &[], &Options::default());
        }
        // A protein sequence is refused rather than designed on.
        let aa = Molecule::new(
            "p",
            Seq::new(Alphabet::Protein, "MKVLAAGIVGL").unwrap(),
            Topology::Linear,
        )
        .unwrap();
        assert!(screen(&aa, Range::new(0, 5), &[], &Options::default()).is_err());
    }
}
