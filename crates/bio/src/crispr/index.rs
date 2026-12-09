//! A searchable index of every place one nuclease could cut a fixed set of sequences, built
//! once and searched many times.
//!
//! # Why
//!
//! [`crate::crispr::offtarget::search`] reads the whole space for every guide. That is the
//! right thing for a plasmid, and the wrong thing for a genome: reading and parsing the file,
//! finding the PAMs and reading out the protospacers is most of the work, and it is the same
//! work every time. An index does that once. What is left per guide is comparing packed
//! 2-bit protospacers, which is a handful of instructions each, over a shortlist rather than
//! the whole genome.
//!
//! # Exactly the same answer, by a shorter route
//!
//! An index is only worth having if it cannot quietly miss anything, so it finds **the same
//! hits a direct scan finds**, in the same order:
//!
//! - The sites come from [`crate::crispr::offtarget::walk_sites`], the one place PAM sites are
//!   enumerated, so an index and a scan of the same sequence see the same sites.
//! - Candidates are narrowed by the PAM-proximal seed ([`crate::crispr::offtarget::SEED`]
//!   bases), but **not** by requiring the seed to match. Each site is filed under its own
//!   seed, and a search visits every seed within the mismatch budget of the guide's seed — the
//!   whole Hamming neighbourhood. A hit with at most `m` mismatches overall has at most `m` in
//!   the seed, so its bucket is always among the ones visited. Seeding on an exact seed match,
//!   which is the usual trick, would silently drop every off-target with a seed mismatch; those
//!   are less likely to be cut, but "less likely" is not "absent", and a report that quietly
//!   left them out would be read as one that found none.
//! - When that neighbourhood is bigger than the site list — a large mismatch budget on a small
//!   index — the search compares every site instead. Both routes are exact; the cheaper one is
//!   taken.
//!
//! Two differences from a direct scan are real and are reported rather than hidden:
//!
//! - A site whose protospacer **or PAM** is not plain A, C, G or T is not indexed (2 bits a
//!   base cannot hold an `N`), and is counted in [`GuideIndex::skipped_ambiguous`]. A direct
//!   scan also skips ambiguous protospacers, but would accept an ambiguous PAM.
//! - An index keeps no features, so hits found through one name no features. The sequence
//!   itself is not kept either: an index holds positions, not the genome.
//!
//! # What is in it
//!
//! One index serves one nuclease and one spacer length, because both decide which sites exist
//! and how long each stored protospacer is. A search with a different spacer length is an
//! error naming the length the index holds, never a quiet near-miss.

use std::collections::BTreeMap;

use serde::Serialize;
use snappiesnap_doc::{Strand, Topology};

use super::CrisprError;
use super::guide::{is_acgt, span};
use super::nuclease::{Nuclease, PamSide};
use super::offtarget::{
    Found, MAX_HITS, MAX_MISMATCHES, Params, Report, SEED, SpaceSummary, Target, assemble,
    proto_base, walk_sites,
};
use crate::search::bases;

/// Most sites one index holds. Each costs 16 bytes in memory and in the file, so this is a
/// 320 MB ceiling: a bacterial or fungal genome, a chromosome, a vector collection — not a
/// mammalian genome, which an index of this shape cannot hold.
pub const MAX_SITES: usize = 20_000_000;
/// Most sequences one index covers (the records of a multi-FASTA).
pub const MAX_SOURCES: usize = 60_000;
/// Longest spacer an index can hold: 2 bits a base in a `u64`.
pub const MAX_SPACER: usize = 32;
/// Longest PAM an index can hold: 2 bits a base in a `u16`.
pub const MAX_PAM: usize = 8;
/// Most seeds visited before a search gives up on the shortlist and compares every site.
const MAX_NEIGHBOURS: usize = 2_000_000;
/// Longest text field read from an index file.
const MAX_TEXT: usize = 4096;
/// What an index file starts with.
const MAGIC: &[u8; 8] = b"SNAPIDX\x01";

/// One sequence an index covers.
#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct Source {
    pub name: String,
    pub len: usize,
    pub circular: bool,
}

/// One indexed site: a PAM occurrence with the protospacer beside it, packed small enough that
/// millions of them fit in memory.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Site {
    /// The protospacer 5'->3' on its own strand, 2 bits a base: A=0, C=1, G=2, T=3, the first
    /// base in the lowest bits.
    packed: u64,
    /// The PAM beside it, on the same strand, packed the same way.
    pam: u16,
    /// Which [`GuideIndex::sources`] it is in.
    source: u16,
    /// Where the protospacer starts in that source's top-strand coordinates, with the top bit
    /// set for a site on the reverse strand.
    start: u32,
}

/// The top bit of [`Site::start`], which marks a reverse-strand site.
const REVERSE_BIT: u32 = 1 << 31;

impl Site {
    fn strand(&self) -> Strand {
        match self.start & REVERSE_BIT {
            0 => Strand::Forward,
            _ => Strand::Reverse,
        }
    }

    fn position(&self) -> usize {
        (self.start & !REVERSE_BIT) as usize
    }
}

/// Every place one nuclease could cut a fixed set of sequences.
pub struct GuideIndex {
    nuclease: String,
    pam: String,
    pam_side: PamSide,
    spacer_len: usize,
    /// Where the sequences came from, as the caller described it (a file path, usually).
    built_from: String,
    /// A fingerprint of that source, so a changed file can be noticed.
    fingerprint: String,
    /// When it was built, as the caller described it.
    built_on: String,
    sources: Vec<Source>,
    bases: usize,
    skipped_ambiguous: usize,
    /// Set when the build stopped at [`MAX_SITES`] and part of the space is not in the index.
    truncated: bool,
    /// Sites, sorted by seed then by where they are, so one seed's sites are contiguous.
    sites: Vec<Site>,
    /// Each distinct seed and where its sites start in `sites`, sorted by seed.
    seeds: Vec<(u32, u32)>,
}

/// What an index holds, for a listing.
#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct Summary {
    pub nuclease: String,
    pub pam: String,
    pub spacer_len: usize,
    pub built_from: String,
    pub fingerprint: String,
    pub built_on: String,
    pub sources: usize,
    pub bases: usize,
    pub sites: usize,
    pub skipped_ambiguous: usize,
    pub truncated: bool,
}

/// How to build one.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct BuildOptions {
    /// Spacer length to index at; defaults to the nuclease's own default.
    pub spacer_len: Option<usize>,
    /// Where the sequences came from, for the index to carry.
    pub built_from: String,
    /// A fingerprint of that source.
    pub fingerprint: String,
    /// When it was built.
    pub built_on: String,
}

/// The seed of a protospacer: its [`SEED`] PAM-proximal bases, as the bucket key.
///
/// Which end is PAM-proximal depends on the nuclease, so the key is taken from the end the PAM
/// is on. A spacer shorter than the seed uses all of itself.
fn seed_of(packed: u64, spacer_len: usize, side: PamSide) -> u32 {
    let n = SEED.min(spacer_len);
    let mask = if n >= 32 {
        u64::MAX
    } else {
        (1u64 << (2 * n)) - 1
    };
    let shifted = match side {
        // The PAM-proximal end of a 3' PAM is the last base of the spacer: the high bits.
        PamSide::ThreePrime => packed >> (2 * spacer_len.saturating_sub(n)),
        PamSide::FivePrime => packed,
    };
    (shifted & mask) as u32
}

/// How many positions differ between two packed protospacers of `spacer_len` bases.
fn packed_mismatches(a: u64, b: u64, spacer_len: usize) -> usize {
    let mask = if spacer_len >= 32 {
        u64::MAX
    } else {
        (1u64 << (2 * spacer_len)) - 1
    };
    let x = (a ^ b) & mask;
    // A base differs when either of its two bits does; fold the pair into its low bit.
    ((x | (x >> 1)) & 0x5555_5555_5555_5555).count_ones() as usize
}

/// A base as its 2-bit code, or `None` for anything that isn't A, C, G or T.
fn code(set: u8) -> Option<u64> {
    // The 4-bit IUPAC sets of `crate::search`: a single base is a single bit.
    match set {
        0b0001 => Some(0), // A
        0b0010 => Some(1), // C
        0b0100 => Some(2), // G
        0b1000 => Some(3), // T
        _ => None,
    }
}

/// The packed form back as text, 5'->3'.
fn unpack(packed: u64, len: usize) -> Vec<u8> {
    (0..len)
        .map(|i| match (packed >> (2 * i)) & 3 {
            0 => b'A',
            1 => b'C',
            2 => b'G',
            _ => b'T',
        })
        .collect()
}

impl GuideIndex {
    /// Index every place `n` could cut `space`.
    pub fn build(
        space: &[Target<'_>],
        n: &Nuclease,
        o: &BuildOptions,
    ) -> Result<GuideIndex, CrisprError> {
        let spacer_len = o.spacer_len.unwrap_or(n.default_spacer);
        if !n.accepts_spacer(spacer_len) {
            return Err(CrisprError::Invalid(format!(
                "{} uses a spacer of {} to {} bases, not {spacer_len}",
                n.name, n.min_spacer, n.max_spacer
            )));
        }
        if spacer_len > MAX_SPACER {
            return Err(CrisprError::Invalid(format!(
                "an index holds spacers of at most {MAX_SPACER} bases, not {spacer_len}"
            )));
        }
        if n.pam.len() > MAX_PAM {
            return Err(CrisprError::Invalid(format!(
                "an index holds a PAM of at most {MAX_PAM} bases, and {}'s is {}",
                n.name,
                n.pam.len()
            )));
        }
        if space.is_empty() {
            return Err(CrisprError::Invalid(
                "name at least one sequence to index".to_string(),
            ));
        }
        if space.len() > MAX_SOURCES {
            return Err(CrisprError::Invalid(format!(
                "an index covers at most {MAX_SOURCES} sequences, and {} were given",
                space.len()
            )));
        }
        let pam_len = n.pam.len();
        let mut sources: Vec<Source> = Vec::new();
        let mut sites: Vec<Site> = Vec::new();
        let mut skipped_ambiguous = 0usize;
        let mut bases_seen = 0usize;
        let mut truncated = false;

        for (i, t) in space.iter().enumerate() {
            let m = t.molecule;
            let len = m.len();
            sources.push(Source {
                name: t.name.to_string(),
                len,
                circular: m.topology() == Topology::Circular,
            });
            if truncated || !m.seq().alphabet().is_nucleotide() {
                continue;
            }
            bases_seen = bases_seen.saturating_add(len);
            let circular = m.topology() == Topology::Circular;
            let seq = m.seq().as_bytes();
            // The source index was just pushed, so it is in range of a u16 by the check above.
            let source = u16::try_from(i).unwrap_or(u16::MAX);
            walk_sites(m, n, spacer_len, |site| {
                if sites.len() >= MAX_SITES {
                    truncated = true;
                    return false;
                }
                let mut packed = 0u64;
                for j in 0..spacer_len {
                    let Some(c) =
                        proto_base(seq, len, circular, &site, spacer_len, j).and_then(code)
                    else {
                        skipped_ambiguous += 1;
                        return true;
                    };
                    packed |= c << (2 * j);
                }
                // The PAM, read 5'->3' on the protospacer's own strand, the same way.
                let mut pam = 0u16;
                for j in 0..pam_len {
                    let idx = match site.strand {
                        Strand::Reverse => site.pam_range.start + pam_len - 1 - j,
                        _ => site.pam_range.start + j,
                    };
                    let Some(b) = seq
                        .get(if circular { idx % len.max(1) } else { idx })
                        .copied()
                        .filter(|b| is_acgt(*b))
                    else {
                        skipped_ambiguous += 1;
                        return true;
                    };
                    let set = match site.strand {
                        Strand::Reverse => crate::search::complement(b),
                        _ => bases(b),
                    };
                    let Some(c) = code(set) else {
                        skipped_ambiguous += 1;
                        return true;
                    };
                    pam |= (c as u16) << (2 * j);
                }
                let start = u32::try_from(site.start).unwrap_or(u32::MAX) & !REVERSE_BIT;
                sites.push(Site {
                    packed,
                    pam,
                    source,
                    start: match site.strand {
                        Strand::Reverse => start | REVERSE_BIT,
                        _ => start,
                    },
                });
                true
            });
        }

        let mut index = GuideIndex {
            nuclease: n.name.clone(),
            pam: n.pam.clone(),
            pam_side: n.pam_side,
            spacer_len,
            built_from: o.built_from.clone(),
            fingerprint: o.fingerprint.clone(),
            built_on: o.built_on.clone(),
            sources,
            bases: bases_seen,
            skipped_ambiguous,
            truncated,
            sites,
            seeds: Vec::new(),
        };
        index.order();
        Ok(index)
    }

    /// Sort the sites by seed and build the table of where each seed's sites begin.
    fn order(&mut self) {
        let (spacer_len, side) = (self.spacer_len, self.pam_side);
        self.sites.sort_by_key(|s| {
            (
                seed_of(s.packed, spacer_len, side),
                s.source,
                s.start,
                s.packed,
            )
        });
        let mut seeds: Vec<(u32, u32)> = Vec::new();
        for (i, s) in self.sites.iter().enumerate() {
            let key = seed_of(s.packed, spacer_len, side);
            if seeds.last().map(|(k, _)| *k) != Some(key) {
                seeds.push((key, u32::try_from(i).unwrap_or(u32::MAX)));
            }
        }
        self.seeds = seeds;
    }

    /// What this index holds.
    pub fn summary(&self) -> Summary {
        Summary {
            nuclease: self.nuclease.clone(),
            pam: self.pam.clone(),
            spacer_len: self.spacer_len,
            built_from: self.built_from.clone(),
            fingerprint: self.fingerprint.clone(),
            built_on: self.built_on.clone(),
            sources: self.sources.len(),
            bases: self.bases,
            sites: self.sites.len(),
            skipped_ambiguous: self.skipped_ambiguous,
            truncated: self.truncated,
        }
    }

    /// The fingerprint of the source this was built from.
    pub fn fingerprint(&self) -> &str {
        &self.fingerprint
    }

    /// The spacer length it holds.
    pub fn spacer_len(&self) -> usize {
        self.spacer_len
    }

    /// The nuclease it was built for.
    pub fn nuclease(&self) -> &str {
        &self.nuclease
    }

    /// The sequences it covers.
    pub fn sources(&self) -> &[Source] {
        &self.sources
    }

    /// The sites in `seeds[i]`'s bucket.
    fn bucket(&self, i: usize) -> &[Site] {
        let Some(&(_, from)) = self.seeds.get(i) else {
            return &[];
        };
        let to = self
            .seeds
            .get(i + 1)
            .map_or(self.sites.len(), |&(_, n)| n as usize);
        self.sites.get(from as usize..to).unwrap_or(&[])
    }

    /// How many seeds lie within `budget` mismatches of any seed, which is how many buckets a
    /// search would visit. Saturates rather than overflowing on a large budget.
    fn neighbourhood_size(&self, budget: usize) -> usize {
        let n = SEED.min(self.spacer_len);
        let mut total = 0usize;
        let mut choose = 1usize; // C(n, i)
        let mut power = 1usize; // 3^i
        for i in 0..=budget.min(n) {
            if i > 0 {
                // `i` is above zero here, so the division always happens; a divisor of zero
                // would say the neighbourhood is enormous, which only picks the other route.
                choose = choose
                    .saturating_mul(n - i + 1)
                    .checked_div(i)
                    .unwrap_or(usize::MAX);
                power = power.saturating_mul(3);
            }
            total = total.saturating_add(choose.saturating_mul(power));
            if total >= MAX_NEIGHBOURS {
                return MAX_NEIGHBOURS;
            }
        }
        total
    }

    /// Every seed within `budget` mismatches of `seed`, each once.
    fn neighbours(&self, seed: u32, budget: usize) -> Vec<u32> {
        let n = SEED.min(self.spacer_len);
        let mut out = Vec::new();
        fn walk(seed: u32, from: usize, left: usize, n: usize, out: &mut Vec<u32>) {
            out.push(seed);
            if left == 0 || out.len() >= MAX_NEIGHBOURS {
                return;
            }
            for p in from..n {
                let shift = 2 * p;
                let current = (seed >> shift) & 3;
                for v in 0..4u32 {
                    if v == current {
                        continue;
                    }
                    let mutated = (seed & !(3 << shift)) | (v << shift);
                    walk(mutated, p + 1, left - 1, n, out);
                    if out.len() >= MAX_NEIGHBOURS {
                        return;
                    }
                }
            }
        }
        walk(seed, 0, budget.min(n), n, &mut out);
        out
    }

    /// Search the index for the places `spacer` could direct the indexed nuclease to cut.
    ///
    /// `n` must be the nuclease the index was built for, and `spacer` its length, so a report
    /// can never be read against the wrong index.
    pub fn search(
        &self,
        guide: &str,
        spacer: &str,
        n: &Nuclease,
        p: &Params,
    ) -> Result<Report, CrisprError> {
        let spacer: Vec<u8> = spacer.bytes().map(|b| b.to_ascii_uppercase()).collect();
        if spacer.is_empty() || !spacer.iter().all(|b| is_acgt(*b)) {
            return Err(CrisprError::Invalid(
                "a spacer to search for is a sequence of A, C, G and T".to_string(),
            ));
        }
        if n.name != self.nuclease {
            return Err(CrisprError::Invalid(format!(
                "this index was built for {}, not {}: the PAM decides which sites exist, so \
                 build an index for {} to search it",
                self.nuclease, n.name, n.name
            )));
        }
        if spacer.len() != self.spacer_len {
            return Err(CrisprError::Invalid(format!(
                "this index holds {}-base spacers and this one is {} bases: build an index at \
                 that length to search it",
                self.spacer_len,
                spacer.len()
            )));
        }
        let max_mismatches = p.max_mismatches.min(MAX_MISMATCHES);
        let max_hits = p.max_hits.clamp(1, MAX_HITS);
        let mut wanted = 0u64;
        for (i, &b) in spacer.iter().enumerate() {
            let Some(c) = code(bases(b)) else {
                return Err(CrisprError::Invalid(
                    "a spacer to search for is a sequence of A, C, G and T".to_string(),
                ));
            };
            wanted |= c << (2 * i);
        }

        // Either route gives the same hits: the shortlist is taken when it is the cheaper one.
        let by_seed = self.neighbourhood_size(max_mismatches) < self.sites.len();
        let mut hits: Vec<super::offtarget::OffTarget> = Vec::new();
        let mut by_mismatches = vec![0usize; max_mismatches + 1];
        let mut capped = false;
        let mut consider = |site: &Site, hits: &mut Vec<super::offtarget::OffTarget>| {
            let mismatches = packed_mismatches(site.packed, wanted, self.spacer_len);
            if mismatches > max_mismatches {
                return;
            }
            if let Some(c) = by_mismatches.get_mut(mismatches) {
                *c += 1;
            }
            if hits.len() >= MAX_HITS {
                capped = true;
                return;
            }
            let Some(source) = self.sources.get(site.source as usize) else {
                return;
            };
            let start = site.position();
            let Some(range) = span(start, self.spacer_len, source.len, source.circular) else {
                return;
            };
            let Some(pam_range) = pam_range(
                start,
                self.spacer_len,
                self.pam.len(),
                site.strand(),
                self.pam_side,
                source,
            ) else {
                return;
            };
            let positions: Vec<usize> = (0..self.spacer_len)
                .filter(|i| (site.packed >> (2 * i)) & 3 != (wanted >> (2 * i)) & 3)
                .map(|i| i + 1)
                .collect();
            let walked = super::offtarget::Site {
                range,
                start,
                pam_range,
                strand: site.strand(),
            };
            let mut hit = assemble(
                &walked,
                n,
                self.spacer_len,
                Found::new(
                    &source.name,
                    unpack(site.packed, self.spacer_len),
                    unpack(u64::from(site.pam), self.pam.len()),
                    positions,
                    // An index keeps positions, not features.
                    Vec::new(),
                ),
            );
            hit.exact = mismatches == 0;
            hits.push(hit);
        };

        if by_seed {
            let seed = seed_of(wanted, self.spacer_len, self.pam_side);
            for key in self.neighbours(seed, max_mismatches) {
                if let Ok(i) = self.seeds.binary_search_by_key(&key, |(k, _)| *k) {
                    for site in self.bucket(i) {
                        consider(site, &mut hits);
                    }
                }
            }
        } else {
            for site in &self.sites {
                consider(site, &mut hits);
            }
        }

        let found: usize = by_mismatches.iter().sum();
        hits.sort_by(|a, b| {
            a.mismatches
                .cmp(&b.mismatches)
                .then(a.locus.source.cmp(&b.locus.source))
                .then(a.locus.range.start.cmp(&b.locus.range.start))
                .then(a.protospacer.cmp(&b.protospacer))
        });
        let truncated = found > max_hits || capped;
        hits.truncate(max_hits);
        let exact = by_mismatches.first().copied().unwrap_or(0);

        let scorable = n.pam_side == PamSide::ThreePrime && self.spacer_len == 20;
        let specificity = if !scorable || truncated || self.truncated {
            None
        } else {
            let sum: f64 = hits
                .iter()
                .filter(|h| !h.exact)
                .filter_map(|h| h.score)
                .sum();
            Some(10_000.0 / (100.0 + sum))
        };

        let mut notes = vec![
            "off-targets are only ever found in the space searched: this is not a genome-wide \
             claim unless a genome was searched"
                .to_string(),
            format!(
                "searched through an index of {} sites built from {} on {}: the same sites a \
                 direct scan walks, compared the same way",
                self.sites.len(),
                match self.built_from.is_empty() {
                    true => "sequences given to it",
                    false => self.built_from.as_str(),
                },
                match self.built_on.is_empty() {
                    true => "an unrecorded date",
                    false => self.built_on.as_str(),
                }
            ),
            "an index keeps positions, not sequence or features, so no features are named at a \
             hit: open the source to see what is there"
                .to_string(),
        ];
        if !scorable {
            notes.push(format!(
                "no MIT/Hsu score: its weights are published for a 20-base spacer with the PAM \
                 3' of the protospacer, and this index holds {}-base spacers on {}. The \
                 mismatch count and positions below need no such table",
                self.spacer_len, n.name
            ));
        }
        notes.push(super::offtarget::CFD_ABSENT.to_string());
        notes.push(
            "an index search does not look for bulges: it holds one fixed-length site per PAM, \
             so a bulged alignment has no base to spare. Ask for bulges and the direct scan \
             runs instead"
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
                "more than {max_hits} hits: the list was cut short, so the specificity is not \
                 given"
            ));
        }
        if self.truncated {
            notes.push(format!(
                "the index stopped at {MAX_SITES} sites: part of the space it was built from is \
                 not in it"
            ));
        }
        if self.skipped_ambiguous > 0 {
            notes.push(format!(
                "{} sites were left out of the index: the sequence or the PAM there has \
                 ambiguity codes or gaps",
                self.skipped_ambiguous
            ));
        }

        Ok(Report {
            guide: guide.to_string(),
            spacer: String::from_utf8_lossy(&spacer).to_string(),
            nuclease: n.name.clone(),
            pam: n.pam.clone(),
            max_mismatches,
            specificity,
            // No CFD weight ships with SnappieSnap: `cfd::annotate` fills this in when the
            // user has installed a matrix.
            cfd_specificity: None,
            hits,
            // An index holds one site per PAM occurrence, so there is no base to spare for a
            // bulged alignment: a search that wants bulges runs the direct scan instead.
            bulges: 0,
            found,
            by_mismatches,
            bulge_hits: 0,
            exact,
            space: SpaceSummary {
                sources: self.sources.iter().map(|s| s.name.clone()).collect(),
                bases: self.bases,
                truncated: self.truncated,
            },
            truncated,
            skipped_ambiguous: self.skipped_ambiguous,
            notes,
        })
    }
}

/// Where the PAM of a site lies, given where its protospacer starts.
///
/// The PAM is 3' or 5' of the protospacer on the protospacer's own strand, which in top-strand
/// coordinates depends on the strand as well — the same four cases
/// [`crate::crispr::offtarget::walk_sites`] works through, read the other way round.
fn pam_range(
    start: usize,
    spacer_len: usize,
    pam_len: usize,
    strand: Strand,
    side: PamSide,
    source: &Source,
) -> Option<snappiesnap_doc::Range> {
    let before = matches!(
        (strand, side),
        (Strand::Forward, PamSide::ThreePrime) | (Strand::Reverse, PamSide::FivePrime)
    );
    let at = if before {
        // The PAM follows the protospacer along the top strand.
        let past = start.checked_add(spacer_len)?;
        if past < source.len {
            past
        } else if source.circular {
            past % source.len.max(1)
        } else {
            return None;
        }
    } else {
        super::guide::back(start, pam_len, source.len, source.circular)?
    };
    span(at, pam_len, source.len, source.circular)
}

// ---------------------------------------------------------------------------------------
// The file an index is kept in.
//
// A plain little-endian binary layout, written and read here and nowhere else. Numbers are
// fixed width, text is a length and its bytes, and a checksum over everything before it ends
// the file, so a truncated or damaged index is an error rather than a wrong answer. The seed
// table is not stored: it is rebuilt from the sites, which removes a whole class of ways a
// damaged file could point somewhere it shouldn't.
// ---------------------------------------------------------------------------------------

fn fnv1a64(bytes: &[u8]) -> u64 {
    bytes.iter().fold(0xcbf2_9ce4_8422_2325, |h, &b| {
        (h ^ u64::from(b)).wrapping_mul(0x0000_0100_0000_01b3)
    })
}

fn put_text(out: &mut Vec<u8>, s: &str) {
    let bytes = s.as_bytes();
    let n = bytes.len().min(MAX_TEXT);
    out.extend_from_slice(&(n as u32).to_le_bytes());
    out.extend_from_slice(bytes.get(..n).unwrap_or(&[]));
}

/// Reads fields out of an index file, refusing anything that doesn't fit.
struct Reader<'a> {
    bytes: &'a [u8],
    at: usize,
}

impl<'a> Reader<'a> {
    fn take(&mut self, n: usize) -> Result<&'a [u8], CrisprError> {
        let end = self.at.checked_add(n).ok_or_else(short)?;
        let out = self.bytes.get(self.at..end).ok_or_else(short)?;
        self.at = end;
        Ok(out)
    }

    fn u8(&mut self) -> Result<u8, CrisprError> {
        Ok(*self.take(1)?.first().ok_or_else(short)?)
    }

    fn u16(&mut self) -> Result<u16, CrisprError> {
        let b = self.take(2)?;
        Ok(u16::from_le_bytes([
            *b.first().ok_or_else(short)?,
            *b.get(1).ok_or_else(short)?,
        ]))
    }

    fn u32(&mut self) -> Result<u32, CrisprError> {
        let b: [u8; 4] = self.take(4)?.try_into().map_err(|_| short())?;
        Ok(u32::from_le_bytes(b))
    }

    fn u64(&mut self) -> Result<u64, CrisprError> {
        let b: [u8; 8] = self.take(8)?.try_into().map_err(|_| short())?;
        Ok(u64::from_le_bytes(b))
    }

    fn count(&mut self, most: usize) -> Result<usize, CrisprError> {
        let n = usize::try_from(self.u64()?).map_err(|_| short())?;
        if n > most {
            return Err(CrisprError::Invalid(format!(
                "this index claims {n} entries, more than the {most} an index can hold: it is \
                 damaged or was written by another program"
            )));
        }
        Ok(n)
    }

    fn text(&mut self) -> Result<String, CrisprError> {
        let n = self.u32()? as usize;
        if n > MAX_TEXT {
            return Err(CrisprError::Invalid(
                "this index holds a text field longer than any it should: it is damaged"
                    .to_string(),
            ));
        }
        Ok(String::from_utf8_lossy(self.take(n)?).to_string())
    }
}

fn short() -> CrisprError {
    CrisprError::Invalid("this index file ends early: it is damaged or incomplete".to_string())
}

impl GuideIndex {
    /// The index as the bytes of an index file.
    pub fn to_bytes(&self) -> Vec<u8> {
        let mut out = Vec::with_capacity(256 + self.sites.len() * 16);
        out.extend_from_slice(MAGIC);
        out.push(match self.pam_side {
            PamSide::ThreePrime => 3,
            PamSide::FivePrime => 5,
        });
        put_text(&mut out, &self.nuclease);
        put_text(&mut out, &self.pam);
        put_text(&mut out, &self.built_from);
        put_text(&mut out, &self.fingerprint);
        put_text(&mut out, &self.built_on);
        out.extend_from_slice(&(self.spacer_len as u32).to_le_bytes());
        out.extend_from_slice(&(self.bases as u64).to_le_bytes());
        out.extend_from_slice(&(self.skipped_ambiguous as u64).to_le_bytes());
        out.push(u8::from(self.truncated));
        out.extend_from_slice(&(self.sources.len() as u64).to_le_bytes());
        for s in &self.sources {
            put_text(&mut out, &s.name);
            out.extend_from_slice(&(s.len as u64).to_le_bytes());
            out.push(u8::from(s.circular));
        }
        out.extend_from_slice(&(self.sites.len() as u64).to_le_bytes());
        for s in &self.sites {
            out.extend_from_slice(&s.packed.to_le_bytes());
            out.extend_from_slice(&s.pam.to_le_bytes());
            out.extend_from_slice(&s.source.to_le_bytes());
            out.extend_from_slice(&s.start.to_le_bytes());
        }
        let sum = fnv1a64(&out);
        out.extend_from_slice(&sum.to_le_bytes());
        out
    }

    /// Read an index file. Any damage is an error naming what is wrong.
    pub fn from_bytes(bytes: &[u8]) -> Result<GuideIndex, CrisprError> {
        let body = bytes.len().checked_sub(8).ok_or_else(short)?;
        let payload = bytes.get(..body).ok_or_else(short)?;
        let stored: [u8; 8] = bytes
            .get(body..)
            .ok_or_else(short)?
            .try_into()
            .map_err(|_| short())?;
        if u64::from_le_bytes(stored) != fnv1a64(payload) {
            return Err(CrisprError::Invalid(
                "this index file's checksum doesn't match its contents: build it again".to_string(),
            ));
        }
        let mut r = Reader {
            bytes: payload,
            at: 0,
        };
        if r.take(MAGIC.len())? != MAGIC {
            return Err(CrisprError::Invalid(
                "this is not a SnappieSnap guide index, or it is of a version this build \
                 doesn't read: build it again"
                    .to_string(),
            ));
        }
        let pam_side = match r.u8()? {
            3 => PamSide::ThreePrime,
            5 => PamSide::FivePrime,
            other => {
                return Err(CrisprError::Invalid(format!(
                    "this index says its PAM is on side {other}, which is neither 3' nor 5'"
                )));
            }
        };
        let nuclease = r.text()?;
        let pam = r.text()?;
        let built_from = r.text()?;
        let fingerprint = r.text()?;
        let built_on = r.text()?;
        let spacer_len = r.u32()? as usize;
        if spacer_len == 0 || spacer_len > MAX_SPACER {
            return Err(CrisprError::Invalid(format!(
                "this index says its spacers are {spacer_len} bases, which no index holds"
            )));
        }
        if pam.len() > MAX_PAM {
            return Err(CrisprError::Invalid(
                "this index's PAM is longer than any index holds: it is damaged".to_string(),
            ));
        }
        let bases = usize::try_from(r.u64()?).map_err(|_| short())?;
        let skipped_ambiguous = usize::try_from(r.u64()?).map_err(|_| short())?;
        let truncated = r.u8()? != 0;
        let source_count = r.count(MAX_SOURCES)?;
        let mut sources = Vec::with_capacity(source_count);
        for _ in 0..source_count {
            let name = r.text()?;
            let len = usize::try_from(r.u64()?).map_err(|_| short())?;
            let circular = r.u8()? != 0;
            sources.push(Source {
                name,
                len,
                circular,
            });
        }
        let site_count = r.count(MAX_SITES)?;
        let mut sites = Vec::with_capacity(site_count);
        for _ in 0..site_count {
            let packed = r.u64()?;
            let pam_bits = r.u16()?;
            let source = r.u16()?;
            let start = r.u32()?;
            // A site pointing at a sequence the index doesn't list, or past its end, is
            // dropped rather than trusted: it would name a position that isn't there.
            let Some(s) = sources.get(source as usize) else {
                continue;
            };
            if (start & !REVERSE_BIT) as usize >= s.len.max(1) {
                continue;
            }
            sites.push(Site {
                packed,
                pam: pam_bits,
                source,
                start,
            });
        }
        let mut index = GuideIndex {
            nuclease,
            pam,
            pam_side,
            spacer_len,
            built_from,
            fingerprint,
            built_on,
            sources,
            bases,
            skipped_ambiguous,
            truncated,
            sites,
            seeds: Vec::new(),
        };
        // Rebuilt rather than read: the table a search walks is then always consistent with
        // the sites, whatever the file said.
        index.order();
        Ok(index)
    }
}

/// How many sites each sequence of an index holds, by name — for a listing that shows what was
/// covered.
pub fn sites_per_source(index: &GuideIndex) -> BTreeMap<String, usize> {
    let mut out = BTreeMap::new();
    for s in &index.sites {
        if let Some(source) = index.sources.get(s.source as usize) {
            *out.entry(source.name.clone()).or_insert(0) += 1;
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::crispr::nuclease::builtin;
    use crate::crispr::offtarget;
    use snappiesnap_doc::Molecule;
    use snappiesnap_doc::{Alphabet, Seq};

    fn cas9() -> Nuclease {
        builtin()
            .get("SpCas9")
            .cloned()
            .expect("SpCas9 is built in")
    }

    fn mol(name: &str, s: &str, t: Topology) -> Molecule {
        Molecule::new(name, Seq::new(Alphabet::Dna, s).expect("DNA"), t).expect("a molecule")
    }

    /// A deterministic stretch of DNA, so every run searches the same space.
    fn bases_of(seed: u32, n: usize) -> String {
        let mut x = seed;
        (0..n)
            .map(|_| {
                x = x.wrapping_mul(1_103_515_245).wrapping_add(12_345);
                b"ACGT"[((x >> 16) % 4) as usize] as char
            })
            .collect()
    }

    /// The whole point: an index answers exactly what a direct scan answers.
    #[test]
    fn the_index_finds_what_a_scan_finds() {
        let n = cas9();
        let genome = mol("genome", &bases_of(7, 30_000), Topology::Linear);
        let plasmid = mol("plasmid", &bases_of(99, 4_000), Topology::Circular);
        let space = [
            Target {
                name: "genome",
                molecule: &genome,
            },
            Target {
                name: "plasmid",
                molecule: &plasmid,
            },
        ];
        let index = GuideIndex::build(&space, &n, &BuildOptions::default()).expect("built");
        // Guides taken from the sequence itself, so each has its own site and neighbours.
        for start in [100usize, 2_500, 11_000] {
            let spacer: String = genome
                .seq()
                .as_str()
                .get(start..start + 20)
                .expect("in range")
                .to_string();
            for max_mismatches in [0usize, 2, 4] {
                let p = Params {
                    max_mismatches,
                    max_hits: 500,
                    ..Params::default()
                };
                let scanned = offtarget::search("g", &spacer, &n, &space, &p).expect("scan");
                let indexed = index.search("g", &spacer, &n, &p).expect("index");
                assert_eq!(
                    indexed.found, scanned.found,
                    "{spacer} at {max_mismatches} mismatches"
                );
                assert_eq!(indexed.by_mismatches, scanned.by_mismatches);
                assert_eq!(indexed.exact, scanned.exact);
                assert_eq!(indexed.specificity, scanned.specificity);
                let strip = |h: &offtarget::OffTarget| {
                    let mut h = h.clone();
                    // An index keeps no features; everything else must match base for base.
                    h.in_features.clear();
                    h
                };
                let a: Vec<_> = indexed.hits.iter().map(strip).collect();
                let b: Vec<_> = scanned.hits.iter().map(strip).collect();
                assert_eq!(a, b, "{spacer} at {max_mismatches} mismatches");
            }
        }
    }

    /// Both routes through the index — the seed shortlist and comparing every site — give
    /// what a direct scan gives. Which one is taken depends on the budget, so both are run.
    #[test]
    fn the_shortlist_and_the_full_comparison_agree() {
        let n = cas9();
        let spacer = "ACGTTGCAACCGTTAGGACA";
        let seq = format!("{}{spacer}TGG{}", bases_of(3, 10_000), bases_of(4, 10_000));
        let m = mol("m", &seq, Topology::Linear);
        let space = [Target {
            name: "m",
            molecule: &m,
        }];
        let index = GuideIndex::build(&space, &n, &BuildOptions::default()).expect("built");
        // A small budget makes the shortlist the cheaper route; a large one does not.
        assert!(index.neighbourhood_size(1) < index.sites.len(), "shortlist");
        assert!(index.neighbourhood_size(6) >= index.sites.len(), "full");
        for max_mismatches in [1usize, 6] {
            let p = Params {
                max_mismatches,
                max_hits: 500,
                ..Params::default()
            };
            let scanned = offtarget::search("g", spacer, &n, &space, &p).expect("scan");
            let indexed = index.search("g", spacer, &n, &p).expect("index");
            assert_eq!(indexed.found, scanned.found, "at {max_mismatches}");
            assert_eq!(indexed.by_mismatches, scanned.by_mismatches);
            assert_eq!(indexed.exact, 1);
            let strip = |h: &offtarget::OffTarget| {
                let mut h = h.clone();
                h.in_features.clear();
                h
            };
            assert_eq!(
                indexed.hits.iter().map(strip).collect::<Vec<_>>(),
                scanned.hits.iter().map(strip).collect::<Vec<_>>(),
                "at {max_mismatches}"
            );
        }
    }

    /// A site with a mismatch in the seed is found. This is the one an index that seeded on an
    /// exact seed match would silently lose.
    #[test]
    fn a_mismatch_in_the_seed_is_still_found() {
        let n = cas9();
        // The guide's own site, and a copy of it with its PAM-proximal base changed.
        let spacer = "ACGTTGCAACCGTTAGGACA";
        let filler = bases_of(21, 300);
        let mut changed: Vec<char> = spacer.chars().collect();
        changed[19] = match changed[19] {
            'A' => 'C',
            _ => 'A',
        };
        let changed: String = changed.into_iter().collect();
        let seq = format!("{filler}{spacer}TGG{filler}{changed}CGG{filler}");
        let m = mol("m", &seq, Topology::Linear);
        let space = [Target {
            name: "m",
            molecule: &m,
        }];
        let index = GuideIndex::build(&space, &n, &BuildOptions::default()).expect("built");
        let report = index
            .search(
                "g",
                spacer,
                &n,
                &Params {
                    max_mismatches: 1,
                    max_hits: 50,
                    ..Params::default()
                },
            )
            .expect("searched");
        let one: Vec<_> = report.hits.iter().filter(|h| h.mismatches == 1).collect();
        assert!(
            one.iter().any(|h| h.in_seed && h.from_pam == vec![1]),
            "the seed mismatch was lost: {:?}",
            report.hits
        );
        assert_eq!(report.exact, 1);
    }

    /// An index written out and read back is the same index, and answers the same.
    #[test]
    fn a_saved_index_reads_back_the_same() {
        let n = cas9();
        let m = mol("m", &bases_of(5, 5_000), Topology::Circular);
        let space = [Target {
            name: "m",
            molecule: &m,
        }];
        let o = BuildOptions {
            spacer_len: Some(20),
            built_from: "genome.fasta".to_string(),
            fingerprint: "fnv1a64:0123456789abcdef".to_string(),
            built_on: "2026-12-08".to_string(),
        };
        let index = GuideIndex::build(&space, &n, &o).expect("built");
        let bytes = index.to_bytes();
        let back = GuideIndex::from_bytes(&bytes).expect("read back");
        assert_eq!(back.summary(), index.summary());
        assert_eq!(back.sites, index.sites);
        assert_eq!(back.seeds, index.seeds);
        // Writing it again gives the same bytes: an index file is deterministic.
        assert_eq!(back.to_bytes(), bytes);
        let spacer: String = m.seq().as_str().get(80..100).expect("in range").to_string();
        let p = Params {
            max_mismatches: 3,
            max_hits: 100,
            ..Params::default()
        };
        assert_eq!(
            back.search("g", &spacer, &n, &p).expect("searched").hits,
            index.search("g", &spacer, &n, &p).expect("searched").hits
        );
    }

    /// A damaged, truncated or foreign file is an error that says what is wrong, never a
    /// wrong answer and never a panic.
    #[test]
    fn a_damaged_index_is_refused() {
        let n = cas9();
        let m = mol("m", &bases_of(11, 2_000), Topology::Linear);
        let space = [Target {
            name: "m",
            molecule: &m,
        }];
        let index = GuideIndex::build(&space, &n, &BuildOptions::default()).expect("built");
        let bytes = index.to_bytes();
        // Every truncation of it.
        for cut in [0usize, 1, 8, 20, 64, bytes.len() / 2, bytes.len() - 1] {
            let part = bytes.get(..cut).unwrap_or(&[]).to_vec();
            assert!(GuideIndex::from_bytes(&part).is_err(), "cut at {cut}");
        }
        // Every single-byte change: the checksum catches it.
        for at in [0usize, 9, 40, bytes.len() - 20] {
            let mut bad = bytes.clone();
            if let Some(b) = bad.get_mut(at) {
                *b = b.wrapping_add(1);
            }
            assert!(GuideIndex::from_bytes(&bad).is_err(), "byte {at}");
        }
        // Something else entirely.
        assert!(GuideIndex::from_bytes(b"not an index at all").is_err());
        assert!(GuideIndex::from_bytes(&[]).is_err());
    }

    /// The wrong nuclease or the wrong spacer length is refused with the reason, rather than
    /// searched against anyway.
    #[test]
    fn an_index_is_only_searched_with_what_it_holds() {
        let all = builtin();
        let n = cas9();
        let m = mol("m", &bases_of(13, 2_000), Topology::Linear);
        let space = [Target {
            name: "m",
            molecule: &m,
        }];
        let index = GuideIndex::build(&space, &n, &BuildOptions::default()).expect("built");
        let p = Params::default();
        let other = all
            .values()
            .find(|x| x.name != "SpCas9" && x.pam != n.pam)
            .expect("another nuclease");
        let err = index
            .search("g", "ACGTTGCAACCGTTAGGACA", other, &p)
            .unwrap_err();
        assert!(format!("{err}").contains("built for SpCas9"), "{err}");
        let err = index.search("g", "ACGTTGCAACCGTTAGG", &n, &p).unwrap_err();
        assert!(format!("{err}").contains("20-base spacers"), "{err}");
        let err = index.search("g", "ACGTNNNN", &n, &p).unwrap_err();
        assert!(format!("{err}").contains("A, C, G and T"), "{err}");
    }

    /// Hostile sizes and sequences: an error or an empty index, never a panic.
    #[test]
    fn hostile_builds_do_not_panic() {
        let n = cas9();
        let empty = mol("e", "", Topology::Linear);
        let tiny = mol("t", "AC", Topology::Circular);
        let ns = mol("n", &"N".repeat(500), Topology::Linear);
        let protein = Molecule::new(
            "p",
            Seq::new(Alphabet::Protein, "MKV").expect("protein"),
            Topology::Linear,
        )
        .expect("a molecule");
        for m in [&empty, &tiny, &ns, &protein] {
            let space = [Target {
                name: m.name(),
                molecule: m,
            }];
            let index = GuideIndex::build(&space, &n, &BuildOptions::default()).expect("built");
            // Nothing to find, and saying so is not an error.
            let report = index
                .search("g", "ACGTTGCAACCGTTAGGACA", &n, &Params::default())
                .expect("searched");
            assert_eq!(report.hits.len(), 0);
            assert!(GuideIndex::from_bytes(&index.to_bytes()).is_ok());
        }
        // Nothing at all to index.
        assert!(GuideIndex::build(&[], &n, &BuildOptions::default()).is_err());
        // A spacer length the nuclease doesn't use.
        let m = mol("m", &bases_of(2, 500), Topology::Linear);
        let space = [Target {
            name: "m",
            molecule: &m,
        }];
        for len in [0usize, 1, 40, usize::MAX] {
            let o = BuildOptions {
                spacer_len: Some(len),
                ..BuildOptions::default()
            };
            assert!(GuideIndex::build(&space, &n, &o).is_err(), "{len}");
        }
    }

    /// The packing and the seed are worked out by hand, so the parts the search rests on are
    /// checked on their own.
    #[test]
    fn packing_and_seeds_by_hand() {
        // A=0, C=1, G=2, T=3, the first base in the lowest bits.
        // A is 0, so it adds nothing to the literal.
        let acgt = (1u64 << 2) | (2 << 4) | (3 << 6);
        assert_eq!(unpack(acgt, 4), b"ACGT".to_vec());
        assert_eq!(packed_mismatches(acgt, acgt, 4), 0);
        // Change the third base, G -> T: one position differs.
        let changed = (acgt & !(3 << 4)) | (3 << 4);
        assert_eq!(packed_mismatches(acgt, changed, 4), 1);
        assert_eq!(unpack(changed, 4), b"ACTT".to_vec());
        // Only the first `spacer_len` bases count.
        assert_eq!(packed_mismatches(acgt, changed, 2), 0);
        // A 3' PAM's seed is the PAM-proximal end: the last bases of the spacer.
        let seed = seed_of(acgt, 4, PamSide::ThreePrime);
        assert_eq!(unpack(u64::from(seed), 4), b"ACGT".to_vec());
        // With a spacer longer than the seed, only SEED bases are taken.
        let twenty: u64 = (0..20).fold(0u64, |acc, i| acc | ((i as u64 % 4) << (2 * i)));
        let seed = seed_of(twenty, 20, PamSide::ThreePrime);
        assert_eq!(unpack(u64::from(seed), SEED), unpack(twenty >> 16, SEED));
        // A 5' PAM takes them from the other end.
        let seed = seed_of(twenty, 20, PamSide::FivePrime);
        assert_eq!(unpack(u64::from(seed), SEED), unpack(twenty, SEED));
    }

    /// The seed neighbourhood is every seed within the budget, each exactly once.
    #[test]
    fn the_neighbourhood_is_complete_and_has_no_repeats() {
        let n = cas9();
        let m = mol("m", &bases_of(17, 1_000), Topology::Linear);
        let space = [Target {
            name: "m",
            molecule: &m,
        }];
        let index = GuideIndex::build(&space, &n, &BuildOptions::default()).expect("built");
        for budget in 0..=3usize {
            let got = index.neighbours(0, budget);
            let mut sorted = got.clone();
            sorted.sort_unstable();
            sorted.dedup();
            assert_eq!(sorted.len(), got.len(), "repeats at {budget}");
            // Every one really is within the budget, and the count is the expected sum.
            for seed in &got {
                let differing = (0..SEED).filter(|i| (seed >> (2 * i)) & 3 != 0).count();
                assert!(differing <= budget);
            }
            let expected: usize = (0..=budget)
                .map(|i| {
                    let choose: usize = (0..i).fold(1, |acc, j| acc * (SEED - j) / (j + 1));
                    choose * 3usize.pow(i as u32)
                })
                .sum();
            assert_eq!(got.len(), expected, "at {budget}");
            assert_eq!(index.neighbourhood_size(budget), expected);
        }
    }
}
