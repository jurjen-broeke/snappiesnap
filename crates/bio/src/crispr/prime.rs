//! Prime editing: writing a new short sequence in at a nick, with no double-strand break and
//! no donor DNA.
//!
//! # The mechanism
//!
//! A prime editor is a Cas9 H840A nickase fused to an engineered reverse transcriptase
//! (Anzalone A. V., Randolph P. B., Davis J. R., Sousa A. A., Koblan L. W., Levy J. M.,
//! Chen P. J., Wilson C., Newby G. A., Raguram A., Liu D. R. (2019) Nature 576:149-157).
//! It is guided by a **pegRNA**: an ordinary spacer and scaffold with an extension on the
//! 3' end that does two jobs.
//!
//! 1. The nickase cuts the **protospacer strand** — the one carrying the PAM — leaving a free
//!    3'-OH a few bases inside the protospacer.
//! 2. The **primer binding site** (PBS), the pegRNA's 3' end, pairs with the genomic bases
//!    just before that nick, so the nicked strand primes on the pegRNA itself.
//! 3. The reverse transcriptase extends that 3' end, copying the **reverse transcriptase
//!    template** (RTT), which sits between the scaffold and the PBS. Whatever the RTT encodes
//!    is written into the DNA.
//! 4. The new 3' flap, carrying the edit, competes with the original 5' flap. When the new one
//!    wins, the 5' flap is excised and ligated, and mismatch repair settles the heteroduplex.
//!
//! So the RTT is the edit. Because the flap must anneal back, the template carries not only
//! the new bases but a stretch of unchanged sequence on either side: the bases between the
//! nick and the edit, and some homology beyond it.
//!
//! # What this module computes
//!
//! Given the construct, a guide and the edit wanted — replace *n* bases at a position with
//! this sequence, where either side may be empty — it works out the pegRNA: the PBS, the RTT
//! and the 3' extension to append to the scaffold, with the new flap written out so the
//! intended product can be read directly. It then builds that product, so the edit can be
//! checked, annotated and saved like any other construct.
//!
//! The geometry is done on the **protospacer strand**, so a guide on either strand of a linear
//! or circular molecule is handled by the same code: offset 0 is the first base the polymerase
//! writes over, and negative offsets are the primer it starts from.
//!
//! # Design values, and where they come from
//!
//! - **PBS: 13 bases** to start with, adjusted when the priming region's GC content falls
//!   outside about 40-60% (Anzalone 2019).
//! - **RT template: 10-16 bases** is the usual starting range; lengths of 10 or more often
//!   behave alike, so the template is reported rather than optimised.
//! - **The first base of the 3' extension should not be C** — that is, the 5' end of the RTT.
//!   pegRNAs with a C there tend to edit less well.
//! - **PE3**: a second nicking guide on the *other* strand, 40-90 bases downstream of the
//!   pegRNA's nick, raises editing and lowers indels. That window is stated in the prime
//!   editing patent literature and repeated widely; it could not be checked word for word
//!   against Anzalone 2019, and the report says so. The best position is locus-dependent and
//!   has to be tested.
//! - **PE3b**: a nicking guide whose spacer matches only the *edited* allele, so the second
//!   nick cannot be made until the edit is in. Those are searched for on the product, and only
//!   spacers absent from the starting construct are offered.
//!
//! # What is not modelled
//!
//! Editing efficiency, indel by-products, flap equilibration and mismatch-repair outcome, RT
//! processivity, and pegRNA secondary structure or 3' end stability (no motif such as evopreQ1
//! is added). The product is the intended one: what fraction of cells carry it is not
//! predicted. As elsewhere in SnappieSnap, the constant scaffold is **not** supplied — see
//! [`super::guide::order`] — so the extension is given on its own, to append to whichever
//! scaffold the vector or supplier uses.

use serde::Serialize;
use snappiesnap_doc::{Molecule, Range, Strand, Topology};

use super::CrisprError;
use super::guide::{Candidate, is_acgt, overlapping, revcomp};
use super::nuclease::{CutGeometry, NickedStrand, Nuclease};
use crate::tm::{TmConditions, gc_fraction, tm};

/// The primer binding site to design at unless the caller asks for another (Anzalone 2019).
pub const DEFAULT_PBS: usize = 13;
/// Shortest primer binding site that may be asked for.
pub const MIN_PBS: usize = 5;
/// Longest primer binding site that may be asked for.
pub const MAX_PBS: usize = 30;
/// Bases of unchanged sequence the template carries beyond the edit, unless asked otherwise.
pub const DEFAULT_HOMOLOGY: usize = 13;
/// Most homology that may be asked for beyond the edit.
pub const MAX_HOMOLOGY: usize = 100;
/// Longest reverse transcriptase template this module will build.
pub const MAX_RTT: usize = 200;
/// Most bases that may be written in, or replaced, in one edit.
pub const MAX_EDIT: usize = 200;
/// Nearest a PE3 second nick may sit, in bases downstream of the pegRNA's nick.
pub const PE3_MIN: usize = 40;
/// Furthest a PE3 second nick may sit.
pub const PE3_MAX: usize = 90;
/// Most PE3 guides reported.
pub const MAX_PE3: usize = 20;
/// The GC range a primer binding site is most likely to work in, as a percentage.
pub const PBS_GC: (f64, f64) = (40.0, 60.0);

/// The change wanted, in the molecule's own top-strand coordinates.
///
/// Every kind of small edit is one shape: `replace` bases from `at` become `insert`. A
/// substitution replaces as many as it writes, an insertion replaces none, a deletion writes
/// none.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct Edit {
    /// Where the change starts, as a 0-based top-strand coordinate.
    pub at: usize,
    /// How many bases are replaced; 0 for a pure insertion.
    pub replace: usize,
    /// What is written there, 5'→3' on the top strand; empty for a pure deletion.
    pub insert: String,
}

/// How to design the pegRNA.
#[derive(Debug, Clone, PartialEq)]
pub struct Options {
    /// Length of the primer binding site.
    pub pbs: usize,
    /// Bases of unchanged sequence the template carries beyond the edit, so the new flap can
    /// anneal.
    pub homology: usize,
    /// Also look for second-nick guides (PE3 and PE3b).
    pub pe3: bool,
    /// Conditions the primer binding site's melting temperature is quoted at.
    pub conditions: TmConditions,
}

impl Default for Options {
    fn default() -> Self {
        Options {
            pbs: DEFAULT_PBS,
            homology: DEFAULT_HOMOLOGY,
            pe3: true,
            conditions: TmConditions::default(),
        }
    }
}

/// The pegRNA, as it would be ordered: DNA letters, 5'→3'.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct PegRna {
    /// The spacer, exactly the guide's own.
    pub spacer: String,
    /// The reverse transcriptase template: what the polymerase copies, so the edit is its
    /// reverse complement.
    pub rtt: String,
    /// The primer binding site: pairs with the genomic 3' end the nick frees.
    pub pbs: String,
    /// What goes 3' of the scaffold: the template then the primer binding site.
    pub extension: String,
    /// GC of the genomic stretch the primer binding site pairs with, as a percentage.
    pub pbs_gc_percent: f64,
    /// Melting temperature of that pairing, in °C; `None` when it can't be computed.
    pub pbs_tm: Option<f64>,
}

/// A second nicking guide, for PE3 or PE3b.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct NickGuide {
    pub spacer: String,
    pub pam: String,
    /// The protospacer, in top-strand coordinates of the molecule it was found on.
    pub protospacer: Range,
    pub strand: Strand,
    /// Where it nicks, as a top-strand boundary coordinate.
    pub nick: usize,
    /// How far it sits from the pegRNA's nick, along the edited strand: positive downstream,
    /// negative upstream. PE3 wants a positive offset in [`PE3_MIN`]-[`PE3_MAX`]; a PE3b guide
    /// often sits just upstream, because the edit has to fall inside its protospacer.
    pub offset: i64,
    /// PE3b: the spacer matches only the edited allele, so this nick cannot be made until the
    /// edit is in. Its position is measured on the product, not on the starting construct.
    pub pe3b: bool,
    /// The guide's own score, 0-100, as [`super::guide::candidates`] gives it.
    pub score: f64,
}

/// Everything one prime edit would do.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Report {
    /// The guide, by the name the caller gave it.
    pub guide: String,
    pub nuclease: String,
    /// Which strand the protospacer, and so the nick and the new flap, lie on.
    pub strand: Strand,
    /// Where the nickase cuts, as a top-strand boundary coordinate: the break is between this
    /// position and the one before it.
    pub nick: usize,
    pub peg: PegRna,
    /// What kind of change it is, in one word.
    pub kind: EditKind,
    /// The stretch replaced, in top-strand coordinates.
    pub edit: Range,
    /// The bases replaced, 5'→3' on the top strand.
    pub replaced: String,
    /// The bases written in, 5'→3' on the top strand.
    pub inserted: String,
    /// Bases between the nick and the edit, along the edited strand: the template has to copy
    /// them unchanged before it reaches the edit.
    pub nick_to_edit: usize,
    /// Bases of unchanged sequence the template carries beyond the edit.
    pub homology: usize,
    /// The new 3' flap the polymerase writes, 5'→3' on the protospacer strand. The reverse
    /// complement of [`PegRna::rtt`], and the sequence that ends up in the product.
    pub flap: String,
    /// Features the edited stretch falls in, so a change inside one is never a surprise.
    pub in_features: Vec<String>,
    /// Where the same spacer and PAM are still found in the product. A prime edit that leaves
    /// the target intact can be nicked again.
    pub recut: Vec<Range>,
    /// Second-nick guides, PE3b first, then by distance.
    pub nicking_guides: Vec<NickGuide>,
    /// Things worth changing about the design.
    pub warnings: Vec<String>,
    /// Things worth knowing about the result.
    pub notes: Vec<String>,
}

/// What shape the change is.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum EditKind {
    /// The same number of bases out as in.
    Substitution,
    /// Bases added, none removed.
    Insertion,
    /// Bases removed, none added.
    Deletion,
    /// Both, and not the same number.
    Replacement,
}

impl EditKind {
    fn of(replace: usize, insert: usize) -> Option<EditKind> {
        match (replace, insert) {
            (0, 0) => None,
            (0, _) => Some(EditKind::Insertion),
            (_, 0) => Some(EditKind::Deletion),
            (a, b) if a == b => Some(EditKind::Substitution),
            _ => Some(EditKind::Replacement),
        }
    }

    /// The kind in one word, for a line of prose.
    pub fn word(self) -> &'static str {
        match self {
            EditKind::Substitution => "substitution",
            EditKind::Insertion => "insertion",
            EditKind::Deletion => "deletion",
            EditKind::Replacement => "replacement",
        }
    }
}

/// Design the pegRNA that writes `e` into `m` using the guide `c`.
///
/// Fails rather than guesses: an edit on the wrong side of the nick, a template that would run
/// off the end of a linear molecule, or a change too big for one template is an error with a
/// hint, never a half-correct design.
pub fn design(
    m: &Molecule,
    c: &Candidate,
    guide: &str,
    n: &Nuclease,
    e: &Edit,
    o: &Options,
) -> Result<Report, CrisprError> {
    let len = m.len();
    if len == 0 {
        return Err(CrisprError::Invalid("the molecule is empty".to_string()));
    }
    if !m.seq().alphabet().is_nucleotide() {
        return Err(CrisprError::Invalid(
            "prime editing rewrites DNA, not a protein sequence".to_string(),
        ));
    }
    let circular = m.topology() == Topology::Circular;

    // 1. The nick. A prime editor primes on the 3' end of the protospacer strand, so the
    //    nickase has to cut that strand; D10A cuts the other one and would prime nothing.
    let mut notes = Vec::new();
    match n.cut {
        CutGeometry::Nick {
            strand: NickedStrand::Protospacer,
            ..
        } => {}
        CutGeometry::Blunt { .. } => notes.push(format!(
            "{} makes a double-strand break; a prime editor is its H840A nickase, which cuts \
             the protospacer strand at the same place",
            n.name
        )),
        CutGeometry::Nick {
            strand: NickedStrand::Target,
            ..
        } => {
            return Err(CrisprError::Invalid(format!(
                "{} nicks the target strand, so it frees no 3' end for the pegRNA to prime on: \
                 prime editing uses the H840A nickase, which cuts the protospacer strand",
                n.name
            )));
        }
        CutGeometry::Rna => {
            return Err(CrisprError::Invalid(format!(
                "{} cuts RNA, not DNA: prime editing rewrites a DNA construct",
                n.name
            )));
        }
        CutGeometry::Staggered { .. } | CutGeometry::None => {
            return Err(CrisprError::Invalid(format!(
                "{} doesn't make the single-strand nick in the protospacer strand that prime \
                 editing primes on",
                n.name
            )));
        }
    }
    let cut = n.cut_site(c.protospacer, c.strand, len, m.topology());
    let nick = cut.top.or(cut.bottom).ok_or_else(|| {
        CrisprError::Invalid(if cut.outside {
            "the nick would fall outside this linear molecule".to_string()
        } else {
            "this guide has no nick position".to_string()
        })
    })?;
    let forward = c.strand != Strand::Reverse;

    // 2. The edit, checked before anything is built from it.
    let insert: Vec<u8> = e.insert.bytes().map(|b| b.to_ascii_uppercase()).collect();
    if let Some(bad) = insert.iter().copied().find(|&b| !is_acgt(b)) {
        return Err(CrisprError::Invalid(format!(
            "the sequence to write in contains '{}', which isn't a DNA base: a template is \
             copied base for base, so an ambiguity code can't be ordered",
            bad as char
        )));
    }
    let Some(kind) = EditKind::of(e.replace, insert.len()) else {
        return Err(CrisprError::Invalid(
            "the edit replaces nothing with nothing: say what to write in, how many bases to \
             remove, or both"
                .to_string(),
        ));
    };
    if e.replace > MAX_EDIT || insert.len() > MAX_EDIT {
        return Err(CrisprError::Invalid(format!(
            "one pegRNA writes a short edit: {MAX_EDIT} bases at most, not {}",
            e.replace.max(insert.len())
        )));
    }
    if e.at >= len {
        return Err(CrisprError::Invalid(format!(
            "the edit starts at {} but the molecule is {len} bases",
            e.at + 1
        )));
    }
    if e.replace >= len {
        return Err(CrisprError::Invalid(
            "the edit would replace the whole molecule".to_string(),
        ));
    }
    let end = e.at.checked_add(e.replace).ok_or_else(|| {
        CrisprError::Invalid("the edit's end is past any real coordinate".to_string())
    })?;
    if !circular && end > len {
        return Err(CrisprError::Invalid(format!(
            "the edit runs to {end} but this linear molecule is {len} bases"
        )));
    }
    let edit_range = Range::new(e.at, if circular { end % len } else { end });

    // 3. Where the edit sits along the edited strand, counted from the nick. The polymerase
    //    writes away from the nick and only that way, so a negative offset is a design that
    //    cannot work however the template is written.
    let len64 = i64::try_from(len).map_err(|_| too_big())?;
    let nick64 = i64::try_from(nick).map_err(|_| too_big())?;
    let raw = if forward {
        i64::try_from(e.at).map_err(|_| too_big())? - nick64
    } else {
        nick64 - i64::try_from(end).map_err(|_| too_big())?
    };
    let signed = if circular { raw.rem_euclid(len64) } else { raw };
    if signed < 0 {
        return Err(CrisprError::Invalid(format!(
            "the edit sits {} bases on the far side of the nick, and the polymerase writes only \
             away from it: choose a guide whose nick falls before the edit on the {} strand",
            -signed,
            if forward { "top" } else { "bottom" }
        )));
    }
    let nick_to_edit = usize::try_from(signed).map_err(|_| too_big())?;

    // 4. The template, the primer and the flap.
    if o.pbs < MIN_PBS || o.pbs > MAX_PBS {
        return Err(CrisprError::Invalid(format!(
            "a primer binding site of {} bases is outside the {MIN_PBS}-{MAX_PBS} this designs \
             for; {DEFAULT_PBS} is the usual starting point",
            o.pbs
        )));
    }
    if o.homology > MAX_HOMOLOGY {
        return Err(CrisprError::Invalid(format!(
            "{} bases of homology beyond the edit is more than the {MAX_HOMOLOGY} this designs \
             for",
            o.homology
        )));
    }
    let rtt_len = nick_to_edit
        .checked_add(insert.len())
        .and_then(|x| x.checked_add(o.homology))
        .ok_or_else(too_big)?;
    if rtt_len > MAX_RTT {
        return Err(CrisprError::Invalid(format!(
            "the edit is {nick_to_edit} bases past the nick, so the template would be {rtt_len} \
             bases, past the {MAX_RTT} one pegRNA carries: choose a guide that nicks closer to \
             the edit"
        )));
    }
    if rtt_len == 0 {
        return Err(CrisprError::Invalid(
            "the template would be empty: ask for some homology beyond the edit".to_string(),
        ));
    }

    let base = |k: i64| -> Result<u8, CrisprError> {
        ps_base(m, nick, forward, k, len, circular).ok_or_else(|| {
            CrisprError::Invalid(format!(
                "the pegRNA would reach past the end of this linear molecule, {} bases from the \
                 nick",
                k.abs()
            ))
        })
    };

    // The flap the polymerase writes, 5'→3' along the edited strand: unchanged bases up to the
    // edit, the edit itself, then homology beyond it.
    let oriented = if forward {
        insert.clone()
    } else {
        revcomp(&insert)
    };
    let mut flap = Vec::with_capacity(rtt_len);
    for k in 0..nick_to_edit {
        flap.push(base(i64::try_from(k).map_err(|_| too_big())?)?);
    }
    flap.extend_from_slice(&oriented);
    let beyond = nick_to_edit
        .checked_add(e.replace)
        .ok_or_else(too_big)
        .and_then(|x| i64::try_from(x).map_err(|_| too_big()))?;
    for k in 0..i64::try_from(o.homology).map_err(|_| too_big())? {
        flap.push(base(beyond.checked_add(k).ok_or_else(too_big)?)?);
    }

    // The primer: the genomic bases the nick frees, and the pegRNA end that pairs with them.
    let mut primer_site = Vec::with_capacity(o.pbs);
    let pbs64 = i64::try_from(o.pbs).map_err(|_| too_big())?;
    for k in -pbs64..0 {
        primer_site.push(base(k)?);
    }
    let pbs_seq = revcomp(&primer_site);
    let rtt = revcomp(&flap);
    let mut extension = rtt.clone();
    extension.extend_from_slice(&pbs_seq);

    let pbs_gc_percent = gc_fraction(&primer_site).unwrap_or(0.0) * 100.0;
    let peg = PegRna {
        spacer: c.spacer.clone(),
        rtt: text(&rtt),
        pbs: text(&pbs_seq),
        extension: text(&extension),
        pbs_gc_percent,
        pbs_tm: tm(&primer_site, &o.conditions),
    };

    // 5. The product, and what it tells us.
    let replaced = residues(m, edit_range);
    let product = apply_edit(m, edit_range, &insert)?;
    let recut = super::still_a_target(&product, n, &c.spacer)?;
    let nicking_guides = if o.pe3 {
        nick_guides(m, &product, n, c, nick, forward, e, &insert)?
    } else {
        Vec::new()
    };

    // 6. What the designer should know.
    let mut warnings = Vec::new();
    if !(PBS_GC.0..=PBS_GC.1).contains(&pbs_gc_percent) {
        warnings.push(format!(
            "the primer binding site pairs with a stretch that is {pbs_gc_percent:.0}% GC, \
             outside the {:.0}-{:.0}% that works most reliably: try other lengths around {} \
             (Anzalone 2019)",
            PBS_GC.0, PBS_GC.1, o.pbs
        ));
    }
    if rtt.first().is_some_and(|&b| b == b'C') {
        warnings.push(
            "the 3' extension starts with C, which tends to edit less well: a template whose 5' \
             end is another base, usually one more or one fewer base of homology, is worth \
             trying first"
                .to_string(),
        );
    }
    if !recut.is_empty() {
        warnings.push(format!(
            "the product still carries this spacer and its PAM at {} place{}, so the editor can \
             nick it again: a silent change in the PAM or the seed stops that",
            recut.len(),
            if recut.len() == 1 { "" } else { "s" }
        ));
    }
    if o.homology == 0 {
        warnings.push(
            "the template carries no homology beyond the edit, so the new flap ends at the edit \
             and has nothing to anneal back to"
                .to_string(),
        );
    }

    notes.push(format!(
        "the template is {} bases and the primer binding site {}; 10-16 and about 13 are the \
         usual starting points, and both are worth varying (Anzalone A. V. et al. (2019) Nature \
         576:149-157)",
        rtt.len(),
        o.pbs
    ));
    if o.pe3 {
        notes.push(format!(
            "a PE3 second nick {PE3_MIN}-{PE3_MAX} bases downstream raises editing and lowers \
             indels; that window is from the prime editing patent literature rather than \
             Anzalone 2019 itself, and the best position is locus-dependent and has to be tested"
        ));
    }
    notes.push(
        "the scaffold between the spacer and this extension is not supplied: use the one your \
         vector or supplier specifies"
            .to_string(),
    );
    notes.push(
        "this is the intended product, not an efficiency prediction: flap equilibration, \
         mismatch repair, indel by-products and pegRNA structure are not modelled"
            .to_string(),
    );

    Ok(Report {
        guide: guide.to_string(),
        nuclease: n.name.clone(),
        strand: c.strand,
        nick,
        peg,
        kind,
        edit: edit_range,
        replaced,
        inserted: text(&insert),
        nick_to_edit,
        homology: o.homology,
        flap: text(&flap),
        in_features: overlapping(m, edit_range)
            .into_iter()
            .map(str::to_string)
            .collect(),
        recut,
        nicking_guides,
        warnings,
        notes,
    })
}

/// The construct a prime edit leaves, with every feature carried across.
pub fn apply(m: &Molecule, r: &Report) -> Result<Molecule, CrisprError> {
    let insert: Vec<u8> = r.inserted.bytes().map(|b| b.to_ascii_uppercase()).collect();
    apply_edit(m, r.edit, &insert)
}

/// One line saying what the edit does, for a status bar or a history entry.
pub fn describe(r: &Report) -> String {
    let at = r.edit.start + 1;
    let what = match r.kind {
        EditKind::Substitution if r.replaced.len() == 1 => {
            format!("{}{at}{}", r.replaced, r.inserted)
        }
        EditKind::Substitution => format!("{} at {at} becomes {}", r.replaced, r.inserted),
        EditKind::Insertion => format!("{} written in at {at}", r.inserted),
        EditKind::Deletion => format!("{} bases removed at {at}", r.replaced.len()),
        EditKind::Replacement => {
            format!("{} bases at {at} become {}", r.replaced.len(), r.inserted)
        }
    };
    format!(
        "prime edit with {}: {what} (template {} bases, primer binding site {})",
        r.guide,
        r.peg.rtt.len(),
        r.peg.pbs.len()
    )
}

/// Carry an edit into a copy of the molecule.
fn apply_edit(m: &Molecule, edit: Range, insert: &[u8]) -> Result<Molecule, CrisprError> {
    let mut out = m.clone();
    out.replace(edit, insert)?;
    Ok(out)
}

/// Second-nick guides: PE3 on the starting construct, PE3b on the product.
#[allow(clippy::too_many_arguments)]
fn nick_guides(
    m: &Molecule,
    product: &Molecule,
    n: &Nuclease,
    peg: &Candidate,
    nick: usize,
    forward: bool,
    e: &Edit,
    insert: &[u8],
) -> Result<Vec<NickGuide>, CrisprError> {
    let len = m.len();
    let circular = m.topology() == Topology::Circular;
    let want = if peg.strand == Strand::Reverse {
        Strand::Forward
    } else {
        Strand::Reverse
    };
    let mut out = Vec::new();

    // PE3: on the starting construct, the other strand, 40-90 bases downstream of the nick.
    let o = super::guide::Options {
        count: super::guide::MAX_COUNT,
        u6: false,
        ..super::guide::Options::default()
    };
    if let Some(window) = nick_window(nick, forward, PE3_MIN, PE3_MAX, len, circular) {
        let found = super::guide::candidates(
            m,
            n,
            &super::guide::Options {
                target: Some(window),
                ..o.clone()
            },
        )?;
        for c in &found.candidates {
            if c.strand != want {
                continue;
            }
            let Some(at) = c.cut.top.or(c.cut.bottom) else {
                continue;
            };
            let Some(d) = offset_from(nick, forward, at, len, circular, false) else {
                continue;
            };
            if !i64::try_from(PE3_MIN)
                .ok()
                .zip(i64::try_from(PE3_MAX).ok())
                .is_some_and(|(lo, hi)| (lo..=hi).contains(&d))
            {
                continue;
            }
            out.push(NickGuide {
                spacer: c.spacer.clone(),
                pam: c.pam.clone(),
                protospacer: c.protospacer,
                strand: c.strand,
                nick: at,
                offset: d,
                pe3b: false,
                score: c.score,
            });
        }
    }

    // PE3b: on the product, over the edited stretch, keeping only spacers the starting
    // construct doesn't carry — those cannot nick until the edit is in.
    let plen = product.len();
    let pcircular = product.topology() == Topology::Circular;
    let delta = i64::try_from(insert.len())
        .ok()
        .zip(i64::try_from(e.replace).ok())
        .map(|(a, b)| a - b)
        .unwrap_or(0);
    // The nick's own coordinate moves only when the edit lies before it, which is the case
    // for a guide on the bottom strand.
    let pnick = if forward {
        i64::try_from(nick).ok()
    } else {
        i64::try_from(nick).ok().and_then(|x| x.checked_add(delta))
    }
    .and_then(|x| usize::try_from(x).ok());
    // The edited bases in the product: from where the edit starts, as long as what went in.
    let edited = Range::new(
        e.at,
        if pcircular {
            (e.at + insert.len()) % plen.max(1)
        } else {
            e.at + insert.len()
        },
    );
    // A guide whose protospacer covers the edit can nick well outside it, so the window the
    // cut may fall in reaches a whole protospacer and PAM either side.
    let reach = n.max_spacer + n.pam.len() + 8;
    if let (Some(pnick), false) = (pnick, insert.is_empty() || plen == 0) {
        let found = super::guide::candidates(
            product,
            n,
            &super::guide::Options {
                target: around(edited, reach, plen, pcircular),
                ..o
            },
        )?;
        for c in &found.candidates {
            if c.strand != want {
                continue;
            }
            // It must read the edit: a spacer that avoids the new bases matches the starting
            // construct too, and is a plain PE3 guide at best.
            if !covers(c.protospacer, edited, plen) {
                continue;
            }
            if occurs(m, &c.spacer) {
                continue;
            }
            let Some(at) = c.cut.top.or(c.cut.bottom) else {
                continue;
            };
            let Some(d) = offset_from(pnick, forward, at, plen, pcircular, true) else {
                continue;
            };
            out.push(NickGuide {
                spacer: c.spacer.clone(),
                pam: c.pam.clone(),
                protospacer: c.protospacer,
                strand: c.strand,
                nick: at,
                offset: d,
                pe3b: true,
                score: c.score,
            });
        }
    }
    // PE3b first — it makes fewer unwanted double nicks — then nearest, then best.
    out.sort_by(|a, b| {
        b.pe3b
            .cmp(&a.pe3b)
            .then(a.offset.abs().cmp(&b.offset.abs()))
            .then(b.score.total_cmp(&a.score))
    });
    out.truncate(MAX_PE3);
    Ok(out)
}

/// Whether `spacer` occurs on either strand of `m`.
fn occurs(m: &Molecule, spacer: &str) -> bool {
    let needle: Vec<u8> = spacer.bytes().map(|b| b.to_ascii_uppercase()).collect();
    if needle.is_empty() {
        return false;
    }
    let mut hay: Vec<u8> = m
        .seq()
        .as_bytes()
        .iter()
        .map(u8::to_ascii_uppercase)
        .collect();
    if m.topology() == Topology::Circular && hay.len() >= needle.len() {
        let head: Vec<u8> = hay.iter().take(needle.len() - 1).copied().collect();
        hay.extend_from_slice(&head);
    }
    let rc = revcomp(&needle);
    hay.windows(needle.len())
        .any(|w| w == needle.as_slice() || w == rc.as_slice())
}

/// Whether `outer` covers every residue of `inner`.
fn covers(outer: Range, inner: Range, len: usize) -> bool {
    let (a, b) = inner.segments(len);
    let mut any = false;
    for p in a.chain(b.into_iter().flatten()) {
        any = true;
        if !outer.contains(p, len) {
            return false;
        }
    }
    any
}

/// `r` grown by `pad` residues either side, or the whole molecule when that is all of it.
fn around(r: Range, pad: usize, len: usize, circular: bool) -> Option<Range> {
    if len == 0 {
        return None;
    }
    if r.len_on(len).saturating_add(pad.saturating_mul(2)) >= len {
        return None;
    }
    let start = if circular {
        (r.start + len - pad % len) % len
    } else {
        r.start.saturating_sub(pad)
    };
    let end = if circular {
        (r.end + pad) % len
    } else {
        r.end.saturating_add(pad).min(len)
    };
    Some(Range::new(start, end))
}

/// The stretch of top-strand coordinates in which a second nick lies `first..=last` bases
/// downstream of `nick` along the edited strand.
fn nick_window(
    nick: usize,
    forward: bool,
    first: usize,
    last: usize,
    len: usize,
    circular: bool,
) -> Option<Range> {
    let a = ps_index(nick, forward, i64::try_from(first).ok()?, len, circular)?;
    let b = ps_index(nick, forward, i64::try_from(last).ok()?, len, circular)?;
    Some(if forward {
        Range::new(a, (b + 1) % len.max(1))
    } else {
        Range::new(b, (a + 1) % len.max(1))
    })
}

/// How far `at` lies from `nick` along the edited strand: positive downstream, negative
/// upstream.
///
/// On a circle every position is both downstream and upstream, so which number to quote is a
/// choice. `shortest` takes whichever way round is shorter, which is what a reader wants of a
/// nick beside the edit; without it the distance is measured downstream however far that goes,
/// which is what the PE3 window is defined in terms of.
fn offset_from(
    nick: usize,
    forward: bool,
    at: usize,
    len: usize,
    circular: bool,
    shortest: bool,
) -> Option<i64> {
    let nick = i64::try_from(nick).ok()?;
    let at = i64::try_from(at).ok()?;
    let raw = if forward { at - nick } else { nick - at };
    if !circular {
        return Some(raw);
    }
    let l = i64::try_from(len).ok()?;
    let wrapped = raw.rem_euclid(l);
    Some(if shortest && wrapped * 2 > l {
        wrapped - l
    } else {
        wrapped
    })
}

/// Where protospacer-strand offset `k` sits in top-strand coordinates.
///
/// `k == -1` is the base carrying the free 3'-OH the nick leaves, which the primer binding
/// site pairs with; `k == 0` is the first base the polymerase writes over.
fn ps_index(nick: usize, forward: bool, k: i64, len: usize, circular: bool) -> Option<usize> {
    if len == 0 {
        return None;
    }
    let nick = i64::try_from(nick).ok()?;
    let raw = if forward {
        nick.checked_add(k)?
    } else {
        nick.checked_sub(1)?.checked_sub(k)?
    };
    let l = i64::try_from(len).ok()?;
    if circular {
        usize::try_from(raw.rem_euclid(l)).ok()
    } else if (0..l).contains(&raw) {
        usize::try_from(raw).ok()
    } else {
        None
    }
}

/// The base at protospacer-strand offset `k`, read on that strand.
fn ps_base(
    m: &Molecule,
    nick: usize,
    forward: bool,
    k: i64,
    len: usize,
    circular: bool,
) -> Option<u8> {
    let i = ps_index(nick, forward, k, len, circular)?;
    let b = m.seq().as_bytes().get(i)?.to_ascii_uppercase();
    Some(if forward { b } else { *revcomp(&[b]).first()? })
}

/// The residues of `r`, 5'→3' on the top strand.
fn residues(m: &Molecule, r: Range) -> String {
    let len = m.len();
    let bytes = m.seq().as_bytes();
    let (a, b) = r.segments(len);
    a.chain(b.into_iter().flatten())
        .filter_map(|p| bytes.get(p).map(|c| c.to_ascii_uppercase() as char))
        .collect()
}

fn text(s: &[u8]) -> String {
    s.iter().map(|&b| b as char).collect()
}

fn too_big() -> CrisprError {
    CrisprError::Invalid("the coordinates are past any real position".to_string())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::crispr::guide::{self, Candidate};
    use crate::crispr::nuclease::lookup;
    use snappiesnap_doc::{Alphabet, Seq};

    /// A 120-base construct worked out by hand.
    ///
    /// - a forward protospacer at 10-29 with an `AGG` PAM at 30-32, so SpCas9-H840A nicks the
    ///   top strand between 26 and 27;
    /// - `CCA` at 17-19, a PAM on the bottom strand, with a reverse protospacer at 20-39 that
    ///   covers position 31 — the makings of a PE3b guide once 31 is edited;
    /// - `CCA` at 71-73 with a reverse protospacer at 74-93, nicking the bottom strand at 77,
    ///   50 bases downstream of the pegRNA's nick: a PE3 guide.
    const SEQ: &str = "ACGTACGTACGTCAGTACCACGGTTACCTGAGGGCTAAGACAATTACATAACATACACGTC\
                       AGCACGAACTCCATGTTGCAGTGTGAATCGCTTAAGTTAAGTAAGTGTGATGCATACGC";
    const SPACER: &str = "GTCAGTACCACGGTTACCTG";

    fn mol(s: &str, topology: Topology) -> Molecule {
        Molecule::new("m", Seq::new(Alphabet::Dna, s).unwrap(), topology).unwrap()
    }

    fn nickase() -> &'static Nuclease {
        lookup("SpCas9-H840A").unwrap()
    }

    /// The candidate whose spacer is `spacer`, found on `m` with `n`.
    fn guide_for(m: &Molecule, n: &Nuclease, spacer: &str) -> Candidate {
        let o = guide::Options {
            spacer_len: Some(spacer.len()),
            count: guide::MAX_COUNT,
            u6: false,
            ..guide::Options::default()
        };
        guide::candidates(m, n, &o)
            .unwrap()
            .candidates
            .into_iter()
            .find(|c| c.spacer.eq_ignore_ascii_case(spacer))
            .unwrap_or_else(|| panic!("no candidate with spacer {spacer}"))
    }

    fn opts(pbs: usize, homology: usize) -> Options {
        Options {
            pbs,
            homology,
            pe3: false,
            ..Options::default()
        }
    }

    /// The worked example: replace the second base of the PAM, G31T.
    ///
    /// Every number here was derived by hand from [`SEQ`]: the nick at 27, the edit 4 bases
    /// past it, a 13-base primer binding site pairing with 14-26 and 13 bases of homology
    /// beyond the edit.
    #[test]
    fn the_pegrna_for_a_one_base_substitution() {
        let m = mol(SEQ, Topology::Linear);
        let n = nickase();
        let c = guide_for(&m, n, SPACER);
        assert_eq!(c.strand, Strand::Forward);
        let e = Edit {
            at: 30,
            replace: 1,
            insert: "T".to_string(),
        };
        // 30 is the PAM's N; the G at 31 is the base we mean.
        let e = Edit { at: 31, ..e };
        let r = design(&m, &c, "grPAM", n, &e, &opts(13, 13)).unwrap();

        assert_eq!(r.nick, 27);
        assert_eq!(r.nick_to_edit, 4);
        assert_eq!(r.kind, EditKind::Substitution);
        assert_eq!(r.replaced, "G");
        assert_eq!(r.inserted, "T");
        // The new flap: four unchanged bases, the edit, then thirteen of homology.
        assert_eq!(r.flap, "CTGATGGCTAAGACAATT");
        assert_eq!(r.peg.rtt, "AATTGTCTTAGCCATCAG");
        assert_eq!(r.peg.pbs, "GTAACCGTGGTAC");
        assert_eq!(r.peg.extension, "AATTGTCTTAGCCATCAGGTAACCGTGGTAC");
        assert_eq!(r.peg.spacer, SPACER);
        // The template is the flap's reverse complement, and the extension is the two joined.
        assert_eq!(r.peg.rtt, super::text(&revcomp(r.flap.as_bytes())));
        assert_eq!(r.peg.extension, format!("{}{}", r.peg.rtt, r.peg.pbs));
        assert!((r.peg.pbs_gc_percent - 53.846).abs() < 0.01, "{:?}", r.peg);

        // The product carries the flap from the nick onwards, and the PAM is gone, so the
        // editor cannot come back to it.
        let p = apply(&m, &r).unwrap();
        assert_eq!(p.len(), m.len());
        let s: String = p.seq().as_bytes().iter().map(|&b| b as char).collect();
        assert!(s.starts_with(&SEQ[..31]), "{s}");
        assert_eq!(s.get(27..45), Some("CTGATGGCTAAGACAATT"));
        assert!(r.recut.is_empty(), "{:?}", r.recut);
        assert!(r.warnings.is_empty(), "{:?}", r.warnings);
    }

    /// The pegRNA is a property of the strand it primes on, not of which strand we chose to
    /// call the top one: designing the same edit on the reverse complement of the construct
    /// gives the identical pegRNA and the reverse complement of the same product.
    #[test]
    fn a_guide_on_the_other_strand_gives_the_same_pegrna() {
        let m = mol(SEQ, Topology::Linear);
        let n = nickase();
        let fwd = design(
            &m,
            &guide_for(&m, n, SPACER),
            "g",
            n,
            &Edit {
                at: 31,
                replace: 1,
                insert: "T".to_string(),
            },
            &opts(13, 13),
        )
        .unwrap();

        let mut flipped = m.clone();
        flipped.reverse_complement().unwrap();
        let c = guide_for(&flipped, n, SPACER);
        assert_eq!(c.strand, Strand::Reverse);
        // Position 31 of the original is 120 - 1 - 31 = 88 of the flipped one, and G becomes C.
        let rev = design(
            &flipped,
            &c,
            "g",
            n,
            &Edit {
                at: 88,
                replace: 1,
                insert: "A".to_string(),
            },
            &opts(13, 13),
        )
        .unwrap();

        assert_eq!(rev.peg, fwd.peg, "the pegRNA doesn't depend on the drawing");
        assert_eq!(rev.flap, fwd.flap);
        assert_eq!(rev.nick_to_edit, fwd.nick_to_edit);
        assert_eq!(rev.strand, Strand::Reverse);

        let mut a = apply(&m, &fwd).unwrap();
        a.reverse_complement().unwrap();
        let b = apply(&flipped, &rev).unwrap();
        assert_eq!(a.seq().as_bytes(), b.seq().as_bytes());
    }

    /// An insertion writes bases and removes none; a deletion the other way round. Both are
    /// the same template with a different middle.
    #[test]
    fn insertions_and_deletions_are_the_same_shape() {
        let m = mol(SEQ, Topology::Linear);
        let n = nickase();
        let c = guide_for(&m, n, SPACER);

        let ins = design(
            &m,
            &c,
            "g",
            n,
            &Edit {
                at: 31,
                replace: 0,
                insert: "GATC".to_string(),
            },
            &opts(13, 10),
        )
        .unwrap();
        assert_eq!(ins.kind, EditKind::Insertion);
        assert_eq!(ins.replaced, "");
        // Four unchanged bases, the four written in, then ten of homology from 31 on.
        assert_eq!(ins.flap, "CTGAGATCGGGCTAAGACAATT".get(..18).unwrap());
        assert_eq!(ins.flap.len(), 4 + 4 + 10);
        let p = apply(&m, &ins).unwrap();
        assert_eq!(p.len(), m.len() + 4);
        let s: String = p.seq().as_bytes().iter().map(|&b| b as char).collect();
        assert_eq!(s.get(27..45), Some(ins.flap.as_str()));

        let del = design(
            &m,
            &c,
            "g",
            n,
            &Edit {
                at: 31,
                replace: 3,
                insert: String::new(),
            },
            &opts(13, 10),
        )
        .unwrap();
        assert_eq!(del.kind, EditKind::Deletion);
        assert_eq!(del.replaced, "GGG");
        assert_eq!(del.flap.len(), 4 + 10);
        let p = apply(&m, &del).unwrap();
        assert_eq!(p.len(), m.len() - 3);
        let s: String = p.seq().as_bytes().iter().map(|&b| b as char).collect();
        assert_eq!(s.get(27..41), Some(del.flap.as_str()));
    }

    /// The polymerase writes away from the nick and only that way, so an edit behind it is an
    /// error naming the problem, not a template that quietly writes the wrong thing.
    #[test]
    fn an_edit_behind_the_nick_is_refused() {
        let m = mol(SEQ, Topology::Linear);
        let n = nickase();
        let c = guide_for(&m, n, SPACER);
        let err = design(
            &m,
            &c,
            "g",
            n,
            &Edit {
                at: 20,
                replace: 1,
                insert: "A".to_string(),
            },
            &opts(13, 13),
        )
        .unwrap_err();
        assert!(format!("{err}").contains("far side of the nick"), "{err}");
    }

    /// A nickase that cuts the *other* strand frees no 3' end to prime on, and neither does a
    /// nuclease that cuts both or none. Each says which one prime editing uses.
    #[test]
    fn only_a_protospacer_strand_nick_can_prime() {
        let m = mol(SEQ, Topology::Linear);
        let e = Edit {
            at: 31,
            replace: 1,
            insert: "T".to_string(),
        };
        for (name, want) in [
            ("SpCas9-D10A", "target strand"),
            ("dSpCas9", "single-strand nick"),
            ("AsCas12a", "single-strand nick"),
        ] {
            let n = lookup(name).unwrap();
            let c = guide_for(&m, nickase(), SPACER);
            let err = design(&m, &c, "g", n, &e, &opts(13, 13)).unwrap_err();
            assert!(format!("{err}").contains(want), "{name}: {err}");
        }
        // A blunt cutter is accepted: the prime editor is its nickase, cutting in the same
        // place. The report says so rather than pretending the break is double-stranded.
        let n = lookup("SpCas9").unwrap();
        let c = guide_for(&m, n, SPACER);
        let r = design(&m, &c, "g", n, &e, &opts(13, 13)).unwrap();
        assert_eq!(r.nick, 27);
        assert!(r.notes.iter().any(|x| x.contains("H840A")), "{:?}", r.notes);
    }

    /// The same design across the origin of a circular molecule: the nick is at the very end,
    /// the edit just past 0, and the pegRNA comes out identical to the linear case.
    #[test]
    fn the_design_wraps_the_origin() {
        // Rotate the construct left by 28, so the nick at 27 lands at 44 of 120 - 28 = ...
        // in other words the original position i sits at (i + 120 - 28) % 120.
        let rotated: String = SEQ
            .chars()
            .cycle()
            .skip(28)
            .take(SEQ.len())
            .collect::<String>();
        let m = mol(&rotated, Topology::Circular);
        let n = nickase();
        let c = guide_for(&m, n, SPACER);
        // 27 -> 119 (the last boundary), 31 -> 3.
        let r = design(
            &m,
            &c,
            "g",
            n,
            &Edit {
                at: 3,
                replace: 1,
                insert: "T".to_string(),
            },
            &opts(13, 13),
        )
        .unwrap();
        assert_eq!(r.nick, 119);
        assert_eq!(r.nick_to_edit, 4);
        assert_eq!(r.flap, "CTGATGGCTAAGACAATT");
        assert_eq!(r.peg.extension, "AATTGTCTTAGCCATCAGGTAACCGTGGTAC");
        let p = apply(&m, &r).unwrap();
        assert_eq!(p.len(), m.len());
    }

    /// A template that would run off the end of a linear molecule is an error, not a short
    /// one: a pegRNA that primes on bases which aren't there would never work at the bench.
    #[test]
    fn a_template_past_the_end_of_a_linear_molecule_is_refused() {
        let m = mol(SEQ.get(..40).unwrap(), Topology::Linear);
        let n = nickase();
        let c = guide_for(&m, n, SPACER);
        let err = design(
            &m,
            &c,
            "g",
            n,
            &Edit {
                at: 31,
                replace: 1,
                insert: "T".to_string(),
            },
            &opts(13, 13),
        )
        .unwrap_err();
        assert!(format!("{err}").contains("past the end"), "{err}");
        // The same molecule as a circle has the bases, because it wraps.
        let m = mol(SEQ.get(..40).unwrap(), Topology::Circular);
        let c = guide_for(&m, n, SPACER);
        design(
            &m,
            &c,
            "g",
            n,
            &Edit {
                at: 31,
                replace: 1,
                insert: "T".to_string(),
            },
            &opts(13, 13),
        )
        .unwrap();
    }

    /// PE3: a second nick on the other strand, 40-90 bases downstream. [`SEQ`] has exactly one
    /// such site, at 77, which is 50 past the pegRNA's nick.
    #[test]
    fn the_pe3_nick_is_found_at_the_right_distance() {
        let m = mol(SEQ, Topology::Linear);
        let n = nickase();
        let c = guide_for(&m, n, SPACER);
        let r = design(
            &m,
            &c,
            "g",
            n,
            &Edit {
                at: 31,
                replace: 1,
                insert: "T".to_string(),
            },
            &Options {
                pbs: 13,
                homology: 13,
                pe3: true,
                ..Options::default()
            },
        )
        .unwrap();
        let pe3: Vec<&NickGuide> = r.nicking_guides.iter().filter(|g| !g.pe3b).collect();
        assert_eq!(pe3.len(), 1, "{:?}", r.nicking_guides);
        let g = pe3.first().unwrap();
        assert_eq!(g.offset, 50);
        assert_eq!(g.nick, 77);
        assert_eq!(g.strand, Strand::Reverse, "it nicks the unedited strand");
        assert_eq!(g.spacer, "AAGCGATTCACACTGCAACA");

        // PE3b: a guide whose spacer only exists once the edit is in. Both of [`SEQ`]'s
        // bottom-strand PAMs at 17-19 and 26-28 give one, and neither spacer is in the
        // starting construct.
        let pe3b: Vec<&NickGuide> = r.nicking_guides.iter().filter(|g| g.pe3b).collect();
        assert!(!pe3b.is_empty(), "{:?}", r.nicking_guides);
        assert!(
            pe3b.iter().any(|g| g.spacer == "TCTTAGCCATCAGGTAACCG"),
            "{pe3b:?}"
        );
        for g in &pe3b {
            assert_eq!(g.strand, Strand::Reverse);
            assert!(
                !super::occurs(&m, &g.spacer),
                "{} is already in the construct, so it would nick before the edit",
                g.spacer
            );
        }
        // PE3b first: it makes the second nick only after the edit is installed.
        assert!(r.nicking_guides.first().is_some_and(|g| g.pe3b));
    }

    /// An edit that leaves the target intact is nicked again, and the design says so.
    #[test]
    fn a_product_that_is_still_a_target_is_flagged() {
        let m = mol(SEQ, Topology::Linear);
        let n = nickase();
        let c = guide_for(&m, n, SPACER);
        // 44 is well past the protospacer and the PAM, so both survive the edit.
        let r = design(
            &m,
            &c,
            "g",
            n,
            &Edit {
                at: 44,
                replace: 1,
                insert: "G".to_string(),
            },
            &opts(13, 13),
        )
        .unwrap();
        assert_eq!(r.recut, vec![Range::new(10, 30)]);
        assert!(
            r.warnings.iter().any(|w| w.contains("nick it again")),
            "{:?}",
            r.warnings
        );
    }

    /// The two design rules that come out of the paper: a primer binding site outside 40-60%
    /// GC, and a 3' extension whose first base is C.
    #[test]
    fn the_design_rules_are_reported_as_warnings() {
        let m = mol(SEQ, Topology::Linear);
        let n = nickase();
        let c = guide_for(&m, n, SPACER);
        let e = Edit {
            at: 31,
            replace: 1,
            insert: "T".to_string(),
        };
        // SEQ's priming region is 50-57% GC whatever length is taken, so this needs its own
        // construct: a spacer whose last thirteen bases before the nick carry no G or C.
        let at_rich = format!(
            "{}GCGCATATTAAATTATAGGG{}{}",
            "ACGTACGTAC", "TGG", "ACGTTGCATGCATTGCAATGCA"
        );
        let poor = mol(&at_rich, Topology::Linear);
        let pc = guide_for(&poor, n, "GCGCATATTAAATTATAGGG");
        let r = design(
            &poor,
            &pc,
            "g",
            n,
            &Edit {
                at: 31,
                replace: 1,
                insert: "A".to_string(),
            },
            &opts(13, 13),
        )
        .unwrap();
        assert!(r.peg.pbs_gc_percent < PBS_GC.0, "{:?}", r.peg);
        assert!(
            r.warnings.iter().any(|w| w.contains("% GC")),
            "{:?}",
            r.warnings
        );

        // Homology lengths change the template's 5' base; one of them makes it C.
        let c_start = (1..=20)
            .filter_map(|h| design(&m, &c, "g", n, &e, &opts(13, h)).ok())
            .find(|r| r.peg.rtt.starts_with('C'));
        let r = c_start.expect("some homology length starts the extension with C");
        assert!(
            r.warnings.iter().any(|w| w.contains("starts with C")),
            "{:?}",
            r.warnings
        );
    }

    /// Nothing to do, nothing that isn't DNA, and nothing bigger than a pegRNA carries.
    #[test]
    fn the_edit_itself_is_checked() {
        let m = mol(SEQ, Topology::Linear);
        let n = nickase();
        let c = guide_for(&m, n, SPACER);
        let at = 31;
        let cases: [(Edit, &str); 4] = [
            (
                Edit {
                    at,
                    replace: 0,
                    insert: String::new(),
                },
                "nothing with nothing",
            ),
            (
                Edit {
                    at,
                    replace: 0,
                    insert: "ACGN".to_string(),
                },
                "isn't a DNA base",
            ),
            (
                Edit {
                    at,
                    replace: 0,
                    insert: "A".repeat(MAX_EDIT + 1),
                },
                "bases at most",
            ),
            (
                Edit {
                    at: 10_000,
                    replace: 1,
                    insert: "A".to_string(),
                },
                "but the molecule is",
            ),
        ];
        for (e, want) in cases {
            let err = design(&m, &c, "g", n, &e, &opts(13, 13)).unwrap_err();
            assert!(format!("{err}").contains(want), "{err}");
        }
        // A primer binding site outside the range this designs for.
        for p in [MIN_PBS - 1, MAX_PBS + 1] {
            let e = Edit {
                at,
                replace: 1,
                insert: "T".to_string(),
            };
            let err = design(&m, &c, "g", n, &e, &opts(p, 13)).unwrap_err();
            assert!(format!("{err}").contains("primer binding site"), "{err}");
        }
    }

    /// Hostile sizes: an empty molecule, one base, and coordinates at the end of the number
    /// line. None of them may panic.
    #[test]
    fn absurd_inputs_give_errors_not_panics() {
        let n = nickase();
        let m = mol(SEQ, Topology::Linear);
        let c = guide_for(&m, n, SPACER);
        for (s, t) in [
            ("", Topology::Linear),
            ("A", Topology::Linear),
            ("AC", Topology::Circular),
        ] {
            let tiny = Molecule::new("t", Seq::new(Alphabet::Dna, s).unwrap(), t).unwrap();
            for e in [
                Edit {
                    at: 0,
                    replace: 1,
                    insert: "A".to_string(),
                },
                Edit {
                    at: usize::MAX,
                    replace: usize::MAX,
                    insert: "A".to_string(),
                },
            ] {
                let _ = design(&tiny, &c, "g", n, &e, &opts(13, 13));
            }
        }
        for o in [
            opts(MIN_PBS, 0),
            opts(MAX_PBS, MAX_HOMOLOGY),
            Options {
                pbs: usize::MAX,
                homology: usize::MAX,
                pe3: true,
                ..Options::default()
            },
        ] {
            let e = Edit {
                at: 31,
                replace: 1,
                insert: "T".to_string(),
            };
            let _ = design(&m, &c, "g", n, &e, &o);
        }
    }
}
