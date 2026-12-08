//! The nucleases themselves: PAM, spacer length, cut geometry and guide chemistry, as data.
//!
//! A CRISPR nuclease is a table row, not a code path, so guide design, editing simulation and
//! off-target search work for every variant and a new one is a line of text (see [`parse`]).
//! This mirrors how restriction enzymes are held in [`crate::enzymes`].
//!
//! Terms, used consistently throughout:
//! - the **protospacer** is the stretch of DNA matching the guide's spacer; it lies on the
//!   **non-target strand**, the strand that carries the PAM;
//! - the **target strand** is complementary to the protospacer and is the strand the guide RNA
//!   base-pairs with;
//! - an offset is counted in bases from the **PAM-proximal end** of the protospacer, running
//!   away from the PAM (into the protospacer and, for some nucleases, past its far end). The
//!   same number therefore means the same thing whether the PAM is 3' (Cas9) or 5' (Cas12a),
//!   and whichever strand of the molecule the protospacer happens to lie on.
//!
//! Sources for the table are named on each row in [`builtin`]; they are published
//! specificities and cut positions, which are facts of nature.

use std::collections::BTreeMap;
use std::sync::OnceLock;

use serde::Serialize;
use snappiesnap_doc::{Range, Strand, Topology};

use crate::search::bases;

/// Longest PAM accepted, in bases.
pub const MAX_PAM: usize = 32;
/// Longest spacer accepted, in bases.
pub const MAX_SPACER: usize = 64;
/// Furthest a cut may be from the PAM-proximal end of the protospacer, in bases.
pub const MAX_OFFSET: i32 = 1_000;
/// Most nucleases read from one user table.
pub const MAX_NUCLEASES: usize = 1_000;

/// Why a nuclease definition could not be read.
#[derive(Debug, Clone, PartialEq, Eq, thiserror::Error)]
#[error("nuclease {name}: {reason}")]
pub struct NucleaseError {
    pub name: String,
    pub reason: String,
}

impl NucleaseError {
    fn new(name: &str, reason: impl Into<String>) -> NucleaseError {
        NucleaseError {
            name: name.to_string(),
            reason: reason.into(),
        }
    }
}

/// Which side of the protospacer the PAM sits on, read 5'→3' along the protospacer.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum PamSide {
    /// 3' of the protospacer (Cas9).
    ThreePrime,
    /// 5' of the protospacer (Cas12a).
    FivePrime,
}

/// Which strand a nickase cuts.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum NickedStrand {
    /// The protospacer (non-target) strand, the one carrying the PAM.
    Protospacer,
    /// The target strand, which the guide RNA pairs with.
    Target,
}

/// What the nuclease leaves behind. Offsets are in bases from the PAM-proximal end of the
/// protospacer, away from the PAM.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum CutGeometry {
    /// A blunt double-strand break: both strands cut at the same offset.
    Blunt { from_pam: i32 },
    /// A staggered double-strand break, leaving an overhang: the two strands are cut at
    /// different offsets.
    Staggered {
        /// Offset of the cut in the protospacer (non-target) strand.
        protospacer: i32,
        /// Offset of the cut in the target strand.
        target: i32,
    },
    /// A nickase: one strand only.
    Nick { strand: NickedStrand, from_pam: i32 },
    /// No break at all: a base editor, a prime editor or dCas9 binding only. The edit such a
    /// protein makes is modelled separately.
    None,
    /// Cleaves the **target RNA**, not DNA, and at no position we can predict: a type VI
    /// nuclease (Cas13). The DNA of the molecule is left untouched, so there is no break, no
    /// repair and no edited construct; what the guide does is knock the transcript down.
    ///
    /// Cas13 cuts within single-stranded regions of the bound transcript at residues its
    /// HEPN domains prefer, and no reference checked in development gives a cut position a
    /// design tool could state, so none is claimed.
    Rna,
}

/// How the guide is made and delivered, which decides what a user has to order.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Chemistry {
    /// One single guide RNA: spacer fused to a scaffold (Cas9, after Jinek 2012).
    SgRna,
    /// A crRNA annealed to a separate tracrRNA (two-part Cas9 systems).
    CrRnaTracr,
    /// A crRNA only, with the repeat-derived handle 5' of the spacer (Cas12a).
    CrRnaOnly,
    /// A crRNA only, with the direct repeat 5' of the spacer, for a type VI nuclease targeting
    /// RNA (Cas13). The repeat itself is not supplied: see [`builtin`].
    CrRnaType6,
}

/// The kind of overhang a break leaves, derived from the two cut positions.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum Overhang {
    Blunt,
    /// A 5' overhang of this many bases (Cas12a).
    FivePrime {
        bases: usize,
    },
    /// A 3' overhang of this many bases.
    ThreePrime {
        bases: usize,
    },
    /// A single-strand nick: no break.
    Nick,
    /// Nothing is cut.
    None,
}

/// Where a nuclease cuts a molecule, in top-strand coordinates: the number of residues before
/// the cut (`0..=len`, and `0..len` on a circular molecule), as in [`crate::enzymes::Site`].
///
/// `None` where that strand is not cut, or where the cut would fall outside a linear molecule.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
pub struct CutSite {
    pub top: Option<usize>,
    pub bottom: Option<usize>,
    pub overhang: Overhang,
    /// Set when a cut falls outside a linear molecule, so a caller can say why it is missing.
    pub outside: bool,
}

/// A CRISPR nuclease.
#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct Nuclease {
    pub name: String,
    /// PAM as upper-case IUPAC, 5'→3' on the protospacer strand.
    pub pam: String,
    pub pam_side: PamSide,
    /// Whether this nuclease requires a PAM at all.
    ///
    /// `false` for the type VI nucleases, which bind RNA and need no PAM: their `pam` is `N`,
    /// which constrains nothing, and a report prints "no PAM requirement" rather than that `N`.
    /// Reported protospacer-flanking-site preferences are **not** applied: see [`builtin`].
    pub pam_required: bool,
    /// Shortest usable spacer, in bases.
    pub min_spacer: usize,
    /// Longest usable spacer, in bases.
    pub max_spacer: usize,
    /// The length to design at unless the caller asks for another.
    pub default_spacer: usize,
    pub cut: CutGeometry,
    pub chemistry: Chemistry,
    /// Where the PAM, spacer length and cut position come from.
    pub reference: String,
    /// Anything a user should know before choosing it.
    pub notes: Vec<String>,
}

impl Nuclease {
    /// Whether `spacer` is a length this nuclease can use.
    pub fn accepts_spacer(&self, spacer: usize) -> bool {
        spacer >= self.min_spacer && spacer <= self.max_spacer
    }

    /// Whether this nuclease cuts RNA rather than DNA (a type VI nuclease, Cas13).
    ///
    /// Everything that edits a construct — [`CutSite`], repair, base and prime editing — is
    /// about DNA, and refuses one of these rather than returning a break that does not happen.
    pub fn targets_rna(&self) -> bool {
        matches!(self.cut, CutGeometry::Rna)
    }

    /// The PAM as a report should print it: the pattern, or that there is no requirement.
    pub fn pam_text(&self) -> String {
        if self.pam_required {
            self.pam.clone()
        } else {
            "no PAM requirement".to_string()
        }
    }

    /// Where this nuclease cuts, given a protospacer and the strand it lies on.
    ///
    /// `protospacer` is in top-strand coordinates and may wrap the origin of a circular
    /// molecule; `strand` says which strand carries the PAM.
    pub fn cut_site(
        &self,
        protospacer: Range,
        strand: Strand,
        len: usize,
        topology: Topology,
    ) -> CutSite {
        let none = CutSite {
            top: None,
            bottom: None,
            overhang: Overhang::None,
            outside: false,
        };
        if len == 0 {
            return none;
        }
        let reverse = strand == Strand::Reverse;
        // Direction, in top-strand coordinates, of "away from the PAM"; and the top-strand
        // coordinate of the PAM-proximal end of the protospacer.
        let forward_in_top = match (reverse, self.pam_side) {
            (false, PamSide::FivePrime) | (true, PamSide::ThreePrime) => true,
            (false, PamSide::ThreePrime) | (true, PamSide::FivePrime) => false,
        };
        let anchor = if forward_in_top {
            protospacer.start
        } else {
            protospacer.end
        };
        let mut outside = false;
        // The cut `offset` bases from the PAM-proximal end, in top-strand coordinates.
        let mut at = |offset: i32| -> Option<usize> {
            if offset.abs() > MAX_OFFSET {
                return None;
            }
            let step = if forward_in_top {
                i64::from(offset)
            } else {
                -i64::from(offset)
            };
            let raw = i64::try_from(anchor).ok()?.checked_add(step)?;
            let len64 = i64::try_from(len).ok()?;
            match topology {
                Topology::Circular => usize::try_from(raw.rem_euclid(len64)).ok(),
                Topology::Linear => {
                    if (0..=len64).contains(&raw) {
                        usize::try_from(raw).ok()
                    } else {
                        outside = true;
                        None
                    }
                }
            }
        };
        match self.cut {
            // A type VI nuclease cuts the transcript, not this molecule.
            CutGeometry::None | CutGeometry::Rna => none,
            CutGeometry::Blunt { from_pam } => {
                let cut = at(from_pam);
                CutSite {
                    top: cut,
                    bottom: cut,
                    overhang: Overhang::Blunt,
                    outside,
                }
            }
            CutGeometry::Nick {
                strand: s,
                from_pam,
            } => {
                let cut = at(from_pam);
                // The protospacer strand is the molecule's top strand unless the protospacer
                // lies on the bottom one.
                let on_top = match s {
                    NickedStrand::Protospacer => !reverse,
                    NickedStrand::Target => reverse,
                };
                CutSite {
                    top: if on_top { cut } else { None },
                    bottom: if on_top { None } else { cut },
                    overhang: Overhang::Nick,
                    outside,
                }
            }
            CutGeometry::Staggered {
                protospacer: proto,
                target,
            } => {
                // Which offset applies to which strand of the molecule.
                let (top_off, bottom_off) = if reverse {
                    (target, proto)
                } else {
                    (proto, target)
                };
                let top = at(top_off);
                let bottom = at(bottom_off);
                // The overhang follows from the order of the two cuts along the top strand,
                // which is the offsets' order when "away from the PAM" runs with the top
                // strand and their reverse when it runs against it. A top-strand cut before
                // the bottom-strand one leaves a 5' overhang, as for EcoRI (G^AATTC).
                let span = top_off.abs_diff(bottom_off) as usize;
                let top_first = if forward_in_top {
                    top_off < bottom_off
                } else {
                    top_off > bottom_off
                };
                let overhang = if span == 0 {
                    Overhang::Blunt
                } else if top_first {
                    Overhang::FivePrime { bases: span }
                } else {
                    Overhang::ThreePrime { bases: span }
                };
                CutSite {
                    top,
                    bottom,
                    overhang,
                    outside,
                }
            }
        }
    }
}

/// Build a nuclease, checking every field.
#[allow(clippy::too_many_arguments)]
fn make(
    name: &str,
    pam: &str,
    pam_side: PamSide,
    spacers: (usize, usize, usize),
    cut: CutGeometry,
    chemistry: Chemistry,
    reference: &str,
    notes: &[&str],
) -> Result<Nuclease, NucleaseError> {
    let pam = pam.trim().to_ascii_uppercase();
    if pam.is_empty() {
        return Err(NucleaseError::new(name, "the PAM is empty"));
    }
    if pam.len() > MAX_PAM {
        return Err(NucleaseError::new(
            name,
            format!("the PAM is longer than {MAX_PAM} bases"),
        ));
    }
    if let Some(bad) = pam.bytes().find(|&b| bases(b) == 0) {
        return Err(NucleaseError::new(
            name,
            format!("'{}' in the PAM isn't an IUPAC base code", bad as char),
        ));
    }
    let (min, max, default) = spacers;
    if min == 0 {
        return Err(NucleaseError::new(name, "the spacer length is 0"));
    }
    if max > MAX_SPACER {
        return Err(NucleaseError::new(
            name,
            format!("the spacer is longer than {MAX_SPACER} bases"),
        ));
    }
    if min > max {
        return Err(NucleaseError::new(
            name,
            "the shortest spacer is longer than the longest",
        ));
    }
    if default < min || default > max {
        return Err(NucleaseError::new(
            name,
            "the default spacer length is outside the allowed range",
        ));
    }
    let offsets: &[i32] = match cut {
        CutGeometry::Blunt { from_pam } | CutGeometry::Nick { from_pam, .. } => &[from_pam],
        CutGeometry::Staggered {
            protospacer,
            target,
        } => &[protospacer, target],
        CutGeometry::None | CutGeometry::Rna => &[],
    };
    if offsets.iter().any(|o| o.abs() > MAX_OFFSET) {
        return Err(NucleaseError::new(name, "a cut offset is too large"));
    }
    Ok(Nuclease {
        name: name.to_string(),
        // A type VI nuclease needs no PAM; its `N` stands for exactly that.
        pam_required: !matches!(cut, CutGeometry::Rna),
        pam,
        pam_side,
        min_spacer: min,
        max_spacer: max,
        default_spacer: default,
        cut,
        chemistry,
        reference: reference.to_string(),
        notes: notes.iter().map(|s| s.to_string()).collect(),
    })
}

/// The built-in nucleases, by name.
///
/// Each row's PAM, spacer length and cut position are the published values of its reference.
/// SpCas9 cuts bluntly 3 bp from the PAM, between spacer positions 17 and 18 (Jinek 2012);
/// Cas12a cuts in a stagger 18 and 23 bases from its 5' PAM, leaving a 5-base 5' overhang
/// (Zetsche 2015). The Cas9 nickases follow from which nuclease domain is inactivated: D10A
/// kills RuvC, which cuts the non-target strand, leaving HNH to nick the target strand; H840A
/// kills HNH, leaving RuvC to nick the protospacer strand (Jinek 2012, Ran 2013).
///
/// # The type VI rows (Cas13), and what is deliberately not claimed
///
/// LwaCas13a, PspCas13b and RfxCas13d bind and cut **RNA**. Three things about them are stated
/// as rules of the table, and three are left out on purpose:
///
/// - **No PAM.** Type VI nucleases need none, so the `pam` field is `N`, which constrains
///   nothing, and [`Nuclease::pam_required`] is false so a report says "no PAM requirement"
///   instead of printing that `N`.
/// - **No protospacer flanking site.** A 3' non-G PFS was reported for LshCas13a in vitro and
///   is widely quoted, but the sources checked in development disagree over whether it carries
///   to LwaCas13a in cells, PspCas13b's reported 5' and 3' preferences are contradicted by
///   other reviews, and Cas13d is reported to have no requirement at all. A preference we
///   cannot pin down would quietly rule out good guides, so none is applied.
/// - **No cut position.** [`CutGeometry::Rna`] says the enzyme cuts the transcript and names no
///   offset, because none of these papers gives one a design tool could use.
/// - **No direct repeat sequence.** The crRNA is the spacer fused to the ortholog's direct
///   repeat, and as with the Cas9 sgRNA scaffold no reference checked here confirmed one to the
///   standard a lab reagent needs, so the repeat is not supplied and the spacer is reported
///   alone.
/// - **No collateral activity, and no knockdown efficiency.** Cas13a cuts bystander RNA once
///   activated; that is a property of the experiment, not of a sequence, and nothing here
///   predicts either it or how far a message will drop.
///
/// The default spacer lengths (28, 30 and 22 bases) are the lengths the cited work used, and
/// each row's notes say so; the allowed ranges are wider because reviews disagree over them,
/// and the caller may ask for any length in range.
pub fn builtin() -> &'static BTreeMap<String, Nuclease> {
    static CELL: OnceLock<BTreeMap<String, Nuclease>> = OnceLock::new();
    CELL.get_or_init(|| {
        use Chemistry::{CrRnaOnly, CrRnaType6, SgRna};
        use CutGeometry::{Blunt, Nick, Staggered};
        use NickedStrand::{Protospacer, Target};
        use PamSide::{FivePrime, ThreePrime};
        let rows: Vec<Result<Nuclease, NucleaseError>> = vec![
            make(
                "SpCas9",
                "NGG",
                ThreePrime,
                (17, 24, 20),
                Blunt { from_pam: 3 },
                SgRna,
                "Jinek M. et al. (2012) Science 337:816-821",
                &["the workhorse: NGG is common, so most targets have a site"],
            ),
            make(
                "SpCas9-NG",
                "NG",
                ThreePrime,
                (17, 24, 20),
                Blunt { from_pam: 3 },
                SgRna,
                "Nishimasu H. et al. (2018) Science 361:1259-1262",
                &["a relaxed PAM: many more sites, and many more off-targets to check"],
            ),
            make(
                "SpRY",
                "NRN",
                ThreePrime,
                (17, 24, 20),
                Blunt { from_pam: 3 },
                SgRna,
                "Walton R. T. et al. (2020) Science 368:290-296",
                &[
                    "near-PAMless: NRN is preferred over NYN",
                    "with a PAM this relaxed, an off-target search is essential",
                ],
            ),
            make(
                "SaCas9",
                "NNGRRT",
                ThreePrime,
                (20, 24, 21),
                Blunt { from_pam: 3 },
                SgRna,
                "Ran F. A. et al. (2015) Nature 520:186-191",
                &["small enough for a single AAV vector"],
            ),
            make(
                "NmeCas9",
                "NNNNGATT",
                ThreePrime,
                (20, 24, 24),
                Blunt { from_pam: 3 },
                SgRna,
                "Esvelt K. M. et al. (2013) Nat. Methods 10:1116-1121",
                &["a long PAM: few sites, high specificity"],
            ),
            make(
                "CjCas9",
                "NNNNRYAC",
                ThreePrime,
                (20, 24, 22),
                Blunt { from_pam: 3 },
                SgRna,
                "Kim E. et al. (2017) Nat. Commun. 8:14500",
                &["the smallest Cas9 in common use"],
            ),
            make(
                "AsCas12a",
                "TTTV",
                FivePrime,
                (20, 24, 23),
                Staggered {
                    protospacer: 18,
                    target: 23,
                },
                CrRnaOnly,
                "Zetsche B. et al. (2015) Cell 163:759-771",
                &[
                    "a 5' PAM and a staggered cut leaving a 5-base 5' overhang",
                    "needs only a crRNA, no tracrRNA",
                ],
            ),
            make(
                "LbCas12a",
                "TTTV",
                FivePrime,
                (20, 24, 23),
                Staggered {
                    protospacer: 18,
                    target: 23,
                },
                CrRnaOnly,
                "Zetsche B. et al. (2015) Cell 163:759-771",
                &["as AsCas12a; often more active in mammalian cells"],
            ),
            make(
                "SpCas9-D10A",
                "NGG",
                ThreePrime,
                (17, 24, 20),
                Nick {
                    strand: Target,
                    from_pam: 3,
                },
                SgRna,
                "Jinek M. et al. (2012) Science 337:816-821; Ran F. A. et al. (2013) Cell 154:1380-1389",
                &[
                    "a nickase: RuvC is dead, so only the target strand is cut",
                    "use a pair of offset nickases for a double-strand break with fewer off-target cuts",
                ],
            ),
            make(
                "SpCas9-H840A",
                "NGG",
                ThreePrime,
                (17, 24, 20),
                Nick {
                    strand: Protospacer,
                    from_pam: 3,
                },
                SgRna,
                "Jinek M. et al. (2012) Science 337:816-821",
                &["a nickase: HNH is dead, so only the protospacer strand is cut"],
            ),
            make(
                "dSpCas9",
                "NGG",
                ThreePrime,
                (17, 24, 20),
                CutGeometry::None,
                SgRna,
                "Qi L. S. et al. (2013) Cell 152:1173-1183",
                &["binds without cutting (CRISPRi, imaging, base and prime editor scaffolds)"],
            ),
            // The type VI nucleases: these cut RNA. Their PAM field is N because they have no
            // PAM; see the module docs on what is and is not claimed for them.
            make(
                "LwaCas13a",
                "N",
                ThreePrime,
                (20, 30, 28),
                CutGeometry::Rna,
                CrRnaType6,
                "Abudayyeh O. O. et al. (2017) Nature 550:280-284; Abudayyeh O. O. et al. \
                 (2016) Science 353:aaf5573",
                &[
                    "cuts the transcript, not the DNA: this knocks a message down, it does not \
                     edit a construct",
                    "no PAM, and no flanking-site requirement is applied: see the notes below",
                    "a 28-base spacer is the length these protocols use",
                ],
            ),
            make(
                "PspCas13b",
                "N",
                ThreePrime,
                (22, 30, 30),
                CutGeometry::Rna,
                CrRnaType6,
                "Cox D. B. T. et al. (2017) Science 358:1019-1027",
                &[
                    "cuts the transcript, not the DNA",
                    "the ortholog the REPAIR A-to-I editor was built on, as catalytically dead \
                     dCas13b fused to ADAR2",
                    "a 30-base spacer is the length that work used",
                ],
            ),
            make(
                "RfxCas13d",
                "N",
                ThreePrime,
                (20, 30, 22),
                CutGeometry::Rna,
                CrRnaType6,
                "Konermann S. et al. (2018) Cell 173:665-676; Zhang C. et al. (2018) Cell \
                 175:212-223",
                &[
                    "cuts the transcript, not the DNA",
                    "also called CasRx; the smallest of the three, and the usual choice for \
                     knockdown",
                    "a 22-base spacer is the length these protocols use",
                ],
            ),
        ];
        rows.into_iter()
            .flatten()
            .map(|n| (n.name.clone(), n))
            .collect()
    })
}

/// A built-in nuclease by name, matched without regard to case.
pub fn lookup(name: &str) -> Option<&'static Nuclease> {
    let table = builtin();
    table.get(name).or_else(|| {
        table
            .iter()
            .find(|(k, _)| k.eq_ignore_ascii_case(name))
            .map(|(_, v)| v)
    })
}

/// Read a table of nucleases, so a lab can use a variant we don't ship.
///
/// One per line, fields separated by whitespace or tabs; `#` starts a comment and blank lines
/// are ignored:
///
/// ```text
/// # name        PAM       side  spacer  cut              chemistry
/// SpCas9        NGG       3'    20      blunt:3          sgrna
/// AsCas12a      TTTV      5'    20-24   staggered:18/23  crrna
/// SpCas9-D10A   NGG       3'    20      nick:target:3    sgrna
/// dCas9         NGG       3'    20      none             sgrna
/// ```
///
/// `side` is `3'` or `5'` (the side of the protospacer the PAM is on); `spacer` is one length
/// or `min-max`, where the first is the default; cut offsets are counted in bases from the
/// PAM-proximal end of the protospacer, away from the PAM; `chemistry` is `sgrna`,
/// `crrna+tracr` or `crrna`. A reference may follow as a last field.
///
/// Returns the nucleases in file order with the lines that could not be read, as
/// `(line number, why)`, so a user can fix their table rather than lose it.
pub fn parse(text: &str) -> (Vec<Nuclease>, Vec<(usize, String)>) {
    let mut out = Vec::new();
    let mut problems = Vec::new();
    for (i, line) in text.lines().enumerate() {
        let line = line.split('#').next().unwrap_or("").trim();
        if line.is_empty() {
            continue;
        }
        if out.len() >= MAX_NUCLEASES {
            problems.push((
                i + 1,
                format!("more than {MAX_NUCLEASES} nucleases: the rest of the file was ignored"),
            ));
            break;
        }
        match parse_line(line) {
            Ok(n) => out.push(n),
            Err(e) => problems.push((i + 1, e.reason)),
        }
    }
    (out, problems)
}

fn parse_line(line: &str) -> Result<Nuclease, NucleaseError> {
    let mut fields = line.split_whitespace();
    let name = fields.next().unwrap_or("").to_string();
    let err = |reason: &str| NucleaseError::new(&name, reason);
    if name.is_empty() {
        return Err(err("the line has no name"));
    }
    let pam = fields.next().ok_or_else(|| err("no PAM"))?;
    let side = match fields.next().ok_or_else(|| err("no PAM side"))? {
        "3'" | "3" | "three" => PamSide::ThreePrime,
        "5'" | "5" | "five" => PamSide::FivePrime,
        other => {
            return Err(err(&format!("'{other}' isn't a PAM side: write 3' or 5'")));
        }
    };
    let spacer = fields.next().ok_or_else(|| err("no spacer length"))?;
    let number = |s: &str, what: &str| -> Result<usize, NucleaseError> {
        s.parse::<usize>()
            .map_err(|_| err(&format!("'{s}' isn't a {what}")))
    };
    let spacers = match spacer.split_once('-') {
        Some((a, b)) => {
            let (min, max) = (number(a, "spacer length")?, number(b, "spacer length")?);
            (min, max, min)
        }
        None => {
            let n = number(spacer, "spacer length")?;
            (n, n, n)
        }
    };
    let cut_field = fields.next().ok_or_else(|| err("no cut"))?;
    let offset = |s: &str| -> Result<i32, NucleaseError> {
        s.parse::<i32>()
            .map_err(|_| err(&format!("'{s}' isn't a cut offset")))
    };
    let mut parts = cut_field.split(':');
    let cut = match parts.next().unwrap_or("") {
        "none" => CutGeometry::None,
        "rna" => CutGeometry::Rna,
        "blunt" => CutGeometry::Blunt {
            from_pam: offset(parts.next().ok_or_else(|| err("blunt needs an offset"))?)?,
        },
        "staggered" => {
            let pair = parts
                .next()
                .ok_or_else(|| err("staggered needs two offsets, as 18/23"))?;
            let (a, b) = pair
                .split_once('/')
                .ok_or_else(|| err("staggered needs two offsets, as 18/23"))?;
            CutGeometry::Staggered {
                protospacer: offset(a)?,
                target: offset(b)?,
            }
        }
        "nick" => {
            let which = parts
                .next()
                .ok_or_else(|| err("nick needs a strand: protospacer or target"))?;
            let strand = match which {
                "protospacer" | "proto" | "nontarget" => NickedStrand::Protospacer,
                "target" => NickedStrand::Target,
                other => {
                    return Err(err(&format!(
                        "'{other}' isn't a strand: write protospacer or target"
                    )));
                }
            };
            CutGeometry::Nick {
                strand,
                from_pam: offset(parts.next().ok_or_else(|| err("nick needs an offset"))?)?,
            }
        }
        other => {
            return Err(err(&format!(
                "'{other}' isn't a cut: write blunt:3, staggered:18/23, nick:target:3, rna or \
                 none"
            )));
        }
    };
    if parts.next().is_some() {
        return Err(err("the cut has more parts than it should"));
    }
    let chemistry = match fields.next().ok_or_else(|| err("no chemistry"))? {
        "sgrna" | "sgRNA" => Chemistry::SgRna,
        "crrna+tracr" | "crrna_tracr" => Chemistry::CrRnaTracr,
        "crrna" | "crRNA" => Chemistry::CrRnaOnly,
        "crrna6" | "crrna_type6" => Chemistry::CrRnaType6,
        other => {
            return Err(err(&format!(
                "'{other}' isn't a chemistry: write sgrna, crrna+tracr, crrna or crrna6"
            )));
        }
    };
    let reference: Vec<&str> = fields.collect();
    make(
        &name,
        pam,
        side,
        spacers,
        cut,
        chemistry,
        &reference.join(" "),
        &[],
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    fn site(name: &str, protospacer: Range, strand: Strand, len: usize, t: Topology) -> CutSite {
        let n = lookup(name).expect("built-in nuclease");
        n.cut_site(protospacer, strand, len, t)
    }

    #[test]
    fn the_table_is_sound() {
        let table = builtin();
        // Every row built: `make` rejects bad ones, so a missing name means a bad row.
        for name in [
            "SpCas9",
            "SpCas9-NG",
            "SpRY",
            "SaCas9",
            "NmeCas9",
            "CjCas9",
            "AsCas12a",
            "LbCas12a",
            "SpCas9-D10A",
            "SpCas9-H840A",
            "dSpCas9",
        ] {
            let n = table.get(name).unwrap_or_else(|| panic!("{name} missing"));
            assert!(!n.reference.is_empty(), "{name} has no reference");
            assert!(n.accepts_spacer(n.default_spacer));
        }
        assert!(lookup("spcas9").is_some(), "names match without case");
        assert!(lookup("Cas99").is_none());
    }

    #[test]
    fn spcas9_cuts_three_bases_from_the_pam() {
        // 0.........10........20
        // AAAAAAAAAAAAAAAAAAAAGGTTT : a 20-base protospacer at 0..20, PAM GG at 20..22.
        // The blunt cut is 3 bases from the PAM, between protospacer positions 17 and 18,
        // so 17 residues in.
        let c = site(
            "SpCas9",
            Range::new(0, 20),
            Strand::Forward,
            25,
            Topology::Linear,
        );
        assert_eq!((c.top, c.bottom), (Some(17), Some(17)));
        assert_eq!(c.overhang, Overhang::Blunt);
        // On the bottom strand the PAM is 5' of the protospacer in top coordinates, so the
        // cut is 3 bases in from the protospacer's low end.
        let c = site(
            "SpCas9",
            Range::new(5, 25),
            Strand::Reverse,
            30,
            Topology::Linear,
        );
        assert_eq!((c.top, c.bottom), (Some(8), Some(8)));
    }

    #[test]
    fn cas12a_leaves_a_five_base_five_prime_overhang() {
        // TTTV PAM at 0..4, protospacer 4..27 (23 bases). Cuts 18 and 23 bases from the PAM.
        let c = site(
            "AsCas12a",
            Range::new(4, 27),
            Strand::Forward,
            40,
            Topology::Linear,
        );
        assert_eq!((c.top, c.bottom), (Some(22), Some(27)));
        assert_eq!(c.overhang, Overhang::FivePrime { bases: 5 });
        // The same break, found on the other strand: still a 5' overhang of 5, and the two
        // cuts swap places along the top strand.
        let c = site(
            "AsCas12a",
            Range::new(4, 27),
            Strand::Reverse,
            40,
            Topology::Linear,
        );
        assert_eq!((c.top, c.bottom), (Some(4), Some(9)));
        assert_eq!(c.overhang, Overhang::FivePrime { bases: 5 });
    }

    #[test]
    fn nickases_cut_one_strand_each() {
        let d10a = site(
            "SpCas9-D10A",
            Range::new(0, 20),
            Strand::Forward,
            25,
            Topology::Linear,
        );
        // D10A kills RuvC, so the target strand (here the bottom one) is nicked.
        assert_eq!((d10a.top, d10a.bottom), (None, Some(17)));
        assert_eq!(d10a.overhang, Overhang::Nick);
        let h840a = site(
            "SpCas9-H840A",
            Range::new(0, 20),
            Strand::Forward,
            25,
            Topology::Linear,
        );
        assert_eq!((h840a.top, h840a.bottom), (Some(17), None));
        // A dead nuclease cuts nothing.
        let dead = site(
            "dSpCas9",
            Range::new(0, 20),
            Strand::Forward,
            25,
            Topology::Linear,
        );
        assert_eq!(
            (dead.top, dead.bottom, dead.overhang),
            (None, None, Overhang::None)
        );
    }

    #[test]
    fn cuts_across_the_origin_and_off_the_end() {
        // Circular, length 20: a protospacer wrapping 15..15 (the whole circle is 20, so take
        // 15..15 as empty) - use 12..12+20 wrapping: protospacer 12..12 would be empty, so
        // take 10..10 -> use a 20-mer on a 25-base circle wrapping the origin.
        let c = site(
            "SpCas9",
            Range::new(20, 15),
            Strand::Forward,
            25,
            Topology::Circular,
        );
        // PAM-proximal end is 15; 3 bases back is 12.
        assert_eq!((c.top, c.bottom), (Some(12), Some(12)));
        // A cut that would land before the origin wraps round on a circle.
        let c = site(
            "SpCas9",
            Range::new(5, 2),
            Strand::Forward,
            25,
            Topology::Circular,
        );
        assert_eq!(c.top, Some(24));
        // On a linear molecule the same cut falls outside and is reported as missing.
        let n = lookup("SpCas9").expect("SpCas9");
        let c = n.cut_site(Range::new(0, 2), Strand::Forward, 25, Topology::Linear);
        assert_eq!((c.top, c.bottom, c.outside), (None, None, true));
        // Length 0 and 1 don't panic.
        let c = n.cut_site(Range::new(0, 0), Strand::Forward, 0, Topology::Linear);
        assert_eq!((c.top, c.bottom), (None, None));
        let c = n.cut_site(Range::new(0, 1), Strand::Forward, 1, Topology::Circular);
        assert!(c.top.is_some_and(|t| t < 1));
    }

    #[test]
    fn tables_are_read_and_bad_rows_named() {
        let text = "\
# a comment
SpCas9x       NGG   3'  20      blunt:3          sgrna  Jinek 2012
Cas12ax       TTTV  5'  20-24   staggered:18/23  crrna
Nickx         NGG   3'  20      nick:target:3    sgrna
Deadx         NGG   3'  20      none             sgrna

Bad1          NGG   7'  20      blunt:3          sgrna
Bad2          NGG   3'  20      sideways:3       sgrna
Bad3          XYZ   3'  20      blunt:3          sgrna
Bad4          NGG   3'  0       blunt:3          sgrna
Bad5          NGG   3'  20      blunt:3
Bad6          NGG   3'  30-20   blunt:3          sgrna
";
        let (ns, problems) = parse(text);
        assert_eq!(
            ns.iter().map(|n| n.name.as_str()).collect::<Vec<_>>(),
            ["SpCas9x", "Cas12ax", "Nickx", "Deadx"]
        );
        assert_eq!(
            ns.first().map(|n| n.cut),
            Some(CutGeometry::Blunt { from_pam: 3 })
        );
        assert_eq!(
            ns.get(1)
                .map(|n| (n.min_spacer, n.max_spacer, n.default_spacer)),
            Some((20, 24, 20))
        );
        assert_eq!(problems.len(), 6, "{problems:?}");
        // Every problem names its line and says something.
        assert!(
            problems
                .iter()
                .all(|(line, why)| *line > 0 && !why.is_empty())
        );
    }

    #[test]
    fn hostile_tables_do_not_panic() {
        for text in [
            "",
            "\0\0\0",
            "name",
            "name NGG",
            "name NGG 3'",
            "name NGG 3' 20",
            "name NGG 3' 20 blunt",
            "name NGG 3' 20 blunt: sgrna",
            "name NGG 3' 20 staggered:1 sgrna",
            "name NGG 3' 20 staggered:1/ sgrna",
            "name NGG 3' 20 nick sgrna",
            "name NGG 3' 20 nick:sideways:3 sgrna",
            "name NGG 3' 20 blunt:99999999999999999999 sgrna",
            "name NGG 3' 99999999999999999999 blunt:3 sgrna",
            "name NNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNN 3' 20 blunt:3 sgrna",
            "name NGG 3' 20 blunt:3:4 sgrna",
            "näme NGG 3' 20 blunt:3 sgrna",
            &format!("{}\n", "x NGG 3' 20 blunt:3 sgrna\n".repeat(1200)),
        ] {
            let _ = parse(text);
        }
    }
}
