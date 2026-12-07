//! CRISPR: designing guide RNAs, and later simulating the edit they make and finding their
//! off-targets.
//!
//! The design keeps one idea at its centre: a nuclease is **data**, not a code path. One
//! [`nuclease::Nuclease`] row describes a PAM, a spacer length, which side the PAM is on, the
//! cut geometry and the guide chemistry, and everything else reads that row. SpCas9, SaCas9,
//! Cas12a, the nickases and a variant a lab has of its own therefore share the same code, and
//! adding one is a line of text ([`nuclease::parse`]).
//!
//! Phase 1 (this module) finds and scores guides and writes the oligos to order. Simulating
//! the break and its repair, and searching for off-targets, follow; see `plan/crispr.md`.

pub mod edit;
pub mod guide;
pub mod nuclease;

pub use edit::{Break, CutReport, Guide, Outcome, Repair, cut, repair, still_a_target};
pub use guide::{
    Candidate, FEATURE_KIND, NAME_PREFIX, Oligos, Options, OrderFormat, Report, candidates, order,
    suggested_name,
};
pub use nuclease::{
    Chemistry, CutGeometry, CutSite, NickedStrand, Nuclease, NucleaseError, Overhang, PamSide,
};

/// Why a CRISPR operation could not be carried out.
#[derive(Debug, Clone, PartialEq, Eq, thiserror::Error)]
pub enum CrisprError {
    /// The request itself doesn't make sense (a spacer this nuclease can't use, a molecule too
    /// short, a sequence that isn't DNA).
    #[error("{0}")]
    Invalid(String),
    /// Something we don't do yet, named so a caller can say what is missing.
    #[error("{0} isn't supported yet")]
    Unsupported(String),
    #[error("{0}")]
    Nuclease(#[from] NucleaseError),
    #[error(transparent)]
    Seq(#[from] snappiesnap_doc::SeqError),
    #[error(transparent)]
    Doc(#[from] snappiesnap_doc::DocError),
}
