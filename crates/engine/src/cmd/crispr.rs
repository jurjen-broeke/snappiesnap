//! CRISPR: designing guide RNAs, keeping them with the construct, and the oligos to order.
//!
//! A kept guide is an ordinary feature, so it is drawn on the map and in the sequence view,
//! travels into GenBank, EMBL and `.dna` files, follows sequence edits, and is renamed with
//! `update_feature` like anything else. Its name starts with `gr`
//! ([`snappiesnap_bio::crispr::NAME_PREFIX`]).

use schemars::JsonSchema;
use serde::Deserialize;
use serde_json::{Value, json};

use snappiesnap_bio::crispr::guide::{Options, OrderFormat, order, suggested_name};
use snappiesnap_bio::crispr::nuclease::{self, Nuclease};
use snappiesnap_bio::crispr::{Candidate, CrisprError, FEATURE_KIND, candidates};
use snappiesnap_bio::enzymes::Enzyme;
use snappiesnap_doc::{NewFeature, Qualifier, Range, Segment};

use crate::{CmdError, CommandSpec, ErrorCode, Session};

pub(super) fn specs() -> Vec<CommandSpec> {
    vec![
        CommandSpec::query(
            "crispr_nucleases",
            "CRISPR Nucleases",
            "The CRISPR nucleases available for guide design: PAM, which side of the protospacer it sits on, usable spacer lengths, cut geometry, guide chemistry and the published reference each comes from. Cut offsets are counted in bases from the PAM-proximal end of the protospacer, away from the PAM, so the same number means the same thing for a 3' PAM (Cas9) and a 5' one (Cas12a). `filter` keeps the names containing it.",
            nucleases,
        )
        .needs_document(false)
        .menu("Experiments/CRISPR Nucleases")
        .example(json!({}))
        .example(json!({"filter": "Cas12a"})),
        CommandSpec::query(
            "crispr_guides",
            "Design Guide RNAs",
            "Design guide RNAs against the open construct, best first. `nuclease` names one from `crispr_nucleases` (default SpCas9). Where to look: `range`, or `feature` (a feature's name), or the whole molecule. Each candidate carries the spacer 5'->3', its PAM, where the protospacer and PAM lie (top-strand coordinates, wrapping on circular molecules), which strand carries them, where the nuclease cuts each strand and what overhang it leaves, the GC content, a score out of 100 with the rules it breaks in words, the features it overlaps, a suggested name (`gr` and the feature it targets, or where it cuts) and the two oligos to order. The score is sequence-based only: it says nothing about chromatin, expression or delivery. `edit_at` favours guides cutting near a planned knock-in; `avoid` names the enzymes the guide vector is cut with, so a spacer containing one of their sites is penalised; `u6` (default true) applies the poly-T and 5'-G rules of U6 expression. Use crispr_add_guide to keep one.",
            guides,
        )
        .menu("Experiments/Design Guide RNAs…")
        .example(json!({}))
        .example(json!({"nuclease": "SpCas9", "count": 5}))
        .example(json!({"nuclease": "AsCas12a", "range": {"start": 0, "end": 60}}))
        .example(json!({"avoid": ["BbsI"], "edit_at": 30}))
        // `feature` names a feature of the open document; the description says so, and
        // there is no feature every session state in the hostile-input suite shares.
        .example(json!({"count": 3, "u6": false})),
        CommandSpec::edit(
            "crispr_add_guide",
            "Add Guide RNA",
            "Keep a designed guide with the construct, as a feature over its protospacer named `gr` followed by the feature it targets or the position it cuts at (rename it later with update_feature). `spacer` is the guide's sequence 5'->3', as crispr_guides gives it; it is located in the molecule so the feature's coordinates are the real ones, and a spacer matching more than one place is refused unless `range` narrows it down. `name` overrides the suggested name. The nuclease, the PAM and the cut are recorded in the feature's qualifiers.",
            add_guide,
        )
        .menu("Experiments/Add Guide RNA…")
        .example(json!({"spacer": "GTCAGACTGATCGTACGGAT"}))
        .example(json!({"spacer": "GTCAGACTGATCGTACGGAT", "nuclease": "SpCas9", "name": "grEGFP"})),
        CommandSpec::query(
            "crispr_guide_oligos",
            "Guide RNA Oligos",
            "The two oligos to order for a spacer: each overhang plus the guide, annealing into the insert for a U6 guide vector. A spacer that doesn't begin with G gets one added, since U6 transcription starts best with G, and the notes say so. The default overhangs are those of the common U6 vectors cut with BbsI or BsmBI (as in the published pX330 and lentiCRISPRv2 protocols): check them against the vector in use, or give your own.",
            oligos,
        )
        .needs_document(false)
        .example(json!({"spacer": "GTCAGACTGATCGTACGGAT"}))
        .example(json!({"spacer": "GTCAGACTGATCGTACGGAT", "forward_prefix": "CACC", "reverse_prefix": "AAAC", "prepend_g": false})),
    ]
}

/// A CRISPR error as a command error, keeping its hint where there is one.
fn fail(e: CrisprError) -> CmdError {
    match e {
        CrisprError::Unsupported(_) => CmdError::new(ErrorCode::Unsupported, e.to_string()),
        CrisprError::Seq(e) => CmdError::from(e),
        CrisprError::Invalid(_) | CrisprError::Nuclease(_) => {
            CmdError::new(ErrorCode::InvalidInput, e.to_string())
        }
    }
}

/// The nuclease a request asks for, or SpCas9.
fn pick(name: Option<&str>) -> Result<&'static Nuclease, CmdError> {
    let name = name.unwrap_or("SpCas9");
    nuclease::lookup(name).ok_or_else(|| {
        CmdError::new(
            ErrorCode::NotFound,
            format!("no CRISPR nuclease called {name}"),
        )
        .with_hint("crispr_nucleases lists the ones available")
    })
}

fn one(n: &Nuclease) -> Value {
    json!({
        "name": n.name,
        "pam": n.pam,
        "pam_side": n.pam_side,
        "min_spacer": n.min_spacer,
        "max_spacer": n.max_spacer,
        "default_spacer": n.default_spacer,
        "cut": n.cut,
        "chemistry": n.chemistry,
        "reference": n.reference,
        "notes": n.notes,
    })
}

#[derive(Default, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct FilterParams {
    /// Keep only the nucleases whose name contains this (case is ignored).
    filter: Option<String>,
}

fn nucleases(_s: &Session, p: FilterParams) -> Result<Value, CmdError> {
    let filter = p.filter.unwrap_or_default().to_ascii_lowercase();
    let list: Vec<Value> = nuclease::builtin()
        .values()
        .filter(|n| filter.is_empty() || n.name.to_ascii_lowercase().contains(&filter))
        .map(one)
        .collect();
    Ok(json!({ "nucleases": list }))
}

#[derive(Default, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct GuideParams {
    /// Which nuclease (default SpCas9).
    nuclease: Option<String>,
    /// Where to look, in top-strand coordinates. The cut must fall inside it.
    range: Option<Range>,
    /// Where to look, given as a feature's name instead of a range.
    feature: Option<String>,
    /// Spacer length; without it, the nuclease's usual length.
    spacer_len: Option<usize>,
    /// How many to return, best first (default 20).
    count: Option<usize>,
    /// For a knock-in: the position the edit is wanted at, so guides cutting near it win.
    edit_at: Option<usize>,
    /// The guide is expressed from a U6 promoter (default true).
    u6: Option<bool>,
    /// Enzymes the guide vector is cut with: a spacer holding one of their sites is penalised.
    #[serde(default)]
    avoid: Vec<String>,
}

/// The enzymes named in `avoid`, from the session's database.
fn avoided(s: &Session, names: &[String]) -> Result<Vec<Enzyme>, CmdError> {
    let mut out = Vec::new();
    for name in names {
        let (_, e) = s.enzymes().get(name).ok_or_else(|| {
            CmdError::new(
                ErrorCode::NotFound,
                format!("no enzyme called {name} in the enzyme database"),
            )
            .with_hint("enzymes_list finds enzymes by name")
        })?;
        out.push(e.clone());
    }
    Ok(out)
}

/// The range a request points at: `range`, or the feature named in `feature`.
fn where_to_look(s: &Session, p: &GuideParams) -> Result<Option<Range>, CmdError> {
    if let Some(r) = p.range {
        if p.feature.is_some() {
            return Err(CmdError::invalid_params(
                "give either `range` or `feature`, not both",
            ));
        }
        return Ok(Some(r));
    }
    let Some(name) = p.feature.as_deref() else {
        return Ok(None);
    };
    let m = s.molecule()?;
    let f = m
        .features()
        .iter()
        .find(|f| f.name == name)
        .or_else(|| {
            m.features()
                .iter()
                .find(|f| f.name.eq_ignore_ascii_case(name))
        })
        .ok_or_else(|| {
            CmdError::new(
                ErrorCode::NotFound,
                format!("no feature called {name} in this document"),
            )
            .with_hint("doc.get lists the features")
        })?;
    // The whole feature, from the first segment's start to the last one's end.
    let (Some(first), Some(last)) = (f.segments.first(), f.segments.last()) else {
        return Err(CmdError::invalid_params(format!(
            "the feature {name} has no position"
        )));
    };
    Ok(Some(Range::new(first.range.start, last.range.end)))
}

fn candidate_json(m: &snappiesnap_doc::Molecule, c: &Candidate, taken: &mut Vec<String>) -> Value {
    let name = suggested_name(m, c, taken);
    taken.push(name.clone());
    let oligos = order(&c.spacer, &OrderFormat::default()).ok();
    json!({
        "name": name,
        "spacer": c.spacer,
        "pam": c.pam,
        "protospacer": c.protospacer,
        "pam_range": c.pam_range,
        "strand": c.strand,
        "cut": c.cut,
        "gc_percent": c.gc_percent,
        "score": c.score,
        "in_features": c.in_features,
        "warnings": c.warnings,
        "oligos": oligos,
    })
}

fn guides(s: &Session, p: GuideParams) -> Result<Value, CmdError> {
    let n = pick(p.nuclease.as_deref())?;
    let target = where_to_look(s, &p)?;
    let avoid = avoided(s, &p.avoid)?;
    let m = s.molecule()?;
    let o = Options {
        target,
        spacer_len: p.spacer_len,
        count: p.count.unwrap_or(20),
        edit_at: p.edit_at,
        u6: p.u6.unwrap_or(true),
        avoid,
        ..Options::default()
    };
    let report = candidates(m, n, &o).map_err(fail)?;
    let mut taken: Vec<String> = m.features().iter().map(|f| f.name.clone()).collect();
    let list: Vec<Value> = report
        .candidates
        .iter()
        .map(|c| candidate_json(m, c, &mut taken))
        .collect();
    Ok(json!({
        "nuclease": report.nuclease,
        "pam": report.pam,
        "spacer_len": report.spacer_len,
        "found": report.found,
        "returned": list.len(),
        "truncated": report.truncated,
        "skipped_ambiguous": report.skipped_ambiguous,
        "notes": report.notes,
        "guides": list,
    }))
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct AddParams {
    /// The guide's spacer, 5'→3' (whitespace is ignored).
    spacer: String,
    /// Which nuclease (default SpCas9).
    nuclease: Option<String>,
    /// Where to look for the spacer, when it occurs more than once.
    range: Option<Range>,
    /// A name of your own instead of the suggested one.
    name: Option<String>,
}

fn add_guide(s: &mut Session, p: AddParams) -> Result<Value, CmdError> {
    let n = pick(p.nuclease.as_deref())?;
    let spacer: String = super::residue_bytes(&p.spacer)
        .iter()
        .map(|b| b.to_ascii_uppercase() as char)
        .collect();
    if spacer.is_empty() {
        return Err(CmdError::invalid_params("the spacer is empty"));
    }
    let m = s.molecule()?;
    let o = Options {
        target: p.range,
        spacer_len: Some(spacer.chars().count()),
        count: snappiesnap_bio::crispr::guide::MAX_COUNT,
        u6: false,
        ..Options::default()
    };
    let report = candidates(m, n, &o).map_err(fail)?;
    let found: Vec<&Candidate> = report
        .candidates
        .iter()
        .filter(|c| c.spacer == spacer)
        .collect();
    let c = match found.as_slice() {
        [one] => *one,
        [] => {
            return Err(CmdError::new(
                ErrorCode::NotFound,
                format!(
                    "{spacer} isn't a {} target in this document: no PAM ({}) beside it",
                    n.name, n.pam
                ),
            )
            .with_hint("crispr_guides lists the guides this construct has"));
        }
        several => {
            let places: Vec<String> = several
                .iter()
                .map(|c| format!("{}..{}", c.protospacer.start, c.protospacer.end))
                .collect();
            return Err(CmdError::invalid_params(format!(
                "{spacer} occurs {} times in this document ({})",
                several.len(),
                places.join(", ")
            ))
            .with_hint("give `range` to say which one"));
        }
    };
    let taken: Vec<String> = m.features().iter().map(|f| f.name.clone()).collect();
    let name = match p.name {
        Some(n) if n.trim().is_empty() => {
            return Err(CmdError::invalid_params("the name is empty"));
        }
        // A name of the user's own must still be free: two guides under one name would be
        // ordered as one oligo.
        Some(n) if taken.iter().any(|t| t == &n) => {
            return Err(CmdError::invalid_params(format!(
                "this construct already has a feature called {n}"
            ))
            .with_hint("leave `name` out for a free one, or pick another"));
        }
        Some(n) => n,
        None => suggested_name(m, c, &taken),
    };
    // Positions in the note are the ones the sequence view shows: 1-based and inclusive.
    let len = m.len();
    let pam_from = c.pam_range.start + 1;
    let pam_to = if c.pam_range.end == 0 {
        len
    } else {
        c.pam_range.end
    };
    let cut = match (c.cut.top, c.cut.bottom) {
        (Some(t), Some(b)) if t == b => format!("blunt cut after base {}", t),
        (Some(t), Some(b)) => format!(
            "staggered cut after base {t} on the top strand and base {b} on the bottom strand"
        ),
        (Some(t), None) => format!("nick after base {t} on the top strand"),
        (None, Some(b)) => format!("nick after base {b} on the bottom strand"),
        (None, None) => "no cut".to_string(),
    };
    let feature = NewFeature {
        name: name.clone(),
        kind: FEATURE_KIND.to_string(),
        strand: c.strand,
        segments: vec![Segment {
            range: c.protospacer,
        }],
        qualifiers: vec![
            Qualifier {
                name: "bound_moiety".to_string(),
                values: vec![n.name.clone()],
            },
            Qualifier {
                name: "note".to_string(),
                values: vec![
                    format!(
                        "CRISPR guide RNA: spacer {} ({} nt), PAM {} at {}..{}, {}",
                        c.spacer,
                        c.spacer.chars().count(),
                        c.pam,
                        pam_from,
                        pam_to,
                        n.name
                    ),
                    cut,
                ],
            },
        ],
        color: None,
    };
    let id = s.molecule_mut()?.add_feature(feature)?;
    Ok(json!({
        "id": id,
        "name": name,
        "range": c.protospacer,
        "strand": c.strand,
        "nuclease": n.name,
        "cut": c.cut,
        "score": c.score,
        "warnings": c.warnings,
    }))
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct OligoParams {
    /// The guide's spacer, 5'→3'.
    spacer: String,
    /// Overhang on the top oligo (default CACC).
    forward_prefix: Option<String>,
    /// Overhang on the bottom oligo (default AAAC).
    reverse_prefix: Option<String>,
    /// Add a G at the 5' end when the spacer hasn't got one (default true).
    prepend_g: Option<bool>,
}

fn oligos(_s: &Session, p: OligoParams) -> Result<Value, CmdError> {
    let d = OrderFormat::default();
    let f = OrderFormat {
        forward_prefix: p.forward_prefix.unwrap_or(d.forward_prefix),
        reverse_prefix: p.reverse_prefix.unwrap_or(d.reverse_prefix),
        prepend_g: p.prepend_g.unwrap_or(d.prepend_g),
    };
    let o = order(&p.spacer, &f).map_err(fail)?;
    Ok(json!({
        "forward": o.forward,
        "reverse": o.reverse,
        "guide": o.guide,
        "notes": o.notes,
    }))
}
