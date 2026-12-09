//! CRISPR: designing guide RNAs, keeping them with the construct, and the oligos to order.
//!
//! A kept guide is an ordinary feature, so it is drawn on the map and in the sequence view,
//! travels into GenBank, EMBL and `.dna` files, follows sequence edits, and is renamed with
//! `update_feature` like anything else. Its name starts with `gr`
//! ([`snappiesnap_bio::crispr::NAME_PREFIX`]).
//!
//! Cutting and repairing produce a new construct, as cloning does, with the edit in its
//! construction history: the open document is never changed behind the user's back.

use schemars::JsonSchema;
use serde::Deserialize;
use serde_json::{Value, json};

use snappiesnap_bio::cloning::assemble;
use snappiesnap_bio::crispr::base_edit;
use snappiesnap_bio::crispr::cfd;
use snappiesnap_bio::crispr::edit::DEFAULT_MIN_ARM;
use snappiesnap_bio::crispr::guide::{Options, OrderFormat, order, suggested_name};
use snappiesnap_bio::crispr::mmej;
use snappiesnap_bio::crispr::nuclease::{self, Nuclease};
use snappiesnap_bio::crispr::offtarget;
use snappiesnap_bio::crispr::prime;
use snappiesnap_bio::crispr::rna_guide;
use snappiesnap_bio::crispr::{
    Candidate, CrisprError, CutReport, FEATURE_KIND, Guide, Repair, candidates, cut, repair,
    still_a_target,
};
use snappiesnap_bio::enzymes::Enzyme;
use snappiesnap_doc::{HistoryNode, Molecule, NewFeature, Qualifier, Range, Segment, Strand};

use crate::{CmdError, CommandSpec, ErrorCode, Session};

pub(super) fn specs() -> Vec<CommandSpec> {
    vec![
        CommandSpec::query(
            "crispr_nucleases",
            "CRISPR Nucleases",
            "The CRISPR nucleases available for guide design: PAM, which side of the protospacer it sits on, usable spacer lengths, cut geometry, guide chemistry and the published reference each comes from. Cut offsets are counted in bases from the PAM-proximal end of the protospacer, away from the PAM, so the same number means the same thing for a 3' PAM (Cas9) and a 5' one (Cas12a). The type VI rows (LwaCas13a, PspCas13b, RfxCas13d) cut RNA rather than DNA: `targets_rna` marks them, they have no PAM (`pam_required` is false and `pam_text` says so), no flanking-site preference is applied and no cut position is claimed; design their guides with crispr_rna_guides. `filter` keeps the names containing it.",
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
        CommandSpec::query(
            "crispr_rna_guides",
            "Design RNA-Targeting Guides",
            "Design guides for a type VI nuclease (Cas13), which cuts a transcript instead of editing DNA. There is no PAM to find, so every window of the spacer's length along the message is a candidate: each carries the crRNA spacer 5'->3' written as RNA, the stretch of message it pairs with, where that stretch lies in top-strand coordinates, the GC content, the free energy of the most stable fold of the spacer and of the target window (by RNA nearest-neighbour parameters, Xia 1998 and Mathews 2004), a score out of 100 with the rules it breaks in words, and the features it overlaps. `nuclease` names one of the type VI rows from crispr_nucleases (default RfxCas13d); a DNA nuclease is refused. `strand` says which strand of the document is the message (default the top one): nothing guesses it, because guessing wrong would design every guide backwards. `range` or `feature` narrows where to look. What is not modelled is stated beside the answer: no flanking-site preference, no accessibility of the whole message, no knockdown efficiency, no collateral activity, and no direct repeat sequence, so the spacer is reported alone.",
            rna_guides,
        )
        .menu("Experiments/Design RNA-Targeting Guides\u{2026}")
        .example(json!({}))
        .example(json!({"nuclease": "RfxCas13d", "count": 5}))
        .example(json!({"nuclease": "LwaCas13a", "strand": "reverse", "count": 3}))
        .example(json!({"nuclease": "PspCas13b", "range": {"start": 0, "end": 80}})),
        CommandSpec::edit(
            "crispr_add_guide",
            "Add Guide RNA",
            "Keep a designed guide with the construct, as a feature over its protospacer named `gr` followed by the feature it targets or the position it cuts at (rename it later with update_feature). `spacer` is the guide's sequence 5'->3', as crispr_guides gives it; it is located in the molecule so the feature's coordinates are the real ones, and a spacer matching more than one place is refused unless `range` narrows it down. `name` overrides the suggested name. The nuclease, the PAM and the cut are recorded in the feature's qualifiers.",
            add_guide,
        )
        .menu("Experiments/Add Guide RNA…")
        .example(json!({"spacer": "GTCAGACTGATCGTACGGAT"}))
        .example(json!({"spacer": "GTCAGACTGATCGTACGGAT", "nuclease": "SpCas9", "name": "grOrigin"})),
        CommandSpec::query(
            "crispr_cut",
            "CRISPR Cut",
            "Where the guides break the open construct, and what that leaves. `guides` are spacer sequences or the names of guides kept on the construct. Each break reports the guides that made it, where each strand is cut (as the number of residues before the cut) and what overhang that leaves; the fragments report their length, their two ends and the features on them, exactly as a restriction digest does, because a nuclease break and an enzyme cut are the same thing. A nickase gives a break only where a second nickase cuts the other strand close by; on its own it is reported under `lone_nicks` and the molecule stays whole. Nothing is changed: use crispr_edit to make the product.",
            crispr_cut,
        )
        .menu("Experiments/CRISPR Cut…")
        .example(json!({"guides": ["GCATCAGTACGTGCATTCAG"]}))
        .example(json!({"guides": ["grEGFP"], "nuclease": "SpCas9"})),
        CommandSpec::session(
            "crispr_edit",
            "Simulate CRISPR Edit",
            "Cut the open construct with `guides` and repair the break, opening the product as a new construct with the edit in its construction history. `repair` says how: `precise` rejoins the break exactly (the control, and still a target); `indel` applies a stated deletion and insertion at the break, which is how to record what sequencing actually showed in a clone; `excision` needs two guides and loses the stretch between them; `hdr` knocks in a donor (an open document or a file). The donor's homology arms are found by matching its two ends against the construct, not taken on trust: a donor with arms shorter than `min_arm`, arms that match in more than one place, or that doesn't reach the break is refused with the reason. The product says whether the nuclease would cut it again, which is the usual reason a knock-in doesn't stick. Where the break leaves an overhang, the deletion and excision products join the top-strand cut positions and a note says the real product may differ by the overhang.",
            crispr_edit,
        )
        .menu("Experiments/Simulate CRISPR Edit…")
        .example(json!({"guides": ["GCATCAGTACGTGCATTCAG"], "repair": {"kind": "precise"}}))
        .example(json!({"guides": ["GCATCAGTACGTGCATTCAG"], "repair": {"kind": "indel", "delete_before": 0, "delete_after": 4, "insert": ""}}))
        .example(json!({"guides": ["grEGFP"], "repair": {"kind": "hdr", "document": 2, "min_arm": 30}, "name": "knock-in"}))
        .example(json!({"guides": ["GCATCAGTACGTGCATTCAG"], "repair": {"kind": "mmej", "pattern": 0, "min_microhomology": 2}})),
        CommandSpec::query(
            "crispr_base_editors",
            "CRISPR Base Editors",
            "The base editors available: the base each changes, the activity window it reaches, the nickase it is built on and the published reference the window comes from. Window positions are 1-based from the PAM-distal end of the spacer, with the PAM at 21-23. `filter` keeps the names containing it. Only editors whose window could be checked against the literature are listed; for another, name the nearest and give `window_start` and `window_end` to crispr_base_edit.",
            base_editors,
        )
        .needs_document(false)
        .menu("Experiments/CRISPR Base Editors")
        .example(json!({}))
        .example(json!({"filter": "ABE"})),
        CommandSpec::session(
            "crispr_base_edit",
            "Simulate Base Edit",
            "Change one base with a base editor, without a double-strand break. A base editor is a Cas9 nickase fused to a deaminase: the guide opens an R-loop and the deaminase acts on the displaced protospacer strand over a short window, so a cytosine editor turns C into T there and an adenine editor turns A into G. It cannot be aimed at one base inside its window: **every** target base in the window changes, and the extras — bystanders — are the usual reason a base edit gives the wrong protein, so all of them are listed with the amino acid each would make in any single-segment coding feature it falls in. Name `intended` to mark which one was wanted. `window_start` and `window_end` override the editor's published window, and the report always says which window it used. With `preview`, nothing is made; otherwise the product opens as a new construct, the same length as the original with every feature where it was, and the edit in its construction history. The window is a stated range, not an efficiency prediction.",
            crispr_base_edit,
        )
        .menu("Experiments/Simulate Base Edit…")
        .example(json!({"guide": "GCATCAGTACGTGCATTCAG", "preview": true}))
        .example(json!({"guide": "GCATCAGTACGTGCATTCAG", "editor": "ABE7.10", "preview": true}))
        .example(json!({"guide": "GCATCAGTACGTGCATTCAG", "editor": "BE3", "window_start": 1, "window_end": 20, "intended": 5, "name": "edited"})),
        CommandSpec::session(
            "crispr_prime_edit",
            "Simulate Prime Edit",
            "Write a short new sequence in at a nick, with no double-strand break and no donor. A prime editor is a Cas9 H840A nickase fused to a reverse transcriptase, guided by a pegRNA: the nick frees a 3' end, the pegRNA's primer binding site pairs with it, and the polymerase copies the pegRNA's template into the DNA. Say what you want — `at`, how many bases to `replace` and what to `insert` — and the pegRNA comes back: the primer binding site, the reverse transcriptase template, the 3' extension to append to your scaffold, and the new flap written out so the product can be read directly. Any small substitution, insertion, deletion or replacement is the same shape. `pbs` (default 13) and `homology` (default 13, the unchanged bases the template carries beyond the edit) are the two knobs worth turning; both are starting points from Anzalone et al. 2019, not optima. Unless `pe3` is false, second-nick guides come with it: PE3 guides on the other strand 40-90 bases downstream, and PE3b guides whose spacer exists only once the edit is in. The design is refused rather than fudged when the edit lies behind the nick, when the template would run off a linear molecule, or when it would be longer than one pegRNA carries. With `preview`, nothing is made; otherwise the product opens as a new construct with the edit in its construction history. This is the intended product, not an efficiency prediction: flap equilibration, mismatch repair, indel by-products and pegRNA structure are not modelled, and the constant scaffold is not supplied.",
            crispr_prime_edit,
        )
        .menu("Experiments/Simulate Prime Edit…")
        .example(json!({"guide": "GCATCAGTACGTGCATTCAG", "at": 60, "replace": 1, "insert": "T", "preview": true}))
        .example(json!({"guide": "GCATCAGTACGTGCATTCAG", "at": 60, "insert": "GATC", "preview": true}))
        .example(json!({"guide": "grEGFP", "at": 60, "replace": 3, "insert": "", "pbs": 13, "homology": 16, "pe3": false, "name": "prime edited"})),
        CommandSpec::query(
            "crispr_mmej",
            "Predicted End-Joining Deletions",
            "The deletions microhomology makes likely at a guide's break. When a break is resected, two identical short stretches flanking it can anneal, and the DNA between them plus one copy is lost — which is why clones from one guide so often carry the same deletion (Bae et al. 2014). Each pattern reports the repeated sequence, how long it is, what is lost, how long the product would be and whether the deletion shifts the reading frame; `frameshift_share` is the share of patterns found that do, which is what makes one guide a better knockout than another. Patterns are ranked by microhomology length and then by how little resection they need. No efficiency score is given: the published scoring equation could not be checked, and an invented number would be read as a prediction of which deletion you will get. Apply one with crispr_edit and `repair` of kind `mmej`.",
            crispr_mmej,
        )
        .menu("Experiments/Predicted End-Joining Deletions…")
        .example(json!({"guide": "GCATCAGTACGTGCATTCAG"}))
        .example(json!({"guide": "grEGFP", "min_microhomology": 2, "window": 25, "count": 10})),
        CommandSpec::query(
            "crispr_offtargets",
            "CRISPR Off-Targets",
            "The other places a guide could cut, in a space you choose. SnappieSnap ships no genomes, so the search space is explicit: the active document by default, `documents` (open tabs by id), `all_open`, and `file` (a FASTA or GenBank file — a genome, a transcriptome or a vector set, every record searched under its own name). Each hit reports where it is, the protospacer and PAM as read on their own strand, how many positions differ from the spacer and which ones (counted both from the 5' end and out from the PAM), whether any falls in the 12-base PAM-proximal seed, and the features it would cut through. For a 20-base spacer on a nuclease whose PAM is 3' of the protospacer, each hit also carries its MIT/Hsu score (Hsu et al. 2013) and the guide gets an aggregate specificity; where those weights don't apply the score is left out rather than stretched to fit, and the mismatch count and positions, which need no dataset, carry the answer. CFD is not computed, and the report says so. `bulges` also finds sites that need one base to loop out of the duplex — an extra base in the DNA (a DNA bulge) or one missing from it (an RNA bulge), after Lin et al. 2014 — with their own mismatch budget in `bulge_mismatches` (default 2); they are off by default, carry no MIT/Hsu score because its weights are for substitutions, and cannot be answered from an index. The report always says which way it ran, so a search without bulges never reads as one that found none. `searched` names the space: a specificity against one plasmid is not a genome-wide claim.",
            offtargets,
        )
        .needs_document(false)
        .menu("Experiments/CRISPR Off-Targets…")
        .example(json!({"guide": "GCATCAGTACGTGCATTCAG"}))
        .example(json!({"guide": "grEGFP", "max_mismatches": 3, "all_open": true}))
        .example(json!({"guide": "GCATCAGTACGTGCATTCAG", "nuclease": "SpCas9", "max_mismatches": 4, "max_hits": 50})),
        CommandSpec::session(
            "crispr_index_build",
            "Build Guide Index",
            "Index every place one nuclease could cut a FASTA or GenBank file, so later off-target searches against it skip the reading and the PAM-finding and compare packed protospacers instead. Built once and kept in the app's data folder, keyed by the file and the nuclease; `crispr_offtargets` picks it up by itself when it searches that file, and falls back to a direct scan when the file has changed. The index finds exactly what a scan finds — candidates are narrowed by the PAM-proximal seed but never required to match it, so an off-target with a mismatch in the seed is found like any other. One index holds one nuclease and one spacer length (default the nuclease's own). Nothing is downloaded: the file is one you already have. `force` rebuilds an index that is already current.",
            index_build,
        )
        .needs_document(false)
        .menu("Experiments/Build Guide Index\u{2026}")
        .example(json!({"file": "insert.fa"}))
        .example(json!({"file": "insert.fa", "nuclease": "SpCas9", "spacer_len": 20, "force": true})),
        CommandSpec::query(
            "crispr_indexes",
            "Guide Indexes",
            "The guide indexes kept in the app's data folder: what each was built from and when, which nuclease and spacer length it holds, how many sequences, bases and sites, and whether the file it was built from is still there. Use crispr_index_build to add one and crispr_index_remove to delete one.",
            indexes,
        )
        .needs_document(false)
        .example(json!({})),
        CommandSpec::session(
            "crispr_index_remove",
            "Delete Guide Index",
            "Delete a guide index from the app's data folder, by the file it was built from (and the nuclease, if there are indexes for several). The file it was built from is not touched.",
            index_remove,
        )
        .needs_document(false)
        .example(json!({"file": "insert.fa"}))
        .example(json!({"file": "insert.fa", "nuclease": "SpCas9"})),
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
        CrisprError::Doc(e) => CmdError::from(e),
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
        // What a report should print: a type VI nuclease has no PAM, and its `N` means that.
        "pam_text": n.pam_text(),
        "pam_required": n.pam_required,
        "targets_rna": n.targets_rna(),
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

#[derive(Default, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct RnaGuideParams {
    /// Which type VI nuclease (default RfxCas13d). A DNA nuclease is refused.
    nuclease: Option<String>,
    /// Where to look along the transcript, in top-strand coordinates.
    range: Option<Range>,
    /// Where to look, given as a feature's name instead of a range.
    feature: Option<String>,
    /// Spacer length; without it, the nuclease's usual length.
    spacer_len: Option<usize>,
    /// How many to return, best first (default 20).
    count: Option<usize>,
    /// Which strand of the document is the message: `forward` (the default) or `reverse`.
    strand: Option<String>,
}

fn rna_guides(s: &Session, p: RnaGuideParams) -> Result<Value, CmdError> {
    let n = pick(p.nuclease.as_deref().or(Some("RfxCas13d")))?;
    // `range`/`feature` resolve the same way as for a DNA design.
    let target = where_to_look(
        s,
        &GuideParams {
            range: p.range,
            feature: p.feature.clone(),
            ..GuideParams::default()
        },
    )?;
    let strand = match p.strand.as_deref() {
        None | Some("forward") | Some("top") => Strand::Forward,
        Some("reverse") | Some("bottom") => Strand::Reverse,
        Some(other) => {
            return Err(CmdError::invalid_params(format!(
                "'{other}' isn't a strand: write forward or reverse"
            )));
        }
    };
    let m = s.molecule()?;
    let o = rna_guide::Options {
        target,
        spacer_len: p.spacer_len,
        strand,
        count: p.count.unwrap_or(rna_guide::DEFAULT_COUNT),
        ..rna_guide::Options::default()
    };
    let report = rna_guide::candidates(m, n, &o).map_err(fail)?;
    let mut value = serde_json::to_value(&report)
        .map_err(|e| CmdError::new(ErrorCode::Internal, e.to_string()))?;
    if let Some(obj) = value.as_object_mut() {
        obj.insert("returned".to_string(), report.candidates.len().into());
    }
    Ok(value)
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

// ---------------------------------------------------------------------------
// Cutting and repairing
// ---------------------------------------------------------------------------

/// The guides a request names: each is a spacer sequence, or the name of a guide already kept
/// on the construct (whose protospacer says what its spacer is).
fn resolve_guides(
    m: &snappiesnap_doc::Molecule,
    n: &Nuclease,
    names: &[String],
) -> Result<Vec<(String, Candidate)>, CmdError> {
    if names.is_empty() {
        return Err(CmdError::invalid_params("name at least one guide"));
    }
    let mut wanted: Vec<(String, String)> = Vec::new(); // (name, spacer)
    for entry in names {
        let text: String = super::residue_bytes(entry)
            .iter()
            .map(|b| b.to_ascii_uppercase() as char)
            .collect();
        let feature = m.features().iter().find(|f| {
            f.kind == FEATURE_KIND && (f.name == *entry || f.name.eq_ignore_ascii_case(entry))
        });
        match feature {
            Some(f) => {
                let Some(seg) = f.segments.first() else {
                    return Err(CmdError::invalid_params(format!(
                        "the guide {entry} has no position on this construct"
                    )));
                };
                let bases = m.residues(seg.range)?;
                let spacer = if f.strand == Strand::Reverse {
                    revcomp_text(&bases)
                } else {
                    String::from_utf8_lossy(&bases).to_ascii_uppercase()
                };
                wanted.push((f.name.clone(), spacer));
            }
            None if !text.is_empty() && text.bytes().all(|b| b"ACGT".contains(&b)) => {
                wanted.push((entry.clone(), text));
            }
            None => {
                return Err(CmdError::new(
                    ErrorCode::NotFound,
                    format!("{entry} is neither a guide kept on this construct nor a spacer"),
                )
                .with_hint("crispr_guides designs guides; crispr_add_guide keeps one"));
            }
        }
    }
    let mut out = Vec::new();
    for (name, spacer) in wanted {
        let o = Options {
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
        match found.as_slice() {
            [one] => out.push((name, (*one).clone())),
            [] => {
                return Err(CmdError::new(
                    ErrorCode::NotFound,
                    format!(
                        "{name} ({spacer}) isn't a {} target in this construct: no PAM ({}) \
                         beside it",
                        n.name, n.pam
                    ),
                )
                .with_hint("check the nuclease: a guide designed for one does not fit another"));
            }
            several => {
                return Err(CmdError::invalid_params(format!(
                    "{name} ({spacer}) occurs {} times in this construct, so where it cuts is \
                     ambiguous",
                    several.len()
                )));
            }
        }
    }
    Ok(out)
}

fn revcomp_text(bases: &[u8]) -> String {
    bases
        .iter()
        .rev()
        .map(|b| match b.to_ascii_uppercase() {
            b'A' => 'T',
            b'T' => 'A',
            b'C' => 'G',
            b'G' => 'C',
            other => other as char,
        })
        .collect()
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct CutParams {
    /// The guides to cut with: spacer sequences, or the names of guides kept on the construct.
    guides: Vec<String>,
    /// Which nuclease (default SpCas9).
    nuclease: Option<String>,
}

fn report_json(r: &CutReport) -> Value {
    let breaks: Vec<Value> = r
        .breaks
        .iter()
        .map(|b| {
            json!({
                "guides": b.guides,
                "at": b.at,
                "cut": b.cut,
                "protospacers": b.protospacers,
                "strands": b.strands,
            })
        })
        .collect();
    json!({
        "nuclease": r.nuclease,
        "breaks": breaks,
        "lone_nicks": r.lone_nicks,
        "fragments": r.fragments,
        "linearised": r.linearised,
        "notes": r.notes,
    })
}

fn crispr_cut(s: &Session, p: CutParams) -> Result<Value, CmdError> {
    let n = pick(p.nuclease.as_deref())?;
    let m = s.molecule()?;
    let resolved = resolve_guides(m, n, &p.guides)?;
    let guides: Vec<Guide<'_>> = resolved
        .iter()
        .map(|(name, c)| Guide {
            name: name.clone(),
            candidate: c,
        })
        .collect();
    let report = cut(m, n, &guides).map_err(fail)?;
    Ok(report_json(&report))
}

/// How the break is repaired, as a command parameter.
#[derive(Deserialize, JsonSchema)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
enum RepairParams {
    /// Rejoined exactly as it was: the control, and still a target.
    Precise,
    /// A deletion and an insertion at the break, as sequencing showed them.
    Indel {
        /// Bases lost before the break (towards the start of the molecule).
        #[serde(default)]
        delete_before: usize,
        /// Bases lost after it.
        #[serde(default)]
        delete_after: usize,
        /// Bases gained at the break, 5'→3' on the top strand.
        #[serde(default)]
        insert: String,
    },
    /// The deletion microhomology predicts, by its place in the list crispr_mmej gives.
    Mmej {
        /// Which predicted deletion: 0 (the default) is the one with the longest
        /// microhomology.
        #[serde(default)]
        pattern: usize,
        /// Shortest microhomology considered (default 3).
        min_microhomology: Option<usize>,
        /// How far either side of the break to look (default 40).
        window: Option<usize>,
    },
    /// Two guides, and the stretch between them is lost.
    Excision,
    /// Homology-directed repair from a donor.
    Hdr {
        /// The donor, as an open document's id.
        document: Option<u64>,
        /// The donor, as a file.
        file: Option<String>,
        /// Shortest homology arm accepted (default 20).
        min_arm: Option<usize>,
    },
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct EditParams {
    /// The guides to cut with: spacer sequences, or the names of guides kept on the construct.
    guides: Vec<String>,
    /// Which nuclease (default SpCas9).
    nuclease: Option<String>,
    repair: RepairParams,
    /// A name for the product (default: the construct's name and what was done).
    name: Option<String>,
}

fn crispr_edit(s: &mut Session, p: EditParams) -> Result<Value, CmdError> {
    let n = pick(p.nuclease.as_deref())?;
    let donor = match &p.repair {
        RepairParams::Hdr { document, file, .. } => Some(super::cloning::load_source(
            s,
            file.as_deref(),
            *document,
            "the donor",
        )?),
        _ => None,
    };
    let m = s.molecule()?.clone();
    let resolved = resolve_guides(&m, n, &p.guides)?;
    let guides: Vec<Guide<'_>> = resolved
        .iter()
        .map(|(name, c)| Guide {
            name: name.clone(),
            candidate: c,
        })
        .collect();
    let report = cut(&m, n, &guides).map_err(fail)?;
    let how = match &p.repair {
        RepairParams::Precise => Repair::Precise,
        RepairParams::Indel {
            delete_before,
            delete_after,
            insert,
        } => Repair::Indel {
            delete_before: *delete_before,
            delete_after: *delete_after,
            insert: insert.clone(),
        },
        RepairParams::Mmej {
            pattern,
            min_microhomology,
            window,
        } => Repair::Mmej {
            pattern: *pattern,
            min_microhomology: min_microhomology.unwrap_or(mmej::DEFAULT_MIN_MICROHOMOLOGY),
            window: window.unwrap_or(mmej::DEFAULT_WINDOW),
        },
        RepairParams::Excision => Repair::Excision,
        RepairParams::Hdr { min_arm, .. } => Repair::Hdr {
            min_arm: min_arm.unwrap_or(DEFAULT_MIN_ARM),
        },
    };
    let outcome = repair(&m, &report.breaks, &how, donor.as_ref()).map_err(fail)?;
    let name = p
        .name
        .unwrap_or_else(|| format!("{} edited", m.name()))
        .chars()
        .take(200)
        .collect::<String>();
    let mut product = assemble(std::slice::from_ref(&outcome.part), outcome.topology, &name)?;
    // The history operation is one the interchange formats already know, so a file we write
    // opens elsewhere; what CRISPR did is in the details.
    let operation = match (&how, &outcome.inserted) {
        (Repair::Precise, _) => "replace",
        (Repair::Excision, _) => "remove",
        (Repair::Indel { insert, .. }, _) if insert.is_empty() => "remove",
        (
            Repair::Indel {
                delete_before,
                delete_after,
                ..
            },
            _,
        ) if *delete_before == 0 && *delete_after == 0 => "insert",
        _ => "replace",
    };
    let guide_names: Vec<String> = resolved.iter().map(|(name, _)| name.clone()).collect();
    let details = format!(
        "CRISPR with {} and {}: {}",
        n.name,
        guide_names.join(", "),
        outcome.description
    );
    let mut inputs = vec![HistoryNode::input(&m)];
    let mut summaries = vec![super::cloning::summary(
        "replace",
        &[(
            "val1",
            report.breaks.first().map_or(0, |b| b.at).to_string(),
        )],
    )];
    if let Some(d) = &donor {
        inputs.push(HistoryNode::input(d));
        summaries.push(super::cloning::summary(
            "overlapAndInsert",
            &[
                ("val1", "0".to_string()),
                ("val2", d.len().saturating_sub(1).to_string()),
            ],
        ));
    }
    super::cloning::record(&mut product, operation, &details, inputs, summaries)?;
    // Annotate what was knocked in, so the product says where the new sequence is.
    if let (Some(r), true) = (outcome.inserted, !matches!(how, Repair::Precise))
        && r.len_on(product.len()) > 0
    {
        product.add_feature(NewFeature {
            name: donor
                .as_ref()
                .map(|d| d.name().to_string())
                .unwrap_or_else(|| "inserted".to_string())
                .chars()
                .take(100)
                .collect(),
            kind: "misc_feature".to_string(),
            strand: Strand::None,
            segments: vec![Segment { range: r }],
            qualifiers: vec![Qualifier {
                name: "note".to_string(),
                values: vec![format!("added by {}", details)],
            }],
            color: None,
        })?;
    }
    // Would the nuclease cut the product again? An edit that leaves the target intact is cut
    // straight back, which is the usual reason a knock-in doesn't stick.
    let mut recut = Vec::new();
    for (name, c) in &resolved {
        for r in still_a_target(&product, n, &c.spacer).map_err(fail)? {
            recut.push(json!({ "guide": name, "spacer": c.spacer, "range": r }));
        }
    }
    let mut notes = outcome.notes.clone();
    notes.extend(report.notes.iter().cloned());
    if !recut.is_empty() {
        notes.push(format!(
            "the product is still a {} target for {}: the nuclease would cut it again. An edit \
             that is meant to stick has to change the PAM or the seed region of the \
             protospacer, with a silent mutation where that falls in a coding sequence",
            n.name,
            recut
                .iter()
                .filter_map(|r| r.get("guide").and_then(Value::as_str))
                .collect::<Vec<_>>()
                .join(", ")
        ));
    }
    let description = outcome.description.clone();
    let opened = super::cloning::open_product(s, product, false)?;
    Ok(json!({
        "product": opened,
        "description": description,
        "breaks": report.breaks.len(),
        "still_a_target": recut,
        "notes": notes,
    }))
}

// ---------------------------------------------------------------------------------------
// Guide indexes: built once from a file, kept in the data folder, used by `crispr_offtargets`.
// ---------------------------------------------------------------------------------------

/// Where indexes are kept, inside [`crate::Platform::data_dir`].
const INDEX_DIR: &str = "guide_indexes";
/// The catalogue of what is in that folder, so a listing costs one small read rather than one
/// read of every index.
const INDEX_CATALOGUE: &str = "guide_indexes/catalogue.json";
/// Most indexes kept at once.
const MAX_INDEXES: usize = 50;

/// One row of the catalogue: an index file and what it holds.
#[derive(serde::Serialize, serde::Deserialize, Clone)]
struct IndexEntry {
    /// The index file, inside the data folder.
    file: String,
    /// The file it was built from, as the user named it.
    built_from: String,
    nuclease: String,
    spacer_len: usize,
    fingerprint: String,
    built_on: String,
    sources: usize,
    bases: usize,
    sites: usize,
    #[serde(default)]
    skipped_ambiguous: usize,
    #[serde(default)]
    truncated: bool,
}

/// The data folder, or an error saying why there isn't one (the web build has none).
fn data_dir(s: &Session) -> Result<String, CmdError> {
    s.platform()
        .data_dir()
        .map(|d| d.trim_end_matches(['/', '\\']).to_string())
        .ok_or_else(|| {
            CmdError::new(
                ErrorCode::Unsupported,
                "this build has no data folder, so an index can't be kept".to_string(),
            )
            .with_hint("search the file directly: crispr_offtargets with `file`")
        })
}

/// The name of the index file for one source and nuclease: stable, so building it again
/// replaces it, and derived from the key so no path of the user's is used as a file name.
fn index_file(built_from: &str, nuclease: &str, spacer_len: usize) -> String {
    let key = format!("{built_from}\n{nuclease}\n{spacer_len}");
    let digest = crate::experiment::fingerprint(key.as_bytes());
    format!(
        "{INDEX_DIR}/{}.ssidx",
        digest.trim_start_matches("fnv1a64:")
    )
}

/// The catalogue as it stands. A missing one is empty; a damaged one is logged and treated as
/// empty rather than stopping the command.
fn catalogue(s: &Session) -> Vec<IndexEntry> {
    let Ok(dir) = data_dir(s) else {
        return Vec::new();
    };
    let path = format!("{dir}/{INDEX_CATALOGUE}");
    if !s.platform().exists(&path) {
        return Vec::new();
    }
    // A catalogue that can't be read is treated as empty: every command that uses it either
    // rewrites it or falls back to scanning, and neither needs it to be there.
    s.platform()
        .read(&path)
        .ok()
        .and_then(|b| serde_json::from_slice::<Vec<IndexEntry>>(&b).ok())
        .unwrap_or_default()
}

fn save_catalogue(s: &Session, entries: &[IndexEntry]) -> Result<(), CmdError> {
    let dir = data_dir(s)?;
    let folder = format!("{dir}/{INDEX_DIR}");
    if !s.platform().exists(&folder) {
        // A data folder that exists but has no index folder yet is the normal first run.
        let _ = s.platform().create_dir(&folder);
    }
    let path = format!("{dir}/{INDEX_CATALOGUE}");
    let bytes = serde_json::to_vec_pretty(entries)
        .map_err(|e| CmdError::new(ErrorCode::Internal, e.to_string()))?;
    s.platform()
        .write(&path, &bytes)
        .map_err(|e| CmdError::new(ErrorCode::Io, format!("cannot write {path}: {e}")))
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct IndexBuildParams {
    /// The FASTA or GenBank file to index.
    file: String,
    /// Which nuclease (default SpCas9): its PAM decides which sites exist.
    nuclease: Option<String>,
    /// Spacer length to index at (default the nuclease's own).
    spacer_len: Option<usize>,
    /// Build it again even if the one on disk is current.
    #[serde(default)]
    force: bool,
}

fn index_build(s: &mut Session, p: IndexBuildParams) -> Result<Value, CmdError> {
    use snappiesnap_bio::crispr::index::{BuildOptions, GuideIndex};
    let n = pick(p.nuclease.as_deref())?.clone();
    let dir = data_dir(s)?;
    let bytes = s
        .platform()
        .read(&p.file)
        .map_err(|e| CmdError::new(ErrorCode::Io, format!("cannot read {}: {e}", p.file)))?;
    let fingerprint = crate::experiment::fingerprint(&bytes);
    let spacer_len = p.spacer_len.unwrap_or(n.default_spacer);
    let file = index_file(&p.file, &n.name, spacer_len);
    let mut entries = catalogue(s);
    // Already built from these very bytes: nothing to do unless the caller insists.
    if !p.force
        && let Some(e) = entries.iter().find(|e| {
            e.file == file
                && e.fingerprint == fingerprint
                && s.platform().exists(&format!("{dir}/{}", e.file))
        })
    {
        return Ok(json!({
            "built": false,
            "reason": "an index of this file, for this nuclease and spacer length, is already current",
            "index": entry_json(s, e, &dir),
        }));
    }
    let molecules = records_from(&p.file, &bytes)?;
    let targets: Vec<offtarget::Target<'_>> = molecules
        .iter()
        .map(|(name, m)| offtarget::Target {
            name: name.as_str(),
            molecule: m,
        })
        .collect();
    let built_on = s
        .platform()
        .today()
        .map(|(y, m, d)| format!("{y:04}-{m:02}-{d:02}"))
        .unwrap_or_default();
    let index = GuideIndex::build(
        &targets,
        &n,
        &BuildOptions {
            spacer_len: Some(spacer_len),
            built_from: p.file.clone(),
            fingerprint: fingerprint.clone(),
            built_on: built_on.clone(),
        },
    )
    .map_err(fail)?;
    let summary = index.summary();
    let folder = format!("{dir}/{INDEX_DIR}");
    if !s.platform().exists(&folder) {
        let _ = s.platform().create_dir(&folder);
    }
    let path = format!("{dir}/{file}");
    s.platform()
        .write(&path, &index.to_bytes())
        .map_err(|e| CmdError::new(ErrorCode::Io, format!("cannot write {path}: {e}")))?;
    let entry = IndexEntry {
        file: file.clone(),
        built_from: p.file.clone(),
        nuclease: n.name.clone(),
        spacer_len,
        fingerprint,
        built_on,
        sources: summary.sources,
        bases: summary.bases,
        sites: summary.sites,
        skipped_ambiguous: summary.skipped_ambiguous,
        truncated: summary.truncated,
    };
    entries.retain(|e| e.file != file);
    entries.insert(0, entry.clone());
    entries.truncate(MAX_INDEXES);
    save_catalogue(s, &entries)?;
    // The index just written is the one a search will want next.
    s.keep_guide_index(
        format!("{path}\n{}", entry.fingerprint),
        std::sync::Arc::new(index),
    );
    let mut notes = vec![format!(
        "built from {} on {}: searches of that file now go through the index, and fall back to \
         a direct scan if it changes",
        entry.built_from,
        match entry.built_on.is_empty() {
            true => "an unrecorded date",
            false => entry.built_on.as_str(),
        }
    )];
    if summary.truncated {
        notes.push(format!(
            "the index stopped at {} sites: part of the file is not in it, and a direct scan is \
             the honest way to search that file",
            snappiesnap_bio::crispr::index::MAX_SITES
        ));
    }
    if summary.skipped_ambiguous > 0 {
        notes.push(format!(
            "{} sites were left out: the sequence or the PAM there has ambiguity codes or gaps",
            summary.skipped_ambiguous
        ));
    }
    Ok(json!({
        "built": true,
        "index": entry_json(s, &entry, &dir),
        "notes": notes,
    }))
}

fn entry_json(s: &Session, e: &IndexEntry, dir: &str) -> Value {
    json!({
        "built_from": e.built_from,
        "nuclease": e.nuclease,
        "spacer_len": e.spacer_len,
        "built_on": e.built_on,
        "sources": e.sources,
        "bases": e.bases,
        "sites": e.sites,
        "skipped_ambiguous": e.skipped_ambiguous,
        "truncated": e.truncated,
        "file": format!("{dir}/{}", e.file),
        "source_present": s.platform().exists(&e.built_from),
    })
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct NoParams {}

fn indexes(s: &Session, _p: NoParams) -> Result<Value, CmdError> {
    let dir = data_dir(s)?;
    let entries = catalogue(s);
    let rows: Vec<Value> = entries
        .iter()
        .filter(|e| s.platform().exists(&format!("{dir}/{}", e.file)))
        .map(|e| entry_json(s, e, &dir))
        .collect();
    Ok(json!({
        "folder": format!("{dir}/{INDEX_DIR}"),
        "indexes": rows,
        "notes": [
            "an index is built from a file you already have: nothing here was downloaded",
            "a search uses an index only while the file it was built from is unchanged; after \
             that it scans the file and says so",
        ],
    }))
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct IndexRemoveParams {
    /// The file the index was built from.
    file: String,
    /// Which nuclease's index, when there are several for that file.
    nuclease: Option<String>,
    /// The spacer length, when there are several.
    spacer_len: Option<usize>,
}

fn index_remove(s: &mut Session, p: IndexRemoveParams) -> Result<Value, CmdError> {
    let dir = data_dir(s)?;
    let mut entries = catalogue(s);
    let wanted: Vec<IndexEntry> = entries
        .iter()
        .filter(|e| e.built_from == p.file)
        .filter(|e| p.nuclease.as_deref().is_none_or(|n| n == e.nuclease))
        .filter(|e| p.spacer_len.is_none_or(|l| l == e.spacer_len))
        .cloned()
        .collect();
    if wanted.is_empty() {
        return Err(CmdError::new(
            ErrorCode::NotFound,
            format!("no guide index built from {}", p.file),
        )
        .with_hint("`crispr_indexes` lists the indexes there are"));
    }
    let mut removed = Vec::new();
    for e in &wanted {
        let path = format!("{dir}/{}", e.file);
        // A file already gone is not an error: the catalogue row goes either way.
        if s.platform().exists(&path) {
            s.platform().remove(&path).map_err(|err| {
                CmdError::new(ErrorCode::Io, format!("cannot delete {path}: {err}"))
            })?;
        }
        removed.push(json!({"built_from": e.built_from, "nuclease": e.nuclease, "file": path}));
    }
    entries.retain(|e| !wanted.iter().any(|w| w.file == e.file));
    save_catalogue(s, &entries)?;
    Ok(json!({"removed": removed, "left": entries.len()}))
}

/// The index to search `file` with, if there is a current one for this nuclease and spacer
/// length. `Err` says why there isn't, for the note the report carries.
fn index_for(
    s: &Session,
    file: &str,
    n: &Nuclease,
    spacer_len: usize,
) -> Result<std::sync::Arc<snappiesnap_bio::crispr::GuideIndex>, String> {
    use snappiesnap_bio::crispr::index::GuideIndex;
    let dir = data_dir(s).map_err(|e| e.message)?;
    let entry = catalogue(s)
        .into_iter()
        .find(|e| e.built_from == file && e.nuclease == n.name && e.spacer_len == spacer_len)
        .ok_or_else(|| {
            format!(
                "no index of {file} for {} at {spacer_len} bases: crispr_index_build makes one",
                n.name
            )
        })?;
    let path = format!("{dir}/{}", entry.file);
    // The file itself decides: an index built from other bytes is not used, however recent.
    let bytes = s
        .platform()
        .read(file)
        .map_err(|e| format!("cannot read {file} to check the index against it: {e}"))?;
    let fingerprint = crate::experiment::fingerprint(&bytes);
    if fingerprint != entry.fingerprint {
        return Err(format!(
            "{file} has changed since its index was built, so the file itself was searched: \
             crispr_index_build builds it again"
        ));
    }
    let key = format!("{path}\n{fingerprint}");
    if let Some(held) = s.cached_guide_index(&key) {
        return Ok(held);
    }
    let bytes = s
        .platform()
        .read(&path)
        .map_err(|e| format!("cannot read the index {path}: {e}"))?;
    let index = GuideIndex::from_bytes(&bytes).map_err(|e| format!("{path}: {e}"))?;
    if index.fingerprint() != fingerprint {
        return Err(format!(
            "the index {path} was built from other bytes than {file} holds now: the file itself \
             was searched"
        ));
    }
    let index = std::sync::Arc::new(index);
    s.keep_guide_index(key, std::sync::Arc::clone(&index));
    Ok(index)
}

/// Most records taken from one file as search space, so a huge multi-FASTA can't exhaust
/// memory before the byte cap in [`snappiesnap_bio::crispr::offtarget::MAX_SPACE`] bites.
const MAX_RECORDS: usize = 10_000;

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct OffTargetParams {
    /// The guide to search for: a spacer sequence, or the name of a guide kept on the
    /// construct.
    guide: String,
    /// Which nuclease (default SpCas9).
    nuclease: Option<String>,
    /// Positions that may differ from the spacer (default 4).
    max_mismatches: Option<usize>,
    /// Hits returned, fewest mismatches first (default 200).
    max_hits: Option<usize>,
    /// Open documents to search, by tab id. Left out with no `file`: the active document.
    #[serde(default)]
    documents: Vec<u64>,
    /// Search every open document.
    #[serde(default)]
    all_open: bool,
    /// A FASTA or GenBank file to search: a genome, a transcriptome, a vector set. Every
    /// record in it is searched under its own name.
    file: Option<String>,
    /// Whether to search through a guide index of `file` (see crispr_index_build). Left out:
    /// one is used when the search is of that file alone and the index is current. `true`
    /// requires one and fails if there is none; `false` always scans the file.
    index: Option<bool>,
    /// Also find sites that need one base to loop out of the duplex: an extra base in the DNA
    /// (a DNA bulge) or one missing from it (an RNA bulge), after Lin 2014. Off by default,
    /// because the search costs more and the hit list grows. An index cannot search bulges, so
    /// asking for them runs the direct scan.
    #[serde(default)]
    bulges: bool,
    /// Mismatches allowed beside a bulge, which has its own budget (default 2).
    bulge_mismatches: Option<usize>,
}

/// The molecules a request wants searched, each under the name the report will show.
fn space(s: &Session, p: &OffTargetParams) -> Result<Vec<(String, Molecule)>, CmdError> {
    let mut out: Vec<(String, Molecule)> = Vec::new();
    if p.all_open {
        for d in s.documents() {
            if let Some(doc) = s.document_by_id(d.id) {
                out.push((doc.molecule.name().to_string(), doc.molecule.clone()));
            }
        }
    } else {
        for id in &p.documents {
            let doc = s.document_by_id(*id).ok_or_else(|| {
                CmdError::new(ErrorCode::NotFound, format!("no open document {id}"))
                    .with_hint("`documents` lists the open documents and their ids")
            })?;
            out.push((doc.molecule.name().to_string(), doc.molecule.clone()));
        }
    }
    if let Some(path) = p.file.as_deref() {
        out.extend(records(s, path)?);
    }
    if out.is_empty() {
        // Nothing named: the construct in front of the user is the honest default, and the
        // report says that is all that was searched.
        out.push((s.molecule()?.name().to_string(), s.molecule()?.clone()));
    }
    Ok(out)
}

/// Every record of a file as its own molecule. A multi-record FASTA is a genome or a vector
/// set: searching only its first record would quietly miss most of the space.
fn records(s: &Session, path: &str) -> Result<Vec<(String, Molecule)>, CmdError> {
    let bytes = s
        .platform()
        .read(path)
        .map_err(|e| CmdError::new(ErrorCode::Io, format!("cannot read {path}: {e}")))?;
    records_from(path, &bytes)
}

/// The same, for a file already read: building an index needs the bytes anyway, to fingerprint
/// them.
fn records_from(path: &str, bytes: &[u8]) -> Result<Vec<(String, Molecule)>, CmdError> {
    if snappiesnap_io::Format::detect(path, bytes) == Some(snappiesnap_io::Format::Fasta) {
        let file = snappiesnap_formats::fasta::FastaFile::parse(bytes)
            .map_err(|e| CmdError::new(ErrorCode::InvalidInput, e.to_string()))?;
        let mut out = Vec::new();
        for (i, r) in file.records.iter().take(MAX_RECORDS).enumerate() {
            let name = match r.name() {
                "" => format!("{path} record {}", i + 1),
                n => n.to_string(),
            };
            let Ok(seq) =
                snappiesnap_doc::Seq::new(snappiesnap_doc::Alphabet::Dna, r.residues.clone())
            else {
                // Not DNA: a protein record in the file is simply not search space.
                continue;
            };
            let Ok(m) =
                snappiesnap_doc::Molecule::new(&name, seq, snappiesnap_doc::Topology::Linear)
            else {
                continue;
            };
            out.push((name, m));
        }
        if out.is_empty() {
            return Err(CmdError::new(
                ErrorCode::InvalidInput,
                format!("{path} holds no DNA records to search"),
            ));
        }
        return Ok(out);
    }
    let m = snappiesnap_io::import(path, bytes)?.molecule;
    Ok(vec![(m.name().to_string(), m)])
}

fn offtargets(s: &Session, p: OffTargetParams) -> Result<Value, CmdError> {
    let n = pick(p.nuclease.as_deref())?;
    // A guide kept on the construct in front of the user is looked up by name; otherwise the
    // request carries the spacer itself, which is how a guide designed elsewhere is checked
    // against a genome file.
    let text: String = super::residue_bytes(&p.guide)
        .iter()
        .map(|b| b.to_ascii_uppercase() as char)
        .collect();
    let plain = !text.is_empty() && text.bytes().all(|b| b"ACGT".contains(&b));
    let kept = s
        .molecule()
        .ok()
        .and_then(|m| resolve_guides(m, n, std::slice::from_ref(&p.guide)).ok())
        .and_then(|v| v.into_iter().next());
    let (name, spacer) = match (kept, plain) {
        (Some((name, c)), _) => (name, c.spacer),
        (None, true) => (p.guide.clone(), text),
        (None, false) => {
            return Err(CmdError::new(
                ErrorCode::NotFound,
                format!(
                    "{} is neither a guide kept on this construct nor a spacer",
                    p.guide
                ),
            )
            .with_hint("crispr_guides designs guides; crispr_add_guide keeps one"));
        }
    };
    let params = offtarget::Params {
        max_mismatches: p.max_mismatches.unwrap_or(offtarget::DEFAULT_MISMATCHES),
        max_hits: p.max_hits.unwrap_or(offtarget::DEFAULT_HITS),
        bulges: usize::from(p.bulges),
        bulge_mismatches: p
            .bulge_mismatches
            .unwrap_or(offtarget::DEFAULT_BULGE_MISMATCHES),
    };
    // An index covers one file, so it is only the answer when that file is the whole space.
    // It holds one fixed-length site per PAM, so it cannot answer a bulged search either.
    let only_file = p.documents.is_empty() && !p.all_open;
    let wanted = p.index.unwrap_or(true) && !p.bulges;
    if p.index == Some(true) && p.bulges {
        return Err(CmdError::invalid_params(
            "an index cannot search bulges: it holds one fixed-length site per PAM. Leave \
             `index` out, or ask for no bulges",
        ));
    }
    let mut why: Option<String> = None;
    let mut report = None;
    match (p.file.as_deref(), only_file, wanted) {
        (Some(file), true, true) => match index_for(s, file, n, spacer.len()) {
            Ok(index) => report = Some(index.search(&name, &spacer, n, &params).map_err(fail)?),
            Err(e) if p.index == Some(true) => {
                return Err(CmdError::new(ErrorCode::NotFound, e)
                    .with_hint("crispr_index_build builds one, or leave `index` out to scan"));
            }
            Err(e) => why = Some(e),
        },
        (_, _, _) if p.index == Some(true) => {
            return Err(CmdError::invalid_params(
                "an index covers one file: give `file` on its own to search through one",
            ));
        }
        _ => {}
    }
    let mut report = match report {
        Some(r) => r,
        None => {
            let molecules = space(s, &p)?;
            let targets: Vec<offtarget::Target<'_>> = molecules
                .iter()
                .map(|(name, m)| offtarget::Target {
                    name: name.as_str(),
                    molecule: m,
                })
                .collect();
            let mut r = offtarget::search(&name, &spacer, n, &targets, &params).map_err(fail)?;
            if let Some(e) = why {
                r.notes.push(e);
            }
            r
        }
    };
    // CFD is scored only with weights the user installed themselves: SnappieSnap ships none
    // (see `cmd::cfd`). Without them the report already says CFD was not computed.
    if let Some((matrix, source)) = super::cfd::installed(s) {
        cfd::annotate(&mut report, &matrix, n, &source);
    }
    let mut value = serde_json::to_value(&report)
        .map_err(|e| CmdError::new(ErrorCode::Internal, e.to_string()))?;
    if let Some(o) = value.as_object_mut() {
        o.insert(
            "searched".to_string(),
            Value::String(offtarget::space_line(&report.space)),
        );
    }
    Ok(value)
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct MmejParams {
    /// The guide whose break to predict for: a spacer sequence, or the name of a guide kept on
    /// the construct.
    guide: String,
    /// Which nuclease (default SpCas9).
    nuclease: Option<String>,
    /// Shortest microhomology to report (default 3).
    min_microhomology: Option<usize>,
    /// How far either side of the break to look (default 40).
    window: Option<usize>,
    /// Patterns returned, best first (default 50).
    count: Option<usize>,
}

fn crispr_mmej(s: &Session, p: MmejParams) -> Result<Value, CmdError> {
    let n = pick(p.nuclease.as_deref())?;
    let m = s.molecule()?;
    let resolved = resolve_guides(m, n, std::slice::from_ref(&p.guide))?;
    let (name, candidate) = resolved
        .into_iter()
        .next()
        .ok_or_else(|| CmdError::invalid_params("name a guide"))?;
    let guides = [Guide {
        name: name.clone(),
        candidate: &candidate,
    }];
    let report = cut(m, n, &guides).map_err(fail)?;
    let b = report.breaks.first().ok_or_else(|| {
        CmdError::new(
            ErrorCode::InvalidInput,
            format!("{name} makes no double-strand break on this construct"),
        )
        .with_hint("a lone nickase nicks one strand; end joining needs a break")
    })?;
    let o = mmej::Options {
        min_microhomology: p
            .min_microhomology
            .unwrap_or(mmej::DEFAULT_MIN_MICROHOMOLOGY),
        window: p.window.unwrap_or(mmej::DEFAULT_WINDOW),
        count: p.count.unwrap_or(50),
    };
    let found = mmej::patterns(m, b.at, &o).map_err(fail)?;
    let mut value = serde_json::to_value(&found)
        .map_err(|e| CmdError::new(ErrorCode::Internal, e.to_string()))?;
    if let Some(obj) = value.as_object_mut() {
        obj.insert("guide".to_string(), Value::String(name));
    }
    Ok(value)
}

fn base_editors(_s: &Session, p: FilterParams) -> Result<Value, CmdError> {
    let wanted = p.filter.unwrap_or_default().to_ascii_lowercase();
    let rows: Vec<Value> = base_edit::builtin()
        .values()
        .filter(|e| wanted.is_empty() || e.name.to_ascii_lowercase().contains(&wanted))
        .map(|e| {
            json!({
                "name": e.name,
                "from": e.from,
                "to": e.to,
                "window": [e.window.0, e.window.1],
                "nuclease": e.nuclease,
                "reference": e.reference,
                "notes": e.notes,
            })
        })
        .collect();
    Ok(json!({
        "editors": rows,
        "notes": [
            "window positions are 1-based from the PAM-distal end of the spacer, with the PAM \
             at 21-23",
            "only editors whose window could be checked against the published literature are \
             here; for another, name the nearest and give `window`",
        ],
    }))
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct PrimeEditParams {
    /// The guide: a spacer sequence, or the name of a guide kept on the construct.
    guide: String,
    /// Which nuclease (default SpCas9-H840A, the nickase prime editors are built on).
    nuclease: Option<String>,
    /// Where the change starts, as a 1-based position on the top strand.
    at: usize,
    /// How many bases are replaced; 0 for a pure insertion.
    #[serde(default)]
    replace: usize,
    /// What is written there, 5'->3' on the top strand; empty for a pure deletion.
    #[serde(default)]
    insert: String,
    /// Length of the primer binding site (default 13).
    pbs: Option<usize>,
    /// Unchanged bases the template carries beyond the edit, so the new flap can anneal
    /// (default 13).
    homology: Option<usize>,
    /// Also look for second-nick guides, PE3 and PE3b (default true).
    pe3: Option<bool>,
    /// Report the design without making the product.
    #[serde(default)]
    preview: bool,
    /// What to call the product.
    name: Option<String>,
}

fn crispr_prime_edit(s: &mut Session, p: PrimeEditParams) -> Result<Value, CmdError> {
    let n = pick(Some(p.nuclease.as_deref().unwrap_or("SpCas9-H840A")))?;
    let m = s.molecule()?.clone();
    let resolved = resolve_guides(&m, n, std::slice::from_ref(&p.guide))?;
    let (name, candidate) = resolved
        .into_iter()
        .next()
        .ok_or_else(|| CmdError::invalid_params("name a guide"))?;
    let at =
        p.at.checked_sub(1)
            .ok_or_else(|| CmdError::invalid_params("positions start at 1"))?;
    let e = prime::Edit {
        at,
        replace: p.replace,
        insert: p.insert,
    };
    let o = prime::Options {
        pbs: p.pbs.unwrap_or(prime::DEFAULT_PBS),
        homology: p.homology.unwrap_or(prime::DEFAULT_HOMOLOGY),
        pe3: p.pe3.unwrap_or(true),
        ..prime::Options::default()
    };
    let report = prime::design(&m, &candidate, &name, n, &e, &o).map_err(fail)?;
    let mut value = serde_json::to_value(&report)
        .map_err(|err| CmdError::new(ErrorCode::Internal, err.to_string()))?;
    let description = prime::describe(&report);
    if let Some(obj) = value.as_object_mut() {
        obj.insert(
            "description".to_string(),
            Value::String(description.clone()),
        );
    }
    if p.preview {
        return Ok(value);
    }
    let mut product = prime::apply(&m, &report).map_err(fail)?;
    product.rename(
        &p.name
            .unwrap_or_else(|| format!("{} prime edited", m.name()))
            .chars()
            .take(200)
            .collect::<String>(),
    )?;
    super::cloning::record(
        &mut product,
        "replace",
        &format!("prime editing with {name}: {description}"),
        vec![HistoryNode::input(&m)],
        vec![super::cloning::summary(
            "replace",
            &[("val1", report.edit.start.to_string())],
        )],
    )?;
    let opened = super::cloning::open_product(s, product, false)?;
    if let Some(obj) = value.as_object_mut() {
        obj.insert("product".to_string(), opened);
    }
    Ok(value)
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct BaseEditParams {
    /// The guide: a spacer sequence, or the name of a guide kept on the construct.
    guide: String,
    /// Which base editor (default BE3). `crispr_base_editors` lists them.
    editor: Option<String>,
    /// Override the editor's activity window: its first position, 1-based from the PAM-distal
    /// end of the spacer.
    window_start: Option<usize>,
    /// Override its last position.
    window_end: Option<usize>,
    /// The position the edit is wanted at, 1-based from the PAM-distal end. Every other change
    /// in the window is then marked a bystander.
    intended: Option<usize>,
    /// Report what would change without making the product.
    #[serde(default)]
    preview: bool,
    /// What to call the product.
    name: Option<String>,
}

fn crispr_base_edit(s: &mut Session, p: BaseEditParams) -> Result<Value, CmdError> {
    let editor_name = p.editor.as_deref().unwrap_or("BE3");
    let e = base_edit::lookup(editor_name).ok_or_else(|| {
        CmdError::new(
            ErrorCode::NotFound,
            format!("no base editor called {editor_name}"),
        )
        .with_hint("crispr_base_editors lists the ones available")
    })?;
    // The guide is located with the nuclease the editor is built on, so its window is counted
    // from the right end of the spacer.
    let n = pick(Some(&e.nuclease))?;
    let m = s.molecule()?.clone();
    let resolved = resolve_guides(&m, n, std::slice::from_ref(&p.guide))?;
    let (name, candidate) = resolved
        .into_iter()
        .next()
        .ok_or_else(|| CmdError::invalid_params("name a guide"))?;
    let window = match (p.window_start, p.window_end) {
        (None, None) => None,
        (a, b) => Some((a.unwrap_or(e.window.0), b.unwrap_or(e.window.1))),
    };
    let o = base_edit::Options {
        window,
        intended: p.intended,
    };
    let report = base_edit::edits(&m, &candidate, &name, e, &o).map_err(fail)?;
    let mut value = serde_json::to_value(&report)
        .map_err(|err| CmdError::new(ErrorCode::Internal, err.to_string()))?;
    let description = base_edit::describe(&report);
    if let Some(obj) = value.as_object_mut() {
        obj.insert(
            "description".to_string(),
            Value::String(description.clone()),
        );
    }
    if p.preview {
        return Ok(value);
    }
    let mut product = base_edit::apply(&m, &report).map_err(fail)?;
    product.rename(
        &p.name
            .unwrap_or_else(|| format!("{} {}", m.name(), e.name))
            .chars()
            .take(200)
            .collect::<String>(),
    )?;
    let details = format!("base editing with {} and {name}: {description}", e.name);
    // A base edit substitutes bases without changing the length, which the interchange
    // formats call a replacement.
    super::cloning::record(
        &mut product,
        "replace",
        &details,
        vec![HistoryNode::input(&m)],
        vec![super::cloning::summary(
            "replace",
            &[(
                "val1",
                report.changes.first().map_or(0, |c| c.at).to_string(),
            )],
        )],
    )?;
    let opened = super::cloning::open_product(s, product, false)?;
    if let Some(obj) = value.as_object_mut() {
        obj.insert("product".to_string(), opened);
    }
    Ok(value)
}
