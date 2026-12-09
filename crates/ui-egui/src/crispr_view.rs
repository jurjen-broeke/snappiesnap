//! The CRISPR tab: design guide RNAs against the open construct, look at why each one scored
//! as it did, name them and keep them.
//!
//! A kept guide is a feature over its protospacer, so it appears on the map and in the
//! sequence view at once, and is renamed in the Features tab like any other feature. The name
//! offered here can be edited before keeping it.

use eframe::egui::{self, RichText, Sense, Ui, vec2};
use serde_json::{Value, json};
use snappiesnap_engine::Session;
use snappiesnap_engine::bio::crispr::{FEATURE_KIND, NAME_PREFIX};
use snappiesnap_engine::doc::{Range, Strand};

use crate::theme::Tokens;

/// What the user asked for in the panel.
#[derive(Debug, Clone, PartialEq)]
pub enum CrisprAction {
    /// Run `crispr_guides` with these params.
    Design(Value),
    /// Run `crispr_rna_guides` with these params: guides against a transcript.
    RnaDesign(Value),
    /// Select a protospacer on the molecule.
    Select(Range),
    /// Keep a guide: `crispr_add_guide` params.
    Add(Value),
    /// Put the two ordering oligos on the clipboard.
    Copy(String),
    /// Simulate the edit: `crispr_edit` params.
    Edit(Value),
    /// Search for off-targets: `crispr_offtargets` params.
    OffTargets(Value),
    /// Choose the file to search (and index): opens the system's file picker.
    PickOffTargetFile,
    /// Build a guide index of that file: `crispr_index_build` params.
    BuildIndex(Value),
    /// Predict the deletions end joining makes likely: `crispr_mmej` params.
    Deletions(Value),
    /// Choose the file holding the user's own CFD weights, and install them.
    InstallCfd,
    /// Delete the installed CFD weights.
    RemoveCfd,
    /// Preview or make a base edit: `crispr_base_edit` params.
    BaseEdit(Value),
    /// Preview or make a prime edit: `crispr_prime_edit` params.
    PrimeEdit(Value),
}

/// One base a base editor would change, as shown.
#[derive(Debug, Clone, PartialEq)]
pub struct ShownChange {
    /// Where in the spacer, 1-based from the PAM-distal end.
    pub position: usize,
    /// Where in the molecule, 0-based on the top strand.
    pub at: usize,
    pub from: String,
    pub to: String,
    pub intended: bool,
    pub in_features: Vec<String>,
    /// What it does to a protein, as one line each.
    pub protein: Vec<String>,
    /// Whether any of those makes a stop codon.
    pub stop_gained: bool,
}

/// What one base edit would do.
#[derive(Debug, Clone, PartialEq)]
pub struct BaseEdits {
    pub editor: String,
    pub guide: String,
    pub window: (usize, usize),
    pub window_sequence: String,
    pub changes: Vec<ShownChange>,
    pub bystanders: usize,
    pub description: String,
    /// Set when the product was made rather than previewed.
    pub product: Option<String>,
    pub notes: Vec<String>,
}

/// A second nicking guide, as shown.
#[derive(Debug, Clone, PartialEq)]
pub struct ShownNick {
    pub spacer: String,
    pub pam: String,
    pub protospacer: Range,
    pub nick: usize,
    /// Downstream of the pegRNA's nick is positive, upstream negative.
    pub offset: i64,
    pub pe3b: bool,
    pub score: f64,
}

/// What one prime edit would do.
#[derive(Debug, Clone, PartialEq)]
pub struct PrimeEdit {
    pub guide: String,
    pub nick: usize,
    pub kind: String,
    pub replaced: String,
    pub inserted: String,
    pub nick_to_edit: usize,
    pub flap: String,
    pub spacer: String,
    pub rtt: String,
    pub pbs: String,
    pub extension: String,
    pub pbs_gc_percent: f64,
    pub pbs_tm: Option<f64>,
    pub edit: Range,
    pub recut: usize,
    pub nicking_guides: Vec<ShownNick>,
    pub description: String,
    /// Set when the product was made rather than previewed.
    pub product: Option<String>,
    pub warnings: Vec<String>,
    pub notes: Vec<String>,
}

/// One deletion end joining makes likely, as shown.
#[derive(Debug, Clone, PartialEq)]
pub struct ShownPattern {
    pub microhomology: String,
    pub length: usize,
    pub deleted: Range,
    pub deleted_length: usize,
    pub frameshift: bool,
    pub product_length: usize,
}

/// What one end-joining prediction found.
#[derive(Debug, Clone, PartialEq)]
pub struct Deletions {
    pub guide: String,
    pub at: usize,
    pub patterns: Vec<ShownPattern>,
    pub found: usize,
    pub frameshifting: usize,
    pub frameshift_share: Option<f64>,
    pub notes: Vec<String>,
}

/// One place a guide could cut, as shown.
#[derive(Debug, Clone, PartialEq)]
pub struct ShownHit {
    pub source: String,
    pub range: Range,
    pub strand: Strand,
    pub protospacer: String,
    pub pam: String,
    pub mismatches: usize,
    /// Which positions differ, 1-based from the 5' end of the spacer.
    pub positions: Vec<usize>,
    pub in_seed: bool,
    /// The looped-out base in words, when this hit needed a bulge.
    pub bulge: Option<String>,
    pub score: Option<f64>,
    /// The CFD score, 0-1, when the user has installed the matrix it needs. SnappieSnap ships
    /// no CFD weights, so this is `None` until they do.
    pub cfd: Option<f64>,
    pub in_features: Vec<String>,
    pub exact: bool,
}

/// What one off-target search found.
#[derive(Debug, Clone, PartialEq)]
pub struct OffTargets {
    pub guide: String,
    pub spacer: String,
    pub specificity: Option<f64>,
    /// The same aggregate from the CFD scores, when a matrix is installed.
    pub cfd_specificity: Option<f64>,
    /// Whether any hit carries a CFD score, which is how the panel knows to show the column.
    pub has_cfd: bool,
    /// What was searched, in words. Always shown beside the number.
    pub searched: String,
    pub hits: Vec<ShownHit>,
    pub found: usize,
    pub notes: Vec<String>,
}

/// How the break is repaired, as the panel offers it.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum RepairKind {
    /// Rejoined exactly: the control.
    Precise,
    /// A stated deletion and insertion, as sequencing showed.
    #[default]
    Indel,
    /// Two guides, losing what lies between them.
    Excision,
    /// A donor knocked in.
    Hdr,
}

impl RepairKind {
    pub const ALL: [RepairKind; 4] = [
        RepairKind::Indel,
        RepairKind::Hdr,
        RepairKind::Excision,
        RepairKind::Precise,
    ];

    pub fn label(self) -> &'static str {
        match self {
            RepairKind::Precise => "Rejoined exactly",
            RepairKind::Indel => "Indel at the break",
            RepairKind::Excision => "Excise between two guides",
            RepairKind::Hdr => "Knock in a donor",
        }
    }

    fn hint(self) -> &'static str {
        match self {
            RepairKind::Precise => {
                "The control: the break is rejoined as it was, so the nuclease can cut it again"
            }
            RepairKind::Indel => {
                "What end-joining usually leaves. Put in the numbers sequencing showed to carry \
                 on from the construct a clone really has"
            }
            RepairKind::Excision => "Two guides cut, and the stretch between them is lost",
            RepairKind::Hdr => {
                "The donor's homology arms are found by matching its ends against this \
                 construct, not taken on trust"
            }
        }
    }
}

/// One designed guide as shown.
#[derive(Debug, Clone, PartialEq)]
pub struct ShownGuide {
    /// The name to keep it under; editable before keeping.
    pub name: String,
    pub spacer: String,
    pub pam: String,
    pub protospacer: Range,
    pub strand: Strand,
    /// Where each strand is cut, as a count of residues before the cut.
    pub cut: (Option<usize>, Option<usize>),
    pub overhang: String,
    pub gc: f64,
    pub score: f64,
    pub in_features: Vec<String>,
    pub warnings: Vec<String>,
    /// Forward and reverse ordering oligos, where they could be written.
    pub oligos: Option<(String, String)>,
    pub oligo_notes: Vec<String>,
}

pub struct CrisprState {
    pub nuclease: String,
    /// 0: the nuclease's usual spacer length.
    pub spacer_len: usize,
    pub count: usize,
    pub u6: bool,
    /// Only look inside the selection.
    pub selection_only: bool,
    /// Enzymes the guide vector is cut with, comma-separated.
    pub avoid: String,
    /// The results, or the error the command gave.
    pub results: Option<Result<Vec<ShownGuide>, String>>,
    /// What the scan reported about itself.
    pub notes: Vec<String>,
    pub found: usize,
    /// The guides chosen for the edit, by name.
    pub cutting_with: Vec<String>,
    pub repair: RepairKind,
    pub delete_before: usize,
    pub delete_after: usize,
    pub insert: String,
    /// The donor, as an open document's id.
    pub donor: Option<u64>,
    pub min_arm: usize,
    /// What the last simulated edit said.
    pub edit_result: Option<Result<String, String>>,
    /// The guide the off-target search is for, by name.
    pub checking: Option<String>,
    /// Positions that may differ from the spacer.
    pub ot_mismatches: usize,
    /// Search every open tab, not just this construct.
    pub ot_all_open: bool,
    /// A FASTA or GenBank file to search as well: a genome, a transcriptome, a vector set.
    pub ot_file: String,
    /// Also find sites that need one base to loop out of the duplex (Lin 2014).
    pub ot_bulges: bool,
    /// Mismatches allowed beside a bulge.
    pub ot_bulge_mismatches: usize,
    /// What the last index build said.
    pub index_result: Option<Result<String, String>>,
    /// What installing or removing the CFD weights said, shown where the button is.
    pub cfd_result: Option<Result<String, String>>,
    /// Whether a CFD matrix is installed, so the panel can say what the column means.
    pub cfd_installed: bool,
    /// What the last off-target search found.
    pub off_targets: Option<Result<OffTargets, String>>,
    /// The guide the end-joining prediction is for, by name.
    pub joining: Option<String>,
    /// Shortest microhomology reported.
    pub min_microhomology: usize,
    /// How far either side of the break to look.
    pub mmej_window: usize,
    /// What the last end-joining prediction found.
    pub deletions: Option<Result<Deletions, String>>,
    /// The guide the base edit is for, by name.
    pub editing: Option<String>,
    /// Which base editor.
    pub editor: String,
    /// What the last base edit previewed or made.
    pub base_edits: Option<Result<BaseEdits, String>>,
    /// The guide the prime edit is for, by name.
    pub priming: Option<String>,
    /// Where the prime edit starts, 1-based on the top strand.
    pub pe_at: usize,
    /// How many bases it replaces.
    pub pe_replace: usize,
    /// What it writes in.
    pub pe_insert: String,
    /// Length of the primer binding site.
    pub pe_pbs: usize,
    /// Unchanged bases the template carries beyond the edit.
    pub pe_homology: usize,
    /// Look for second-nick guides too.
    pub pe_pe3: bool,
    /// What the last prime edit previewed or made.
    pub prime_edits: Option<Result<PrimeEdit, String>>,
    /// Which type VI nuclease to design RNA-targeting guides with.
    pub rna_nuclease: String,
    /// Read the bottom strand as the message instead of the top one.
    pub rna_reverse: bool,
    /// How many RNA-targeting guides to return.
    pub rna_count: usize,
    /// Only look inside the selection.
    pub rna_selection_only: bool,
    /// What the last RNA-targeting design found.
    pub rna_guides: Option<Result<RnaGuides, String>>,
}

/// One guide against a transcript, as shown.
#[derive(Debug, Clone, PartialEq)]
pub struct ShownRnaGuide {
    /// The crRNA spacer, written as RNA.
    pub spacer: String,
    /// The stretch of message it pairs with.
    pub target: String,
    pub range: Range,
    pub gc: f64,
    pub score: f64,
    /// ΔG of the spacer's own fold, and of the target window's.
    pub spacer_fold: Option<f64>,
    pub target_fold: Option<f64>,
    pub in_features: Vec<String>,
    pub warnings: Vec<String>,
}

/// What one RNA-targeting design found.
#[derive(Debug, Clone, PartialEq)]
pub struct RnaGuides {
    pub nuclease: String,
    pub spacer_len: usize,
    pub found: usize,
    pub guides: Vec<ShownRnaGuide>,
    pub notes: Vec<String>,
}

impl Default for CrisprState {
    fn default() -> Self {
        CrisprState {
            nuclease: "SpCas9".to_string(),
            spacer_len: 0,
            count: 20,
            u6: true,
            selection_only: true,
            avoid: "BbsI, BsmBI".to_string(),
            results: None,
            notes: Vec::new(),
            found: 0,
            cfd_result: None,
            cfd_installed: false,
            cutting_with: Vec::new(),
            repair: RepairKind::default(),
            delete_before: 0,
            delete_after: 4,
            insert: String::new(),
            donor: None,
            min_arm: 30,
            edit_result: None,
            checking: None,
            ot_mismatches: 3,
            ot_all_open: false,
            ot_file: String::new(),
            ot_bulges: false,
            ot_bulge_mismatches: 2,
            index_result: None,
            off_targets: None,
            joining: None,
            min_microhomology: 3,
            mmej_window: 40,
            deletions: None,
            editing: None,
            editor: "BE3".to_string(),
            base_edits: None,
            priming: None,
            pe_at: 1,
            pe_replace: 1,
            pe_insert: String::new(),
            pe_pbs: snappiesnap_engine::bio::crispr::prime::DEFAULT_PBS,
            pe_homology: snappiesnap_engine::bio::crispr::prime::DEFAULT_HOMOLOGY,
            pe_pe3: true,
            prime_edits: None,
            rna_nuclease: "RfxCas13d".to_string(),
            rna_reverse: false,
            rna_count: 20,
            rna_selection_only: true,
            rna_guides: None,
        }
    }
}

impl CrisprState {
    /// The `crispr_edit` params for the guides and repair chosen.
    pub fn edit_params(&self) -> Value {
        let repair = match self.repair {
            RepairKind::Precise => json!({"kind": "precise"}),
            RepairKind::Excision => json!({"kind": "excision"}),
            RepairKind::Indel => json!({
                "kind": "indel",
                "delete_before": self.delete_before,
                "delete_after": self.delete_after,
                "insert": self.insert,
            }),
            RepairKind::Hdr => json!({
                "kind": "hdr",
                "document": self.donor,
                "min_arm": self.min_arm,
            }),
        };
        json!({ "guides": self.cutting_with, "nuclease": self.nuclease, "repair": repair })
    }

    /// Keep what `crispr_edit` answered, as one line to show.
    pub fn set_edit_result(&mut self, answer: Result<Value, String>) {
        self.edit_result = Some(answer.map(|v| {
            let name = v
                .get("product")
                .and_then(|p| p.get("name"))
                .and_then(Value::as_str)
                .unwrap_or("the product");
            let length = v
                .get("product")
                .and_then(|p| p.get("length"))
                .and_then(Value::as_u64)
                .unwrap_or(0);
            let description = v
                .get("description")
                .and_then(Value::as_str)
                .unwrap_or_default();
            let recut = v
                .get("still_a_target")
                .and_then(Value::as_array)
                .is_some_and(|a| !a.is_empty());
            format!(
                "{name} ({length} bp) opened in a new tab: {description}.{}",
                if recut {
                    " The nuclease would cut it again."
                } else {
                    ""
                }
            )
        }));
    }

    /// The `crispr_offtargets` params for the guide and space chosen.
    pub fn offtarget_params(&self) -> Value {
        let mut p = json!({
            "guide": self.checking.clone().unwrap_or_default(),
            "nuclease": self.nuclease,
            "max_mismatches": self.ot_mismatches,
            "all_open": self.ot_all_open,
            "bulges": self.ot_bulges,
            "bulge_mismatches": self.ot_bulge_mismatches,
        });
        let file = self.ot_file.trim();
        if let (false, Some(o)) = (file.is_empty(), p.as_object_mut()) {
            o.insert("file".to_string(), json!(file));
        }
        p
    }

    /// The `crispr_index_build` params for the file and nuclease chosen.
    pub fn index_params(&self) -> Value {
        json!({"file": self.ot_file.trim(), "nuclease": self.nuclease})
    }

    /// Keep what `crispr_offtargets` answered.
    pub fn set_off_targets(&mut self, answer: Result<Value, String>) {
        self.off_targets = Some(answer.map(|v| {
            OffTargets {
                guide: v
                    .get("guide")
                    .and_then(Value::as_str)
                    .unwrap_or_default()
                    .to_string(),
                spacer: v
                    .get("spacer")
                    .and_then(Value::as_str)
                    .unwrap_or_default()
                    .to_string(),
                specificity: v.get("specificity").and_then(Value::as_f64),
                cfd_specificity: v.get("cfd_specificity").and_then(Value::as_f64),
                searched: v
                    .get("searched")
                    .and_then(Value::as_str)
                    .unwrap_or_default()
                    .to_string(),
                found: v.get("found").and_then(Value::as_u64).unwrap_or(0) as usize,
                notes: strings(v.get("notes")),
                has_cfd: v
                    .get("hits")
                    .and_then(Value::as_array)
                    .is_some_and(|a| a.iter().any(|h| h.get("cfd").is_some_and(|c| !c.is_null()))),
                hits: v
                    .get("hits")
                    .and_then(Value::as_array)
                    .map(|a| a.iter().filter_map(parse_hit).collect())
                    .unwrap_or_default(),
            }
        }));
    }

    /// The `crispr_mmej` params for the guide chosen.
    pub fn mmej_params(&self) -> Value {
        json!({
            "guide": self.joining.clone().unwrap_or_default(),
            "nuclease": self.nuclease,
            "min_microhomology": self.min_microhomology,
            "window": self.mmej_window,
            // Enough to choose from without burying the panel; the command gives more.
            "count": 20,
        })
    }

    /// The `crispr_edit` params that apply one predicted deletion.
    pub fn mmej_edit_params(&self, pattern: usize) -> Value {
        json!({
            "guides": [self.joining.clone().unwrap_or_default()],
            "nuclease": self.nuclease,
            "repair": {
                "kind": "mmej",
                "pattern": pattern,
                "min_microhomology": self.min_microhomology,
                "window": self.mmej_window,
            },
        })
    }

    /// Keep what `crispr_mmej` answered.
    pub fn set_deletions(&mut self, answer: Result<Value, String>) {
        self.deletions = Some(answer.map(|v| {
            Deletions {
                guide: v
                    .get("guide")
                    .and_then(Value::as_str)
                    .unwrap_or_default()
                    .to_string(),
                at: v.get("at").and_then(Value::as_u64).unwrap_or(0) as usize,
                found: v.get("found").and_then(Value::as_u64).unwrap_or(0) as usize,
                frameshifting: v.get("frameshifting").and_then(Value::as_u64).unwrap_or(0) as usize,
                frameshift_share: v.get("frameshift_share").and_then(Value::as_f64),
                notes: strings(v.get("notes")),
                patterns: v
                    .get("patterns")
                    .and_then(Value::as_array)
                    .map(|a| a.iter().filter_map(parse_pattern).collect())
                    .unwrap_or_default(),
            }
        }));
    }

    /// The `crispr_base_edit` params for the guide and editor chosen.
    pub fn base_edit_params(&self, preview: bool) -> Value {
        json!({
            "guide": self.editing.clone().unwrap_or_default(),
            "editor": self.editor,
            "preview": preview,
        })
    }

    /// Keep what `crispr_base_edit` answered.
    pub fn set_base_edits(&mut self, answer: Result<Value, String>) {
        self.base_edits = Some(answer.map(|v| {
            BaseEdits {
                editor: text_at(&v, "editor"),
                guide: text_at(&v, "guide"),
                window: v
                    .get("window")
                    .and_then(Value::as_array)
                    .and_then(|a| {
                        Some((a.first()?.as_u64()? as usize, a.get(1)?.as_u64()? as usize))
                    })
                    .unwrap_or((0, 0)),
                window_sequence: text_at(&v, "window_sequence"),
                description: text_at(&v, "description"),
                bystanders: v.get("bystanders").and_then(Value::as_u64).unwrap_or(0) as usize,
                product: v
                    .get("product")
                    .and_then(|p| p.get("name"))
                    .and_then(Value::as_str)
                    .map(str::to_string),
                notes: strings(v.get("notes")),
                changes: v
                    .get("changes")
                    .and_then(Value::as_array)
                    .map(|a| a.iter().filter_map(parse_change).collect())
                    .unwrap_or_default(),
            }
        }));
    }

    /// The `crispr_prime_edit` params for the guide and edit chosen.
    pub fn prime_edit_params(&self, preview: bool) -> Value {
        json!({
            "guide": self.priming.clone().unwrap_or_default(),
            "at": self.pe_at.max(1),
            "replace": self.pe_replace,
            "insert": self.pe_insert.trim(),
            "pbs": self.pe_pbs,
            "homology": self.pe_homology,
            "pe3": self.pe_pe3,
            "preview": preview,
        })
    }

    /// Keep what `crispr_prime_edit` answered.
    pub fn set_prime_edits(&mut self, answer: Result<Value, String>) {
        self.prime_edits = Some(answer.map(|v| {
            let peg = v.get("peg");
            let field = |k: &str| {
                peg.and_then(|p| p.get(k))
                    .and_then(Value::as_str)
                    .unwrap_or_default()
                    .to_string()
            };
            PrimeEdit {
                guide: text_at(&v, "guide"),
                nick: v.get("nick").and_then(Value::as_u64).unwrap_or(0) as usize,
                kind: text_at(&v, "kind"),
                replaced: text_at(&v, "replaced"),
                inserted: text_at(&v, "inserted"),
                nick_to_edit: v.get("nick_to_edit").and_then(Value::as_u64).unwrap_or(0) as usize,
                flap: text_at(&v, "flap"),
                spacer: field("spacer"),
                rtt: field("rtt"),
                pbs: field("pbs"),
                extension: field("extension"),
                pbs_gc_percent: peg
                    .and_then(|p| p.get("pbs_gc_percent"))
                    .and_then(Value::as_f64)
                    .unwrap_or(0.0),
                pbs_tm: peg.and_then(|p| p.get("pbs_tm")).and_then(Value::as_f64),
                edit: v
                    .get("edit")
                    .and_then(|r| serde_json::from_value(r.clone()).ok())
                    .unwrap_or(Range::new(0, 0)),
                recut: v.get("recut").and_then(Value::as_array).map_or(0, Vec::len),
                description: text_at(&v, "description"),
                product: v
                    .get("product")
                    .and_then(|p| p.get("name"))
                    .and_then(Value::as_str)
                    .map(str::to_string),
                warnings: strings(v.get("warnings")),
                notes: strings(v.get("notes")),
                nicking_guides: v
                    .get("nicking_guides")
                    .and_then(Value::as_array)
                    .map(|a| a.iter().filter_map(parse_nick).collect())
                    .unwrap_or_default(),
            }
        }));
    }

    /// The `crispr_guides` params, looking in `target` when there is one.
    pub fn params(&self, target: Option<Range>) -> Value {
        let avoid: Vec<String> = self
            .avoid
            .split(',')
            .map(|s| s.trim().to_string())
            .filter(|s| !s.is_empty())
            .collect();
        let mut p = json!({
            "nuclease": self.nuclease,
            "count": self.count.clamp(1, 500),
            "u6": self.u6,
            "avoid": avoid,
        });
        if let (Some(r), Some(o)) = (target, p.as_object_mut()) {
            o.insert("range".to_string(), json!(r));
        }
        if let (true, Some(o)) = (self.spacer_len > 0, p.as_object_mut()) {
            o.insert("spacer_len".to_string(), json!(self.spacer_len));
        }
        p
    }

    /// Keep the command's answer.
    /// The `crispr_rna_guides` params for the type VI nuclease and strand chosen.
    pub fn rna_params(&self, target: Option<Range>) -> Value {
        let mut p = json!({
            "nuclease": self.rna_nuclease,
            "count": self.rna_count.clamp(1, 500),
            "strand": if self.rna_reverse { "reverse" } else { "forward" },
        });
        if let (Some(r), Some(o)) = (target, p.as_object_mut()) {
            o.insert("range".to_string(), json!(r));
        }
        p
    }

    /// Keep what `crispr_rna_guides` answered.
    pub fn set_rna_guides(&mut self, answer: Result<Value, String>) {
        self.rna_guides = Some(answer.map(|v| {
            RnaGuides {
                nuclease: text_at(&v, "nuclease"),
                spacer_len: v.get("spacer_len").and_then(Value::as_u64).unwrap_or(0) as usize,
                found: v.get("found").and_then(Value::as_u64).unwrap_or(0) as usize,
                guides: v
                    .get("candidates")
                    .and_then(Value::as_array)
                    .map(|a| a.iter().filter_map(parse_rna_guide).collect())
                    .unwrap_or_default(),
                notes: strings(v.get("notes")),
            }
        }));
    }

    pub fn set_results(&mut self, answer: Result<Value, String>) {
        match answer {
            Ok(v) => {
                self.found = v.get("found").and_then(Value::as_u64).unwrap_or(0) as usize;
                self.notes = strings(v.get("notes"));
                let guides = v
                    .get("guides")
                    .and_then(Value::as_array)
                    .map(|a| a.iter().filter_map(parse_guide).collect())
                    .unwrap_or_default();
                self.results = Some(Ok(guides));
            }
            Err(e) => {
                self.found = 0;
                self.notes.clear();
                self.results = Some(Err(e));
            }
        }
    }
}

fn text_at(v: &Value, key: &str) -> String {
    v.get(key)
        .and_then(Value::as_str)
        .unwrap_or_default()
        .to_string()
}

fn parse_change(v: &Value) -> Option<ShownChange> {
    let protein: Vec<&Value> = v
        .get("protein")
        .and_then(Value::as_array)
        .map(|a| a.iter().collect())
        .unwrap_or_default();
    Some(ShownChange {
        position: v.get("position")?.as_u64()? as usize,
        at: v.get("at")?.as_u64()? as usize,
        from: text_at(v, "top_from"),
        to: text_at(v, "top_to"),
        intended: v.get("intended").and_then(Value::as_bool).unwrap_or(false),
        in_features: strings(v.get("in_features")),
        stop_gained: protein
            .iter()
            .any(|p| p.get("stop_gained").and_then(Value::as_bool) == Some(true)),
        protein: protein
            .iter()
            .map(|p| {
                format!(
                    "{} {}{}{}{}",
                    text_at(p, "feature"),
                    text_at(p, "from_amino_acid"),
                    p.get("codon").and_then(Value::as_u64).unwrap_or(0),
                    text_at(p, "to_amino_acid"),
                    if p.get("silent").and_then(Value::as_bool) == Some(true) {
                        " (silent)"
                    } else {
                        ""
                    }
                )
            })
            .collect(),
    })
}

fn parse_pattern(v: &Value) -> Option<ShownPattern> {
    Some(ShownPattern {
        microhomology: v.get("microhomology")?.as_str()?.to_string(),
        length: v.get("length")?.as_u64()? as usize,
        deleted: serde_json::from_value(v.get("deleted")?.clone()).ok()?,
        deleted_length: v.get("deleted_length")?.as_u64()? as usize,
        frameshift: v
            .get("frameshift")
            .and_then(Value::as_bool)
            .unwrap_or(false),
        product_length: v.get("product_length")?.as_u64()? as usize,
    })
}

fn parse_nick(v: &Value) -> Option<ShownNick> {
    Some(ShownNick {
        spacer: v.get("spacer")?.as_str()?.to_string(),
        pam: v.get("pam")?.as_str()?.to_string(),
        protospacer: serde_json::from_value(v.get("protospacer")?.clone()).ok()?,
        nick: v.get("nick")?.as_u64()? as usize,
        offset: v.get("offset")?.as_i64()?,
        pe3b: v.get("pe3b").and_then(Value::as_bool).unwrap_or(false),
        score: v.get("score").and_then(Value::as_f64).unwrap_or(0.0),
    })
}

fn parse_rna_guide(v: &Value) -> Option<ShownRnaGuide> {
    Some(ShownRnaGuide {
        spacer: v.get("spacer")?.as_str()?.to_string(),
        target: v.get("target")?.as_str()?.to_string(),
        range: serde_json::from_value(v.get("range")?.clone()).ok()?,
        gc: v.get("gc_percent").and_then(Value::as_f64).unwrap_or(0.0),
        score: v.get("score").and_then(Value::as_f64).unwrap_or(0.0),
        spacer_fold: v.get("spacer_fold").and_then(Value::as_f64),
        target_fold: v.get("target_fold").and_then(Value::as_f64),
        in_features: strings(v.get("in_features")),
        warnings: strings(v.get("warnings")),
    })
}

fn parse_hit(v: &Value) -> Option<ShownHit> {
    let locus = v.get("where")?;
    let range = serde_json::from_value(locus.get("range")?.clone()).ok()?;
    let strand = serde_json::from_value(locus.get("strand")?.clone()).ok()?;
    Some(ShownHit {
        source: locus.get("source")?.as_str()?.to_string(),
        range,
        strand,
        protospacer: v.get("protospacer")?.as_str()?.to_string(),
        pam: v.get("pam")?.as_str()?.to_string(),
        mismatches: v.get("mismatches").and_then(Value::as_u64).unwrap_or(0) as usize,
        positions: v
            .get("positions")
            .and_then(Value::as_array)
            .map(|a| {
                a.iter()
                    .filter_map(Value::as_u64)
                    .map(|n| n as usize)
                    .collect()
            })
            .unwrap_or_default(),
        in_seed: v.get("in_seed").and_then(Value::as_bool).unwrap_or(false),
        bulge: v.get("bulge").and_then(bulge_text),
        score: v.get("score").and_then(Value::as_f64),
        cfd: v.get("cfd").and_then(Value::as_f64),
        in_features: strings(v.get("in_features")),
        exact: v.get("exact").and_then(Value::as_bool).unwrap_or(false),
    })
}

/// A bulge as one short phrase: which side the extra base is on, and where.
fn bulge_text(v: &Value) -> Option<String> {
    let kind = v.get("kind")?.as_str()?;
    let at = v.get("at")?.as_u64()?;
    let side = match kind {
        "dna" => "DNA",
        "rna" => "RNA",
        other => other,
    };
    let base = v
        .get("base")
        .and_then(Value::as_str)
        .map(|b| format!(" {b}"))
        .unwrap_or_default();
    Some(format!("{side}{base} at {at}"))
}

fn strings(v: Option<&Value>) -> Vec<String> {
    v.and_then(Value::as_array)
        .map(|a| {
            a.iter()
                .filter_map(|s| s.as_str().map(str::to_string))
                .collect()
        })
        .unwrap_or_default()
}

/// The overhang in words, from the `cut` the command reported.
fn overhang_text(cut: &Value) -> String {
    let kind = cut
        .get("overhang")
        .and_then(|o| o.get("kind"))
        .and_then(Value::as_str)
        .unwrap_or("");
    let bases = cut
        .get("overhang")
        .and_then(|o| o.get("bases"))
        .and_then(Value::as_u64)
        .unwrap_or(0);
    match kind {
        "blunt" => "blunt".to_string(),
        "five_prime" => format!("{bases} nt 5' overhang"),
        "three_prime" => format!("{bases} nt 3' overhang"),
        "nick" => "nick".to_string(),
        _ => "no cut".to_string(),
    }
}

fn parse_guide(v: &Value) -> Option<ShownGuide> {
    let protospacer: Range = serde_json::from_value(v.get("protospacer")?.clone()).ok()?;
    let strand: Strand = serde_json::from_value(v.get("strand")?.clone()).ok()?;
    let cut = v.get("cut")?;
    let at = |k: &str| cut.get(k).and_then(Value::as_u64).map(|n| n as usize);
    let oligos = v.get("oligos").and_then(|o| {
        Some((
            o.get("forward")?.as_str()?.to_string(),
            o.get("reverse")?.as_str()?.to_string(),
        ))
    });
    Some(ShownGuide {
        name: v.get("name")?.as_str()?.to_string(),
        spacer: v.get("spacer")?.as_str()?.to_string(),
        pam: v.get("pam")?.as_str()?.to_string(),
        protospacer,
        strand,
        cut: (at("top"), at("bottom")),
        overhang: overhang_text(cut),
        gc: v.get("gc_percent")?.as_f64()?,
        score: v.get("score")?.as_f64()?,
        in_features: strings(v.get("in_features")),
        warnings: strings(v.get("warnings")),
        oligos,
        oligo_notes: v
            .get("oligos")
            .map(|o| strings(o.get("notes")))
            .unwrap_or_default(),
    })
}

/// 1-based inclusive end of a range.
fn end1(r: Range, len: usize) -> usize {
    if r.end == 0 { len } else { r.end }
}

/// The cut in words, as the sequence view numbers bases.
fn cut_text(g: &ShownGuide) -> String {
    match g.cut {
        (Some(t), Some(b)) if t == b => format!("{}", t + 1),
        (Some(t), Some(b)) => format!("{} / {}", t + 1, b + 1),
        (Some(t), None) => format!("{} (top)", t + 1),
        (None, Some(b)) => format!("{} (bottom)", b + 1),
        (None, None) => "-".to_string(),
    }
}

/// The guides kept on the construct, by name, in the order they were added.
fn kept_guides(session: &Session) -> Vec<String> {
    session
        .document()
        .map(|d| {
            d.molecule
                .features()
                .iter()
                .filter(|f| f.kind == FEATURE_KIND && f.name.starts_with(NAME_PREFIX))
                .map(|f| f.name.clone())
                .collect()
        })
        .unwrap_or_default()
}

/// The "Simulate the edit" block: cut with the guides kept on the construct, repair the break,
/// and open the product as a new construct.
pub fn show_edit(
    ui: &mut Ui,
    t: &Tokens,
    session: &Session,
    state: &mut CrisprState,
) -> Option<CrisprAction> {
    let mut action = None;
    let kept = kept_guides(session);
    ui.label(RichText::new("Simulate the edit").strong());
    if kept.is_empty() {
        ui.label(
            RichText::new(
                "Keep a guide first: design one above and press Keep. The edit cuts with the \
                 guides kept on this construct.",
            )
            .small()
            .color(t.text_muted),
        );
        return None;
    }
    state.cutting_with.retain(|g| kept.contains(g));
    if state.cutting_with.is_empty()
        && let Some(first) = kept.first()
    {
        state.cutting_with.push(first.clone());
    }
    ui.horizontal_wrapped(|ui| {
        ui.label("Cut with");
        for g in &kept {
            let mut on = state.cutting_with.contains(g);
            if ui.checkbox(&mut on, g).changed() {
                if on {
                    state.cutting_with.push(g.clone());
                } else {
                    state.cutting_with.retain(|x| x != g);
                }
            }
        }
    });
    ui.horizontal_wrapped(|ui| {
        ui.label("Repair");
        egui::ComboBox::from_id_salt("crispr-repair")
            .selected_text(state.repair.label())
            .show_ui(ui, |ui| {
                for k in RepairKind::ALL {
                    ui.selectable_value(&mut state.repair, k, k.label())
                        .on_hover_text(k.hint());
                }
            });
        match state.repair {
            RepairKind::Indel => {
                ui.label("lose");
                ui.add(egui::DragValue::new(&mut state.delete_before).range(0..=10_000))
                    .on_hover_text("Bases lost before the break");
                ui.label("before and");
                ui.add(egui::DragValue::new(&mut state.delete_after).range(0..=10_000))
                    .on_hover_text("Bases lost after the break");
                ui.label("after; gain");
                ui.add(
                    egui::TextEdit::singleline(&mut state.insert)
                        .desired_width(110.0)
                        .hint_text("bases"),
                )
                .on_hover_text("Bases gained at the break, 5' to 3' on the top strand");
            }
            RepairKind::Hdr => {
                ui.label("donor");
                let others: Vec<(u64, String)> = session
                    .documents()
                    .into_iter()
                    .filter(|d| !d.active)
                    .map(|d| (d.id, d.name))
                    .collect();
                if others.is_empty() {
                    ui.label(
                        RichText::new("open the donor in another tab")
                            .small()
                            .color(t.text_muted),
                    );
                    state.donor = None;
                } else {
                    if !others.iter().any(|(id, _)| Some(*id) == state.donor) {
                        state.donor = others.first().map(|(id, _)| *id);
                    }
                    let shown = others
                        .iter()
                        .find(|(id, _)| Some(*id) == state.donor)
                        .map(|(_, n)| n.clone())
                        .unwrap_or_default();
                    egui::ComboBox::from_id_salt("crispr-donor")
                        .selected_text(shown)
                        .show_ui(ui, |ui| {
                            for (id, name) in &others {
                                ui.selectable_value(&mut state.donor, Some(*id), name);
                            }
                        });
                }
                ui.label("arms at least");
                ui.add(
                    egui::DragValue::new(&mut state.min_arm)
                        .range(15..=5_000)
                        .suffix(" bp"),
                );
            }
            _ => {}
        }
        let ready = !state.cutting_with.is_empty()
            && (state.repair != RepairKind::Hdr || state.donor.is_some())
            && (state.repair != RepairKind::Excision || state.cutting_with.len() == 2);
        if ui
            .add_enabled(ready, egui::Button::new("Simulate"))
            .on_hover_text("The product opens as a new construct; this one is not changed")
            .clicked()
        {
            action = Some(CrisprAction::Edit(state.edit_params()));
        }
    });
    if state.repair == RepairKind::Excision && state.cutting_with.len() != 2 {
        ui.label(
            RichText::new("An excision needs exactly two guides.")
                .small()
                .color(t.text_muted),
        );
    }
    match &state.edit_result {
        Some(Ok(line)) => {
            ui.label(RichText::new(line).small());
        }
        Some(Err(e)) => {
            ui.label(RichText::new(e).color(t.error));
        }
        None => {}
    }
    action
}

/// The base-editing block: what a base editor would change inside its window, including the
/// bystanders, and a button to make the product.
pub fn show_base_edit(
    ui: &mut Ui,
    t: &Tokens,
    session: &Session,
    state: &mut CrisprState,
) -> Option<CrisprAction> {
    let mut action = None;
    let kept = kept_guides(session);
    ui.label(RichText::new("Change one base, without a break").strong());
    if kept.is_empty() {
        ui.label(
            RichText::new(
                "Keep a guide first: design one above and press Keep. A base editor works \
                 through a guide, over a short window inside the protospacer.",
            )
            .small()
            .color(t.text_muted),
        );
        return None;
    }
    if !state.editing.as_ref().is_some_and(|c| kept.contains(c)) {
        state.editing = kept.first().cloned();
    }
    let editors: Vec<String> = snappiesnap_engine::bio::crispr::base_edit::builtin()
        .keys()
        .cloned()
        .collect();
    ui.horizontal_wrapped(|ui| {
        ui.label("Editor");
        egui::ComboBox::from_id_salt("crispr-editor")
            .selected_text(state.editor.as_str())
            .show_ui(ui, |ui| {
                for e in &editors {
                    ui.selectable_value(&mut state.editor, e.clone(), e);
                }
            });
        ui.label("with");
        egui::ComboBox::from_id_salt("crispr-editing")
            .selected_text(state.editing.clone().unwrap_or_default())
            .show_ui(ui, |ui| {
                for g in &kept {
                    ui.selectable_value(&mut state.editing, Some(g.clone()), g);
                }
            });
        let ready = state.editing.is_some();
        if ui
            .add_enabled(ready, egui::Button::new("What would change?"))
            .clicked()
        {
            action = Some(CrisprAction::BaseEdit(state.base_edit_params(true)));
        }
        let can_make = matches!(&state.base_edits, Some(Ok(b)) if !b.changes.is_empty());
        if ui
            .add_enabled(ready && can_make, egui::Button::new("Make it"))
            .on_hover_text("The product opens as a new construct; this one is not changed")
            .clicked()
        {
            action = Some(CrisprAction::BaseEdit(state.base_edit_params(false)));
        }
    });
    match &state.base_edits {
        Some(Err(e)) => {
            ui.label(RichText::new(e).color(t.error));
        }
        Some(Ok(b)) => {
            ui.label(
                RichText::new(format!(
                    "Window {}-{} of the spacer reads {}.",
                    b.window.0, b.window.1, b.window_sequence
                ))
                .small()
                .color(t.text_muted),
            );
            if b.changes.is_empty() {
                ui.label(
                    RichText::new(format!(
                        "{} would change nothing with {}.",
                        b.editor, b.guide
                    ))
                    .strong(),
                );
            } else {
                egui::Grid::new("crispr-base-edits")
                    .striped(true)
                    .num_columns(5)
                    .spacing(vec2(14.0, 4.0))
                    .show(ui, |ui| {
                        for h in ["At", "Change", "Position", "Protein", "In"] {
                            ui.label(RichText::new(h).small().color(t.text_muted));
                        }
                        ui.end_row();
                        for c in &b.changes {
                            if ui
                                .add(
                                    egui::Label::new(
                                        RichText::new(format!("{}", c.at + 1)).small(),
                                    )
                                    .sense(Sense::click()),
                                )
                                .on_hover_text("Click to select the base")
                                .clicked()
                            {
                                action = Some(CrisprAction::Select(Range::new(c.at, c.at + 1)));
                            }
                            ui.label(
                                RichText::new(format!("{} to {}", c.from, c.to))
                                    .monospace()
                                    .small(),
                            );
                            ui.label(
                                RichText::new(format!("{} of spacer", c.position))
                                    .small()
                                    .color(t.text_muted),
                            );
                            let protein = match c.protein.is_empty() {
                                true => "-".to_string(),
                                false => c.protein.join("; "),
                            };
                            ui.label(RichText::new(protein).small().color(if c.stop_gained {
                                t.text
                            } else {
                                t.text_muted
                            }))
                            .on_hover_text(if c.stop_gained {
                                "This change makes a stop codon"
                            } else {
                                "The amino acid before and after, by codon number"
                            });
                            ui.label(
                                RichText::new(if c.in_features.is_empty() {
                                    "-".to_string()
                                } else {
                                    c.in_features.join(", ")
                                })
                                .small()
                                .color(t.text_muted),
                            );
                            ui.end_row();
                        }
                    });
                if b.bystanders > 0 {
                    ui.label(
                        RichText::new(format!(
                            "{} of these is a bystander: an editor cannot be aimed at one base \
                             inside its window.",
                            b.bystanders
                        ))
                        .small(),
                    );
                }
            }
            if let Some(name) = &b.product {
                ui.label(RichText::new(format!("{name} opened in a new tab.")).small());
            }
            for n in &b.notes {
                ui.label(RichText::new(n).small().color(t.text_muted));
            }
        }
        None => {}
    }
    action
}

/// The prime-editing block: say what to write in, and the pegRNA comes back.
///
/// The pegRNA's three parts are shown apart and then joined, because a user orders the
/// extension and has to splice it onto their own scaffold: SnappieSnap supplies no scaffold.
pub fn show_prime_edit(
    ui: &mut Ui,
    t: &Tokens,
    session: &Session,
    state: &mut CrisprState,
) -> Option<CrisprAction> {
    let mut action = None;
    let kept = kept_guides(session);
    ui.label(RichText::new("Write a new sequence in, without a break").strong());
    if kept.is_empty() {
        ui.label(
            RichText::new(
                "Keep a guide first: design one above and press Keep. A prime editor nicks one \
                 strand through a guide and copies its pegRNA into the DNA, so the guide has to \
                 nick before the place you want to change.",
            )
            .small()
            .color(t.text_muted),
        );
        return None;
    }
    if !state.priming.as_ref().is_some_and(|c| kept.contains(c)) {
        state.priming = kept.first().cloned();
    }
    ui.horizontal_wrapped(|ui| {
        ui.label("Guide");
        egui::ComboBox::from_id_salt("crispr-priming")
            .selected_text(state.priming.clone().unwrap_or_default())
            .show_ui(ui, |ui| {
                for g in &kept {
                    ui.selectable_value(&mut state.priming, Some(g.clone()), g);
                }
            });
        ui.label("at");
        ui.add(
            egui::DragValue::new(&mut state.pe_at)
                .range(1..=u32::MAX as usize)
                .speed(1.0),
        )
        .on_hover_text("Where the change starts, counting the first base as 1");
        ui.label("replace");
        ui.add(egui::DragValue::new(&mut state.pe_replace).range(0..=200))
            .on_hover_text("How many bases go; 0 writes without removing anything");
        ui.label("with");
        ui.add(
            egui::TextEdit::singleline(&mut state.pe_insert)
                .hint_text("bases, or empty to delete")
                .desired_width(150.0),
        );
    });
    ui.horizontal_wrapped(|ui| {
        ui.label("Primer binding site");
        ui.add(egui::DragValue::new(&mut state.pe_pbs).range(
            snappiesnap_engine::bio::crispr::prime::MIN_PBS
                ..=snappiesnap_engine::bio::crispr::prime::MAX_PBS,
        ))
        .on_hover_text("About 13 is the usual starting point; vary it when the GC is unusual");
        ui.label("homology beyond the edit");
        ui.add(
            egui::DragValue::new(&mut state.pe_homology)
                .range(0..=snappiesnap_engine::bio::crispr::prime::MAX_HOMOLOGY),
        )
        .on_hover_text(
            "Unchanged bases the template carries past the edit, so the new flap can anneal back",
        );
        ui.checkbox(&mut state.pe_pe3, "Second nick")
            .on_hover_text("Also look for PE3 and PE3b nicking guides");
        let ready =
            state.priming.is_some() && (state.pe_replace > 0 || !state.pe_insert.trim().is_empty());
        if ui
            .add_enabled(ready, egui::Button::new("Design the pegRNA"))
            .on_disabled_hover_text("Say what to write in, how many bases to remove, or both")
            .clicked()
        {
            action = Some(CrisprAction::PrimeEdit(state.prime_edit_params(true)));
        }
        let can_make = matches!(&state.prime_edits, Some(Ok(_)));
        if ui
            .add_enabled(ready && can_make, egui::Button::new("Make it"))
            .on_hover_text("The product opens as a new construct; this one is not changed")
            .clicked()
        {
            action = Some(CrisprAction::PrimeEdit(state.prime_edit_params(false)));
        }
    });
    match &state.prime_edits {
        Some(Err(e)) => {
            ui.label(RichText::new(e).color(t.error));
        }
        Some(Ok(p)) => {
            ui.label(
                RichText::new(format!(
                    "{} with {}: the nick falls before base {}, {} base{} before the edit.",
                    p.kind,
                    p.guide,
                    p.nick + 1,
                    p.nick_to_edit,
                    if p.nick_to_edit == 1 { "" } else { "s" }
                ))
                .small()
                .color(t.text_muted),
            );
            egui::Grid::new("crispr-pegrna")
                .num_columns(2)
                .spacing(vec2(14.0, 4.0))
                .show(ui, |ui| {
                    let mut row = |ui: &mut Ui, label: &str, value: &str, hint: &str| {
                        ui.label(RichText::new(label).small().color(t.text_muted));
                        ui.horizontal(|ui| {
                            ui.label(RichText::new(value).monospace().small())
                                .on_hover_text(hint);
                            if !value.is_empty()
                                && ui.small_button("Copy").on_hover_text("Copy it").clicked()
                            {
                                action = Some(CrisprAction::Copy(value.to_string()));
                            }
                        });
                        ui.end_row();
                    };
                    row(
                        ui,
                        "Spacer",
                        &p.spacer,
                        "The guide itself, 5' of the scaffold",
                    );
                    row(
                        ui,
                        "RT template",
                        &p.rtt,
                        "What the polymerase copies: the new flap's reverse complement",
                    );
                    row(
                        ui,
                        "Primer binding site",
                        &p.pbs,
                        "Pairs with the 3' end the nick frees",
                    );
                    row(
                        ui,
                        "3' extension",
                        &p.extension,
                        "Template then primer binding site: append this to your scaffold",
                    );
                    row(
                        ui,
                        "New flap",
                        &p.flap,
                        "What ends up in the DNA, read from the nick along the edited strand",
                    );
                });
            let tm = match p.pbs_tm {
                Some(x) => format!(", Tm {x:.0} °C"),
                None => String::new(),
            };
            ui.label(
                RichText::new(format!(
                    "The primer binding site pairs with a stretch that is {:.0}% GC{tm}.",
                    p.pbs_gc_percent
                ))
                .small()
                .color(t.text_muted),
            );
            if !p.nicking_guides.is_empty() {
                ui.add_space(t.spacing * 0.5);
                ui.label(RichText::new("Second nick").small().strong());
                egui::Grid::new("crispr-pe3")
                    .striped(true)
                    .num_columns(4)
                    .spacing(vec2(14.0, 4.0))
                    .show(ui, |ui| {
                        for h in ["Spacer", "PAM", "Offset", "Kind"] {
                            ui.label(RichText::new(h).small().color(t.text_muted));
                        }
                        ui.end_row();
                        for g in &p.nicking_guides {
                            if ui
                                .add(
                                    egui::Label::new(RichText::new(&g.spacer).monospace().small())
                                        .sense(Sense::click()),
                                )
                                .on_hover_text("Click to select its protospacer")
                                .clicked()
                            {
                                action = Some(CrisprAction::Select(g.protospacer));
                            }
                            ui.label(RichText::new(&g.pam).monospace().small());
                            ui.label(
                                RichText::new(format!("{:+} nt", g.offset))
                                    .small()
                                    .color(t.text_muted),
                            )
                            .on_hover_text(format!("It nicks before base {}", g.nick + 1));
                            ui.label(RichText::new(if g.pe3b { "PE3b" } else { "PE3" }).small())
                                .on_hover_text(if g.pe3b {
                                    "Its spacer exists only once the edit is in, so it cannot \
                                     nick before the edit is made"
                                } else {
                                    "An ordinary nicking guide on the unedited strand"
                                });
                            ui.end_row();
                        }
                    });
            }
            for w in &p.warnings {
                ui.label(RichText::new(w).small().color(t.warning));
            }
            if let Some(name) = &p.product {
                ui.label(RichText::new(format!("{name} opened in a new tab.")).small());
            }
            for n in &p.notes {
                ui.label(RichText::new(n).small().color(t.text_muted));
            }
        }
        None => {}
    }
    action
}

/// The end-joining block: the deletions microhomology makes likely at a guide's break, and a
/// button to carry each one through into a product.
pub fn show_deletions(
    ui: &mut Ui,
    t: &Tokens,
    session: &Session,
    state: &mut CrisprState,
) -> Option<CrisprAction> {
    let mut action = None;
    let kept = kept_guides(session);
    ui.label(RichText::new("What will end joining leave?").strong());
    if kept.is_empty() {
        ui.label(
            RichText::new(
                "Keep a guide first: design one above and press Keep. A break heals into the \
                 deletion the sequence around it makes likely.",
            )
            .small()
            .color(t.text_muted),
        );
        return None;
    }
    if !state.joining.as_ref().is_some_and(|c| kept.contains(c)) {
        state.joining = kept.first().cloned();
    }
    ui.horizontal_wrapped(|ui| {
        ui.label("Break made by");
        egui::ComboBox::from_id_salt("crispr-joining")
            .selected_text(state.joining.clone().unwrap_or_default())
            .show_ui(ui, |ui| {
                for g in &kept {
                    ui.selectable_value(&mut state.joining, Some(g.clone()), g);
                }
            });
        ui.label("microhomology of at least");
        ui.add(
            egui::DragValue::new(&mut state.min_microhomology)
                .range(2..=40)
                .suffix(" bp"),
        )
        .on_hover_text(
            "Two bases pair by chance; three is where a pattern starts to mean something",
        );
        ui.label("within");
        ui.add(
            egui::DragValue::new(&mut state.mmej_window)
                .range(2..=500)
                .suffix(" bp"),
        )
        .on_hover_text("How far either side of the break to look");
        if ui
            .add_enabled(state.joining.is_some(), egui::Button::new("Predict"))
            .clicked()
        {
            action = Some(CrisprAction::Deletions(state.mmej_params()));
        }
    });
    match &state.deletions {
        Some(Err(e)) => {
            ui.label(RichText::new(e).color(t.error));
        }
        Some(Ok(d)) => {
            let line = match d.frameshift_share {
                Some(share) => format!(
                    "{} of {} predicted deletions shift the reading frame ({} %) at the break \
                     after base {}.",
                    d.frameshifting,
                    d.found,
                    round1(share),
                    d.at
                ),
                None => format!("no microhomology near the break after base {}.", d.at),
            };
            ui.label(RichText::new(line).strong());
            let mut chosen = None;
            egui::Grid::new("crispr-deletions")
                .striped(true)
                .num_columns(6)
                .spacing(vec2(14.0, 4.0))
                .show(ui, |ui| {
                    for h in ["Microhomology", "Lost", "Bases", "Frame", "Product", ""] {
                        ui.label(RichText::new(h).small().color(t.text_muted));
                    }
                    ui.end_row();
                    for (i, p) in d.patterns.iter().enumerate() {
                        ui.label(RichText::new(&p.microhomology).monospace().small());
                        let at = format!("{}..{}", p.deleted.start + 1, p.deleted.end);
                        if ui
                            .add(egui::Label::new(RichText::new(at).small()).sense(Sense::click()))
                            .on_hover_text("Click to select what would be lost")
                            .clicked()
                        {
                            chosen = Some(CrisprAction::Select(p.deleted));
                        }
                        ui.label(RichText::new(format!("{}", p.deleted_length)).small());
                        ui.label(
                            RichText::new(if p.frameshift { "shifted" } else { "kept" })
                                .small()
                                .color(if p.frameshift { t.text } else { t.text_muted }),
                        )
                        .on_hover_text(
                            "A deletion that is not a multiple of three shifts the reading \
                             frame, which is what a knockout wants",
                        );
                        ui.label(RichText::new(format!("{} bp", p.product_length)).small());
                        if ui.small_button("Simulate").clicked() {
                            chosen = Some(CrisprAction::Edit(state.mmej_edit_params(i)));
                        }
                        ui.end_row();
                    }
                });
            for n in &d.notes {
                ui.label(RichText::new(n).small().color(t.text_muted));
            }
            action = action.or(chosen);
        }
        None => {}
    }
    action
}

/// What a `crispr_index_build` answer says, in one line for the panel.
/// What installing a CFD matrix said, in one or two sentences: how much of a complete table
/// arrived, and what it is missing. Never a bare "done": a partial table scores only part of a
/// report, and the user has to know which part.
pub fn cfd_message(v: &Value) -> String {
    let coverage = v.get("coverage").cloned().unwrap_or_default();
    let number = |k: &str| coverage.get(k).and_then(Value::as_u64).unwrap_or(0);
    let complete = coverage
        .get("complete")
        .and_then(Value::as_bool)
        .unwrap_or(false);
    let mut text = format!(
        "Installed {} of {} substitution weights and {} of {} PAM weights.",
        number("mismatch"),
        number("mismatch_wanted"),
        number("pam"),
        number("pam_wanted"),
    );
    if complete {
        text.push_str(" Every weight a 20-base Cas9 guide can need is there.");
    } else {
        let missing: Vec<String> = coverage
            .get("missing")
            .and_then(Value::as_array)
            .map(|a| {
                a.iter()
                    .filter_map(|x| x.as_str().map(str::to_string))
                    .collect()
            })
            .unwrap_or_default();
        text.push_str(&format!(
            " {} missing, so a hit that needs one is reported without a CFD number.",
            number("missing_count"),
        ));
        if !missing.is_empty() {
            text.push_str(&format!(" Missing, for example: {}.", missing.join(", ")));
        }
    }
    for note in v
        .get("read_notes")
        .and_then(Value::as_array)
        .map(|a| a.iter().filter_map(Value::as_str).collect::<Vec<_>>())
        .unwrap_or_default()
    {
        text.push(' ');
        text.push_str(note);
    }
    text
}

pub fn index_message(v: &Value) -> String {
    let index = v.get("index").cloned().unwrap_or_default();
    let number = |k: &str| index.get(k).and_then(Value::as_u64).unwrap_or(0);
    let built = v.get("built").and_then(Value::as_bool).unwrap_or(false);
    let notes: Vec<String> = v
        .get("notes")
        .and_then(Value::as_array)
        .map(|a| {
            a.iter()
                .filter_map(|n| n.as_str().map(str::to_string))
                .collect()
        })
        .unwrap_or_default();
    let sources = number("sources");
    let head = format!(
        "{}: {} sites over {sources} sequence{}, {} bases.",
        match built {
            true => "Indexed",
            false => "Already indexed",
        },
        number("sites"),
        match sources {
            1 => "",
            _ => "s",
        },
        number("bases"),
    );
    // The notes are written for an agent reading JSON; here they follow a full stop, so each
    // one starts as a sentence.
    let sentences: Vec<String> = notes
        .iter()
        .map(|n| {
            let mut c = n.chars();
            match c.next() {
                Some(first) => format!("{}{}.", first.to_uppercase(), c.as_str()),
                None => String::new(),
            }
        })
        .collect();
    match sentences.is_empty() {
        true => head,
        false => format!("{head} {}", sentences.join(" ")),
    }
}

/// The off-target block: which guide, how many mismatches, what space, and the hits.
pub fn show_offtargets(
    ui: &mut Ui,
    t: &Tokens,
    session: &Session,
    state: &mut CrisprState,
) -> Option<CrisprAction> {
    let mut action = None;
    let kept = kept_guides(session);
    ui.label(RichText::new("Where else could it cut?").strong());
    if kept.is_empty() {
        ui.label(
            RichText::new(
                "Keep a guide first: design one above and press Keep. Off-targets are looked \
                 for in a space you choose, never in a genome SnappieSnap doesn't have.",
            )
            .small()
            .color(t.text_muted),
        );
        return None;
    }
    if !state.checking.as_ref().is_some_and(|c| kept.contains(c)) {
        state.checking = kept.first().cloned();
    }
    ui.horizontal_wrapped(|ui| {
        ui.label("Check");
        egui::ComboBox::from_id_salt("crispr-checking")
            .selected_text(state.checking.clone().unwrap_or_default())
            .show_ui(ui, |ui| {
                for g in &kept {
                    ui.selectable_value(&mut state.checking, Some(g.clone()), g);
                }
            });
        ui.label("allowing up to");
        ui.add(
            egui::DragValue::new(&mut state.ot_mismatches)
                .range(0..=6)
                .suffix(" mismatches"),
        )
        .on_hover_text("Positions that may differ from the spacer");
        ui.label("in");
        ui.checkbox(&mut state.ot_all_open, "every open tab")
            .on_hover_text(
                "Off by default: only this construct is searched. SnappieSnap ships no genomes, \
                 so the space is always one you chose",
            );
        if ui
            .add_enabled(state.checking.is_some(), egui::Button::new("Search"))
            .clicked()
        {
            action = Some(CrisprAction::OffTargets(state.offtarget_params()));
        }
    });
    ui.horizontal_wrapped(|ui| {
        ui.label("and in file");
        ui.add(
            egui::TextEdit::singleline(&mut state.ot_file)
                .hint_text("a genome, a transcriptome, a vector set")
                .desired_width(240.0),
        )
        .on_hover_text(
            "A FASTA or GenBank file: every record in it is searched under its own name",
        );
        if ui.small_button("Choose\u{2026}").clicked() {
            action = Some(CrisprAction::PickOffTargetFile);
        }
        let has_file = !state.ot_file.trim().is_empty();
        if ui
            .add_enabled(has_file, egui::Button::new("Build index"))
            .on_hover_text(
                "Index every place this nuclease could cut that file, once, so searching it \
                 again skips the reading and the PAM-finding. The index finds exactly what a \
                 scan finds; it is kept in the app's data folder and used by itself while the \
                 file is unchanged",
            )
            .on_disabled_hover_text("Choose a file first")
            .clicked()
        {
            action = Some(CrisprAction::BuildIndex(state.index_params()));
        }
    });
    // CFD needs weights SnappieSnap may not ship (plan/adr/0009), so the user installs their
    // own copy and the row says so rather than leaving an empty column unexplained.
    ui.horizontal_wrapped(|ui| {
        let installed = state.cfd_installed;
        ui.label(
            RichText::new(if installed {
                "CFD: scored with your installed matrix"
            } else {
                "CFD: not computed"
            })
            .small()
            .color(if installed { t.text } else { t.text_muted }),
        )
        .on_hover_text(
            "CFD (Doench et al. 2016) is a table of measured weights, not an equation. Its \
             licence is unsettled, so SnappieSnap ships none: install your own copy and the \
             score appears, naming the matrix it came from",
        );
        if ui
            .small_button(if installed {
                "Replace\u{2026}"
            } else {
                "Install CFD matrix\u{2026}"
            })
            .on_hover_text(
                "A text, CSV or TSV file of weights in the published naming (rU:dG,13 for a \
                 mismatch, GG for a PAM), one a line. It is kept on this machine only",
            )
            .clicked()
        {
            action = Some(CrisprAction::InstallCfd);
        }
        if installed && ui.small_button("Remove").clicked() {
            action = Some(CrisprAction::RemoveCfd);
        }
    });
    if let Some(answer) = &state.cfd_result {
        match answer {
            Ok(text) => {
                ui.label(RichText::new(text).small().color(t.text_muted));
            }
            Err(e) => {
                ui.label(RichText::new(e).small().color(t.error));
            }
        }
    }
    ui.horizontal_wrapped(|ui| {
        ui.checkbox(&mut state.ot_bulges, "and bulges")
            .on_hover_text(
                "Also find sites that need one base to loop out of the duplex: an extra base \
                 in the DNA, or one missing from it (Lin et al. 2014). Off by default, because \
                 the search costs more and the list grows. A bulged hit carries no MIT/Hsu \
                 score: those weights are for substitutions",
            );
        if state.ot_bulges {
            ui.label("with up to");
            ui.add(
                egui::DragValue::new(&mut state.ot_bulge_mismatches)
                    .range(0..=6)
                    .suffix(" beside it"),
            )
            .on_hover_text("Mismatches allowed alongside the bulge, which has its own budget");
            ui.add(
                egui::Label::new(
                    RichText::new("an index can't answer this, so the file is scanned")
                        .small()
                        .color(t.text_muted),
                )
                .wrap(),
            );
        }
    });
    match &state.index_result {
        Some(Ok(m)) => {
            ui.add(egui::Label::new(RichText::new(m).small().color(t.text_muted)).wrap());
        }
        Some(Err(e)) => {
            ui.add(egui::Label::new(RichText::new(e).small().color(t.error)).wrap());
        }
        None => {}
    }
    if state.ot_all_open && !state.ot_file.trim().is_empty() {
        ui.add(
            egui::Label::new(
                RichText::new(
                    "With the open tabs in the space as well, the file is scanned rather than \
                     read through its index: an index covers one file on its own.",
                )
                .small()
                .color(t.text_muted),
            )
            .wrap(),
        );
    }
    match &state.off_targets {
        Some(Err(e)) => {
            ui.label(RichText::new(e).color(t.error));
        }
        Some(Ok(r)) => show_hits(ui, t, r, &mut action),
        None => {}
    }
    action
}

/// The hits of one search, with the mismatched bases picked out.
fn show_hits(ui: &mut Ui, t: &Tokens, r: &OffTargets, action: &mut Option<CrisprAction>) {
    // The space is printed with the number, never without it: a specificity against one
    // plasmid is not a genome-wide claim.
    let headline = match r.specificity {
        Some(s) => format!("{} % specific in {}", round1(s), r.searched),
        None => format!("searched {}", r.searched),
    };
    ui.label(RichText::new(headline).strong());
    // The CFD aggregate comes from weights the user installed, and says so: SnappieSnap ships
    // none, and the form of the sum is ours rather than published.
    if let Some(c) = r.cfd_specificity {
        ui.label(
            RichText::new(format!("{} % by CFD", round1(c)))
                .small()
                .color(t.text_muted),
        )
        .on_hover_text(
            "100/(1 + the sum of the off-target CFD scores), from the matrix you installed.              Doench 2016 publishes the per-site weights and no aggregate",
        );
    }
    let others = r.hits.iter().filter(|h| !h.exact).count();
    ui.label(
        RichText::new(format!(
            "{} hit{} in all: {} exact, {others} with mismatches.",
            r.found,
            if r.found == 1 { "" } else { "s" },
            r.hits.iter().filter(|h| h.exact).count(),
        ))
        .small()
        .color(t.text_muted),
    );
    egui::Grid::new("crispr-offtargets")
        .striped(true)
        .num_columns(if r.has_cfd { 9 } else { 8 })
        .spacing(vec2(14.0, 4.0))
        .show(ui, |ui| {
            for h in [
                "Where",
                "Protospacer",
                "PAM",
                "Diff",
                "Seed",
                "Bulge",
                "Score",
                "In",
            ] {
                // CFD sits beside the MIT/Hsu score, and only when there is a matrix to
                // compute it from.
                if h == "In" && r.has_cfd {
                    ui.label(RichText::new("CFD").small().color(t.text_muted))
                        .on_hover_text(
                            "CFD score, 0-1, from the matrix you installed (Doench 2016).                              SnappieSnap ships no CFD weights",
                        );
                }
                ui.label(RichText::new(h).small().color(t.text_muted));
            }
            ui.end_row();
            for hit in &r.hits {
                let at = format!(
                    "{} {} {}",
                    hit.source,
                    hit.range.start + 1,
                    if hit.strand == Strand::Reverse {
                        "rev"
                    } else {
                        "fwd"
                    }
                );
                if ui
                    .add(egui::Label::new(RichText::new(at).small()).sense(Sense::click()))
                    .on_hover_text("Click to select it, where it is on this construct")
                    .clicked()
                {
                    *action = Some(CrisprAction::Select(hit.range));
                }
                // The protospacer with the bases that differ picked out, so the eye finds the
                // mismatches without counting positions.
                ui.horizontal(|ui| {
                    ui.spacing_mut().item_spacing.x = 0.0;
                    for (i, c) in hit.protospacer.chars().enumerate() {
                        let differs = hit.positions.contains(&(i + 1));
                        let text = RichText::new(c.to_string()).monospace();
                        ui.label(if differs {
                            text.color(t.error).strong()
                        } else {
                            text.color(t.text_muted)
                        });
                    }
                });
                ui.label(RichText::new(&hit.pam).monospace().small());
                ui.label(
                    RichText::new(if hit.exact {
                        "exact".to_string()
                    } else {
                        format!("{}", hit.mismatches)
                    })
                    .small(),
                );
                ui.label(
                    RichText::new(if hit.in_seed { "seed" } else { "-" })
                        .small()
                        .color(if hit.in_seed { t.text } else { t.text_muted }),
                )
                .on_hover_text(
                    "A mismatch in the 12 bases next to the PAM: those are the ones Cas9 \
                     tolerates least",
                );
                ui.label(
                    RichText::new(hit.bulge.clone().unwrap_or_else(|| "-".to_string()))
                        .small()
                        .color(if hit.bulge.is_some() {
                            t.text
                        } else {
                            t.text_muted
                        }),
                )
                .on_hover_text(
                    "Which strand carries the base that loops out, and where it sits: a DNA \
                     bulge is an extra base in the DNA, an RNA bulge one missing from it",
                );
                ui.label(
                    RichText::new(match hit.score {
                        Some(s) => round1(s),
                        None => "-".to_string(),
                    })
                    .small(),
                )
                .on_hover_text("MIT/Hsu score, 0-100: how likely this site is to be cut");
                if r.has_cfd {
                    ui.label(
                        RichText::new(match hit.cfd {
                            Some(c) => format!("{c:.3}"),
                            None => "-".to_string(),
                        })
                        .small(),
                    )
                    .on_hover_text(
                        "CFD score, 0-1: the product of the installed matrix's weights for the                          bases that differ and for this PAM. A dash means the matrix has no                          weight for this site, or that CFD does not cover it",
                    );
                }
                ui.label(
                    RichText::new(if hit.in_features.is_empty() {
                        "-".to_string()
                    } else {
                        hit.in_features.join(", ")
                    })
                    .small()
                    .color(t.text_muted),
                );
                ui.end_row();
            }
        });
    for n in &r.notes {
        ui.label(RichText::new(n).small().color(t.text_muted));
    }
}

fn round1(v: f64) -> String {
    if v.is_finite() {
        format!("{v:.1}")
    } else {
        "-".to_string()
    }
}

/// Designing guides for a type VI nuclease, which cuts a transcript instead of editing DNA.
pub fn show_rna_guides(
    ui: &mut Ui,
    t: &Tokens,
    session: &Session,
    state: &mut CrisprState,
) -> Option<CrisprAction> {
    let mut action = None;
    let doc = session.document()?;
    let len = doc.molecule.len();
    let selection = doc.selection.filter(|s| !s.is_empty());
    // Only the type VI rows: the rest cut DNA and are designed for above.
    let type6: Vec<String> = snappiesnap_engine::bio::crispr::nuclease::builtin()
        .values()
        .filter(|n| n.targets_rna())
        .map(|n| n.name.clone())
        .collect();
    if type6.is_empty() {
        return None;
    }
    if !type6.contains(&state.rna_nuclease) {
        state.rna_nuclease = type6.first().cloned().unwrap_or_default();
    }

    ui.label(RichText::new("Knock a transcript down (Cas13)").strong());
    ui.add(
        egui::Label::new(
            RichText::new(
                "A type VI nuclease binds and cuts RNA, so these guides knock a message down \
                 and leave the construct as it is. There is no PAM, so every window along the \
                 message is a candidate.",
            )
            .small()
            .color(t.text_muted),
        )
        .wrap(),
    );
    ui.horizontal_wrapped(|ui| {
        ui.label("with");
        egui::ComboBox::from_id_salt("crispr-rna-nuclease")
            .selected_text(&state.rna_nuclease)
            .show_ui(ui, |ui| {
                for n in &type6 {
                    ui.selectable_value(&mut state.rna_nuclease, n.clone(), n);
                }
            });
        ui.label("reading the");
        egui::ComboBox::from_id_salt("crispr-rna-strand")
            .selected_text(if state.rna_reverse {
                "bottom strand"
            } else {
                "top strand"
            })
            .show_ui(ui, |ui| {
                ui.selectable_value(&mut state.rna_reverse, false, "top strand");
                ui.selectable_value(&mut state.rna_reverse, true, "bottom strand");
            })
            .response
            .on_hover_text(
                "Which strand of this document is the message. Nothing guesses it: a gene has \
                 a direction the sequence alone does not show, and guessing wrong would design \
                 every guide backwards",
            );
        ui.label("as the message, show");
        ui.add(egui::DragValue::new(&mut state.rna_count).range(1..=500));
        if let Some(r) = selection {
            ui.checkbox(
                &mut state.rna_selection_only,
                format!("only in {}..{}", r.start + 1, end1(r, len)),
            );
        }
        if ui.button("Design").clicked() {
            let target = selection.filter(|_| state.rna_selection_only);
            action = Some(CrisprAction::RnaDesign(state.rna_params(target)));
        }
    });

    match &state.rna_guides {
        Some(Err(e)) => {
            ui.add(egui::Label::new(RichText::new(e).color(t.error)).wrap());
        }
        Some(Ok(r)) => {
            ui.label(
                RichText::new(format!(
                    "{} window{} of {} bases, best first.",
                    r.found,
                    if r.found == 1 { "" } else { "s" },
                    r.spacer_len
                ))
                .small()
                .color(t.text_muted),
            );
            egui::Grid::new("crispr-rna-guides")
                .striped(true)
                .num_columns(6)
                .spacing(vec2(14.0, 4.0))
                .show(ui, |ui| {
                    for h in ["At", "crRNA spacer (5'->3')", "GC", "Fold", "Score", "In"] {
                        ui.label(RichText::new(h).small().color(t.text_muted));
                    }
                    ui.end_row();
                    for g in &r.guides {
                        if ui
                            .add(
                                egui::Label::new(
                                    RichText::new(format!("{}", g.range.start + 1)).small(),
                                )
                                .sense(Sense::click()),
                            )
                            .on_hover_text("Click to select the stretch it pairs with")
                            .clicked()
                        {
                            action = Some(CrisprAction::Select(g.range));
                        }
                        let spacer = ui.add(
                            egui::Label::new(RichText::new(&g.spacer).monospace().small())
                                .sense(Sense::click()),
                        );
                        if spacer
                            .on_hover_text(format!(
                                "Pairs with {}\nClick to copy the spacer. The direct repeat it \
                                 has to be fused to is not shipped: see the notes below",
                                g.target
                            ))
                            .clicked()
                        {
                            action = Some(CrisprAction::Copy(g.spacer.clone()));
                        }
                        ui.label(RichText::new(format!("{:.0}%", g.gc)).small());
                        // The spacer's own fold and the target window's, the two numbers a
                        // sequence can honestly give.
                        let fold = |v: Option<f64>| match v {
                            Some(x) => format!("{x:.1}"),
                            None => "-".to_string(),
                        };
                        ui.label(
                            RichText::new(format!(
                                "{} / {}",
                                fold(g.spacer_fold),
                                fold(g.target_fold)
                            ))
                            .small(),
                        )
                        .on_hover_text(
                            "RNA \u{394}G of the most stable fold of the spacer, then of the \
                             target window on its own, kcal/mol. The target number is this \
                             window only, not the fold of the whole message",
                        );
                        let score = ui.label(RichText::new(round1(g.score)).small());
                        if !g.warnings.is_empty() {
                            score.on_hover_text(g.warnings.join("\n"));
                        }
                        ui.label(
                            RichText::new(if g.in_features.is_empty() {
                                "-".to_string()
                            } else {
                                g.in_features.join(", ")
                            })
                            .small()
                            .color(t.text_muted),
                        );
                        ui.end_row();
                    }
                });
            for n in &r.notes {
                ui.add(egui::Label::new(RichText::new(n).small().color(t.text_muted)).wrap());
            }
        }
        None => {}
    }
    action
}

pub fn show(
    ui: &mut Ui,
    t: &Tokens,
    session: &Session,
    state: &mut CrisprState,
) -> Option<CrisprAction> {
    let mut action = None;
    let Some(doc) = session.document() else {
        ui.label(RichText::new("Open a construct to design guides for it.").color(t.text_muted));
        return None;
    };
    let len = doc.molecule.len();
    let selection = doc.selection.filter(|s| !s.is_empty());
    // The DNA nucleases only: a type VI row cuts RNA and is designed for in its own block.
    let nucleases: Vec<String> = snappiesnap_engine::bio::crispr::nuclease::builtin()
        .values()
        .filter(|n| !n.targets_rna())
        .map(|n| n.name.clone())
        .collect();

    ui.label(RichText::new("Design guide RNAs").strong());
    ui.horizontal_wrapped(|ui| {
        ui.label("Nuclease");
        egui::ComboBox::from_id_salt("crispr-nuclease")
            .selected_text(state.nuclease.as_str())
            .show_ui(ui, |ui| {
                for n in &nucleases {
                    ui.selectable_value(&mut state.nuclease, n.clone(), n);
                }
            });
        ui.separator();
        ui.label("spacer");
        let spacer = egui::DragValue::new(&mut state.spacer_len)
            .range(0..=64)
            .custom_formatter(|n, _| {
                if n < 1.0 {
                    "default".to_string()
                } else {
                    format!("{n:.0} nt")
                }
            });
        ui.add(spacer)
            .on_hover_text("0: the length this nuclease normally uses");
        ui.label("show");
        ui.add(egui::DragValue::new(&mut state.count).range(1..=500));
        ui.checkbox(&mut state.u6, "U6")
            .on_hover_text("Expressed from a U6 promoter: a spacer with TTTT in it is cut short, and one that doesn't start with G gets a G added");
        ui.separator();
        ui.label("avoid sites of");
        ui.add(
            egui::TextEdit::singleline(&mut state.avoid)
                .desired_width(120.0)
                .hint_text("BbsI, BsmBI"),
        )
        .on_hover_text("The enzymes the guide vector is cut with: a spacer holding one of their sites would be cut during cloning");
    });
    ui.horizontal_wrapped(|ui| {
        match selection {
            Some(r) => {
                ui.checkbox(
                    &mut state.selection_only,
                    format!(
                        "only in {}..{} ({} bp)",
                        r.start + 1,
                        end1(r, len),
                        r.len_on(len)
                    ),
                );
            }
            None => {
                ui.label(
                    RichText::new(
                        "The whole molecule. Select a region on the map or in the sequence to \
                         look only there.",
                    )
                    .small()
                    .color(t.text_muted),
                );
            }
        }
        if ui.button("Design").clicked() {
            let target = selection.filter(|_| state.selection_only);
            action = Some(CrisprAction::Design(state.params(target)));
        }
    });

    let Some(results) = &mut state.results else {
        return action;
    };
    ui.add_space(t.spacing);
    let guides = match results {
        Ok(g) if !g.is_empty() => g,
        Ok(_) => {
            ui.label(
                RichText::new(
                    "No guides found here. Widen the region or try a nuclease with a shorter PAM.",
                )
                .color(t.text_muted),
            );
            return action;
        }
        Err(e) => {
            ui.label(RichText::new(e.as_str()).color(t.error));
            return action;
        }
    };
    ui.label(
        RichText::new(format!(
            "{} possible guides, best first. The score is sequence-based only: it says nothing \
             about chromatin, expression or delivery. Click a spacer to select it.",
            state.found
        ))
        .small()
        .color(t.text_muted),
    );
    for n in &state.notes {
        ui.label(RichText::new(n).small().color(t.text_muted));
    }
    ui.add_space(t.spacing);
    egui::Grid::new("crispr-guides")
        .striped(true)
        .spacing(vec2(t.spacing * 2.0, t.spacing * 0.6))
        .show(ui, |ui| {
            for h in [
                "Score",
                "Spacer (5' to 3')",
                "PAM",
                "Strand",
                "Cut",
                "Break",
                "GC",
                "In",
                "Name",
                "",
            ] {
                ui.label(RichText::new(h).strong());
            }
            ui.end_row();
            for (i, g) in guides.iter_mut().enumerate() {
                let score = if g.warnings.is_empty() {
                    RichText::new(format!("{:.0}", g.score))
                } else {
                    RichText::new(format!("{:.0} !", g.score)).color(t.error)
                };
                let marker = ui.label(score);
                if !g.warnings.is_empty() {
                    marker.on_hover_text(g.warnings.join("\n"));
                }
                let seq = ui.add(
                    egui::Label::new(RichText::new(&g.spacer).monospace()).sense(Sense::click()),
                );
                let hover = format!(
                    "{} nt at {}..{}{}",
                    g.spacer.chars().count(),
                    g.protospacer.start + 1,
                    end1(g.protospacer, len),
                    if g.warnings.is_empty() {
                        String::new()
                    } else {
                        format!("\n{}", g.warnings.join("\n"))
                    }
                );
                if seq.on_hover_text(hover).clicked() {
                    action = Some(CrisprAction::Select(g.protospacer));
                }
                ui.label(RichText::new(&g.pam).monospace());
                ui.label(if g.strand == Strand::Reverse {
                    "reverse"
                } else {
                    "forward"
                });
                ui.label(cut_text(g));
                ui.label(&g.overhang);
                ui.label(format!("{:.0} %", g.gc));
                let inside = ui.label(if g.in_features.is_empty() {
                    "-".to_string()
                } else {
                    g.in_features.join(", ")
                });
                if !g.in_features.is_empty() {
                    inside.on_hover_text("The features this protospacer overlaps");
                }
                // `add_sized`, not `desired_width`: inside a grid cell a text edit is sized
                // by the column, which the short "Name" header would otherwise set.
                ui.add_sized(
                    [120.0, ui.spacing().interact_size.y],
                    egui::TextEdit::singleline(&mut g.name).id_salt(("crispr-name", i)),
                )
                .on_hover_text("The name the guide is kept under; rename it later in Features");
                ui.horizontal(|ui| {
                    if ui
                        .button("Keep")
                        .on_hover_text("Annotate the protospacer on the construct")
                        .clicked()
                    {
                        action = Some(CrisprAction::Add(json!({
                            "spacer": g.spacer,
                            "nuclease": state.nuclease,
                            "name": g.name,
                            "range": g.protospacer,
                        })));
                    }
                    if let Some((f, r)) = &g.oligos {
                        let text = format!("{}-F\t{f}\n{}-R\t{r}", g.name, g.name);
                        let hint = {
                            let mut lines =
                                vec![format!("{}-F  {f}", g.name), format!("{}-R  {r}", g.name)];
                            lines.extend(g.oligo_notes.iter().cloned());
                            lines.join("\n")
                        };
                        if ui.button("Copy oligos").on_hover_text(hint).clicked() {
                            action = Some(CrisprAction::Copy(text));
                        }
                    }
                });
                ui.end_row();
            }
        });
    action
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_command_answers() {
        let mut s = CrisprState::default();
        let answer = json!({
            "found": 2,
            "notes": ["a note"],
            "guides": [{
                "name": "grEGFP",
                "spacer": "GTCAGACTGATCGTACGGAT",
                "pam": "AGG",
                "protospacer": {"start": 4, "end": 24},
                "strand": "forward",
                "cut": {"top": 21, "bottom": 21, "overhang": {"kind": "blunt"}, "outside": false},
                "gc_percent": 50.0,
                "score": 100.0,
                "in_features": ["EGFP"],
                "warnings": [],
                "oligos": {"forward": "CACCG...", "reverse": "AAAC...", "notes": ["n"]},
            }, {"broken": true}],
        });
        s.set_results(Ok(answer));
        let guides = s.results.as_ref().unwrap().as_ref().unwrap();
        assert_eq!(guides.len(), 1, "the broken row is dropped, not fatal");
        let g = &guides[0];
        assert_eq!((g.name.as_str(), g.overhang.as_str()), ("grEGFP", "blunt"));
        assert_eq!(cut_text(g), "22");
        assert!(g.oligos.is_some());
        assert_eq!(s.found, 2);
        // An error is kept and shown, not swallowed.
        s.set_results(Err("no".to_string()));
        assert!(s.results.as_ref().unwrap().is_err());
    }

    #[test]
    fn prime_edit_params_and_answers_follow_the_panel() {
        let mut s = CrisprState {
            priming: Some("grEGFP".into()),
            pe_at: 60,
            pe_replace: 1,
            pe_insert: " T ".into(),
            ..CrisprState::default()
        };
        let p = s.prime_edit_params(true);
        assert_eq!(p["guide"], "grEGFP");
        assert_eq!(p["at"], 60);
        assert_eq!(p["insert"], "T", "the box is trimmed before it is sent");
        assert_eq!(p["pbs"], 13);
        assert_eq!(p["homology"], 13);
        assert_eq!(p["preview"], true);
        assert_eq!(s.prime_edit_params(false)["preview"], false);

        s.set_prime_edits(Ok(json!({
            "guide": "grEGFP", "nuclease": "SpCas9-H840A", "strand": "forward",
            "nick": 27, "kind": "substitution", "replaced": "G", "inserted": "T",
            "nick_to_edit": 4, "homology": 13, "flap": "CTGATGGCTAAGACAATT",
            "edit": {"start": 31, "end": 32},
            "peg": {
                "spacer": "GTCAGTACCACGGTTACCTG", "rtt": "AATTGTCTTAGCCATCAG",
                "pbs": "GTAACCGTGGTAC",
                "extension": "AATTGTCTTAGCCATCAGGTAACCGTGGTAC",
                "pbs_gc_percent": 53.8, "pbs_tm": 39.7
            },
            "recut": [], "warnings": ["mind the C"], "notes": ["a note"],
            "nicking_guides": [
                {"spacer": "AAGCGATTCACACTGCAACA", "pam": "TGG",
                 "protospacer": {"start": 74, "end": 94}, "strand": "reverse",
                 "nick": 77, "offset": 50, "pe3b": false, "score": 100.0},
                {"broken": true}
            ],
            "product": {"name": "edited", "length": 120}
        })));
        let r = s.prime_edits.as_ref().unwrap().as_ref().unwrap();
        assert_eq!(r.extension, "AATTGTCTTAGCCATCAGGTAACCGTGGTAC");
        assert_eq!(r.extension, format!("{}{}", r.rtt, r.pbs));
        assert_eq!(r.edit, Range::new(31, 32));
        assert_eq!(r.product.as_deref(), Some("edited"));
        assert_eq!(r.warnings, vec!["mind the C".to_string()]);
        assert_eq!(r.nicking_guides.len(), 1, "the broken row is dropped");
        assert_eq!(r.nicking_guides[0].offset, 50);
        assert!(!r.nicking_guides[0].pe3b);
        // An error is kept and shown, not swallowed.
        s.set_prime_edits(Err("no".to_string()));
        assert!(s.prime_edits.as_ref().unwrap().is_err());
    }

    #[test]
    fn params_follow_the_panel() {
        let mut s = CrisprState::default();
        let p = s.params(Some(Range::new(10, 90)));
        assert_eq!(p["nuclease"], "SpCas9");
        assert_eq!(p["range"]["start"], 10);
        assert_eq!(p["avoid"], json!(["BbsI", "BsmBI"]));
        assert!(p.get("spacer_len").is_none(), "0 means the default");
        s.spacer_len = 23;
        s.avoid = " , ".to_string();
        let p = s.params(None);
        assert_eq!(p["spacer_len"], 23);
        assert_eq!(p["avoid"], json!([]));
        assert!(p.get("range").is_none());
    }

    #[test]
    fn base_edit_params_and_answers_follow_the_panel() {
        let mut s = CrisprState {
            editing: Some("grEGFP".into()),
            editor: "ABE7.10".into(),
            ..CrisprState::default()
        };
        let p = s.base_edit_params(true);
        assert_eq!(p["guide"], "grEGFP");
        assert_eq!(p["editor"], "ABE7.10");
        assert_eq!(p["preview"], true);
        assert_eq!(s.base_edit_params(false)["preview"], false);

        s.set_base_edits(Ok(json!({
            "editor": "BE3", "guide": "grEGFP", "window": [4, 8],
            "window_sequence": "CAATG", "bystanders": 1,
            "description": "BE3 with grEGFP: C25T",
            "notes": ["a stated range"],
            "product": {"name": "knockout", "length": 62},
            "changes": [{
                "position": 4, "at": 24, "from": "C", "to": "T",
                "top_from": "C", "top_to": "T", "intended": true,
                "in_features": ["orf"],
                "protein": [{
                    "feature": "orf", "codon": 2, "from_codon": "CAA", "to_codon": "TAA",
                    "from_amino_acid": "Q", "to_amino_acid": "*",
                    "silent": false, "stop_gained": true, "stop_lost": false
                }]
            }]
        })));
        let Some(Ok(b)) = &s.base_edits else {
            panic!("{:?}", s.base_edits)
        };
        assert_eq!(b.window, (4, 8));
        assert_eq!(b.window_sequence, "CAATG");
        assert_eq!(b.bystanders, 1);
        assert_eq!(b.product.as_deref(), Some("knockout"));
        assert_eq!(b.changes.len(), 1);
        let c = &b.changes[0];
        // The change is shown as it reads on the top strand, at its 1-based position.
        assert_eq!((c.at, c.from.as_str(), c.to.as_str()), (24, "C", "T"));
        assert!(c.intended);
        assert!(c.stop_gained);
        assert_eq!(c.protein, vec!["orf Q2*".to_string()]);

        s.set_base_edits(Err("no".into()));
        assert!(s.base_edits.unwrap().is_err());
    }

    #[test]
    fn mmej_params_and_answers_follow_the_panel() {
        let mut s = CrisprState {
            joining: Some("grEGFP".into()),
            min_microhomology: 4,
            mmej_window: 25,
            ..CrisprState::default()
        };
        let p = s.mmej_params();
        assert_eq!(p["guide"], "grEGFP");
        assert_eq!(p["min_microhomology"], 4);
        assert_eq!(p["window"], 25);
        // Applying one carries the same settings, so the pattern numbering still means the
        // same thing as the row the user clicked.
        let e = s.mmej_edit_params(2);
        assert_eq!(e["guides"], json!(["grEGFP"]));
        assert_eq!(e["repair"]["kind"], "mmej");
        assert_eq!(e["repair"]["pattern"], 2);
        assert_eq!(e["repair"]["min_microhomology"], 4);
        assert_eq!(e["repair"]["window"], 25);

        s.set_deletions(Ok(json!({
            "guide": "grEGFP", "at": 57, "found": 4, "frameshifting": 3,
            "frameshift_share": 75.0, "notes": ["not a guarantee"],
            "patterns": [{
                "microhomology": "CTTACGTCA", "length": 9,
                "deleted": {"start": 57, "end": 74}, "deleted_length": 17,
                "delete_before": 0, "delete_after": 17,
                "frameshift": true, "product_length": 86
            }]
        })));
        let Some(Ok(d)) = &s.deletions else {
            panic!("{:?}", s.deletions)
        };
        assert_eq!(d.at, 57);
        assert_eq!(d.found, 4);
        assert_eq!(d.frameshifting, 3);
        assert_eq!(d.frameshift_share, Some(75.0));
        assert_eq!(d.patterns.len(), 1);
        assert_eq!(d.patterns[0].microhomology, "CTTACGTCA");
        assert_eq!(d.patterns[0].deleted, Range::new(57, 74));
        assert!(d.patterns[0].frameshift);

        s.set_deletions(Err("no".into()));
        assert!(s.deletions.unwrap().is_err());
    }

    #[test]
    fn offtarget_params_and_answers_follow_the_panel() {
        let mut s = CrisprState {
            checking: Some("grEGFP".into()),
            ot_mismatches: 2,
            ot_all_open: true,
            ..CrisprState::default()
        };
        let p = s.offtarget_params();
        assert_eq!(p["guide"], "grEGFP");
        assert_eq!(p["max_mismatches"], 2);
        assert_eq!(p["all_open"], true);

        s.set_off_targets(Ok(json!({
            "guide": "grEGFP",
            "spacer": "GCATCAGTACGTGCATTCAG",
            "specificity": 48.8,
            "searched": "ot (1069 bases)",
            "found": 2,
            "notes": ["no CFD score"],
            "hits": [{
                "where": {"source": "ot", "range": {"start": 200, "end": 220}, "strand": "forward"},
                "protospacer": "GCATCAGTACGTGCATTCAG", "pam": "AGG",
                "mismatches": 0, "positions": [], "from_pam": [],
                "in_seed": false, "score": 100.0, "in_features": [], "exact": true
            }, {
                "where": {"source": "ot", "range": {"start": 523, "end": 543}, "strand": "reverse"},
                "protospacer": "GAATCAGTACGTGCATTCAG", "pam": "TGG",
                "mismatches": 1, "positions": [2], "from_pam": [19],
                "in_seed": false, "score": 100.0, "in_features": ["lacZ"], "exact": false
            }]
        })));
        let Some(Ok(r)) = &s.off_targets else {
            panic!("{:?}", s.off_targets)
        };
        assert_eq!(r.found, 2);
        assert_eq!(r.specificity, Some(48.8));
        // The space travels with the number, always.
        assert_eq!(r.searched, "ot (1069 bases)");
        assert_eq!(r.hits.len(), 2);
        assert!(r.hits[0].exact);
        assert_eq!(r.hits[1].positions, vec![2]);
        assert_eq!(r.hits[1].strand, Strand::Reverse);
        assert_eq!(r.hits[1].in_features, vec!["lacZ".to_string()]);

        s.set_off_targets(Err("no".into()));
        assert!(s.off_targets.unwrap().is_err());
    }

    #[test]
    fn edit_params_follow_the_panel() {
        let mut s = CrisprState {
            cutting_with: vec!["grEGFP".into()],
            repair: RepairKind::Indel,
            delete_before: 1,
            delete_after: 4,
            insert: "TT".into(),
            ..CrisprState::default()
        };
        let p = s.edit_params();
        assert_eq!(p["guides"], json!(["grEGFP"]));
        assert_eq!(p["repair"]["kind"], "indel");
        assert_eq!(p["repair"]["delete_before"], 1);
        assert_eq!(p["repair"]["insert"], "TT");
        s.repair = RepairKind::Hdr;
        s.donor = Some(7);
        s.min_arm = 45;
        let p = s.edit_params();
        assert_eq!(p["repair"]["kind"], "hdr");
        assert_eq!(p["repair"]["document"], 7);
        assert_eq!(p["repair"]["min_arm"], 45);
        s.repair = RepairKind::Precise;
        assert_eq!(s.edit_params()["repair"], json!({"kind": "precise"}));

        // The answer becomes one line, and a re-cut is called out.
        s.set_edit_result(Ok(json!({
            "product": {"name": "knock-in", "length": 343},
            "description": "20 bases knocked in",
            "still_a_target": [{"guide": "grEGFP"}],
        })));
        let line = s.edit_result.clone().unwrap().unwrap();
        assert!(line.contains("knock-in (343 bp)"), "{line}");
        assert!(line.contains("cut it again"), "{line}");
        s.set_edit_result(Err("no".into()));
        assert!(s.edit_result.unwrap().is_err());
    }

    /// The panel with real results draws. Set `SNAPPIESNAP_CRISPR_PNG=/path.png` to look.
    #[test]
    fn panel_with_results_draws() {
        use snappiesnap_engine::Document;
        use snappiesnap_engine::doc::{Alphabet, Molecule, Seq, Topology};
        let mut x: u32 = 7;
        let seq: String = (0..800)
            .map(|_| {
                x = x.wrapping_mul(1_103_515_245).wrapping_add(12345);
                b"ACGT"[((x >> 16) % 4) as usize] as char
            })
            .collect();
        let m = Molecule::new(
            "m",
            Seq::new(Alphabet::Dna, seq).unwrap(),
            Topology::Circular,
        )
        .unwrap();
        let mut session = Session::new();
        session.open_document(Document::new(m));
        let mut state = CrisprState {
            count: 6,
            ..CrisprState::default()
        };
        let answer = session
            .execute("crispr_guides", state.params(Some(Range::new(100, 300))))
            .map_err(|e| e.message);
        state.set_results(answer);
        assert!(
            matches!(&state.results, Some(Ok(g)) if !g.is_empty()),
            "{:?}",
            state.results
        );
        let t = Tokens::light();
        // A guide kept on the construct, so the edit block has something to cut with.
        session
            .execute(
                "crispr_add_guide",
                json!({ "spacer": state.results.as_ref().unwrap().as_ref().unwrap()[0].spacer }),
            )
            .unwrap();
        state.repair = RepairKind::Hdr;
        // And a real off-target search, so the hit table has rows.
        state.ot_mismatches = 4;
        state.checking = kept_guides(&session).first().cloned();
        assert!(state.checking.is_some());
        let answer = session
            .execute("crispr_offtargets", state.offtarget_params())
            .map_err(|e| e.message);
        state.set_off_targets(answer);
        assert!(
            matches!(&state.off_targets, Some(Ok(r)) if !r.hits.is_empty()),
            "{:?}",
            state.off_targets
        );
        // And a real guide index of a file, so the block shows what one says.
        {
            use snappiesnap_engine::MemoryFs;
            let mut y: u32 = 99;
            let genome: String = (0..4_000)
                .map(|_| {
                    y = y.wrapping_mul(1_103_515_245).wrapping_add(12345);
                    b"ACGT"[((y >> 16) % 4) as usize] as char
                })
                .collect();
            let fasta = format!(">chr1\n{genome}\n");
            let mut indexed = Session::new().with_platform(std::sync::Arc::new(
                MemoryFs::new().with_file("genome.fa", fasta.into_bytes()),
            ));
            let answer = indexed
                .execute("crispr_index_build", json!({"file": "genome.fa"}))
                .map_err(|e| e.message);
            let answer = answer.map(|v| index_message(&v));
            assert!(
                answer.as_ref().is_ok_and(|m| m.starts_with("Indexed:")),
                "{answer:?}"
            );
            state.ot_file = "genome.fa".to_string();
            state.index_result = Some(answer);
        }
        state.joining = state.checking.clone();
        state.min_microhomology = 3;
        let answer = session
            .execute("crispr_mmej", state.mmej_params())
            .map_err(|e| e.message);
        state.set_deletions(answer);
        assert!(
            matches!(&state.deletions, Some(Ok(d)) if !d.patterns.is_empty()),
            "{:?}",
            state.deletions
        );
        state.editing = state.checking.clone();
        let answer = session
            .execute("crispr_base_edit", state.base_edit_params(true))
            .map_err(|e| e.message);
        state.set_base_edits(answer);
        assert!(
            matches!(&state.base_edits, Some(Ok(_))),
            "{:?}",
            state.base_edits
        );
        // And a prime edit: a one-base change a little past the guide's nick.
        state.priming = state.checking.clone();
        let nick = state.results.as_ref().unwrap().as_ref().unwrap()[0]
            .cut
            .0
            .or(state.results.as_ref().unwrap().as_ref().unwrap()[0].cut.1)
            .unwrap();
        state.pe_at = nick + 5;
        state.pe_replace = 1;
        state.pe_insert = "T".to_string();
        let answer = session
            .execute("crispr_prime_edit", state.prime_edit_params(true))
            .map_err(|e| e.message);
        state.set_prime_edits(answer);
        assert!(
            matches!(&state.prime_edits, Some(Ok(p)) if !p.extension.is_empty()),
            "{:?}",
            state.prime_edits
        );
        // And off-targets with a bulge allowed, so the Bulge column has something in it.
        state.ot_bulges = true;
        state.ot_bulge_mismatches = 1;
        state.ot_file.clear();
        let answer = session
            .execute("crispr_offtargets", state.offtarget_params())
            .map_err(|e| e.message);
        state.set_off_targets(answer);
        assert!(
            matches!(&state.off_targets, Some(Ok(r)) if r.hits.iter().any(|h| h.bulge.is_some())),
            "no bulged hit: {:?}",
            state.off_targets
        );
        // And guides for a type VI nuclease against the same sequence read as a message.
        state.rna_count = 4;
        state.rna_selection_only = false;
        let answer = session
            .execute("crispr_rna_guides", state.rna_params(None))
            .map_err(|e| e.message);
        state.set_rna_guides(answer);
        assert!(
            matches!(&state.rna_guides, Some(Ok(r)) if r.guides.len() == 4),
            "{:?}",
            state.rna_guides
        );
        let image = crate::offscreen::render(
            1400,
            2100,
            1.0,
            |ctx| t.apply(ctx),
            |ui| {
                egui::Frame::new().fill(t.panel).show(ui, |ui| {
                    show(ui, &t, &session, &mut state);
                    ui.separator();
                    show_edit(ui, &t, &session, &mut state);
                    ui.separator();
                    show_offtargets(ui, &t, &session, &mut state);
                    ui.separator();
                    show_deletions(ui, &t, &session, &mut state);
                    ui.separator();
                    show_base_edit(ui, &t, &session, &mut state);
                    ui.separator();
                    show_prime_edit(ui, &t, &session, &mut state);
                    ui.separator();
                    show_rna_guides(ui, &t, &session, &mut state);
                });
            },
        )
        .unwrap();
        if let Ok(path) = std::env::var("SNAPPIESNAP_CRISPR_PNG") {
            crate::offscreen::write_png(&path, &image).unwrap();
        }
    }
}
