//! Fetching a gene from NCBI by name: the panel, and what it shows.
//!
//! A gene is asked for the way it is said in the lab — a symbol and an organism — and the panel
//! shows what that name matches before anything is downloaded: each candidate's description,
//! where it sits, how long it is and how many bases would be fetched. Opening one brings the
//! annotated stretch of the chromosome, with the exons and splice variants the annotation gives
//! it and the introns SnappieSnap derives between them.
//!
//! The panel holds no logic of its own: `gene_search` and `gene_open` do the work, and this is
//! their state and their table. Every field is serde-serialisable, so the control channel can
//! read and drive it.

use eframe::egui::{self, RichText, Ui, vec2};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

use crate::theme::Tokens;

/// Which transcripts get derived introns, as the panel offers it.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum Introns {
    /// The transcript with the most exons: one readable set.
    #[default]
    Longest,
    /// Every transcript's, named after it.
    All,
    /// Only what the record itself annotates.
    None,
}

impl Introns {
    pub const ALL: [Introns; 3] = [Introns::Longest, Introns::All, Introns::None];

    pub fn label(self) -> &'static str {
        match self {
            Introns::Longest => "longest transcript",
            Introns::All => "every transcript",
            Introns::None => "none",
        }
    }

    pub fn id(self) -> &'static str {
        match self {
            Introns::Longest => "longest",
            Introns::All => "all",
            Introns::None => "none",
        }
    }

    pub fn hint(self) -> &'static str {
        match self {
            Introns::Longest => {
                "One readable set of introns, from the transcript with the most exons"
            }
            Introns::All => {
                "Every transcript's introns, each named after it. Thorough, and crowded on the \
                 map for a gene with many variants"
            }
            Introns::None => "Only the exons, transcripts and proteins the record annotates",
        }
    }
}

/// One gene a search matched, as shown.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Candidate {
    pub uid: String,
    pub symbol: String,
    pub description: String,
    pub organism: String,
    pub map_location: String,
    pub accession: String,
    pub strand: String,
    pub length: usize,
    pub exons: usize,
    /// How many bases `gene_open` would fetch, flanks included.
    pub would_fetch: Option<usize>,
    pub too_long: bool,
}

/// What one search found.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Found {
    pub gene: String,
    pub organism: String,
    pub candidates: Vec<Candidate>,
    pub notes: Vec<String>,
}

/// The panel's state.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct GeneState {
    /// Whether the panel is open.
    pub open: bool,
    /// What to look for: a symbol, a name, or an NCBI Gene id.
    pub gene: String,
    pub organism: String,
    /// Bases either side of the gene.
    pub flank: usize,
    pub introns: Introns,
    /// What the last search found, or why it failed.
    pub found: Option<Result<Found, String>>,
    /// What the last open said, or why it failed.
    pub opened: Option<Result<String, String>>,
    /// Set while a request is in flight, so the panel can say it is waiting.
    pub busy: bool,
}

impl Default for GeneState {
    fn default() -> Self {
        GeneState {
            open: false,
            gene: String::new(),
            organism: "Homo sapiens".to_string(),
            flank: 2_000,
            introns: Introns::default(),
            found: None,
            opened: None,
            busy: false,
        }
    }
}

impl GeneState {
    /// The `gene_search` params for what the panel is asking.
    pub fn search_params(&self) -> Value {
        json!({
            "gene": self.gene.trim(),
            "organism": self.organism.trim(),
            "flank": self.flank,
        })
    }

    /// The `gene_open` params for one candidate, named by its NCBI Gene id so the right gene is
    /// opened even where the symbol is ambiguous.
    pub fn open_params(&self, uid: &str) -> Value {
        json!({
            "gene": uid,
            "organism": self.organism.trim(),
            "flank": self.flank,
            "introns": self.introns.id(),
            "again": true,
        })
    }

    /// Keep what `gene_search` answered.
    pub fn set_found(&mut self, answer: Result<Value, String>) {
        self.busy = false;
        self.found = Some(answer.map(|v| {
            Found {
                gene: text(&v, "gene"),
                organism: text(&v, "organism"),
                candidates: v
                    .get("candidates")
                    .and_then(Value::as_array)
                    .map(|a| a.iter().filter_map(candidate).collect())
                    .unwrap_or_default(),
                notes: v
                    .get("notes")
                    .and_then(Value::as_array)
                    .map(|a| {
                        a.iter()
                            .filter_map(|n| n.as_str().map(str::to_string))
                            .collect()
                    })
                    .unwrap_or_default(),
            }
        }));
    }

    /// Keep what `gene_open` answered, as one line.
    pub fn set_opened(&mut self, answer: Result<Value, String>) {
        self.busy = false;
        self.opened = Some(answer.map(|v| opened_message(&v)));
    }
}

fn text(v: &Value, key: &str) -> String {
    v.get(key)
        .and_then(Value::as_str)
        .unwrap_or_default()
        .to_string()
}

fn number(v: &Value, key: &str) -> usize {
    v.get(key)
        .and_then(Value::as_u64)
        .and_then(|n| usize::try_from(n).ok())
        .unwrap_or(0)
}

fn candidate(v: &Value) -> Option<Candidate> {
    Some(Candidate {
        uid: text(v, "uid"),
        symbol: text(v, "symbol"),
        description: text(v, "description"),
        organism: text(v, "organism"),
        map_location: text(v, "map_location"),
        accession: text(v, "accession"),
        strand: text(v, "strand"),
        length: number(v, "length"),
        exons: number(v, "exons"),
        would_fetch: v
            .get("would_fetch")
            .and_then(Value::as_u64)
            .and_then(|n| usize::try_from(n).ok()),
        too_long: v.get("too_long").and_then(Value::as_bool).unwrap_or(false),
    })
}

/// What arrived, in one sentence: the point is that a user can tell at a glance whether the
/// splice variants and introns they wanted are there.
pub fn opened_message(v: &Value) -> String {
    if v.get("already_open").and_then(Value::as_bool) == Some(true) {
        return format!("{} is already open.", text(v, "name"));
    }
    let region = v.get("region").cloned().unwrap_or_default();
    format!(
        "{} opened: {} bases of {} ({}..{}, {} strand), {} transcript{} with {} exons, and {} \
         derived intron{}.",
        text(v, "name"),
        number(v, "length"),
        text(v, "accession"),
        number(&region, "start"),
        number(&region, "stop"),
        text(&region, "strand"),
        number(v, "transcripts"),
        if number(v, "transcripts") == 1 {
            ""
        } else {
            "s"
        },
        number(v, "exons"),
        number(v, "introns"),
        if number(v, "introns") == 1 { "" } else { "s" },
    )
}

/// What the panel is asking for.
#[derive(Debug, Clone, PartialEq)]
pub enum GeneAction {
    /// Run `gene_search` with these params.
    Search(Value),
    /// Run `gene_open` with these params.
    Open(Value),
}

/// The panel as a window of its own. Returns what the user asked for, if anything.
pub fn window(ctx: &egui::Context, t: &Tokens, state: &mut GeneState) -> Option<GeneAction> {
    let mut open = state.open;
    let mut action = None;
    egui::Window::new("Open a gene from NCBI")
        .open(&mut open)
        .pivot(egui::Align2::CENTER_TOP)
        .default_pos(ctx.content_rect().center_top() + vec2(0.0, 90.0))
        .collapsible(false)
        .default_width(620.0)
        .show(ctx, |ui| {
            action = show(ui, t, state);
        });
    state.open = open;
    action
}

/// Draw the panel. Returns what the user asked for, if anything.
pub fn show(ui: &mut Ui, t: &Tokens, state: &mut GeneState) -> Option<GeneAction> {
    let mut action = None;
    ui.label(
        RichText::new(
            "A gene by name, from NCBI: its genomic sequence with the exons, splice variants and \
             proteins the annotation gives it, and the introns derived between them.",
        )
        .small()
        .color(t.text_muted),
    );
    ui.add_space(4.0);
    ui.horizontal_wrapped(|ui| {
        ui.label("Gene");
        let entry = ui.add(
            egui::TextEdit::singleline(&mut state.gene)
                .hint_text("STXBP1, or an NCBI Gene id")
                .desired_width(170.0),
        );
        ui.label("in");
        ui.add(
            egui::TextEdit::singleline(&mut state.organism)
                .hint_text("Homo sapiens")
                .desired_width(150.0),
        )
        .on_hover_text("A scientific or common name. Leave it empty to search every organism");
        let ready = !state.gene.trim().is_empty();
        // Enter in the name field searches, which is what a hand on the keyboard expects.
        let entered = entry.lost_focus() && ui.input(|i| i.key_pressed(egui::Key::Enter));
        if (ui
            .add_enabled(ready && !state.busy, egui::Button::new("Find"))
            .on_disabled_hover_text(if state.busy {
                "Waiting for NCBI\u{2026}"
            } else {
                "Name a gene first"
            })
            .clicked()
            || (entered && ready && !state.busy))
            && ready
        {
            state.opened = None;
            state.busy = true;
            action = Some(GeneAction::Search(state.search_params()));
        }
    });
    ui.horizontal_wrapped(|ui| {
        ui.label("with");
        ui.add(
            egui::DragValue::new(&mut state.flank)
                .speed(100.0)
                .range(0..=1_000_000)
                .suffix(" bases either side"),
        )
        .on_hover_text(
            "Sequence beyond the gene itself, so a promoter and the untranslated ends come too",
        );
        ui.label("and introns from the");
        egui::ComboBox::from_id_salt("gene-introns")
            .selected_text(state.introns.label())
            .show_ui(ui, |ui| {
                for choice in Introns::ALL {
                    ui.selectable_value(&mut state.introns, choice, choice.label())
                        .on_hover_text(choice.hint());
                }
            });
    });
    if state.busy {
        ui.add_space(4.0);
        ui.horizontal(|ui| {
            ui.spinner();
            ui.label(
                RichText::new("asking NCBI\u{2026}")
                    .small()
                    .color(t.text_muted),
            );
        });
    }
    if let Some(message) = &state.opened {
        ui.add_space(4.0);
        match message {
            Ok(text) => {
                ui.label(RichText::new(text).color(t.text));
            }
            Err(e) => {
                ui.label(RichText::new(e).color(t.error));
            }
        }
    }
    match &state.found {
        Some(Err(e)) => {
            ui.add_space(6.0);
            ui.label(RichText::new(e).color(t.error));
        }
        Some(Ok(found)) => {
            ui.add_space(6.0);
            if found.candidates.is_empty() {
                for note in &found.notes {
                    ui.label(RichText::new(note).small().color(t.text_muted));
                }
            } else {
                ui.label(
                    RichText::new(format!(
                        "{} match{} for {:?}{}",
                        found.candidates.len(),
                        if found.candidates.len() == 1 {
                            ""
                        } else {
                            "es"
                        },
                        found.gene,
                        match found.organism.trim() {
                            "" => String::new(),
                            o => format!(" in {o}"),
                        }
                    ))
                    .strong(),
                );
                let mut chosen: Option<String> = None;
                egui::Grid::new("gene-candidates")
                    .striped(true)
                    .num_columns(6)
                    .spacing(vec2(12.0, 4.0))
                    .show(ui, |ui| {
                        for h in ["Gene", "Where", "Length", "Exons", "Would fetch", ""] {
                            ui.label(RichText::new(h).small().color(t.text_muted));
                        }
                        ui.end_row();
                        for c in &found.candidates {
                            ui.label(RichText::new(&c.symbol).strong())
                                .on_hover_text(format!(
                                    "{}\n{}\nNCBI Gene id {}",
                                    c.description, c.organism, c.uid
                                ));
                            ui.label(
                                RichText::new(format!(
                                    "{} {} ({})",
                                    c.accession,
                                    c.map_location,
                                    match c.strand.as_str() {
                                        "reverse" => "rev",
                                        _ => "fwd",
                                    }
                                ))
                                .small(),
                            );
                            ui.label(RichText::new(format!("{} b", c.length)).small());
                            ui.label(RichText::new(format!("{}", c.exons)).small());
                            ui.label(
                                RichText::new(match c.would_fetch {
                                    Some(n) => format!("{n} b"),
                                    None => "too long".to_string(),
                                })
                                .small()
                                .color(if c.too_long {
                                    t.error
                                } else {
                                    t.text_muted
                                }),
                            );
                            if ui
                                .add_enabled(!c.too_long && !state.busy, egui::Button::new("Open"))
                                .on_disabled_hover_text(if c.too_long {
                                    "Longer than one fetch takes: ask for fewer flanking bases"
                                } else {
                                    "Waiting for NCBI\u{2026}"
                                })
                                .clicked()
                            {
                                chosen = Some(c.uid.clone());
                            }
                            ui.end_row();
                        }
                    });
                if let Some(uid) = chosen {
                    state.opened = None;
                    state.busy = true;
                    action = Some(GeneAction::Open(state.open_params(&uid)));
                }
                ui.add_space(4.0);
                for note in &found.notes {
                    ui.label(RichText::new(note).small().color(t.text_muted));
                }
            }
        }
        None => {}
    }
    action
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_params_carry_what_the_panel_is_asking_for() {
        let state = GeneState {
            gene: "  STXBP1 ".to_string(),
            flank: 500,
            introns: Introns::All,
            ..Default::default()
        };
        let p = state.search_params();
        assert_eq!(p["gene"], json!("STXBP1"), "trimmed");
        assert_eq!(p["organism"], json!("Homo sapiens"));
        assert_eq!(p["flank"], json!(500));
        // Opening names the gene by its NCBI id, so an ambiguous symbol can't open the wrong one.
        let p = state.open_params("6812");
        assert_eq!(p["gene"], json!("6812"));
        assert_eq!(p["introns"], json!("all"));
        assert_eq!(p["again"], json!(true));
    }

    #[test]
    fn a_search_answer_becomes_a_table() {
        let mut state = GeneState {
            busy: true,
            ..Default::default()
        };
        state.set_found(Ok(json!({
            "gene": "STXBP1",
            "organism": "Homo sapiens",
            "found": 1,
            "candidates": [{
                "uid": "6812",
                "symbol": "STXBP1",
                "description": "syntaxin binding protein 1",
                "organism": "Homo sapiens",
                "map_location": "9q34.11",
                "accession": "NC_000009.12",
                "strand": "forward",
                "length": 116_284,
                "exons": 20,
                "would_fetch": 120_284,
                "too_long": false
            }],
            "notes": ["from NCBI Gene"]
        })));
        assert!(!state.busy, "the wait is over");
        let found = match &state.found {
            Some(Ok(f)) => f,
            other => panic!("expected candidates, got {other:?}"),
        };
        let c = found.candidates.first().expect("one candidate");
        assert_eq!(c.symbol, "STXBP1");
        assert_eq!(c.uid, "6812");
        assert_eq!(c.exons, 20);
        assert_eq!(c.would_fetch, Some(120_284));
        assert!(!c.too_long);
    }

    #[test]
    fn a_gene_too_long_to_fetch_is_marked_rather_than_hidden() {
        let mut state = GeneState::default();
        state.set_found(Ok(json!({
            "candidates": [{"uid": "1", "symbol": "HUGE", "would_fetch": null, "too_long": true}],
        })));
        let found = match &state.found {
            Some(Ok(f)) => f,
            other => panic!("expected candidates, got {other:?}"),
        };
        let c = found.candidates.first().expect("one candidate");
        assert!(c.too_long);
        assert_eq!(c.would_fetch, None);
    }

    #[test]
    fn an_error_is_kept_as_the_error_it_was() {
        let mut state = GeneState {
            busy: true,
            ..Default::default()
        };
        state.set_found(Err("the search request to NCBI failed".to_string()));
        assert!(!state.busy);
        assert!(matches!(&state.found, Some(Err(e)) if e.contains("NCBI")));
    }

    #[test]
    fn what_arrived_is_said_in_one_sentence() {
        let message = opened_message(&json!({
            "name": "STXBP1",
            "accession": "NC_000009.12",
            "length": 120_284,
            "region": {"start": 127_577_747, "stop": 127_698_030, "strand": "forward"},
            "transcripts": 4,
            "exons": 78,
            "introns": 19
        }));
        assert!(message.contains("STXBP1 opened"), "{message}");
        assert!(message.contains("120284 bases"), "{message}");
        assert!(message.contains("4 transcripts"), "{message}");
        assert!(message.contains("78 exons"), "{message}");
        assert!(message.contains("19 derived introns"), "{message}");
        // A gene already open is said so rather than counted again.
        let message = opened_message(&json!({"name": "STXBP1", "already_open": true}));
        assert_eq!(message, "STXBP1 is already open.");
    }

    #[test]
    fn one_transcript_and_one_intron_are_not_plural() {
        let message = opened_message(&json!({
            "name": "G", "transcripts": 1, "exons": 2, "introns": 1
        }));
        assert!(message.contains("1 transcript with"), "{message}");
        assert!(message.contains("1 derived intron."), "{message}");
    }
}
