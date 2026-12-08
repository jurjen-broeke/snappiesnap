//! The primer design panel in the Primers tab: design a pair for the selected region (through
//! the `design_primers` command), review the candidates and keep one.

use eframe::egui::{self, RichText, Sense, Ui, vec2};
use serde_json::{Value, json};
use snappiesnap_engine::Session;
use snappiesnap_engine::doc::Range;

use crate::theme::Tokens;

/// What the user asked for in the panel.
#[derive(Debug, Clone, PartialEq)]
pub enum DesignAction {
    /// Run `design_primers` with these params.
    Design(Value),
    /// Run `screening_primers` with these params.
    Screen(Value),
    /// Run `screening_digest` with these params: cut the band one pair makes.
    Digest(Value),
    /// Keep a pair: (name, residues) for the forward and reverse primer.
    Add([(String, String); 2]),
    /// Select a range of the molecule.
    Select(Range),
    /// Show the PCR with these primers (names) on the gel.
    PcrGel(String, String),
    /// Open the PCR product as a new document.
    PcrOpen(String, String),
}

/// A designed primer as shown.
#[derive(Debug, Clone, PartialEq)]
pub struct ShownPrimer {
    pub residues: String,
    pub range: Range,
    pub tm: f64,
    pub gc: f64,
    pub warnings: Vec<String>,
}

#[derive(Debug, Clone, PartialEq)]
pub struct ShownPair {
    pub forward: ShownPrimer,
    pub reverse: ShownPrimer,
    pub product: u64,
    pub warnings: Vec<String>,
}

/// What one template gives with one screening pair.
#[derive(Debug, Clone, PartialEq)]
pub struct ShownBand {
    pub template: String,
    /// `unedited`, `must_not_amplify` or `other`.
    pub role: String,
    pub lengths: Vec<usize>,
}

/// One screening pair as shown.
#[derive(Debug, Clone, PartialEq)]
pub struct ShownScreenPair {
    pub forward: ShownPrimer,
    pub reverse: ShownPrimer,
    pub product: Option<usize>,
    pub bands_here: usize,
    pub margin: (usize, usize),
    pub bands: Vec<ShownBand>,
    pub distinguishes: bool,
    pub warnings: Vec<String>,
}

/// One place a screening band has to cross.
#[derive(Debug, Clone, PartialEq)]
pub struct ShownJunction {
    pub name: String,
    pub spans: Range,
    pub pairs: Vec<ShownScreenPair>,
    pub problem: Option<String>,
}

/// One template's lane once the band is cut.
#[derive(Debug, Clone, PartialEq)]
pub struct ShownLane {
    pub template: String,
    pub role: String,
    pub amplicon: usize,
    pub fragments: Vec<usize>,
}

/// One enzyme, or pair, that tells the cut bands apart.
#[derive(Debug, Clone, PartialEq)]
pub struct ShownDigest {
    pub enzymes: Vec<String>,
    pub alternatives: Vec<Vec<String>>,
    pub lanes: Vec<ShownLane>,
    /// The templates are cut a different number of times: the edit changed this site.
    pub site_changed: bool,
    pub notes: Vec<String>,
}

/// What cutting one screening band found.
#[derive(Debug, Clone, PartialEq)]
pub struct Digest {
    pub suggestions: Vec<ShownDigest>,
    pub notes: Vec<String>,
}

/// What one screen found.
#[derive(Debug, Clone, PartialEq)]
pub struct Screen {
    pub junctions: Vec<ShownJunction>,
    pub notes: Vec<String>,
}

pub struct DesignState {
    pub target_tm: f64,
    pub min_len: usize,
    pub max_len: usize,
    pub search: usize,
    /// The region the results are for, and the results (or the error).
    pub results: Option<(Range, Result<Vec<ShownPair>, String>)>,
    /// The primer pair chosen for a PCR (names).
    pub pcr: (String, String),
    /// The construct before the edit, by open document id.
    pub screen_unedited: Option<u64>,
    /// Templates that must give no band, by open document id.
    pub screen_against: std::collections::BTreeSet<u64>,
    /// Bases either side of the change that no primer may touch.
    pub screen_flank: usize,
    pub screen_min: usize,
    pub screen_max: usize,
    /// The region the screen is for, and what it found.
    pub screen_results: Option<(Range, Result<Screen, String>)>,
    /// The pair whose band was cut (its forward primer), and what the digest search found.
    pub digest_results: Option<(String, Result<Digest, String>)>,
}

impl Default for DesignState {
    fn default() -> Self {
        DesignState {
            target_tm: 60.0,
            min_len: 18,
            max_len: 30,
            search: 0,
            results: None,
            pcr: (String::new(), String::new()),
            screen_unedited: None,
            screen_against: std::collections::BTreeSet::new(),
            screen_flank: snappiesnap_engine::bio::screen::DEFAULT_FLANK,
            screen_min: snappiesnap_engine::bio::screen::DEFAULT_MIN_PRODUCT,
            screen_max: snappiesnap_engine::bio::screen::DEFAULT_MAX_PRODUCT,
            screen_results: None,
            digest_results: None,
        }
    }
}

impl DesignState {
    /// The `design_primers` params for `region`.
    pub fn params(&self, region: Range) -> Value {
        json!({
            "range": region,
            "target_tm": self.target_tm,
            "min_len": self.min_len,
            "max_len": self.max_len.max(self.min_len),
            "search": self.search,
            "count": 5,
        })
    }

    /// The `screening_primers` params for `region`.
    pub fn screen_params(&self, region: Range) -> Value {
        let mut p = json!({
            "range": region,
            "must_not_amplify": self.screen_against.iter().copied().collect::<Vec<u64>>(),
            "flank": self.screen_flank,
            "min_product": self.screen_min,
            "max_product": self.screen_max.max(self.screen_min),
            "target_tm": self.target_tm,
            "min_len": self.min_len,
            "max_len": self.max_len.max(self.min_len),
        });
        if let (Some(id), Some(o)) = (self.screen_unedited, p.as_object_mut()) {
            o.insert("unedited".to_string(), json!(id));
        }
        p
    }

    /// The `screening_digest` params for one screening pair.
    ///
    /// The same templates the screen was run against: an enzyme is only worth suggesting if it
    /// tells those apart.
    pub fn digest_params(&self, forward: &str, reverse: &str) -> Value {
        let mut p = json!({
            "forward": forward,
            "reverse": reverse,
            "must_not_amplify": self.screen_against.iter().copied().collect::<Vec<u64>>(),
        });
        if let (Some(id), Some(o)) = (self.screen_unedited, p.as_object_mut()) {
            o.insert("unedited".to_string(), json!(id));
        }
        p
    }

    /// Keep what `screening_digest` answered for the pair whose forward primer is `key`.
    pub fn set_digest(&mut self, key: String, answer: Result<Value, String>) {
        let parsed = answer.map(|v| Digest {
            notes: strings(v.get("notes")),
            suggestions: v
                .get("suggestions")
                .and_then(Value::as_array)
                .map(|a| a.iter().filter_map(parse_digest).collect())
                .unwrap_or_default(),
        });
        self.digest_results = Some((key, parsed));
    }

    /// Keep what `screening_primers` answered for `region`.
    pub fn set_screen(&mut self, region: Range, answer: Result<Value, String>) {
        let parsed = answer.map(|v| Screen {
            notes: strings(v.get("notes")),
            junctions: v
                .get("junctions")
                .and_then(Value::as_array)
                .map(|a| a.iter().filter_map(parse_junction).collect())
                .unwrap_or_default(),
        });
        self.screen_results = Some((region, parsed));
    }

    /// Keep the command's answer for `region`.
    pub fn set_results(&mut self, region: Range, answer: Result<Value, String>) {
        let parsed = answer.map(|v| {
            v.get("pairs")
                .and_then(Value::as_array)
                .map(|pairs| pairs.iter().filter_map(parse_pair).collect())
                .unwrap_or_default()
        });
        self.results = Some((region, parsed));
    }
}

fn parse_primer(v: &Value) -> Option<ShownPrimer> {
    let range: Range = serde_json::from_value(v.get("range")?.clone()).ok()?;
    Some(ShownPrimer {
        residues: v.get("residues")?.as_str()?.to_string(),
        range,
        tm: v.get("tm")?.as_f64()?,
        gc: v.get("gc_percent")?.as_f64()?,
        warnings: strings(v.get("warnings")),
    })
}

fn parse_pair(v: &Value) -> Option<ShownPair> {
    Some(ShownPair {
        forward: parse_primer(v.get("forward")?)?,
        reverse: parse_primer(v.get("reverse")?)?,
        product: v.get("product")?.as_u64()?,
        warnings: strings(v.get("warnings")),
    })
}

fn parse_band(v: &Value) -> Option<ShownBand> {
    Some(ShownBand {
        template: v.get("template")?.as_str()?.to_string(),
        role: v.get("role")?.as_str()?.to_string(),
        lengths: v
            .get("lengths")
            .and_then(Value::as_array)
            .map(|a| {
                a.iter()
                    .filter_map(Value::as_u64)
                    .map(|n| n as usize)
                    .collect()
            })
            .unwrap_or_default(),
    })
}

fn parse_screen_pair(v: &Value) -> Option<ShownScreenPair> {
    let margin = v.get("margin").and_then(Value::as_array)?;
    Some(ShownScreenPair {
        forward: parse_primer(v.get("forward")?)?,
        reverse: parse_primer(v.get("reverse")?)?,
        product: v.get("product").and_then(Value::as_u64).map(|n| n as usize),
        bands_here: v.get("bands_here").and_then(Value::as_u64).unwrap_or(0) as usize,
        margin: (
            margin.first()?.as_u64()? as usize,
            margin.get(1)?.as_u64()? as usize,
        ),
        bands: v
            .get("bands")
            .and_then(Value::as_array)
            .map(|a| a.iter().filter_map(parse_band).collect())
            .unwrap_or_default(),
        distinguishes: v
            .get("distinguishes")
            .and_then(Value::as_bool)
            .unwrap_or(false),
        warnings: strings(v.get("warnings")),
    })
}

fn lengths(v: Option<&Value>) -> Vec<usize> {
    v.and_then(Value::as_array)
        .map(|a| {
            a.iter()
                .filter_map(Value::as_u64)
                .map(|n| n as usize)
                .collect()
        })
        .unwrap_or_default()
}

fn parse_lane(v: &Value) -> Option<ShownLane> {
    Some(ShownLane {
        template: v.get("template")?.as_str()?.to_string(),
        role: v.get("role")?.as_str()?.to_string(),
        amplicon: v.get("amplicon")?.as_u64()? as usize,
        fragments: lengths(v.get("fragments")),
    })
}

fn parse_digest(v: &Value) -> Option<ShownDigest> {
    Some(ShownDigest {
        enzymes: strings(v.get("enzymes")),
        alternatives: v
            .get("alternatives")
            .and_then(Value::as_array)
            .map(|a| a.iter().map(|x| strings(Some(x))).collect())
            .unwrap_or_default(),
        lanes: v
            .get("lanes")
            .and_then(Value::as_array)
            .map(|a| a.iter().filter_map(parse_lane).collect())
            .unwrap_or_default(),
        site_changed: v
            .get("site_changed")
            .and_then(Value::as_bool)
            .unwrap_or(false),
        notes: strings(v.get("notes")),
    })
}

fn parse_junction(v: &Value) -> Option<ShownJunction> {
    Some(ShownJunction {
        name: v.get("name")?.as_str()?.to_string(),
        spans: serde_json::from_value(v.get("spans")?.clone()).ok()?,
        pairs: v
            .get("pairs")
            .and_then(Value::as_array)
            .map(|a| a.iter().filter_map(parse_screen_pair).collect())
            .unwrap_or_default(),
        problem: v.get("problem").and_then(Value::as_str).map(str::to_string),
    })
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

/// 1-based inclusive end of a range.
fn end1(r: Range, len: usize) -> usize {
    if r.end == 0 { len } else { r.end }
}

/// The "Simulate PCR" row: pick two primers of the molecule, then show the product on the gel or
/// open it.
pub fn pcr_row(
    ui: &mut Ui,
    t: &Tokens,
    session: &Session,
    state: &mut DesignState,
) -> Option<DesignAction> {
    let doc = session.document()?;
    let primers: Vec<String> = doc
        .molecule
        .primers()
        .iter()
        .map(|p| p.name.clone())
        .collect();
    if primers.is_empty() {
        return None;
    }
    let mut action = None;
    ui.horizontal(|ui| {
        ui.label(RichText::new("Simulate PCR").strong());
        for (k, (id, value)) in [("pcr-f", &mut state.pcr.0), ("pcr-r", &mut state.pcr.1)]
            .into_iter()
            .enumerate()
        {
            if !primers.contains(value) {
                // Forward defaults to the first primer, reverse to the second.
                *value = primers
                    .get(k)
                    .or(primers.first())
                    .cloned()
                    .unwrap_or_default();
            }
            egui::ComboBox::from_id_salt(id)
                .selected_text(value.as_str())
                .show_ui(ui, |ui| {
                    for p in &primers {
                        ui.selectable_value(value, p.clone(), p);
                    }
                });
        }
        let (f, r) = state.pcr.clone();
        if ui.button("Show on gel").clicked() {
            action = Some(DesignAction::PcrGel(f.clone(), r.clone()));
        }
        if ui.button("Open product").clicked() {
            action = Some(DesignAction::PcrOpen(f, r));
        }
        ui.label(
            RichText::new("Either primer may prime on either strand.")
                .small()
                .color(t.text_muted),
        );
    });
    action
}

pub fn show(
    ui: &mut Ui,
    t: &Tokens,
    session: &Session,
    state: &mut DesignState,
) -> Option<DesignAction> {
    let mut action = None;
    let doc = session.document()?;
    let len = doc.molecule.len();
    let selection = doc.selection.filter(|s| !s.is_empty());
    ui.label(RichText::new("Design primers").strong());
    ui.horizontal_wrapped(|ui| {
        match selection {
            Some(r) => {
                ui.label(format!(
                    "Amplify {}..{} ({} bp)",
                    r.start + 1,
                    end1(r, len),
                    r.len_on(len)
                ));
            }
            None => {
                ui.label(
                    RichText::new("Select the region to amplify on the map or in the sequence.")
                        .color(t.text_muted),
                );
            }
        }
        ui.separator();
        ui.label("Tm");
        ui.add(
            egui::DragValue::new(&mut state.target_tm)
                .range(40.0..=80.0)
                .speed(0.5)
                .suffix(" \u{b0}C"),
        );
        ui.label("length");
        ui.add(egui::DragValue::new(&mut state.min_len).range(10..=60));
        ui.label("to");
        ui.add(egui::DragValue::new(&mut state.max_len).range(10..=60));
        ui.label("outside by up to");
        ui.add(
            egui::DragValue::new(&mut state.search)
                .range(0..=500)
                .suffix(" bp"),
        );
        let design = ui.add_enabled(selection.is_some(), egui::Button::new("Design"));
        if design.clicked()
            && let Some(r) = selection
        {
            action = Some(DesignAction::Design(state.params(r)));
        }
    });
    let Some((region, results)) = &state.results else {
        return action;
    };
    ui.add_space(t.spacing);
    let pairs = match results {
        Ok(p) if !p.is_empty() => p,
        Ok(_) => {
            ui.label(RichText::new("No primer pairs found.").color(t.text_muted));
            return action;
        }
        Err(e) => {
            ui.label(RichText::new(e).color(t.error));
            return action;
        }
    };
    ui.label(
        RichText::new(format!(
            "Best pairs for {}..{}, best first. Click a primer to select where it binds.",
            region.start + 1,
            end1(*region, len)
        ))
        .small()
        .color(t.text_muted),
    );
    egui::Grid::new("designed")
        .striped(true)
        .spacing(vec2(t.spacing * 2.0, t.spacing * 0.6))
        .show(ui, |ui| {
            for h in [
                "",
                "Forward (5' to 3')",
                "Tm",
                "GC",
                "Reverse (5' to 3')",
                "Tm",
                "GC",
                "Product",
                "",
            ] {
                ui.label(RichText::new(h).strong());
            }
            ui.end_row();
            for (i, p) in pairs.iter().enumerate() {
                let mut notes: Vec<String> = Vec::new();
                notes.extend(p.forward.warnings.iter().map(|w| format!("forward: {w}")));
                notes.extend(p.reverse.warnings.iter().map(|w| format!("reverse: {w}")));
                notes.extend(p.warnings.iter().cloned());
                let marker = if notes.is_empty() {
                    RichText::new(format!("{}", i + 1))
                } else {
                    RichText::new(format!("{} !", i + 1)).color(t.error)
                };
                let r = ui.label(marker);
                if !notes.is_empty() {
                    r.on_hover_text(notes.join("\n"));
                }
                for primer in [&p.forward, &p.reverse] {
                    let seq = ui.add(
                        egui::Label::new(RichText::new(&primer.residues).monospace())
                            .sense(Sense::click()),
                    );
                    let hover = format!(
                        "{} nt, binds {}..{}{}",
                        primer.residues.len(),
                        primer.range.start + 1,
                        end1(primer.range, len),
                        if primer.warnings.is_empty() {
                            String::new()
                        } else {
                            format!("\n{}", primer.warnings.join("\n"))
                        }
                    );
                    if seq.on_hover_text(hover).clicked() {
                        action = Some(DesignAction::Select(primer.range));
                    }
                    ui.label(format!("{:.1} \u{b0}C", primer.tm));
                    ui.label(format!("{:.0} %", primer.gc));
                }
                ui.label(format!("{} bp", p.product));
                if ui.button("Add pair").clicked() {
                    action = Some(DesignAction::Add([
                        (
                            format!("F{}", p.forward.range.start + 1),
                            p.forward.residues.clone(),
                        ),
                        (
                            format!("R{}", end1(p.reverse.range, len)),
                            p.reverse.residues.clone(),
                        ),
                    ]));
                }
                ui.end_row();
            }
        });
    action
}

/// The screening block: a PCR across the stretch that changed, checked against the construct
/// before the edit and against anything that must not give a band.
pub fn show_screen(
    ui: &mut Ui,
    t: &Tokens,
    session: &Session,
    state: &mut DesignState,
) -> Option<DesignAction> {
    let mut action = None;
    let doc = session.document()?;
    let len = doc.molecule.len();
    let here = session.active_document_id();
    let selection = doc.selection.filter(|s| !s.is_empty());
    // Every other open tab can stand in for the parent or the donor.
    let others: Vec<(u64, String)> = session
        .documents()
        .iter()
        .filter(|d| Some(d.id) != here)
        .map(|d| (d.id, d.name.clone()))
        .collect();
    ui.label(RichText::new("Screen clones").strong());
    ui.horizontal_wrapped(|ui| {
        match selection {
            Some(r) => {
                ui.label(format!(
                    "Across {}..{} ({} bp changed)",
                    r.start + 1,
                    end1(r, len),
                    r.len_on(len)
                ));
            }
            None => {
                ui.label(
                    RichText::new("Select the stretch that changed, on the map or in the sequence.")
                        .color(t.text_muted),
                );
            }
        }
        ui.separator();
        ui.label("clear by");
        ui.add(
            egui::DragValue::new(&mut state.screen_flank)
                .range(0..=snappiesnap_engine::bio::screen::MAX_FLANK)
                .suffix(" bp"),
        )
        .on_hover_text("Bases either side of the change that no primer may touch, so the band can be sequenced across it");
        ui.label("band");
        ui.add(egui::DragValue::new(&mut state.screen_min).range(50..=20_000));
        ui.label("to");
        ui.add(egui::DragValue::new(&mut state.screen_max).range(50..=20_000));
    });
    if others.is_empty() {
        ui.label(
            RichText::new(
                "Open the construct before the edit, and the donor, in other tabs: the pair is \
                 run against each of them, which is what makes the band mean something.",
            )
            .small()
            .color(t.text_muted),
        );
    } else {
        ui.horizontal_wrapped(|ui| {
            ui.label("Before the edit");
            let chosen = state
                .screen_unedited
                .and_then(|id| others.iter().find(|(x, _)| *x == id))
                .map(|(_, n)| n.clone())
                .unwrap_or_else(|| "none".to_string());
            egui::ComboBox::from_id_salt("screen-unedited")
                .selected_text(chosen)
                .show_ui(ui, |ui| {
                    ui.selectable_value(&mut state.screen_unedited, None, "none");
                    for (id, name) in &others {
                        ui.selectable_value(&mut state.screen_unedited, Some(*id), name);
                    }
                })
                .response
                .on_hover_text("A clone that didn't take gives this template's band");
            ui.separator();
            ui.label("Must give no band");
            for (id, name) in &others {
                let mut on = state.screen_against.contains(id);
                if ui
                    .checkbox(&mut on, name)
                    .on_hover_text(
                        "The donor, the empty vector: if the pair amplifies it, a colony \
                         carrying only that gives the same band",
                    )
                    .changed()
                {
                    if on {
                        state.screen_against.insert(*id);
                    } else {
                        state.screen_against.remove(id);
                    }
                }
            }
        });
    }
    ui.horizontal_wrapped(|ui| {
        let r = ui
            .add_enabled(selection.is_some(), egui::Button::new("Design the screen"))
            .on_disabled_hover_text("Select the stretch that changed first");
        if r.clicked()
            && let Some(sel) = selection
        {
            action = Some(DesignAction::Screen(state.screen_params(sel)));
        }
        if state.screen_unedited.is_none() && state.screen_against.is_empty() {
            ui.label(
                RichText::new("Nothing to check against: the band would prove nothing.")
                    .small()
                    .color(t.warning),
            );
        }
    });

    let Some((region, result)) = &state.screen_results else {
        return action;
    };
    let screen = match result {
        Ok(s) => s,
        Err(e) => {
            ui.label(RichText::new(e).color(t.error));
            return action;
        }
    };
    ui.add_space(t.spacing);
    ui.label(
        RichText::new(format!(
            "For the change at {}..{}.",
            region.start + 1,
            end1(*region, len)
        ))
        .small()
        .color(t.text_muted),
    );
    for j in &screen.junctions {
        ui.add_space(t.spacing * 0.5);
        ui.label(RichText::new(&j.name).strong());
        if let Some(problem) = &j.problem {
            ui.label(RichText::new(problem).small().color(t.warning));
        }
        if j.pairs.is_empty() {
            continue;
        }
        let templates: Vec<String> = j
            .pairs
            .first()
            .map(|p| p.bands.iter().map(|b| b.template.clone()).collect())
            .unwrap_or_default();
        egui::Grid::new(format!("screen-{}", j.name))
            .striped(true)
            .spacing(vec2(t.spacing * 2.0, t.spacing * 0.6))
            .show(ui, |ui| {
                ui.label(RichText::new("").strong());
                for h in ["Forward (5' to 3')", "Reverse (5' to 3')", "This clone"] {
                    ui.label(RichText::new(h).strong());
                }
                for name in &templates {
                    ui.label(RichText::new(name).strong());
                }
                ui.label(RichText::new("").strong());
                ui.end_row();
                for (i, p) in j.pairs.iter().enumerate() {
                    let marker = match p.distinguishes {
                        true => RichText::new(format!("{}", i + 1)),
                        false => RichText::new(format!("{} !", i + 1)).color(t.warning),
                    };
                    let r = ui.label(marker);
                    if !p.warnings.is_empty() {
                        r.on_hover_text(p.warnings.join("\n"));
                    }
                    for primer in [&p.forward, &p.reverse] {
                        let seq = ui.add(
                            egui::Label::new(RichText::new(&primer.residues).monospace().small())
                                .sense(Sense::click()),
                        );
                        if seq
                            .on_hover_text(format!(
                                "{} nt, {:.1} \u{b0}C, binds {}..{}",
                                primer.residues.len(),
                                primer.tm,
                                primer.range.start + 1,
                                end1(primer.range, len)
                            ))
                            .clicked()
                        {
                            action = Some(DesignAction::Select(primer.range));
                        }
                    }
                    let mine = match p.product {
                        Some(n) => format!("{n} bp"),
                        None => "-".to_string(),
                    };
                    ui.label(RichText::new(mine).small()).on_hover_text(format!(
                        "clear of the change by {} and {} bases",
                        p.margin.0, p.margin.1
                    ));
                    for name in &templates {
                        let band = p.bands.iter().find(|b| &b.template == name);
                        let (text, bad) = match band.map(|b| (b.lengths.as_slice(), &b.role)) {
                            Some(([], role)) => ("no band".to_string(), role == "unedited"),
                            Some((l, role)) => (
                                l.iter()
                                    .map(|n| format!("{n} bp"))
                                    .collect::<Vec<_>>()
                                    .join(", "),
                                role == "must_not_amplify",
                            ),
                            None => ("-".to_string(), false),
                        };
                        ui.label(RichText::new(text).small().color(if bad {
                            t.warning
                        } else {
                            t.text_muted
                        }));
                    }
                    if ui
                        .small_button("Cut the band")
                        .on_hover_text(
                            "Find an enzyme whose digest of this band tells the clones apart: \
                             the read-out when both bands are the same size",
                        )
                        .clicked()
                    {
                        action = Some(DesignAction::Digest(
                            state.digest_params(&p.forward.residues, &p.reverse.residues),
                        ));
                    }
                    if ui.small_button("Add pair").clicked() {
                        action = Some(DesignAction::Add([
                            (
                                format!("screenF{}", p.forward.range.start + 1),
                                p.forward.residues.clone(),
                            ),
                            (
                                format!("screenR{}", end1(p.reverse.range, len)),
                                p.reverse.residues.clone(),
                            ),
                        ]));
                    }
                    ui.end_row();
                }
            });
    }
    for n in &screen.notes {
        // These lines are long; wrap them so a narrow Primers tab doesn't cut them off.
        ui.add(egui::Label::new(RichText::new(n).small().color(t.text_muted)).wrap());
    }
    show_digest(ui, t, state);
    action
}

/// The digest of one screening band, under the screen that designed it.
fn show_digest(ui: &mut Ui, t: &Tokens, state: &DesignState) {
    let Some((key, result)) = &state.digest_results else {
        return;
    };
    ui.add_space(t.spacing);
    ui.label(RichText::new("Cutting the band").strong());
    let digest = match result {
        Ok(d) => d,
        Err(e) => {
            ui.label(RichText::new(e).color(t.error));
            return;
        }
    };
    ui.label(
        RichText::new(format!("Of the band from {key}."))
            .small()
            .color(t.text_muted),
    );
    if digest.suggestions.is_empty() {
        ui.add(
            egui::Label::new(
                RichText::new(
                    "No enzyme cuts this band into lanes that run apart. Sequencing across the \
                     change is the read-out then.",
                )
                .small()
                .color(t.warning),
            )
            .wrap(),
        );
    }
    let templates: Vec<String> = digest
        .suggestions
        .first()
        .map(|d| d.lanes.iter().map(|l| l.template.clone()).collect())
        .unwrap_or_default();
    if !digest.suggestions.is_empty() {
        egui::Grid::new("screen-digest")
            .striped(true)
            .spacing(vec2(t.spacing * 2.0, t.spacing * 0.6))
            .show(ui, |ui| {
                ui.label(RichText::new("Enzyme").strong());
                for name in &templates {
                    ui.label(RichText::new(name).strong());
                }
                ui.label(RichText::new("Reads").strong());
                ui.end_row();
                for d in &digest.suggestions {
                    let r = ui.label(RichText::new(d.enzymes.join(" + ")).monospace().small());
                    let also: Vec<String> = d
                        .alternatives
                        .iter()
                        .filter(|a| !a.is_empty())
                        .map(|a| a.join(", "))
                        .collect();
                    if !also.is_empty() {
                        r.on_hover_text(format!("Cuts the same way: {}", also.join("; ")));
                    }
                    for name in &templates {
                        let lane = d.lanes.iter().find(|l| &l.template == name);
                        let text = lane.map_or_else(
                            || "-".to_string(),
                            |l| {
                                l.fragments
                                    .iter()
                                    .map(|n| format!("{n}"))
                                    .collect::<Vec<_>>()
                                    .join(" + ")
                                    + " bp"
                            },
                        );
                        ui.label(RichText::new(text).small().color(t.text_muted));
                    }
                    // A changed site is the read-out to trust: it holds whatever the band's
                    // length, so it is named rather than left to be worked out from the lanes.
                    let (text, colour) = match d.site_changed {
                        true => ("a site the edit changed", t.text),
                        false => ("band lengths only", t.text_muted),
                    };
                    let r = ui.label(RichText::new(text).small().color(colour));
                    if !d.notes.is_empty() {
                        r.on_hover_text(d.notes.join("\n"));
                    }
                    ui.end_row();
                }
            });
    }
    for n in &digest.notes {
        ui.add(egui::Label::new(RichText::new(n).small().color(t.text_muted)).wrap());
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_command_answers() {
        let mut s = DesignState::default();
        let answer = json!({"pairs": [{
            "forward": {"residues": "ACGT", "range": {"start": 1, "end": 5}, "tm": 60.1, "gc_percent": 50.0, "warnings": []},
            "reverse": {"residues": "TTGG", "range": {"start": 9, "end": 13}, "tm": 59.0, "gc_percent": 50.0, "warnings": ["x"]},
            "product": 12, "penalty": 1.0, "warnings": []
        }, {"broken": true}]});
        s.set_results(Range::new(1, 13), Ok(answer));
        let (_, r) = s.results.as_ref().unwrap();
        let pairs = r.as_ref().unwrap();
        assert_eq!(pairs.len(), 1);
        assert_eq!(pairs[0].reverse.warnings, vec!["x".to_string()]);
        assert_eq!(s.params(Range::new(1, 13))["max_len"], 30);
    }

    /// The screening panel with real results draws, and the answer parses.
    /// Set `SNAPPIESNAP_SCREEN_PNG=/path.png` to look.
    #[test]
    fn the_screening_panel_draws() {
        use snappiesnap_engine::Document;
        use snappiesnap_engine::doc::{Alphabet, Molecule, Seq, Topology};
        let mut x: u32 = 42;
        let mut bases = |n: usize| -> String {
            (0..n)
                .map(|_| {
                    x = x.wrapping_mul(1_103_515_245).wrapping_add(12345);
                    b"ACGT"[((x >> 16) % 4) as usize] as char
                })
                .collect()
        };
        let parent = bases(600);
        let cassette = bases(200);
        let backbone = bases(100);
        let product = format!("{}{cassette}{}", &parent[..300], &parent[300..]);
        let donor = format!(
            "{}{cassette}{}{backbone}",
            &parent[200..300],
            &parent[300..400]
        );
        let mol = |name: &str, s: &str| {
            Document::new(
                Molecule::new(
                    name,
                    Seq::new(Alphabet::Dna, s).unwrap(),
                    Topology::Circular,
                )
                .unwrap(),
            )
        };
        let mut session = Session::new();
        session.open_document(mol("parent", &parent));
        session.open_document(mol("donor", &donor));
        session.open_document(mol("knock-in", &product));
        let ids: Vec<u64> = session.documents().iter().map(|d| d.id).collect();
        let region = Range::new(300, 500);
        session
            .execute("select", json!({ "range": region }))
            .unwrap();
        let mut state = DesignState {
            screen_unedited: ids.first().copied(),
            screen_against: ids.get(1).copied().into_iter().collect(),
            screen_min: 150,
            screen_max: 700,
            ..DesignState::default()
        };
        let answer = session
            .execute("screening_primers", state.screen_params(region))
            .map_err(|e| e.message);
        state.set_screen(region, answer);
        let Some((_, Ok(screen))) = &state.screen_results else {
            panic!("{:?}", state.screen_results)
        };
        let j = screen.junctions.first().expect("a junction");
        let p = j.pairs.first().unwrap_or_else(|| panic!("{:?}", j.problem));
        assert!(p.distinguishes, "{:?}", p.warnings);
        assert_eq!(p.bands.len(), 2, "the parent and the donor were both run");
        // The read-out: a band here, a shorter one from the parent, nothing from the donor.
        let parent_band = p.bands.iter().find(|b| b.template == "parent").unwrap();
        let donor_band = p.bands.iter().find(|b| b.template == "donor").unwrap();
        assert_eq!(parent_band.lengths.len(), 1);
        assert_eq!(p.product, Some(parent_band.lengths[0] + 200));
        assert!(donor_band.lengths.is_empty());
        let (forward, reverse) = (p.forward.residues.clone(), p.reverse.residues.clone());

        // Cut that band: here the lengths already differ, so what the digest adds is a pattern
        // to check the clone against rather than a changed site.
        let mut params = state.digest_params(&forward, &reverse);
        params["enzymes"] = json!([
            "EcoRI", "BamHI", "HindIII", "PstI", "XhoI", "AluI", "HaeIII"
        ]);
        let answer = session
            .execute("screening_digest", params)
            .map_err(|e| e.message);
        state.set_digest(forward, answer);
        let Some((_, Ok(digest))) = &state.digest_results else {
            panic!("{:?}", state.digest_results)
        };
        for d in &digest.suggestions {
            assert_eq!(
                d.lanes.len(),
                2,
                "the donor gives no band, so it has no lane"
            );
            for l in &d.lanes {
                // Every lane's fragments add up to the band they came from.
                assert_eq!(l.fragments.iter().sum::<usize>(), l.amplicon);
            }
        }

        let t = Tokens::light();
        let image = crate::offscreen::render(
            820,
            760,
            1.0,
            |ctx| t.apply(ctx),
            |ui| {
                egui::Frame::new().fill(t.panel).show(ui, |ui| {
                    show_screen(ui, &t, &session, &mut state);
                });
            },
        )
        .unwrap();
        if let Ok(path) = std::env::var("SNAPPIESNAP_SCREEN_PNG") {
            crate::offscreen::write_png(&path, &image).unwrap();
        }
    }

    /// A broken row is dropped rather than losing the whole answer, and an error is kept.
    #[test]
    fn the_screen_answer_parses() {
        let mut s = DesignState::default();
        s.set_screen(
            Range::new(10, 20),
            Ok(json!({
                "region": {"start": 10, "end": 20},
                "notes": ["a note"],
                "junctions": [{
                    "name": "the edit", "spans": {"start": 0, "end": 30}, "problem": null,
                    "pairs": [{
                        "forward": {"residues": "ACGTACGTACGTACGTAC", "range": {"start": 0, "end": 18},
                                    "tm": 60.0, "gc_percent": 50.0, "warnings": []},
                        "reverse": {"residues": "TTGGTTGGTTGGTTGGTT", "range": {"start": 40, "end": 58},
                                    "tm": 59.0, "gc_percent": 50.0, "warnings": []},
                        "product": 58, "bands_here": 1, "margin": [10, 20],
                        "distinguishes": true, "penalty": 1.0, "warnings": [],
                        "bands": [{"template": "parent", "role": "unedited", "lengths": [48]}]
                    }, {"broken": true}]
                }]
            })),
        );
        let Some((_, Ok(screen))) = &s.screen_results else {
            panic!()
        };
        assert_eq!(screen.notes, vec!["a note".to_string()]);
        let j = screen.junctions.first().unwrap();
        assert_eq!(j.pairs.len(), 1, "the broken row is dropped, not fatal");
        assert_eq!(j.pairs[0].margin, (10, 20));
        assert_eq!(j.pairs[0].bands[0].lengths, vec![48]);
        // Params carry the templates and the margin.
        s.screen_unedited = Some(7);
        s.screen_against.insert(9);
        let p = s.screen_params(Range::new(1, 5));
        assert_eq!(p["unedited"], 7);
        assert_eq!(p["must_not_amplify"], json!([9]));
        assert_eq!(p["flank"], 40);
        s.set_screen(Range::new(1, 5), Err("no".to_string()));
        assert!(s.screen_results.as_ref().unwrap().1.is_err());
    }

    /// The panel with real results draws. Set `SNAPPIESNAP_DESIGN_PNG=/path.png` to look.
    #[test]
    fn panel_with_results_draws() {
        use snappiesnap_engine::Document;
        use snappiesnap_engine::doc::{Alphabet, Molecule, Seq, Topology};
        let mut x: u32 = 99;
        let seq: String = (0..600)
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
        let region = Range::new(100, 500);
        session
            .execute("select", json!({ "range": region }))
            .unwrap();
        let mut state = DesignState {
            search: 30,
            ..DesignState::default()
        };
        let answer = session
            .execute("design_primers", state.params(region))
            .map_err(|e| e.message);
        state.set_results(region, answer);
        assert!(matches!(&state.results, Some((_, Ok(p))) if !p.is_empty()));
        let t = Tokens::light();
        let image = crate::offscreen::render(
            1100,
            300,
            1.0,
            |ctx| t.apply(ctx),
            |ui| {
                egui::Frame::new().fill(t.panel).show(ui, |ui| {
                    show(ui, &t, &session, &mut state);
                });
            },
        )
        .unwrap();
        if let Ok(path) = std::env::var("SNAPPIESNAP_DESIGN_PNG") {
            crate::offscreen::write_png(&path, &image).unwrap();
        }
    }
}
