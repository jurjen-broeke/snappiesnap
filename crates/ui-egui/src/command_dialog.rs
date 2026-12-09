//! A dialog for any command, built from its parameter schema.
//!
//! Menus must not be a second, poorer way of doing things. Most commands with a menu entry have
//! a panel of their own, but a good many take a parameter or two and nothing else — insert these
//! residues, set the origin here, rename this. Rather than hand-write a window for each, this
//! reads the command's JSON Schema (generated from the Rust parameter type, so it cannot drift
//! from what the command accepts) and lays out a field per parameter, with the parameter's own
//! doc comment beside it.
//!
//! That keeps the promise in AGENTS.md from both sides: **programmatic calls never open
//! dialogs** — `engine.execute` runs a command's JSON form with defaults, and nothing here is in
//! that path — while **menu invocation does**, so a person is asked for what the command needs
//! instead of having it guessed for them.
//!
//! What a schema shape becomes:
//!
//! | Schema | Field |
//! |---|---|
//! | `"type": "string"` | a line of text |
//! | `"type": "integer"` / `"number"` | a number, with the schema's own minimum |
//! | `"type": "boolean"` | a checkbox, or yes/no/default where it is optional |
//! | an `enum` (directly or through `$ref`) | a chooser of its values |
//! | `"type": "array"` of strings | a line of text, split on commas |
//! | anything else (an object, a nested range) | a line of JSON, with the shape shown |
//!
//! `["string", "null"]` and `anyOf: [T, null]` are how an `Option<T>` arrives; both mean the
//! parameter may be left out, and a field left empty is left out rather than sent as an empty
//! value. A parameter with a `default` is filled in with it, so the dialog opens showing what
//! the command would do anyway.

use eframe::egui::{self, RichText, Ui};
use serde_json::{Map, Value, json};

use crate::theme::Tokens;

/// Most fields shown for one command: a schema with more than this is not a dialog.
const MAX_FIELDS: usize = 24;

/// What kind of widget one parameter gets.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Kind {
    Text,
    /// A whole number, with the schema's minimum where it has one.
    Integer {
        min: Option<i64>,
    },
    Number,
    Bool,
    /// One of these values.
    Choice(Vec<String>),
    /// A list of plain values, written separated by commas.
    List,
    /// Anything the dialog has no widget for: typed as JSON, with the shape to hand.
    Json {
        shape: String,
    },
}

/// One parameter of a command, as the dialog holds it.
#[derive(Debug, Clone, PartialEq)]
pub struct Field {
    pub name: String,
    /// The parameter's own doc comment, shown under the field.
    pub description: String,
    pub kind: Kind,
    pub required: bool,
    /// What the command does without it, where the schema says.
    pub default: Option<Value>,
    /// The text typed so far (every kind but `Bool` uses this).
    pub text: String,
    /// For a boolean: `None` is "leave it out and let the command decide".
    pub flag: Option<bool>,
}

impl Field {
    /// Whether this field is going to be sent.
    fn filled(&self) -> bool {
        match self.kind {
            Kind::Bool => self.flag.is_some(),
            _ => !self.text.trim().is_empty(),
        }
    }
}

/// A command's dialog: what it is for, and the fields it asks for.
#[derive(Debug, Clone, PartialEq)]
pub struct CommandDialog {
    pub id: String,
    pub label: String,
    pub description: String,
    pub fields: Vec<Field>,
    /// What the command said when it was last run from here.
    pub error: Option<String>,
    /// Set when the schema holds more than this dialog shows, so the user is told rather than
    /// quietly given a partial form.
    pub truncated: bool,
}

/// Follow a `#/$defs/Name` reference inside the same schema.
fn resolve<'a>(root: &'a Value, schema: &'a Value) -> &'a Value {
    let Some(reference) = schema.get("$ref").and_then(Value::as_str) else {
        return schema;
    };
    let Some(name) = reference.strip_prefix("#/$defs/") else {
        return schema;
    };
    root.get("$defs")
        .and_then(|d| d.get(name))
        .unwrap_or(schema)
}

/// The types a schema node allows, with `null` noted separately: `null` is how an optional
/// parameter is written.
fn types(schema: &Value) -> (Vec<String>, bool) {
    let mut found = Vec::new();
    let mut nullable = false;
    match schema.get("type") {
        Some(Value::String(s)) => found.push(s.clone()),
        Some(Value::Array(a)) => {
            for t in a.iter().filter_map(Value::as_str) {
                if t == "null" {
                    nullable = true;
                } else {
                    found.push(t.to_string());
                }
            }
        }
        _ => {}
    }
    (found, nullable)
}

/// The values of an enum, where this node is one.
fn choices(schema: &Value) -> Option<Vec<String>> {
    let values = schema.get("enum")?.as_array()?;
    let out: Vec<String> = values
        .iter()
        .map(|v| match v {
            // A string value is the value itself; anything else (a number, a bool) is shown
            // as it is written in the schema, which is what the command will parse back.
            Value::String(s) => s.clone(),
            other => other.to_string(),
        })
        .collect();
    (!out.is_empty()).then_some(out)
}

/// One parameter's widget and whether it may be left out, from its schema node.
fn kind_of(root: &Value, schema: &Value) -> (Kind, bool) {
    // `anyOf: [T, null]` is an Option<T>; so is `type: [T, "null"]`.
    let mut nullable = false;
    let mut node = schema;
    let branches = schema
        .get("anyOf")
        .or_else(|| schema.get("oneOf"))
        .and_then(Value::as_array);
    if let Some(branches) = branches {
        let mut real = None;
        for b in branches {
            let (ts, _) = types(b);
            if ts.iter().any(|t| t == "null") {
                nullable = true;
                continue;
            }
            if b.get("type").and_then(Value::as_str) == Some("null") {
                nullable = true;
                continue;
            }
            if real.is_none() {
                real = Some(b);
            }
        }
        if let Some(b) = real {
            node = b;
        }
    }
    let node = resolve(root, node);
    if let Some(values) = choices(node) {
        return (Kind::Choice(values), nullable);
    }
    let (ts, null) = types(node);
    let nullable = nullable || null;
    let first = ts.first().map(String::as_str).unwrap_or("");
    let kind = match first {
        "string" => Kind::Text,
        "integer" => Kind::Integer {
            min: node.get("minimum").and_then(Value::as_i64),
        },
        "number" => Kind::Number,
        "boolean" => Kind::Bool,
        "array" => {
            // A list of plain values is typed with commas; a list of objects is JSON.
            let items = node.get("items").map(|i| resolve(root, i));
            let simple = items.is_some_and(|i| {
                let (ts, _) = types(i);
                ts.iter()
                    .any(|t| t == "string" || t == "integer" || t == "number")
            });
            if simple {
                Kind::List
            } else {
                Kind::Json {
                    shape: shape_of(items.unwrap_or(&Value::Null)),
                }
            }
        }
        _ => Kind::Json {
            shape: shape_of(node),
        },
    };
    (kind, nullable)
}

/// A one-line sketch of a shape the dialog has no widget for, so a user can type it: the names
/// of its properties, or its type.
fn shape_of(schema: &Value) -> String {
    if let Some(props) = schema.get("properties").and_then(Value::as_object) {
        let names: Vec<String> = props
            .iter()
            .map(|(k, v)| {
                let (ts, _) = types(v);
                match ts.first() {
                    Some(t) => format!("\"{k}\": {t}"),
                    None => format!("\"{k}\": …"),
                }
            })
            .collect();
        return format!("{{{}}}", names.join(", "));
    }
    let (ts, _) = types(schema);
    match ts.first() {
        Some(t) => t.clone(),
        None => "JSON".to_string(),
    }
}

/// The text a field starts with: the schema's default, written as it would be typed.
fn default_text(kind: &Kind, default: Option<&Value>) -> (String, Option<bool>) {
    let Some(value) = default else {
        return (String::new(), None);
    };
    match (kind, value) {
        (Kind::Bool, Value::Bool(b)) => (String::new(), Some(*b)),
        (Kind::List, Value::Array(a)) => (
            a.iter()
                .map(|v| match v {
                    Value::String(s) => s.clone(),
                    other => other.to_string(),
                })
                .collect::<Vec<_>>()
                .join(", "),
            None,
        ),
        (_, Value::String(s)) => (s.clone(), None),
        (_, Value::Null) => (String::new(), None),
        (Kind::Json { .. }, other) => (other.to_string(), None),
        (_, other) => (other.to_string(), None),
    }
}

impl CommandDialog {
    /// Build the dialog for one command from its schema. `None` when the command takes no
    /// parameters at all, which needs no dialog.
    pub fn new(id: &str, label: &str, description: &str, schema: &Value) -> Option<CommandDialog> {
        let props = schema.get("properties").and_then(Value::as_object);
        let required: Vec<String> = schema
            .get("required")
            .and_then(Value::as_array)
            .map(|a| {
                a.iter()
                    .filter_map(|v| v.as_str().map(str::to_string))
                    .collect()
            })
            .unwrap_or_default();
        let props = props?;
        if props.is_empty() {
            return None;
        }
        let mut fields = Vec::new();
        let mut truncated = false;
        for (name, node) in props {
            if fields.len() >= MAX_FIELDS {
                truncated = true;
                break;
            }
            let (kind, _nullable) = kind_of(schema, node);
            let default = node.get("default").cloned();
            let (text, flag) = default_text(&kind, default.as_ref());
            fields.push(Field {
                name: name.clone(),
                description: node
                    .get("description")
                    .and_then(Value::as_str)
                    .unwrap_or_default()
                    .to_string(),
                kind,
                required: required.iter().any(|r| r == name),
                default,
                text,
                flag,
            });
        }
        // Required parameters first, then the rest in schema order: a user fills in what the
        // command cannot do without and stops.
        fields.sort_by_key(|f| !f.required);
        Some(CommandDialog {
            id: id.to_string(),
            label: label.to_string(),
            description: description.to_string(),
            fields,
            error: None,
            truncated,
        })
    }

    /// Whether every required parameter has something in it.
    pub fn ready(&self) -> bool {
        self.fields.iter().all(|f| !f.required || f.filled())
    }

    /// The params to run with, or the first field that cannot be read with why.
    ///
    /// A field left empty is left out, so the command applies its own default rather than being
    /// handed an empty string; this is the one place where "nothing typed" must not become
    /// "a value of nothing".
    pub fn params(&self) -> Result<Value, String> {
        let mut out = Map::new();
        for f in &self.fields {
            let text = f.text.trim();
            match &f.kind {
                Kind::Bool => {
                    if let Some(b) = f.flag {
                        out.insert(f.name.clone(), Value::Bool(b));
                    }
                }
                _ if text.is_empty() => {
                    if f.required {
                        return Err(format!("{} is needed", f.name));
                    }
                }
                Kind::Text | Kind::Choice(_) => {
                    out.insert(f.name.clone(), Value::String(text.to_string()));
                }
                Kind::Integer { min } => {
                    let n: i64 = text
                        .parse()
                        .map_err(|_| format!("{}: {text:?} is not a whole number", f.name))?;
                    if let Some(min) = min
                        && n < *min
                    {
                        return Err(format!("{}: must be {min} or more", f.name));
                    }
                    out.insert(f.name.clone(), json!(n));
                }
                Kind::Number => {
                    let n: f64 = text
                        .parse()
                        .map_err(|_| format!("{}: {text:?} is not a number", f.name))?;
                    if !n.is_finite() {
                        return Err(format!("{}: {text:?} is not a number", f.name));
                    }
                    out.insert(f.name.clone(), json!(n));
                }
                Kind::List => {
                    let items: Vec<Value> = text
                        .split(',')
                        .map(str::trim)
                        .filter(|s| !s.is_empty())
                        .map(|s| Value::String(s.to_string()))
                        .collect();
                    out.insert(f.name.clone(), Value::Array(items));
                }
                Kind::Json { .. } => {
                    let v: Value =
                        serde_json::from_str(text).map_err(|e| format!("{}: {e}", f.name))?;
                    out.insert(f.name.clone(), v);
                }
            }
        }
        Ok(Value::Object(out))
    }
}

/// What the dialog is asking the app to do.
#[derive(Debug, Clone, PartialEq)]
pub enum DialogAction {
    /// Run the command with these params.
    Run(String, Value),
    /// Close without running anything.
    Cancel,
}

/// Show the dialog. Returns what the user asked for, if anything.
pub fn window(ctx: &egui::Context, t: &Tokens, dialog: &mut CommandDialog) -> Option<DialogAction> {
    let mut action = None;
    let mut open = true;
    egui::Window::new(dialog.label.trim_end_matches(['\u{2026}', '.']).to_string())
        .open(&mut open)
        .pivot(egui::Align2::CENTER_TOP)
        .default_pos(ctx.content_rect().center_top() + egui::vec2(0.0, 100.0))
        .collapsible(false)
        .default_width(460.0)
        .show(ctx, |ui| {
            ui.label(
                RichText::new(crate::menu::description_line(&dialog.description))
                    .small()
                    .color(t.text_muted),
            );
            ui.add_space(6.0);
            for field in &mut dialog.fields {
                show_field(ui, t, field);
                ui.add_space(6.0);
            }
            if dialog.truncated {
                ui.label(
                    RichText::new(format!(
                        "This command has more parameters than a dialog shows; the rest keep \
                         their defaults. Run it with `{}` over MCP or the control channel to \
                         set them.",
                        dialog.id
                    ))
                    .small()
                    .color(t.text_muted),
                );
            }
            if let Some(e) = &dialog.error {
                ui.add_space(2.0);
                ui.label(RichText::new(e).color(t.error));
            }
            ui.add_space(4.0);
            ui.horizontal(|ui| {
                let ready = dialog.ready();
                if ui
                    .add_enabled(ready, egui::Button::new("Run"))
                    .on_disabled_hover_text("Fill in what the command needs first")
                    .clicked()
                {
                    match dialog.params() {
                        Ok(params) => action = Some(DialogAction::Run(dialog.id.clone(), params)),
                        Err(e) => dialog.error = Some(e),
                    }
                }
                if ui.button("Cancel").clicked() {
                    action = Some(DialogAction::Cancel);
                }
                ui.label(
                    RichText::new(format!("command: {}", dialog.id))
                        .small()
                        .color(t.text_muted),
                );
            });
        });
    if !open && action.is_none() {
        action = Some(DialogAction::Cancel);
    }
    action
}

fn show_field(ui: &mut Ui, t: &Tokens, field: &mut Field) {
    let title = format!(
        "{}{}",
        field.name.replace('_', " "),
        if field.required { " *" } else { "" }
    );
    ui.label(RichText::new(title).strong());
    match &field.kind {
        Kind::Bool => {
            // Three states, because an optional boolean has a default inside the command and
            // "not set" is not the same as "off".
            ui.horizontal(|ui| {
                if field.required {
                    let mut on = field.flag.unwrap_or(false);
                    if ui.checkbox(&mut on, "yes").changed() {
                        field.flag = Some(on);
                    }
                } else {
                    for (label, value) in
                        [("default", None), ("yes", Some(true)), ("no", Some(false))]
                    {
                        ui.selectable_value(&mut field.flag, value, label);
                    }
                }
            });
        }
        Kind::Choice(values) => {
            let current = match field.text.trim() {
                "" => "(default)".to_string(),
                other => other.to_string(),
            };
            egui::ComboBox::from_id_salt(("param", field.name.clone()))
                .selected_text(current)
                .show_ui(ui, |ui| {
                    if !field.required {
                        ui.selectable_value(&mut field.text, String::new(), "(default)");
                    }
                    for v in values {
                        ui.selectable_value(&mut field.text, v.clone(), v);
                    }
                });
        }
        Kind::Integer { .. } | Kind::Number => {
            ui.add(
                egui::TextEdit::singleline(&mut field.text)
                    .hint_text(match &field.default {
                        Some(d) => d.to_string(),
                        None => "a number".to_string(),
                    })
                    .desired_width(140.0),
            );
        }
        Kind::List => {
            ui.add(
                egui::TextEdit::singleline(&mut field.text)
                    .hint_text("separated by commas")
                    .desired_width(f32::INFINITY),
            );
        }
        Kind::Json { shape } => {
            ui.add(
                egui::TextEdit::singleline(&mut field.text)
                    .hint_text(shape.clone())
                    .desired_width(f32::INFINITY),
            )
            .on_hover_text(format!("as JSON: {shape}"));
        }
        Kind::Text => {
            ui.add(
                egui::TextEdit::singleline(&mut field.text)
                    .hint_text(match &field.default {
                        Some(Value::String(s)) if !s.is_empty() => s.clone(),
                        _ => String::new(),
                    })
                    .desired_width(f32::INFINITY),
            );
        }
    }
    if !field.description.is_empty() {
        ui.label(
            RichText::new(&field.description)
                .small()
                .color(t.text_muted),
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use snappiesnap_engine::Session;

    /// The dialog for a registered command, as the menu builds it.
    fn dialog(id: &str) -> CommandDialog {
        let session = Session::new();
        let c = session
            .registry()
            .get(id)
            .unwrap_or_else(|| panic!("{id} is registered"));
        CommandDialog::new(c.id, c.label, c.description, c.params_schema())
            .unwrap_or_else(|| panic!("{id} has parameters"))
    }

    fn field<'a>(d: &'a CommandDialog, name: &str) -> &'a Field {
        d.fields
            .iter()
            .find(|f| f.name == name)
            .unwrap_or_else(|| panic!("no {name} field in {:?}", d.fields))
    }

    #[test]
    fn a_command_with_no_parameters_needs_no_dialog() {
        let session = Session::new();
        let c = session.registry().get("undo").expect("undo is registered");
        assert!(
            CommandDialog::new(c.id, c.label, c.description, c.params_schema()).is_none(),
            "undo takes nothing, so there is nothing to ask"
        );
    }

    #[test]
    fn required_text_and_numbers_come_from_the_real_schema() {
        let d = dialog("insert");
        assert!(d.fields.iter().all(|f| f.required), "{:?}", d.fields);
        assert_eq!(field(&d, "residues").kind, Kind::Text);
        assert_eq!(field(&d, "at").kind, Kind::Integer { min: Some(0) });
        // Nothing typed yet, so it can't be run.
        assert!(!d.ready());
        assert!(d.params().is_err());
    }

    #[test]
    fn filling_the_fields_in_gives_the_params_the_command_expects() {
        let mut d = dialog("insert");
        for f in &mut d.fields {
            f.text = match f.name.as_str() {
                "residues" => "ACGT".to_string(),
                "at" => "10".to_string(),
                _ => String::new(),
            };
        }
        assert!(d.ready());
        assert_eq!(
            d.params().expect("params"),
            json!({"residues": "ACGT", "at": 10})
        );
        // And the command accepts them, which is the whole point of building the form from its
        // own schema.
        let mut s = Session::new();
        s.execute(
            "new",
            json!({"name": "m", "residues": "AAAAAAAAAAAAAAAAAAAA"}),
        )
        .expect("a document");
        let params = d.params().expect("params");
        s.execute("insert", params).expect("insert runs");
    }

    #[test]
    fn an_enum_becomes_a_chooser_of_its_own_values() {
        let d = dialog("new");
        match &field(&d, "topology").kind {
            Kind::Choice(values) => {
                assert_eq!(values, &vec!["linear".to_string(), "circular".to_string()]);
            }
            other => panic!("expected a chooser, got {other:?}"),
        }
        // A schema default is filled in, so the dialog opens showing what would happen anyway.
        assert_eq!(field(&d, "topology").text, "linear");
        assert_eq!(field(&d, "name").text, "Untitled");
        match &field(&d, "alphabet").kind {
            Kind::Choice(values) => assert!(values.contains(&"dna".to_string())),
            other => panic!("expected a chooser, got {other:?}"),
        }
    }

    #[test]
    fn an_optional_enum_behind_a_reference_is_still_a_chooser() {
        // `against` is an Option<Against>, written as anyOf [$ref, null].
        let d = dialog("blast_search");
        match &field(&d, "against").kind {
            Kind::Choice(values) => {
                assert!(values.contains(&"nucleotide".to_string()), "{values:?}");
                assert!(values.contains(&"translated".to_string()), "{values:?}");
            }
            other => panic!("expected a chooser, got {other:?}"),
        }
        assert!(!field(&d, "against").required);
        // Left empty, it isn't sent at all: the command's own default applies.
        assert_eq!(d.params().expect("params"), json!({}));
    }

    #[test]
    fn a_nested_shape_is_typed_as_json_with_its_shape_shown() {
        let d = dialog("blast_search");
        match &field(&d, "range").kind {
            Kind::Json { shape } => {
                assert!(shape.contains("start"), "{shape}");
                assert!(shape.contains("end"), "{shape}");
            }
            other => panic!("expected JSON, got {other:?}"),
        }
        let mut d = d;
        for f in &mut d.fields {
            if f.name == "range" {
                f.text = "{\"start\": 0, \"end\": 10}".to_string();
            }
        }
        assert_eq!(
            d.params().expect("params"),
            json!({"range": {"start": 0, "end": 10}})
        );
        // Nonsense in a JSON field is refused with the parameter named, not sent on.
        for f in &mut d.fields {
            if f.name == "range" {
                f.text = "not json".to_string();
            }
        }
        let e = d.params().expect_err("refused");
        assert!(e.starts_with("range:"), "{e}");
    }

    #[test]
    fn a_list_is_typed_with_commas() {
        let d = dialog("crispr_guides");
        assert_eq!(field(&d, "avoid").kind, Kind::List);
        let mut d = d;
        for f in &mut d.fields {
            if f.name == "avoid" {
                f.text = " BbsI , BsmBI ,, ".to_string();
            }
        }
        let p = d.params().expect("params");
        assert_eq!(p["avoid"], json!(["BbsI", "BsmBI"]), "trimmed, blanks gone");
    }

    #[test]
    fn an_optional_boolean_has_three_states_so_not_set_is_not_off() {
        let d = dialog("crispr_guides");
        let u6 = field(&d, "u6");
        assert_eq!(u6.kind, Kind::Bool);
        assert!(!u6.required);
        assert_eq!(u6.flag, None, "not set, so the command decides");
        let mut d = d;
        for f in &mut d.fields {
            if f.name == "u6" {
                f.flag = Some(false);
            }
        }
        assert_eq!(d.params().expect("params"), json!({"u6": false}));
    }

    #[test]
    fn a_number_that_isnt_one_is_refused_with_the_field_named() {
        let mut d = dialog("insert");
        for f in &mut d.fields {
            f.text = match f.name.as_str() {
                "residues" => "ACGT".to_string(),
                _ => "ten".to_string(),
            };
        }
        let e = d.params().expect_err("refused");
        assert!(e.contains("at"), "{e}");
        assert!(e.contains("whole number"), "{e}");
        // And a number below the schema's minimum is refused rather than sent.
        for f in &mut d.fields {
            if f.name == "at" {
                f.text = "-5".to_string();
            }
        }
        let e = d.params().expect_err("refused");
        assert!(e.contains("0 or more"), "{e}");
    }

    #[test]
    fn required_fields_are_asked_for_first() {
        let d = dialog("crispr_add_guide");
        let required: Vec<bool> = d.fields.iter().map(|f| f.required).collect();
        let mut sorted = required.clone();
        sorted.sort_by_key(|r| !r);
        assert_eq!(required, sorted, "{:?}", d.fields);
    }

    /// Every command that the menu might open a dialog for can have one built, and none of them
    /// panics on the way. This is the test that keeps a new command from quietly becoming
    /// unreachable from the menus.
    #[test]
    fn every_menu_command_either_needs_no_dialog_or_gets_one() {
        let session = Session::new();
        for c in session.registry().iter().filter(|c| c.menu.is_some()) {
            let built = CommandDialog::new(c.id, c.label, c.description, c.params_schema());
            match built {
                None => {
                    // No parameters at all: it runs straight from the menu.
                    assert!(
                        c.params_schema()
                            .get("properties")
                            .and_then(Value::as_object)
                            .is_none_or(|p| p.is_empty()),
                        "{} has parameters but no dialog",
                        c.id
                    );
                }
                Some(d) => {
                    assert!(!d.fields.is_empty(), "{} has an empty dialog", c.id);
                    // With nothing typed, the params are either runnable or name what is
                    // missing; neither is a panic or a silent empty value.
                    match d.params() {
                        Ok(v) => assert!(v.is_object(), "{} gave {v}", c.id),
                        Err(e) => assert!(!e.is_empty(), "{} gave an empty error", c.id),
                    }
                }
            }
        }
    }
}
