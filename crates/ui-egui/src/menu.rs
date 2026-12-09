//! The menu bar, built from the command registry.
//!
//! Every user-visible action in SnappieSnap is a command with a stable id, and a command that
//! belongs in a menu says so itself: `CommandSpec::menu("Edit/Reverse Complement")`. The menu
//! bar is therefore *derived*, not written out — a new command appears in it the moment it is
//! registered, under the heading it names, with its own label, shortcut and description, and
//! choosing it runs the very command that MCP and the control channel run. There is no second
//! list to keep in step, which is the point.
//!
//! Three kinds of entry:
//!
//! - **A command** ([`Choice::Command`]): run by id. A command whose parameters have no useful
//!   default opens a dialog first, which is why menu items that need input end in an ellipsis;
//!   programmatic callers never see a dialog (AGENTS.md).
//! - **A view or window** ([`Choice::Ui`]): the panels, layers and preferences, which are view
//!   state and belong to the UI rather than to the engine.
//! - **Separators**, between groups of related entries.
//!
//! Headings are ordered by [`ORDER`]; a heading that no list here mentions is appended, so a new
//! area of the app is never silently hidden.

use eframe::egui::{self, RichText, Ui};
use snappiesnap_engine::{Effect, Registry};

use crate::state::{ExperimentKind, View};
use crate::theme::Tokens;

/// Headings in the order they appear. Anything else a command names goes after these.
pub const ORDER: [&str; 9] = [
    "File",
    "Edit",
    "Sequence",
    "Actions",
    "Features",
    "Primers",
    "Experiments",
    "View",
    "Help",
];

/// What the UI itself does when a menu entry is chosen, as opposed to running a command.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum UiChoice {
    /// Show one of the main views.
    Show(View),
    /// Start an experiment of this kind.
    Experiment(ExperimentKind),
    /// Reopen an experiment from a file.
    OpenExperiment,
    Preferences,
    ToggleSidebar,
    ToggleFeatures,
    ToggleEnzymes,
    TogglePrimers,
    ToggleOrfs,
    ToggleRuler,
    TogglePositions,
    GoTo,
    About,
    CheckForUpdates,
    Quit,
}

/// What choosing a menu entry asks for.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Choice {
    /// Run this command by id (through a dialog first, where it needs parameters).
    Command(String),
    Ui(UiChoice),
}

/// One line of a menu.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Item {
    Entry(Entry),
    Separator,
    /// A nested menu, from a three-part path such as `Actions/Topology/Circular`.
    Sub(String, Vec<Item>),
}

/// One entry: what it says, what it does, and when it can be used.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Entry {
    pub label: String,
    pub choice: Choice,
    /// The shortcut as the command declares it, for the right-hand column.
    pub shortcut: Option<String>,
    /// Greyed out when there is no document open.
    pub needs_document: bool,
    /// The command's own description, shown on hover: the menu explains itself.
    pub tooltip: String,
}

impl Entry {
    #[cfg(test)]
    fn command(label: &str, id: &str, tooltip: &str) -> Entry {
        Entry {
            label: label.to_string(),
            choice: Choice::Command(id.to_string()),
            shortcut: None,
            needs_document: false,
            tooltip: tooltip.to_string(),
        }
    }

    fn ui(label: &str, choice: UiChoice, tooltip: &str) -> Entry {
        Entry {
            label: label.to_string(),
            choice: Choice::Ui(choice),
            shortcut: None,
            needs_document: false,
            tooltip: tooltip.to_string(),
        }
    }

    fn with_document(mut self) -> Entry {
        self.needs_document = true;
        self
    }
}

/// One heading of the bar.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Group {
    pub name: String,
    pub items: Vec<Item>,
}

/// What the app is in a state to do, so an entry that would only fail is greyed out.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Ready {
    pub has_document: bool,
    pub can_undo: bool,
    pub can_redo: bool,
}

/// Build the bar from the registry and the views the UI offers.
///
/// Commands keep the order the registry gives them, which is the order `cmd::all()` declares:
/// menu order. Nothing is invented here but the view, window and layer entries, which are not
/// commands because they are view state and the engine has no say in them.
pub fn build(registry: &Registry) -> Vec<Group> {
    let mut groups: Vec<Group> = Vec::new();
    for c in registry.iter() {
        let Some(path) = c.menu else {
            continue;
        };
        let mut parts = path.split('/').map(str::trim).filter(|p| !p.is_empty());
        let Some(head) = parts.next() else {
            continue;
        };
        let rest: Vec<&str> = parts.collect();
        let Some((label, parents)) = rest.split_last() else {
            continue;
        };
        let entry = Item::Entry(Entry {
            label: (*label).to_string(),
            choice: Choice::Command(c.id.to_string()),
            shortcut: c.shortcut.map(str::to_string),
            // A query or an edit needs something to work on; a command that says it doesn't
            // (opening a file, listing nucleases) is available with no document open.
            needs_document: c.needs_document,
            tooltip: c.description.to_string(),
        });
        let group = match groups.iter_mut().find(|g| g.name == head) {
            Some(g) => g,
            None => {
                groups.push(Group {
                    name: head.to_string(),
                    items: Vec::new(),
                });
                match groups.last_mut() {
                    Some(g) => g,
                    // Pushed just above, so this cannot happen; carrying on without the entry
                    // is better than a panic in a menu.
                    None => continue,
                }
            }
        };
        insert(&mut group.items, parents, entry);
    }
    add_ui_entries(&mut groups);
    sort_groups(&mut groups);
    groups
}

/// Put `entry` under `parents` in `items`, making the submenus it names on the way: a path
/// with a middle part nests, as `Actions/Topology/Circular` does.
fn insert(items: &mut Vec<Item>, parents: &[&str], entry: Item) {
    let Some((parent, rest)) = parents.split_first() else {
        items.push(entry);
        return;
    };
    let found = items
        .iter()
        .position(|i| matches!(i, Item::Sub(name, _) if name == parent));
    let index = match found {
        Some(i) => i,
        None => {
            items.push(Item::Sub((*parent).to_string(), Vec::new()));
            items.len().saturating_sub(1)
        }
    };
    // The item at `index` is the submenu, found or just made. If it somehow is not, the entry
    // is left out rather than put in the wrong place: a menu never panics.
    if let Some(Item::Sub(_, inner)) = items.get_mut(index) {
        insert(inner, rest, entry);
    }
}

/// The entries that are view state rather than commands, and the headings they need.
fn add_ui_entries(groups: &mut Vec<Group>) {
    let group = |groups: &mut Vec<Group>, name: &str| -> usize {
        match groups.iter().position(|g| g.name == name) {
            Some(i) => i,
            None => {
                groups.push(Group {
                    name: name.to_string(),
                    items: Vec::new(),
                });
                groups.len().saturating_sub(1)
            }
        }
    };

    // File: experiment files sit with opening and saving the documents.
    let i = group(groups, "File");
    if let Some(g) = groups.get_mut(i) {
        g.items.push(Item::Separator);
        g.items.push(
            Entry::ui(
                "Open Experiment\u{2026}",
                UiChoice::OpenExperiment,
                "Reopen an experiment saved in a .sslab file",
            )
            .into(),
        );
        #[cfg(not(target_arch = "wasm32"))]
        {
            g.items.push(Item::Separator);
            g.items.push(
                Entry::ui(
                    "Quit",
                    UiChoice::Quit,
                    "Close SnappieSnap, asking about unsaved work",
                )
                .into(),
            );
        }
    }

    // Edit: finding and going to a position are the find bar and the go-to bar.
    let i = group(groups, "Edit");
    if let Some(g) = groups.get_mut(i) {
        g.items.push(Item::Separator);
        g.items.push(
            Entry::ui(
                "Go to Position\u{2026}",
                UiChoice::GoTo,
                "Jump to a position, a feature or a primer",
            )
            .with_document()
            .into(),
        );
    }

    // Experiments: the ones with a panel of their own, which are started rather than run.
    let i = group(groups, "Experiments");
    if let Some(g) = groups.get_mut(i) {
        g.items.insert(0, Item::Separator);
        for kind in ExperimentKind::MENU.iter().rev() {
            g.items.insert(
                0,
                Entry::ui(
                    kind.label(),
                    UiChoice::Experiment(*kind),
                    kind.description(),
                )
                .into(),
            );
        }
    }

    // View: the tabs, the map layers and the windows. None of these is a command: they are how
    // the user is looking at the document, not a change to it.
    let i = group(groups, "View");
    if let Some(g) = groups.get_mut(i) {
        for view in View::ALL {
            g.items.push(
                Entry::ui(
                    view.label(),
                    UiChoice::Show(view),
                    "Show this view of the open document",
                )
                .with_document()
                .into(),
            );
        }
        g.items.push(Item::Separator);
        for (label, choice, tip) in [
            (
                "Features",
                UiChoice::ToggleFeatures,
                "Draw features on the map",
            ),
            (
                "Enzyme Sites",
                UiChoice::ToggleEnzymes,
                "Draw restriction sites",
            ),
            ("Primers", UiChoice::TogglePrimers, "Draw primers"),
            (
                "Open Reading Frames",
                UiChoice::ToggleOrfs,
                "Draw open reading frames",
            ),
            ("Ruler", UiChoice::ToggleRuler, "Show the ruler"),
            (
                "Positions",
                UiChoice::TogglePositions,
                "Show position numbers",
            ),
        ] {
            g.items
                .push(Entry::ui(label, choice, tip).with_document().into());
        }
        g.items.push(Item::Separator);
        g.items
            .push(Entry::ui("Sidebar", UiChoice::ToggleSidebar, "Show the file sidebar").into());
        g.items.push(
            Entry::ui(
                "Preferences\u{2026}",
                UiChoice::Preferences,
                "Settings for this app",
            )
            .into(),
        );
    }

    // Help.
    let i = group(groups, "Help");
    if let Some(g) = groups.get_mut(i) {
        g.items
            .push(Entry::ui("About SnappieSnap", UiChoice::About, "Version and licence").into());
        #[cfg(not(target_arch = "wasm32"))]
        g.items.push(
            Entry::ui(
                "Check for Updates",
                UiChoice::CheckForUpdates,
                "Ask whether a newer version has been released",
            )
            .into(),
        );
    }
}

impl From<Entry> for Item {
    fn from(e: Entry) -> Item {
        Item::Entry(e)
    }
}

/// Put the headings in [`ORDER`], then any others, and drop a heading that ended up empty.
fn sort_groups(groups: &mut Vec<Group>) {
    // Tidied first, so a heading left with nothing but separators counts as empty and goes.
    for g in groups.iter_mut() {
        tidy(&mut g.items);
    }
    groups.retain(|g| !g.items.is_empty());
    groups.sort_by_key(|g| {
        ORDER
            .iter()
            .position(|o| *o == g.name)
            .unwrap_or(ORDER.len())
    });
}

/// Remove separators that would show at the top, at the bottom, or two in a row.
fn tidy(items: &mut Vec<Item>) {
    let mut out: Vec<Item> = Vec::with_capacity(items.len());
    for item in items.drain(..) {
        match item {
            Item::Separator if out.is_empty() => {}
            Item::Separator if matches!(out.last(), Some(Item::Separator)) => {}
            Item::Sub(name, mut inner) => {
                tidy(&mut inner);
                if !inner.is_empty() {
                    out.push(Item::Sub(name, inner));
                }
            }
            other => out.push(other),
        }
    }
    while matches!(out.last(), Some(Item::Separator)) {
        out.pop();
    }
    *items = out;
}

/// Whether an entry can be chosen now.
fn enabled(entry: &Entry, ready: Ready) -> bool {
    if entry.needs_document && !ready.has_document {
        return false;
    }
    match &entry.choice {
        // Undo and redo are the two entries whose availability is not just "is a document
        // open": there has to be something to undo.
        Choice::Command(id) if id == "undo" => ready.can_undo,
        Choice::Command(id) if id == "redo" => ready.can_redo,
        _ => true,
    }
}

/// Draw the bar. Returns what the user chose, if anything.
pub fn show(ui: &mut Ui, t: &Tokens, groups: &[Group], ready: Ready) -> Option<Choice> {
    let mut chosen = None;
    ui.horizontal(|ui| {
        for group in groups {
            ui.menu_button(&group.name, |ui| {
                ui.set_min_width(220.0);
                if let Some(c) = draw_items(ui, t, &group.items, ready) {
                    chosen = Some(c);
                    ui.close();
                }
            });
        }
    });
    chosen
}

fn draw_items(ui: &mut Ui, t: &Tokens, items: &[Item], ready: Ready) -> Option<Choice> {
    let mut chosen = None;
    for item in items {
        match item {
            Item::Separator => {
                ui.separator();
            }
            Item::Sub(name, inner) => {
                ui.menu_button(name, |ui| {
                    ui.set_min_width(200.0);
                    if let Some(c) = draw_items(ui, t, inner, ready) {
                        chosen = Some(c);
                        ui.close();
                    }
                });
            }
            Item::Entry(entry) => {
                let on = enabled(entry, ready);
                let mut button = egui::Button::new(&entry.label);
                if let Some(s) = &entry.shortcut {
                    button = button.shortcut_text(RichText::new(s).color(t.text_muted));
                }
                let r = ui.add_enabled(on, button);
                let r = if entry.tooltip.is_empty() {
                    r
                } else {
                    // The command's own description: the menu explains what each entry does
                    // without a manual.
                    r.on_hover_text(description_line(&entry.tooltip))
                };
                if r.clicked() {
                    chosen = Some(entry.choice.clone());
                }
            }
        }
    }
    chosen
}

/// A command description cut to its first sentence or so: enough to say what the entry does,
/// short enough for a tooltip beside a menu or above a dialog's fields.
pub fn description_line(text: &str) -> String {
    const LIMIT: usize = 220;
    let text = text.trim();
    // The first sentence, where there is a short one: the rest of a description is detail for
    // `commands.describe`, not for a menu.
    if let Some(i) = text.find(". ")
        && i < LIMIT
    {
        return text.get(..=i).unwrap_or(text).trim().to_string();
    }
    if text.chars().count() <= LIMIT {
        return text.to_string();
    }
    let cut: String = text.chars().take(LIMIT).collect();
    let cut = match cut.rsplit_once(' ') {
        Some((head, _)) => head.to_string(),
        None => cut,
    };
    format!("{cut}\u{2026}")
}

/// Whether choosing this command from a menu should ask for parameters first.
///
/// Two things say so, and either is enough: the menu path ends in an ellipsis, which is what
/// an ellipsis means; or the schema marks a parameter as required, in which case the command
/// cannot run at all until someone supplies it. Everything else runs straight away with the
/// defaults the command itself declares, exactly as `engine.execute` would run it.
pub fn asks_for_params(spec: &snappiesnap_engine::CommandSpec) -> bool {
    if spec
        .menu
        .is_some_and(|m| m.trim_end().ends_with('\u{2026}'))
    {
        return true;
    }
    spec.params_schema()
        .get("required")
        .and_then(serde_json::Value::as_array)
        .is_some_and(|a| !a.is_empty())
}

/// Whether a command changes the document, which is what makes a menu entry an edit.
pub fn is_edit(registry: &Registry, id: &str) -> bool {
    registry
        .get(id)
        .is_some_and(|c| matches!(c.effect, Effect::Edit))
}

#[cfg(test)]
mod tests {
    use super::*;
    use snappiesnap_engine::Session;

    fn bar() -> Vec<Group> {
        build(Session::new().registry())
    }

    fn labels(group: &Group) -> Vec<String> {
        group
            .items
            .iter()
            .filter_map(|i| match i {
                Item::Entry(e) => Some(e.label.clone()),
                _ => None,
            })
            .collect()
    }

    fn find<'a>(groups: &'a [Group], name: &str) -> &'a Group {
        groups.iter().find(|g| g.name == name).unwrap_or_else(|| {
            panic!(
                "no {name} menu in {:?}",
                groups.iter().map(|g| &g.name).collect::<Vec<_>>()
            )
        })
    }

    #[test]
    fn every_command_that_names_a_menu_is_in_the_bar() {
        let session = Session::new();
        let groups = build(session.registry());
        let mut in_bar = 0usize;
        fn count(items: &[Item], n: &mut usize) {
            for i in items {
                match i {
                    Item::Entry(_) => *n += 1,
                    Item::Sub(_, inner) => count(inner, n),
                    Item::Separator => {}
                }
            }
        }
        for g in &groups {
            count(&g.items, &mut in_bar);
        }
        let with_menu = session
            .registry()
            .iter()
            .filter(|c| c.menu.is_some())
            .count();
        assert!(with_menu >= 50, "the registry has menu paths: {with_menu}");
        assert!(
            in_bar > with_menu,
            "every command with a menu path is there ({with_menu}), plus the view entries \
             ({in_bar} in all)"
        );
        // And every one of them is reachable by id.
        let ids: Vec<String> = {
            let mut v = Vec::new();
            fn walk(items: &[Item], v: &mut Vec<String>) {
                for i in items {
                    match i {
                        Item::Entry(Entry {
                            choice: Choice::Command(id),
                            ..
                        }) => v.push(id.clone()),
                        Item::Sub(_, inner) => walk(inner, v),
                        _ => {}
                    }
                }
            }
            for g in &groups {
                walk(&g.items, &mut v);
            }
            v
        };
        for c in session.registry().iter().filter(|c| c.menu.is_some()) {
            assert!(
                ids.iter().any(|id| id == c.id),
                "{} has a menu path but no entry",
                c.id
            );
        }
        // No id appears twice: two entries running the same command would be a mistake in a
        // menu path, not a feature.
        let mut sorted = ids.clone();
        sorted.sort();
        let before = sorted.len();
        sorted.dedup();
        assert_eq!(before, sorted.len(), "an id appears twice in the menus");
    }

    #[test]
    fn the_headings_are_in_the_declared_order() {
        let groups = bar();
        let names: Vec<&str> = groups.iter().map(|g| g.name.as_str()).collect();
        let wanted: Vec<&str> = ORDER
            .iter()
            .copied()
            .filter(|o| names.contains(o))
            .collect();
        let got: Vec<&str> = names
            .iter()
            .copied()
            .filter(|n| ORDER.contains(n))
            .collect();
        assert_eq!(got, wanted, "{names:?}");
        // The ones a user looks for first are there.
        for name in ["File", "Edit", "Experiments", "View", "Help"] {
            find(&groups, name);
        }
    }

    #[test]
    fn the_file_menu_holds_opening_saving_and_gene_retrieval() {
        let groups = bar();
        let file = find(&groups, "File");
        let labels = labels(file);
        for wanted in ["New", "Open\u{2026}", "Save", "Close"] {
            assert!(labels.iter().any(|l| l == wanted), "{wanted} in {labels:?}");
        }
        // The retrieval entries, which are commands of their own: the app sends both to the
        // gene window, where the symbol is typed and the candidates are listed.
        for wanted in ["gene_search", "gene_open"] {
            assert!(
                file.items.iter().any(|i| matches!(
                    i,
                    Item::Entry(Entry {
                        choice: Choice::Command(id),
                        ..
                    }) if id == wanted
                )),
                "{wanted} in {labels:?}"
            );
        }
    }

    #[test]
    fn the_experiments_menu_holds_both_the_panels_and_the_commands() {
        let groups = bar();
        let experiments = find(&groups, "Experiments");
        // The experiment kinds, which are panels rather than commands.
        for kind in ExperimentKind::MENU {
            assert!(
                experiments.items.iter().any(|i| matches!(
                    i,
                    Item::Entry(Entry {
                        choice: Choice::Ui(UiChoice::Experiment(k)),
                        ..
                    }) if *k == kind
                )),
                "{} is in the Experiments menu",
                kind.label()
            );
        }
        // And the CRISPR commands, which are commands.
        let labels = labels(experiments);
        assert!(labels.iter().any(|l| l.contains("Guide RNA")), "{labels:?}");
    }

    #[test]
    fn the_view_menu_holds_every_view_and_the_map_layers() {
        let groups = bar();
        let view = find(&groups, "View");
        for v in View::ALL {
            assert!(
                view.items.iter().any(|i| matches!(
                    i,
                    Item::Entry(Entry {
                        choice: Choice::Ui(UiChoice::Show(x)),
                        ..
                    }) if *x == v
                )),
                "{} is in the View menu",
                v.label()
            );
        }
        let labels = labels(view);
        for wanted in ["Features", "Enzyme Sites", "Ruler", "Preferences\u{2026}"] {
            assert!(labels.iter().any(|l| l == wanted), "{wanted} in {labels:?}");
        }
    }

    #[test]
    fn an_entry_that_needs_a_document_is_greyed_out_without_one() {
        let groups = bar();
        let none = Ready {
            has_document: false,
            can_undo: false,
            can_redo: false,
        };
        let open = Ready {
            has_document: true,
            can_undo: false,
            can_redo: true,
        };
        let entry = |group: &str, label: &str| -> Entry {
            let g = find(&groups, group);
            g.items
                .iter()
                .find_map(|i| match i {
                    Item::Entry(e) if e.label == label => Some(e.clone()),
                    _ => None,
                })
                .unwrap_or_else(|| panic!("no {label:?} in {group}"))
        };
        // Opening a file works with nothing open; saving one doesn't.
        assert!(enabled(&entry("File", "Open\u{2026}"), none));
        assert!(!enabled(&entry("File", "Save"), none));
        assert!(enabled(&entry("File", "Save"), open));
        // Undo and redo follow the history, not just whether a document is open.
        assert!(!enabled(&entry("Edit", "Undo"), open));
        assert!(enabled(&entry("Edit", "Redo"), open));
        assert!(!enabled(&entry("Edit", "Redo"), none));
    }

    #[test]
    fn a_shortcut_is_carried_through_from_the_command() {
        let groups = bar();
        let with_shortcut = groups
            .iter()
            .flat_map(|g| g.items.iter())
            .filter_map(|i| match i {
                Item::Entry(e) => e.shortcut.clone(),
                _ => None,
            })
            .count();
        assert!(
            with_shortcut >= 5,
            "{with_shortcut} entries show a shortcut"
        );
    }

    #[test]
    fn no_menu_shows_a_stray_separator() {
        for g in bar() {
            assert!(
                !matches!(g.items.first(), Some(Item::Separator)),
                "{} starts with a separator",
                g.name
            );
            assert!(
                !matches!(g.items.last(), Some(Item::Separator)),
                "{} ends with a separator",
                g.name
            );
            for pair in g.items.windows(2) {
                assert!(
                    !matches!(pair, [Item::Separator, Item::Separator]),
                    "{} has two separators in a row",
                    g.name
                );
            }
        }
    }

    #[test]
    fn a_tooltip_is_the_commands_own_description_cut_short() {
        // The first sentence, where there is one.
        assert_eq!(
            description_line("Do a thing. Then another thing."),
            "Do a thing."
        );
        // A long first sentence is cut at a word boundary with an ellipsis.
        let long = "x ".repeat(300);
        let cut = description_line(&long);
        assert!(cut.chars().count() < 240, "{}", cut.chars().count());
        assert!(cut.ends_with('\u{2026}'));
        // A short description is left alone.
        assert_eq!(description_line("Save"), "Save");
        assert_eq!(description_line(""), "");
    }

    #[test]
    fn nested_paths_become_a_submenu() {
        // A three-part path nests rather than being flattened or dropped.
        let items = {
            let mut groups = vec![Group {
                name: "Actions".to_string(),
                items: vec![
                    Item::Sub(
                        "Topology".to_string(),
                        vec![Item::Entry(Entry::command("Circular", "topology", ""))],
                    ),
                    Item::Separator,
                ],
            }];
            sort_groups(&mut groups);
            groups.first().map(|g| g.items.clone()).unwrap_or_default()
        };
        assert!(
            matches!(items.first(), Some(Item::Sub(name, inner)) if name == "Topology" && inner.len() == 1)
        );
        assert_eq!(items.len(), 1, "the trailing separator went");
    }

    #[test]
    fn an_empty_submenu_and_an_empty_heading_are_dropped() {
        let mut groups = vec![
            Group {
                name: "Empty".to_string(),
                items: vec![Item::Separator],
            },
            Group {
                name: "Half".to_string(),
                items: vec![
                    Item::Sub("Nothing".to_string(), Vec::new()),
                    Item::Entry(Entry::command("Something", "x", "")),
                ],
            },
        ];
        sort_groups(&mut groups);
        assert_eq!(groups.len(), 1);
        assert_eq!(
            groups.first().map(|g| g.items.len()),
            Some(1),
            "the empty submenu went too"
        );
    }
}
