//! Closing the window with unsaved work: Save, Discard or Cancel.
//!
//! Every way of closing that can still be refused (the window's close button, Cmd+Q and the
//! menu's Quit, `ui.close`) asks the window to close, and [`App::guard_close`] holds that back
//! while there is unsaved work and no answer yet. macOS ending the app by itself (Dock > Quit,
//! logging out) can't be refused; [`App::last_chance_to_save`] asks then, without Cancel.

use eframe::egui::{self, Key, RichText, ViewportCommand, ViewportId};
use serde_json::{Value, json};
use snappiesnap_engine::{CmdError, ErrorCode};

use super::App;

/// Most names listed in the question; the rest are counted.
const MAX_LISTED: usize = 8;
/// Most characters of a name shown.
const MAX_NAME: usize = 60;

/// Where closing the window stands.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub(super) enum Closing {
    /// Nobody is closing anything.
    #[default]
    No,
    /// The question is on screen.
    Asking,
    /// Answered, or there was nothing to ask: the window may close.
    Yes,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Answer {
    Save,
    Discard,
    Cancel,
}

/// One thing that closing would lose.
#[derive(Debug, Clone, PartialEq, Eq)]
enum Unsaved {
    /// A document, by its tab's stable id.
    Document { id: u64, name: String },
    /// An experiment tab.
    Experiment { index: usize, name: String },
}

impl Unsaved {
    fn name(&self) -> &str {
        match self {
            Unsaved::Document { name, .. } | Unsaved::Experiment { name, .. } => name,
        }
    }
}

impl App {
    /// What closing now would lose: changed documents, then experiments with something to save.
    fn unsaved(&self) -> Vec<Unsaved> {
        let documents = self.session.documents().into_iter().filter(|d| d.dirty);
        let experiments = self.state.experiments.iter().enumerate();
        documents
            .map(|d| Unsaved::Document {
                id: d.id,
                name: d.name,
            })
            .chain(
                experiments
                    .filter(|(_, e)| e.savable() && e.unsaved())
                    .map(|(index, e)| Unsaved::Experiment {
                        index,
                        name: e.name.clone(),
                    }),
            )
            .collect()
    }

    /// The names of what is unsaved, and whether the question is on screen (for `ui.state`).
    pub(super) fn close_state(&self) -> (Vec<String>, bool) {
        let names = self.unsaved().into_iter().map(|u| u.name().to_string());
        (names.collect(), self.closing == Closing::Asking)
    }

    /// Hold back a request to close the window while unsaved work has no answer yet.
    pub(super) fn guard_close(&mut self, ctx: &egui::Context) {
        if !ctx.input(|i| i.viewport().close_requested()) {
            return;
        }
        if self.may_close() {
            return;
        }
        ctx.send_viewport_cmd(ViewportCommand::CancelClose);
        // Quit also reaches a minimised window: the question must be seen.
        ctx.send_viewport_cmd(ViewportCommand::Minimized(false));
        ctx.send_viewport_cmd(ViewportCommand::Focus);
        ctx.request_repaint();
    }

    /// Whether the window may close now. If not, the question is put on screen.
    fn may_close(&mut self) -> bool {
        if self.closing != Closing::Yes {
            self.closing = if self.unsaved().is_empty() {
                Closing::Yes
            } else {
                Closing::Asking
            };
        }
        self.closing == Closing::Yes
    }

    /// While the question is up, keys meant for it must not edit the sequence behind it.
    /// Returns whether Escape was pressed.
    fn take_keys(ctx: &egui::Context) -> bool {
        ctx.input_mut(|i| {
            let escape = i.key_pressed(Key::Escape);
            i.events.retain(|e| match e {
                egui::Event::Key { key, .. } => matches!(key, Key::Enter | Key::Space | Key::Tab),
                egui::Event::Text(_)
                | egui::Event::Paste(_)
                | egui::Event::Copy
                | egui::Event::Cut
                | egui::Event::Ime(_) => false,
                _ => true,
            });
            escape
        })
    }

    /// Draw the question (before everything else, so that it gets the keys first).
    pub(super) fn close_dialog(&mut self, ctx: &egui::Context) {
        if self.closing != Closing::Asking {
            return;
        }
        let unsaved = self.unsaved();
        let mut answer = Self::take_keys(ctx).then_some(Answer::Cancel);
        let t = self.tokens;
        egui::Modal::new(egui::Id::unique("close-question")).show(ctx, |ui| {
            ui.set_max_width(420.0);
            ui.heading("Save your changes before closing?");
            ui.add_space(t.spacing);
            ui.label("These have changes that aren't saved:");
            for u in unsaved.iter().take(MAX_LISTED) {
                ui.label(RichText::new(format!("\u{2022} {}", short(u.name()))).strong());
            }
            if let Some(more) = unsaved.len().checked_sub(MAX_LISTED).filter(|n| *n > 0) {
                ui.label(format!("and {more} more"));
            }
            ui.add_space(t.spacing);
            ui.horizontal(|ui| {
                let save = ui.button(if unsaved.len() > 1 {
                    "Save All"
                } else {
                    "Save"
                });
                // Enter saves, unless the keyboard moved to another button.
                if ui.memory(|m| m.focused().is_none()) {
                    save.request_focus();
                }
                if save.clicked() {
                    answer = Some(Answer::Save);
                }
                if ui.button("Discard").clicked() {
                    answer = Some(Answer::Discard);
                }
                if ui.button("Cancel").clicked() {
                    answer = Some(Answer::Cancel);
                }
            });
        });
        if let Some(answer) = answer {
            self.answer_close(ctx, answer);
        }
    }

    fn answer_close(&mut self, ctx: &egui::Context, answer: Answer) {
        self.closing = match answer {
            Answer::Cancel => Closing::No,
            Answer::Discard => Closing::Yes,
            Answer::Save if self.save_all() => Closing::Yes,
            // A dialog was cancelled or a file couldn't be written: nothing is lost, stay open.
            Answer::Save => Closing::No,
        };
        if self.closing == Closing::Yes {
            ctx.send_viewport_cmd_to(ViewportId::ROOT, ViewportCommand::Close);
        }
    }

    /// Save everything unsaved, asking for a file where there is none. Stops at the first thing
    /// that stays unsaved, and shows it.
    fn save_all(&mut self) -> bool {
        for u in self.unsaved() {
            match &u {
                Unsaved::Document { id, .. } => {
                    if !self.show_document(*id) {
                        return false;
                    }
                    self.save();
                }
                Unsaved::Experiment { index, .. } => {
                    self.state.active_experiment = Some(*index);
                    match self
                        .state
                        .experiments
                        .get(*index)
                        .and_then(|e| e.path.clone())
                    {
                        Some(path) => self.save_experiment(*index, &path),
                        None => self.save_experiment_dialog(*index),
                    }
                }
            }
            if self.unsaved().contains(&u) {
                return false;
            }
        }
        self.unsaved().is_empty()
    }

    /// Make the document with tab id `id` the active one.
    fn show_document(&mut self, id: u64) -> bool {
        let Some(d) = self.session.documents().into_iter().find(|d| d.id == id) else {
            return false;
        };
        self.state.active_experiment = None;
        d.active
            || self
                .run("switch_document", json!({ "index": d.index }))
                .is_some()
    }

    /// Save everything unsaved to its own file, without any dialog. What has no file, or can't
    /// be written back to it, is an error.
    fn save_all_in_place(&mut self) -> Result<(), CmdError> {
        for u in self.unsaved() {
            let failed = |e: CmdError| CmdError {
                message: format!("{:?} wasn't saved: {}", u.name(), e.message),
                ..e
            };
            match &u {
                Unsaved::Document { id, .. } => {
                    if !self.show_document(*id) {
                        return Err(failed(CmdError::new(
                            ErrorCode::NotFound,
                            "its tab couldn't be shown",
                        )));
                    }
                    self.session.execute("save", json!({})).map_err(failed)?;
                }
                Unsaved::Experiment { index, .. } => {
                    self.experiment_request("ui.save_experiment", &json!({ "experiment": index }))
                        .map_err(failed)?;
                }
            }
        }
        Ok(())
    }

    /// `ui.close {"unsaved": ...}`: close the window, as its close button does. It never opens a
    /// dialog of its own; by default it refuses while there is unsaved work.
    pub(super) fn close_request(
        &mut self,
        ctx: &egui::Context,
        params: &Value,
    ) -> Result<Value, CmdError> {
        let choice = match params.get("unsaved") {
            None | Some(Value::Null) => "refuse",
            Some(Value::String(s)) => s.as_str(),
            Some(_) => "",
        };
        let names = self.close_state().0;
        match choice {
            "refuse" if !names.is_empty() => {
                return Err(CmdError::new(
                    ErrorCode::NotEnabled,
                    format!("closing would lose unsaved work: {}", names.join(", ")),
                )
                .with_hint(
                    "pass \"unsaved\": \"save\" or \"discard\", or \"ask\" to show the question",
                ));
            }
            "refuse" | "discard" => self.closing = Closing::Yes,
            "save" => {
                self.save_all_in_place()?;
                self.closing = Closing::Yes;
            }
            "ask" => {
                self.may_close();
            }
            "cancel" => self.closing = Closing::No,
            _ => {
                return Err(CmdError::invalid_params(
                    "ui.close: `unsaved` is \"refuse\", \"ask\", \"save\", \"discard\" or \"cancel\"",
                ));
            }
        }
        let closing = self.closing == Closing::Yes;
        if closing {
            ctx.send_viewport_cmd_to(ViewportId::ROOT, ViewportCommand::Close);
        }
        ctx.request_repaint();
        let (unsaved, asking) = self.close_state();
        Ok(json!({ "closing": closing, "asking": asking, "unsaved": unsaved }))
    }

    /// macOS is ending the app by itself (Dock > Quit, logging out), which can't be refused:
    /// offer to save what would be lost.
    #[cfg(target_os = "macos")]
    pub(super) fn last_chance_to_save(&mut self) {
        // Bounded: a save that keeps failing must not keep the app from ending.
        for _ in 0..5 {
            let unsaved = self.unsaved();
            if self.closing == Closing::Yes || unsaved.is_empty() {
                return;
            }
            let mut text: Vec<String> = unsaved
                .iter()
                .take(MAX_LISTED)
                .map(|u| format!("\u{2022} {}", short(u.name())))
                .collect();
            if let Some(more) = unsaved.len().checked_sub(MAX_LISTED).filter(|n| *n > 0) {
                text.push(format!("and {more} more"));
            }
            let answer = rfd::MessageDialog::new()
                .set_level(rfd::MessageLevel::Warning)
                .set_title("Save your changes before SnappieSnap quits?")
                .set_description(text.join("\n"))
                .set_buttons(rfd::MessageButtons::OkCancelCustom(
                    "Save".into(),
                    "Discard".into(),
                ))
                .show();
            let save = match answer {
                rfd::MessageDialogResult::Ok => true,
                rfd::MessageDialogResult::Custom(s) => s == "Save",
                _ => false,
            };
            if !save || self.save_all() {
                return;
            }
        }
    }
}

fn short(name: &str) -> String {
    if name.chars().count() > MAX_NAME {
        name.chars()
            .take(MAX_NAME.saturating_sub(1))
            .chain(['\u{2026}'])
            .collect()
    } else {
        name.to_string()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use snappiesnap_engine::Session;

    /// Run one frame in which the window system asks the window to close; the commands the app
    /// sent back.
    fn close_frame(app: &mut App, ctx: &egui::Context) -> Vec<ViewportCommand> {
        let mut input = egui::RawInput::default();
        input
            .viewports
            .entry(ViewportId::ROOT)
            .or_default()
            .events
            .push(egui::ViewportEvent::Close);
        let mut out = ctx.run_ui(input, |ui| {
            let ctx = ui.ctx().clone();
            app.guard_close(&ctx);
            app.draw(ui);
        });
        out.textures_delta.clear();
        out.viewport_output
            .remove(&ViewportId::ROOT)
            .map(|v| v.commands)
            .unwrap_or_default()
    }

    /// A session whose only document, saved at `path`, has one more edit.
    fn edited(path: &str) -> App {
        let mut app = App::headless(
            Session::new().with_platform(std::sync::Arc::new(snappiesnap_engine::MemoryFs::new())),
        );
        app.run("new", json!({"residues": "ACGTACGT", "name": "pEdit"}));
        app.run("save", json!({ "path": path }));
        app.run("insert", json!({"at": 0, "residues": "GG"}));
        app
    }

    fn cancelled(commands: &[ViewportCommand]) -> bool {
        commands.contains(&ViewportCommand::CancelClose)
    }

    #[test]
    fn closing_asks_only_when_something_is_unsaved() {
        let ctx = egui::Context::default();
        let mut app = App::headless(Session::new());
        assert!(!cancelled(&close_frame(&mut app, &ctx)));

        let mut app = edited("/lab/a.dna");
        // However often it is asked, the window stays open until there is an answer.
        for _ in 0..3 {
            assert!(cancelled(&close_frame(&mut app, &ctx)));
            assert_eq!(app.closing, Closing::Asking);
        }
        // Cancel: open, unchanged, and asked again next time.
        app.answer_close(&ctx, Answer::Cancel);
        assert_eq!(app.closing, Closing::No);
        assert_eq!(app.close_state().0.len(), 1);
        assert!(cancelled(&close_frame(&mut app, &ctx)));
        // Discard: the next request goes through.
        app.answer_close(&ctx, Answer::Discard);
        assert!(!cancelled(&close_frame(&mut app, &ctx)));
    }

    #[test]
    fn save_writes_every_document_and_then_closes() {
        let ctx = egui::Context::default();
        let mut app = edited("/lab/a.dna");
        app.run("new", json!({"residues": "TTTT"}));
        app.run("save", json!({"path": "/lab/b.dna"}));
        app.run("insert", json!({"at": 0, "residues": "CC"}));
        assert_eq!(app.close_state().0.len(), 2);
        app.answer_close(&ctx, Answer::Save);
        assert_eq!(app.closing, Closing::Yes);
        assert!(app.close_state().0.is_empty());
        for (path, residues) in [("/lab/a.dna", "GGACGTACGT"), ("/lab/b.dna", "CCTTTT")] {
            app.run("open", json!({ "path": path }));
            let text = app
                .session
                .document()
                .map(|d| String::from_utf8_lossy(d.molecule.seq().as_bytes()).into_owned())
                .unwrap_or_default();
            assert_eq!(text, residues);
        }
    }

    /// A save that fails keeps the window open and the work unsaved.
    #[test]
    fn a_failed_save_keeps_the_window_open() {
        let ctx = egui::Context::default();
        let dir = std::env::temp_dir().join(format!("snappiesnap-close-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("a.dna");
        let mut app = App::headless(Session::new());
        app.run("new", json!({"residues": "ACGT"}));
        app.run("save", json!({ "path": path.to_string_lossy() }));
        app.run("insert", json!({"at": 0, "residues": "G"}));
        std::fs::remove_dir_all(&dir).unwrap();
        app.answer_close(&ctx, Answer::Save);
        assert_eq!(app.closing, Closing::No);
        assert_eq!(app.close_state().0.len(), 1);
        assert!(app.state.status.is_some(), "the reason is shown");
    }

    /// Typing while the question is up doesn't reach what is behind it; Escape cancels.
    #[test]
    fn keys_stay_with_the_question() {
        let ctx = egui::Context::default();
        let mut app = edited("/lab/a.dna");
        close_frame(&mut app, &ctx);
        let key = |key| egui::Event::Key {
            key,
            physical_key: None,
            pressed: true,
            repeat: false,
            modifiers: egui::Modifiers::COMMAND,
        };
        let mut frame = |events| {
            let input = egui::RawInput {
                events,
                ..Default::default()
            };
            let mut out = ctx.run_ui(input, |ui| app.draw(ui));
            out.textures_delta.clear();
            (app.closing, app.session.can_redo())
        };
        // Cmd+Z would undo the edit.
        assert_eq!(frame(vec![key(Key::Z)]), (Closing::Asking, false));
        assert_eq!(frame(vec![key(Key::Escape)]), (Closing::No, false));
        assert_eq!(frame(vec![key(Key::Z)]), (Closing::No, true));
    }

    #[test]
    fn control_requests_never_prompt_and_reject_nonsense() {
        let ctx = egui::Context::default();
        let mut app = edited("/lab/a.dna");
        let e = app.close_request(&ctx, &json!({})).unwrap_err();
        assert_eq!(e.code, ErrorCode::NotEnabled);
        for bad in [
            json!({"unsaved": "maybe"}),
            json!({"unsaved": 3}),
            json!({"unsaved": []}),
        ] {
            let e = app.close_request(&ctx, &bad).unwrap_err();
            assert_eq!(e.code, ErrorCode::InvalidParams);
        }
        let v = app.close_request(&ctx, &json!({"unsaved": "ask"})).unwrap();
        assert_eq!((&v["closing"], &v["asking"]), (&json!(false), &json!(true)));
        let v = app
            .close_request(&ctx, &json!({"unsaved": "cancel"}))
            .unwrap();
        assert_eq!(
            (&v["closing"], &v["asking"]),
            (&json!(false), &json!(false))
        );
        // Work that was never saved has no file to save to: an error, not a dialog.
        app.run("new", json!({"residues": "AC"}));
        app.run("insert", json!({"at": 0, "residues": "C"}));
        assert!(
            app.close_request(&ctx, &json!({"unsaved": "save"}))
                .is_err()
        );
        assert_eq!(app.closing, Closing::No);
        let v = app
            .close_request(&ctx, &json!({"unsaved": "discard"}))
            .unwrap();
        assert_eq!(v["closing"], json!(true));
        // Nothing unsaved: no choice needed.
        let mut app = App::headless(Session::new());
        assert_eq!(
            app.close_request(&ctx, &Value::Null).unwrap()["closing"],
            json!(true)
        );
    }

    /// The question renders, also with many long names.
    #[test]
    fn many_long_names_are_shortened() {
        let mut app = App::headless(Session::new());
        for i in 0..12 {
            app.run(
                "new",
                json!({"residues": "ACGT", "name": format!("{i}{}", "\u{e9}".repeat(200))}),
            );
            app.run("insert", json!({"at": 0, "residues": "A"}));
        }
        assert!(!app.may_close());
        assert!(app.render(400, 300, 1.0).is_ok());
        assert_eq!(short(&"\u{e9}".repeat(200)).chars().count(), MAX_NAME);
    }
}
