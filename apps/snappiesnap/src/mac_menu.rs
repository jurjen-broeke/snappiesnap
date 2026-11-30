//! The macOS application menu.
//!
//! The same items as winit's default menu, except Quit: winit's ends the app at once, with no
//! way to keep it open. Ours asks the window to close, as its close button does, so unsaved work
//! is asked about.

use muda::accelerator::{Accelerator, Code, Modifiers};
use muda::{Menu, MenuEvent, MenuItem, PredefinedMenuItem, Submenu};
use snappiesnap_ui_egui::eframe::egui::{self, ViewportCommand, ViewportId};

const QUIT: &str = "quit";

/// Replace the menu. It lasts as long as the returned value.
pub fn install(ctx: &egui::Context) -> Result<Menu, muda::Error> {
    let quit = MenuItem::with_id(
        QUIT,
        "Quit SnappieSnap",
        true,
        Some(Accelerator::new(Some(Modifiers::SUPER), Code::KeyQ)),
    );
    let app = Submenu::with_items(
        "SnappieSnap",
        true,
        &[
            &PredefinedMenuItem::about(Some("About SnappieSnap"), None),
            &PredefinedMenuItem::separator(),
            &PredefinedMenuItem::services(None),
            &PredefinedMenuItem::hide(Some("Hide SnappieSnap")),
            &PredefinedMenuItem::hide_others(None),
            &PredefinedMenuItem::show_all(None),
            &PredefinedMenuItem::separator(),
            &quit,
        ],
    )?;
    let menu = Menu::with_items(&[&app])?;
    let ctx = ctx.clone();
    MenuEvent::set_event_handler(Some(move |e: MenuEvent| {
        if e.id().as_ref() == QUIT {
            ctx.send_viewport_cmd_to(ViewportId::ROOT, ViewportCommand::Close);
        }
    }));
    menu.init_for_nsapp();
    Ok(menu)
}
