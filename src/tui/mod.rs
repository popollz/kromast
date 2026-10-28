mod app;
mod fasta;
mod open;
mod ui;

use std::io;

use ratatui::crossterm::event::{self, Event};

pub use app::Lane;

use app::App;

pub fn run(lanes: Vec<Lane>, start_dir: std::path::PathBuf) -> io::Result<()> {
    let mut terminal = ratatui::init();
    let _restore = TerminalRestore;
    let mut app = App::starting(lanes, start_dir);
    event_loop(&mut terminal, &mut app)
}

struct TerminalRestore;

impl Drop for TerminalRestore {
    fn drop(&mut self) {
        ratatui::restore();
    }
}

fn event_loop(terminal: &mut ratatui::DefaultTerminal, app: &mut App) -> io::Result<()> {
    loop {
        terminal.draw(|frame| ui::draw(frame, app))?;
        if app.quit {
            return Ok(());
        }
        if let Event::Key(key) = event::read()? {
            app.on_key(key);
        }
    }
}
