mod app;
mod fasta;
mod open;
mod ui;

use std::io;

use ratatui::crossterm::event::{self, Event};

pub use app::Lane;

use app::App;

pub fn run(lanes: Vec<Lane>, start_dir: std::path::PathBuf) -> io::Result<()> {
    let previous_code_page = prepare_console();
    let mut terminal = ratatui::init();
    let _restore = TerminalRestore { previous_code_page };
    let mut app = App::starting(lanes, start_dir);
    event_loop(&mut terminal, &mut app)
}

struct TerminalRestore {
    previous_code_page: Option<u32>,
}

impl Drop for TerminalRestore {
    fn drop(&mut self) {
        ratatui::restore();
        if let Some(code_page) = self.previous_code_page {
            set_console_code_page(code_page);
        }
    }
}

/// Windows consoles default to a legacy code page. Braille and the quality
/// blocks need UTF-8. Other platforms already speak UTF-8.
fn prepare_console() -> Option<u32> {
    #[cfg(windows)]
    {
        let previous = console_output_code_page();
        set_console_code_page(65001);
        return previous;
    }
    #[cfg(not(windows))]
    None
}

#[cfg(windows)]
fn console_output_code_page() -> Option<u32> {
    let code_page = unsafe { GetConsoleOutputCP() };
    (code_page != 0).then_some(code_page)
}

fn set_console_code_page(code_page: u32) {
    #[cfg(windows)]
    unsafe {
        let _ = SetConsoleOutputCP(code_page);
        let _ = SetConsoleCP(code_page);
    }
    #[cfg(not(windows))]
    let _ = code_page;
}

#[cfg(windows)]
#[link(name = "kernel32")]
unsafe extern "system" {
    fn GetConsoleOutputCP() -> u32;
    fn SetConsoleOutputCP(code_page: u32) -> i32;
    fn SetConsoleCP(code_page: u32) -> i32;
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
