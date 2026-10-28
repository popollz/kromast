//! Menu that writes the trace, or the edited consensus, as FASTA.

use ratatui::crossterm::event::{KeyCode, KeyEvent, KeyEventKind, KeyModifiers};

use crate::contig::Contig;
use crate::fasta::{fasta_file_name, stem};
use crate::tui::app::Lane;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FastaRecord {
    Consensus,
    Lane(usize),
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FastaItem {
    pub label: String,
    pub file_name: String,
    pub record: FastaRecord,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum FastaEvent {
    Stay,
    Close,
    Quit,
    Write,
}

pub struct FastaMenu {
    pub choice: usize,
    pub items: Vec<FastaItem>,
    pub error: Option<String>,
    /// Consensus waits for a name before the file is written.
    pub naming: bool,
    pub name: String,
    name_edited: bool,
    pub written_name: Option<String>,
}

impl FastaMenu {
    pub fn new(lanes: &[Lane], contig: Option<&Contig>) -> Self {
        let mut items = Vec::new();
        let has_consensus = contig.is_some_and(|contig| !contig.is_empty()) && lanes.len() >= 2;
        let reverse_was_rc = contig.is_some_and(|contig| contig.reverse_was_rc);
        if has_consensus {
            items.push(FastaItem {
                label: "consensus".to_string(),
                file_name: format!(
                    "{}+{}.fasta",
                    stem(&lanes[0].trace.file_name),
                    stem(&lanes[1].trace.file_name)
                ),
                record: FastaRecord::Consensus,
            });
        }
        for (index, lane) in lanes.iter().enumerate() {
            let label = if lanes.len() == 1 {
                "this trace".to_string()
            } else if index == 0 {
                "forward read".to_string()
            } else if reverse_was_rc {
                "reverse read (rev-comp)".to_string()
            } else {
                "reverse read".to_string()
            };
            items.push(FastaItem {
                label,
                file_name: format!("{}.fasta", stem(&lane.trace.file_name)),
                record: FastaRecord::Lane(index),
            });
        }
        Self {
            choice: 0,
            items,
            error: None,
            naming: false,
            name: String::new(),
            name_edited: false,
            written_name: None,
        }
    }

    pub fn on_key(&mut self, key: KeyEvent) -> FastaEvent {
        if !matches!(key.kind, KeyEventKind::Press | KeyEventKind::Repeat) {
            return FastaEvent::Stay;
        }
        if self.naming {
            return self.on_name(key);
        }
        if is_quit(&key) {
            return FastaEvent::Quit;
        }
        match key.code {
            KeyCode::Up | KeyCode::Char('k') => self.move_choice(-1),
            KeyCode::Down | KeyCode::Char('j') => self.move_choice(1),
            KeyCode::Enter => return self.begin_write(),
            KeyCode::Esc => return FastaEvent::Close,
            _ => {}
        }
        FastaEvent::Stay
    }

    fn begin_write(&mut self) -> FastaEvent {
        let Some(item) = self.items.get(self.choice) else {
            return FastaEvent::Stay;
        };
        if item.record == FastaRecord::Consensus {
            self.name = stem(&item.file_name);
            self.name_edited = false;
            self.naming = true;
            self.error = None;
            FastaEvent::Stay
        } else {
            self.written_name = None;
            FastaEvent::Write
        }
    }

    fn on_name(&mut self, key: KeyEvent) -> FastaEvent {
        if key.modifiers.contains(KeyModifiers::CONTROL) && key.code == KeyCode::Char('c') {
            return FastaEvent::Quit;
        }
        match key.code {
            KeyCode::Esc => {
                self.naming = false;
                self.error = None;
            }
            KeyCode::Enter => match fasta_file_name(&self.name) {
                Ok(file_name) => {
                    self.written_name = Some(file_name);
                    self.naming = false;
                    return FastaEvent::Write;
                }
                Err(err) => self.error = Some(err),
            },
            KeyCode::Backspace => {
                self.error = None;
                if self.name_edited {
                    self.name.pop();
                } else {
                    self.name.clear();
                    self.name_edited = true;
                }
            }
            KeyCode::Char(ch) if !ch.is_control() && ch != '/' && ch != '\\' => {
                self.error = None;
                if !self.name_edited {
                    self.name.clear();
                    self.name_edited = true;
                }
                self.name.push(ch);
            }
            _ => {}
        }
        FastaEvent::Stay
    }

    fn move_choice(&mut self, delta: isize) {
        self.error = None;
        if self.items.is_empty() {
            self.choice = 0;
            return;
        }
        let last = self.items.len() - 1;
        let next = self.choice as isize + delta;
        self.choice = next.clamp(0, last as isize) as usize;
    }
}

fn is_quit(key: &KeyEvent) -> bool {
    match key.code {
        KeyCode::Char('q') => true,
        KeyCode::Char('c') if key.modifiers.contains(KeyModifiers::CONTROL) => true,
        _ => false,
    }
}

#[cfg(test)]
mod tests {
    use super::FastaMenu;
    use crate::trace::Trace;
    use crate::tui::app::Lane;

    fn lane(name: &str, bases: &str) -> Lane {
        Lane::new(
            "trace",
            Trace {
                file_name: name.into(),
                samples_a: vec![1; 4],
                samples_c: vec![1; 4],
                samples_g: vec![1; 4],
                samples_t: vec![1; 4],
                bases: Some(bases.into()),
                bases_tag: None,
                peak_locations: None,
                peaks_tag: None,
                qualities: Some(vec![40; bases.chars().count()]),
                quality_tag: None,
                channel_order: None,
                channel_order_raw: None,
                data_tag_numbers: vec![],
            },
        )
    }

    #[test]
    fn one_trace_offers_only_that_read() {
        let menu = FastaMenu::new(&[lane("only.ab1", "ACGT")], None);
        assert_eq!(menu.items.len(), 1);
        assert_eq!(menu.items[0].label, "this trace");
        assert_eq!(menu.items[0].file_name, "only.fasta");
    }

    #[test]
    fn a_pair_offers_the_consensus_first() {
        let lanes = [
            lane("sample_63F.ab1", "AAAA"),
            lane("sample_1387R.ab1", "TTTT"),
        ];
        let built = crate::contig::build(&lanes[0].trace, &lanes[1].trace).unwrap();
        let menu = FastaMenu::new(&lanes, Some(&built.contig));
        assert_eq!(menu.items[0].label, "consensus");
        assert_eq!(menu.items[0].file_name, "sample_63F+sample_1387R.fasta");
        assert!(
            menu.items
                .iter()
                .any(|item| item.label.contains("rev-comp"))
        );
    }

    #[test]
    fn consensus_asks_for_a_name_and_the_first_letter_replaces_it() {
        use ratatui::crossterm::event::{KeyCode, KeyEvent, KeyModifiers};
        let lanes = [
            lane("sample_63F.ab1", "AAAA"),
            lane("sample_1387R.ab1", "TTTT"),
        ];
        let built = crate::contig::build(&lanes[0].trace, &lanes[1].trace).unwrap();
        let mut menu = FastaMenu::new(&lanes, Some(&built.contig));
        let key = |code| KeyEvent::new(code, KeyModifiers::NONE);
        assert_eq!(menu.on_key(key(KeyCode::Enter)), super::FastaEvent::Stay);
        assert!(menu.naming);
        assert_eq!(menu.name, "sample_63F+sample_1387R");
        menu.on_key(key(KeyCode::Char('A')));
        menu.on_key(key(KeyCode::Char('W')));
        assert_eq!(menu.name, "AW");
        assert_eq!(menu.on_key(key(KeyCode::Enter)), super::FastaEvent::Write);
        assert_eq!(menu.written_name.as_deref(), Some("AW.fasta"));
    }
}
