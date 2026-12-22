use std::path::PathBuf;

use ratatui::crossterm::event::{KeyCode, KeyEvent, KeyEventKind, KeyModifiers};

use crate::contig::{self, ConsensusCell, Contig};
use crate::fasta::{self, stem};
use crate::pair;
use crate::trace::{Trace, read_path};
use crate::tui::fasta::{FastaEvent, FastaMenu, FastaRecord};
use crate::tui::open::{OpenEvent, OpenMenu};

/// Bases on screen at startup. Wide enough for a peak to read as a hill.
const DEFAULT_WINDOW: usize = 16;

pub struct Lane {
    pub label: String,
    pub trace: Trace,
    pub cursor: usize,
    pub window: usize,
}

impl Lane {
    pub fn new(label: impl Into<String>, trace: Trace) -> Self {
        let bases = trace.base_count();
        Self {
            label: label.into(),
            window: DEFAULT_WINDOW.min(bases.max(1)),
            cursor: first_trusted(&trace),
            trace,
        }
    }

    pub fn move_by(&mut self, delta: isize) {
        let bases = self.trace.base_count();
        if bases == 0 {
            return;
        }
        let next = self.cursor as isize + delta;
        self.cursor = next.clamp(0, bases as isize - 1) as usize;
    }

    pub fn go_start(&mut self) {
        self.cursor = 0;
    }

    pub fn go_end(&mut self) {
        self.cursor = self.trace.base_count().saturating_sub(1);
    }

    pub fn page(&mut self, direction: isize) {
        let step = (self.window / 2).max(1) as isize;
        self.move_by(direction * step);
    }

    pub fn zoom_in(&mut self) {
        let min_window = self.trace.base_count().clamp(1, 8);
        self.window = (self.window * 2 / 3).max(min_window);
    }

    pub fn zoom_out(&mut self) {
        let max_window = self.trace.base_count().max(1);
        let grown = (self.window.saturating_mul(3) / 2).max(self.window.saturating_add(1));
        self.window = grown.min(max_window);
    }

    /// `(first base, how many)` that fit in `width` columns, centered on the cursor.
    pub fn visible_range(&self, width: usize) -> (usize, usize) {
        let bases = self.trace.base_count();
        if bases == 0 || width == 0 {
            return (0, 0);
        }
        let shown = self.window.min(width).min(bases).max(1);
        let start = self.cursor.saturating_sub(shown / 2).min(bases - shown);
        (start, shown)
    }
}

pub struct App {
    pub lanes: Vec<Lane>,
    pub focus: usize,
    pub help: bool,
    pub quit: bool,
    pub open: Option<OpenMenu>,
    pub browse_dir: PathBuf,
    pub contig: Option<Contig>,
    pub contig_error: Option<String>,
    /// The next a/c/g/t/n replaces the consensus base under the cursor.
    pub edit: bool,
    pub fasta: Option<FastaMenu>,
    pub notice: Option<String>,
    undo: Vec<ConsensusStep>,
}

struct ConsensusStep {
    cells: Vec<ConsensusCell>,
    cursor: usize,
}

impl App {
    pub fn from_lanes(lanes: Vec<Lane>) -> Self {
        let mut app = Self {
            lanes,
            focus: 0,
            help: false,
            quit: false,
            open: None,
            browse_dir: PathBuf::from("."),
            contig: None,
            contig_error: None,
            edit: false,
            fasta: None,
            notice: None,
            undo: Vec::new(),
        };
        app.assemble();
        app
    }

    /// Viewer when files were given, otherwise the open menu.
    pub fn starting(lanes: Vec<Lane>, browse_dir: PathBuf) -> Self {
        let mut app = Self::from_lanes(lanes);
        app.browse_dir = browse_dir;
        if app.lanes.is_empty() {
            app.open = Some(OpenMenu::choose(app.browse_dir.clone()));
        }
        app
    }

    pub fn lane(&self) -> &Lane {
        &self.lanes[self.focus]
    }

    pub fn lane_mut(&mut self) -> &mut Lane {
        &mut self.lanes[self.focus]
    }

    pub fn next_lane(&mut self, delta: isize) {
        let count = self.lanes.len() as isize;
        if count < 2 {
            return;
        }
        self.focus = (self.focus as isize + delta).rem_euclid(count) as usize;
    }

    pub fn on_key(&mut self, key: KeyEvent) {
        if !matches!(key.kind, KeyEventKind::Press | KeyEventKind::Repeat) {
            return;
        }
        if self.help {
            if is_quit(&key) {
                self.quit = true;
            } else {
                self.help = false;
            }
            return;
        }
        if self.open.is_some() {
            self.on_open_key(key);
            return;
        }
        if self.fasta.is_some() {
            self.on_fasta_key(key);
            return;
        }
        if self.edit {
            match key.code {
                KeyCode::Esc => {
                    self.edit = false;
                    return;
                }
                KeyCode::Char(ch) if is_consensus_base(ch) => {
                    self.type_consensus(ch);
                    return;
                }
                _ => self.edit = false,
            }
        }
        match key.code {
            KeyCode::Esc => self.quit = true,
            code if is_quit(&KeyEvent::new(code, key.modifiers)) => self.quit = true,
            KeyCode::Char('?') => self.help = true,
            KeyCode::Char('o') => {
                self.notice = None;
                self.open = Some(OpenMenu::choose(self.browse_dir.clone()));
            }
            KeyCode::Char('w') | KeyCode::Char('W') if !self.lanes.is_empty() => {
                self.notice = None;
                self.fasta = Some(FastaMenu::new(&self.lanes, self.contig.as_ref()));
            }
            KeyCode::Left | KeyCode::Char('h') => self.move_by(-1),
            KeyCode::Right | KeyCode::Char('l') => self.move_by(1),
            KeyCode::Home | KeyCode::Char('g') => self.go_start(),
            KeyCode::End | KeyCode::Char('G') => self.go_end(),
            KeyCode::PageUp | KeyCode::Char('[') => self.page(-1),
            KeyCode::PageDown | KeyCode::Char(']') => self.page(1),
            KeyCode::Char('b') if key.modifiers.contains(KeyModifiers::CONTROL) => self.page(-1),
            KeyCode::Char('f') if key.modifiers.contains(KeyModifiers::CONTROL) => self.page(1),
            KeyCode::Tab => self.next_lane(1),
            KeyCode::BackTab => self.next_lane(-1),
            KeyCode::Char('+') | KeyCode::Char('=') => self.zoom(true),
            KeyCode::Char('-') | KeyCode::Char('_') => self.zoom(false),
            KeyCode::Char('f') if self.contig.is_some() => self.adopt_forward(),
            KeyCode::Char('r') if self.contig.is_some() => self.adopt_reverse(),
            KeyCode::Char('n') | KeyCode::Char('N') if self.contig.is_some() => {
                self.set_consensus('N');
            }
            KeyCode::Char('e') if self.contig.is_some() => self.edit = true,
            KeyCode::Char('m') if self.contig.is_some() => self.jump_disagreement(1),
            KeyCode::Char('M') if self.contig.is_some() => self.jump_disagreement(-1),
            KeyCode::Char('x') | KeyCode::Char('X') | KeyCode::Delete | KeyCode::Backspace
                if self.contig.is_some() =>
            {
                self.delete_consensus();
            }
            KeyCode::Char('u') | KeyCode::Char('U') if self.contig.is_some() => {
                self.undo_consensus();
            }
            KeyCode::Char('z')
                if self.contig.is_some() && key.modifiers.contains(KeyModifiers::CONTROL) =>
            {
                self.undo_consensus();
            }
            _ => {}
        }
    }

    fn assemble(&mut self) {
        self.contig = None;
        self.contig_error = None;
        self.edit = false;
        self.undo.clear();
        if self.lanes.len() != 2 {
            return;
        }
        match contig::build(&self.lanes[0].trace, &self.lanes[1].trace) {
            Ok(mut built) => {
                if !pair::roles_certain(
                    &self.lanes[0].trace.file_name,
                    &self.lanes[1].trace.file_name,
                ) {
                    contig::flag_uncertain_roles(&mut built.contig);
                }
                if let Some(trace) = built.oriented_reverse {
                    self.lanes[1].trace = trace;
                }
                self.contig = Some(built.contig);
                self.sync_lanes();
            }
            Err(err) => self.contig_error = Some(err),
        }
    }

    fn sync_lanes(&mut self) {
        let Some((forward, reverse)) = self.consensus_indexes() else {
            return;
        };
        if let Some(index) = forward
            && let Some(lane) = self.lanes.get_mut(0)
        {
            place(lane, index);
        }
        if let Some(index) = reverse
            && let Some(lane) = self.lanes.get_mut(1)
        {
            place(lane, index);
        }
    }

    fn consensus_indexes(&self) -> Option<(Option<usize>, Option<usize>)> {
        let contig = self.contig.as_ref()?;
        let column = contig.cells.get(contig.cursor)?.column;
        Some((
            contig.forward_base_by_column.get(column).copied().flatten(),
            contig.reverse_base_by_column.get(column).copied().flatten(),
        ))
    }

    fn zoom(&mut self, zoom_in: bool) {
        if self.contig.is_some() {
            for lane in &mut self.lanes {
                if zoom_in {
                    lane.zoom_in();
                } else {
                    lane.zoom_out();
                }
            }
            return;
        }
        if self.lanes.is_empty() {
            return;
        }
        if zoom_in {
            self.lane_mut().zoom_in();
        } else {
            self.lane_mut().zoom_out();
        }
    }

    fn adopt_forward(&mut self) {
        self.adopt_side(false);
    }

    fn adopt_reverse(&mut self) {
        self.adopt_side(true);
    }

    fn adopt_side(&mut self, reverse: bool) {
        let Some(base) = self.side_base(reverse) else {
            return;
        };
        self.edit_consensus(|contig| contig.set_base(base));
    }

    fn side_base(&self, reverse: bool) -> Option<char> {
        let contig = self.contig.as_ref()?;
        let column = contig.cells.get(contig.cursor)?.column;
        let by_column = if reverse {
            &contig.reverse_base_by_column
        } else {
            &contig.forward_base_by_column
        };
        let index = by_column.get(column).copied().flatten()?;
        self.lanes.get(usize::from(reverse))?.trace.base_at(index)
    }

    fn set_consensus(&mut self, base: char) {
        self.edit_consensus(|contig| contig.set_base(base));
    }

    fn type_consensus(&mut self, base: char) {
        self.edit_consensus(|contig| {
            contig.set_base(base);
            contig.move_cursor(1);
        });
        self.edit = false;
        self.sync_lanes();
    }

    fn delete_consensus(&mut self) {
        self.edit_consensus(|contig| contig.delete_base());
        self.sync_lanes();
    }

    fn edit_consensus(&mut self, edit: impl FnOnce(&mut Contig)) {
        let Some(before) = self.contig.as_ref().map(|contig| ConsensusStep {
            cells: contig.cells.clone(),
            cursor: contig.cursor,
        }) else {
            return;
        };
        let Some(contig) = &mut self.contig else {
            return;
        };
        edit(contig);
        if contig.cells == before.cells && contig.cursor == before.cursor {
            return;
        }
        self.undo.push(before);
        const LIMIT: usize = 64;
        if self.undo.len() > LIMIT {
            self.undo.drain(0..self.undo.len() - LIMIT);
        }
    }

    fn undo_consensus(&mut self) {
        let Some(previous) = self.undo.pop() else {
            return;
        };
        let Some(contig) = &mut self.contig else {
            return;
        };
        contig.cells = previous.cells;
        let last = contig.len().saturating_sub(1);
        contig.cursor = previous.cursor.min(last);
        self.edit = false;
        self.sync_lanes();
    }

    fn jump_disagreement(&mut self, direction: isize) {
        if let Some(contig) = &mut self.contig {
            contig.jump_disagreement(direction);
        }
        self.sync_lanes();
    }

    fn on_fasta_key(&mut self, key: KeyEvent) {
        let Some(menu) = self.fasta.as_mut() else {
            return;
        };
        match menu.on_key(key) {
            FastaEvent::Stay => {}
            FastaEvent::Quit => self.quit = true,
            FastaEvent::Close => self.fasta = None,
            FastaEvent::Write => self.write_fasta(),
        }
    }

    fn write_fasta(&mut self) {
        let Some(menu) = self.fasta.as_ref() else {
            return;
        };
        let Some(item) = menu.items.get(menu.choice).cloned() else {
            return;
        };
        let record = match item.record {
            FastaRecord::Consensus => self.consensus_record(),
            FastaRecord::Lane(index) => self.lane_record(index),
        };
        let Some((mut header, sequence)) = record else {
            return;
        };
        let file_name = self
            .fasta
            .as_ref()
            .and_then(|menu| menu.written_name.clone())
            .unwrap_or(item.file_name);
        if item.record == FastaRecord::Consensus {
            header = stem(&file_name);
        }
        let path = self.browse_dir.join(&file_name);
        match fasta::write(&path, &header, &sequence) {
            Ok(()) => {
                self.notice = Some(format!("wrote {}", path.display()));
                self.fasta = None;
            }
            Err(err) => {
                if let Some(menu) = &mut self.fasta {
                    menu.error = Some(err);
                }
            }
        }
    }

    fn consensus_record(&mut self) -> Option<(String, String)> {
        let sequence = self.contig.as_ref().map(|contig| contig.sequence())?;
        if sequence.is_empty() || self.lanes.len() < 2 {
            self.fasta_error("the consensus has no bases");
            return None;
        }
        let reverse_was_rc = self
            .contig
            .as_ref()
            .is_some_and(|contig| contig.reverse_was_rc);
        let mut header = format!(
            "{}+{} consensus",
            stem(&self.lanes[0].trace.file_name),
            stem(&self.lanes[1].trace.file_name)
        );
        if reverse_was_rc {
            header.push_str(" rev-comp");
        }
        Some((header, sequence))
    }

    fn lane_record(&mut self, index: usize) -> Option<(String, String)> {
        let sequence = self
            .lanes
            .get(index)
            .and_then(|lane| lane.trace.bases.clone())
            .unwrap_or_default();
        if sequence.is_empty() {
            self.fasta_error("this read has no base calls");
            return None;
        }
        let mut header = stem(&self.lanes[index].trace.file_name);
        if index == 1
            && self
                .contig
                .as_ref()
                .is_some_and(|contig| contig.reverse_was_rc)
        {
            header.push_str(" reverse complement");
        }
        Some((header, sequence))
    }

    fn fasta_error(&mut self, message: &str) {
        if let Some(menu) = &mut self.fasta {
            menu.error = Some(message.to_string());
        }
    }

    fn on_open_key(&mut self, key: KeyEvent) {
        let Some(menu) = self.open.as_mut() else {
            return;
        };
        let event = menu.on_key(key);
        match event {
            OpenEvent::Stay => {}
            OpenEvent::Quit => self.quit = true,
            OpenEvent::Close => {
                if self.lanes.is_empty() {
                    return;
                }
                if let Some(menu) = self.open.take() {
                    self.browse_dir = menu.dir;
                }
            }
            OpenEvent::Open(paths) => self.load_paths(paths),
        }
    }

    fn load_paths(&mut self, paths: Vec<PathBuf>) {
        let mut traces = Vec::with_capacity(paths.len());
        for path in &paths {
            match read_path(path) {
                Ok(trace) => traces.push(trace),
                Err(err) => {
                    if let Some(menu) = &mut self.open {
                        menu.error = Some(err.to_string());
                    }
                    return;
                }
            }
        }
        if traces.is_empty() {
            return;
        }
        self.lanes = pair::arrange(traces)
            .into_iter()
            .map(|(label, trace)| Lane::new(label, trace))
            .collect();
        self.focus = 0;
        self.help = false;
        self.notice = None;
        self.fasta = None;
        self.assemble();
        if let Some(parent) = paths.first().and_then(|path| path.parent())
            && !parent.as_os_str().is_empty()
        {
            self.browse_dir = parent.to_path_buf();
        }
        self.open = None;
    }

    pub fn move_by(&mut self, delta: isize) {
        if self.contig.is_some() {
            if let Some(contig) = &mut self.contig {
                contig.move_cursor(delta);
            }
            self.sync_lanes();
            return;
        }
        if self.lanes.is_empty() {
            return;
        }
        self.lane_mut().move_by(delta);
    }

    pub fn go_start(&mut self) {
        if self.contig.is_some() {
            if let Some(contig) = &mut self.contig {
                contig.go_start();
            }
            self.sync_lanes();
            return;
        }
        if self.lanes.is_empty() {
            return;
        }
        self.lane_mut().go_start();
    }

    pub fn go_end(&mut self) {
        if self.contig.is_some() {
            if let Some(contig) = &mut self.contig {
                contig.go_end();
            }
            self.sync_lanes();
            return;
        }
        if self.lanes.is_empty() {
            return;
        }
        self.lane_mut().go_end();
    }

    pub fn page(&mut self, direction: isize) {
        if self.contig.is_some() {
            let step = self
                .lanes
                .get(self.focus)
                .map(|lane| (lane.window / 2).max(1) as isize)
                .unwrap_or(8);
            self.move_by(direction * step);
            return;
        }
        if self.lanes.is_empty() {
            return;
        }
        self.lane_mut().page(direction);
    }
}

fn place(lane: &mut Lane, index: usize) {
    let bases = lane.trace.base_count();
    if bases == 0 {
        return;
    }
    lane.cursor = index.min(bases - 1);
}

fn is_consensus_base(base: char) -> bool {
    matches!(base.to_ascii_uppercase(), 'A' | 'C' | 'G' | 'T' | 'N')
}

/// First A/C/G/T at Q20 or better. Real traces often start with a run of N.
fn first_trusted(trace: &Trace) -> usize {
    let Some(bases) = trace.bases.as_deref() else {
        return 0;
    };
    let qualities = trace.qualities.as_deref();
    for (index, base) in bases.chars().enumerate() {
        if !matches!(base, 'A' | 'C' | 'G' | 'T') {
            continue;
        }
        let quality = qualities
            .and_then(|values| values.get(index))
            .copied()
            .unwrap_or(0);
        if quality >= 20 {
            return index;
        }
    }
    0
}

fn is_quit(key: &KeyEvent) -> bool {
    match key.code {
        KeyCode::Char('q') | KeyCode::Char('Q') => true,
        KeyCode::Char('c') | KeyCode::Char('C')
            if key.modifiers.contains(KeyModifiers::CONTROL) =>
        {
            true
        }
        KeyCode::Char('\u{3}') => true,
        _ => false,
    }
}

#[cfg(test)]
mod tests {
    use super::{App, Lane};
    use crate::trace::Trace;
    use ratatui::crossterm::event::{KeyCode, KeyEvent, KeyModifiers};
    use std::path::PathBuf;

    fn many(bases: usize) -> Trace {
        Trace {
            file_name: "many.ab1".into(),
            samples_a: vec![1; 8],
            samples_c: vec![1; 8],
            samples_g: vec![1; 8],
            samples_t: vec![1; 8],
            bases: Some("A".repeat(bases)),
            bases_tag: None,
            peak_locations: None,
            peaks_tag: None,
            qualities: Some(vec![30; bases]),
            quality_tag: None,
            channel_order: None,
            channel_order_raw: None,
            data_tag_numbers: vec![],
        }
    }

    #[test]
    fn opens_past_the_leading_n_calls() {
        let mut qualities = vec![4u8; 16];
        qualities[12] = 22;
        let trace = Trace {
            file_name: "real.ab1".into(),
            samples_a: vec![1; 8],
            samples_c: vec![1; 8],
            samples_g: vec![1; 8],
            samples_t: vec![1; 8],
            bases: Some("NNNNNNNNNNNNTNNN".into()),
            bases_tag: None,
            peak_locations: None,
            peaks_tag: None,
            qualities: Some(qualities),
            quality_tag: None,
            channel_order: None,
            channel_order_raw: None,
            data_tag_numbers: vec![],
        };
        assert_eq!(
            App::from_lanes(vec![Lane::new("trace", trace)])
                .lane()
                .cursor,
            12
        );
    }

    #[test]
    fn movement_stays_inside_the_sequence() {
        let mut app = App::from_lanes(vec![Lane::new("trace", many(100))]);
        assert_eq!(app.lane().window, 16);
        app.move_by(-1);
        assert_eq!(app.lane().cursor, 0);
        app.move_by(1);
        assert_eq!(app.lane().cursor, 1);
        app.go_end();
        assert_eq!(app.lane().cursor, 99);
        app.move_by(5);
        assert_eq!(app.lane().cursor, 99);
        let (start, shown) = app.lane().visible_range(80);
        assert_eq!(shown, 16);
        assert_eq!(start, 84);
        assert!(start + shown > app.lane().cursor);
    }

    #[test]
    fn zoom_changes_the_window_and_stops_at_the_ends() {
        let mut app = App::from_lanes(vec![Lane::new("trace", many(100))]);
        app.lane_mut().zoom_in();
        assert_eq!(app.lane().window, 10);
        app.lane_mut().zoom_out();
        app.lane_mut().zoom_out();
        assert_eq!(app.lane().window, 22);
        app.lane_mut().zoom_in();
        while app.lane().window > 8 {
            app.lane_mut().zoom_in();
        }
        assert_eq!(app.lane().window, 8);
        app.lane_mut().zoom_in();
        assert_eq!(app.lane().window, 8);
    }

    fn press(code: KeyCode) -> KeyEvent {
        KeyEvent::new(code, KeyModifiers::NONE)
    }

    #[test]
    fn o_opens_the_menu_and_escape_returns() {
        let mut app = App::from_lanes(vec![Lane::new("trace", many(8))]);
        app.browse_dir = PathBuf::from("/tmp");
        app.on_key(press(KeyCode::Char('o')));
        assert_eq!(
            app.open.as_ref().map(|menu| menu.stage),
            Some(crate::tui::open::Stage::Choose)
        );
        app.on_key(press(KeyCode::Esc));
        assert!(app.open.is_none());
        assert_eq!(app.browse_dir, PathBuf::from("/tmp"));
    }

    #[test]
    fn empty_start_keeps_the_menu_open() {
        let mut app = App::starting(vec![], PathBuf::from("."));
        assert!(app.open.is_some());
        app.on_key(press(KeyCode::Esc));
        assert!(app.open.is_some());
        assert!(!app.quit);
    }

    #[test]
    fn opening_a_named_pair_puts_forward_on_top() {
        let dir = std::env::temp_dir().join(format!("kromast-load-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let bytes =
            std::fs::read(PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("fixtures/mini.ab1"))
                .unwrap();
        let reverse = dir.join("sample_1387R.ab1");
        let forward = dir.join("sample_63F.ab1");
        std::fs::write(&reverse, &bytes).unwrap();
        std::fs::write(&forward, &bytes).unwrap();
        let mut app = App::from_lanes(vec![]);
        app.open = Some(crate::tui::open::OpenMenu::choose(dir.clone()));
        app.load_paths(vec![reverse, forward]);
        assert!(app.open.is_none());
        assert_eq!(app.lanes[0].label, "F");
        assert_eq!(app.lanes[0].trace.file_name, "sample_63F.ab1");
        assert_eq!(app.lanes[1].label, "R");
        assert_eq!(app.lanes[1].trace.file_name, "sample_1387R.ab1");
        let _ = std::fs::remove_dir_all(dir);
    }

    #[test]
    fn consensus_edits_follow_both_chromatograms() {
        let (forward, reverse, expected) = mismatch_pair();
        let mut app = App::from_lanes(vec![Lane::new("F", forward), Lane::new("R", reverse)]);
        let contig = app.contig.as_ref().unwrap();
        assert_eq!(contig.sequence(), expected);
        assert_eq!(app.lanes[0].cursor, contig.cursor);
        app.on_key(press(KeyCode::Char('m')));
        let cursor = app.contig.as_ref().unwrap().cursor;
        assert_eq!(cursor, 20);
        assert_eq!(app.lanes[0].cursor, cursor);
        assert_eq!(app.lanes[1].cursor, cursor);
        app.on_key(press(KeyCode::Char('r')));
        assert_eq!(app.contig.as_ref().unwrap().current_base(), Some('G'));
        app.on_key(press(KeyCode::Char('e')));
        assert!(app.edit);
        app.on_key(press(KeyCode::Char('t')));
        assert!(!app.edit);
        assert_eq!(
            app.contig.as_ref().unwrap().sequence().as_bytes()[20],
            b'T'
        );
        app.on_key(press(KeyCode::Char('x')));
        assert_eq!(app.contig.as_ref().unwrap().len(), 47);
    }

    #[test]
    fn undo_restores_a_typed_base_and_a_deletion() {
        let (forward, reverse, expected) = mismatch_pair();
        let mut app = App::from_lanes(vec![Lane::new("F", forward), Lane::new("R", reverse)]);
        assert_eq!(app.contig.as_ref().unwrap().sequence(), expected);
        app.on_key(press(KeyCode::Char('m')));
        app.on_key(press(KeyCode::Char('r')));
        assert_eq!(
            app.contig.as_ref().unwrap().sequence().as_bytes()[20],
            b'G'
        );
        app.on_key(press(KeyCode::Char('e')));
        app.on_key(press(KeyCode::Char('t')));
        assert_eq!(
            app.contig.as_ref().unwrap().sequence().as_bytes()[20],
            b'T'
        );
        app.on_key(press(KeyCode::Char('x')));
        assert_eq!(app.contig.as_ref().unwrap().len(), 47);
        app.on_key(press(KeyCode::Char('u')));
        assert_eq!(
            app.contig.as_ref().unwrap().sequence().as_bytes()[20],
            b'T'
        );
        app.on_key(press(KeyCode::Char('u')));
        let contig = app.contig.as_ref().unwrap();
        assert_eq!(contig.sequence().as_bytes()[20], b'G');
        assert_eq!(contig.cursor, 20);
        assert_eq!(app.lanes[0].cursor, 20);
        app.on_key(press(KeyCode::Char('u')));
        assert_eq!(app.contig.as_ref().unwrap().sequence(), expected);
        app.on_key(press(KeyCode::Right));
        let cursor = app.contig.as_ref().unwrap().cursor;
        app.on_key(press(KeyCode::Char('u')));
        assert_eq!(app.contig.as_ref().unwrap().cursor, cursor);
        assert_eq!(app.contig.as_ref().unwrap().sequence(), expected);
    }

    fn mismatch_pair() -> (Trace, Trace, String) {
        const PATTERN: &[u8] = b"AAGTCGCTAGCATTCGGACT";
        let expected: String = (0..48)
            .map(|index| PATTERN[index % PATTERN.len()] as char)
            .collect();
        let mut reverse_bases = expected.clone();
        reverse_bases.replace_range(20..21, "G");
        if reverse_bases.as_bytes()[20] == expected.as_bytes()[20] {
            reverse_bases.replace_range(20..21, "A");
        }
        let mut forward = many(48);
        forward.file_name = "sample_63F.ab1".into();
        forward.bases = Some(expected.clone());
        forward.qualities = Some(vec![40; 48]);
        let mut reverse = many(48);
        reverse.file_name = "sample_1387R.ab1".into();
        reverse.bases = Some(reverse_bases);
        let mut reverse_q = vec![40; 48];
        reverse_q[20] = 10;
        reverse.qualities = Some(reverse_q);
        (forward, reverse, expected)
    }

    #[test]
    fn w_writes_the_edited_consensus() {
        let dir = std::env::temp_dir().join(format!("kromast-fasta-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let (forward, reverse, _) = mismatch_pair();
        let mut app = App::from_lanes(vec![Lane::new("F", forward), Lane::new("R", reverse)]);
        app.browse_dir = dir.clone();
        app.contig.as_mut().unwrap().set_base('N');
        app.on_key(press(KeyCode::Char('w')));
        assert_eq!(app.fasta.as_ref().unwrap().items[0].label, "consensus");
        app.on_key(press(KeyCode::Enter));
        assert!(app.fasta.as_ref().unwrap().naming);
        for ch in ['A', 'W', '-', '1'] {
            app.on_key(press(KeyCode::Char(ch)));
        }
        app.on_key(press(KeyCode::Enter));
        assert!(app.fasta.is_none());
        let text = std::fs::read_to_string(dir.join("AW-1.fasta")).unwrap();
        assert!(text.starts_with(">AW-1\n"), "{text}");
        assert!(text.contains('N'), "{text}");
        let _ = std::fs::remove_dir_all(dir);
    }

    #[test]
    fn a_bad_file_stays_on_the_menu() {
        let mut app = App::from_lanes(vec![]);
        let missing = PathBuf::from("missing-trace.ab1");
        app.open = Some(crate::tui::open::OpenMenu::choose(PathBuf::from(".")));
        app.load_paths(vec![missing]);
        assert!(app.lanes.is_empty());
        assert!(app.open.as_ref().unwrap().error.is_some());
    }
}
