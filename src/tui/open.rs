//! Menu for opening one chromatogram, or a forward and reverse pair.

use std::cmp::Ordering;
use std::path::{Path, PathBuf};

use ratatui::crossterm::event::{KeyCode, KeyEvent, KeyEventKind, KeyModifiers};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Stage {
    Choose,
    Browse,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum OpenKind {
    One,
    Pair,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ItemKind {
    Parent,
    Dir,
    File,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct DirItem {
    pub name: String,
    pub path: PathBuf,
    pub kind: ItemKind,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum OpenEvent {
    Stay,
    Close,
    Quit,
    Open(Vec<PathBuf>),
}

pub struct OpenMenu {
    pub stage: Stage,
    pub kind: OpenKind,
    pub choice: usize,
    pub dir: PathBuf,
    pub items: Vec<DirItem>,
    pub cursor: usize,
    pub marked: Vec<PathBuf>,
    pub error: Option<String>,
}

impl OpenMenu {
    pub fn choose(dir: PathBuf) -> Self {
        Self {
            stage: Stage::Choose,
            kind: OpenKind::One,
            choice: 0,
            dir,
            items: Vec::new(),
            cursor: 0,
            marked: Vec::new(),
            error: None,
        }
    }

    pub fn on_key(&mut self, key: KeyEvent) -> OpenEvent {
        if !matches!(key.kind, KeyEventKind::Press | KeyEventKind::Repeat) {
            return OpenEvent::Stay;
        }
        if is_quit(&key) {
            return OpenEvent::Quit;
        }
        match self.stage {
            Stage::Choose => self.on_choose(key),
            Stage::Browse => self.on_browse(key),
        }
    }

    fn on_choose(&mut self, key: KeyEvent) -> OpenEvent {
        match key.code {
            KeyCode::Up | KeyCode::Char('k') => self.choice = 0,
            KeyCode::Down | KeyCode::Char('j') => self.choice = 1,
            KeyCode::Enter => {
                self.kind = if self.choice == 0 {
                    OpenKind::One
                } else {
                    OpenKind::Pair
                };
                self.stage = Stage::Browse;
                self.marked.clear();
                self.cursor = 0;
                self.error = None;
                self.refresh();
            }
            KeyCode::Esc => return OpenEvent::Close,
            _ => {}
        }
        OpenEvent::Stay
    }

    fn on_browse(&mut self, key: KeyEvent) -> OpenEvent {
        match key.code {
            KeyCode::Up | KeyCode::Char('k') => self.move_cursor(-1),
            KeyCode::Down | KeyCode::Char('j') => self.move_cursor(1),
            KeyCode::PageUp => self.move_cursor(-8),
            KeyCode::PageDown => self.move_cursor(8),
            KeyCode::Home | KeyCode::Char('g') => self.move_cursor(isize::MIN),
            KeyCode::End | KeyCode::Char('G') => self.move_cursor(isize::MAX),
            KeyCode::Left | KeyCode::Backspace => self.go_parent(),
            KeyCode::Enter => return self.activate(),
            KeyCode::Char(' ') if self.kind == OpenKind::Pair => self.toggle_mark(),
            KeyCode::Esc => {
                self.stage = Stage::Choose;
                self.error = None;
            }
            _ => {}
        }
        OpenEvent::Stay
    }

    pub fn refresh(&mut self) {
        match list_dir(&self.dir) {
            Ok(items) => {
                self.items = items;
                if self.items.is_empty() {
                    self.cursor = 0;
                } else if self.cursor >= self.items.len() {
                    self.cursor = self.items.len() - 1;
                }
            }
            Err(err) => {
                self.error = Some(err);
                self.items = parent_item(&self.dir).into_iter().collect();
                self.cursor = 0;
            }
        }
    }

    fn move_cursor(&mut self, delta: isize) {
        self.error = None;
        if self.items.is_empty() {
            self.cursor = 0;
            return;
        }
        let last = self.items.len() - 1;
        if delta == isize::MAX {
            self.cursor = last;
            return;
        }
        if delta == isize::MIN {
            self.cursor = 0;
            return;
        }
        let next = self.cursor as isize + delta;
        self.cursor = next.clamp(0, last as isize) as usize;
    }

    fn go_parent(&mut self) {
        let Some(parent) = self.dir.parent() else {
            return;
        };
        if parent.as_os_str().is_empty() {
            return;
        }
        let previous = self.dir.clone();
        self.dir = parent.to_path_buf();
        self.error = None;
        self.refresh();
        if let Some(index) = self.items.iter().position(|item| item.path == previous) {
            self.cursor = index;
        }
    }

    fn activate(&mut self) -> OpenEvent {
        let Some(item) = self.items.get(self.cursor).cloned() else {
            return OpenEvent::Stay;
        };
        match item.kind {
            ItemKind::Parent | ItemKind::Dir => {
                self.dir = item.path;
                self.cursor = 0;
                self.error = None;
                self.refresh();
                OpenEvent::Stay
            }
            ItemKind::File if self.kind == OpenKind::One => OpenEvent::Open(vec![item.path]),
            ItemKind::File if self.marked.len() == 2 => OpenEvent::Open(self.marked.clone()),
            ItemKind::File => {
                self.error = Some("mark two traces with space".to_string());
                OpenEvent::Stay
            }
        }
    }

    fn toggle_mark(&mut self) {
        let Some(item) = self.items.get(self.cursor) else {
            return;
        };
        if item.kind != ItemKind::File {
            return;
        }
        let path = item.path.clone();
        if let Some(index) = self.marked.iter().position(|marked| marked == &path) {
            self.marked.remove(index);
            self.error = None;
            return;
        }
        if self.marked.len() >= 2 {
            self.error = Some("a pair is two traces".to_string());
            return;
        }
        self.marked.push(path);
        self.error = None;
    }
}

pub fn list_dir(dir: &Path) -> Result<Vec<DirItem>, String> {
    let mut items = parent_item(dir).into_iter().collect::<Vec<_>>();
    if items.is_empty() {
        items.extend(drive_items(dir));
    }
    let read =
        std::fs::read_dir(dir).map_err(|err| format!("cannot read {}: {err}", dir.display()))?;
    let mut dirs = Vec::new();
    let mut files = Vec::new();
    for entry in read {
        let entry = entry.map_err(|err| err.to_string())?;
        let name = entry.file_name().to_string_lossy().into_owned();
        if name.starts_with('.') {
            continue;
        }
        let path = entry.path();
        if path.is_dir() {
            dirs.push(DirItem {
                name,
                path,
                kind: ItemKind::Dir,
            });
        } else if path.is_file() && is_trace(&name) {
            files.push(DirItem {
                name,
                path,
                kind: ItemKind::File,
            });
        }
    }
    dirs.sort_by(by_name);
    files.sort_by(by_name);
    items.extend(dirs);
    items.extend(files);
    Ok(items)
}

fn parent_item(dir: &Path) -> Option<DirItem> {
    let parent = dir.parent()?;
    if parent.as_os_str().is_empty() {
        return None;
    }
    Some(DirItem {
        name: "..".to_string(),
        path: parent.to_path_buf(),
        kind: ItemKind::Parent,
    })
}

fn by_name(left: &DirItem, right: &DirItem) -> Ordering {
    left.name
        .to_ascii_lowercase()
        .cmp(&right.name.to_ascii_lowercase())
}

fn is_trace(name: &str) -> bool {
    let lower = name.to_ascii_lowercase();
    lower.ends_with(".ab1") || lower.ends_with(".abi")
}

/// At `C:\` there is no parent directory. Offer the other letters so the menu
/// can leave that drive. Unix roots stay as they are.
fn drive_items(dir: &Path) -> Vec<DirItem> {
    #[cfg(windows)]
    {
        if !is_drive_root(dir) {
            return Vec::new();
        }
        let mask = unsafe { GetLogicalDrives() };
        let mut drives = Vec::new();
        for index in 0..26 {
            if mask & (1 << index) == 0 {
                continue;
            }
            let letter = char::from(b'A' + index);
            drives.push(DirItem {
                name: format!("{letter}:"),
                path: PathBuf::from(format!("{letter}:\\")),
                kind: ItemKind::Dir,
            });
        }
        return drives;
    }
    #[cfg(not(windows))]
    {
        let _ = dir;
        Vec::new()
    }
}

#[cfg(windows)]
fn is_drive_root(dir: &Path) -> bool {
    use std::path::Component;
    let mut components = dir.components();
    matches!(components.next(), Some(Component::Prefix(_)))
        && matches!(components.next(), Some(Component::RootDir))
        && components.next().is_none()
}

#[cfg(windows)]
#[link(name = "kernel32")]
unsafe extern "system" {
    fn GetLogicalDrives() -> u32;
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
    use super::{ItemKind, OpenEvent, OpenKind, OpenMenu, Stage, list_dir};
    use ratatui::crossterm::event::{KeyCode, KeyEvent, KeyModifiers};
    use std::fs;
    use std::path::PathBuf;
    use std::sync::atomic::{AtomicU64, Ordering};
    use std::time::{SystemTime, UNIX_EPOCH};

    fn scratch(label: &str) -> PathBuf {
        static NEXT: AtomicU64 = AtomicU64::new(0);
        let tick = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .map(|duration| duration.as_nanos())
            .unwrap_or(0);
        let n = NEXT.fetch_add(1, Ordering::Relaxed);
        let dir = std::env::temp_dir().join(format!("kromast-open-{label}-{tick}-{n}"));
        fs::create_dir_all(&dir).unwrap();
        dir
    }

    fn key(code: KeyCode) -> KeyEvent {
        KeyEvent::new(code, KeyModifiers::NONE)
    }

    #[test]
    fn lists_traces_and_skips_other_names() {
        let dir = scratch("list");
        fs::write(dir.join("b.ABI"), b"x").unwrap();
        fs::write(dir.join("a.ab1"), b"x").unwrap();
        fs::write(dir.join("notes.fasta"), b"x").unwrap();
        fs::create_dir(dir.join("nested")).unwrap();
        let items = list_dir(&dir).unwrap();
        let names: Vec<_> = items.iter().map(|item| item.name.as_str()).collect();
        assert_eq!(names.first().copied(), Some(".."));
        assert!(names.contains(&"nested"));
        assert!(names.contains(&"a.ab1"));
        assert!(names.contains(&"b.ABI"));
        assert!(!names.iter().any(|name| name.contains("fasta")));
        let files: Vec<_> = items
            .iter()
            .filter(|item| item.kind == ItemKind::File)
            .map(|item| item.name.as_str())
            .collect();
        assert_eq!(files, ["a.ab1", "b.ABI"]);
        let _ = fs::remove_dir_all(dir);
    }

    #[test]
    fn one_trace_opens_the_highlighted_file() {
        let dir = scratch("one");
        fs::write(dir.join("only.ab1"), b"x").unwrap();
        let mut menu = OpenMenu::choose(dir.clone());
        assert_eq!(menu.on_key(key(KeyCode::Enter)), OpenEvent::Stay);
        assert_eq!(menu.stage, Stage::Browse);
        menu.move_cursor(1);
        match menu.on_key(key(KeyCode::Enter)) {
            OpenEvent::Open(paths) => assert_eq!(paths, vec![dir.join("only.ab1")]),
            other => panic!("expected open, got {other:?}"),
        }
        let _ = fs::remove_dir_all(dir);
    }

    #[test]
    fn pair_opens_after_two_marks() {
        let dir = scratch("pair");
        fs::write(dir.join("forward_63F.ab1"), b"x").unwrap();
        fs::write(dir.join("reverse_1387R.ab1"), b"x").unwrap();
        let mut menu = OpenMenu::choose(dir.clone());
        menu.on_key(key(KeyCode::Down));
        menu.on_key(key(KeyCode::Enter));
        assert_eq!(menu.kind, OpenKind::Pair);
        menu.move_cursor(1);
        assert_eq!(menu.on_key(key(KeyCode::Char(' '))), OpenEvent::Stay);
        assert_eq!(menu.on_key(key(KeyCode::Enter)), OpenEvent::Stay);
        assert!(menu.error.as_deref().unwrap().contains("two"));
        menu.move_cursor(1);
        menu.on_key(key(KeyCode::Char(' ')));
        match menu.on_key(key(KeyCode::Enter)) {
            OpenEvent::Open(paths) => {
                assert_eq!(
                    paths,
                    vec![dir.join("forward_63F.ab1"), dir.join("reverse_1387R.ab1")]
                );
            }
            other => panic!("expected open, got {other:?}"),
        }
        let _ = fs::remove_dir_all(dir);
    }

    #[test]
    fn escape_returns_to_the_choice_then_closes() {
        let dir = scratch("esc");
        let mut menu = OpenMenu::choose(dir.clone());
        menu.on_key(key(KeyCode::Enter));
        assert_eq!(menu.stage, Stage::Browse);
        assert_eq!(menu.on_key(key(KeyCode::Esc)), OpenEvent::Stay);
        assert_eq!(menu.stage, Stage::Choose);
        assert_eq!(menu.on_key(key(KeyCode::Esc)), OpenEvent::Close);
        let _ = fs::remove_dir_all(dir);
    }
}
