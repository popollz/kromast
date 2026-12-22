use ratatui::Frame;
use ratatui::layout::{Constraint, Layout, Rect};
use ratatui::style::{Color, Modifier, Style};
use ratatui::symbols::Marker;
use ratatui::text::{Line, Span};
use ratatui::widgets::canvas::{self, Canvas};
use ratatui::widgets::{Block, Borders, Clear, Paragraph};

use crate::contig::Contig;
use crate::trace::{peak_fraction, resample, sample_window};
use crate::tui::app::{App, Lane};
use crate::tui::fasta::FastaMenu;
use crate::tui::open::{DirItem, ItemKind, OpenKind, OpenMenu, Stage};

const ACCENT: Color = Color::Rgb(120, 200, 255);
const DIM: Color = Color::Rgb(120, 120, 130);
const CURSOR: Color = Color::Rgb(186, 192, 204);
const WINDOW_BG: Color = Color::Rgb(28, 32, 40);
const COLOR_A: Color = Color::Rgb(90, 210, 130);
const COLOR_C: Color = Color::Rgb(90, 170, 255);
const COLOR_G: Color = Color::Rgb(240, 200, 80);
const COLOR_T: Color = Color::Rgb(240, 100, 110);

pub fn draw(frame: &mut Frame, app: &App) {
    let area = frame.area();
    if let Some(menu) = &app.open
        && menu.stage == Stage::Browse
    {
        draw_browser(frame, area, menu);
        return;
    }
    if app.lanes.is_empty() {
        welcome(frame, area);
    } else {
        let rows = Layout::vertical([
            Constraint::Length(1),
            Constraint::Min(6),
            Constraint::Length(1),
        ])
        .split(area);
        header(frame, rows[0], app);
        body(frame, rows[1], app);
        footer(
            frame,
            rows[2],
            app.lanes.len() > 1,
            app.contig.is_some(),
            app.notice.as_deref().or(app.contig_error.as_deref()),
        );
    }
    if let Some(menu) = &app.open
        && menu.stage == Stage::Choose
    {
        chooser_overlay(frame, area, menu, !app.lanes.is_empty());
    }
    if let Some(menu) = &app.fasta {
        fasta_overlay(frame, area, menu);
    }
    if app.help {
        help_overlay(frame, area);
    }
}

fn header(frame: &mut Frame, area: Rect, app: &App) {
    if app.contig.is_some() {
        contig_header(frame, area, app);
        return;
    }
    let width = area.width as usize;
    let lane = app.lane();
    let bases = lane.trace.base_count();
    let name = if app.lanes.len() > 1 {
        format!("{}  {}", lane.label, lane.trace.file_name)
    } else {
        lane.trace.file_name.clone()
    };
    let name_room = width.saturating_sub(48).max(4);
    let left = format!(" kromast  {}", ellipsize(&name, name_room));

    let mut right_len = 0usize;
    let mut right = Vec::new();
    if bases > 0 {
        let position = format!(" {}/{}  ", lane.cursor + 1, bases);
        right_len += position.chars().count();
        right.push(Span::styled(position, Style::new().fg(DIM)));
        if let Some(base) = lane.trace.base_at(lane.cursor) {
            right_len += 2;
            right.push(Span::styled(
                base.to_string(),
                Style::new()
                    .fg(base_color(base))
                    .add_modifier(Modifier::BOLD),
            ));
            right.push(Span::raw(" "));
        }
        if let Some(quality) = lane.trace.quality_at(lane.cursor) {
            let text = format!("Q{quality}  ");
            right_len += text.chars().count();
            right.push(Span::styled(text, Style::new().fg(quality_color(quality))));
        }
    }
    if let Some(stats) = lane.trace.quality_stats() {
        let text = format!(
            "Q20 {}%  Q30 {}% ",
            percent(stats.q20, stats.len),
            percent(stats.q30, stats.len)
        );
        right_len += text.chars().count();
        right.push(Span::styled(text, Style::new().fg(DIM)));
    }

    let pad = width.saturating_sub(left.chars().count() + right_len);
    let mut spans = vec![Span::styled(
        left,
        Style::new().fg(ACCENT).add_modifier(Modifier::BOLD),
    )];
    spans.push(Span::raw(" ".repeat(pad)));
    spans.extend(right);
    frame.render_widget(Paragraph::new(Line::from(spans)), area);
}

fn body(frame: &mut Frame, area: Rect, app: &App) {
    if app.contig.is_some() {
        contig_body(frame, area, app);
        return;
    }
    let count = app.lanes.len().max(1);
    let paired = count > 1;
    let inner_w = area.width.saturating_sub(2) as usize;
    let min_lane = if paired { 8 } else { 13 };
    let seq_cap = if paired { 4 } else { usize::MAX };
    let lane_floor = (min_lane as u16).saturating_mul(count as u16);
    let seq_room = area
        .height
        .saturating_sub(lane_floor.min(area.height.saturating_sub(3)));
    let needed = sequence_rows(app.lane().trace.base_count(), inner_w, seq_cap);
    let seq_lines = needed.clamp(1, seq_room.saturating_sub(2).max(1));
    let seq_h = seq_lines
        .saturating_add(2)
        .min(seq_room.max(3))
        .min(area.height);
    let lanes_room = area.height.saturating_sub(seq_h);
    let each = (lanes_room / count as u16).max(1);
    let extra = lanes_room % count as u16;
    let mut constraints: Vec<Constraint> = (0..count)
        .map(|index| {
            let bonus = u16::from(index < extra as usize);
            Constraint::Length(each + bonus)
        })
        .collect();
    constraints.push(Constraint::Length(seq_h));
    constraints.push(Constraint::Min(0));
    let rows = Layout::vertical(constraints).split(area);
    let show_name = paired;
    for (index, lane) in app.lanes.iter().enumerate() {
        draw_lane(
            frame,
            rows[index],
            lane,
            show_name,
            index == app.focus,
            false,
        );
    }
    draw_read(frame, rows[count], app.lane(), paired);
}

fn sequence_rows(bases: usize, width: usize, max_rows: usize) -> u16 {
    if bases == 0 || width == 0 {
        return 1;
    }
    bases.div_ceil(width).clamp(1, max_rows) as u16
}

fn draw_lane(
    frame: &mut Frame,
    area: Rect,
    lane: &Lane,
    show_name: bool,
    focused: bool,
    rev_comp: bool,
) {
    let width = area.width.saturating_sub(2) as usize;
    let (start, shown) = lane.visible_range(width);
    let block = Block::default()
        .borders(Borders::ALL)
        .border_style(Style::new().fg(if focused { ACCENT } else { DIM }))
        .title(lane_title(lane, shown, show_name, rev_comp));
    let inner = block.inner(area);
    frame.render_widget(block, area);
    if inner.width == 0 || inner.height == 0 {
        return;
    }

    let rows = Layout::vertical([
        Constraint::Min(1),
        Constraint::Length(1),
        Constraint::Length(1),
    ])
    .split(inner);

    draw_plot(frame, rows[0], lane, start, shown);
    draw_track(frame, rows[1], lane, start, shown, Track::Quality);
    draw_track(frame, rows[2], lane, start, shown, Track::Bases);
}

fn draw_plot(frame: &mut Frame, area: Rect, lane: &Lane, start: usize, shown: usize) {
    if area.width == 0 || area.height == 0 {
        return;
    }
    let trace = &lane.trace;
    if trace.sample_count() == 0 {
        frame.render_widget(
            Paragraph::new(Span::styled(
                "This file has no trace samples.",
                Style::new().fg(DIM),
            )),
            area,
        );
        return;
    }

    let (sample_start, sample_end) = sample_window(trace, start, shown);
    let buckets = (area.width as usize).saturating_mul(2).max(2);
    let mut series = vec![
        (
            resample(&trace.samples_a, sample_start, sample_end, buckets),
            COLOR_A,
        ),
        (
            resample(&trace.samples_c, sample_start, sample_end, buckets),
            COLOR_C,
        ),
        (
            resample(&trace.samples_g, sample_start, sample_end, buckets),
            COLOR_G,
        ),
        (
            resample(&trace.samples_t, sample_start, sample_end, buckets),
            COLOR_T,
        ),
    ];
    series.sort_by_key(|(points, _)| points.iter().map(|point| point.1).max().unwrap_or(0));
    let points = series.iter().map(|(pts, _)| pts.len()).max().unwrap_or(0);
    if points == 0 {
        return;
    }
    let peak = series
        .iter()
        .flat_map(|(pts, _)| pts.iter().map(|point| point.1))
        .max()
        .unwrap_or(1);
    let y_max = (f64::from(peak) * 1.05).max(1.0);
    let x_max = points as f64;
    let cursor_x = if shown == 0 || lane.cursor < start {
        None
    } else {
        Some(peak_fraction(trace, lane.cursor, sample_start, sample_end) * x_max)
    };

    let canvas = Canvas::default()
        .marker(Marker::Braille)
        .x_bounds([0.0, x_max])
        .y_bounds([0.0, y_max])
        .paint(move |ctx| {
            for (points, color) in &series {
                draw_series(ctx, points, *color, y_max * 0.08);
            }
            if let Some(x) = cursor_x {
                ctx.draw(&canvas::Line {
                    x1: x,
                    y1: 0.0,
                    x2: x,
                    y2: y_max,
                    color: CURSOR,
                });
            }
        });
    frame.render_widget(canvas, area);
}

fn draw_series(ctx: &mut canvas::Context<'_>, points: &[(f64, u16)], color: Color, floor: f64) {
    if points.len() >= 2 {
        for pair in points.windows(2) {
            let y1 = f64::from(pair[0].1);
            let y2 = f64::from(pair[1].1);
            if y1 < floor && y2 < floor {
                continue;
            }
            ctx.draw(&canvas::Line {
                x1: pair[0].0,
                y1,
                x2: pair[1].0,
                y2,
                color,
            });
        }
        return;
    }
    if let Some((x, y)) = points.first() {
        let coords = [(*x, f64::from(*y))];
        ctx.draw(&canvas::Points {
            coords: &coords,
            color,
        });
    }
}

#[derive(Clone, Copy)]
enum Track {
    Quality,
    Bases,
}

fn draw_track(
    frame: &mut Frame,
    area: Rect,
    lane: &Lane,
    start: usize,
    shown: usize,
    track: Track,
) {
    if area.width == 0 {
        return;
    }
    let width = area.width as usize;
    if shown == 0 {
        if matches!(track, Track::Bases) {
            frame.render_widget(
                Paragraph::new(Span::styled("(no basecalls)", Style::new().fg(DIM))),
                area,
            );
        }
        return;
    }

    let (sample_start, sample_end) = sample_window(&lane.trace, start, shown);
    let mut marks = Vec::new();
    for offset in 0..shown {
        let index = start + offset;
        let Some(base) = lane.trace.base_at(index) else {
            continue;
        };
        let col = column_at(
            peak_fraction(&lane.trace, index, sample_start, sample_end),
            width,
        );
        let selected = index == lane.cursor;
        let (glyph, style) = match track {
            Track::Bases => (base, letter_style(base, selected)),
            Track::Quality => match lane.trace.quality_at(index) {
                Some(quality) => (
                    quality_glyph(quality),
                    quality_style(base, quality, selected),
                ),
                None => ('·', Style::new().fg(DIM)),
            },
        };
        marks.push((col, glyph, style, selected));
    }
    if let Some(position) = marks.iter().position(|mark| mark.3) {
        let selected = marks.remove(position);
        marks.push(selected);
    }
    let line = render_marks(width, &marks);
    frame.render_widget(Paragraph::new(line), area);
}

fn render_marks(width: usize, marks: &[(usize, char, Style, bool)]) -> Line<'static> {
    let mut cells = vec![(' ', Style::new()); width];
    for (col, glyph, style, _) in marks {
        if *col < width {
            cells[*col] = (*glyph, *style);
        }
    }
    let mut spans = Vec::new();
    let mut index = 0;
    while index < cells.len() {
        let style = cells[index].1;
        let mut text = String::new();
        while index < cells.len() && cells[index].1 == style {
            text.push(cells[index].0);
            index += 1;
        }
        spans.push(Span::styled(text, style));
    }
    Line::from(spans)
}

fn draw_read(frame: &mut Frame, area: Rect, lane: &Lane, paired: bool) {
    let bases = lane.trace.base_count();
    let title = if bases == 0 {
        " sequence ".to_string()
    } else if paired {
        format!(" {} sequence · {bases} bp ", lane.label)
    } else {
        format!(" sequence · {bases} bp ")
    };
    let block = Block::default()
        .borders(Borders::ALL)
        .border_style(Style::new().fg(DIM))
        .title(title);
    let inner = block.inner(area);
    frame.render_widget(block, area);
    if inner.width == 0 || inner.height == 0 {
        return;
    }
    let Some(text) = lane.trace.bases.as_deref() else {
        frame.render_widget(
            Paragraph::new(Span::styled("(no basecalls)", Style::new().fg(DIM))),
            inner,
        );
        return;
    };
    let chars: Vec<char> = text.chars().collect();
    if chars.is_empty() {
        return;
    }
    let cols = inner.width as usize;
    let rows = inner.height as usize;
    let line_count = chars.len().div_ceil(cols).max(1);
    let cursor_line = lane.cursor / cols;
    let first = cursor_line
        .saturating_sub(rows / 2)
        .min(line_count.saturating_sub(rows.min(line_count)));
    let window = lane.visible_range(cols);
    let mut lines = Vec::new();
    for row in 0..rows {
        let line_index = first + row;
        if line_index >= line_count {
            break;
        }
        let start = line_index * cols;
        lines.push(sequence_line(&chars, start, cols, lane, window));
    }
    frame.render_widget(Paragraph::new(lines), inner);
}

fn sequence_line(
    chars: &[char],
    start: usize,
    cols: usize,
    lane: &Lane,
    window: (usize, usize),
) -> Line<'static> {
    let (window_start, shown) = window;
    let mut spans = Vec::new();
    let end = (start + cols).min(chars.len());
    for (offset, base) in chars[start..end].iter().copied().enumerate() {
        let index = start + offset;
        let mut style = Style::new().fg(base_color(base));
        if shown > 0 && (window_start..window_start + shown).contains(&index) {
            style = style.bg(WINDOW_BG);
        }
        if index == lane.cursor {
            style = style.add_modifier(Modifier::REVERSED | Modifier::BOLD);
        }
        spans.push(Span::styled(base.to_string(), style));
    }
    Line::from(spans)
}

fn footer(frame: &mut Frame, area: Rect, paired: bool, contig: bool, notice: Option<&str>) {
    let keys = if contig {
        " w fasta   o open   f/r   e type   x del   u undo   m next   tab lane   ? help   q quit "
    } else if paired {
        " w fasta   o open   left/right base   tab lane   [ ] page   +/- zoom   ? help   q quit "
    } else {
        " w fasta   o open   left/right base   [ ] page   +/- zoom   g/G ends   ? help   q quit "
    };
    let text = match notice {
        Some(notice) => format!(" {notice}   {keys}"),
        None => keys.to_string(),
    };
    let style = if notice.is_some() {
        Style::new().fg(ACCENT)
    } else {
        Style::new().fg(DIM)
    };
    frame.render_widget(
        Paragraph::new(Span::styled(ellipsize(&text, area.width as usize), style)),
        area,
    );
}

fn help_overlay(frame: &mut Frame, area: Rect) {
    let entries = [
        ("o", "open one trace or a pair"),
        ("w", "write FASTA for the trace or contig"),
        ("left right h l", "move the read or consensus"),
        ("tab", "switch forward / reverse"),
        ("f r", "consensus takes that read"),
        ("e then acgtn", "type the consensus base"),
        ("n", "set the consensus base to N"),
        ("x bksp del", "delete the consensus base"),
        ("u ctrl-z", "undo the last consensus edit"),
        ("m M", "next or previous mismatch"),
        ("home end g G", "first / last base"),
        ("pgup pgdn [ ]", "page by half the window"),
        ("+ -", "zoom in / out"),
        ("?", "toggle this help"),
        ("q esc ctrl-c", "quit"),
    ];
    let height = entries.len() as u16 + 6;
    let popup = centered(area, 56, height);
    frame.render_widget(Clear, popup);
    let mut lines = vec![
        Line::from(Span::styled(
            "kromast — keys",
            Style::new().fg(ACCENT).add_modifier(Modifier::BOLD),
        )),
        Line::from(""),
    ];
    for (key, desc) in entries {
        lines.push(Line::from(vec![
            Span::styled(format!("{key:<16}"), Style::new().fg(Color::Yellow)),
            Span::raw(desc),
        ]));
    }
    lines.push(Line::from(""));
    lines.push(Line::from(Span::styled(
        "any other key closes this help",
        Style::new().fg(DIM),
    )));
    frame.render_widget(
        Paragraph::new(lines).block(
            Block::default()
                .borders(Borders::ALL)
                .border_style(Style::new().fg(ACCENT))
                .title(" help "),
        ),
        popup,
    );
}

fn lane_title(lane: &Lane, shown: usize, show_name: bool, rev_comp: bool) -> Line<'static> {
    let orient = if rev_comp { " rev-comp" } else { "" };
    let name = if show_name {
        format!(
            " {} · {}{orient} ",
            lane.label,
            ellipsize(&lane.trace.file_name, 24)
        )
    } else {
        format!(" {} ", lane.label)
    };
    let label = if shown == 0 {
        format!("{name}· no basecalls  ")
    } else {
        format!("{name}· {shown} bases  ")
    };
    Line::from(vec![
        Span::raw(label),
        Span::styled("A", Style::new().fg(COLOR_A)),
        Span::raw(" "),
        Span::styled("C", Style::new().fg(COLOR_C)),
        Span::raw(" "),
        Span::styled("G", Style::new().fg(COLOR_G)),
        Span::raw(" "),
        Span::styled("T", Style::new().fg(COLOR_T)),
        Span::raw(" "),
    ])
}

fn column_at(fraction: f64, width: usize) -> usize {
    if width == 0 {
        return 0;
    }
    let col = (fraction.clamp(0.0, 1.0) * width as f64).floor() as usize;
    col.min(width - 1)
}

fn letter_style(base: char, selected: bool) -> Style {
    let mut style = Style::new().fg(base_color(base));
    if selected {
        style = style.add_modifier(Modifier::REVERSED | Modifier::BOLD);
    }
    style
}

fn quality_style(base: char, quality: u8, selected: bool) -> Style {
    let color = if quality < 20 {
        Color::Rgb(110, 110, 120)
    } else {
        base_color(base)
    };
    let mut style = Style::new().fg(color);
    if selected {
        style = style.add_modifier(Modifier::REVERSED | Modifier::BOLD);
    }
    style
}

fn quality_glyph(quality: u8) -> char {
    match quality {
        40.. => '▇',
        30.. => '▆',
        20.. => '▅',
        10.. => '▃',
        _ => '▂',
    }
}

fn base_color(base: char) -> Color {
    match base {
        'A' | 'a' => COLOR_A,
        'C' | 'c' => COLOR_C,
        'G' | 'g' => COLOR_G,
        'T' | 't' | 'U' | 'u' => COLOR_T,
        _ => Color::Rgb(150, 150, 160),
    }
}

fn quality_color(quality: u8) -> Color {
    if quality >= 30 {
        COLOR_A
    } else if quality >= 20 {
        COLOR_G
    } else {
        COLOR_T
    }
}

fn percent(part: usize, whole: usize) -> u64 {
    if whole == 0 {
        0
    } else {
        (part as f64 * 100.0 / whole as f64).round() as u64
    }
}

fn ellipsize_end(text: &str, max: usize) -> String {
    let count = text.chars().count();
    if count <= max {
        return text.to_string();
    }
    if max == 0 {
        return String::new();
    }
    let keep = max - 1;
    let tail: String = text.chars().skip(count - keep).collect();
    format!("…{tail}")
}

fn ellipsize(text: &str, max: usize) -> String {
    if text.chars().count() <= max {
        return text.to_string();
    }
    if max == 0 {
        return String::new();
    }
    let keep = max - 1;
    let trimmed: String = text.chars().take(keep).collect();
    format!("{trimmed}…")
}

fn centered(area: Rect, width: u16, height: u16) -> Rect {
    let width = width.min(area.width);
    let height = height.min(area.height);
    let x = area.x + area.width.saturating_sub(width) / 2;
    let y = area.y + area.height.saturating_sub(height) / 2;
    Rect::new(x, y, width, height)
}

fn contig_header(frame: &mut Frame, area: Rect, app: &App) {
    let width = area.width as usize;
    let Some(contig) = &app.contig else {
        return;
    };
    let left = if app.edit {
        " kromast  type a c g t n".to_string()
    } else if contig.reverse_was_rc {
        " kromast  contig  rev-comp".to_string()
    } else {
        " kromast  contig".to_string()
    };
    let mut right = Vec::new();
    let mut right_len = 0usize;
    if let Some(base) = contig.current_base() {
        let position = format!(" {}/{}  ", contig.cursor + 1, contig.len().max(1));
        right_len += position.chars().count();
        right.push(Span::styled(position, Style::new().fg(DIM)));
        right_len += 2;
        right.push(Span::styled(
            base.to_string(),
            Style::new()
                .fg(base_color(base))
                .add_modifier(Modifier::BOLD),
        ));
        right.push(Span::raw("  "));
        right_len += 2;
    }
    if app.lanes.len() >= 2
        && let Some(call) = contig.column_call(&app.lanes[0].trace, &app.lanes[1].trace)
    {
        let forward = format_call('F', call.forward, call.forward_q);
        let reverse = format_call('R', call.reverse, call.reverse_q);
        right_len += forward.chars().count() + reverse.chars().count() + 2;
        right.push(Span::styled(forward, Style::new().fg(DIM)));
        right.push(Span::raw("  "));
        right.push(Span::styled(reverse, Style::new().fg(DIM)));
        right.push(Span::raw(" "));
    }
    let pad = width.saturating_sub(left.chars().count() + right_len);
    let mut spans = vec![Span::styled(
        left,
        Style::new().fg(ACCENT).add_modifier(Modifier::BOLD),
    )];
    spans.push(Span::raw(" ".repeat(pad)));
    spans.extend(right);
    frame.render_widget(Paragraph::new(Line::from(spans)), area);
}

fn format_call(label: char, base: Option<char>, quality: Option<u8>) -> String {
    match (base, quality) {
        (Some(base), Some(quality)) => format!("{label} {base} Q{quality}"),
        (Some(base), None) => format!("{label} {base}"),
        _ => format!("{label} -"),
    }
}

fn contig_body(frame: &mut Frame, area: Rect, app: &App) {
    let seq_h = 7u16
        .min(area.height.saturating_sub(4))
        .max(3)
        .min(area.height);
    let lanes_room = area.height.saturating_sub(seq_h);
    let each = (lanes_room / 2).max(1);
    let extra = lanes_room % 2;
    let rows = Layout::vertical([
        Constraint::Length(each + extra),
        Constraint::Length(each),
        Constraint::Length(seq_h),
        Constraint::Min(0),
    ])
    .split(area);
    let rev_comp = app
        .contig
        .as_ref()
        .is_some_and(|contig| contig.reverse_was_rc);
    for (index, lane) in app.lanes.iter().enumerate().take(2) {
        draw_lane(
            frame,
            rows[index],
            lane,
            true,
            index == app.focus,
            index == 1 && rev_comp,
        );
    }
    draw_consensus(frame, rows[2], app);
}

fn draw_consensus(frame: &mut Frame, area: Rect, app: &App) {
    let Some(contig) = &app.contig else {
        return;
    };
    let title = consensus_title(contig);
    let block = Block::default()
        .borders(Borders::ALL)
        .border_style(Style::new().fg(ACCENT))
        .title(ellipsize(&title, area.width.saturating_sub(2) as usize));
    let inner = block.inner(area);
    frame.render_widget(block, area);
    if inner.width == 0 || inner.height == 0 {
        return;
    }
    let rows = Layout::vertical([
        Constraint::Length(1),
        Constraint::Length(1),
        Constraint::Length(1),
        Constraint::Length(1),
        Constraint::Length(1),
        Constraint::Min(0),
    ])
    .split(inner);
    frame.render_widget(Paragraph::new(consensus_status(app, contig)), rows[0]);
    let width = inner.width.saturating_sub(2) as usize;
    let (start, shown) = contig.visible_range(width);
    if shown == 0 {
        return;
    }
    let local = contig.cursor.saturating_sub(start);
    frame.render_widget(
        Paragraph::new(alignment_line(
            "F",
            contig,
            start,
            shown,
            local,
            Row::Forward,
        )),
        rows[1],
    );
    frame.render_widget(
        Paragraph::new(alignment_line(" ", contig, start, shown, local, Row::Match)),
        rows[2],
    );
    frame.render_widget(
        Paragraph::new(alignment_line(
            "R",
            contig,
            start,
            shown,
            local,
            Row::Reverse,
        )),
        rows[3],
    );
    frame.render_widget(
        Paragraph::new(alignment_line(
            "C",
            contig,
            start,
            shown,
            local,
            Row::Consensus,
        )),
        rows[4],
    );
}

fn consensus_title(contig: &Contig) -> String {
    let orient = if contig.reverse_was_rc {
        " · rev-comp"
    } else {
        ""
    };
    let review = if contig.qc.review_required {
        " · review required"
    } else {
        ""
    };
    format!(
        " consensus · {} bp · {} mismatches{orient}{review} ",
        contig.len(),
        contig.disagreements
    )
}

fn consensus_status(app: &App, contig: &Contig) -> Line<'static> {
    if app.edit {
        return Line::from(Span::styled(
            " type a, c, g, t, or n    esc cancels",
            Style::new().fg(ACCENT),
        ));
    }
    let Some(call) = (app.lanes.len() >= 2)
        .then(|| contig.column_call(&app.lanes[0].trace, &app.lanes[1].trace))
        .flatten()
    else {
        return Line::from("");
    };
    let relation = if call.forward.is_none() || call.reverse.is_none() {
        "gap"
    } else if call.disagrees {
        "disagree"
    } else {
        "agree"
    };
    let relation_style = if call.disagrees {
        Style::new().fg(COLOR_T)
    } else {
        Style::new().fg(DIM)
    };
    Line::from(vec![
        Span::styled(
            format!(
                " {}   {}   ",
                format_call('F', call.forward, call.forward_q),
                format_call('R', call.reverse, call.reverse_q)
            ),
            Style::new().fg(DIM),
        ),
        Span::styled(relation.to_string(), relation_style),
        Span::styled(
            contig
                .qc
                .review_reason
                .as_deref()
                .map(|reason| format!("   {reason}"))
                .unwrap_or_default(),
            Style::new().fg(ACCENT),
        ),
    ])
}

#[derive(Clone, Copy)]
enum Row {
    Forward,
    Match,
    Reverse,
    Consensus,
}

fn alignment_line(
    label: &str,
    contig: &Contig,
    start: usize,
    shown: usize,
    cursor: usize,
    row: Row,
) -> Line<'static> {
    let mut spans = vec![Span::styled(format!("{label} "), Style::new().fg(DIM))];
    for offset in 0..shown {
        let index = start + offset;
        let Some(cell) = contig.cells.get(index) else {
            break;
        };
        let (glyph, mut style) = row_glyph(contig, cell.column, cell.base, row);
        if offset == cursor {
            style = style.add_modifier(Modifier::REVERSED | Modifier::BOLD);
        }
        spans.push(Span::styled(glyph.to_string(), style));
    }
    Line::from(spans)
}

fn row_glyph(contig: &Contig, column: usize, consensus: char, row: Row) -> (char, Style) {
    let forward = Contig::aligned_base(&contig.aligned_forward, column);
    let reverse = Contig::aligned_base(&contig.aligned_reverse, column);
    match row {
        Row::Forward => (forward, base_style(forward)),
        Row::Reverse => (reverse, base_style(reverse)),
        Row::Consensus => (consensus, base_style(consensus)),
        Row::Match => {
            let mark = if forward == '-' || reverse == '-' {
                ' '
            } else if forward == reverse {
                '|'
            } else {
                '·'
            };
            let style = if mark == '·' {
                Style::new().fg(COLOR_T)
            } else {
                Style::new().fg(DIM)
            };
            (mark, style)
        }
    }
}

fn base_style(base: char) -> Style {
    if base == '-' {
        Style::new().fg(DIM)
    } else {
        Style::new().fg(base_color(base))
    }
}

fn welcome(frame: &mut Frame, area: Rect) {
    let rows = Layout::vertical([
        Constraint::Length(1),
        Constraint::Min(1),
        Constraint::Length(1),
    ])
    .split(area);
    frame.render_widget(
        Paragraph::new(Span::styled(
            " kromast",
            Style::new().fg(ACCENT).add_modifier(Modifier::BOLD),
        )),
        rows[0],
    );
    frame.render_widget(
        Paragraph::new(Span::styled("  No trace open.", Style::new().fg(DIM))),
        rows[1],
    );
    frame.render_widget(
        Paragraph::new(Span::styled(" q quit ", Style::new().fg(DIM))),
        rows[2],
    );
}

fn fasta_overlay(frame: &mut Frame, area: Rect, menu: &FastaMenu) {
    let height = if menu.naming {
        8
    } else {
        (menu.items.len() as u16 + 5).clamp(7, area.height)
    };
    let popup = centered(area, 62, height);
    frame.render_widget(Clear, popup);
    let mut lines = vec![Line::from("")];
    if menu.naming {
        lines.push(Line::from(Span::styled(
            "  consensus name",
            Style::new().fg(DIM),
        )));
        lines.push(Line::from(""));
        let room = popup.width.saturating_sub(6) as usize;
        let shown = ellipsize_end(&menu.name, room.saturating_sub(1));
        lines.push(Line::from(vec![
            Span::raw("  "),
            Span::styled(shown, Style::new().fg(ACCENT)),
            Span::styled("▌", Style::new().fg(ACCENT).add_modifier(Modifier::BOLD)),
        ]));
    } else {
        for (index, item) in menu.items.iter().enumerate() {
            let style = if index == menu.choice {
                Style::new().add_modifier(Modifier::REVERSED | Modifier::BOLD)
            } else {
                Style::new()
            };
            lines.push(Line::from(Span::styled(
                format!("  {}  ", item.label),
                style,
            )));
        }
    }
    lines.push(Line::from(""));
    let selected = menu.items.get(menu.choice);
    let (hint, style) = if let Some(error) = &menu.error {
        (error.clone(), Style::new().fg(COLOR_T))
    } else if menu.naming {
        (
            "type a name    enter writes    esc back".to_string(),
            Style::new().fg(DIM),
        )
    } else if selected.is_some_and(|item| item.record == crate::tui::fasta::FastaRecord::Consensus)
    {
        (
            "enter names the consensus    esc back".to_string(),
            Style::new().fg(DIM),
        )
    } else {
        let file_name = selected
            .map(|item| item.file_name.as_str())
            .unwrap_or("sequence.fasta");
        (
            format!("enter writes {file_name}    esc back"),
            Style::new().fg(DIM),
        )
    };
    lines.push(Line::from(Span::styled(
        ellipsize(&hint, popup.width.saturating_sub(4) as usize),
        style,
    )));
    frame.render_widget(
        Paragraph::new(lines).block(
            Block::default()
                .borders(Borders::ALL)
                .border_style(Style::new().fg(ACCENT))
                .title(" fasta "),
        ),
        popup,
    );
}

fn chooser_overlay(frame: &mut Frame, area: Rect, menu: &OpenMenu, can_close: bool) {
    let choices = ["one trace", "forward / reverse pair"];
    let popup = centered(area, 46, 8);
    frame.render_widget(Clear, popup);
    let mut lines = vec![Line::from("")];
    for (index, choice) in choices.iter().enumerate() {
        let style = if index == menu.choice {
            Style::new().add_modifier(Modifier::REVERSED | Modifier::BOLD)
        } else {
            Style::new()
        };
        lines.push(Line::from(Span::styled(format!("  {choice}  "), style)));
    }
    lines.push(Line::from(""));
    let hint = if can_close {
        "enter selects    esc back"
    } else {
        "enter selects    q quit"
    };
    lines.push(Line::from(Span::styled(hint, Style::new().fg(DIM))));
    frame.render_widget(
        Paragraph::new(lines).block(
            Block::default()
                .borders(Borders::ALL)
                .border_style(Style::new().fg(ACCENT))
                .title(" open "),
        ),
        popup,
    );
}

fn draw_browser(frame: &mut Frame, area: Rect, menu: &OpenMenu) {
    let rows = Layout::vertical([
        Constraint::Length(1),
        Constraint::Min(3),
        Constraint::Length(1),
        Constraint::Length(1),
    ])
    .split(area);
    frame.render_widget(
        Paragraph::new(Span::styled(
            ellipsize(&browser_title(menu), area.width as usize),
            Style::new().fg(ACCENT).add_modifier(Modifier::BOLD),
        )),
        rows[0],
    );
    let block = Block::default()
        .borders(Borders::ALL)
        .border_style(Style::new().fg(ACCENT))
        .title(ellipsize(
            &format!(" {} ", display_dir(&menu.dir)),
            area.width as usize,
        ));
    let inner = block.inner(rows[1]);
    frame.render_widget(block, rows[1]);
    if inner.width > 0 && inner.height > 0 {
        let lines = browser_lines(menu, inner.width as usize, inner.height as usize);
        frame.render_widget(Paragraph::new(lines), inner);
    }
    let hint = browser_hint(menu);
    let note = menu.error.as_deref().unwrap_or(hint);
    let note_style = if menu.error.is_some() {
        Style::new().fg(COLOR_T)
    } else {
        Style::new().fg(DIM)
    };
    frame.render_widget(
        Paragraph::new(Span::styled(
            ellipsize(&format!(" {note}"), area.width as usize),
            note_style,
        )),
        rows[2],
    );
    frame.render_widget(
        Paragraph::new(Span::styled(
            ellipsize(browser_footer(menu), area.width as usize),
            Style::new().fg(DIM),
        )),
        rows[3],
    );
}

fn browser_title(menu: &OpenMenu) -> String {
    match menu.kind {
        OpenKind::One => " kromast  open one trace".to_string(),
        OpenKind::Pair => {
            let names: Vec<String> = menu
                .marked
                .iter()
                .filter_map(|path| {
                    path.file_name()
                        .map(|name| name.to_string_lossy().into_owned())
                })
                .collect();
            if names.is_empty() {
                format!(" kromast  open a pair · {}/2", menu.marked.len())
            } else {
                format!(
                    " kromast  open a pair · {}/2 · {}",
                    menu.marked.len(),
                    names.join("  ")
                )
            }
        }
    }
}

fn browser_hint(menu: &OpenMenu) -> &'static str {
    if !menu.items.iter().any(|item| item.kind == ItemKind::File) {
        return "no .ab1 files in this directory";
    }
    match menu.kind {
        OpenKind::One => "enter opens the highlighted trace",
        OpenKind::Pair if menu.marked.len() == 2 => "enter opens the pair",
        OpenKind::Pair if menu.marked.len() == 1 => "space marks the reverse trace",
        OpenKind::Pair => "space marks the first trace",
    }
}

fn browser_footer(menu: &OpenMenu) -> &'static str {
    match menu.kind {
        OpenKind::One => " enter open   left parent   esc back   q quit ",
        OpenKind::Pair if menu.marked.len() == 2 => {
            " space mark   enter open   left parent   esc back   q quit "
        }
        OpenKind::Pair => " space mark two traces   left parent   esc back   q quit ",
    }
}

fn browser_lines(menu: &OpenMenu, width: usize, rows: usize) -> Vec<Line<'static>> {
    if menu.items.is_empty() {
        return vec![Line::from(Span::styled(
            " cannot read this directory",
            Style::new().fg(DIM),
        ))];
    }
    let start = visible_start(menu.items.len(), menu.cursor, rows);
    menu.items
        .iter()
        .enumerate()
        .skip(start)
        .take(rows)
        .map(|(index, item)| browser_row(menu, item, index == menu.cursor, width))
        .collect()
}

fn browser_row(menu: &OpenMenu, item: &DirItem, selected: bool, width: usize) -> Line<'static> {
    let marked = menu.marked.iter().any(|path| path == &item.path);
    let prefix = if marked { "* " } else { "  " };
    let label = match item.kind {
        ItemKind::Parent => "..".to_string(),
        ItemKind::Dir => format!("{}{}", item.name, std::path::MAIN_SEPARATOR),
        ItemKind::File => item.name.clone(),
    };
    let mut style = if selected {
        Style::new().add_modifier(Modifier::REVERSED | Modifier::BOLD)
    } else if marked {
        Style::new().fg(ACCENT)
    } else if item.kind != ItemKind::File {
        Style::new().fg(DIM)
    } else {
        Style::new()
    };
    if selected && marked {
        style = style.fg(ACCENT);
    }
    Line::from(Span::styled(
        ellipsize(&format!("{prefix}{label}"), width),
        style,
    ))
}

fn visible_start(len: usize, cursor: usize, rows: usize) -> usize {
    if rows == 0 || len <= rows {
        return 0;
    }
    cursor.saturating_sub(rows / 2).min(len - rows)
}

fn display_dir(path: &std::path::Path) -> String {
    let Some(home) = home_dir() else {
        return path.display().to_string();
    };
    let Ok(rest) = path.strip_prefix(&home) else {
        return path.display().to_string();
    };
    if rest.as_os_str().is_empty() {
        return "~".to_string();
    }
    format!("~{}{}", std::path::MAIN_SEPARATOR, rest.display())
}

fn home_dir() -> Option<std::path::PathBuf> {
    std::env::var_os("HOME")
        .or_else(|| std::env::var_os("USERPROFILE"))
        .map(std::path::PathBuf::from)
        .filter(|path| !path.as_os_str().is_empty())
}

#[cfg(test)]
mod tests {
    use super::draw;
    use crate::trace::Trace;
    use crate::tui::app::{App, Lane};
    use ratatui::Terminal;
    use ratatui::backend::TestBackend;

    fn fixture() -> Trace {
        Trace {
            file_name: "mini.ab1".into(),
            samples_a: vec![10, 800, 10, 10],
            samples_c: vec![10, 10, 10, 800],
            samples_g: vec![10; 4],
            samples_t: vec![40, 10, 700, 10],
            bases: Some("ACGT".into()),
            bases_tag: Some("PBAS2".into()),
            peak_locations: Some(vec![1, 1, 2, 3]),
            peaks_tag: Some("PLOC2".into()),
            qualities: Some(vec![40, 40, 28, 10]),
            quality_tag: Some("PCON2".into()),
            channel_order: Some("ACGT".into()),
            channel_order_raw: Some("ACGT".into()),
            data_tag_numbers: vec![9, 10, 11, 12],
        }
    }

    fn buffer_text(buf: &ratatui::buffer::Buffer) -> String {
        let mut out = String::new();
        for y in 0..buf.area.height {
            for x in 0..buf.area.width {
                out.push_str(buf[(x, y)].symbol());
            }
            out.push('\n');
        }
        out
    }

    #[test]
    fn screen_shows_the_open_trace_and_current_base() {
        let mut app = App::from_lanes(vec![Lane::new("trace", fixture())]);
        app.lanes[0].cursor = 3;
        let mut terminal = Terminal::new(TestBackend::new(80, 24)).unwrap();
        terminal.draw(|frame| draw(frame, &app)).unwrap();
        let text = buffer_text(terminal.backend().buffer());
        assert!(text.contains("kromast"), "{text}");
        assert!(text.contains("mini.ab1"), "{text}");
        assert!(text.contains("sequence"), "{text}");
        assert!(text.contains("4/4"), "{text}");
        assert!(text.contains("Q10"), "{text}");
        assert!(text.contains("Q20"), "{text}");
        assert!(
            text.lines().any(|line| {
                !line.contains("trace")
                    && line.contains('A')
                    && line.contains('C')
                    && line.contains('G')
                    && line.contains('T')
            }),
            "{text}"
        );
    }

    #[test]
    fn two_lanes_stack_forward_above_reverse() {
        let mut forward = fixture();
        forward.file_name = "AW-1_63F.ab1".into();
        forward.bases = Some("AACG".into());
        let mut reverse = fixture();
        reverse.file_name = "AW-1_1387R.ab1".into();
        reverse.bases = Some("CGTT".into());
        let app = App::from_lanes(vec![Lane::new("F", forward), Lane::new("R", reverse)]);
        let mut terminal = Terminal::new(TestBackend::new(80, 24)).unwrap();
        terminal.draw(|frame| draw(frame, &app)).unwrap();
        let text = buffer_text(terminal.backend().buffer());
        let f_at = text.find("F ·").expect(&text);
        let r_at = text.find("R ·").expect(&text);
        assert!(f_at < r_at, "{text}");
        assert!(text.contains("AW-1_63F.ab1"), "{text}");
        assert!(text.contains("consensus"), "{text}");
        assert!(text.contains("tab lane"), "{text}");
        assert!(text.contains("w fasta"), "{text}");
    }

    #[test]
    fn fasta_menu_lists_the_consensus_and_both_reads() {
        let mut forward = fixture();
        forward.file_name = "sample_63F.ab1".into();
        forward.bases = Some("AAAA".into());
        forward.qualities = Some(vec![20; 4]);
        let mut reverse = fixture();
        reverse.file_name = "sample_1387R.ab1".into();
        reverse.bases = Some("TTTT".into());
        reverse.qualities = Some(vec![40; 4]);
        let mut app = App::from_lanes(vec![Lane::new("F", forward), Lane::new("R", reverse)]);
        app.fasta = Some(crate::tui::fasta::FastaMenu::new(
            &app.lanes,
            app.contig.as_ref(),
        ));
        let mut terminal = Terminal::new(TestBackend::new(80, 24)).unwrap();
        terminal.draw(|frame| draw(frame, &app)).unwrap();
        let text = buffer_text(terminal.backend().buffer());
        assert!(text.contains("consensus"), "{text}");
        assert!(text.contains("forward read"), "{text}");
        assert!(text.contains("rev-comp"), "{text}");
        assert!(text.contains("enter names the consensus"), "{text}");
    }

    #[test]
    fn a_reverse_complement_pair_shows_the_consensus() {
        let mut forward = fixture();
        forward.file_name = "sample_63F.ab1".into();
        forward.bases = Some("AAAA".into());
        forward.qualities = Some(vec![20, 20, 20, 20]);
        let mut reverse = fixture();
        reverse.file_name = "sample_1387R.ab1".into();
        reverse.bases = Some("TTTT".into());
        reverse.qualities = Some(vec![40, 40, 40, 40]);
        let app = App::from_lanes(vec![Lane::new("F", forward), Lane::new("R", reverse)]);
        let mut terminal = Terminal::new(TestBackend::new(80, 24)).unwrap();
        terminal.draw(|frame| draw(frame, &app)).unwrap();
        let text = buffer_text(terminal.backend().buffer());
        assert!(text.contains("rev-comp"), "{text}");
        assert!(text.contains("consensus"), "{text}");
        assert!(app.contig.as_ref().unwrap().sequence() == "AAAA");
        assert_eq!(app.lanes[1].trace.bases.as_deref(), Some("AAAA"));
    }

    #[test]
    fn open_menu_offers_one_trace_or_a_pair() {
        let mut app = App::from_lanes(vec![Lane::new("trace", fixture())]);
        app.open = Some(crate::tui::open::OpenMenu::choose(
            std::path::PathBuf::from("."),
        ));
        let mut terminal = Terminal::new(TestBackend::new(80, 24)).unwrap();
        terminal.draw(|frame| draw(frame, &app)).unwrap();
        let text = buffer_text(terminal.backend().buffer());
        assert!(text.contains("one trace"), "{text}");
        assert!(text.contains("forward / reverse pair"), "{text}");
        assert!(text.contains("esc back"), "{text}");
    }

    #[test]
    fn browser_lists_a_trace_in_the_folder() {
        let dir = std::env::temp_dir().join(format!("kromast-menu-ui-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        std::fs::write(dir.join("menu_visible_trace.ab1"), b"x").unwrap();
        let mut menu = crate::tui::open::OpenMenu::choose(dir.clone());
        menu.stage = crate::tui::open::Stage::Browse;
        menu.kind = crate::tui::open::OpenKind::One;
        menu.refresh();
        let mut app = App::from_lanes(vec![]);
        app.open = Some(menu);
        let mut terminal = Terminal::new(TestBackend::new(80, 24)).unwrap();
        terminal.draw(|frame| draw(frame, &app)).unwrap();
        let text = buffer_text(terminal.backend().buffer());
        assert!(text.contains("open one trace"), "{text}");
        assert!(text.contains("menu_visible_trace.ab1"), "{text}");
        let _ = std::fs::remove_dir_all(dir);
    }
}
