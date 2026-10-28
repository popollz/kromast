//! Consensus of a forward trace and a reverse trace.
//!
//! The reverse read is aligned as sequenced and as its reverse complement.
//! The higher score wins, with a tie keeping the original orientation.
//! Where the two calls disagree, the higher Phred value is the consensus.

use crate::align::global_align;
use crate::trace::Trace;

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ConsensusCell {
    pub column: usize,
    pub base: char,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Contig {
    pub reverse_was_rc: bool,
    pub aligned_forward: String,
    pub aligned_reverse: String,
    pub cells: Vec<ConsensusCell>,
    pub forward_base_by_column: Vec<Option<usize>>,
    pub reverse_base_by_column: Vec<Option<usize>>,
    pub score: i32,
    pub disagreements: usize,
    pub cursor: usize,
}

pub struct Built {
    pub contig: Contig,
    /// Present when the reverse chromatogram was flipped into the consensus direction.
    pub oriented_reverse: Option<Trace>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ColumnCall {
    pub forward: Option<char>,
    pub reverse: Option<char>,
    pub forward_q: Option<u8>,
    pub reverse_q: Option<u8>,
    pub disagrees: bool,
}

pub fn reverse_complement(sequence: &str) -> String {
    sequence
        .chars()
        .rev()
        .map(|base| match base {
            'A' => 'T',
            'T' => 'A',
            'C' => 'G',
            'G' => 'C',
            'a' => 't',
            't' => 'a',
            'c' => 'g',
            'g' => 'c',
            'N' => 'N',
            'n' => 'n',
            '-' => '-',
            _ => 'N',
        })
        .collect()
}

pub fn normalize_base(base: char) -> char {
    match base.to_ascii_uppercase() {
        'A' | 'C' | 'G' | 'T' => base.to_ascii_uppercase(),
        _ => 'N',
    }
}

pub fn build(forward: &Trace, reverse: &Trace) -> Result<Built, String> {
    let forward_seq = forward
        .bases
        .as_deref()
        .filter(|bases| !bases.is_empty())
        .ok_or_else(|| "forward read has no base calls".to_string())?;
    let reverse_seq = reverse
        .bases
        .as_deref()
        .filter(|bases| !bases.is_empty())
        .ok_or_else(|| "reverse read has no base calls".to_string())?;

    let as_sequenced = global_align(forward_seq, reverse_seq);
    let complemented = reverse_complement(reverse_seq);
    let flipped = global_align(forward_seq, &complemented);
    let reverse_was_rc = flipped.score > as_sequenced.score;
    let best = if reverse_was_rc {
        flipped
    } else {
        as_sequenced
    };
    let reverse_q = if reverse_was_rc {
        reverse.qualities.as_ref().map(|values| {
            let mut flipped = values.clone();
            flipped.reverse();
            flipped
        })
    } else {
        reverse.qualities.clone()
    };

    let consensus = consensus_aligned(
        &best.aligned_a,
        &best.aligned_b,
        forward.qualities.as_deref(),
        reverse_q.as_deref(),
    );
    let mapping = index_map(&best.aligned_a, &best.aligned_b, &consensus);
    let disagreements = count_disagreements(&best.aligned_a, &best.aligned_b);
    let cursor = first_overlap(
        &mapping.cells,
        &mapping.forward_base_by_column,
        &mapping.reverse_base_by_column,
    );
    let oriented_reverse = reverse_was_rc.then(|| orient_reverse(reverse));

    Ok(Built {
        contig: Contig {
            reverse_was_rc,
            aligned_forward: best.aligned_a,
            aligned_reverse: best.aligned_b,
            cells: mapping.cells,
            forward_base_by_column: mapping.forward_base_by_column,
            reverse_base_by_column: mapping.reverse_base_by_column,
            score: best.score,
            disagreements,
            cursor,
        },
        oriented_reverse,
    })
}

impl Contig {
    pub fn len(&self) -> usize {
        self.cells.len()
    }

    pub fn is_empty(&self) -> bool {
        self.cells.is_empty()
    }

    pub fn sequence(&self) -> String {
        self.cells.iter().map(|cell| cell.base).collect()
    }

    pub fn current_base(&self) -> Option<char> {
        self.cells.get(self.cursor).map(|cell| cell.base)
    }

    pub fn move_cursor(&mut self, delta: isize) {
        if self.cells.is_empty() {
            self.cursor = 0;
            return;
        }
        let last = self.cells.len() - 1;
        let next = self.cursor as isize + delta;
        self.cursor = next.clamp(0, last as isize) as usize;
    }

    pub fn go_start(&mut self) {
        self.cursor = 0;
    }

    pub fn go_end(&mut self) {
        self.cursor = self.len().saturating_sub(1);
    }

    pub fn set_base(&mut self, base: char) {
        if let Some(cell) = self.cells.get_mut(self.cursor) {
            cell.base = normalize_base(base);
        }
    }

    pub fn delete_base(&mut self) {
        if self.cursor < self.cells.len() {
            self.cells.remove(self.cursor);
        }
        if self.cursor >= self.cells.len() {
            self.cursor = self.cells.len().saturating_sub(1);
        }
    }

    pub fn jump_disagreement(&mut self, direction: isize) {
        let step = direction.signum();
        if step == 0 || self.cells.is_empty() {
            return;
        }
        let mut index = self.cursor as isize + step;
        while index >= 0 && (index as usize) < self.cells.len() {
            let column = self.cells[index as usize].column;
            if self.column_disagrees(column) {
                self.cursor = index as usize;
                return;
            }
            index += step;
        }
    }

    pub fn column_call(&self, forward: &Trace, reverse: &Trace) -> Option<ColumnCall> {
        let cell = self.cells.get(self.cursor)?;
        let column = cell.column;
        let forward_index = self.base_index(&self.forward_base_by_column, column);
        let reverse_index = self.base_index(&self.reverse_base_by_column, column);
        Some(ColumnCall {
            forward: forward_index.and_then(|index| forward.base_at(index).map(normalize_base)),
            reverse: reverse_index.and_then(|index| reverse.base_at(index).map(normalize_base)),
            forward_q: forward_index.and_then(|index| forward.quality_at(index)),
            reverse_q: reverse_index.and_then(|index| reverse.quality_at(index)),
            disagrees: self.column_disagrees(column),
        })
    }

    pub fn adopt_forward(&mut self, forward: &Trace) -> bool {
        let by_column = self.forward_base_by_column.clone();
        self.adopt(&by_column, forward)
    }

    pub fn adopt_reverse(&mut self, reverse: &Trace) -> bool {
        let by_column = self.reverse_base_by_column.clone();
        self.adopt(&by_column, reverse)
    }

    pub fn visible_range(&self, width: usize) -> (usize, usize) {
        let bases = self.len();
        if bases == 0 || width == 0 {
            return (0, 0);
        }
        let shown = width.min(bases);
        let start = self.cursor.saturating_sub(shown / 2).min(bases - shown);
        (start, shown)
    }

    pub fn column_disagrees(&self, column: usize) -> bool {
        let Some(forward) = self.aligned_forward.as_bytes().get(column).copied() else {
            return false;
        };
        let Some(reverse) = self.aligned_reverse.as_bytes().get(column).copied() else {
            return false;
        };
        forward != b'-'
            && reverse != b'-'
            && normalize_base(forward as char) != normalize_base(reverse as char)
    }

    pub fn aligned_base(aligned: &str, column: usize) -> char {
        match aligned.as_bytes().get(column).copied() {
            Some(b'-') | None => '-',
            Some(byte) => normalize_base(byte as char),
        }
    }

    fn adopt(&mut self, by_column: &[Option<usize>], trace: &Trace) -> bool {
        let Some(column) = self.cells.get(self.cursor).map(|cell| cell.column) else {
            return false;
        };
        let Some(index) = self.base_index(by_column, column) else {
            return false;
        };
        let Some(base) = trace.base_at(index) else {
            return false;
        };
        self.cells[self.cursor].base = normalize_base(base);
        true
    }

    fn base_index(&self, by_column: &[Option<usize>], column: usize) -> Option<usize> {
        by_column.get(column).copied().flatten()
    }
}

fn consensus_aligned(
    aligned_f: &str,
    aligned_r: &str,
    forward_q: Option<&[u8]>,
    reverse_q: Option<&[u8]>,
) -> String {
    let forward = aligned_f.as_bytes();
    let reverse = aligned_r.as_bytes();
    let n = forward.len().min(reverse.len());
    let mut out = Vec::with_capacity(n);
    let mut forward_index = 0usize;
    let mut reverse_index = 0usize;
    for column in 0..n {
        let forward_base = forward[column];
        let reverse_base = reverse[column];
        let forward_gap = forward_base == b'-';
        let reverse_gap = reverse_base == b'-';
        let forward_quality = if forward_gap {
            -1
        } else {
            quality_at(forward_q, forward_index)
        };
        let reverse_quality = if reverse_gap {
            -1
        } else {
            quality_at(reverse_q, reverse_index)
        };
        let forward_call = normalize_base(forward_base as char);
        let reverse_call = normalize_base(reverse_base as char);
        let chosen = if forward_gap && reverse_gap {
            'N'
        } else if forward_gap {
            reverse_call
        } else if reverse_gap || forward_call == reverse_call {
            forward_call
        } else if forward_quality >= 0 || reverse_quality >= 0 {
            if forward_quality >= reverse_quality {
                forward_call
            } else {
                reverse_call
            }
        } else {
            'N'
        };
        out.push(chosen as u8);
        if !forward_gap {
            forward_index += 1;
        }
        if !reverse_gap {
            reverse_index += 1;
        }
    }
    String::from_utf8(out).unwrap_or_default()
}

fn quality_at(values: Option<&[u8]>, index: usize) -> i32 {
    values
        .and_then(|values| values.get(index))
        .map(|value| i32::from(*value))
        .unwrap_or(-1)
}

struct IndexMap {
    cells: Vec<ConsensusCell>,
    forward_base_by_column: Vec<Option<usize>>,
    reverse_base_by_column: Vec<Option<usize>>,
}

fn index_map(aligned_f: &str, aligned_r: &str, consensus: &str) -> IndexMap {
    let forward = aligned_f.as_bytes();
    let reverse = aligned_r.as_bytes();
    let consensus = consensus.as_bytes();
    let n = forward.len().min(reverse.len()).min(consensus.len());
    let mut forward_base_by_column = vec![None; n];
    let mut reverse_base_by_column = vec![None; n];
    let mut cells = Vec::with_capacity(n);
    let mut forward_index = 0usize;
    let mut reverse_index = 0usize;
    for column in 0..n {
        if forward[column] != b'-' {
            forward_base_by_column[column] = Some(forward_index);
            forward_index += 1;
        }
        if reverse[column] != b'-' {
            reverse_base_by_column[column] = Some(reverse_index);
            reverse_index += 1;
        }
        if consensus[column] != b'-' {
            cells.push(ConsensusCell {
                column,
                base: consensus[column] as char,
            });
        }
    }
    IndexMap {
        cells,
        forward_base_by_column,
        reverse_base_by_column,
    }
}

fn count_disagreements(aligned_f: &str, aligned_r: &str) -> usize {
    aligned_f
        .bytes()
        .zip(aligned_r.bytes())
        .filter(|(forward, reverse)| {
            *forward != b'-'
                && *reverse != b'-'
                && normalize_base(*forward as char) != normalize_base(*reverse as char)
        })
        .count()
}

fn first_overlap(
    cells: &[ConsensusCell],
    forward_base_by_column: &[Option<usize>],
    reverse_base_by_column: &[Option<usize>],
) -> usize {
    cells
        .iter()
        .position(|cell| {
            matches!(cell.base, 'A' | 'C' | 'G' | 'T')
                && forward_base_by_column
                    .get(cell.column)
                    .and_then(|index| *index)
                    .is_some()
                && reverse_base_by_column
                    .get(cell.column)
                    .and_then(|index| *index)
                    .is_some()
        })
        .unwrap_or(0)
}

pub fn orient_reverse(trace: &Trace) -> Trace {
    let count = i32::try_from(trace.sample_count()).unwrap_or(i32::MAX);
    let peak_locations = trace.peak_locations.as_ref().map(|peaks| {
        if count <= 0 {
            return peaks.clone();
        }
        peaks.iter().map(|peak| (count - 1) - peak).rev().collect()
    });
    Trace {
        file_name: trace.file_name.clone(),
        samples_a: trace.samples_a.iter().rev().copied().collect(),
        samples_c: trace.samples_c.iter().rev().copied().collect(),
        samples_g: trace.samples_g.iter().rev().copied().collect(),
        samples_t: trace.samples_t.iter().rev().copied().collect(),
        bases: trace.bases.as_ref().map(|bases| reverse_complement(bases)),
        bases_tag: trace.bases_tag.clone(),
        peak_locations,
        peaks_tag: trace.peaks_tag.clone(),
        qualities: trace.qualities.as_ref().map(|values| {
            let mut flipped = values.clone();
            flipped.reverse();
            flipped
        }),
        quality_tag: trace.quality_tag.clone(),
        channel_order: trace.channel_order.clone(),
        channel_order_raw: trace.channel_order_raw.clone(),
        data_tag_numbers: trace.data_tag_numbers.clone(),
    }
}

#[cfg(test)]
mod tests {
    use super::{build, orient_reverse, reverse_complement};
    use crate::trace::Trace;

    fn trace(bases: &str, qualities: &[u8]) -> Trace {
        let n = bases.chars().count();
        Trace {
            file_name: "t.ab1".into(),
            samples_a: vec![1; n.max(1)],
            samples_c: vec![1; n.max(1)],
            samples_g: vec![1; n.max(1)],
            samples_t: vec![1; n.max(1)],
            bases: Some(bases.to_string()),
            bases_tag: None,
            peak_locations: Some((0..n as i32).collect()),
            peaks_tag: None,
            qualities: Some(qualities.to_vec()),
            quality_tag: None,
            channel_order: None,
            channel_order_raw: None,
            data_tag_numbers: vec![],
        }
    }

    #[test]
    fn reverse_complement_matches_sqtr() {
        assert_eq!(reverse_complement("ACGT"), "ACGT");
        assert_eq!(reverse_complement("TGCA"), "TGCA");
        assert_eq!(reverse_complement("AAAA"), "TTTT");
        assert_eq!(reverse_complement("acgt"), "acgt");
        assert_eq!(reverse_complement("N-"), "-N");
    }

    #[test]
    fn higher_score_reverse_complements_the_reverse_read() {
        let forward = trace("AAAA", &[10, 10, 10, 10]);
        let reverse = trace("TTTT", &[40, 40, 40, 40]);
        let built = build(&forward, &reverse).unwrap();
        assert!(built.contig.reverse_was_rc);
        assert_eq!(built.contig.sequence(), "AAAA");
        assert_eq!(built.contig.score, 8);
        let oriented = built.oriented_reverse.unwrap();
        assert_eq!(oriented.bases.as_deref(), Some("AAAA"));
        assert_eq!(oriented.qualities.as_deref(), Some(&[40, 40, 40, 40][..]));
    }

    #[test]
    fn a_tie_keeps_the_sequenced_orientation() {
        let forward = trace("ACGT", &[40, 40, 40, 40]);
        let reverse = trace("TGCA", &[40, 40, 40, 40]);
        let built = build(&forward, &reverse).unwrap();
        assert!(!built.contig.reverse_was_rc);
        assert!(built.oriented_reverse.is_none());
    }

    #[test]
    fn a_mismatch_takes_the_higher_quality_base() {
        let forward = trace("AC", &[10, 50]);
        let reverse = trace("AG", &[40, 10]);
        let built = build(&forward, &reverse).unwrap();
        assert!(!built.contig.reverse_was_rc);
        assert_eq!(built.contig.sequence(), "AC");
        assert_eq!(built.contig.disagreements, 1);

        let forward = trace("AC", &[10, 5]);
        let reverse = trace("AG", &[40, 30]);
        let built = build(&forward, &reverse).unwrap();
        assert_eq!(built.contig.sequence(), "AG");
    }

    #[test]
    fn an_equal_quality_mismatch_keeps_the_forward_base() {
        let forward = trace("AC", &[20, 20]);
        let reverse = trace("AG", &[20, 20]);
        let built = build(&forward, &reverse).unwrap();
        assert_eq!(built.contig.sequence(), "AC");
    }

    #[test]
    fn a_mismatch_without_quality_becomes_n() {
        let mut forward = trace("A", &[20]);
        let mut reverse = trace("G", &[20]);
        forward.qualities = None;
        reverse.qualities = None;
        let built = build(&forward, &reverse).unwrap();
        assert_eq!(built.contig.sequence(), "N");
    }

    #[test]
    fn a_one_sided_gap_keeps_the_present_base() {
        let forward = trace("AT", &[30, 10]);
        let reverse = trace("A", &[40]);
        let built = build(&forward, &reverse).unwrap();
        assert_eq!(built.contig.aligned_forward, "AT");
        assert_eq!(built.contig.aligned_reverse, "A-");
        assert_eq!(built.contig.sequence(), "AT");
        assert_eq!(built.contig.forward_base_by_column, vec![Some(0), Some(1)]);
        assert_eq!(built.contig.reverse_base_by_column, vec![Some(0), None]);
    }

    #[test]
    fn orient_reverse_flips_peaks_with_the_samples() {
        let mut reverse = trace("ACGT", &[1, 2, 3, 4]);
        reverse.samples_a = vec![10, 20, 30, 40, 50];
        reverse.samples_c = reverse.samples_a.clone();
        reverse.samples_g = reverse.samples_a.clone();
        reverse.samples_t = reverse.samples_a.clone();
        reverse.peak_locations = Some(vec![0, 1, 2, 4]);
        let oriented = orient_reverse(&reverse);
        assert_eq!(oriented.samples_a, vec![50, 40, 30, 20, 10]);
        assert_eq!(oriented.bases.as_deref(), Some("ACGT"));
        assert_eq!(oriented.qualities.as_deref(), Some(&[4, 3, 2, 1][..]));
        assert_eq!(oriented.peak_locations.as_deref(), Some(&[0, 2, 3, 4][..]));
    }

    #[test]
    fn edits_replace_adopt_and_delete_without_losing_columns() {
        let forward = trace("AC", &[10, 5]);
        let reverse = trace("AG", &[40, 30]);
        let mut contig = build(&forward, &reverse).unwrap().contig;
        assert_eq!(contig.sequence(), "AG");
        contig.move_cursor(1);
        assert!(contig.adopt_forward(&forward));
        assert_eq!(contig.current_base(), Some('C'));
        assert!(contig.adopt_reverse(&reverse));
        assert_eq!(contig.current_base(), Some('G'));
        contig.set_base('t');
        assert_eq!(contig.current_base(), Some('T'));
        let column = contig.cells[1].column;
        contig.delete_base();
        assert_eq!(contig.sequence(), "A");
        assert_eq!(contig.cells[0].column, 0);
        assert_ne!(column, contig.cells[0].column);
        contig.cursor = 0;
        contig.jump_disagreement(1);
        assert_eq!(contig.cursor, 0);
    }

    #[test]
    fn a_sanger_length_pair_assembles() {
        let forward = trace(&"ACGT".repeat(300), &vec![40; 1200]);
        let reverse = trace(&"ACGT".repeat(300), &vec![30; 1200]);
        let started = std::time::Instant::now();
        let built = build(&forward, &reverse).unwrap();
        assert!(
            started.elapsed().as_millis() < 2_000,
            "{:?}",
            started.elapsed()
        );
        assert!(built.contig.len() > 1000);
        assert!(built.contig.score > 0);
    }

    #[test]
    fn jump_lands_on_the_next_disagreement() {
        let forward = trace("ACGT", &[40, 40, 40, 40]);
        let reverse = trace("AGTT", &[40, 10, 40, 10]);
        let mut contig = build(&forward, &reverse).unwrap().contig;
        contig.cursor = 0;
        contig.jump_disagreement(1);
        assert!(contig.column_disagrees(contig.cells[contig.cursor].column));
        assert_ne!(contig.cursor, 0);
    }
}
