//! Consensus of a forward trace and a reverse trace.
//!
//! Orientation comes from a free-end alignment of the reverse read, as
//! sequenced and as its reverse complement. A near-full overlap then keeps
//! the end-to-end alignment when that alignment has at least as high an
//! identity and no more dual-Q20 conflicts. A partial overlap keeps the
//! free-end alignment. Where the two calls disagree, the higher Phred value
//! is the consensus. An uncertain orientation or a weak overlap is marked
//! for review; the candidate consensus is still returned.

use crate::align::{Alignment, global_align, overlap_align};
use crate::trace::Trace;

/// Winning free-end score must beat the other orientation by at least this much.
const MIN_ORIENTATION_MARGIN: i32 = 8;
/// Overlap length divided by the shorter read. At or above this, the reads
/// cover nearly the same span.
const NEAR_FULL: f64 = 0.85;
/// At or below this, the reads share only part of their length.
const PARTIAL: f64 = 0.75;
const MIN_OVERLAP: usize = 40;
const MAX_Q20_CONFLICT_RATE: f64 = 0.05;
const MAX_INTERNAL_GAP_RATE: f64 = 0.10;

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ConsensusCell {
    pub column: usize,
    pub base: char,
}

#[derive(Debug, Clone, PartialEq)]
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
    pub qc: AssemblyQc,
}

#[derive(Debug, Clone, PartialEq)]
pub struct AssemblyQc {
    pub method: &'static str,
    pub overlap_ratio: f64,
    pub overlap_length: usize,
    pub overlap_identity: f64,
    /// Identity on columns where both calls are A, C, G, or T.
    pub called_identity: f64,
    pub dual_q20_columns: usize,
    pub dual_q20_conflicts: usize,
    pub dual_q30_columns: usize,
    pub dual_q30_conflicts: usize,
    pub internal_gaps: usize,
    pub orientation_margin: i32,
    pub review_required: bool,
    pub review_reason: Option<String>,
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

    let complemented = reverse_complement(reverse_seq);
    let free_as = overlap_align(forward_seq, reverse_seq);
    let free_rc = overlap_align(forward_seq, &complemented);
    let as_score = free_as.score;
    let rc_score = free_rc.score;
    let reverse_was_rc = rc_score > as_score;
    let orientation_margin = (rc_score - as_score).abs();
    let winning_free_score = as_score.max(rc_score);
    let free = if reverse_was_rc {
        free_rc
    } else {
        free_as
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
    let shorter = forward_seq.len().min(reverse_seq.len()).max(1);
    let free_qc = measure(&free, forward.qualities.as_deref(), reverse_q.as_deref());
    let overlap_ratio = free_qc.overlap_length as f64 / shorter as f64;
    let oriented_reverse_seq = if reverse_was_rc {
        complemented.as_str()
    } else {
        reverse_seq
    };
    let (best, method, chosen) = if winning_free_score <= 0 {
        let global = global_align(forward_seq, oriented_reverse_seq);
        let global_qc = measure(
            &global,
            forward.qualities.as_deref(),
            reverse_q.as_deref(),
        );
        (global, "global", global_qc)
    } else {
        choose_alignment(
            forward_seq,
            oriented_reverse_seq,
            free,
            free_qc,
            overlap_ratio,
            forward.qualities.as_deref(),
            reverse_q.as_deref(),
        )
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
    let mut qc = chosen;
    qc.method = method;
    qc.overlap_ratio = overlap_ratio;
    qc.orientation_margin = orientation_margin;
    qc.review_reason = review_reason(orientation_margin, winning_free_score, &qc);
    qc.review_required = qc.review_reason.is_some();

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
            qc,
        },
        oriented_reverse,
    })
}

/// Mark a pair whose file names do not identify the forward and reverse reads.
pub fn flag_uncertain_roles(contig: &mut Contig) {
    if contig.qc.review_reason.is_none() {
        contig.qc.review_reason = Some("read roles are uncertain".to_string());
    }
    contig.qc.review_required = true;
}

fn choose_alignment(
    forward_seq: &str,
    reverse_seq: &str,
    free: Alignment,
    free_qc: AssemblyQc,
    overlap_ratio: f64,
    forward_q: Option<&[u8]>,
    reverse_q: Option<&[u8]>,
) -> (Alignment, &'static str, AssemblyQc) {
    if overlap_ratio <= PARTIAL {
        return (free, "free-end", free_qc);
    }
    let global = global_align(forward_seq, reverse_seq);
    let global_qc = measure(&global, forward_q, reverse_q);
    if overlap_ratio >= NEAR_FULL {
        if global_supported(&global_qc, &free_qc) {
            return (global, "global", global_qc);
        }
        return (free, "free-end", free_qc);
    }
    if better_candidate(&global_qc, &free_qc) {
        (global, "global", global_qc)
    } else {
        (free, "free-end", free_qc)
    }
}

fn global_supported(global: &AssemblyQc, free: &AssemblyQc) -> bool {
    global.dual_q20_conflicts <= free.dual_q20_conflicts
        && global.overlap_identity + f64::EPSILON >= free.overlap_identity
}

fn better_candidate(global: &AssemblyQc, free: &AssemblyQc) -> bool {
    if global.dual_q20_conflicts != free.dual_q20_conflicts {
        return global.dual_q20_conflicts < free.dual_q20_conflicts;
    }
    global.overlap_identity > free.overlap_identity
}

fn review_reason(margin: i32, winning_score: i32, qc: &AssemblyQc) -> Option<String> {
    if margin < MIN_ORIENTATION_MARGIN || margin.saturating_mul(10) < winning_score {
        return Some("orientation is uncertain".to_string());
    }
    if qc.overlap_length < MIN_OVERLAP {
        return Some("overlap is shorter than 40 bases".to_string());
    }
    if qc.dual_q20_columns > 0 {
        let rate = qc.dual_q20_conflicts as f64 / qc.dual_q20_columns as f64;
        if rate > MAX_Q20_CONFLICT_RATE {
            return Some("dual-Q20 conflicts exceed 5% of the overlap".to_string());
        }
    }
    if qc.called_identity < 0.90 {
        return Some("overlap identity is below 90%".to_string());
    }
    let span = qc.overlap_length + qc.internal_gaps;
    if span > 0 && (qc.internal_gaps as f64 / span as f64) > MAX_INTERNAL_GAP_RATE {
        return Some("internal gaps exceed 10% of the overlap".to_string());
    }
    None
}

fn measure(alignment: &Alignment, forward_q: Option<&[u8]>, reverse_q: Option<&[u8]>) -> AssemblyQc {
    let forward = alignment.aligned_a.as_bytes();
    let reverse = alignment.aligned_b.as_bytes();
    let n = forward.len().min(reverse.len());
    let mut overlap = 0usize;
    let mut matches = 0usize;
    let mut called = 0usize;
    let mut called_matches = 0usize;
    let mut dual_q20_columns = 0usize;
    let mut dual_q20_conflicts = 0usize;
    let mut dual_q30_columns = 0usize;
    let mut dual_q30_conflicts = 0usize;
    let mut forward_index = 0usize;
    let mut reverse_index = 0usize;
    let mut gap_at = vec![false; n];
    let mut called_at = vec![false; n];
    for column in 0..n {
        let forward_gap = forward[column] == b'-';
        let reverse_gap = reverse[column] == b'-';
        gap_at[column] = forward_gap || reverse_gap;
        if !forward_gap && !reverse_gap {
            overlap += 1;
            let forward_base = normalize_base(forward[column] as char);
            let reverse_base = normalize_base(reverse[column] as char);
            let same = forward_base == reverse_base;
            if same {
                matches += 1;
            }
            if matches!(forward_base, 'A' | 'C' | 'G' | 'T')
                && matches!(reverse_base, 'A' | 'C' | 'G' | 'T')
            {
                called_at[column] = true;
                called += 1;
                if same {
                    called_matches += 1;
                }
            }
            let left = forward_q.and_then(|values| values.get(forward_index)).copied();
            let right = reverse_q.and_then(|values| values.get(reverse_index)).copied();
            if let (Some(left), Some(right)) = (left, right) {
                if left >= 20 && right >= 20 {
                    dual_q20_columns += 1;
                    if !same {
                        dual_q20_conflicts += 1;
                    }
                }
                if left >= 30 && right >= 30 {
                    dual_q30_columns += 1;
                    if !same {
                        dual_q30_conflicts += 1;
                    }
                }
            }
        }
        if !forward_gap {
            forward_index += 1;
        }
        if !reverse_gap {
            reverse_index += 1;
        }
    }
    let internal_gaps = internal_gap_count(&gap_at, &called_at);
    AssemblyQc {
        method: "",
        overlap_ratio: 0.0,
        overlap_length: overlap,
        overlap_identity: if overlap == 0 {
            0.0
        } else {
            matches as f64 / overlap as f64
        },
        called_identity: if called == 0 {
            0.0
        } else {
            called_matches as f64 / called as f64
        },
        dual_q20_columns,
        dual_q20_conflicts,
        dual_q30_columns,
        dual_q30_conflicts,
        internal_gaps,
        orientation_margin: 0,
        review_required: false,
        review_reason: None,
    }
}

fn internal_gap_count(gap_at: &[bool], called_at: &[bool]) -> usize {
    let start = called_at
        .iter()
        .position(|called| *called)
        .unwrap_or(called_at.len());
    let end = called_at
        .iter()
        .rposition(|called| *called)
        .map(|index| index + 1)
        .unwrap_or(0);
    if end <= start {
        return 0;
    }
    gap_at[start..end].iter().filter(|gap| **gap).count()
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

    /// A non-repeating read, so it is not its own reverse complement.
    fn patterned(len: usize) -> String {
        const PATTERN: &[u8] = b"AAGTCGCTAGCATTCGGACT";
        (0..len)
            .map(|index| PATTERN[index % PATTERN.len()] as char)
            .collect()
    }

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
        let mut forward_seq = patterned(48);
        let mut reverse_seq = forward_seq.clone();
        forward_seq.replace_range(20..21, "A");
        reverse_seq.replace_range(20..21, "G");
        let mut forward_q = vec![40; 48];
        let mut reverse_q = vec![40; 48];
        forward_q[20] = 50;
        reverse_q[20] = 10;
        let forward = trace(&forward_seq, &forward_q);
        let reverse = trace(&reverse_seq, &reverse_q);
        let built = build(&forward, &reverse).unwrap();
        assert!(!built.contig.reverse_was_rc);
        assert_eq!(built.contig.sequence(), forward_seq);
        assert_eq!(built.contig.disagreements, 1);

        forward_q[20] = 5;
        reverse_q[20] = 30;
        let forward = trace(&forward_seq, &forward_q);
        let reverse = trace(&reverse_seq, &reverse_q);
        let built = build(&forward, &reverse).unwrap();
        assert_eq!(built.contig.sequence().as_bytes()[20], b'G');
    }

    #[test]
    fn an_equal_quality_mismatch_keeps_the_forward_base() {
        let mut forward_seq = patterned(48);
        let mut reverse_seq = forward_seq.clone();
        forward_seq.replace_range(20..21, "A");
        reverse_seq.replace_range(20..21, "G");
        let forward = trace(&forward_seq, &[20; 48]);
        let reverse = trace(&reverse_seq, &[20; 48]);
        let built = build(&forward, &reverse).unwrap();
        assert_eq!(built.contig.sequence(), forward_seq);
    }

    #[test]
    fn a_mismatch_without_quality_becomes_n() {
        let mut forward_seq = patterned(48);
        let mut reverse_seq = forward_seq.clone();
        forward_seq.replace_range(20..21, "A");
        reverse_seq.replace_range(20..21, "G");
        let mut forward = trace(&forward_seq, &[20; 48]);
        let mut reverse = trace(&reverse_seq, &[20; 48]);
        forward.qualities = None;
        reverse.qualities = None;
        let built = build(&forward, &reverse).unwrap();
        assert_eq!(built.contig.sequence().as_bytes()[20], b'N');
    }

    #[test]
    fn a_one_sided_gap_keeps_the_present_base() {
        let reverse_seq = patterned(48);
        let mut forward_seq = reverse_seq.clone();
        forward_seq.insert(20, 'T');
        let forward = trace(&forward_seq, &vec![30; 49]);
        let reverse = trace(&reverse_seq, &vec![40; 48]);
        let built = build(&forward, &reverse).unwrap();
        assert_eq!(built.contig.sequence(), forward_seq);
        assert_eq!(built.contig.aligned_forward.matches('-').count(), 0);
        assert_eq!(built.contig.aligned_reverse.matches('-').count(), 1);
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
        let mut forward_seq = patterned(48);
        let mut reverse_seq = forward_seq.clone();
        forward_seq.replace_range(20..21, "C");
        reverse_seq.replace_range(20..21, "G");
        let mut forward_q = vec![40; 48];
        let mut reverse_q = vec![40; 48];
        forward_q[20] = 5;
        reverse_q[20] = 30;
        let forward = trace(&forward_seq, &forward_q);
        let reverse = trace(&reverse_seq, &reverse_q);
        let mut contig = build(&forward, &reverse).unwrap().contig;
        assert_eq!(contig.sequence().as_bytes()[20], b'G');
        contig.cursor = 20;
        assert!(contig.adopt_forward(&forward));
        assert_eq!(contig.current_base(), Some('C'));
        assert!(contig.adopt_reverse(&reverse));
        assert_eq!(contig.current_base(), Some('G'));
        contig.set_base('t');
        assert_eq!(contig.current_base(), Some('T'));
        let column = contig.cells[20].column;
        contig.delete_base();
        assert_eq!(contig.len(), 47);
        assert_eq!(contig.cells[19].column, 19);
        assert_ne!(column, contig.cells[19].column);
        contig.cursor = 0;
        contig.jump_disagreement(1);
        assert_eq!(contig.cursor, 0);
    }

    #[test]
    fn a_sanger_length_pair_assembles() {
        let sequence = patterned(1200);
        let forward = trace(&sequence, &vec![40; 1200]);
        let reverse = trace(&sequence, &vec![30; 1200]);
        let started = std::time::Instant::now();
        let built = build(&forward, &reverse).unwrap();
        assert!(
            started.elapsed().as_millis() < 2_000,
            "{:?}",
            started.elapsed()
        );
        assert!(built.contig.len() > 1000);
        assert!(built.contig.score > 0);
        assert_eq!(built.contig.qc.method, "global");
        assert!(!built.contig.qc.review_required);
    }

    #[test]
    fn a_partial_overlap_keeps_the_free_end_alignment() {
        let overlap = patterned(80);
        let forward_seq = format!("{}{}", "CAGT".repeat(15), overlap);
        let oriented_reverse = format!("{}{}", overlap, "GTCA".repeat(15));
        let reverse_seq = reverse_complement(&oriented_reverse);
        let mut forward_q = vec![10; forward_seq.len()];
        forward_q[60..].fill(40);
        let reverse_q = vec![40; reverse_seq.len()];
        let forward = trace(&forward_seq, &forward_q);
        let reverse = trace(&reverse_seq, &reverse_q);
        let built = build(&forward, &reverse).unwrap();
        assert!(built.contig.reverse_was_rc);
        assert_eq!(built.contig.qc.method, "free-end");
        assert!(built.contig.qc.overlap_ratio < 0.75);
        assert!((built.contig.qc.overlap_identity - 1.0).abs() < f64::EPSILON);
        assert_eq!(built.contig.qc.dual_q20_conflicts, 0);
        assert!(!built.contig.qc.review_required);
        assert!(built.contig.sequence().contains(&overlap));
        assert!(built.contig.sequence().starts_with(&"CAGT".repeat(15)));
        assert_eq!(
            built.contig.qc.dual_q20_columns,
            built.contig.qc.overlap_length
        );
    }

    #[test]
    fn a_weak_overlap_is_marked_for_review() {
        let forward_seq = patterned(80);
        let reverse_seq = forward_seq.replace('A', "T");
        let forward = trace(&forward_seq, &vec![40; 80]);
        let reverse = trace(&reverse_seq, &vec![40; reverse_seq.len()]);
        let built = build(&forward, &reverse).unwrap();
        assert!(built.contig.qc.review_required);
    }

    #[test]
    fn jump_lands_on_the_next_disagreement() {
        let forward_seq = patterned(48);
        let mut reverse_seq = forward_seq.clone();
        reverse_seq.replace_range(20..21, "A");
        if reverse_seq.as_bytes()[20] == forward_seq.as_bytes()[20] {
            reverse_seq.replace_range(20..21, "C");
        }
        let forward = trace(&forward_seq, &[40; 48]);
        let reverse = trace(&reverse_seq, &[40; 48]);
        let mut contig = build(&forward, &reverse).unwrap().contig;
        contig.cursor = 0;
        contig.jump_disagreement(1);
        assert!(contig.column_disagrees(contig.cells[contig.cursor].column));
        assert_eq!(contig.cursor, 20);
    }
}
