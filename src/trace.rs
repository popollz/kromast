//! Read one Sanger trace from an ABIF file.
//!
//! Channel choice follows SqTr: `DATA9`–`DATA12` when they agree, otherwise the
//! largest consistent 4-channel `DATA` set, otherwise `DATA1`–`DATA4`. Base calls
//! prefer tag 2 (`PBAS2`) over tag 1. `FWO_1` maps those channels onto A/C/G/T.

use std::collections::BTreeMap;
use std::path::Path;

use crate::abif::{AbifError, AbifFile, DirEntry};

#[derive(Debug, Clone)]
pub struct Trace {
    pub file_name: String,
    pub samples_a: Vec<u16>,
    pub samples_c: Vec<u16>,
    pub samples_g: Vec<u16>,
    pub samples_t: Vec<u16>,
    pub bases: Option<String>,
    pub bases_tag: Option<String>,
    pub peak_locations: Option<Vec<i32>>,
    pub peaks_tag: Option<String>,
    pub qualities: Option<Vec<u8>>,
    pub quality_tag: Option<String>,
    pub channel_order: Option<String>,
    pub channel_order_raw: Option<String>,
    pub data_tag_numbers: Vec<i32>,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct QualityStats {
    pub mean: f64,
    pub q20: usize,
    pub q30: usize,
    pub len: usize,
}

impl Trace {
    pub fn base_count(&self) -> usize {
        self.bases
            .as_ref()
            .map(|bases| bases.chars().count())
            .unwrap_or(0)
    }

    pub fn sample_count(&self) -> usize {
        self.samples_a
            .len()
            .min(self.samples_c.len())
            .min(self.samples_g.len())
            .min(self.samples_t.len())
    }

    pub fn base_at(&self, index: usize) -> Option<char> {
        self.bases.as_ref()?.chars().nth(index)
    }

    pub fn quality_at(&self, index: usize) -> Option<u8> {
        self.qualities.as_ref()?.get(index).copied()
    }

    pub fn quality_stats(&self) -> Option<QualityStats> {
        let qualities = self.qualities.as_ref()?;
        if qualities.is_empty() {
            return None;
        }
        let sum: u64 = qualities.iter().map(|value| u64::from(*value)).sum();
        Some(QualityStats {
            mean: sum as f64 / qualities.len() as f64,
            q20: qualities.iter().filter(|value| **value >= 20).count(),
            q30: qualities.iter().filter(|value| **value >= 30).count(),
            len: qualities.len(),
        })
    }
}

pub fn read_path(path: &Path) -> Result<Trace, AbifError> {
    let data = std::fs::read(path)
        .map_err(|err| AbifError::Io(format!("reading {}: {err}", path.display())))?;
    let file_name = path
        .file_name()
        .map(|name| name.to_string_lossy().into_owned())
        .unwrap_or_else(|| "trace.ab1".to_string());
    read_bytes(&data, &file_name)
}

pub fn read_bytes(data: &[u8], file_name: &str) -> Result<Trace, AbifError> {
    let abif = AbifFile::parse(data)?;
    let (entries, sample_count) = find_best_trace(&abif)?;
    let data_tag_numbers = entries.iter().map(|entry| entry.number).collect();
    let arrays = entries
        .iter()
        .map(|entry| abif.read_u16s_entry(entry))
        .collect::<Result<Vec<_>, _>>()?;
    let arrays = pad4(arrays);
    let channel_order_raw = abif
        .read_ascii("FWO_", 1)
        .ok()
        .filter(|text| !text.is_empty());
    let parsed_order = channel_order_raw.as_deref().and_then(parse_fwo);
    let expected = sample_count.max(0) as usize;
    let chosen = match parsed_order {
        Some(order) => {
            let mapped = assign(order, &arrays);
            if expected > 0 && mapped.iter().all(|samples| samples.len() == expected) {
                mapped
            } else {
                arrays
            }
        }
        None => arrays,
    };
    let [samples_a, samples_c, samples_g, samples_t] = chosen;
    let (bases, bases_tag) = read_best_ascii(&abif, &[("PBAS", 2), ("PBAS", 1)]);
    let (qualities, quality_tag) = read_best_u8s(&abif, &[("PCON", 2), ("PCON", 1)]);
    let (peak_locations, peaks_tag) = read_best_peaks(&abif, &[("PLOC", 2), ("PLOC", 1)]);
    let channel_order = parsed_order.map(|bases| bases.iter().collect());

    Ok(Trace {
        file_name: file_name.to_string(),
        samples_a,
        samples_c,
        samples_g,
        samples_t,
        bases,
        bases_tag,
        peak_locations,
        peaks_tag,
        qualities,
        quality_tag,
        channel_order,
        channel_order_raw,
        data_tag_numbers,
    })
}

/// Keep A/C/G/T letters. `Some` only when exactly four remain.
pub fn parse_fwo(raw: &str) -> Option<[char; 4]> {
    let bases: Vec<char> = raw
        .trim()
        .chars()
        .filter(|ch| matches!(ch, 'A' | 'C' | 'G' | 'T'))
        .collect();
    if bases.len() == 4 {
        Some([bases[0], bases[1], bases[2], bases[3]])
    } else {
        None
    }
}

/// Sample index of a base. Past the last base, this is the trace length.
pub fn sample_index(trace: &Trace, index: usize) -> usize {
    let samples = trace.sample_count();
    let bases = trace.base_count().max(1);
    if let Some(peaks) = &trace.peak_locations
        && let Some(&peak) = peaks.get(index)
    {
        return (peak.max(0) as usize).min(samples);
    }
    if index >= trace.base_count() {
        return samples;
    }
    index.saturating_mul(samples) / bases
}

/// Where a base sits inside a sample window, from 0 at the left edge to 1 at the right.
pub fn peak_fraction(trace: &Trace, index: usize, sample_start: usize, sample_end: usize) -> f64 {
    if sample_end <= sample_start {
        return 0.0;
    }
    let sample = sample_index(trace, index).min(sample_end);
    let relative = sample.saturating_sub(sample_start) as f64 / (sample_end - sample_start) as f64;
    relative.clamp(0.0, 1.0)
}

/// Inclusive-exclusive sample range covering `shown` bases, with a little padding.
pub fn sample_window(trace: &Trace, start: usize, shown: usize) -> (usize, usize) {
    let samples = trace.sample_count();
    if samples == 0 {
        return (0, 0);
    }
    let bases = trace.base_count();
    if bases == 0 || shown == 0 {
        return (0, samples);
    }
    let first = sample_index(trace, start.min(bases));
    let last = if start + shown >= bases {
        samples
    } else {
        sample_index(trace, start + shown)
    };
    let span = last.saturating_sub(first).max(1);
    let pad = (span / shown.max(1) / 2).max(1);
    let start_sample = first.saturating_sub(pad);
    let end_sample = (last + pad).min(samples).max(start_sample + 1);
    (start_sample, end_sample)
}

/// Linear samples across `[start, end)`, one point per screen column.
pub fn resample(samples: &[u16], start: usize, end: usize, points: usize) -> Vec<(f64, u16)> {
    if samples.is_empty() || points == 0 || start >= samples.len() {
        return Vec::new();
    }
    let end = end.min(samples.len());
    if end <= start {
        return Vec::new();
    }
    let first = start as f64;
    let last = (end - 1) as f64;
    let mut out = Vec::with_capacity(points);
    for i in 0..points {
        let t = if points == 1 {
            0.0
        } else {
            i as f64 / (points - 1) as f64
        };
        let pos = first + t * (last - first);
        out.push((i as f64 + 0.5, sample_at(samples, pos)));
    }
    out
}

fn sample_at(samples: &[u16], pos: f64) -> u16 {
    let last = samples.len() - 1;
    let pos = pos.clamp(0.0, last as f64);
    let index = (pos.floor() as usize).min(last);
    let frac = pos - index as f64;
    let left = f64::from(samples[index]);
    let right = f64::from(samples[(index + 1).min(last)]);
    (left + (right - left) * frac).round() as u16
}

/// Bucket `[start, end)` down to at most `points` columns, keeping the peak in each bucket.
pub fn downsample(samples: &[u16], start: usize, end: usize, points: usize) -> Vec<(f64, u16)> {
    if samples.is_empty() || points == 0 || start >= samples.len() {
        return Vec::new();
    }
    let end = end.min(samples.len());
    if end <= start {
        return Vec::new();
    }
    let len = end - start;
    let points = points.min(len);
    let mut out = Vec::with_capacity(points);
    for i in 0..points {
        let from = start + i * len / points;
        let to = start + (i + 1) * len / points;
        let peak = samples[from..to].iter().copied().max().unwrap_or(0);
        out.push((i as f64 + 0.5, peak));
    }
    out
}

fn find_best_trace(abif: &AbifFile) -> Result<(Vec<DirEntry>, i32), AbifError> {
    let classic = [9, 10, 11, 12]
        .into_iter()
        .filter_map(|number| abif.entry("DATA", number).cloned())
        .collect::<Vec<_>>();
    if classic.len() == 4 {
        let count = classic[0].element_count;
        if classic.iter().all(|entry| entry.element_count == count) {
            return Ok((classic, count));
        }
    }

    let mut groups: BTreeMap<i32, Vec<DirEntry>> = BTreeMap::new();
    for entry in &abif.directory {
        let size_matches = entry.data_size
            == entry
                .element_count
                .saturating_mul(i32::from(entry.element_size));
        if entry.name == "DATA"
            && entry.element_size == 2
            && entry.element_count > 200
            && size_matches
        {
            groups
                .entry(entry.element_count)
                .or_default()
                .push(entry.clone());
        }
    }
    if let Some((count, entries)) = groups
        .iter()
        .filter(|(_, entries)| entries.len() >= 4)
        .max_by(|left, right| left.0.cmp(right.0).then(left.1.len().cmp(&right.1.len())))
    {
        let mut entries = entries.clone();
        entries.sort_by_key(|entry| entry.number);
        entries.truncate(4);
        return Ok((entries, *count));
    }

    let first = [1, 2, 3, 4]
        .into_iter()
        .filter_map(|number| abif.entry("DATA", number).cloned())
        .collect::<Vec<_>>();
    if first.len() == 4 {
        let count = first[0].element_count;
        return Ok((first, count));
    }
    Err(AbifError::MissingTag {
        name: "DATA".into(),
        number: 9,
    })
}

fn pad4(mut arrays: Vec<Vec<u16>>) -> [Vec<u16>; 4] {
    if arrays.len() < 4 {
        let first = arrays.first().cloned().unwrap_or_default();
        while arrays.len() < 4 {
            arrays.push(first.clone());
        }
    }
    let mut it = arrays.into_iter();
    [
        it.next().unwrap_or_default(),
        it.next().unwrap_or_default(),
        it.next().unwrap_or_default(),
        it.next().unwrap_or_default(),
    ]
}

fn assign(order: [char; 4], arrays: &[Vec<u16>]) -> [Vec<u16>; 4] {
    let mut slots: [Option<Vec<u16>>; 4] = std::array::from_fn(|_| None);
    for (index, base) in order.iter().enumerate() {
        let Some(samples) = arrays.get(index) else {
            continue;
        };
        let slot = match base {
            'A' => 0,
            'C' => 1,
            'G' => 2,
            'T' => 3,
            _ => continue,
        };
        slots[slot] = Some(samples.clone());
    }
    slots.map(|samples| samples.unwrap_or_default())
}

fn read_best_ascii(
    abif: &AbifFile,
    candidates: &[(&str, i32)],
) -> (Option<String>, Option<String>) {
    for (name, number) in candidates {
        if let Ok(text) = abif.read_ascii(name, *number)
            && !text.is_empty()
        {
            return (Some(text), Some(format!("{name}{number}")));
        }
    }
    (None, None)
}

fn read_best_u8s(abif: &AbifFile, candidates: &[(&str, i32)]) -> (Option<Vec<u8>>, Option<String>) {
    for (name, number) in candidates {
        if let Ok(values) = abif.read_u8s(name, *number)
            && !values.is_empty()
        {
            return (Some(values), Some(format!("{name}{number}")));
        }
    }
    (None, None)
}

fn read_best_peaks(
    abif: &AbifFile,
    candidates: &[(&str, i32)],
) -> (Option<Vec<i32>>, Option<String>) {
    for (name, number) in candidates {
        if let Ok(values) = abif.read_i16_or_i32s(name, *number)
            && !values.is_empty()
        {
            return (Some(values), Some(format!("{name}{number}")));
        }
    }
    (None, None)
}

#[cfg(test)]
fn ascii_tag(name: &'static str, number: i32, text: &str) -> crate::abif::TestTag {
    crate::abif::TestTag {
        name,
        number,
        element_type: 2,
        element_size: 1,
        payload: text.as_bytes().to_vec(),
    }
}

#[cfg(test)]
fn u8_tag(name: &'static str, number: i32, values: &[u8]) -> crate::abif::TestTag {
    crate::abif::TestTag {
        name,
        number,
        element_type: 1,
        element_size: 1,
        payload: values.to_vec(),
    }
}

#[cfg(test)]
fn u16_tag(name: &'static str, number: i32, values: &[u16]) -> crate::abif::TestTag {
    let mut payload = Vec::with_capacity(values.len() * 2);
    for value in values {
        payload.extend_from_slice(&value.to_be_bytes());
    }
    crate::abif::TestTag {
        name,
        number,
        element_type: 4,
        element_size: 2,
        payload,
    }
}

#[cfg(test)]
fn i16_tag(name: &'static str, number: i32, values: &[i32]) -> crate::abif::TestTag {
    let mut payload = Vec::with_capacity(values.len() * 2);
    for value in values {
        payload.extend_from_slice(&(*value as i16).to_be_bytes());
    }
    crate::abif::TestTag {
        name,
        number,
        element_type: 4,
        element_size: 2,
        payload,
    }
}

#[cfg(test)]
pub(crate) fn demo_sequence() -> String {
    "ACGT".repeat(12)
}

#[cfg(test)]
pub(crate) fn demo_abif() -> Vec<u8> {
    let sequence = demo_sequence();
    let peaks: Vec<i32> = (0..sequence.chars().count())
        .map(|index| 8 + index as i32 * 8)
        .collect();
    let qualities: Vec<u8> = (0..sequence.chars().count())
        .map(|index| {
            if index >= 44 {
                12
            } else if index >= 36 {
                24
            } else {
                40
            }
        })
        .collect();
    let paint = |base: char| paint_channel(400, &sequence, base, &peaks);
    crate::abif::build_abif(&[
        ascii_tag("FWO_", 1, "GATC"),
        ascii_tag("PBAS", 1, &"N".repeat(sequence.len())),
        ascii_tag("PBAS", 2, &sequence),
        u8_tag("PCON", 2, &qualities),
        i16_tag("PLOC", 2, &peaks),
        u16_tag("DATA", 9, &paint('G')),
        u16_tag("DATA", 10, &paint('A')),
        u16_tag("DATA", 11, &paint('T')),
        u16_tag("DATA", 12, &paint('C')),
    ])
}

#[cfg(test)]
fn paint_channel(len: usize, bases: &str, which: char, peaks: &[i32]) -> Vec<u16> {
    let mut samples = vec![40u16; len];
    for (index, base) in bases.chars().enumerate() {
        if base != which {
            continue;
        }
        let center = peaks[index] as usize;
        for (distance, height) in [900u16, 700, 450, 220, 80].into_iter().enumerate() {
            if let Some(left) = center.checked_sub(distance)
                && left < len
            {
                samples[left] = samples[left].max(height);
            }
            if center + distance < len {
                let right = center + distance;
                samples[right] = samples[right].max(height);
            }
        }
    }
    samples
}

#[cfg(test)]
mod tests {
    use super::{Trace, downsample, parse_fwo, peak_fraction, read_bytes, resample, sample_index};
    use crate::abif::{AbifError, build_abif};

    #[test]
    fn parse_fwo_matches_seqtrace() {
        assert_eq!(parse_fwo("ACGT"), Some(['A', 'C', 'G', 'T']));
        assert_eq!(parse_fwo("GATC"), Some(['G', 'A', 'T', 'C']));
        assert_eq!(parse_fwo("TGCA"), Some(['T', 'G', 'C', 'A']));
        assert_eq!(parse_fwo("  ACGT\n"), Some(['A', 'C', 'G', 'T']));
        assert_eq!(parse_fwo("\tGATC  "), Some(['G', 'A', 'T', 'C']));
        assert_eq!(parse_fwo("A-C-G-T"), Some(['A', 'C', 'G', 'T']));
        assert_eq!(parse_fwo("A C G T"), Some(['A', 'C', 'G', 'T']));
        assert_eq!(parse_fwo(""), None);
        assert_eq!(parse_fwo("   "), None);
        assert_eq!(parse_fwo("A"), None);
        assert_eq!(parse_fwo("ACG"), None);
        assert_eq!(parse_fwo("xyz"), None);
        assert_eq!(parse_fwo("ACGTA"), None);
        assert_eq!(parse_fwo("AACCGGTT"), None);
        assert_eq!(parse_fwo("acgt"), None);
    }

    #[test]
    fn demo_trace_maps_channels_and_prefers_edited_basecalls() {
        let trace = read_bytes(&super::demo_abif(), "mini.ab1").unwrap();
        assert_eq!(trace.channel_order.as_deref(), Some("GATC"));
        assert_eq!(trace.bases_tag.as_deref(), Some("PBAS2"));
        assert_eq!(
            trace.bases.as_deref(),
            Some(super::demo_sequence().as_str())
        );
        assert_eq!(trace.quality_tag.as_deref(), Some("PCON2"));
        assert_eq!(trace.peaks_tag.as_deref(), Some("PLOC2"));
        assert_eq!(trace.data_tag_numbers, vec![9, 10, 11, 12]);
        assert_eq!(trace.sample_count(), 400);
        assert_eq!(trace.base_count(), 48);
        assert_eq!(trace.samples_a[8], 900);
        assert_eq!(trace.samples_c[8], 40);
        assert_eq!(trace.samples_c[16], 900);
        assert_eq!(trace.qualities.as_ref().unwrap()[47], 12);
        assert_eq!(trace.peak_locations.as_ref().unwrap()[1], 16);
        let stats = trace.quality_stats().unwrap();
        assert!((stats.mean - 35.0).abs() < f64::EPSILON);
        assert_eq!(stats.q20, 44);
        assert_eq!(stats.q30, 36);
    }

    #[test]
    fn falls_back_to_data_1_through_4() {
        let primary = vec![7u16; 50];
        let other = vec![1u16; 50];
        let bytes = build_abif(&[
            super::u16_tag("DATA", 1, &primary),
            super::u16_tag("DATA", 2, &other),
            super::u16_tag("DATA", 3, &other),
            super::u16_tag("DATA", 4, &other),
        ]);
        let trace = read_bytes(&bytes, "short.ab1").unwrap();
        assert_eq!(trace.data_tag_numbers, vec![1, 2, 3, 4]);
        assert_eq!(trace.samples_a[0], 7);
        assert_eq!(trace.samples_c[0], 1);
        assert!(trace.channel_order.is_none());
    }

    #[test]
    fn prefers_classic_data_9_through_12() {
        let long = vec![1u16; 500];
        let bytes = build_abif(&[
            super::u16_tag("DATA", 1, &long),
            super::u16_tag("DATA", 2, &long),
            super::u16_tag("DATA", 3, &long),
            super::u16_tag("DATA", 4, &long),
            super::u16_tag("DATA", 9, &vec![7u16; 220]),
            super::u16_tag("DATA", 10, &vec![8u16; 220]),
            super::u16_tag("DATA", 11, &vec![9u16; 220]),
            super::u16_tag("DATA", 12, &vec![6u16; 220]),
        ]);
        let trace = read_bytes(&bytes, "classic.ab1").unwrap();
        assert_eq!(trace.data_tag_numbers, vec![9, 10, 11, 12]);
        assert_eq!(trace.samples_a[0], 7);
        assert_eq!(trace.samples_c[0], 8);
    }

    #[test]
    fn missing_trace_is_an_error() {
        let bytes = build_abif(&[super::ascii_tag("PBAS", 1, "ACGT")]);
        let err = read_bytes(&bytes, "empty.ab1").unwrap_err();
        assert!(matches!(err, AbifError::MissingTag { number: 9, .. }));
    }

    #[test]
    fn resample_interpolates_between_samples() {
        let samples = [0, 0, 100, 0];
        let out = resample(&samples, 0, 4, 3);
        assert_eq!(out, vec![(0.5, 0), (1.5, 50), (2.5, 0)]);
    }

    #[test]
    fn downsample_keeps_the_peak_in_each_bucket() {
        let samples = [1, 5, 2, 9];
        let out = downsample(&samples, 0, 4, 2);
        assert_eq!(out, vec![(0.5, 5), (1.5, 9)]);
    }

    #[test]
    fn peak_fraction_follows_uneven_spacing() {
        let trace = Trace {
            file_name: "t.ab1".into(),
            samples_a: vec![0; 100],
            samples_c: vec![0; 100],
            samples_g: vec![0; 100],
            samples_t: vec![0; 100],
            bases: Some("AC".into()),
            bases_tag: None,
            peak_locations: Some(vec![10, 90]),
            peaks_tag: None,
            qualities: None,
            quality_tag: None,
            channel_order: None,
            channel_order_raw: None,
            data_tag_numbers: vec![],
        };
        assert!((peak_fraction(&trace, 0, 0, 100) - 0.10).abs() < 0.001);
        assert!((peak_fraction(&trace, 1, 0, 100) - 0.90).abs() < 0.001);
    }

    #[test]
    fn sample_index_uses_peak_locations() {
        let trace = Trace {
            file_name: "t.ab1".into(),
            samples_a: vec![0; 100],
            samples_c: vec![0; 100],
            samples_g: vec![0; 100],
            samples_t: vec![0; 100],
            bases: Some("AC".into()),
            bases_tag: None,
            peak_locations: Some(vec![10, 40]),
            peaks_tag: None,
            qualities: None,
            quality_tag: None,
            channel_order: None,
            channel_order_raw: None,
            data_tag_numbers: vec![],
        };
        assert_eq!(sample_index(&trace, 0), 10);
        assert_eq!(sample_index(&trace, 1), 40);
        assert_eq!(sample_index(&trace, 2), 100);
    }

    #[test]
    #[ignore = "writes fixtures/mini.ab1 for manual runs"]
    fn export_fixture() {
        let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("fixtures/mini.ab1");
        std::fs::create_dir_all(path.parent().unwrap()).unwrap();
        std::fs::write(path, super::demo_abif()).unwrap();
    }
}
