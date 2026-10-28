use serde::Serialize;

use crate::trace::Trace;

#[derive(Debug, Clone, Serialize)]
pub struct Summary {
    pub path: String,
    pub file_name: String,
    pub channel_order: Option<String>,
    pub channel_order_raw: Option<String>,
    pub data_tag_numbers: Vec<i32>,
    pub sequence: Option<String>,
    pub sequence_tag: Option<String>,
    pub quality: Option<Vec<u8>>,
    pub quality_tag: Option<String>,
    pub peak_locations: Option<Vec<i32>>,
    pub sample_count: usize,
    pub base_count: usize,
    pub mean_quality: Option<f64>,
    pub q20_bases: Option<usize>,
    pub q20_fraction: Option<f64>,
    pub q30_bases: Option<usize>,
    pub q30_fraction: Option<f64>,
}

impl Summary {
    pub fn from_trace(trace: &Trace, path: &str) -> Self {
        let stats = trace.quality_stats();
        Self {
            path: path.to_string(),
            file_name: trace.file_name.clone(),
            channel_order: trace.channel_order.clone(),
            channel_order_raw: trace.channel_order_raw.clone(),
            data_tag_numbers: trace.data_tag_numbers.clone(),
            sequence: trace.bases.clone(),
            sequence_tag: trace.bases_tag.clone(),
            quality: trace.qualities.clone(),
            quality_tag: trace.quality_tag.clone(),
            peak_locations: trace.peak_locations.clone(),
            sample_count: trace.sample_count(),
            base_count: trace.base_count(),
            mean_quality: stats.as_ref().map(|stats| stats.mean),
            q20_bases: stats.as_ref().map(|stats| stats.q20),
            q20_fraction: stats.as_ref().map(|stats| fraction(stats.q20, stats.len)),
            q30_bases: stats.as_ref().map(|stats| stats.q30),
            q30_fraction: stats.as_ref().map(|stats| fraction(stats.q30, stats.len)),
        }
    }

    pub fn to_json(&self) -> String {
        serde_json::to_string_pretty(self).unwrap_or_else(|_| "{}".to_string())
    }

    pub fn to_text(&self) -> String {
        let mut out = String::new();
        out.push_str(&self.path);
        out.push('\n');
        let channels = self.channel_order.as_deref().unwrap_or("unknown");
        let tag = self.sequence_tag.as_deref().unwrap_or("no basecalls");
        out.push_str(&format!(
            "{} bases · {} samples · channels {} · {}\n",
            self.base_count, self.sample_count, channels, tag
        ));
        if let (Some(mean), Some(q20), Some(q30), Some(q20_fraction), Some(q30_fraction)) = (
            self.mean_quality,
            self.q20_bases,
            self.q30_bases,
            self.q20_fraction,
            self.q30_fraction,
        ) {
            out.push_str(&format!(
                "mean Q {mean:.1} · Q20 {q20}/{} ({:.0}%) · Q30 {q30}/{} ({:.0}%)\n",
                self.base_count,
                q20_fraction * 100.0,
                self.base_count,
                q30_fraction * 100.0,
            ));
        }
        out.push('\n');
        match &self.sequence {
            Some(sequence) => out.push_str(&wrap_text(sequence, 70)),
            None => out.push_str("(no basecalls)\n"),
        }
        out
    }
}

fn fraction(part: usize, whole: usize) -> f64 {
    if whole == 0 {
        0.0
    } else {
        part as f64 / whole as f64
    }
}

fn wrap_text(text: &str, width: usize) -> String {
    let mut out = String::new();
    let mut column = 0;
    for ch in text.chars() {
        if column == width {
            out.push('\n');
            column = 0;
        }
        out.push(ch);
        column += 1;
    }
    if !out.ends_with('\n') {
        out.push('\n');
    }
    out
}

#[cfg(test)]
mod tests {
    use super::Summary;
    use crate::trace::{demo_abif, read_bytes};

    #[test]
    fn report_names_the_edited_basecalls() {
        let trace = read_bytes(&demo_abif(), "mini.ab1").unwrap();
        let summary = Summary::from_trace(&trace, "fixtures/mini.ab1");
        let text = summary.to_text();
        assert!(text.contains("fixtures/mini.ab1"));
        assert!(text.contains("PBAS2"));
        assert!(text.contains("channels GATC"));
        assert!(text.contains("mean Q 35.0"));
        assert!(text.starts_with("fixtures/mini.ab1\n"));
        let json = summary.to_json();
        assert!(json.contains("\"sequence_tag\": \"PBAS2\""));
        assert!(json.contains("\"mean_quality\": 35.0"));
    }
}
