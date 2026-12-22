//! Order two chromatograms into forward then reverse.
//!
//! Names follow the same cues as SqTr: `…_1_F`, `…_2_R`, `M13F` / `M13R`,
//! and a trailing `F` or `R` (`63F`, `1387R`).

use crate::trace::Trace;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Role {
    Forward,
    Reverse,
    Unknown,
}

pub fn role(file_name: &str) -> Role {
    let stem = file_name.rsplit_once('.').map_or(file_name, |(stem, ext)| {
        if ext.eq_ignore_ascii_case("ab1") || ext.eq_ignore_ascii_case("abi") {
            stem
        } else {
            file_name
        }
    });
    let lower = stem.to_ascii_lowercase();
    if lower.ends_with("1_f") || lower.contains("m13f") {
        return Role::Forward;
    }
    if lower.ends_with("2_r") || lower.contains("m13r") {
        return Role::Reverse;
    }
    let bytes = lower.as_bytes();
    let Some((last, rest)) = bytes.split_last() else {
        return Role::Unknown;
    };
    let role = match last {
        b'f' => Role::Forward,
        b'r' => Role::Reverse,
        _ => return Role::Unknown,
    };
    match rest.last() {
        Some(b'_' | b'-' | b' ') => role,
        Some(byte) if byte.is_ascii_digit() => role,
        _ => Role::Unknown,
    }
}

/// True when the two names identify one forward read and one reverse read.
pub fn roles_certain(forward_name: &str, reverse_name: &str) -> bool {
    matches!(
        (role(forward_name), role(reverse_name)),
        (Role::Forward, Role::Reverse) | (Role::Forward, Role::Unknown) | (Role::Unknown, Role::Reverse)
    ) && role(forward_name) != role(reverse_name)
}

/// One trace stays a single lane. Two traces become forward then reverse.
pub fn arrange(mut traces: Vec<Trace>) -> Vec<(String, Trace)> {
    match traces.len() {
        0 => Vec::new(),
        1 => vec![("trace".to_string(), traces.remove(0))],
        _ => {
            let second = traces.remove(1);
            let first = traces.remove(0);
            let (forward, reverse) = order(first, second);
            vec![("F".to_string(), forward), ("R".to_string(), reverse)]
        }
    }
}

fn order(first: Trace, second: Trace) -> (Trace, Trace) {
    let left = role(&first.file_name);
    let right = role(&second.file_name);
    if left == Role::Forward && right != Role::Forward {
        return (first, second);
    }
    if right == Role::Forward && left != Role::Forward {
        return (second, first);
    }
    if left == Role::Reverse && right != Role::Reverse {
        return (second, first);
    }
    if right == Role::Reverse && left != Role::Reverse {
        return (first, second);
    }
    (first, second)
}

#[cfg(test)]
mod tests {
    use super::{Role, arrange, role, roles_certain};
    use crate::trace::Trace;

    fn named(file_name: &str) -> Trace {
        Trace {
            file_name: file_name.into(),
            samples_a: vec![1],
            samples_c: vec![1],
            samples_g: vec![1],
            samples_t: vec![1],
            bases: Some("A".into()),
            bases_tag: None,
            peak_locations: None,
            peaks_tag: None,
            qualities: Some(vec![30]),
            quality_tag: None,
            channel_order: None,
            channel_order_raw: None,
            data_tag_numbers: vec![],
        }
    }

    #[test]
    fn names_match_seqtrace_roles() {
        assert_eq!(role("1st_BASE_4801910_AW-1_63F.ab1"), Role::Forward);
        assert_eq!(role("1st_BASE_4801911_AW-1_1387R.ab1"), Role::Reverse);
        assert_eq!(role("Achl_ACHLO040-09_1_F.ab1"), Role::Forward);
        assert_eq!(role("Achl_ACHLO040-09_2_R.ab1"), Role::Reverse);
        assert_eq!(role("1st_BASE_5723180_LipU6_M13F_-20_.ab1"), Role::Forward);
        assert_eq!(
            role("1st_BASE_5726344_LipU6_M13R-pUC_-40_.ab1"),
            Role::Reverse
        );
        assert_eq!(role("mini.ab1"), Role::Unknown);
        assert_eq!(role("Sample 12 F.ab1"), Role::Forward);
        assert_eq!(role("Sample 12 R.ab1"), Role::Reverse);
        assert!(roles_certain("sample_63F.ab1", "sample_1387R.ab1"));
        assert!(!roles_certain("mini.ab1", "other.ab1"));
    }

    #[test]
    fn reverse_given_first_still_lands_on_the_bottom() {
        let lanes = arrange(vec![
            named("1st_BASE_4801911_AW-1_1387R.ab1"),
            named("1st_BASE_4801910_AW-1_63F.ab1"),
        ]);
        assert_eq!(lanes[0].0, "F");
        assert_eq!(lanes[0].1.file_name, "1st_BASE_4801910_AW-1_63F.ab1");
        assert_eq!(lanes[1].0, "R");
        assert_eq!(lanes[1].1.file_name, "1st_BASE_4801911_AW-1_1387R.ab1");
    }
}
