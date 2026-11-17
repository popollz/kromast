//! FASTA text for one called sequence.

use std::path::Path;

const LINE: usize = 70;

pub fn stem(file_name: &str) -> String {
    let stem = file_name.rsplit_once('.').map_or(file_name, |(stem, ext)| {
        if ext.eq_ignore_ascii_case("ab1")
            || ext.eq_ignore_ascii_case("abi")
            || ext.eq_ignore_ascii_case("fasta")
        {
            stem
        } else {
            file_name
        }
    });
    if stem.is_empty() {
        "sequence".to_string()
    } else {
        stem.to_string()
    }
}

pub fn format_fasta(header: &str, sequence: &str) -> String {
    let header = header.replace(['\n', '\r'], " ");
    let bases: String = sequence
        .chars()
        .filter(|base| !base.is_whitespace())
        .collect();
    let mut out = format!(">{header}\n");
    let bytes = bases.as_bytes();
    if bytes.is_empty() {
        out.push('\n');
        return out;
    }
    for (index, chunk) in bytes.chunks(LINE).enumerate() {
        if index > 0 {
            out.push('\n');
        }
        out.push_str(std::str::from_utf8(chunk).unwrap_or(""));
    }
    out.push('\n');
    out
}

/// Turn a typed label into a FASTA file name in the current folder.
pub fn fasta_file_name(name: &str) -> Result<String, String> {
    let trimmed = name.trim();
    if trimmed.is_empty() {
        return Err("type a name".to_string());
    }
    if trimmed.contains(['/', '\\', '\0']) {
        return Err("the name stays in this folder".to_string());
    }
    if trimmed
        .chars()
        .any(|ch| matches!(ch, '<' | '>' | ':' | '"' | '|' | '?' | '*'))
        || trimmed.ends_with(' ')
        || trimmed.ends_with('.')
    {
        return Err("that name is not valid on Windows".to_string());
    }
    let stem = trimmed
        .strip_suffix(".fasta")
        .or_else(|| trimmed.strip_suffix(".FASTA"))
        .unwrap_or(trimmed)
        .trim();
    if stem.is_empty() || stem == "." || stem == ".." {
        return Err("type a name".to_string());
    }
    if is_windows_device(stem) {
        return Err("that name is not valid on Windows".to_string());
    }
    Ok(format!("{stem}.fasta"))
}

fn is_windows_device(stem: &str) -> bool {
    let base = stem.split(['.', ':']).next().unwrap_or(stem);
    matches!(
        base.to_ascii_uppercase().as_str(),
        "CON"
            | "PRN"
            | "AUX"
            | "NUL"
            | "COM1"
            | "COM2"
            | "COM3"
            | "COM4"
            | "COM5"
            | "COM6"
            | "COM7"
            | "COM8"
            | "COM9"
            | "LPT1"
            | "LPT2"
            | "LPT3"
            | "LPT4"
            | "LPT5"
            | "LPT6"
            | "LPT7"
            | "LPT8"
            | "LPT9"
    )
}

pub fn write(path: &Path, header: &str, sequence: &str) -> Result<(), String> {
    std::fs::write(path, format_fasta(header, sequence))
        .map_err(|err| format!("cannot write {}: {err}", path.display()))
}

#[cfg(test)]
mod tests {
    use super::{fasta_file_name, format_fasta, stem};

    #[test]
    fn wraps_the_sequence_at_seventy_bases() {
        let text = format_fasta("sample consensus", &"ACGT".repeat(20));
        let mut lines = text.lines();
        assert_eq!(lines.next(), Some(">sample consensus"));
        assert_eq!(lines.next().unwrap().len(), 70);
        assert_eq!(lines.next().unwrap().len(), 10);
        assert!(lines.next().is_none());
    }

    #[test]
    fn a_typed_name_becomes_one_fasta_file() {
        assert_eq!(fasta_file_name("  AW-1 ").unwrap(), "AW-1.fasta");
        assert_eq!(fasta_file_name("AW-1.fasta").unwrap(), "AW-1.fasta");
        assert!(fasta_file_name(" ").is_err());
        assert!(fasta_file_name("../secret").is_err());
        assert!(fasta_file_name("CON").is_err());
        assert!(fasta_file_name("read:1").is_err());
        assert!(fasta_file_name("read.").is_err());
    }

    #[test]
    fn stem_drops_a_trace_extension() {
        assert_eq!(stem("AW-1_63F.ab1"), "AW-1_63F");
        assert_eq!(stem("read.ABI"), "read");
        assert_eq!(stem("already.fasta"), "already");
    }
}
