//! Minimal ABIF reader for Sanger `.ab1` chromatograms.
//!
//! Directory entries are 28 bytes, big-endian. Payloads of 4 bytes or fewer are
//! stored inline in the offset field; larger payloads are pointed at by that field.

use std::fmt;
use std::path::Path;

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum AbifError {
    NotAbif,
    Truncated(String),
    InvalidDirectory,
    UnsupportedDataType(u16),
    MissingTag { name: String, number: i32 },
    Io(String),
}

impl fmt::Display for AbifError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotAbif => write!(f, "not an ABIF/AB1 file (missing ABIF magic)"),
            Self::Truncated(what) => write!(f, "file truncated while reading {what}"),
            Self::InvalidDirectory => write!(f, "invalid ABIF directory"),
            Self::UnsupportedDataType(kind) => {
                write!(f, "unsupported ABIF element type {kind}")
            }
            Self::MissingTag { name, number } => {
                write!(f, "missing ABIF tag {name}{number}")
            }
            Self::Io(msg) => write!(f, "{msg}"),
        }
    }
}

impl std::error::Error for AbifError {}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct DirEntry {
    pub name: String,
    pub number: i32,
    pub element_type: u16,
    pub element_size: u16,
    pub element_count: i32,
    pub data_size: i32,
    pub data_offset: i32,
}

#[derive(Debug, Clone)]
pub struct AbifFile {
    data: Vec<u8>,
    pub directory: Vec<DirEntry>,
}

impl AbifFile {
    pub fn parse(data: &[u8]) -> Result<Self, AbifError> {
        if data.len() < 6 {
            return Err(AbifError::Truncated("header".into()));
        }
        if &data[0..4] != b"ABIF" {
            return Err(AbifError::NotAbif);
        }

        let root = read_dir_entry(data, 6)?;
        if root.element_count <= 0 || root.data_offset <= 0 {
            return Err(AbifError::InvalidDirectory);
        }
        let dir_count = root.element_count as usize;
        let dir_offset = root.data_offset as usize;
        let dir_bytes = dir_count
            .checked_mul(28)
            .ok_or(AbifError::InvalidDirectory)?;
        let dir_end = dir_offset
            .checked_add(dir_bytes)
            .ok_or(AbifError::InvalidDirectory)?;
        if dir_end > data.len() {
            return Err(AbifError::InvalidDirectory);
        }

        let mut directory = Vec::with_capacity(dir_count);
        for i in 0..dir_count {
            directory.push(read_dir_entry(data, dir_offset + i * 28)?);
        }
        Ok(Self {
            data: data.to_vec(),
            directory,
        })
    }

    pub fn open(path: &Path) -> Result<Self, AbifError> {
        let data = std::fs::read(path)
            .map_err(|err| AbifError::Io(format!("reading {}: {err}", path.display())))?;
        Self::parse(&data)
    }

    pub fn entry(&self, name: &str, number: i32) -> Option<&DirEntry> {
        self.directory
            .iter()
            .find(|entry| entry.name == name && entry.number == number)
    }

    pub fn bytes(&self, entry: &DirEntry) -> Result<&[u8], AbifError> {
        if entry.data_size < 0 || entry.data_offset < 0 {
            return Err(tag_truncated(entry));
        }
        let start = entry.data_offset as usize;
        let size = entry.data_size as usize;
        let end = start
            .checked_add(size)
            .ok_or_else(|| tag_truncated(entry))?;
        if end > self.data.len() {
            return Err(tag_truncated(entry));
        }
        Ok(&self.data[start..end])
    }

    pub fn read_ascii(&self, name: &str, number: i32) -> Result<String, AbifError> {
        let entry = self.need(name, number)?;
        let bytes = self.bytes(entry)?;
        Ok(decode_ascii(bytes))
    }

    pub fn read_u8s(&self, name: &str, number: i32) -> Result<Vec<u8>, AbifError> {
        let entry = self.need(name, number)?;
        let bytes = self.bytes(entry)?;
        let count = entry.element_count.max(0) as usize;
        Ok(bytes.iter().take(count).copied().collect())
    }

    pub fn read_u16s_entry(&self, entry: &DirEntry) -> Result<Vec<u16>, AbifError> {
        if entry.element_size != 2 {
            return Err(AbifError::UnsupportedDataType(entry.element_type));
        }
        let bytes = self.bytes(entry)?;
        let count = entry.element_count.max(0) as usize;
        let mut out = Vec::with_capacity(count.min(bytes.len() / 2));
        for i in 0..count {
            let offset = i * 2;
            if offset + 2 > bytes.len() {
                break;
            }
            out.push(u16::from_be_bytes([bytes[offset], bytes[offset + 1]]));
        }
        Ok(out)
    }

    pub fn read_i16_or_i32s(&self, name: &str, number: i32) -> Result<Vec<i32>, AbifError> {
        let entry = self.need(name, number)?;
        let bytes = self.bytes(entry)?;
        let count = entry.element_count.max(0) as usize;
        if entry.element_size == 2 {
            let mut out = Vec::with_capacity(count.min(bytes.len() / 2));
            for i in 0..count {
                let offset = i * 2;
                if offset + 2 > bytes.len() {
                    break;
                }
                let value = i16::from_be_bytes([bytes[offset], bytes[offset + 1]]);
                out.push(i32::from(value));
            }
            return Ok(out);
        }
        if entry.element_size == 4 {
            let mut out = Vec::with_capacity(count.min(bytes.len() / 4));
            for i in 0..count {
                let offset = i * 4;
                if offset + 4 > bytes.len() {
                    break;
                }
                out.push(i32::from_be_bytes([
                    bytes[offset],
                    bytes[offset + 1],
                    bytes[offset + 2],
                    bytes[offset + 3],
                ]));
            }
            return Ok(out);
        }
        Err(AbifError::UnsupportedDataType(entry.element_type))
    }

    fn need(&self, name: &str, number: i32) -> Result<&DirEntry, AbifError> {
        self.entry(name, number)
            .ok_or_else(|| AbifError::MissingTag {
                name: name.to_string(),
                number,
            })
    }
}

fn tag_truncated(entry: &DirEntry) -> AbifError {
    AbifError::Truncated(format!("tag {}{} bytes", entry.name, entry.number))
}

fn decode_ascii(bytes: &[u8]) -> String {
    if bytes.iter().any(|byte| !byte.is_ascii()) {
        return String::new();
    }
    let text = std::str::from_utf8(bytes).unwrap_or("");
    text.trim_matches(|ch: char| ch.is_control()).to_string()
}

fn read_dir_entry(data: &[u8], base: usize) -> Result<DirEntry, AbifError> {
    let raw = read_exact(data, base, 28, "directory entry")?;
    let name: String = raw[0..4].iter().copied().map(char::from).collect();
    let number = i32::from_be_bytes([raw[4], raw[5], raw[6], raw[7]]);
    let element_type = u16::from_be_bytes([raw[8], raw[9]]);
    let element_size = u16::from_be_bytes([raw[10], raw[11]]);
    let element_count = i32::from_be_bytes([raw[12], raw[13], raw[14], raw[15]]);
    let data_size = i32::from_be_bytes([raw[16], raw[17], raw[18], raw[19]]);
    let data_offset_field = i32::from_be_bytes([raw[20], raw[21], raw[22], raw[23]]);
    let data_offset = if data_size <= 4 {
        i32::try_from(base + 20).map_err(|_| AbifError::Truncated("directory entry".into()))?
    } else {
        data_offset_field
    };
    Ok(DirEntry {
        name,
        number,
        element_type,
        element_size,
        element_count,
        data_size,
        data_offset,
    })
}

fn read_exact<'a>(
    data: &'a [u8],
    offset: usize,
    len: usize,
    what: &str,
) -> Result<&'a [u8], AbifError> {
    let Some(end) = offset.checked_add(len) else {
        return Err(AbifError::Truncated(format!("{what} at {offset}")));
    };
    if end > data.len() {
        return Err(AbifError::Truncated(format!("{what} at {offset}")));
    }
    Ok(&data[offset..end])
}

#[cfg(test)]
#[derive(Clone)]
pub(crate) struct TestTag {
    pub name: &'static str,
    pub number: i32,
    pub element_type: u16,
    pub element_size: u16,
    pub payload: Vec<u8>,
}

#[cfg(test)]
pub(crate) fn build_abif(tags: &[TestTag]) -> Vec<u8> {
    let dir_offset = 34usize;
    let dir_bytes = tags.len() * 28;
    let mut file = vec![0u8; dir_offset + dir_bytes];
    file[0..4].copy_from_slice(b"ABIF");
    file[4..6].copy_from_slice(&101u16.to_be_bytes());
    write_entry(
        &mut file,
        6,
        "tdir",
        1,
        1023,
        28,
        tags.len() as i32,
        dir_bytes as i32,
        dir_offset as i32,
    );

    let mut cursor = dir_offset + dir_bytes;
    let mut external = Vec::new();
    for (index, tag) in tags.iter().enumerate() {
        let base = dir_offset + index * 28;
        let data_size = tag.payload.len() as i32;
        let element_count = if tag.element_size == 0 {
            0
        } else {
            (tag.payload.len() / tag.element_size as usize) as i32
        };
        let offset = if data_size <= 4 {
            (base + 20) as i32
        } else {
            let off = cursor as i32;
            cursor += tag.payload.len();
            off
        };
        write_entry(
            &mut file,
            base,
            tag.name,
            tag.number,
            tag.element_type,
            tag.element_size,
            element_count,
            data_size,
            offset,
        );
        if data_size <= 4 {
            let start = base + 20;
            file[start..start + tag.payload.len()].copy_from_slice(&tag.payload);
        } else {
            external.push((offset as usize, tag.payload.clone()));
        }
    }
    file.resize(cursor, 0);
    for (offset, payload) in external {
        file[offset..offset + payload.len()].copy_from_slice(&payload);
    }
    file
}

#[cfg(test)]
#[allow(clippy::too_many_arguments)]
fn write_entry(
    file: &mut [u8],
    base: usize,
    name: &str,
    number: i32,
    element_type: u16,
    element_size: u16,
    element_count: i32,
    data_size: i32,
    data_offset: i32,
) {
    let bytes = name.as_bytes();
    file[base..base + 4].copy_from_slice(&[
        bytes.first().copied().unwrap_or(b' '),
        bytes.get(1).copied().unwrap_or(b' '),
        bytes.get(2).copied().unwrap_or(b' '),
        bytes.get(3).copied().unwrap_or(b' '),
    ]);
    file[base + 4..base + 8].copy_from_slice(&number.to_be_bytes());
    file[base + 8..base + 10].copy_from_slice(&element_type.to_be_bytes());
    file[base + 10..base + 12].copy_from_slice(&element_size.to_be_bytes());
    file[base + 12..base + 16].copy_from_slice(&element_count.to_be_bytes());
    file[base + 16..base + 20].copy_from_slice(&data_size.to_be_bytes());
    file[base + 20..base + 24].copy_from_slice(&data_offset.to_be_bytes());
}

#[cfg(test)]
mod tests {
    use super::{AbifError, AbifFile};

    #[test]
    fn rejects_a_file_without_abif_magic() {
        let err = AbifFile::parse(b"HELLO!!").unwrap_err();
        assert_eq!(err, AbifError::NotAbif);
    }

    #[test]
    fn rejects_a_short_header() {
        let err = AbifFile::parse(b"ABIF").unwrap_err();
        assert!(matches!(err, AbifError::Truncated(_)));
    }

    #[test]
    fn rejects_an_empty_directory() {
        let mut data = vec![0u8; 34];
        data[0..4].copy_from_slice(b"ABIF");
        let err = AbifFile::parse(&data).unwrap_err();
        assert_eq!(err, AbifError::InvalidDirectory);
    }
}
