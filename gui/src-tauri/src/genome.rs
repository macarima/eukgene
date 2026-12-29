//! Reads a genome once: checks it, measures it and writes its .fai index.
//! A gzipped file, one with uneven lines that no index can describe, or one with
//! Windows line ends, which Tiberius counts as bases, is rewritten first.
use std::collections::HashSet;
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Read, Write};
use std::path::{Path, PathBuf};

const LINE: usize = 80;

#[derive(serde::Serialize, Clone, Debug, PartialEq)]
pub struct Summary {
    pub bases: u64,
    pub sequences: usize,
    pub longest: u64,
}

pub struct Scan {
    pub summary: Summary,
    fai: Option<String>, // None when the file has to be rewritten
    gzip: bool,
}

struct Record {
    name: String,
    length: u64,
    offset: u64,
    line_bases: u64,
    line_width: u64,
    ended: bool, // a shorter line was seen, so it must be the last one
}

fn open(path: &Path) -> io::Result<(Box<dyn BufRead>, bool)> {
    let mut magic = [0u8; 2];
    let n = File::open(path)?.read(&mut magic)?;
    let file = BufReader::with_capacity(1 << 20, File::open(path)?);
    if n == 2 && magic == [0x1f, 0x8b] {
        Ok((Box::new(BufReader::with_capacity(1 << 20, flate2::bufread::MultiGzDecoder::new(file))), true))
    } else {
        Ok((Box::new(file), false))
    }
}

/// Errors are codes that the window translates.
pub fn scan(path: &Path) -> Result<Scan, String> {
    let (mut input, gzip) = open(path).map_err(|e| format!("read:{e}"))?;
    let mut records: Vec<Record> = Vec::new();
    let mut names = HashSet::new();
    let (mut offset, mut even) = (0u64, true);
    let (mut nucleotides, mut other) = (0u64, 0u64);
    let mut line = Vec::new();
    loop {
        line.clear();
        let width = input.read_until(b'\n', &mut line).map_err(|e| format!("read:{e}"))? as u64;
        if width == 0 {
            break;
        }
        offset += width;
        let text = line.trim_ascii_end();
        if width > text.len() as u64 + 1 {
            even = false; // \r or spaces at the end of the line
        }
        if text.first() == Some(&b'>') {
            let name = String::from_utf8_lossy(&text[1..]).split_whitespace().next().unwrap_or("").to_string();
            if name.is_empty() {
                return Err("unnamed".into());
            }
            if !names.insert(name.clone()) {
                return Err(format!("duplicate:{name}"));
            }
            records.push(Record { name, length: 0, offset, line_bases: 0, line_width: 0, ended: false });
            continue;
        }
        let Some(r) = records.last_mut() else {
            if text.is_empty() {
                continue;
            }
            return Err("not_fasta".into());
        };
        let bases = text.len() as u64;
        if bases == 0 {
            r.ended = true;
            continue;
        }
        if r.line_bases == 0 {
            (r.line_bases, r.line_width) = (bases, width);
        } else if r.ended || bases > r.line_bases {
            even = false;
        }
        if bases < r.line_bases || width != r.line_width {
            r.ended = true;
        }
        r.length += bases;
        for b in text {
            match b.to_ascii_uppercase() {
                b'A' | b'C' | b'G' | b'T' | b'U' | b'N' => nucleotides += 1,
                _ => other += 1,
            }
        }
    }
    if records.is_empty() {
        return Err("not_fasta".into());
    }
    let bases: u64 = records.iter().map(|r| r.length).sum();
    if bases == 0 {
        return Err("empty".into());
    }
    if other * 10 > nucleotides {
        return Err("not_dna".into());
    }
    let longest = records.iter().map(|r| r.length).max().unwrap_or(0);
    let fai = even.then(|| {
        records.iter()
            .map(|r| format!("{}\t{}\t{}\t{}\t{}\n", r.name, r.length, r.offset, r.line_bases, r.line_width))
            .collect()
    });
    Ok(Scan { summary: Summary { bases, sequences: records.len(), longest }, fai, gzip })
}

/// Returns the FASTA the workflow should read and leaves its index at `fai`.
pub fn prepare(path: &Path, rewritten: &Path, fai: &Path) -> Result<(PathBuf, Summary), String> {
    let first = scan(path)?;
    let (used, result) = if first.gzip || first.fai.is_none() {
        rewrite(path, rewritten).map_err(|e| format!("write:{e}"))?;
        (rewritten.to_path_buf(), scan(rewritten)?)
    } else {
        (path.to_path_buf(), first)
    };
    std::fs::write(fai, result.fai.ok_or("not_fasta")?).map_err(|e| format!("write:{e}"))?;
    Ok((used, result.summary))
}

/// Checks the start of a protein FASTA. DNA is refused: it is the likely mistake.
pub fn check_proteins(path: &Path) -> Result<(), String> {
    let (input, _) = open(path).map_err(|e| format!("read:{e}"))?;
    let (mut started, mut letters, mut dna) = (false, 0, 0);
    for line in input.take(1 << 20).split(b'\n') {
        let line = line.map_err(|e| format!("read:{e}"))?;
        let text = line.trim_ascii();
        if text.first() == Some(&b'>') {
            started = true;
        } else if !started && !text.is_empty() {
            return Err("not_fasta".into());
        } else {
            letters += text.len();
            dna += text.iter().filter(|b| b"ACGTUN".contains(&b.to_ascii_uppercase())).count();
        }
    }
    match letters {
        _ if !started => Err("not_fasta".into()),
        0 => Err("empty".into()),
        _ if dna * 10 > letters * 9 => Err("not_protein".into()),
        _ => Ok(()),
    }
}

fn rewrite(from: &Path, to: &Path) -> io::Result<()> {
    let (mut input, _) = open(from)?;
    let mut out = BufWriter::with_capacity(1 << 20, File::create(to)?);
    let (mut line, mut column) = (Vec::new(), 0);
    loop {
        line.clear();
        if input.read_until(b'\n', &mut line)? == 0 {
            break;
        }
        let text = line.trim_ascii_end();
        if text.first() == Some(&b'>') {
            if column > 0 {
                out.write_all(b"\n")?;
            }
            column = 0;
            out.write_all(text)?;
            out.write_all(b"\n")?;
            continue;
        }
        let mut rest = text;
        while !rest.is_empty() {
            let n = rest.len().min(LINE - column);
            out.write_all(&rest[..n])?;
            rest = &rest[n..];
            column += n;
            if column == LINE {
                out.write_all(b"\n")?;
                column = 0;
            }
        }
    }
    if column > 0 {
        out.write_all(b"\n")?;
    }
    out.flush()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn write(text: &[u8]) -> (tempfile::TempDir, PathBuf) {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("g.fa");
        std::fs::write(&path, text).unwrap();
        (dir, path)
    }

    #[test]
    fn index_matches_samtools_layout() {
        let (_d, p) = write(b">a first\nACGT\nAC\n>b\nNNNN\n");
        let s = scan(&p).unwrap();
        assert_eq!(s.summary, Summary { bases: 10, sequences: 2, longest: 6 });
        assert_eq!(s.fai.unwrap(), "a\t6\t9\t4\t5\nb\t4\t20\t4\t5\n");
    }

    #[test]
    fn uneven_and_gzipped_files_are_rewritten() {
        let uneven = b">a\nAC\nACGT\n\nA\n>b\nGG";
        let mut gz = flate2::write::GzEncoder::new(Vec::new(), Default::default());
        gz.write_all(uneven).unwrap();
        for text in [uneven.to_vec(), gz.finish().unwrap()] {
            let (d, p) = write(&text);
            let (out, fai) = (d.path().join("o.fa"), d.path().join("o.fai"));
            let (used, summary) = prepare(&p, &out, &fai).unwrap();
            assert_eq!(used, out);
            assert_eq!(summary.bases, 9);
            assert_eq!(std::fs::read(&out).unwrap(), b">a\nACACGTA\n>b\nGG\n");
        }
    }

    #[test]
    fn windows_line_ends_are_removed() {
        let (d, p) = write(b">a first\r\nACGT\r\nAC\r\n");
        let (out, fai) = (d.path().join("o.fa"), d.path().join("o.fai"));
        assert_eq!(prepare(&p, &out, &fai).unwrap().1.bases, 6);
        assert_eq!(std::fs::read(&out).unwrap(), b">a first\nACGTAC\n");
    }

    #[test]
    fn proteins_are_told_from_dna() {
        for (text, answer) in [
            (&b">p\nMKVLWQERTYACDEF\n"[..], Ok(())), (b">c\nACGTACGTNN\n", Err("not_protein".to_string())),
            (b"MKV", Err("not_fasta".into())), (b">p\n", Err("empty".into())),
        ] {
            let (_d, p) = write(text);
            assert_eq!(check_proteins(&p), answer);
        }
    }

    #[test]
    fn wrong_files_are_refused() {
        for (text, code) in [
            (&b"hello"[..], "not_fasta"), (b"", "not_fasta"), (b">a\n", "empty"),
            (b">a\nMKVLWQERTY\n", "not_dna"), (b">a\nA\n>a\nC\n", "duplicate:a"),
        ] {
            let (_d, p) = write(text);
            assert_eq!(scan(&p).err().unwrap(), code);
        }
    }
}
