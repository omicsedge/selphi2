//! VCF text, read the same way by every reader: opening a file, its header, checking a record,
//! parsing a GT.

use crate::io::target_io::fast_parse_i64;
use noodles_vcf::variant::record::samples::series::value::genotype::Phasing;
use noodles_vcf::variant::record_buf::samples::sample::value::{genotype::Allele, Genotype};
use std::fs::File;
use std::io::{self, BufRead, BufReader, Read};

/// How a file is packed, told by its first bytes and not by its name.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Packing { Bgzf, Gzip, Plain }

/// Opens `path` without consuming the bytes that tell its packing (a FIFO loses nothing).
pub fn open_packed(path: &str) -> io::Result<(Packing, BufReader<File>)> {
    let mut file = BufReader::new(File::open(path)?);
    let packing = match file.fill_buf()? {
        // BGZF is gzip with a BC extra subfield, which its writers put first.
        [0x1f, 0x8b, _, flags, _, _, _, _, _, _, _, _, b'B', b'C', ..] if flags & 4 != 0 => Packing::Bgzf,
        [0x1f, 0x8b, ..] => Packing::Gzip,
        _ => Packing::Plain,
    };
    Ok((packing, file))
}

/// The decompressed bytes of an [`open_packed`] file, without a UTF-8 byte order mark.
pub fn unpack(packing: Packing, file: BufReader<File>) -> io::Result<Box<dyn BufRead + Send>> {
    let mut text: Box<dyn BufRead + Send> = match packing {
        Packing::Bgzf => Box::new(noodles_bgzf::io::Reader::new(file)),
        Packing::Gzip => Box::new(BufReader::new(flate2::bufread::MultiGzDecoder::new(file))),
        Packing::Plain => Box::new(file),
    };
    if text.fill_buf()?.starts_with(b"\xef\xbb\xbf") { text.consume(3); }
    Ok(text)
}

/// [`unpack`] on the file at `path`.
pub fn open_text(path: &str) -> io::Result<Box<dyn BufRead + Send>> {
    let (packing, file) = open_packed(path)?;
    unpack(packing, file)
}

/// The lines of `raw` without their `\n` or `\r\n`.
pub fn text_lines(raw: &[u8]) -> impl Iterator<Item = &[u8]> { raw.split(|&b| b == b'\n').map(without_cr) }

/// A line without the `\r` of a `\r\n` end.
pub fn without_cr(line: &[u8]) -> &[u8] { line.strip_suffix(b"\r").unwrap_or(line) }

/// Whether `path` is a BCF, whatever it is called.
pub fn is_bcf(path: &str) -> bool {
    let mut magic = [0u8; 5];
    open_text(path).and_then(|mut r| r.read_exact(&mut magic)).is_ok() && &magic == b"BCF\x02\x02"
}

/// Warns, as htslib does, when a BGZF file does not end with its EOF block: a copy cut between two
/// blocks reads as a shorter file.
pub fn warn_no_eof(path: &str) {
    use std::io::{Seek, SeekFrom};
    // The empty block every BGZF writer ends with (SAM specification, 4.1.2).
    const EOF: [u8; 28] = *b"\x1f\x8b\x08\x04\0\0\0\0\0\xff\x06\0BC\x02\0\x1b\0\x03\0\0\0\0\0\0\0\0\0";
    if !std::fs::metadata(path).is_ok_and(|m| m.is_file()) { return; }
    let last = open_packed(path).ok().filter(|(p, _)| *p == Packing::Bgzf).and_then(|(_, mut f)| {
        let mut b = [0u8; 28];
        f.seek(SeekFrom::End(-28)).and_then(|_| f.read_exact(&mut b)).ok().map(|_| b)
    });
    if last.is_some_and(|b| b != EOF) {
        crate::selphi_info!("  WARNING: {} has no BGZF end-of-file block: it may be truncated", path);
    }
}

/// What the readers take from a VCF header.
#[derive(Default)]
pub struct VcfHeader {
    path: String,
    pub samples: Vec<String>,
    /// VCFv4.4 on: a GT may start with its first allele's phase (`/0/1`, `|1`). Before, that is a
    /// GT whose first allele is lost.
    pub leading_phase: bool,
    /// The `#CHROM` line was read.
    columns: bool,
}

impl VcfHeader {
    /// A header already read, of `n` samples.
    #[cfg(test)]
    pub fn of_samples(n: usize) -> Self {
        VcfHeader { samples: vec![String::new(); n], leading_phase: true, columns: true, ..Default::default() }
    }

    pub fn new(path: &str) -> Self { VcfHeader { path: path.to_string(), ..Default::default() } }

    /// Whether `line` is a record ([`Self::check`]ed). A header line is taken in instead; a second
    /// `#CHROM` line (concatenated files) must name the same samples, and a name is one sample's.
    pub fn is_record(&mut self, line: &[u8]) -> io::Result<bool> {
        if line.is_empty() { return Ok(false); }
        if !line.starts_with(b"#") { return self.check(line).map(|()| true); }
        if let Some(leading) = fileformat_leading_phase(line) {
            self.leading_phase = leading;
        } else if line.starts_with(b"#CHROM") {
            let samples = line.split(|&b| b == b'\t').skip(9).map(|s| String::from_utf8(s.to_vec())).collect::<Result<Vec<_>, _>>()
                .map_err(|_| crate::Fatal::error(2, format!("{}: a sample name is not text", self.path)))?;
            let mut seen = std::collections::HashSet::new();
            if let Some(twice) = samples.iter().find(|s| !seen.insert(s.as_str())) {
                return Err(crate::Fatal::error(2, format!("{}: two samples are named {twice}", self.path)).into());
            }
            if self.columns && samples != self.samples {
                return Err(crate::Fatal::error(2, format!("{}: a second #CHROM line names other samples", self.path)).into());
            }
            (self.samples, self.columns) = (samples, true);
        }
        Ok(false)
    }

    /// [`check_record`] against the header's samples; a sites-only file is left to its reader.
    pub fn check(&self, line: &[u8]) -> io::Result<()> {
        if !self.columns { return Err(crate::Fatal::error(2, format!("{}: no #CHROM line before the first record", self.path)).into()); }
        if self.samples.is_empty() { return Ok(()); }
        check_record(&self.path, line, self.samples.len())
    }
}

/// [`VcfHeader::leading_phase`] of a `##fileformat` line, `None` for any other.
pub fn fileformat_leading_phase(line: &[u8]) -> Option<bool> {
    let mut n = line.strip_prefix(b"##fileformat=VCFv")?.split(|&b| b == b'.').map(fast_parse_i64);
    Some((n.next(), n.next()) >= (Some(4), Some(4)))
}

/// A contig name as `intersect_variants` compares it: without a lower-case `chr`.
pub fn panel_name(c: &str) -> &str { c.strip_prefix("chr").unwrap_or(c) }

/// Refuses a data line that is not a record of `n_samples` samples: a wrong number of columns, a
/// POS that is not a number, an empty REF or an empty item in ALT, an ID, REF or ALT that is not text. The readers would skip it or
/// take a genotype that is not there.
pub fn check_record(path: &str, line: &[u8], n_samples: usize) -> io::Result<()> {
    let mut f = line.splitn(6, |&b| b == b'\t').skip(1);
    let pos = f.next().map_or(-1, fast_parse_i64);
    let [id, reference, alts] = std::array::from_fn(|_| f.next().unwrap_or(b""));
    let ok = (0..=i64::from(i32::MAX)).contains(&pos) && !reference.is_empty() && alts.split(|&b| b == b',').all(|a| !a.is_empty())
        && [id, reference, alts].iter().all(|a| std::str::from_utf8(a).is_ok())
        && memchr::memchr_iter(b'\t', line).count() == 8 + n_samples;
    if ok { return Ok(()); }
    Err(crate::Fatal::error(2, format!("{path}: not a VCF record of {n_samples} sample(s): {}",
        String::from_utf8_lossy(&line[..line.len().min(80)]))).into())
}

/// One sample's GT. An allele is its index, or `None` when missing: `.`, not a number, or a number
/// the record has no ALT for. A call of more than two alleles is missing.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Call {
    pub first: Option<usize>,
    /// `None`: a haploid call.
    pub second: Option<Option<usize>>,
    /// The second allele is phased (`|`).
    pub phased: bool,
}

impl Call {
    /// `leading_phase`: the file's [`VcfHeader::leading_phase`].
    pub fn parse(gt: &[u8], n_alts: usize, leading_phase: bool) -> Call {
        let gt = if leading_phase { without_leading_phase(gt) } else { gt };
        let allele = |s: &[u8]| usize::try_from(fast_parse_i64(s)).ok().filter(|&a| a <= n_alts);
        let is_sep = |b: &u8| matches!(b, b'/' | b'|');
        let Some(i) = gt.iter().position(is_sep) else {
            return Call { first: allele(gt), second: None, phased: false };
        };
        let (a, b) = (&gt[..i], &gt[i + 1..]);
        if b.iter().any(is_sep) { return Call { first: None, second: Some(None), phased: false }; }
        Call { first: allele(a), second: Some(allele(b)), phased: gt[i] == b'|' }
    }

    /// The call of a decoded BCF genotype, by the same rules.
    pub fn from_genotype(gt: &Genotype, n_alts: usize) -> Call {
        let allele = |a: &Allele| a.position().filter(|&a| a <= n_alts);
        match gt.as_ref() {
            [] => Call { first: None, second: None, phased: false },
            [a] => Call { first: allele(a), second: None, phased: false },
            [a, b] => Call { first: allele(a), second: Some(allele(b)), phased: b.phasing() == Phasing::Phased },
            _ => Call { first: None, second: Some(None), phased: false },
        }
    }

    pub fn is_het(&self) -> bool { matches!((self.first, self.second), (Some(a), Some(Some(b))) if a != b) }

    /// Its alleles in order, one of a haploid call.
    pub fn alleles(&self) -> Vec<Option<u32>> {
        [Some(self.first), self.second].into_iter().flatten().map(|a| a.map(|a| a as u32)).collect()
    }
}

/// A GT without the phase of its first allele, which VCFv4.4 lets it start with (`/0/1`, `|1`).
pub fn without_leading_phase(gt: &[u8]) -> &[u8] {
    gt.strip_prefix(b"/").or_else(|| gt.strip_prefix(b"|")).unwrap_or(gt)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

    #[test]
    fn every_packing_gives_the_same_text() {
        let dir = tempfile::tempdir().unwrap();
        let text = b"##fileformat=VCFv4.5\n#CHROM\n".repeat(5000);
        let gz = |part: &[u8]| {
            let mut w = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
            w.write_all(part).unwrap();
            w.finish().unwrap()
        };
        let mut bgzf = noodles_bgzf::io::Writer::new(Vec::new());
        bgzf.write_all(&text).unwrap();
        let cases = [
            (Packing::Plain, text.clone()), (Packing::Plain, [b"\xef\xbb\xbf", &text[..]].concat()),
            (Packing::Gzip, gz(&text)), (Packing::Gzip, [gz(&text[..100]), gz(&text[100..])].concat()),
            (Packing::Bgzf, bgzf.finish().unwrap()), (Packing::Plain, Vec::new()),
        ];
        for (packing, bytes) in cases {
            let path = dir.path().join("x.vcf.gz"); // the name says nothing
            std::fs::write(&path, &bytes).unwrap();
            let path = path.to_str().unwrap();
            assert_eq!(open_packed(path).unwrap().0, packing);
            let mut got = Vec::new();
            open_text(path).unwrap().read_to_end(&mut got).unwrap();
            assert_eq!(got, if bytes.is_empty() { Vec::new() } else { text.clone() });
        }
    }

    #[test]
    fn a_call_is_read_in_every_form_the_specification_allows() {
        let call = |first, second, phased| Call { first, second, phased };
        for (gt, want) in [
            ("0/1", call(Some(0), Some(Some(1)), false)), ("1|0", call(Some(1), Some(Some(0)), true)),
            ("/0/1", call(Some(0), Some(Some(1)), false)), ("|0|1", call(Some(0), Some(Some(1)), true)),
            ("|0/1", call(Some(0), Some(Some(1)), false)), ("2/12", call(Some(2), Some(Some(12)), false)),
            ("1", call(Some(1), None, false)), ("|1", call(Some(1), None, false)),
            (".", call(None, None, false)), ("", call(None, None, false)), ("./.", call(None, Some(None), false)),
            (".|1", call(None, Some(Some(1)), true)),
            // Not readable as a diploid call of this record.
            ("0/x", call(Some(0), Some(None), false)), ("0/", call(Some(0), Some(None), false)),
            ("13/13", call(None, Some(None), false)), ("-1/1", call(None, Some(Some(1)), false)),
            ("0/1/1", call(None, Some(None), false)), ("0//1", call(None, Some(None), false)),
            ("//0/0", call(None, Some(None), false)), ("0/+1", call(Some(0), Some(Some(1)), false)), ("0/1+1", call(Some(0), Some(None), false)), ("00/01", call(Some(0), Some(Some(1)), false)),
            ("0/18446744073709551617", call(Some(0), Some(None), false)), ("0/4294967297", call(Some(0), Some(None), false)),
        ] {
            assert_eq!(Call::parse(gt.as_bytes(), 12, true), want, "{gt}");
        }
        // Before VCFv4.4 a GT that starts with a separator has lost its first allele.
        assert_eq!(Call::parse(b"/1", 12, false), call(None, Some(Some(1)), false));
        assert_eq!(Call::parse(b"/0/1", 12, false), call(None, Some(None), false));
    }

    #[test]
    fn a_header_gives_the_samples_and_the_gt_syntax() {
        let cols = |s: &str| format!("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{s}");
        for (v, leading) in [("4.2", false), ("4.3", false), ("4.4", true), ("4.10", true), ("5.0", true), ("x", false)] {
            let mut h = VcfHeader::new("x");
            assert!(h.is_record(b"22\t100\t.\tA\tC\t.\t.\t.\tGT\t0/1\t0/1").is_err(), "no #CHROM line yet");
            assert!(!h.is_record(format!("##fileformat=VCFv{v}").as_bytes()).unwrap());
            assert!(!h.is_record(cols("a\tb").as_bytes()).unwrap() && !h.is_record(b"").unwrap());
            assert_eq!((h.leading_phase, h.samples.len()), (leading, 2), "{v}");
            assert!(h.is_record(b"22\t100\t.\tA\tC\t.\t.\t.\tGT\t0/1\t0/1").unwrap());
            assert!(h.is_record(cols("a\tb").as_bytes()).is_ok());
            assert!(h.is_record(cols("b\ta").as_bytes()).is_err(), "the records before it would change sample");
        }
    }

    #[test]
    fn a_line_that_is_not_a_record_is_refused() {
        let good = "22\t100\t.\tA\tC,<*>\t.\t.\t.\tGT\t0/1";
        assert!(check_record("x", good.as_bytes(), 1).is_ok());
        assert!(check_record("x", b"22\t100\t.\tA\t\xff\t.\t.\t.\tGT\t0/1", 1).is_err(), "an ALT that is not text");
        assert!(check_record("x", b"22\t100\trs\xff\tA\tG\t.\t.\t.\tGT\t0/1", 1).is_err(), "an ID that is not text");
        assert!(VcfHeader::new("x").is_record(b"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\tS").is_err(), "a sample named twice");
        assert!(VcfHeader::new("x").is_record(b"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\xff").is_err(), "a name that is not text");
        for bad in ["22\t100\t.\tA\tC\t.\t.\t.\tGT", "22\t100\t.\tA\tC\t.\t.\t.\tGT\t0/1\t1/1", "22\t1x\t.\tA\tC\t.\t.\t.\tGT\t0/1",
                    "22\t99999999999\t.\tA\tC\t.\t.\t.\tGT\t0/1", "22\t100\t.\t\tC\t.\t.\t.\tGT\t0/1",
                    "22\t100\t.\tA\tC,\t.\t.\t.\tGT\t0/1", "22 100 . A C . . . GT 0/1", "garbage"] {
            assert!(check_record("x", bad.as_bytes(), 1).unwrap_err().to_string().contains("not a VCF record"), "{bad}");
        }
    }
}
