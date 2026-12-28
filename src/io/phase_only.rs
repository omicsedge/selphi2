//! `--phase-only` output: the input, with the records Selphi phases phased and every other
//! line as it was read.
//!
//! A record is phaseable when it has one ALT, both alleles are bases, it is on the run's
//! chromosome and no sample has a missing allele: of the records `bcftools view -M2 -e 'GT="mis"'`
//! keeps, those without a `*` or symbolic ALT. Only their markers meet the panel ([`eligible`]), so a record left out can neither take
//! a panel site from a phaseable duplicate nor condition the phase of its neighbours, and no call
//! is filled in.
//!
//! [`write`] reads the input once more and writes each data line once, in input order. A
//! phaseable record that matched the panel is written as Selphi phases it: its own CHROM, POS, ID,
//! REF and ALT, QUAL `.`, FILTER PASS (or `.`), INFO AF/AC/AN, FORMAT GT (GT:PQ with phase
//! qualities). Every other line is copied: a record off the panel, a multi-allelic one, a partial
//! or missing call, a record of another contig, the later copy of a duplicate. The one change to a
//! copied line: next to newly phased records, a `|` heterozygote of the run's chromosome with no
//! PS would claim a phase relative to them, so it is written with `/` ([`unphase`]). With nothing
//! to phase the output is the input under Selphi's header.

use crate::io::allele_norm::is_sequence;
use crate::io::contig_length::same_contig;
use crate::io::target_io::{allele_upper, fast_parse_i64, n_target_markers, names_phase_set, split_vcf_fields, TargetMarker, VcfFields, VcfLines, GT_MISSING};
use crate::io::vcf_text::{check_record, panel_name, Call};
use std::io::{self, Write};
use std::path::{Path, PathBuf};

/// FILTER of the records `--phase-only` phases.
#[derive(clap::ValueEnum, Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum PhasedFilter {
    /// `PASS`.
    #[default]
    Pass,
    /// `.`, as SHAPEIT5 writes its phased records.
    Missing,
}

/// One line of the input as `read_target_vcf` reads it.
enum Line<'a> {
    /// A `##` line or the `#CHROM` line.
    Header(&'a [u8]),
    /// A data line, its fields (`None`: a line the reader skips) and its marker when the record
    /// has one ALT and makes one marker.
    Data(&'a [u8], Option<VcfFields<'a>>, Option<usize>),
}

/// Calls `each` on every line of `path` with the index of the first marker `read_target_vcf`
/// made of it, and checks that the markers line up with the records.
fn replay(path: &str, markers: &[TargetMarker], mut each: impl FnMut(Line) -> io::Result<()>) -> io::Result<()> {
    let mut lines = VcfLines::open(path)?;
    let mut next = 0usize;
    while let Some(line) = lines.next_line()? {
        if line.is_empty() { continue; }
        if line.starts_with(b"#") { each(Line::Header(line))?; continue; }
        let f = split_vcf_fields(line);
        let first = next;
        let mut single = None;
        if let Some(f) = &f {
            let alts: Vec<&str> = f.alts.split(',').collect();
            next += n_target_markers(alts.iter().copied());
            if let Some(t) = (first..next).find(|&t| markers.get(t).is_none_or(|m| m.pos != f.pos || m.chrom != f.chrom)) {
                return Err(io::Error::other(format!(
                    "{} changed while it was read: its record at {}:{} is not marker {}", path, f.chrom, f.pos, t)));
            }
            single = (next == first + 1 && !f.multiallelic).then_some(first);
            if let Some(t) = single
                && (markers[t].ref_allele != allele_upper(f.ref_allele) || markers[t].alt_allele != allele_upper(f.alt_allele)) {
                return Err(io::Error::other(format!(
                    "{} changed while it was read: its record at {}:{} is not marker {}", path, f.chrom, f.pos, t)));
            }
        }
        each(Line::Data(line, f, single))?;
    }
    if next != markers.len() {
        return Err(io::Error::other(format!("{} changed while it was read: {} markers, {} now", path, markers.len(), next)));
    }
    Ok(())
}

/// Per target marker: whether its record is phaseable (see the module doc). `genotypes` are the
/// reader's, so a call `--input-filter` reads as missing makes its record not phaseable.
pub fn eligible(path: &str, markers: &[TargetMarker], genotypes: &[Vec<[u8; 2]>], chrom: &str) -> io::Result<Vec<bool>> {
    let mut out = vec![false; markers.len()];
    replay(path, markers, |line| {
        if let Line::Data(_, Some(f), Some(t)) = line
            && is_sequence(f.ref_allele.as_bytes()) && is_sequence(f.alt_allele.as_bytes())
            && same_contig(f.chrom, chrom)
            && genotypes[t].iter().all(|g| g[0] != GT_MISSING && g[1] != GT_MISSING) {
            if panel_name(f.chrom) != panel_name(chrom) {
                return Err(crate::Fatal::error(2, format!("{}: contig {} is matched to the panel's {} only as {} or chr{}",
                    path, f.chrom, chrom, panel_name(chrom), panel_name(chrom))).into());
            }
            out[t] = true;
        }
        Ok(())
    })?;
    Ok(out)
}

/// Refuses a BCF input (by name or content), since the output copies lines of VCF text, and a
/// pipe, since the input is read more than once.
pub fn check_input(path: &str) -> io::Result<()> {
    if std::fs::metadata(path).is_ok_and(|m| !m.is_file()) {
        return Err(crate::Fatal::error(2, format!("--phase-only reads its input more than once: {path} must be a file, not a pipe")).into());
    }
    if path.ends_with(".bcf") || VcfLines::open(path)?.is_bcf()? {
        return Err(crate::Fatal::error(2, format!(
            "--phase-only reads VCF text (.vcf or .vcf.gz): {} is BCF; convert it with bcftools view -Oz", path)).into());
    }
    Ok(())
}

/// The phasing result for the panel-matched markers.
pub struct Phased<'a> {
    /// `(n_chip, n_haps)` row-major, PANEL orientation.
    pub alleles: &'a [u8],
    /// Per chip site: 1 when the target's REF/ALT are the panel's swapped.
    pub transforms: &'a [u8],
    /// `SELPHI_DIPLOID_PQ`: per (chip site, sample) phase quality, `diploid::PQ_NONE` where undefined.
    pub pq: Option<&'a [u8]>,
    /// (chip site, sample) calls read as haploid (a man's chrX outside the PARs, `--haploids`),
    /// phased as missing.
    pub haploid: &'a [(usize, usize)],
}

/// What the output carries besides the records.
pub struct Options<'a> {
    /// The run's (panel) chromosome.
    pub chrom: &'a str,
    /// `--header-line` lines.
    pub header_lines: &'a [String],
    /// The ##contig line(s) of an imputation output: the run's chromosome's, under the input's
    /// name, is written when the input declares none for it.
    pub contig_field: &'a str,
    /// `--drop-unmatched`: write only the records matched to a panel site.
    pub drop_unmatched: bool,
    pub filter: PhasedFilter,
}

/// Records written each way.
#[derive(Debug, Default, PartialEq)]
pub struct Counts {
    pub phased: usize,
    pub copied: usize,
    pub dropped: usize,
}

impl std::fmt::Display for Counts {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        write!(f, "{} records phased, {} copied as read", self.phased, self.copied)?;
        if self.dropped > 0 { write!(f, ", {} left out (--drop-unmatched)", self.dropped)?; }
        Ok(())
    }
}

/// Writes the phase-only output to `out` (and its .tbi): to new temporary files first (never an
/// existing file), renamed once both are complete; on a failure neither is left half-made.
/// `target_idx` maps chip sites to markers; `phased` is `None` when nothing was phased.
pub fn write(
    input: &str, out: &Path, markers: &[TargetMarker], target_idx: &[usize], n_samples: usize,
    phased: Option<&Phased>, o: &Options,
) -> io::Result<Counts> {
    let part = with_suffix(out, &format!(".{}.part", std::process::id()));
    let (part_tbi, out_tbi) = (with_suffix(&part, ".tbi"), with_suffix(out, ".tbi"));
    let new = |p: &Path| std::fs::OpenOptions::new().write(true).create_new(true).open(p);
    let file = new(&part)?;
    if let Err(e) = new(&part_tbi) {
        let _ = std::fs::remove_file(&part);
        return Err(e);
    }
    let result = write_to(input, file, markers, target_idx, n_samples, phased, o)
        .and_then(|c| crate::srp::csi::build_tbi_index(&part).map(|_| c));
    let aside = |p: &Path| with_suffix(p, &format!(".{}.prev", std::process::id()));
    let published = result.and_then(|c| {
        // A .csi of the previous output would be read before the new .tbi: it goes first, and
        // comes back if the publication fails.
        let (csi, csi_aside) = (with_suffix(out, ".csi"), aside(&with_suffix(out, ".csi")));
        let had_csi = match std::fs::symlink_metadata(&csi) {
            Ok(m) if m.is_dir() => return Err(io::Error::other(format!("{} is a directory", csi.display()))),
            Ok(_) if std::fs::symlink_metadata(&csi_aside).is_ok() =>
                return Err(io::Error::other(format!("{} already exists", csi_aside.display()))),
            Ok(_) => { std::fs::rename(&csi, &csi_aside)?; true }
            Err(_) => false,
        };
        let done = crate::common::utils::publish(&[(&part, out, &aside(out)), (&part_tbi, &out_tbi, &aside(&out_tbi))]);
        if had_csi {
            match &done {
                Ok(()) => { let _ = std::fs::remove_file(&csi_aside); }
                Err(e) => std::fs::rename(&csi_aside, &csi).map_err(|x| io::Error::other(format!(
                    "{e}; restoring {} failed too: {x}", csi.display())))?,
            }
        }
        done.map(|_| c)
    });
    if published.is_err() {
        let _ = std::fs::remove_file(&part);
        let _ = std::fs::remove_file(&part_tbi);
    }
    published
}

/// `p` with `s` after its whole name.
pub fn with_suffix(p: &Path, s: &str) -> PathBuf {
    let mut o = p.as_os_str().to_owned();
    o.push(s);
    PathBuf::from(o)
}

/// The phase qualities for the input's record order. A quality is relative to the sample's previous
/// heterozygote in the panel's order; records at one position can come in another order in the
/// input (`target_idx` descends), and there the next heterozygote of each sample has none.
fn qualities_in_input_order(q: &[u8], alleles: &[u8], target_idx: &[usize], n_samples: usize) -> Vec<u8> {
    let mut q = q.to_vec();
    let mut order: Vec<usize> = (0..target_idx.len()).collect();
    order.sort_by_key(|&ci| target_idx[ci]);
    let mut broken = vec![false; n_samples];
    let mut next = 0;
    for ci in order {
        if ci != next { broken.fill(true); }
        next = ci + 1;
        let row = &alleles[2 * ci * n_samples..];
        for s in (0..n_samples).filter(|&s| row[2 * s] != row[2 * s + 1]) {
            let q = &mut q[ci * n_samples + s];
            // One without a quality (a rare variant's) is not in the chain the qualities follow.
            if broken[s] && *q != crate::diploid::PQ_NONE { (*q, broken[s]) = (crate::diploid::PQ_NONE, false); }
        }
    }
    q
}

fn write_to(
    input: &str, file: std::fs::File, markers: &[TargetMarker], target_idx: &[usize], n_samples: usize,
    phased: Option<&Phased>, o: &Options,
) -> io::Result<Counts> {
    let mut chip_of = vec![usize::MAX; markers.len()];
    for (ci, &t) in target_idx.iter().enumerate() { chip_of[t] = ci; }
    let pq = phased.and_then(|p| Some(qualities_in_input_order(p.pq?, p.alleles, target_idx, n_samples)));
    let phased = phased.map(|p| Phased { pq: pq.as_deref(), ..*p });
    let (meta, contigs) = header_and_contigs(input)?;
    let bgzf = noodles_bgzf::io::multithreaded_writer::Builder::default()
        .set_worker_count(std::num::NonZeroUsize::new(4).unwrap())
        .build_from_writer(file);
    let mut w = io::BufWriter::with_capacity(4 << 20, bgzf);
    let mut headed = false;
    let mut order = Order::default();
    let mut counts = Counts::default();
    let mut buf: Vec<u8> = Vec::with_capacity(1 << 16);
    replay(input, markers, |line| {
        match line {
            // The header is written once: a file concatenated from several repeats it.
            Line::Header(l) if headed || !l.starts_with(b"#CHROM") => {}
            Line::Header(l) => {
                write_header(&mut w, &meta, &contigs, o, pq.is_some())?;
                w.write_all(l)?;
                w.write_all(b"\n")?;
                headed = true;
            }
            Line::Data(l, f, t) => {
                order.check(input, l, n_samples)?;
                let on_chrom = l.split(|&b| b == b'\t').next().is_some_and(|c| same_contig(&String::from_utf8_lossy(c), o.chrom));
                order.on_chrom += on_chrom as usize;
                let ci = t.map(|t| chip_of[t]).filter(|&c| c != usize::MAX);
                match (ci, &phased) {
                    (Some(ci), Some(p)) => {
                        buf.clear();
                        phased_line(&mut buf, l, f.as_ref().unwrap(), ci, n_samples, p, o.filter)?;
                        w.write_all(&buf)?;
                        counts.phased += 1;
                    }
                    (None, _) if o.drop_unmatched => counts.dropped += 1,
                    _ => {
                        let unphased = if on_chrom && phased.is_some() { unphase(l) } else { None };
                        w.write_all(unphased.as_deref().unwrap_or(l))?;
                        w.write_all(b"\n")?;
                        counts.copied += 1;
                    }
                }
            }
        }
        Ok(())
    })?;
    if order.n > 0 && order.on_chrom == 0 {
        return Err(crate::Fatal::error(2, format!("{} has no record on chromosome {}, the panel's", input, o.chrom)).into());
    }
    w.flush()?;
    let mut bgzf = w.into_inner().map_err(|e| io::Error::other(e.to_string()))?;
    bgzf.finish()?;
    Ok(counts)
}

/// Input order: contigs in blocks, positions not decreasing within one (an index needs it).
#[derive(Default)]
struct Order {
    contig: Vec<u8>,
    done: std::collections::HashSet<Vec<u8>>,
    pos: i64,
    n: usize,
    on_chrom: usize,
}

impl Order {
    fn check(&mut self, input: &str, line: &[u8], n_samples: usize) -> io::Result<()> {
        check_record(input, line, n_samples)?;
        let mut f = line.split(|&b| b == b'\t');
        let (c, p) = (f.next().unwrap_or(b""), f.next().unwrap_or(b""));
        let pos = fast_parse_i64(p);
        self.n += 1;
        if self.n == 1 {
            self.contig = c.to_vec();
        } else if c != self.contig.as_slice() {
            self.done.insert(std::mem::replace(&mut self.contig, c.to_vec()));
            if self.done.contains(c) { return Err(unsorted(input, c, pos)); }
        } else if pos < self.pos {
            return Err(unsorted(input, c, pos));
        }
        self.pos = pos;
        Ok(())
    }
}

fn unsorted(input: &str, c: &[u8], pos: i64) -> io::Error {
    crate::Fatal::error(2, format!("{} is not sorted (at {}:{}): sort it with bcftools sort",
        input, String::from_utf8_lossy(c), pos)).into()
}

/// The input's `##` lines and the contigs of its records, in order. A header repeated further down
/// (concatenated files) must be the first one: its records are written under that.
fn header_and_contigs(path: &str) -> io::Result<(Vec<Vec<u8>>, Vec<String>)> {
    let mut lines = VcfLines::open(path)?;
    let (mut meta, mut contigs): (Vec<Vec<u8>>, Vec<String>) = (Vec::new(), Vec::new());
    let mut headed = false;
    while let Some(line) = lines.next_line()? {
        if line.starts_with(b"##") {
            if !headed {
                meta.push(line.to_vec());
            } else if !meta.iter().any(|m| m == line) {
                return Err(crate::Fatal::error(2, format!("{path} has a second header with a line the first does not have ({}): \
join the files with bcftools concat", String::from_utf8_lossy(line))).into());
            }
        } else if line.starts_with(b"#") {
            headed = true;
        } else if !line.is_empty() {
            let c = line.split(|&b| b == b'\t').next().unwrap_or(b"");
            if !contigs.iter().any(|o| o.as_bytes() == c) { contigs.push(String::from_utf8_lossy(c).into_owned()); }
        }
    }
    Ok((meta, contigs))
}

/// The input's `##fileformat`, Selphi's lines, then the input's others (but the definitions Selphi writes), then a
/// ##contig line for each contig of the records the input does not declare: the imputation
/// output's for the run's chromosome (renamed as the records name it), a bare one for another.
fn write_header<W: Write>(w: &mut W, meta: &[Vec<u8>], contigs: &[String], o: &Options, pq: bool) -> io::Result<()> {
    // The copied records are of the input's version.
    let version = meta.iter().find(|l| l.starts_with(b"##fileformat="));
    w.write_all(version.map_or(b"##fileformat=VCFv4.2", |l| l.as_slice()))?;
    w.write_all(b"\n")?;
    writeln!(w, "##source=Selphi_v{}", env!("CARGO_PKG_VERSION"))?;
    crate::io::vcf_fmt::write_extra_header_lines(w, o.header_lines)?;
    writeln!(w, "##FILTER=<ID=PASS,Description=\"All filters passed\">")?;
    writeln!(w, "##INFO=<ID=AF,Number=A,Type=Float,Description=\"Estimated ALT Allele Frequencies\">")?;
    writeln!(w, "##INFO=<ID=AN,Number=1,Type=Integer,Description=\"Allele Number\">")?;
    writeln!(w, "##INFO=<ID=AC,Number=A,Type=Integer,Description=\"Estimated Allele Count\">")?;
    writeln!(w, "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">")?;
    if pq {
        writeln!(w, "##FORMAT=<ID=PQ,Number=1,Type=Integer,Description=\"Phasing quality: phred-scaled \
posterior probability that the phase of this heterozygote relative to the previous heterozygote of the sample \
phased by the diploid segment HMM is wrong (capped at {})\">", crate::diploid::sampling::PQ_MAX)?;
    }
    let ours = |l: &str| -> bool {
        l.starts_with("##fileformat=") || o.header_lines.iter().any(|h| h == l)
            || matches!(definition(l), Some(("##FILTER", "PASS") | ("##INFO", "AF" | "AN" | "AC") | ("##FORMAT", "GT")))
    };
    let meta: Vec<std::borrow::Cow<str>> = meta.iter().map(|l| String::from_utf8_lossy(l)).collect();
    if pq && meta.iter().any(|l| definition(l) == Some(("##FORMAT", "PQ"))) {
        return Err(crate::Fatal::error(2, "the input declares FORMAT/PQ, which SELPHI_DIPLOID_PQ would redefine; \
run without SELPHI_DIPLOID_PQ".to_string()).into());
    }
    let mut declared: Vec<String> = Vec::new();
    for l in meta.iter().filter(|l| !ours(l)) {
        if let Some(("##contig", id)) = definition(l) { declared.push(id.to_string()); }
        writeln!(w, "{}", without_idx(l))?;
    }
    for c in contigs.iter().filter(|c| !declared.contains(c)) {
        let panel = o.contig_field.lines().find_map(|l| match definition(l) {
            Some(("##contig", id)) if same_contig(id, o.chrom) => Some((l, id)),
            _ => None,
        });
        match panel {
            Some((l, id)) if same_contig(c, o.chrom) =>
                writeln!(w, "{}", without_idx(&l.replacen(&format!("ID={id}"), &format!("ID={c}"), 1)))?,
            _ => writeln!(w, "##contig=<ID={c}>")?,
        }
    }
    Ok(())
}

/// The kind (`##INFO`) and the `key=value` fields of a `##KIND=<...>` line; commas in quotes do not split.
fn fields(l: &str) -> Option<(&str, Vec<&str>)> {
    let (kind, body) = l.split_once("=<")?;
    let body = body.trim_end().strip_suffix('>')?;
    let (mut out, mut start, mut quoted, mut escaped) = (Vec::new(), 0, false, false);
    for (i, c) in body.char_indices() {
        match c {
            _ if escaped => escaped = false,
            '\\' if quoted => escaped = true,
            '"' => quoted = !quoted,
            ',' if !quoted => { out.push(body[start..i].trim()); start = i + 1; }
            _ => {}
        }
    }
    out.push(body[start..].trim());
    Some((kind, out))
}

/// The kind and ID a header line defines.
fn definition(l: &str) -> Option<(&str, &str)> {
    let (kind, f) = fields(l)?;
    Some((kind, f.iter().find_map(|x| x.strip_prefix("ID="))?))
}

/// The line without its IDX, the index of a BCF dictionary: next to Selphi's own definitions the
/// input's (or the panel's) would clash.
fn without_idx(l: &str) -> String {
    match fields(l) {
        Some((kind, f)) if f.iter().any(|x| x.starts_with("IDX=")) =>
            format!("{kind}=<{}>", f.into_iter().filter(|x| !x.starts_with("IDX=")).collect::<Vec<_>>().join(",")),
        _ => l.to_string(),
    }
}

/// A copied line with each phased heterozygote (`0|1`, `1|2`, `.|1`) that names no phase set (PS, or
/// VCFv4.4's PSL) written unphased, without its phase quality; `None` when it has none.
fn unphase(line: &[u8]) -> Option<Vec<u8>> {
    let cols: Vec<&[u8]> = line.split(|&b| b == b'\t').collect();
    let at = |key: &[u8]| cols.get(8).and_then(|f| f.split(|&b| b == b':').position(|k| k == key));
    let (gt_at, pq_at, sets) = (at(b"GT")?, at(b"PQ"), [at(b"PS"), at(b"PSL")]);
    let mut changed = false;
    let mut out = cols[..9].join(&b'\t');
    for col in &cols[9..] {
        out.push(b'\t');
        let sub: Vec<&[u8]> = col.split(|&b| b == b':').collect();
        let gt = sub.get(gt_at).copied().unwrap_or(b"");
        let own_set = sets.iter().flatten().filter_map(|&k| sub.get(k)).any(|v| names_phase_set(v));
        if !gt.contains(&b'|') || own_set || !is_het(gt) {
            out.extend_from_slice(col);
            continue;
        }
        changed = true;
        let gt: Vec<u8> = gt.iter().map(|&b| if b == b'|' { b'/' } else { b }).collect();
        let sub: Vec<&[u8]> = sub.into_iter().enumerate()
            .map(|(k, v)| if k == gt_at { &gt[..] } else if Some(k) == pq_at { b"." } else { v }).collect();
        out.extend_from_slice(&sub.join(&b':'));
    }
    changed.then_some(out)
}

/// Whether a GT lists two different alleles (a missing one counts as one).
fn is_het(gt: &[u8]) -> bool {
    let mut a = gt.split(|&b| b == b'/' || b == b'|').filter(|x| !x.is_empty());
    a.next().is_some_and(|first| a.any(|x| x != first))
}

/// A phaseable record as Selphi writes it. A sample with a diploid call gets its phased alleles
/// (which must be the alleles it was given); any other call (a haploid one) is written as given.
fn phased_line(
    buf: &mut Vec<u8>, line: &[u8], f: &VcfFields, ci: usize, n_samples: usize, p: &Phased, filter: PhasedFilter,
) -> io::Result<()> {
    let n_haps = 2 * n_samples;
    let row = &p.alleles[ci * n_haps..(ci + 1) * n_haps];
    let flip = p.transforms.get(ci).copied().unwrap_or(0) == 1;
    let pq = p.pq.map(|q| &q[ci * n_samples..(ci + 1) * n_samples])
        .filter(|q| q.iter().any(|&x| x != crate::diploid::PQ_NONE));
    let cols: Vec<&[u8]> = line.split(|&b| b == b'\t').collect();
    let gt_at = f.gt_index.unwrap_or(0);
    let (mut ac, mut an) = (0u32, 0u32);
    let mut samples: Vec<u8> = Vec::with_capacity(n_samples * 6);
    for s in 0..n_samples {
        let given = cols.get(9 + s).and_then(|c| c.split(|&b| b == b':').nth(gt_at)).unwrap_or(b".");
        samples.push(b'\t');
        if let Call { first: Some(g0), second: Some(Some(g1)), .. } = Call::parse(given, 1, true) {
            let al = |a: u8| if flip { 1 - a.min(1) } else { a };
            let (a, b) = (al(row[2 * s]), al(row[2 * s + 1]));
            if (usize::from(a.min(b)), usize::from(a.max(b))) != (g0.min(g1), g0.max(g1)) {
                // A heterozygote of a sample read as haploid here was phased as missing: it keeps
                // its call. Anything else is a bug.
                if g0 != g1 && p.haploid.contains(&(ci, s)) {
                    samples.extend_from_slice(&[b'0' + g0 as u8, b'/', b'0' + g1 as u8]);
                    an += 2;
                    ac += 1;
                    continue;
                }
                return Err(io::Error::other(format!("phasing changed the call {} of sample {} at {}:{} to {}|{}",
                    String::from_utf8_lossy(given), s + 1, f.chrom, f.pos, a, b)));
            }
            samples.extend_from_slice(&[b'0' + a, b'|', b'0' + b]);
            if let Some(q) = pq.map(|q| q[s]).filter(|&q| q != crate::diploid::PQ_NONE) {
                write!(samples, ":{}", q)?;
            }
            ac += (a + b) as u32;
            an += 2;
        } else {
            samples.extend_from_slice(given);
            for a in given.split(|&b| b == b'/' || b == b'|').filter(|a| !a.is_empty() && *a != b".") {
                an += 1;
                ac += (fast_parse_i64(a) > 0) as u32;
            }
        }
    }
    let af = if an > 0 { ac as f64 / an as f64 } else { 0.0 };
    let filter = match filter { PhasedFilter::Pass => "PASS", PhasedFilter::Missing => "." };
    for c in &cols[..5] { buf.extend_from_slice(c); buf.push(b'\t'); }
    write!(buf, ".\t{}\tAF={:.4};AC={};AN={}\t{}", filter, af, ac, an, if pq.is_some() { "GT:PQ" } else { "GT" })?;
    buf.extend_from_slice(&samples);
    buf.push(b'\n');
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn marker(chrom: &str, pos: i64, r: &str, a: &str) -> TargetMarker {
        TargetMarker { chrom: chrom.into(), pos, ref_allele: r.into(), alt_allele: a.into(),
            ref_hash: r.into(), alt_hash: a.into(), id: String::new(), unphased_het: false }
    }

    const HEAD: &str = "##fileformat=VCFv4.2\n##CHIP=wgs\n##source=DRAGEN_SNV\n\
##FILTER=<ID=LowQual,Description=\"q\">\n##INFO=<ID=AC,Number=A,Type=Integer,Description=\"c\">\n\
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"d\">\n\
##contig=<ID=chr22,length=50818468>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n";

    /// The input's data lines (one sample), its markers as `read_target_vcf` makes them, and
    /// their genotypes.
    fn input(dir: &Path, lines: &[&str]) -> (String, Vec<TargetMarker>, Vec<Vec<[u8; 2]>>) {
        let path = dir.join("in.vcf");
        std::fs::write(&path, format!("{HEAD}{}\n", lines.join("\n"))).unwrap();
        let (mut m, mut g) = (Vec::new(), Vec::new());
        for l in lines {
            let c: Vec<&str> = l.split('\t').collect();
            let gt = c[9].split(':').next().unwrap();
            for (k, alt) in c[4].split(',').enumerate() {
                m.push(marker(c[0], c[1].parse().unwrap(), &c[3].to_uppercase(), &alt.to_uppercase()));
                let a = |x: &str| match x { "." => GT_MISSING, x => (x.parse::<usize>().unwrap() == k + 1) as u8 };
                let al: Vec<&str> = gt.split(['/', '|']).collect();
                g.push(vec![[a(al[0]), a(al.get(1).unwrap_or(&al[0]))]]);
            }
        }
        (path.to_string_lossy().into_owned(), m, g)
    }

    fn lines_of(path: &Path) -> Vec<String> {
        let mut s = String::new();
        use std::io::Read;
        noodles_bgzf::io::Reader::new(std::fs::File::open(path).unwrap()).read_to_string(&mut s).unwrap();
        s.lines().map(String::from).collect()
    }

    fn opts(drop_unmatched: bool) -> Options<'static> {
        Options { chrom: "22", header_lines: &[], contig_field: "##contig=<ID=22>", drop_unmatched, filter: PhasedFilter::Pass }
    }

    const LINES: [&str; 9] = [
        "chr22\t100\trs1\tA\tC\t50\tPASS\t.\tGT:DP\t0/1:30",   // phaseable, on the panel
        "chr22\t150\t.\tG\tT\t50\tPASS\t.\tGT:DP\t./1:30",     // partial call
        "chr22\t200\t.\tA\tC,G\t50\tPASS\t.\tGT:DP\t1/2:30",   // multi-allelic
        "chr22\t250\trs2\tc\tt\t50\tLowQual\t.\tGT:DP\t1/0:9", // phaseable, lower case, filtered
        "chr22\t300\t.\tA\tG\t50\tPASS\t.\tGT:DP\t1:30",       // haploid, phaseable
        "chr22\t350\t.\tA\t*\t50\tPASS\t.\tGT\t0/1",           // spanning deletion
        "chr22\t400\t.\tT\tA\t50\tPASS\t.\tGT:DP\t0/1:30",     // off the panel
        "chr22\t500\trs3\tG\tA\t50\tPASS\t.\tGT\t0/1",         // duplicate pair: the first is matched
        "chr22\t500\trs3\tG\tA\t50\tPASS\t.\tGT\t1/1",
    ];

    #[test]
    fn only_records_bcftools_m2_without_missing_calls_keeps_are_phaseable() {
        let dir = tempfile::tempdir().unwrap();
        let (path, m, g) = input(dir.path(), &LINES);
        let ok = eligible(&path, &m, &g, "22").unwrap();
        // markers: 100, 150, 200 C, 200 G, 250, 300, 350, 400, 500, 500
        assert_eq!(ok, [true, false, false, false, true, true, false, true, true, true]);
        assert!(eligible(&path, &m, &g, "21").unwrap().iter().all(|&e| !e));
    }

    #[test]
    fn phased_records_are_rewritten_and_every_other_line_is_copied() {
        let dir = tempfile::tempdir().unwrap();
        let (path, m, _) = input(dir.path(), &LINES);
        // chip sites: 100, 250, 300, the first 500 (markers 0, 4, 5, 8)
        let target_idx = [0usize, 4, 5, 8];
        let alleles = [1u8, 0, 0, 1, 1, 1, 1, 0];
        let p = Phased { alleles: &alleles, transforms: &[0, 0, 0, 0], pq: None, haploid: &[] };
        let out = dir.path().join("o.vcf.gz");
        let c = write(&path, &out, &m, &target_idx, 1, Some(&p), &opts(false)).unwrap();
        assert_eq!(c, Counts { phased: 4, copied: 5, dropped: 0 });
        let got = lines_of(&out);
        let data: Vec<&str> = got.iter().filter(|l| !l.starts_with('#')).map(String::as_str).collect();
        assert_eq!(data, [
            "chr22\t100\trs1\tA\tC\t.\tPASS\tAF=0.5000;AC=1;AN=2\tGT\t1|0",
            LINES[1], LINES[2],
            "chr22\t250\trs2\tc\tt\t.\tPASS\tAF=0.5000;AC=1;AN=2\tGT\t0|1",
            "chr22\t300\t.\tA\tG\t.\tPASS\tAF=1.0000;AC=1;AN=1\tGT\t1",
            LINES[5], LINES[6],
            "chr22\t500\trs3\tG\tA\t.\tPASS\tAF=0.5000;AC=1;AN=2\tGT\t1|0",
            LINES[8],
        ]);
        // The input's header lines stay, its contig line included; Selphi's definitions replace its own.
        for l in ["##CHIP=wgs", "##source=DRAGEN_SNV", "##FILTER=<ID=LowQual,Description=\"q\">",
                  "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"d\">", "##contig=<ID=chr22,length=50818468>"] {
            assert!(got.iter().any(|g| g == l), "{l}");
        }
        assert!(!got.iter().any(|g| g == "##contig=<ID=22>" || g.starts_with("##INFO=<ID=AC,Number=A,Type=Integer,Description=\"c\">")));
        assert_eq!(got.iter().filter(|g| g.starts_with("##fileformat")).count(), 1);
        assert!(with_suffix(&out, ".tbi").exists());
        assert!(std::fs::read_dir(dir.path()).unwrap().all(|e| !e.unwrap().file_name().to_string_lossy().ends_with(".part")));
    }

    #[test]
    fn a_swapped_site_is_written_in_the_input_orientation_and_a_changed_call_is_an_error() {
        let dir = tempfile::tempdir().unwrap();
        let (path, m, _) = input(dir.path(), &LINES[..1]);
        let out = dir.path().join("o.vcf.gz");
        let p = Phased { alleles: &[0, 1], transforms: &[1], pq: None, haploid: &[] };
        write(&path, &out, &m, &[0], 1, Some(&p), &opts(false)).unwrap();
        assert!(lines_of(&out).iter().any(|l| l.ends_with("\tGT\t1|0")));
        // A het phased as a hom keeps its call when the sample was read as haploid there; else
        // it is a bug, as is a hom phased as a het.
        let p = Phased { alleles: &[1, 1], transforms: &[0], pq: None, haploid: &[] };
        assert!(write(&path, &out, &m, &[0], 1, Some(&p), &opts(false)).unwrap_err().to_string().contains("changed the call"));
        let p = Phased { alleles: &[1, 1], transforms: &[0], pq: None, haploid: &[(0, 0)] };
        write(&path, &out, &m, &[0], 1, Some(&p), &opts(false)).unwrap();
        assert!(lines_of(&out).iter().any(|l| l.ends_with("\tAF=0.5000;AC=1;AN=2\tGT\t0/1")));
        let (path, m, _) = input(dir.path(), &["chr22\t100\trs1\tA\tC\t50\tPASS\t.\tGT\t1/1"]);
        let p = Phased { alleles: &[0, 1], transforms: &[0], pq: None, haploid: &[] };
        assert!(write(&path, &out, &m, &[0], 1, Some(&p), &opts(false)).unwrap_err().to_string().contains("changed the call"));
    }

    #[test]
    fn nothing_phased_copies_the_input_and_drop_unmatched_keeps_the_matched_records() {
        let dir = tempfile::tempdir().unwrap();
        let (path, m, _) = input(dir.path(), &LINES);
        let out = dir.path().join("o.vcf.gz");
        let c = write(&path, &out, &m, &[0, 4], 1, None, &opts(false)).unwrap();
        assert_eq!(c, Counts { phased: 0, copied: 9, dropped: 0 });
        let data: Vec<String> = lines_of(&out).into_iter().filter(|l| !l.starts_with('#')).collect();
        assert_eq!(data, LINES);
        let c = write(&path, &out, &m, &[0, 4], 1, None, &opts(true)).unwrap();
        assert_eq!(c, Counts { phased: 0, copied: 2, dropped: 7 });
    }

    #[test]
    fn missing_filter_header_lines_pq_and_an_absent_contig_line() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("in.vcf");
        std::fs::write(&path, "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n\
22\t10\t.\tA\tC\t.\t.\t.\tGT\t0/1\t1/1\n").unwrap();
        let m = vec![marker("22", 10, "A", "C")];
        let out = dir.path().join("o.vcf.gz");
        let lines = ["##imputation_panel=panel.reference.bcf".to_string()];
        let o = Options { header_lines: &lines, filter: PhasedFilter::Missing, ..opts(false) };
        let pq = [7u8, crate::diploid::PQ_NONE];
        let p = Phased { alleles: &[0, 1, 1, 1], transforms: &[0], pq: Some(&pq), haploid: &[] };
        write(path.to_str().unwrap(), &out, &m, &[0], 2, Some(&p), &o).unwrap();
        let got = lines_of(&out);
        assert_eq!(got.last().unwrap(), "22\t10\t.\tA\tC\t.\t.\tAF=0.7500;AC=3;AN=4\tGT:PQ\t0|1:7\t1|1");
        assert!(got.iter().any(|l| l == "##imputation_panel=panel.reference.bcf"));
        assert!(got.iter().any(|l| l == concat!("##source=Selphi_v", env!("CARGO_PKG_VERSION"))));
        assert!(got.iter().any(|l| l == "##contig=<ID=22>"));
        assert!(got.iter().any(|l| l.starts_with("##FORMAT=<ID=PQ,")));
    }

    #[test]
    fn every_contig_of_the_records_is_declared_once_under_its_own_name() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("in.vcf");
        std::fs::write(&path, "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n\
chr21\t5\t.\tA\tC\t.\t.\t.\tGT\t0/1\nchr22\t10\t.\tA\t<NON_REF>\t.\t.\tEND=20\tGT\t0/0\n").unwrap();
        let out = dir.path().join("o.vcf.gz");
        let o = Options { contig_field: "##contig=<ID=22,length=50818468,IDX=3>", ..opts(false) };
        let m = vec![marker("chr21", 5, "A", "C")];
        write(path.to_str().unwrap(), &out, &m, &[], 1, None, &o).unwrap();
        let got = lines_of(&out);
        let contigs: Vec<&str> = got.iter().filter(|l| l.starts_with("##contig")).map(String::as_str).collect();
        assert_eq!(contigs, ["##contig=<ID=chr21>", "##contig=<ID=chr22,length=50818468>"]);
    }

    #[test]
    fn a_file_already_at_the_temporary_name_is_left_alone() {
        let dir = tempfile::tempdir().unwrap();
        let (path, m, _) = input(dir.path(), &LINES[..1]);
        let out = dir.path().join("o.vcf.gz");
        let part = with_suffix(&out, &format!(".{}.part", std::process::id()));
        std::fs::write(&part, "theirs").unwrap();
        assert!(write(&path, &out, &m, &[], 1, None, &opts(false)).is_err());
        assert_eq!(std::fs::read_to_string(&part).unwrap(), "theirs");
        assert!(!out.exists() && !with_suffix(&part, ".tbi").exists());
    }

    #[test]
    fn copied_definitions_lose_their_idx_and_are_read_in_any_field_order() {
        assert_eq!(without_idx("##INFO=<ID=XX,Number=1,Type=Integer,Description=\"a, IDX=9\",IDX=2>"),
            "##INFO=<ID=XX,Number=1,Type=Integer,Description=\"a, IDX=9\">");
        assert_eq!(without_idx("##FILTER=<ID=q, Description=\"d\", IDX=1>"), "##FILTER=<ID=q,Description=\"d\">");
        assert_eq!(without_idx("##source=a,IDX=2"), "##source=a,IDX=2");
        assert_eq!(definition("##FORMAT=<Number=1,ID=PQ,Type=Float,Description=\"q\">"), Some(("##FORMAT", "PQ")));
        assert_eq!(definition("##contig=<length=5,ID=chr22>"), Some(("##contig", "chr22")));
    }

    #[test]
    fn an_input_pq_definition_is_refused_only_when_selphi_writes_pq() {
        let dir = tempfile::tempdir().unwrap();
        let (path, m, _) = input(dir.path(), &LINES[..1]);
        let def = "##FORMAT=<ID=PQ,Number=1,Type=Float,Description=\"p\">\n#CHROM";
        std::fs::write(&path, std::fs::read_to_string(&path).unwrap().replace("#CHROM", def)).unwrap();
        let out = dir.path().join("o.vcf.gz");
        let p = Phased { alleles: &[0, 1], transforms: &[0], pq: Some(&[30]), haploid: &[] };
        assert!(write(&path, &out, &m, &[0], 1, Some(&p), &opts(false)).unwrap_err().to_string().contains("FORMAT/PQ"));
        write(&path, &out, &m, &[0], 1, Some(&Phased { pq: None, ..p }), &opts(false)).unwrap();
    }

    #[test]
    fn the_output_keeps_the_vcf_version_of_the_input() {
        let dir = tempfile::tempdir().unwrap();
        let (path, m, _) = input(dir.path(), &LINES[..1]);
        let text = std::fs::read_to_string(&path).unwrap().replace("VCFv4.2", "VCFv4.4");
        std::fs::write(&path, text).unwrap();
        let out = dir.path().join("o.vcf.gz");
        write(&path, &out, &m, &[], 1, None, &opts(false)).unwrap();
        assert_eq!(lines_of(&out)[0], "##fileformat=VCFv4.4");
    }

    #[test]
    fn a_copied_phased_het_without_ps_loses_its_phase_next_to_phased_records() {
        let dir = tempfile::tempdir().unwrap();
        let rec = |c: &str, pos: u32, alt: &str, call: &str| format!("{c}\t{pos}\t.\tA\t{alt}\t.\tPASS\t.\t{call}");
        let given = [rec("chr21", 5, "C,*", "GT\t2|1"), rec("chr22", 100, "C", "GT\t0/1"), rec("chr22", 101, "C,*", "GT\t2|1"),
            rec("chr22", 102, "C,*", "DP:GT:PS\t7:1|2:."), rec("chr22", 103, "C,*", "GT:PS\t1|2:99"),
            rec("chr22", 104, "C,*", "GT\t2|2"), rec("chr22", 105, "C", "GT\t.|1")];
        let lines: Vec<&str> = given.iter().map(String::as_str).collect();
        let (path, m, _) = input(dir.path(), &lines[..1]);
        let mut m = m;
        for (pos, alts) in [(100, "C"), (101, "C,*"), (102, "C,*"), (103, "C,*"), (104, "C,*"), (105, "C")] {
            for a in alts.split(',') { m.push(marker("chr22", pos, "A", a)); }
        }
        std::fs::write(&path, format!("{HEAD}{}\n", lines.join("\n"))).unwrap();
        let out = dir.path().join("o.vcf.gz");
        let calls = |out: &Path| -> Vec<String> {
            lines_of(out).iter().filter(|l| !l.starts_with('#')).map(|l| l.split('\t').next_back().unwrap().to_string()).collect()
        };
        let p = Phased { alleles: &[0, 1], transforms: &[0], pq: None, haploid: &[] };
        write(&path, &out, &m, &[2], 1, Some(&p), &opts(false)).unwrap();
        assert_eq!(calls(&out), ["2|1", "0|1", "2/1", "7:1/2:.", "1|2:99", "2|2", "./1"]);
        // Nothing phased: the input's phase stands.
        write(&path, &out, &m, &[2], 1, None, &opts(false)).unwrap();
        assert_eq!(calls(&out), ["2|1", "0/1", "2|1", "7:1|2:.", "1|2:99", "2|2", ".|1"]);
    }

    #[test]
    fn unphase_changes_only_the_sample_that_needs_it() {
        let head = "22\t1\t.\tA\tC|\t.\t.\tX=0|1\tGT:AB";
        assert_eq!(unphase(format!("{head}\t0|0:0|1\t0|1:0|1\t1/0:.").as_bytes()).unwrap(),
            format!("{head}\t0|0:0|1\t0/1:0|1\t1/0:.").as_bytes());
        assert_eq!(unphase(b"22\t1\t.\tA\tC\t.\t.\t.\tPQ:GT:DP\t40:0|1:7\t30:1|1:8").unwrap(),
            b"22\t1\t.\tA\tC\t.\t.\t.\tPQ:GT:DP\t.:0/1:7\t30:1|1:8", "no quality of a phase that is gone");
        assert!(unphase(format!("{head}\t0|0:0|1\t1:.\t1/0:.").as_bytes()).is_none());
        let psl = |call: &str| unphase(format!("22\t1\t.\tA\tC\t.\t.\t.\tGT:PSL\t{call}").as_bytes()).is_some();
        assert!(psl("0|1:.,.") && !psl("|0/1:chr22*101*1,."));
    }

    #[test]
    fn a_quality_is_kept_only_where_the_input_has_the_panels_order() {
        let none = crate::diploid::PQ_NONE;
        // Sample 1 is heterozygous everywhere, sample 2 not at the third record.
        let alleles = [0u8, 1, 0, 1, 0, 1, 0, 1, 0, 1, 1, 1, 0, 1, 0, 1, 0, 1, 0, 1];
        let q = [none, none, 5, 6, 2, none, 7, 8, 3, 4];
        assert_eq!(qualities_in_input_order(&q, &alleles, &[0, 1, 2, 3, 4], 2), q);
        let swapped = qualities_in_input_order(&q, &alleles, &[1, 0, 2, 3, 4], 2);
        assert_eq!(swapped, [none, none, none, none, none, none, 7, none, 3, 4]);
        // The third record has no quality (phased as rare): the one after it still refers past it.
        let rare = qualities_in_input_order(&[none, 5, none, 2, 9], &[0, 1, 0, 1, 0, 1, 0, 1, 0, 1], &[1, 0, 2, 3, 4], 1);
        assert_eq!(rare, [none, none, none, none, 9]);
    }

    #[test]
    fn a_repeated_header_is_written_once_and_a_telomere_is_copied() {
        let dir = tempfile::tempdir().unwrap();
        let (path, m, _) = input(dir.path(), &["chr22\t100\trs1\tA\tC\t50\tPASS\t.\tGT\t0/1"]);
        let one = std::fs::read_to_string(&path).unwrap().replace("\t0/1", "\t00/01");
        let header: String = one.lines().filter(|l| l.starts_with('#')).map(|l| format!("{l}\n")).collect();
        let telomere = "chr22\t0\t.\tN\t<X>\t.\t.\t.\tGT\t0/0\n";
        std::fs::write(&path, format!("{header}{telomere}{}{header}", &one[header.len()..])).unwrap();
        let out = dir.path().join("o.vcf.gz");
        let p = Phased { alleles: &[1, 0], transforms: &[0], pq: None, haploid: &[] };
        write(&path, &out, &m, &[0], 1, Some(&p), &opts(false)).unwrap();
        let lines = lines_of(&out);
        assert_eq!(lines.iter().filter(|l| l.starts_with("#CHROM")).count(), 1);
        assert_eq!(lines[lines.len() - 2], telomere.trim_end());
        assert!(lines.last().unwrap().ends_with("AF=0.5000;AC=1;AN=2\tGT\t1|0"), "00/01 is 0/1");
        std::fs::write(&path, one.replace("\t00/01", "\t00")).unwrap();
        write(&path, &out, &m, &[0], 1, Some(&p), &opts(false)).unwrap();
        assert!(lines_of(&out).last().unwrap().ends_with("AF=0.0000;AC=0;AN=1\tGT\t00"), "a haploid 00 is REF");
        let mut file = std::fs::OpenOptions::new().append(true).open(&path).unwrap();
        file.write_all(b"##fileformat=VCFv4.4\n").unwrap();
        let e = write(&path, &out, &m, &[0], 1, Some(&p), &opts(false)).unwrap_err();
        assert!(e.to_string().contains("second header"), "another header: {e}");
    }

    #[test]
    fn a_vcf44_leading_phase_is_read_as_the_call_it_starts() {
        let dir = tempfile::tempdir().unwrap();
        let (path, m, _) = input(dir.path(), &["chr22\t100\trs1\tA\tC\t50\tPASS\t.\tGT\t0/1"]);
        std::fs::write(&path, std::fs::read_to_string(&path).unwrap().replace("\t0/1", "\t/0/1")).unwrap();
        let out = dir.path().join("o.vcf.gz");
        let p = Phased { alleles: &[1, 0], transforms: &[0], pq: None, haploid: &[] };
        write(&path, &out, &m, &[0], 1, Some(&p), &opts(false)).unwrap();
        assert!(lines_of(&out).last().unwrap().ends_with("AF=0.5000;AC=1;AN=2\tGT\t1|0"));
    }

    #[test]
    fn a_stale_csi_is_removed_and_a_file_at_the_backup_name_is_left_alone() {
        let dir = tempfile::tempdir().unwrap();
        let (path, m, _) = input(dir.path(), &LINES[..1]);
        let out = dir.path().join("o.vcf.gz");
        std::fs::write(&out, "before").unwrap();
        std::fs::write(with_suffix(&out, ".csi"), "stale").unwrap();
        let prev = with_suffix(&out, &format!(".{}.prev", std::process::id()));
        std::fs::write(&prev, "theirs").unwrap();
        assert!(write(&path, &out, &m, &[], 1, None, &opts(false)).is_err());
        assert_eq!(std::fs::read_to_string(&prev).unwrap(), "theirs");
        assert_eq!(std::fs::read_to_string(&out).unwrap(), "before");
        assert_eq!(std::fs::read_to_string(with_suffix(&out, ".csi")).unwrap(), "stale");
        std::fs::remove_file(&prev).unwrap();
        write(&path, &out, &m, &[], 1, None, &opts(false)).unwrap();
        assert!(!with_suffix(&out, ".csi").exists());
        assert_eq!(std::fs::read_dir(dir.path()).unwrap().count(), 3); // input, output, index
        // One that cannot be moved away stops the run before the output is touched.
        std::fs::write(&out, "before").unwrap();
        std::fs::create_dir(with_suffix(&out, ".csi")).unwrap();
        assert!(write(&path, &out, &m, &[], 1, None, &opts(false)).is_err());
        assert_eq!(std::fs::read_to_string(&out).unwrap(), "before");
    }

    #[test]
    fn a_failed_publication_keeps_the_previous_output() {
        let dir = tempfile::tempdir().unwrap();
        let (path, m, _) = input(dir.path(), &LINES[..1]);
        let out = dir.path().join("o.vcf.gz");
        std::fs::write(&out, "before").unwrap();
        std::fs::create_dir(with_suffix(&out, ".tbi")).unwrap();
        assert!(write(&path, &out, &m, &[], 1, None, &opts(false)).is_err());
        assert_eq!(std::fs::read_to_string(&out).unwrap(), "before");
        std::fs::remove_dir(with_suffix(&out, ".tbi")).unwrap();
        write(&path, &out, &m, &[], 1, None, &opts(false)).unwrap();
        assert!(lines_of(&out).len() > 1);
        assert_eq!(std::fs::read_dir(dir.path()).unwrap().count(), 3); // input, output, index
    }

    #[test]
    fn a_line_that_is_not_a_vcf_record_is_an_error() {
        let dir = tempfile::tempdir().unwrap();
        let out = dir.path().join("o.vcf.gz");
        for bad in ["chr22\tx\t.\tA\tC\t50\tPASS\t.\tGT\t0/1", "chr22\t100\t.\tA\tC\t50\tPASS",
                    "chr22\t100\t.\tA\tC\t50\tPASS\t.\tGT", "chr22\t100\t.\tA\tC\t50\tPASS\t.\tGT\t0/1\t1/1"] {
            let path = dir.path().join("in.vcf");
            std::fs::write(&path, format!("{HEAD}{bad}\n")).unwrap();
            let m = if bad.contains("GT\t") && !bad.contains("\tx\t") { vec![marker("chr22", 100, "A", "C")] } else { vec![] };
            let e = write(path.to_str().unwrap(), &out, &m, &[], 1, None, &opts(false)).unwrap_err();
            assert!(e.to_string().contains("not a VCF record"), "{e}");
        }
    }

    #[test]
    fn a_contig_intersect_variants_would_not_match_is_refused() {
        let dir = tempfile::tempdir().unwrap();
        let line = "Chr22\t100\trs1\tA\tC\t50\tPASS\t.\tGT:DP\t0/1:30";
        let (path, m, g) = input(dir.path(), &[line]);
        assert!(eligible(&path, &m, &g, "22").unwrap_err().to_string().contains("contig Chr22"));
    }

    #[test]
    fn unsorted_input_records_of_other_contigs_and_a_wrong_chromosome() {
        let dir = tempfile::tempdir().unwrap();
        let out = dir.path().join("o.vcf.gz");
        let (path, m, _) = input(dir.path(), &[LINES[6], LINES[0]]);
        assert!(write(&path, &out, &m, &[], 1, None, &opts(false)).unwrap_err().to_string().contains("not sorted"));
        assert!(std::fs::read_dir(dir.path()).unwrap().all(|e| !e.unwrap().file_name().to_string_lossy().starts_with("o.vcf.gz")));
        let other = "chr21\t100\t.\tA\tC\t50\tPASS\t.\tGT:DP\t0/1:30";
        let (path, m, _) = input(dir.path(), &[other, LINES[0]]);
        let c = write(&path, &out, &m, &[], 1, None, &opts(false)).unwrap();
        assert_eq!(c.copied, 2);
        let (path, m, _) = input(dir.path(), &[LINES[0], other, LINES[6]]);
        assert!(write(&path, &out, &m, &[], 1, None, &opts(false)).is_err());
        let (path, m, _) = input(dir.path(), &[other]);
        assert!(write(&path, &out, &m, &[], 1, None, &opts(false)).unwrap_err().to_string().contains("no record on chromosome 22"));
    }

    #[test]
    fn markers_that_do_not_line_up_with_the_records_are_an_error() {
        let dir = tempfile::tempdir().unwrap();
        let (path, mut m, g) = input(dir.path(), &LINES);
        m[3].pos = 201;
        assert!(eligible(&path, &m, &g, "22").is_err());
        let (path, mut m, g) = input(dir.path(), &LINES);
        m[0].alt_allele = "G".into();
        assert!(eligible(&path, &m, &g, "22").is_err());
        let (path, mut m, g) = input(dir.path(), &LINES);
        m.push(m[0].clone());
        assert!(eligible(&path, &m, &g, "22").is_err());
        m.truncate(m.len() - 2);
        let out = dir.path().join("o.vcf.gz");
        assert!(write(&path, &out, &m, &[], 1, None, &opts(false)).is_err());
    }

    #[test]
    fn a_bcf_input_is_refused() {
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("x.bcf");
        std::fs::write(&p, b"x").unwrap();
        assert!(check_input(p.to_str().unwrap()).is_err());
        let (path, _, _) = input(dir.path(), &LINES[..1]);
        assert!(check_input(&path).is_ok());
    }
}
