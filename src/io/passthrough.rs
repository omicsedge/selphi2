//! Target records that match no reference-panel site, written to the output at
//! their position (default on; `--drop-unmatched` turns it off).
//!
//! An imputation run emits the panel's sites. A target record whose
//! `(pos, REF, ALT)` matches no panel site cannot be phased against the panel or
//! imputed, so without this module it simply disappears from the output. Here
//! it is carried through as given: ID, REF, every ALT, and each sample's GT with
//! its allele indexes, phasing separator and ploidy. QUAL, FILTER and INFO are
//! `.`, which keeps the output header unchanged (a run with no such record is
//! byte-identical) and marks the record as untouched by Selphi.
//!
//! Records are collected after the panel intersection by a second read of the
//! target restricted to the run's chromosome: through its `.tbi`/`.csi` index
//! when there is one, otherwise by scanning the file. Each record is anchored to
//! the first panel variant with a larger position, and the writers emit it just
//! before that variant (records past the last panel variant follow it), so the
//! output stays sorted with no second pass over it.
//!
//! VCF, BCF and SelfDecode carry every record. Parquet and PGEN hold one ALT
//! dosage per row, so they carry the biallelic records and skip the others;
//! the run log says how many.

use crate::srp::csi;
use crate::io::target_io::{allele_upper, filters_failed, input_filter_missing, is_ref_symbolic, VcfLines};
use crate::io::vcf_text::{is_bcf, panel_name, Call, VcfHeader};
use std::collections::HashSet;
use std::io;
use std::ops::Range;

/// Allele code of a missing allele (`.`).
pub const MISSING: u8 = u8::MAX;
/// Second-allele code of a haploid call (no second allele).
pub const ABSENT: u8 = u8::MAX - 1;

/// `(pos, REF, first ALT)` of a target record — the key the panel intersection
/// matched on. A record whose key is in the matched set is a panel site.
pub type SiteKey = (i64, String, String);

/// One target record carried into the output.
pub struct PassRecord {
    pub pos: i64,
    /// `.` when the input has none.
    pub id: String,
    pub ref_allele: String,
    /// Every ALT allele; empty when the input ALT is `.`.
    pub alts: Vec<String>,
    /// Two allele codes per sample: an allele index, [`MISSING`], or (second
    /// slot) [`ABSENT`] for a haploid call.
    gt: Vec<u8>,
    /// Per sample: the separator before the second allele is `|`.
    phased: Vec<bool>,
}

impl PassRecord {
    /// The record with its samples' calls. A `filtered` one (unless --input-filter keep) is written
    /// as the no-calls the run used, ploidy and phasing kept.
    fn new(pos: i64, id: String, ref_allele: String, alts: Vec<String>, calls: impl Iterator<Item = Call>, filtered: bool) -> Self {
        let code = |a: Option<usize>| a.filter(|&a| !filtered && a < usize::from(ABSENT)).map_or(MISSING, |a| a as u8);
        let (mut gt, mut phased) = (Vec::new(), Vec::new());
        for c in calls {
            gt.extend([code(c.first), c.second.map_or(ABSENT, code)]);
            phased.push(c.phased);
        }
        PassRecord { pos, id, ref_allele, alts, gt, phased }
    }

    /// One ALT allele: representable in the dosage formats.
    #[inline]
    pub fn is_biallelic(&self) -> bool { self.alts.len() == 1 }

    #[inline]
    pub fn alleles(&self, s: usize) -> (u8, u8, bool) {
        (self.gt[2 * s], self.gt[2 * s + 1], self.phased[s])
    }

    /// Largest allele index over all samples (0 when every allele is REF or missing).
    pub fn max_allele(&self) -> u8 {
        self.gt.iter().copied().filter(|&a| a < ABSENT).max().unwrap_or(0)
    }

    /// ALT allele count of sample `s` for a biallelic record, `None` when an
    /// allele is missing.
    #[inline]
    pub fn alt_count(&self, s: usize) -> Option<u8> {
        let (a0, a1, _) = self.alleles(s);
        if a0 == MISSING || a1 == MISSING { return None; }
        Some((a0 > 0) as u8 + (a1 != ABSENT && a1 > 0) as u8)
    }

    /// ALT allele frequency over two haplotype slots per sample, as for a chip
    /// site: the summed DS of the called samples over 2·n (a no-call sample adds
    /// nothing; the batched Parquet merger computes the same value).
    pub fn alt_freq(&self) -> f32 {
        let n = self.phased.len();
        if n == 0 { return 0.0; }
        let alt: u32 = (0..n).map(|s| self.alt_count(s).unwrap_or(0) as u32).sum();
        alt as f32 / (2 * n) as f32
    }

    /// The ALT column text (`A`, `A,C`, or `.`).
    pub fn alt_text(&self) -> String {
        if self.alts.is_empty() { ".".to_string() } else { self.alts.join(",") }
    }

    /// The biallelic record of ALT `k` (1-based) of this record, split as
    /// `bcftools norm -m-` splits it: allele `k` becomes 1, REF and every other
    /// ALT 0; missing alleles, haploid calls and phasing are kept.
    fn split_alt(&self, k: usize) -> PassRecord {
        // A call of a gVCF `<NON_REF>` placeholder is unknown, not REF.
        let placeholder = |a: u8| a >= 1 && self.alts.get(a as usize - 1).is_some_and(|x| is_ref_symbolic(x));
        let gt = self.gt.iter().map(|&a| match a {
            MISSING | ABSENT => a,
            _ if placeholder(a) => MISSING,
            _ => (usize::from(a) == k) as u8,
        }).collect();
        PassRecord {
            pos: self.pos, id: self.id.clone(), ref_allele: self.ref_allele.clone(),
            alts: vec![self.alts[k - 1].clone()], gt, phased: self.phased.clone(),
        }
    }
}

/// The unmatched records of one chromosome, each anchored to the panel variant
/// it precedes.
pub struct Passthrough {
    /// Contig spelling of the panel, which the output uses.
    chrom: String,
    recs: Vec<PassRecord>,
    /// `anchor[i]` = number of panel variants at or before `recs[i].pos`;
    /// record `i` is written immediately before panel variant `anchor[i]`.
    anchor: Vec<usize>,
}

impl Passthrough {
    /// Anchor `recs` (any order) against the panel's sorted variant positions.
    pub fn new(chrom: &str, mut recs: Vec<PassRecord>, panel_pos: impl Fn(usize) -> i64, n_panel: usize) -> Self {
        recs.sort_by_key(|r| r.pos); // stable: input order within a position
        let anchor = recs.iter().map(|r| {
            // First panel variant with pos > r.pos (panel positions are sorted).
            let (mut lo, mut hi) = (0usize, n_panel);
            while lo < hi {
                let mid = (lo + hi) / 2;
                if panel_pos(mid) <= r.pos { lo = mid + 1 } else { hi = mid }
            }
            lo
        }).collect();
        Self { chrom: chrom.to_string(), recs, anchor }
    }

    #[inline] pub fn len(&self) -> usize { self.recs.len() }
    #[inline] pub fn is_empty(&self) -> bool { self.recs.is_empty() }
    #[inline] pub fn chrom(&self) -> &str { &self.chrom }
    #[inline] pub fn rec(&self, i: usize) -> &PassRecord { &self.recs[i] }

    /// Records not representable in the dosage formats (more than one ALT, or none).
    pub fn n_not_biallelic(&self) -> usize { self.recs.iter().filter(|r| !r.is_biallelic()).count() }

    /// Records anchored in panel-variant range `lo..hi` (indices into the records).
    pub fn anchored_in(&self, lo: usize, hi: usize) -> Range<usize> {
        let a = self.anchor.partition_point(|&x| x < lo);
        let b = self.anchor.partition_point(|&x| x < hi);
        a..b
    }

    /// Records written immediately before panel variant `v` (`v == n_panel`:
    /// the records after the last panel variant).
    #[inline]
    pub fn before(&self, v: usize) -> Range<usize> { self.anchored_in(v, v + 1) }

    #[inline]
    pub fn anchor(&self, i: usize) -> usize { self.anchor[i] }

    /// Append record `i` as a VCF line holding samples `samples`.
    pub fn append_vcf(&self, i: usize, samples: Range<usize>, buf: &mut Vec<u8>) {
        let r = &self.recs[i];
        buf.extend_from_slice(self.chrom.as_bytes());
        buf.push(b'\t');
        buf.extend_from_slice(r.pos.to_string().as_bytes());
        buf.push(b'\t');
        buf.extend_from_slice(r.id.as_bytes());
        buf.push(b'\t');
        buf.extend_from_slice(r.ref_allele.as_bytes());
        buf.push(b'\t');
        if r.alts.is_empty() {
            buf.push(b'.');
        } else {
            for (k, a) in r.alts.iter().enumerate() {
                if k > 0 { buf.push(b','); }
                buf.extend_from_slice(a.as_bytes());
            }
        }
        buf.extend_from_slice(b"\t.\t.\t.\tGT");
        for s in samples {
            let (a0, a1, phased) = r.alleles(s);
            buf.push(b'\t');
            push_allele(buf, a0);
            if a1 != ABSENT {
                buf.push(if phased { b'|' } else { b'/' });
                push_allele(buf, a1);
            }
        }
        buf.push(b'\n');
    }

    /// Fill the PGEN values of biallelic record `i` for samples `samples`
    /// (written from index 0): the ALT count as hardcall and dosage, or 3 / NaN
    /// (missing) for a no-call.
    pub fn fill_dosage_fields(&self, i: usize, samples: Range<usize>, hardcall: &mut [u8], dosage: &mut [f32]) {
        let r = &self.recs[i];
        for (k, s) in samples.enumerate() {
            let (h, d) = match r.alt_count(s) { Some(c) => (c, c as f32), None => (3, f32::NAN) };
            hardcall[k] = h;
            dosage[k] = d;
        }
    }
}

/// GT text of one sample (`0|1`, `1/2`, `./.`, `1`, `.`).
pub fn gt_text(a0: u8, a1: u8, phased: bool) -> String {
    let mut b = Vec::with_capacity(3);
    push_allele(&mut b, a0);
    if a1 != ABSENT {
        b.push(if phased { b'|' } else { b'/' });
        push_allele(&mut b, a1);
    }
    String::from_utf8(b).expect("ASCII")
}

#[inline]
fn push_allele(buf: &mut Vec<u8>, a: u8) {
    if a == MISSING {
        buf.push(b'.');
    } else if a < 10 {
        buf.push(b'0' + a);
    } else {
        buf.extend_from_slice(a.to_string().as_bytes());
    }
}

/// Strip a leading `chr` (case-insensitive) for contig comparison.
fn bare(c: &str) -> &str {
    if c.len() > 3 && c.get(..3).is_some_and(|p| p.eq_ignore_ascii_case("chr")) { &c[3..] } else { c }
}

/// Read the records of `contig` (target spelling) from the target at `path`
/// whose `(pos, REF, first ALT)` is not in `matched`. VCF(.gz) or BCF; reads
/// only that contig through the `.tbi`/`.csi` index when there is one, otherwise
/// scans the file. Matched records are recognised from their lazily-read
/// position and alleles without decoding their samples, so the pass costs
/// little when nearly every record is a panel site. With `all_sites`, ALT `.` records whose every
/// call is REF or missing are left out: they are an all-sites file's reference calls, which the
/// run read as such (`variant_only::FillPlan`), not records of its to write back.
pub fn collect(path: &str, contig: &str, matched: &HashSet<SiteKey>, all_sites: bool) -> io::Result<Vec<PassRecord>> {
    let want = panel_name(contig);
    let mut out = Vec::new();
    if path.ends_with(".bcf") || is_bcf(path) {
        let region = noodles_core_vcf::Region::new(contig, ..);
        if let Ok(mut reader) = noodles_bcf::io::indexed_reader::Builder::default().build_from_path(path) {
            let header = reader.read_header()?;
            if let Ok(query) = reader.query(&header, &region) {
                for rec in query { scan(&rec?, &header, want, matched, all_sites, &mut out)?; }
                return Ok(out);
            }
        }
        let mut reader = noodles_bcf::io::reader::Builder::default().build_from_path(path)?;
        let header = reader.read_header()?;
        for rec in reader.records() { scan(&rec?, &header, want, matched, all_sites, &mut out)?; }
    } else {
        let start = csi::tbi_start(path, contig).or_else(|| csi::csi_start(path, contig));
        let indexed = VcfLines::open_contig(path, start, contig);
        let has_index = indexed.is_some();
        let (mut lines, mut header) = (VcfLines::open(path)?, VcfHeader::new(path));
        if let Some(at_contig) = indexed {
            while header.samples.is_empty() && let Some(line) = lines.next_line()? { header.is_record(line)?; }
            lines = at_contig;
        }
        while let Some(line) = lines.next_line()? {
            if !header.is_record(line)? { continue; }
            let line = String::from_utf8_lossy(line);
            let chrom = line.split('\t').next().unwrap_or("");
            // An index is of the contig by its exact name.
            if if has_index { chrom == contig } else { panel_name(chrom) == want } {
                scan_line(&line, header.leading_phase, matched, all_sites, &mut out);
            } else if has_index { break; }
        }
    }
    Ok(out)
}

/// [`keep`] on a decoded BCF record, when it is on the wanted contig.
fn scan(
    rec: &impl noodles_vcf::variant::Record, header: &noodles_vcf::Header, want: &str,
    matched: &HashSet<SiteKey>, all_sites: bool, out: &mut Vec<PassRecord>,
) -> io::Result<()> {
    use noodles_vcf::variant::record_buf::info::field::Value;
    if panel_name(rec.reference_sequence_name(header)?) != want { return Ok(()); }
    let Some(start) = rec.variant_start().transpose()? else { return Ok(()) };
    let pos = usize::from(start) as i64;
    let ref_allele = rec.reference_bases().iter().map(|b| b.map(char::from)).collect::<io::Result<String>>()?;
    let alts = rec.alternate_bases().iter().map(|a| a.map(allele_upper)).collect::<io::Result<Vec<String>>>()?;
    keep((pos, allele_upper(&ref_allele)), alts, matched, all_sites, out, |key, alts| {
        let buf = noodles_vcf::variant::RecordBuf::try_from_variant_record(header, rec)?;
        let end = match buf.info().get("END") { Some(Some(Value::Integer(e))) => Some(i64::from(*e)), _ => None };
        Ok((pass_record(&buf, key, alts), end))
    })
}

/// [`keep`] on a line of VCF text. Only the columns it carries are read: an INFO, QUAL or header
/// the specification does not allow is no reason to refuse a file whose calls are clear.
fn scan_line(line: &str, leading_phase: bool, matched: &HashSet<SiteKey>, all_sites: bool, out: &mut Vec<PassRecord>) {
    let f: Vec<&str> = line.splitn(10, '\t').collect();
    let [_, pos, id, reference, alt, _, filter, info, format, samples] = f[..] else { return };
    let Some(pos) = pos.parse::<i64>().ok().filter(|&p| p > 0) else { return };
    let alts = if alt == "." { Vec::new() } else { alt.split(',').map(allele_upper).collect() };
    let whole = |(pos, ref_allele): (i64, String), alts: Vec<String>| {
        let gt_at = format.split(':').position(|k| k == "GT");
        let calls = samples.split('\t').map(|s| {
            Call::parse(gt_at.and_then(|k| s.split(':').nth(k)).unwrap_or("").as_bytes(), alts.len(), leading_phase)
        });
        let end = info.split(';').find_map(|kv| kv.strip_prefix("END=")?.parse().ok());
        let id = id.split(';').next().filter(|i| !i.is_empty()).unwrap_or(".").to_string();
        let filtered = input_filter_missing() && filters_failed(filter.split(';'));
        Ok((PassRecord::new(pos, id, ref_allele, alts.clone(), calls, filtered), end))
    };
    keep((pos, allele_upper(reference)), alts, matched, all_sites, out, whole).expect("text records are read already");
}

/// Keeps a record of the run's contig when it is not a matched panel site. `whole` makes the
/// [`PassRecord`] and gives INFO/END; it is called only for a record that is kept.
///
/// The target readers split a multi-allelic record into one marker per ALT, so
/// each ALT is matched on its own. A record none of whose ALTs matched is carried
/// as given; one whose every ALT matched is a panel site; for one in between, the
/// ALTs the panel lacks are carried as split biallelic records (the
/// `bcftools norm -m-` form the matched ALTs took), so no allele of the input is
/// lost and none is written twice.
fn keep(
    (pos, ref_allele): (i64, String), alts: Vec<String>, matched: &HashSet<SiteKey>, all_sites: bool,
    out: &mut Vec<PassRecord>, whole: impl FnOnce((i64, String), Vec<String>) -> io::Result<(PassRecord, Option<i64>)>,
) -> io::Result<()> {
    let is_matched = |a: &str| matched.contains(&(pos, ref_allele.clone(), a.to_string()));
    if alts.len() <= 1 {
        // A gVCF reference block is no record of the input's to write back.
        if is_matched(alts.first().map_or(".", String::as_str)) || alts.first().is_some_and(|a| is_ref_symbolic(a)) { return Ok(()); }
        let (r, end) = whole((pos, ref_allele), alts)?;
        // Nor is an ALT `.` block (`bcftools call --gvcf` writes its blocks so, with an END).
        let block = r.alts.is_empty() && end.is_some_and(|e| e >= pos);
        if !block && !(all_sites && r.alts.is_empty() && r.max_allele() == 0) { out.push(r); }
        return Ok(());
    }
    // Multi-allelic: which ALTs (1-based allele indexes) did the panel match? A gVCF's
    // `<NON_REF>` placeholder is never one to carry.
    let unmatched: Vec<usize> = (1..=alts.len()).filter(|&k| !is_matched(&alts[k - 1]) && !is_ref_symbolic(&alts[k - 1])).collect();
    if unmatched.is_empty() { return Ok(()); }
    let n_alts = alts.len();
    let (r, _) = whole((pos, ref_allele), alts)?;
    if unmatched.len() == n_alts { out.push(r); } else { out.extend(unmatched.into_iter().map(|k| r.split_alt(k))); }
    Ok(())
}

/// The `##contig` header line of each contig the target at `path` declares, keyed
/// by its name without `chr`, as `##contig=<ID=name[,length=n]>`.
pub fn target_contig_lines(path: &str) -> io::Result<std::collections::HashMap<String, String>> {
    let line = |name: &str, length: Option<u64>| {
        let length = length.map(|n| format!(",length={n}")).unwrap_or_default();
        (bare(name).to_string(), format!("##contig=<ID={name}{length}>"))
    };
    if path.ends_with(".bcf") || is_bcf(path) {
        let header = noodles_bcf::io::reader::Builder::default().build_from_path(path)?.read_header()?;
        return Ok(header.contigs().iter().map(|(name, map)| line(name, map.length().map(|n| n as u64))).collect());
    }
    let mut out = std::collections::HashMap::new();
    let mut lines = VcfLines::open(path)?;
    while let Some(l) = lines.next_line()?.filter(|l| l.starts_with(b"##")) {
        if let Some((name, length)) = crate::io::contig_length::contig_id_and_length(&String::from_utf8_lossy(l)) {
            out.extend([line(name, length)]);
        }
    }
    Ok(out)
}

/// Every record of `contig` in the target at `path`, as given (a whole target
/// chromosome the panel lacks), anchored before panel variant 0. `out_contig` is
/// the spelling written.
pub fn whole_contig(path: &str, contig: &str, out_contig: &str) -> io::Result<Passthrough> {
    let recs = collect(path, contig, &HashSet::new(), false)?;
    Ok(Passthrough::new(out_contig, recs, |_| 0, 0))
}

fn pass_record(rec: &noodles_vcf::variant::RecordBuf, (pos, ref_allele): (i64, String), alts: Vec<String>) -> PassRecord {
    use noodles_vcf::variant::record_buf::samples::sample::Value;
    let id = rec.ids().as_ref().iter().next().cloned().unwrap_or_else(|| ".".to_string());
    let n_alts = alts.len();
    let calls = rec.samples().values().map(|sample| match sample.get("GT").flatten() {
        Some(Value::Genotype(g)) => Call::from_genotype(g, n_alts),
        // No GT value at all (`.`): missing, ploidy unknown — written back as `.`.
        _ => Call::parse(b"", 0, false),
    }).collect::<Vec<_>>();
    let filtered = input_filter_missing() && filters_failed(rec.filters().as_ref().iter().map(String::as_str));
    PassRecord::new(pos, id, ref_allele, alts, calls.into_iter(), filtered)
}

/// The passthrough records of one chromosome of a run: the target records of
/// that chromosome that the panel intersection did not keep (`target_idx`),
/// anchored against `srp`. The output contig is `out_contig`, or the panel's
/// spelling when `None`. `Ok(None)` when every record is a panel site.
pub fn for_chromosome(
    target_path: &str,
    srp: &crate::srp::SrpReader,
    markers: &[crate::io::target_io::TargetMarker],
    target_idx: &[usize],
    out_contig: Option<&str>,
    all_sites: bool,
) -> io::Result<Option<Passthrough>> {
    let Some(first) = target_idx.first().and_then(|&t| markers.get(t)) else { return Ok(None) };
    let matched = matched_keys(target_idx.iter().map(|&t| &markers[t]));
    let recs = collect(target_path, &first.chrom, &matched, all_sites)?;
    if recs.is_empty() { return Ok(None); }
    let contig = match out_contig {
        Some(c) => c.to_string(),
        None => crate::io::pipeline::parse_variant_parts(srp, 0).map(|p| p.0.to_string())
            .unwrap_or_else(|| srp.chromosome().to_string()),
    };
    Ok(Some(Passthrough::new(&contig, recs, |i| srp.variants.pos(i), srp.variants.len())))
}

/// One log line: how many records were carried and how many only reach VCF/BCF.
pub fn log_summary(pass: &Passthrough) -> String {
    let other = pass.n_not_biallelic();
    format!("Target sites absent from the panel: {} written as given{}", pass.len(),
        if other > 0 { format!(" ({} not biallelic, so not in Parquet/PGEN)", other) } else { String::new() })
}

/// Matched-site keys of a run: the target markers the panel intersection kept.
pub fn matched_keys<'a>(markers: impl Iterator<Item = &'a crate::io::target_io::TargetMarker>) -> HashSet<SiteKey> {
    markers.map(|m| (m.pos, m.ref_allele.clone(), m.alt_allele.clone())).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rec(pos: i64, alts: &[&str], gts: &[(u8, u8, bool)]) -> PassRecord {
        PassRecord {
            pos, id: ".".into(), ref_allele: "A".into(),
            alts: alts.iter().map(|s| s.to_string()).collect(),
            gt: gts.iter().flat_map(|&(a, b, _)| [a, b]).collect(),
            phased: gts.iter().map(|&(_, _, p)| p).collect(),
        }
    }

    #[test]
    fn records_precede_the_first_panel_variant_with_a_larger_position() {
        let panel = [100i64, 200, 200, 300];
        let p = Passthrough::new("chr1", vec![
            rec(350, &["G"], &[]), rec(50, &["G"], &[]), rec(200, &["G"], &[]), rec(250, &["G"], &[]),
        ], |i| panel[i], panel.len());
        let anchors: Vec<_> = (0..p.len()).map(|i| (p.rec(i).pos, p.anchor(i))).collect();
        assert_eq!(anchors, vec![(50, 0), (200, 3), (250, 3), (350, 4)]);
        assert_eq!(p.before(3), 1..3);
        assert_eq!(p.before(4), 3..4);
        assert_eq!(p.anchored_in(0, 3), 0..1);
    }

    #[test]
    fn vcf_lines_keep_the_input_genotypes() {
        let p = Passthrough::new("22", vec![
            rec(5, &["C", "T"], &[(0, 2, true), (MISSING, 1, false), (1, ABSENT, false)]),
            rec(6, &[], &[(0, 0, false), (MISSING, MISSING, false), (0, ABSENT, false)]),
        ], |_| 0, 0);
        let mut buf = Vec::new();
        p.append_vcf(0, 0..3, &mut buf);
        p.append_vcf(1, 1..3, &mut buf);
        assert_eq!(String::from_utf8(buf).unwrap(),
            "22\t5\t.\tA\tC,T\t.\t.\t.\tGT\t0|2\t./1\t1\n22\t6\t.\tA\t.\t.\t.\t.\tGT\t./.\t0\n");
    }

    #[test]
    fn lowercase_bases_are_the_panel_site_and_written_upper_case() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("t.vcf");
        std::fs::write(&path, "##fileformat=VCFv4.2\n##contig=<ID=22>\n\
            ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
            #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts\n\
            22\t100\t.\tC\tCaAT\t.\t.\t.\tGT\t0/1\n\
            22\t200\t.\tCctgGTG\tC\t.\t.\t.\tGT\t0/1\n\
            22\t300\t.\tA\tc,G\t.\t.\t.\tGT\t1/2\n\
            22\t400\t.\ttA\tT\t.\t.\t.\tGT\t0/1\n").unwrap();
        let matched: HashSet<SiteKey> = [(100, "C", "CAAT"), (300, "A", "G"), (400, "TA", "T")].iter()
            .map(|&(p, r, a)| (p, r.to_string(), a.to_string())).collect();
        let out = collect(path.to_str().unwrap(), "22", &matched, false).unwrap();
        let got: Vec<_> = out.iter().map(|r| (r.pos, r.ref_allele.as_str(), r.alts.join(","))).collect();
        assert_eq!(got, vec![(200, "CCTGGTG", "C".to_string()), (300, "A", "C".to_string())]);
    }

    #[test]
    fn dosage_fields_count_alt_alleles_and_mark_missing() {
        let p = Passthrough::new("1", vec![rec(1, &["C"], &[(0, 1, true), (1, 1, false), (MISSING, 0, false), (1, ABSENT, false)])], |_| 0, 0);
        let (mut h, mut d) = ([0u8; 4], [0f32; 4]);
        p.fill_dosage_fields(0, 0..4, &mut h, &mut d);
        assert_eq!(h, [1, 2, 3, 1]);
        assert_eq!(&d[..2], &[1.0, 2.0]);
        assert!(d[2].is_nan());
        assert_eq!(d[3], 1.0);
        assert!((p.rec(0).alt_freq() - 4.0 / 8.0).abs() < 1e-6); // 1 + 2 + (no-call) + 1
    }

    #[test]
    fn a_split_alt_counts_its_own_allele_only() {
        let r = rec(5, &["C", "T"], &[(0, 2, true), (1, 2, false), (MISSING, 2, false), (2, ABSENT, false)]);
        let t = r.split_alt(2);
        assert_eq!(t.alts, vec!["T".to_string()]);
        let p = Passthrough::new("22", vec![t], |_| 0, 0);
        let mut buf = Vec::new();
        p.append_vcf(0, 0..4, &mut buf);
        assert_eq!(String::from_utf8(buf).unwrap(), "22\t5\t.\tA\tT\t.\t.\t.\tGT\t0|1\t0/1\t./1\t1\n");
    }

    #[test]
    fn a_contig_is_found_with_any_index_or_none() {
        use noodles_csi::binning_index::{index::{header::Builder, reference_sequence::bin::Chunk}, Indexer};
        use std::io::Write;
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("t.vcf.gz");
        let p = path.to_str().unwrap();
        // Two contigs; the wanted one is the second.
        let mut w = noodles_bgzf::io::Writer::new(std::fs::File::create(&path).unwrap());
        w.write_all(b"##fileformat=VCFv4.4\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n21\t5\t.\tA\tC\t.\t.\t.\tGT\t0/1\n").unwrap();
        w.flush().unwrap();
        let (start, line) = (u64::from(w.virtual_position()), b"22\t7\t.\tG\tT\t.\t.\tbad;;=\tGT\t/0/1\n");
        w.write_all(line).unwrap();
        w.finish().unwrap();
        let read = || collect(p, "22", &HashSet::new(), false).unwrap().iter().map(|r| (r.pos, r.gt.clone())).collect::<Vec<_>>();
        let want = vec![(7, vec![0, 1])];
        assert_eq!(read(), want, "no index");
        assert_eq!((csi::tbi_start(p, "22"), csi::csi_start(p, "22")), (None, None));
        crate::srp::csi::build_tbi_index(&path).unwrap();
        assert_eq!(csi::tbi_start(p, "22").map(u64::from), Some(start));
        assert_eq!(read(), want, ".tbi");
        // Chr22 is another contig, as for the panel match.
        let two = dir.path().join("two.vcf.gz");
        let mut w = noodles_bgzf::io::Writer::new(std::fs::File::create(&two).unwrap());
        write!(w, "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n22\t7\t.\tG\tT\t.\t.\t.\tGT\t0/1\nChr22\t9\t.\tG\tT\t.\t.\t.\tGT\t0/1\n").unwrap();
        w.finish().unwrap();
        let n = || collect(two.to_str().unwrap(), "22", &HashSet::new(), false).unwrap().len();
        assert_eq!(n(), 1, "without an index either");
        crate::srp::csi::build_tbi_index(&two).unwrap();
        assert_eq!(n(), 1);
        std::fs::write(format!("{p}.tbi"), b"not an index").unwrap();
        assert_eq!(read(), want, "an unreadable index is none");
        std::fs::remove_file(format!("{p}.tbi")).unwrap();
        let names = ["21", "22"].into_iter().map(|n| n.as_bytes().to_vec().into()).collect();
        let mut ix = Indexer::<noodles_csi::binning_index::index::reference_sequence::index::BinnedIndex>::default()
            .set_header(Builder::vcf().set_reference_sequence_names(names).build());
        let at = |v: u64| v.try_into().unwrap();
        for (id, pos, a, b) in [(0usize, 5usize, 0u64, start), (1, 7, start, start + 40)] {
            let pos = noodles_core::Position::new(pos).unwrap();
            ix.add_record(Some((id, pos, pos, true)), Chunk::new(at(a), at(b))).unwrap();
        }
        noodles_csi::fs::write(format!("{p}.csi"), &ix.build(2)).unwrap();
        assert_eq!(csi::csi_start(p, "22").map(u64::from), Some(start));
        assert_eq!(read(), want, ".csi");
        // The index of a longer file: past the end, or another contig's record.
        let stale = |at: u64| VcfLines::open_contig(p, Some(at.into()), "22").is_none();
        assert!(stale(1 << 40) && stale(0) && stale(start + 60_000) && !stale(start));
        // An offset past its block, at the second of the next block's records: the first would be lost.
        let q = dir.path().join("q.vcf.gz");
        let mut w = noodles_bgzf::io::Writer::new(std::fs::File::create(&q).unwrap());
        w.write_all(b"##a\n").unwrap();
        w.flush().unwrap();
        w.write_all(&line.repeat(2)).unwrap();
        w.flush().unwrap();
        w.write_all(line).unwrap();
        w.finish().unwrap();
        for lines in [1, 2] {
            let past = 4 + lines * line.len() as u64;
            assert!(VcfLines::open_contig(q.to_str().unwrap(), Some(past.into()), "22").is_none(), "{lines}");
        }
        assert_eq!((bare("ch\u{fffd}1"), bare("Chr1")), ("ch\u{fffd}1", "1"));
        assert!(VcfLines::open_contig(p, Some((start + 1).into()), "2").is_none(), "inside a line: 22 is not 2");
    }
}
