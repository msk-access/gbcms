//! The allele the reads carry at a row, when it is not the given one.
//!
//! gbcms counts the given allele. When the input is mis-described (a curator's
//! edit, a caller merging events), those counts are honest but low, so the row
//! must say what the reads show instead: `OBSERVED_ALLELE` in `gbcms_diagnostic`.
//! Nothing here changes a count.
//!
//! Each spanning read is rebuilt over the event's core: its change interval
//! (`window::change_interval`, the shift region for pure indels) plus one base on
//! each side. A read must cover the core plus [`FLANK`] bases to be read, so it
//! is anchored. The flank itself is not compared, so a germline SNP beside the
//! event is not an allele of this row. Reads with a base below min BQ anywhere in
//! the stretch compared (the core widened over the read's own indels, and the
//! anchor base before it) are skipped: the classifiers let such a base (or an N)
//! match any allele, but an allele is named here only from bases read with
//! confidence. Identical core sequences are counted; the most frequent one that
//! is neither REF, the given ALT, nor a co-annotated sibling's ALT (already an
//! input row) is named when enough reads carry it exactly.

use std::collections::HashMap;

use rust_htslib::bam::record::{Cigar, Record};

use super::variant_checks::reconstruct_span;
use super::utils::ref_end;
use crate::shared::bam_utils::{cigar_of, Reads};
use super::window;
use crate::types::Variant;

/// Reference bases a read must cover beyond the core on each side.
const FLANK: i64 = 5;
/// Exact carriers needed before an allele is named.
const MIN_CARRIERS: u32 = 3;
/// Share of the scanned (spanning) reads the observed allele must reach.
const MIN_FRACTION: f64 = 0.05;

/// A named allele: 0-based POS, trimmed VCF-style REF/ALT, and read counts.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct ObservedAllele {
    pub pos: i64,
    pub ref_allele: String,
    pub alt_allele: String,
    pub carriers: u32,
    pub given_carriers: u32,
}

/// An allele in canonical form: 0-based POS, REF, ALT (left-aligned, minimal).
type Allele = (i64, Vec<u8>, Vec<u8>);

/// A genome interval every read [`observed_allele`] reads meets, for the core
/// `[core_lo, core_hi)` (`core_lo <= core_hi`): such a read covers the core and [`FLANK`]
/// bases each side (`pos <= core_lo - FLANK`, `ref_end >= core_hi + FLANK`).
fn scan_interval(core_lo: i64, core_hi: i64) -> (i64, i64) {
    (core_lo - FLANK, core_hi + FLANK)
}

/// The core [`observed_allele`] rebuilds each spanning read over: the variant's change
/// interval (`window::change_interval`) with one base each side, and at least its REF span.
/// A function of the row alone.
fn core(variant: &Variant) -> (i64, i64) {
    let (c_lo, c_hi) = window::change_interval(variant);
    ((c_lo - 1).min(variant.pos), (c_hi + 1).max(variant.pos + variant.ref_allele.len() as i64))
}

/// The genome interval [`observed_allele`] reads of a bin's cache for `variant`: the
/// [`scan_interval`] of its [`core`], from the row alone, so a bin's fetch can hold it
/// before any read is read.
pub(crate) fn scan_reach(variant: &Variant) -> (i64, i64) {
    let (core_lo, core_hi) = core(variant);
    scan_interval(core_lo, core_hi)
}

/// Whether a read at `pos` ending (exclusive) at `read_end` covers the core
/// `[core_lo, core_hi)` and [`FLANK`] bases each side, as [`observed_allele`] reads it.
fn covers_core(pos: i64, read_end: i64, core_lo: i64, core_hi: i64) -> bool {
    pos <= core_lo - FLANK && read_end >= core_hi + FLANK
}

/// The most frequent allele the reads carry at the event that is neither REF,
/// the given allele, nor a co-annotated sibling's, if at least [`MIN_CARRIERS`]
/// reads carry it exactly, more than carry the given allele, and at least
/// [`MIN_FRACTION`] of the scanned reads. None without prep's `event_ref`.
/// `counted` says which reads the row's counts read (strand and mapping rules),
/// so n/m are taken over the same reads as `alt_count` and `ref_count`.
pub(crate) fn observed_allele<R: Reads + ?Sized>(
    read_cache: &R,
    variant: &Variant,
    siblings: &[Variant],
    counted: &dyn Fn(&Record) -> bool,
    min_baseq: u8,
) -> Option<ObservedAllele> {
    let (ev_start, ev_seq) = variant.event_ref.as_ref()?;
    let ev_start = *ev_start;
    let refseq: Vec<u8> = ev_seq.bytes().map(|b| b.to_ascii_uppercase()).collect();
    let ev_end = ev_start + refseq.len() as i64;
    let base = |g: i64| -> Option<u8> { (g >= ev_start && g < ev_end).then(|| refseq[(g - ev_start) as usize]) };

    let (core_lo, core_hi) = core(variant);
    if core_lo - FLANK - 1 < ev_start || core_hi + FLANK > ev_end {
        return None;
    }

    let given = canonical(variant.pos, upper(&variant.ref_allele), upper(&variant.alt_allele), &base)?;
    let known = known_alleles(siblings, &base);

    let mut seen: HashMap<Allele, u32> = HashMap::new();
    let mut scanned: u32 = 0;
    // the run of the cache that can hold a read covering the core and FLANK bases each side
    // (the interval a bin's fetch holds for the row)
    let (scan_lo, scan_hi) = scan_reach(variant);
    for record in read_cache.meeting(scan_lo, scan_hi) {
        if !counted(record) {
            continue;
        }
        let read_end = ref_end(record);
        if !covers_core(record.pos(), read_end, core_lo, core_hi) {
            continue;
        }
        // Widen the comparison over any indel of the read that could sit on the
        // core: its shift region (every equivalent placement) touches it. A longer
        // event is then read whole, and one indel aligned at different places in a
        // repeat is read the same way.
        let (mut lo, mut hi) = (core_lo, core_hi);
        let (mut ref_pos, mut read_pos) = (record.pos(), 0usize);
        let seq = record.seq();
        for op in cigar_of(record).iter() {
            match op {
                Cigar::Del(len) => {
                    let d_end = ref_pos + *len as i64;
                    let anchor = base(ref_pos - 1);
                    let deleted: Option<Vec<u8>> = (ref_pos..d_end).map(&base).collect();
                    if let (Some(anc), Some(del)) = (anchor, deleted) {
                        let mut r = vec![anc];
                        r.extend(del);
                        let (r0, r1) = window::shift_region_over(
                            ref_pos - 1,
                            &String::from_utf8_lossy(&r),
                            &String::from_utf8_lossy(&[anc]),
                            base,
                        );
                        if r0 <= hi && r1 >= lo {
                            lo = lo.min(r0);
                            hi = hi.max(r1);
                        }
                    }
                    ref_pos = d_end;
                }
                Cigar::Ins(len) => {
                    let ins: Vec<u8> = (read_pos..read_pos + *len as usize)
                        .map(|i| seq[i].to_ascii_uppercase())
                        .collect();
                    if let Some(anc) = base(ref_pos - 1) {
                        let mut a = vec![anc];
                        a.extend(ins);
                        let (r0, r1) = window::shift_region_over(
                            ref_pos - 1,
                            &String::from_utf8_lossy(&[anc]),
                            &String::from_utf8_lossy(&a),
                            base,
                        );
                        if r0 <= hi && r1 >= lo {
                            lo = lo.min(r0);
                            hi = hi.max(r1);
                        }
                    }
                    read_pos += *len as usize;
                }
                Cigar::Match(len) | Cigar::Equal(len) | Cigar::Diff(len) => {
                    ref_pos += *len as i64;
                    read_pos += *len as usize;
                }
                Cigar::RefSkip(len) => ref_pos += *len as i64,
                Cigar::SoftClip(len) => read_pos += *len as usize,
                _ => {}
            }
        }
        // One reference base before the stretch anchors the allele (VCF form).
        let lo = lo - 1;
        if lo < ev_start || hi > ev_end || record.pos() > lo || read_end < hi {
            continue;
        }
        let recon = reconstruct_span(record, record.qual(), lo, hi);
        if recon.splice_skip || recon.quals.iter().any(|&q| q < min_baseq) {
            continue;
        }
        scanned += 1;
        let ref_part: Vec<u8> = refseq[(lo - ev_start) as usize..(hi - ev_start) as usize].to_vec();
        let read_part: Vec<u8> = recon.seq.iter().map(u8::to_ascii_uppercase).collect();
        if let Some(allele) = canonical(lo, ref_part, read_part, &base) {
            *seen.entry(allele).or_insert(0) += 1;
        }
    }

    let given_n = seen.get(&given).copied().unwrap_or(0);
    // Most carriers first; ties broken by allele so the choice is stable.
    let (best, &n) = seen
        .iter()
        .filter(|(a, _)| **a != given && !known.contains(*a))
        .max_by(|a, b| a.1.cmp(b.1).then_with(|| b.0.cmp(a.0)))?;
    if !named(n, given_n, scanned) {
        return None;
    }
    Some(ObservedAllele {
        pos: best.0,
        ref_allele: String::from_utf8_lossy(&best.1).into_owned(),
        alt_allele: String::from_utf8_lossy(&best.2).into_owned(),
        carriers: n,
        given_carriers: given_n,
    })
}

/// The larger allele the exact-carrier guard found the ALT reads carry (the given
/// allele with a neighbouring change), named under the rule an allele the scan
/// finds is: enough exact carriers (`n`), more than carry the given allele, a
/// share of the `scanned` reads, and not a co-annotated sibling's ALT (already an
/// input row). None without prep's `event_ref`.
pub(crate) fn larger_allele(
    larger: &ObservedAllele,
    scanned: u32,
    variant: &Variant,
    siblings: &[Variant],
) -> Option<ObservedAllele> {
    let (ev_start, ev_seq) = variant.event_ref.as_ref()?;
    let refseq = upper(ev_seq);
    let base = |g: i64| usize::try_from(g - ev_start).ok().and_then(|o| refseq.get(o).copied());
    let allele: Allele = (larger.pos, upper(&larger.ref_allele), upper(&larger.alt_allele));
    let fits = named(larger.carriers, larger.given_carriers, scanned) && !known_alleles(siblings, &base).contains(&allele);
    fits.then(|| larger.clone())
}

/// Whether an allele `n` reads carry exactly is named, against `given_n` reads
/// carrying the given allele, out of `scanned` reads read.
fn named(n: u32, given_n: u32, scanned: u32) -> bool {
    n >= MIN_CARRIERS && n > given_n && n as f64 >= MIN_FRACTION * scanned as f64
}

/// The co-annotated siblings' alleles in canonical form.
fn known_alleles(siblings: &[Variant], base: &dyn Fn(i64) -> Option<u8>) -> Vec<Allele> {
    siblings
        .iter()
        .filter_map(|s| canonical(s.pos, upper(&s.ref_allele), upper(&s.alt_allele), base))
        .collect()
}

fn upper(s: &str) -> Vec<u8> {
    s.bytes().map(|b| b.to_ascii_uppercase()).collect()
}

/// Canonical (left-aligned, minimal VCF) form of `REF>ALT` at 0-based `pos`,
/// or None when the alleles are equal (no change) or left-alignment runs off
/// the known reference. The standard algorithm: while the last bases agree,
/// drop them; when an allele empties, extend both one reference base left;
/// then drop shared leading bases, keeping one.
pub(crate) fn canonical(pos: i64, r: Vec<u8>, a: Vec<u8>, base: &dyn Fn(i64) -> Option<u8>) -> Option<Allele> {
    if r == a {
        return None;
    }
    let (mut pos, mut r, mut a) = (pos, r, a);
    loop {
        if !r.is_empty() && !a.is_empty() && r.last() == a.last() {
            r.pop();
            a.pop();
        } else if r.is_empty() || a.is_empty() {
            let b = base(pos - 1)?;
            r.insert(0, b);
            a.insert(0, b);
            pos -= 1;
        } else {
            break;
        }
    }
    while r.len() > 1 && a.len() > 1 && r[0] == a[0] {
        r.remove(0);
        a.remove(0);
        pos += 1;
    }
    Some((pos, r, a))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn at(seq: &'static [u8], start: i64) -> impl Fn(i64) -> Option<u8> {
        move |g| (g >= start && ((g - start) as usize) < seq.len()).then(|| seq[(g - start) as usize])
    }

    #[test]
    fn a_substitution_is_trimmed_to_its_base() {
        let b = at(b"ACAGT", 10);
        assert_eq!(canonical(10, b"ACA".to_vec(), b"AGA".to_vec(), &b), Some((11, b"C".to_vec(), b"G".to_vec())));
    }

    #[test]
    fn a_homopolymer_deletion_left_aligns_to_the_run_start() {
        // G CCCCCC T: deleting the last C is the same allele as deleting the first.
        let b = at(b"AGCCCCCCTA", 0);
        assert_eq!(canonical(6, b"CC".to_vec(), b"C".to_vec(), &b), Some((1, b"GC".to_vec(), b"G".to_vec())));
    }

    #[test]
    fn a_delins_keeps_its_own_bases() {
        // G CCCCCC T -> G CCCCT T: CC>T at the run's end.
        let b = at(b"AGCCCCCCTA", 0);
        assert_eq!(
            canonical(1, b"GCCCCCCT".to_vec(), b"GCCCCTT".to_vec(), &b),
            Some((6, b"CC".to_vec(), b"T".to_vec()))
        );
    }

    #[test]
    fn equal_alleles_are_no_change() {
        let b = at(b"ACGT", 0);
        assert_eq!(canonical(0, b"ACG".to_vec(), b"ACG".to_vec(), &b), None);
    }

    use crate::shared::bam_utils::oracle::{admitted, allele_reads, cluster, reference, Lcg};
    use crate::shared::bam_utils::ReadCache;

    #[test]
    fn the_scan_admits_in_its_run_what_it_admits_in_the_whole_cache() {
        // The scan's test (copied from it): a read covering the core and FLANK bases each
        // side. On random clusters of clipped reads in both orders, what it admits from its
        // run is what it admits from the whole cache, index for index, and nothing outside.
        let mut rng = Lcg::new(0x5eed_0301);
        let mut admitted_total = 0;
        for trial in 0..300 {
            let n = rng.below(150) as usize;
            let cache = ReadCache::new(cluster(&mut rng, n, 4_000, trial % 2 == 1));
            for _ in 0..10 {
                let core_lo = rng.below(4_200) as i64 - 100;
                let core_hi = core_lo + rng.below(40) as i64;
                let spans = |record: &Record| covers_core(record.pos(), ref_end(record), core_lo, core_hi);
                let (in_run, whole, outside) = admitted(&cache, scan_interval(core_lo, core_hi), &spans);
                assert_eq!((in_run, outside.len()), (whole.clone(), 0), "core [{core_lo}, {core_hi})");
                admitted_total += whole.len();
            }
        }
        assert!(admitted_total > 1_000, "{admitted_total}");
    }

    #[test]
    fn the_observed_allele_from_its_run_is_the_one_from_the_whole_cache() {
        // Rows of every kind with reads of the given allele and of another one at the same
        // place (so an allele is named), in file order and shuffled: the allele named from
        // the run is the one named from the whole cache, with its counts.
        let mut rng = Lcg::new(0x5eed_0302);
        let mut named = 0;
        for trial in 0..400 {
            let ctx = reference(&mut rng, 600);
            let r = ctx[300..301 + rng.below(6) as usize].to_vec();
            let pick = |rng: &mut Lcg| -> Vec<u8> {
                let mut a: Vec<u8> = vec![r[0]];
                a.extend((0..rng.below(8)).map(|_| b"ACGT"[rng.below(4) as usize]));
                if a == r { [&r[..], b"T"].concat() } else { a }
            };
            let (a, other) = (pick(&mut rng), pick(&mut rng));
            let text = String::from_utf8(ctx.clone()).unwrap();
            let v = Variant::new(
                "1".into(), 300, String::from_utf8(r.clone()).unwrap(), String::from_utf8(a.clone()).unwrap(), "COMPLEX".into(),
                None, 0, 0, None, None, Some((0, text)), None,
            );
            let (n, k) = (20 + rng.below(80) as usize, 20 + rng.below(120) as usize);
            let mut reads = allele_reads(&mut rng, &ctx, 300, &r, &a, n);
            if other != a {
                reads.extend(allele_reads(&mut rng, &ctx, 300, &r, &other, k));
            }
            if trial % 2 == 1 {
                for i in (1..reads.len()).rev() {
                    reads.swap(i, rng.below(i as u64 + 1) as usize);
                }
            }
            let cache = ReadCache::new(reads.clone());
            let counted = |r: &Record| r.mapq() > 0;
            let whole = observed_allele(&reads, &v, &[], &counted, 20);
            assert_eq!(observed_allele(&cache, &v, &[], &counted, 20), whole, "{v:?}");
            named += usize::from(whole.is_some());
        }
        assert!(named > 40, "{named} alleles named");
    }

    #[test]
    fn a_record_the_cache_cannot_decode_stops_the_scan_where_the_whole_walk_stops() {
        // The rows above with some CIGARs holding an op code past 8: over the cache the scan
        // names the same allele where the whole walk names one, and stops with the same
        // message at the same record where it stops.
        use crate::shared::bam_utils::oracle::{agree, both_walks, unknown_op};
        let mut rng = Lcg::new(0x5eed_0303);
        let (mut stopped, mut finished) = (0, 0);
        for trial in 0..400 {
            let ctx = reference(&mut rng, 600);
            let r = ctx[300..301 + rng.below(6) as usize].to_vec();
            let mut a: Vec<u8> = vec![r[0]];
            a.extend((0..rng.below(8)).map(|_| b"ACGT"[rng.below(4) as usize]));
            if a == r {
                a.push(b'T');
            }
            let v = Variant::new(
                "1".into(), 300, String::from_utf8(r.clone()).unwrap(), String::from_utf8(a.clone()).unwrap(), "COMPLEX".into(),
                None, 0, 0, None, None, Some((0, String::from_utf8(ctx.clone()).unwrap())), None,
            );
            let n = 30 + rng.below(150) as usize;
            let mut reads = allele_reads(&mut rng, &ctx, 300, &r, &a, n);
            for rec in reads.iter_mut() {
                if rng.chance(1, 60) {
                    unknown_op(&mut rng, rec);
                }
            }
            if trial % 2 == 1 {
                for i in (1..reads.len()).rev() {
                    reads.swap(i, rng.below(i as u64 + 1) as usize);
                }
            }
            let cache = ReadCache::new(reads.clone());
            if agree(both_walks(&reads, &cache, |reads, counted| observed_allele(reads, &v, &[], counted, 20))) {
                stopped += 1;
            } else {
                finished += 1;
            }
        }
        assert!(stopped > 50 && finished > 50, "{stopped} stopped, {finished} finished");
    }

    #[test]
    fn the_observed_allele_from_a_tight_run_is_the_one_from_the_whole_cache() {
        // Reads of one length tiled in order across the reference, of the given allele and of
        // another at the same place (so an allele is named): a run holds about only the reads
        // meeting the scan's interval, and the allele named from it is the one named from the
        // whole cache, with its counts.
        use crate::shared::bam_utils::oracle::tiled_reads;
        let mut rng = Lcg::new(0x5eed_0304);
        let mut named = 0;
        for _ in 0..200 {
            let ctx = reference(&mut rng, 800);
            let r = ctx[400..401 + rng.below(6) as usize].to_vec();
            let pick = |rng: &mut Lcg| -> Vec<u8> {
                let mut a: Vec<u8> = vec![r[0]];
                a.extend((0..rng.below(8)).map(|_| b"ACGT"[rng.below(4) as usize]));
                if a == r { [&r[..], b"T"].concat() } else { a }
            };
            let (a, other) = (pick(&mut rng), pick(&mut rng));
            let v = Variant::new(
                "1".into(), 400, String::from_utf8(r.clone()).unwrap(), String::from_utf8(a.clone()).unwrap(), "COMPLEX".into(),
                None, 0, 0, None, None, Some((0, String::from_utf8(ctx.clone()).unwrap())), None,
            );
            let (len, step) = (30 + rng.below(90) as usize, 1 + rng.below(3) as usize);
            let mut reads = tiled_reads(&mut rng, &ctx, 400, &r, &a, len, step);
            if other != a {
                reads.extend(tiled_reads(&mut rng, &ctx, 400, &r, &other, len, step));
                reads.sort_by_key(Record::pos);
            }
            let cache = ReadCache::new(reads.clone());
            let w = window::read_window(&v);
            assert!(cache.meeting(w.0, w.1).len() < reads.len(), "a run shorter than the cache");
            let counted = |r: &Record| r.mapq() > 0;
            let whole = observed_allele(&reads, &v, &[], &counted, 20);
            assert_eq!(observed_allele(&cache, &v, &[], &counted, 20), whole, "{v:?}");
            named += usize::from(whole.is_some());
        }
        assert!(named > 30, "{named} alleles named");
    }
}
