//! The sort-order checks on the records that each count reads.
//!
//! gbcms reads each bin through the BAM/CRAM index. htslib's region reader stops at the first
//! record that starts at or past the region's end. If the records of a file are not in
//! coordinate order, the reader then misses the records that come later in the file, and nothing
//! says so. The checks below look at the records that gbcms reads. Where they see records out of
//! order, they stop the sample with an error that names the file. They do not prove that a file
//! is sorted: only a pass over the whole file can do that.
//!
//! - **Check (c), at open** ([`check_order_prefix`]): the first [`ORDER_PREFIX`] records of the
//!   file, in file order, follow htslib's own index rule ([`PrefixRule`]).
//! - **Check (d), on each fetch** ([`read_fetch`]): among the records that one fetch returns, a
//!   start never falls. This includes the records that the caller then drops.
//! - **The wide read**, on each fetch ([`read_fetch`]): the fetch reads on past the region's end.
//!   It hands on each record that starts before the region's end. At the first record that starts
//!   at or past the region's end (where the region's own fetch stops), it reads [`LOOK_AHEAD`] more
//!   records, and check (d) reads them too. So a record moved early in the file, which the
//!   region's own fetch never reaches, can show the disorder. On a sorted file the wide read hands
//!   on the same records, in the same order, as the region's own fetch.
//!
//!   The wide read reaches the first of [`WIDE_STEPS`] bases past the region's end. Where that
//!   read ends with `LOOK_AHEAD` records or fewer past the region's end, before the contig's end,
//!   it reads again as a check only (it hands on nothing): to the next step past the region's end,
//!   and so on, then to the contig's end. A read to the contig's end makes htslib gather the index
//!   entries of the rest of the contig, on each fetch; on a BAM with reads along the whole contig
//!   that costs more time than the records it reads. The records of each step are a subsequence
//!   of the next step's records (the same first file offset, fewer index chunks, an earlier end).
//!   Where the index was written from the file's records in coordinate order (the file itself, or
//!   a sorted copy of it), a step that reads `LOOK_AHEAD + 1` records past the region's end reads
//!   the records that a read to the contig's end reads there.
//!
//! On a coordinate-sorted file no check fires, so the counts do not change. All checks always
//! run; there is no option to turn them off. Only the tests can turn them off
//! (`CHECKS_OFF_FOR_TESTS`), to compare the counts with and without them.

use anyhow::{Context, Result};
use rust_htslib::bam::{self, Read, Record};
use std::collections::HashSet;

/// How many of the first records of a file check (c) reads at open.
pub(crate) const ORDER_PREFIX: usize = 10_000;

/// How many more records the wide read reads after the first record that starts at or past a
/// region's end.
pub(crate) const LOOK_AHEAD: usize = 64;

/// How many bases past a region's end the wide read reaches: its first read, then each next read
/// where the one before holds too few records past the region's end. A last read reaches the
/// contig's end. No steps: the first read reaches the contig's end.
///
/// One step of 16 Mb. A smaller first step costs more on deep panels with few reads between the
/// targets: there the next read goes over all of the bin's records again. A larger first step
/// makes htslib gather more of the index on each fetch.
pub(crate) const WIDE_STEPS: &[i64] = &[1 << 24];

#[cfg(test)]
thread_local! {
    /// Tests only: other steps for the wide read on this thread.
    static STEPS_FOR_TESTS: std::cell::Cell<Option<&'static [i64]>> = const { std::cell::Cell::new(None) };
    /// Tests only: how many reads the wide read made on this thread.
    pub(crate) static WIDE_READS_FOR_TESTS: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

/// The wide read's steps.
#[cfg(not(test))]
fn wide_steps() -> &'static [i64] {
    WIDE_STEPS
}

/// The wide read's steps: [`WIDE_STEPS`], or a test's own.
#[cfg(test)]
fn wide_steps() -> &'static [i64] {
    STEPS_FOR_TESTS.with(std::cell::Cell::get).unwrap_or(WIDE_STEPS)
}

/// Tests only: runs `f` with the wide read's steps at `steps` on this thread.
#[cfg(test)]
pub(crate) fn with_steps_for_tests<T>(steps: &'static [i64], f: impl FnOnce() -> T) -> T {
    let before = STEPS_FOR_TESTS.with(|s| s.replace(Some(steps)));
    let out = f();
    STEPS_FOR_TESTS.with(|s| s.set(before));
    out
}

/// Tests only: a part of a file name that tells a test's own steps apart (empty at
/// [`WIDE_STEPS`]), so that a test run at two steps writes two sets of files.
#[cfg(test)]
pub(crate) fn steps_tag_for_tests() -> String {
    STEPS_FOR_TESTS.with(std::cell::Cell::get).map(|s| s.iter().map(|w| format!("-{w}")).collect::<String>()).map(|s| format!("-steps{s}")).unwrap_or_default()
}

#[cfg(test)]
thread_local! {
    /// Tests only: when true, the fetches on this thread run without check (d) and without the
    /// wide read, as before the checks.
    pub(crate) static CHECKS_OFF_FOR_TESTS: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// Whether the fetches on this thread run the checks: always.
#[cfg(not(test))]
fn checks_on() -> bool {
    true
}

/// Whether the fetches on this thread run the checks: always, except in a test that turned them
/// off.
#[cfg(test)]
fn checks_on() -> bool {
    !CHECKS_OFF_FOR_TESTS.with(std::cell::Cell::get)
}

/// Records of a file out of coordinate order, as a check saw them. The positions are 0-based in
/// the value and 1-based in the message.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) enum OutOfOrder {
    /// On `contig`, a record that starts at `after` follows a record that starts at `before`:
    /// among the records that the fetch of `region` returned, or (`None`) among the first records
    /// of the file.
    Falls { contig: String, before: i64, after: i64, region: Option<(i64, i64)> },
    /// A record on `contig` that starts at `at` follows a record on `other` that starts at
    /// `other_at`, after the records of `contig` had ended: the records of `contig` are not in
    /// one block.
    Split { contig: String, at: i64, other: String, other_at: i64 },
    /// A record on `contig` that starts at `at` (record `record` of the file, 0-based) follows
    /// unplaced records. Unplaced records must come last.
    AfterUnplaced { contig: String, at: i64, record: usize },
}

impl std::fmt::Display for OutOfOrder {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Falls { contig, before, after, region: Some((lo, hi)) } => write!(
                f,
                "records out of coordinate order on {contig}: a record starting at {} follows one starting at {} \
                 among the records read for {contig}:{}-{hi}",
                after + 1,
                before + 1,
                lo + 1,
            )?,
            Self::Falls { contig, before, after, region: None } => write!(
                f,
                "records out of coordinate order on {contig}: a record starting at {} follows one starting at {} \
                 within the file's first {ORDER_PREFIX} records",
                after + 1,
                before + 1,
            )?,
            Self::Split { contig, at, other, other_at } => write!(
                f,
                "records out of coordinate order on {contig}: its records are not in one block (a record on \
                 {contig} starting at {} follows one on {other} starting at {}, after {contig}'s records had ended)",
                at + 1,
                other_at + 1,
            )?,
            Self::AfterUnplaced { contig, at, record } => write!(
                f,
                "records out of coordinate order on {contig}: a record starting at {} (record {} of the file) \
                 follows unplaced records, which must come last",
                at + 1,
                record + 1,
            )?,
        }
        write!(
            f,
            ". gbcms reads a coordinate-sorted BAM/CRAM through its index, and this file's records do not follow \
             that order (records written out of order, or an index made from another file): sort it (samtools sort) \
             and index it again (samtools index)"
        )
    }
}

impl std::error::Error for OutOfOrder {}

/// htslib's index rule over records in file order (`hts_idx_push` in htslib 1.19.1, the htslib
/// that the engine links): the records of each contig are in one block; within a contig a start
/// never falls (equal starts are correct); records with no contig (unplaced) come last. As in
/// htslib, a placed record's start is compared as it is, and then kept as 0 if it is below 0. So a
/// start below 0 after a start of 0 breaks the rule, and a start of 0 after a start below 0 does
/// not. Give it one record at a time.
#[derive(Debug)]
pub(crate) struct PrefixRule {
    last_tid: i32,
    last_beg: i64,
    seen: HashSet<i32>,
    unplaced: bool,
    records: usize,
}

/// Where [`PrefixRule`] breaks, by contig number. [`OutOfOrder`] gives the contig names.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Broken {
    Falls { tid: i32, before: i64, after: i64 },
    Split { tid: i32, at: i64, other: i32, other_at: i64 },
    AfterUnplaced { tid: i32, at: i64, record: usize },
}

impl Default for PrefixRule {
    fn default() -> Self {
        // As htslib: no contig yet (`last_tid` -1) and no unplaced record.
        Self { last_tid: -1, last_beg: i64::MIN, seen: HashSet::new(), unplaced: false, records: 0 }
    }
}

impl PrefixRule {
    /// The next record in file order, on contig `tid` (below 0: unplaced), at `pos`.
    pub(crate) fn push(&mut self, tid: i32, pos: i64) -> Result<(), Broken> {
        let record = self.records;
        self.records += 1;
        // htslib compares a placed record's start as it is, then keeps it moved from below 0 to 0.
        let beg = if tid >= 0 { pos.max(0) } else { pos };
        if tid != self.last_tid {
            if tid >= 0 && self.unplaced {
                return Err(Broken::AfterUnplaced { tid, at: beg, record });
            }
            if tid >= 0 && !self.seen.insert(tid) {
                return Err(Broken::Split { tid, at: beg, other: self.last_tid, other_at: self.last_beg });
            }
            self.last_tid = tid;
        } else if tid >= 0 && self.last_beg > pos {
            return Err(Broken::Falls { tid, before: self.last_beg, after: pos });
        }
        self.unplaced |= tid < 0;
        self.last_beg = beg;
        Ok(())
    }
}

/// The name of contig `tid` in `header`.
fn contig_name(header: &bam::HeaderView, tid: i32) -> String {
    u32::try_from(tid)
        .ok()
        .filter(|&t| t < header.target_count())
        .map_or_else(|| format!("contig #{tid}"), |t| String::from_utf8_lossy(header.tid2name(t)).into_owned())
}

impl Broken {
    fn named(self, header: &bam::HeaderView) -> OutOfOrder {
        match self {
            Self::Falls { tid, before, after } => {
                OutOfOrder::Falls { contig: contig_name(header, tid), before, after, region: None }
            }
            Self::Split { tid, at, other, other_at } => OutOfOrder::Split {
                contig: contig_name(header, tid),
                at,
                other: contig_name(header, other),
                other_at,
            },
            Self::AfterUnplaced { tid, at, record } => {
                OutOfOrder::AfterUnplaced { contig: contig_name(header, tid), at, record }
            }
        }
    }
}

/// Check (c), at open: the first [`ORDER_PREFIX`] records of the file at `path`, read in file
/// order, follow [`PrefixRule`].
///
/// The check stops and passes at the end of the file, after [`ORDER_PREFIX`] records, or at the
/// first record that it cannot read. It gives only the order error. A read error stays with the
/// read path that meets it today, so every error stays as it was (a damaged block that no bin
/// fetches still gives no error). A file that the check cannot open also passes (the count's own
/// open gives that error). For a CRAM, only the contig, the position and the flags of each record
/// are decoded, so no reference is loaded.
pub(crate) fn check_order_prefix(path: &str, reference: Option<&str>) -> Result<(), OutOfOrder> {
    let Ok(mut reader) = bam::Reader::from_path(path) else {
        return Ok(());
    };
    // For a BAM this does nothing; for a CRAM, only these fields are decoded.
    let fields = rust_htslib::htslib::sam_fields_SAM_RNAME
        | rust_htslib::htslib::sam_fields_SAM_POS
        | rust_htslib::htslib::sam_fields_SAM_FLAG;
    let _ = reader.set_cram_options(rust_htslib::htslib::hts_fmt_option_CRAM_OPT_REQUIRED_FIELDS, fields);
    if let Some(r) = reference {
        if reader.set_reference(r).is_err() {
            return Ok(());
        }
    }
    let mut rule = PrefixRule::default();
    let mut record = Record::new();
    for _ in 0..ORDER_PREFIX {
        match reader.read(&mut record) {
            Some(Ok(())) => {
                if let Err(broken) = rule.push(record.tid(), record.pos()) {
                    return Err(broken.named(reader.header()));
                }
            }
            // The end of the file, or a record that the check cannot read: it stops and passes.
            None | Some(Err(_)) => break,
        }
    }
    Ok(())
}

thread_local! {
    /// The file that the counts on this thread read, and its CRAM reference. [`read_fetch`] uses
    /// it to open the file again after the wide read met a record that it could not read. htslib
    /// keeps a read error on the reader (`bgzf_read_block` returns at once while `errcode` is set),
    /// so each later fetch with that reader would fail, also where the region's own fetches never
    /// read the damage.
    static REOPEN: std::cell::RefCell<Option<(String, Option<String>)>> = const { std::cell::RefCell::new(None) };
}

/// Records the file (and the CRAM reference) that the reader on this thread reads. After a read
/// error that only the wide read met, [`read_fetch`] opens this file again.
pub(crate) fn reads_on_this_thread(path: &str, reference: Option<&str>) {
    REOPEN.with(|r| *r.borrow_mut() = Some((path.to_string(), reference.map(str::to_string))));
}

/// Replaces `bam` with the file opened again ([`reads_on_this_thread`]). This clears the read
/// error that htslib keeps. Where this thread recorded no file, `bam` stays as it is.
fn reopen(bam: &mut bam::IndexedReader) -> Result<()> {
    let Some((path, reference)) = REOPEN.with(|r| r.borrow().clone()) else {
        return Ok(());
    };
    let mut fresh =
        bam::IndexedReader::from_path(&path).map_err(|e| anyhow::anyhow!("Failed to open BAM/CRAM: {}", e))?;
    if let Some(r) = reference {
        fresh.set_reference(r).map_err(|e| anyhow::anyhow!("Failed to set CRAM reference: {}", e))?;
    }
    *bam = fresh;
    Ok(())
}

/// Reads one fetch of `[lo, hi)` on contig `tid` (rust-htslib's `fetch`, htslib's region
/// reader). It gives `each` every record that htslib's overlap rule gives for `[lo, hi)`, in file
/// order.
///
/// Check (d) reads every record that the fetch returns, before `each` gets it. Where the region
/// does not reach the contig's end, the fetch is the wide read ([`read_wide`]). Where (d) sees a
/// start that falls, the result is the order error ([`OutOfOrder::Falls`]), and `each` gets no
/// more records.
///
/// On a coordinate-sorted file, `each` gets the same records in the same order as from the
/// region's own fetch, and no check fires. The reason: htslib reads the chunks of a fetch forward
/// in file order and returns the records of one contig, and such a file holds the records of each
/// contig in one block with starts that never fall.
///
/// The errors stay as they were. A read error that the region's own fetch meets is given as that
/// fetch gives it (`count_bin_shared: error reading BAM record`). The wide read gives no error
/// that the region's own fetch does not meet: where it meets a record that it cannot read, the
/// file is opened again ([`reads_on_this_thread`]). One limit: where that open fails (the file
/// was moved, or no file descriptor is free), the fetch gives the open's error, and the run stops
/// where the region's own fetch would have read on. It needs a damaged file and a failed open at
/// once, and it changes no count. If that record comes before the region's
/// end, the region's own fetch then reads on after the records already given to `each`. That
/// skip count holds where the records are in order. On a file that is both out of order and
/// damaged, before a check sees the disorder, it can skip or repeat records; such a file's counts
/// are wrong without the checks too. A read error in the look-ahead leaves htslib's own lines on
/// stderr, and the count goes on.
///
/// On a file out of order that no check stops, `each` gets the region's own records and can get
/// more: those of the wide read's first step. A record that a stale index puts past the first
/// step's end is not given, where a read to the contig's end could give it.
///
/// The wide read's further steps ([`check_further`]) hand on nothing. A record that one of them
/// cannot read opens the file again and ends the check; a further fetch that cannot be made ends
/// the check. Neither gives an error, save the failed open above.
pub(crate) fn read_fetch(bam: &mut bam::IndexedReader, tid: u32, (lo, hi): (i64, i64), each: &mut dyn FnMut(Record)) -> Result<()> {
    if !checks_on() {
        return read_own(bam, tid, (lo, hi), false, 0, each);
    }
    let contig_end = bam.header().target_len(tid).and_then(|l| i64::try_from(l).ok()).unwrap_or(hi);
    if contig_end <= hi {
        return read_own(bam, tid, (lo, hi), true, 0, each);
    }
    let (first, further) = wide_steps().split_first().map_or((i64::MAX, &[][..]), |(w, rest)| (*w, rest));
    let end = hi.saturating_add(first).min(contig_end);
    match read_wide(bam, tid, (lo, hi), end, Some(each))? {
        Wide::Read(past) if past <= LOOK_AHEAD && end < contig_end => check_further(bam, tid, (lo, hi), further, contig_end),
        Wide::Read(_) => Ok(()),
        Wide::UnreadablePast => reopen(bam),
        Wide::UnreadableWithin(handed) => {
            reopen(bam)?;
            read_own(bam, tid, (lo, hi), true, handed, each)
        }
        Wide::NoFetch => read_own(bam, tid, (lo, hi), true, 0, each),
    }
}

/// The wide read's further steps, as a check only: for each step in `steps`, then for the
/// contig's end, a read of `[lo, end)` that hands on nothing, until a read holds more than
/// [`LOOK_AHEAD`] records past `hi` or reaches the contig's end. A record that a step cannot read
/// opens the file again and ends the check; a fetch that a step cannot make ends the check.
fn check_further(bam: &mut bam::IndexedReader, tid: u32, (lo, hi): (i64, i64), steps: &[i64], contig_end: i64) -> Result<()> {
    let ends = steps.iter().map(|w| hi.saturating_add(*w).min(contig_end)).chain(std::iter::once(contig_end));
    for end in ends {
        match read_wide(bam, tid, (lo, hi), end, None)? {
            Wide::Read(past) if past <= LOOK_AHEAD && end < contig_end => {}
            Wide::Read(_) | Wide::NoFetch => return Ok(()),
            Wide::UnreadablePast | Wide::UnreadableWithin(_) => return reopen(bam),
        }
    }
    Ok(())
}

/// How a wide read ended, where it gave no order error.
enum Wide {
    /// It read to its own stop, with this many records at or past the region's end (more than
    /// [`LOOK_AHEAD`] where it stopped after the look-ahead).
    Read(usize),
    /// It could not read a record past the region's end, where the region's own fetch never
    /// reads. The look-ahead ends there.
    UnreadablePast,
    /// It could not read a record before it passed the region's end, after it gave `each` this
    /// many records. The region's own fetch decides whether that error stands.
    UnreadableWithin(usize),
    /// The wide fetch could not be made.
    NoFetch,
}

/// The start that check (d) compares: as in htslib's index rule, a start below 0 counts as 0.
fn order_start(record: &Record) -> i64 {
    record.pos().max(0)
}

/// The region's own fetch, with check (d) where `checked`. It does not give `each` the first
/// `skip` records that the fetch returns (a wide read gave them already).
fn read_own(bam: &mut bam::IndexedReader, tid: u32, (lo, hi): (i64, i64), checked: bool, skip: usize, each: &mut dyn FnMut(Record)) -> Result<()> {
    bam.fetch((tid, lo, hi)).context("count_bin_shared: failed to fetch bin region")?;
    let (mut last, mut returned) = (i64::MIN, 0usize);
    for result in bam.records() {
        let record = result.context("count_bin_shared: error reading BAM record")?;
        if checked {
            let start = order_start(&record);
            if start < last {
                let contig = contig_name(bam.header(), tid as i32);
                return Err(OutOfOrder::Falls { contig, before: last, after: start, region: Some((lo, hi)) }.into());
            }
            last = start;
        }
        returned += 1;
        if returned > skip {
            each(record);
        }
    }
    Ok(())
}

/// One read of the wide read: it fetches `[lo, end)` and gives `each` each record that starts
/// before `hi` (a check gives no `each`). At the first record that starts at or past `hi` (where
/// the region's own fetch stops), it reads [`LOOK_AHEAD`] more records. Check (d) reads every
/// record that it reads.
///
/// Each record is read into a new record (as `bam.records()` reads one) where it is given on;
/// one it does not give on (past `hi`, or in a check) is read into the record before it, of
/// which only the start is read. A record given on comes before any record past `hi`: a start
/// after that one that falls back below `hi` is an order error.
fn read_wide(bam: &mut bam::IndexedReader, tid: u32, (lo, hi): (i64, i64), end: i64, mut each: Option<&mut dyn FnMut(Record)>) -> Result<Wide> {
    #[cfg(test)]
    WIDE_READS_FOR_TESTS.with(|n| n.set(n.get() + 1));
    if bam.fetch((tid, lo, end)).is_err() {
        return Ok(Wide::NoFetch);
    }
    let (mut last, mut handed, mut past) = (i64::MIN, 0usize, 0usize);
    let mut record = Record::new();
    loop {
        match bam.read(&mut record) {
            None => break,
            Some(Ok(())) => {}
            Some(Err(_)) => return Ok(if past == 0 { Wide::UnreadableWithin(handed) } else { Wide::UnreadablePast }),
        }
        let start = order_start(&record);
        if start < last {
            let contig = contig_name(bam.header(), tid as i32);
            return Err(OutOfOrder::Falls { contig, before: last, after: start, region: Some((lo, hi)) }.into());
        }
        last = start;
        if record.pos() >= hi {
            past += 1;
            if past > LOOK_AHEAD {
                break;
            }
        } else {
            handed += 1;
            if let Some(each) = each.as_deref_mut() {
                each(std::mem::replace(&mut record, Record::new()));
            }
        }
    }
    Ok(Wide::Read(past))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_prefix_rule_is_htslibs_index_rule() {
        let run = |records: &[(i32, i64)]| -> Result<(), Broken> {
            let mut rule = PrefixRule::default();
            records.iter().try_for_each(|&(tid, pos)| rule.push(tid, pos))
        };
        // contig blocks in any contig order, equal starts, unplaced records last, a start below 0
        assert_eq!(run(&[(0, -1), (0, 0), (0, 5), (0, 5), (2, 0), (2, 9), (1, 3), (-1, -1), (-1, 7), (-1, -1)]), Ok(()));
        assert_eq!(run(&[(-1, -1), (-1, 3)]), Ok(()), "unplaced records only");
        assert_eq!(run(&[]), Ok(()));
        // a start falls within a contig
        assert_eq!(run(&[(0, 5), (0, 9), (0, 8)]), Err(Broken::Falls { tid: 0, before: 9, after: 8 }));
        assert_eq!(run(&[(0, 5), (0, -1), (1, 0)]), Err(Broken::Falls { tid: 0, before: 5, after: -1 }));
        // as htslib: a start is compared as it is, then kept as 0 if below 0
        assert_eq!(run(&[(0, 0), (0, -1)]), Err(Broken::Falls { tid: 0, before: 0, after: -1 }), "-1 after 0");
        assert_eq!(run(&[(0, -1), (0, 0)]), Ok(()), "0 after -1, kept as 0");
        assert_eq!(run(&[(0, -1), (0, -1)]), Err(Broken::Falls { tid: 0, before: 0, after: -1 }), "-1 after -1, kept as 0");
        // the records of a contig in two blocks
        assert_eq!(run(&[(0, 5), (1, 2), (0, 9)]), Err(Broken::Split { tid: 0, at: 9, other: 1, other_at: 2 }));
        // a placed record after an unplaced one, on a new contig or on the same one
        assert_eq!(run(&[(0, 5), (-1, -1), (1, 2)]), Err(Broken::AfterUnplaced { tid: 1, at: 2, record: 2 }));
        assert_eq!(run(&[(-1, -1), (0, 2)]), Err(Broken::AfterUnplaced { tid: 0, at: 2, record: 1 }));
        assert_eq!(run(&[(0, 5), (-1, -1), (0, 7)]), Err(Broken::AfterUnplaced { tid: 0, at: 7, record: 2 }));
    }

    #[test]
    fn the_order_error_names_the_contig_two_positions_and_the_cure() {
        let cure = "sort it (samtools sort) and index it again (samtools index)";
        let falls = OutOfOrder::Falls { contig: "chr7".into(), before: 1_199, after: 999, region: Some((899, 1_300)) }.to_string();
        assert!(
            falls.starts_with(
                "records out of coordinate order on chr7: a record starting at 1000 follows one starting at 1200 \
                 among the records read for chr7:900-1300"
            ),
            "{falls}"
        );
        assert!(falls.ends_with(cure), "{falls}");
        let prefix = OutOfOrder::Falls { contig: "1".into(), before: 9, after: 4, region: None }.to_string();
        assert!(
            prefix.contains("a record starting at 5 follows one starting at 10 within the file's first 10000 records")
                && prefix.ends_with(cure),
            "{prefix}"
        );
        let split = OutOfOrder::Split { contig: "1".into(), at: 4, other: "2".into(), other_at: 0 }.to_string();
        assert!(split.contains("a record on 1 starting at 5 follows one on 2 starting at 1") && split.ends_with(cure), "{split}");
        let unplaced = OutOfOrder::AfterUnplaced { contig: "1".into(), at: 4, record: 2 }.to_string();
        assert!(
            unplaced.contains("a record starting at 5 (record 3 of the file) follows unplaced records") && unplaced.ends_with(cure),
            "{unplaced}"
        );
    }
}
