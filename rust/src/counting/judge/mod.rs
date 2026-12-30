//! The sequence judge (`--read-judge sequence`, #304; `haplotype` is its former name):
//! one read judgment for every small-variant row. It resolves which local sequence a
//! read's own bases spell at the row: REF, the row's ALT, or another allele at its site.
//! The read is scored whole against the row's candidate sequences (every state of the
//! row's site, with every context of the other listed rows, the guard's background and
//! the found alleles within read reach) and counts ALT or REF only by one confident base;
//! otherwise it is depth only. Contexts only explain the read's other differences: no
//! linkage, no phasing. Design: `docs/proposals/sequence-judge.md`. Internal names
//! (haplotypes, `ReadJudge::Haplotype`) stay until the module is restructured.
//!
//! - [`graph`]: the scorer, a read against each state's sequence graph holding every
//!   context at once.
//! - [`score`]: a read against one haplotype (the alignments a call is examined on).
//! - [`haplotypes`]: the window, the site's states and the contexts, built once per row.
//! - [`decide`]: a read's call, mapped onto `ClassifyResult`.

mod decide;
mod graph;
mod haplotypes;
mod score;

use std::cell::{OnceCell, RefCell};
use std::collections::HashMap;

use log::{debug, warn};
use rust_htslib::bam::record::Record;

use super::carrier::{bases_in, Guard, ReadRules, GUARD_REF_SHARE};
use crate::normalize::fasta::CachedFasta;
use crate::types::Variant;

pub(crate) use decide::classify;
pub(crate) use haplotypes::{Candidates, ReadView, Row, Site};

/// How far a read reaches each side of a row's REF span: rows within it can share a read
/// with the row (2x250 and 2x300 runs included), so they shape its haplotypes.
pub(crate) const READ_REACH: i64 = super::carrier::WHOLE_READ_REACH;

/// Which read judgment counts a row's reads.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum ReadJudge {
    /// The size-specific rules (RJ-1 to RJ-27): the default.
    Rules,
    /// The sequence judge (`sequence`; `haplotype`, its former name).
    Haplotype,
}

/// Parse the `read_judge` token strictly, as `alignment_backend` is: a typo must fail
/// loudly rather than count with the other judgment.
pub(crate) fn parse_read_judge(token: &str) -> Result<ReadJudge, String> {
    match token {
        "rules" => Ok(ReadJudge::Rules),
        "sequence" | "haplotype" => Ok(ReadJudge::Haplotype),
        other => Err(format!("unknown read_judge {other:?}; expected \"rules\" or \"sequence\"")),
    }
}

/// The input's rows within reach of a substitution `v` that hold its change at its site
/// (`Variant::reach_rows`): rows of the same length over `v`'s bases reading its ALT bases
/// where it changes them, such as an MNV listed beside its component SNV. Their carriers
/// are `v`'s ALT reads (decided 2026-10-25); the diagnostic MNV_SHARED says how many of
/// `v`'s ALT reads spell each whole. Empty for an indel or delins `v`.
pub(crate) fn listed_holders(v: &Variant) -> Vec<&(i64, String, String)> {
    let (r0, a0) = (v.ref_allele.as_bytes(), v.alt_allele.as_bytes());
    if r0.len() != a0.len() {
        return Vec::new();
    }
    let end = v.pos + r0.len() as i64;
    v.reach_rows
        .iter()
        .filter(|(p, r, a)| {
            let (r, a) = (r.as_bytes(), a.as_bytes());
            r.len() == a.len()
                && *p <= v.pos
                && *p + r.len() as i64 >= end
                && (r, a) != (r0, a0)
                && (0..r0.len()).filter(|&k| !r0[k].eq_ignore_ascii_case(&a0[k])).all(|k| {
                    let i = (v.pos - *p) as usize + k;
                    a[i].eq_ignore_ascii_case(&a0[k])
                })
        })
        .collect()
}

/// The bytes a thread's row caches and the judge's work space may hold together. The work
/// space (the per-state score tables, the aligner's and V's lanes) takes what the thread's
/// reads need; the caches of the rows the thread is counting get the rest: once work space
/// and caches reach it, a row adds no more entries and its later reads are judged afresh
/// (the same calls, the time a cache saves forgone). A read needing more work space than
/// this alone gets it, and its row caches nothing more; at the row's end work space past a
/// quarter of the budget is freed ([`release_work`]). 128 MB is the knee measured on Linux
/// (HPC, whole nodes, 2026-10-29): the smallest budget whose CPU time is within 2% of no
/// limit on every data type (IMPACT, ACCESS, WES and HG002; the patient types do not reach
/// 32 MB), with HG002's structural arms' peak memory some 40% below no limit's.
const THREAD_BUDGET: usize = 128 << 20;

/// The budget in force: [`THREAD_BUDGET`], or (measurement only) `GBCMS_JUDGE_BUDGET_MB`'s,
/// `none` for no limit. Read once.
fn thread_budget() -> Option<usize> {
    #[cfg(test)]
    if let Some(b) = BUDGET_FOR_TESTS.with(std::cell::Cell::get) {
        return b;
    }
    static BUDGET: std::sync::OnceLock<Option<usize>> = std::sync::OnceLock::new();
    *BUDGET.get_or_init(|| match std::env::var("GBCMS_JUDGE_BUDGET_MB").as_deref() {
        Ok("none") => None,
        Ok(v) => Some(v.parse::<usize>().map_or(THREAD_BUDGET, |mb| mb << 20)),
        Err(_) => Some(THREAD_BUDGET),
    })
}

#[cfg(test)]
thread_local! {
    /// Tests only: the budget this thread's rows take in place of [`thread_budget`]'s.
    pub(crate) static BUDGET_FOR_TESTS: std::cell::Cell<Option<Option<usize>>> = const { std::cell::Cell::new(None) };
}

thread_local! {
    /// The bytes the row caches alive on this thread hold.
    static CACHED: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

/// Charges `add` bytes a site keeps beside the row caches (the graph sets it lays per set of
/// changes a read spans, [`haplotypes::Site::graphs_over`]) to the thread's budget: taken where
/// they fit beside the work space and the caches alive, and refused where they do not.
fn charge_kept(add: usize) -> bool {
    if thread_budget().is_some_and(|budget| CACHED.with(std::cell::Cell::get) + work_bytes() + add > budget) {
        return false;
    }
    CACHED.with(|c| c.set(c.get() + add));
    true
}

/// Gives back `add` bytes [`charge_kept`] took, where the site that kept them is dropped.
fn release_kept(add: usize) {
    CACHED.with(|c| c.set(c.get().saturating_sub(add)));
}

/// The bytes a hash table's buckets take: its capacity's entries, each with its control byte.
fn table_bytes<K, V, S>(m: &HashMap<K, V, S>) -> usize {
    m.capacity() * (std::mem::size_of::<(K, V)>() + 1)
}

/// The bytes the judge's work space holds on this thread.
fn work_bytes() -> usize {
    graph::pool_bytes() + graph::scan_bytes() + score::values_bytes()
}

/// At a row's end, the work space a thread keeps for the next row: tables grown past a
/// quarter of the budget (a long structural row's reads) are freed, so one row's largest
/// read does not hold the budget for every row after it.
fn release_work() {
    if let Some(budget) = thread_budget() {
        if work_bytes() > budget / 4 {
            graph::free_pool();
            graph::free_scan();
            score::free_values();
        }
    }
}

/// A row's haplotypes, built on first use from its reads (the main counts, the
/// per-transcript counts and ASJD read the same ones, whichever asks first), and the
/// call each read got, which they share.
pub(crate) struct Haplotypes<'a> {
    key: (i64, String, String),
    site: OnceCell<Option<Site>>,
    #[allow(clippy::type_complexity)]
    build: Box<dyn Fn(&ReadRules) -> (Option<Site>, Vec<SiteView>) + 'a>,
    /// The records the site's views were read from ([`SiteView::at`] indexes them), borrowed
    /// unchanged for as long as these haplotypes live.
    anchor: &'a [Record],
    /// The read views the site was built from, by the address of the record each was read
    /// from, until the call on that record takes its own ([`Haplotypes::view_of`]): one view
    /// per record per row. Outside the thread's budget: the views the site's build reads,
    /// kept for the calls rather than read again.
    views: RefCell<HashMap<usize, SiteView, std::hash::BuildHasherDefault<ViewHasher>>>,
    /// Each read view this row's site judged (its name cleared), whether it was asked for
    /// the anchor, and `--min-baseq`, with its verdict: the judge is a function of these
    /// alone, so a read alike to one judged gets its verdict (deep duplex reads are often
    /// alike: one start, one end, binned qualities).
    judged: RefCell<HashMap<JudgedKey, decide::Verdict, std::hash::BuildHasherDefault<ViewHasher>>>,
    /// Each read's bases (masked) and placement this row's site scored (a view without its
    /// qualities, tags and name), with what its programmes gave: a read alike there has
    /// the same scores, paths and alignments, its call its own.
    scored: RefCell<HashMap<ReadView, std::rc::Rc<decide::Scored>, std::hash::BuildHasherDefault<ViewHasher>>>,
    /// The bytes this row's caches hold ([`THREAD_BUDGET`]), and whether they are closed to
    /// more entries.
    bytes: std::cell::Cell<usize>,
    closed: std::cell::Cell<bool>,
    /// Measurement only (`GBCMS_JUDGE_CACHE_TRACE=1`): the judged and scored caches' lookups
    /// and hits.
    lookups: std::cell::Cell<[u32; 4]>,
}

/// Measurement only: whether a row's caches are traced at its end (`GBCMS_JUDGE_CACHE_TRACE=1`).
fn cache_trace() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var("GBCMS_JUDGE_CACHE_TRACE").is_ok_and(|v| v == "1"))
}

impl Drop for Haplotypes<'_> {
    fn drop(&mut self) {
        CACHED.with(|c| c.set(c.get().saturating_sub(self.bytes.get())));
        release_work();
        if cache_trace() {
            let [jl, jh, sl, sh] = self.lookups.get();
            let (pos, r, a) = &self.key;
            log::trace!(
                "judge cache {}:{}>{} bytes={} closed={} judged={}/{} scored={}/{} entries={}/{} work={}",
                pos + 1, r, a, self.bytes.get(), self.closed.get(), jh, jl, sh, sl,
                self.judged.borrow().len(), self.scored.borrow().len(), work_bytes(),
            );
        }
    }
}

/// The judged views' hasher: keys are compared whole on a hit, so the hash need only
/// spread them; a multiply-rotate over each word, cheaper than the default's per read.
#[derive(Default)]
pub(crate) struct ViewHasher(u64);

impl ViewHasher {
    #[inline]
    fn add(&mut self, w: u64) {
        self.0 = (self.0.rotate_left(5) ^ w).wrapping_mul(0x517c_c1b7_2722_0a95);
    }
}

impl std::hash::Hasher for ViewHasher {
    fn finish(&self) -> u64 {
        self.0
    }
    fn write(&mut self, bytes: &[u8]) {
        let (chunks, rest) = bytes.as_chunks::<8>();
        for c in chunks {
            self.add(u64::from_le_bytes(*c));
        }
        if !rest.is_empty() {
            let mut w = [0u8; 8];
            w[..rest.len()].copy_from_slice(rest);
            self.add(u64::from_le_bytes(w) ^ (rest.len() as u64) << 56);
        }
    }
    fn write_u8(&mut self, i: u8) {
        self.add(u64::from(i));
    }
    fn write_u32(&mut self, i: u32) {
        self.add(u64::from(i));
    }
    fn write_u64(&mut self, i: u64) {
        self.add(i);
    }
    fn write_usize(&mut self, i: usize) {
        self.add(i as u64);
    }
    fn write_i64(&mut self, i: i64) {
        self.add(i as u64);
    }
    fn write_isize(&mut self, i: isize) {
        self.add(i as u64);
    }
}

/// A judged read view, whether its anchor was asked for, and `--min-baseq`.
pub(crate) type JudgedKey = (ReadView, bool, u8);

impl<'a> Haplotypes<'a> {
    /// The haplotypes `build` finds, keeping no read view for the calls (tests).
    #[cfg(test)]
    pub(crate) fn new(v: &Variant, build: impl Fn(&ReadRules) -> Option<Site> + 'a) -> Self {
        Self::with_views(v, &[], move |rules| (build(rules), Vec::new()))
    }

    /// The haplotypes `build` finds from the records of `anchor`, with the read views the
    /// site was built from (each naming its record by its index in `anchor`), which the
    /// calls on those records take ([`Haplotypes::view_of`]).
    pub(crate) fn with_views(
        v: &Variant,
        anchor: &'a [Record],
        build: impl Fn(&ReadRules) -> (Option<Site>, Vec<SiteView>) + 'a,
    ) -> Self {
        Self {
            key: (v.pos, v.ref_allele.clone(), v.alt_allele.clone()),
            site: OnceCell::new(),
            build: Box::new(build),
            anchor,
            views: RefCell::new(HashMap::default()),
            judged: RefCell::new(HashMap::default()),
            scored: RefCell::new(HashMap::default()),
            bytes: std::cell::Cell::new(0),
            closed: std::cell::Cell::new(false),
            lookups: std::cell::Cell::new([0; 4]),
        }
    }

    /// Measurement only: counts a lookup of the judged (`at` 0) or scored (2) cache, and its hit.
    fn looked(&self, at: usize, hit: bool) {
        if cache_trace() {
            let mut l = self.lookups.get();
            l[at] += 1;
            l[at + 1] += u32::from(hit);
            self.lookups.set(l);
        }
    }

    /// Whether an entry of `add` bytes fits the thread's budget beside the work space and
    /// the caches alive ([`THREAD_BUDGET`]); taken where it fits. A row that once finds no
    /// room adds nothing more.
    fn room(&self, add: usize) -> bool {
        if self.closed.get() {
            return false;
        }
        if let Some(budget) = thread_budget() {
            if CACHED.with(std::cell::Cell::get) + work_bytes() + add > budget {
                self.closed.set(true);
                return false;
            }
        }
        CACHED.with(|c| c.set(c.get() + add));
        self.bytes.set(self.bytes.get() + add);
        true
    }

    /// Tests only: the bytes this row's caches hold, and whether they are closed to more
    /// entries (the budget reached).
    #[cfg(test)]
    pub(crate) fn cache_state(&self) -> (usize, bool) {
        (self.bytes.get(), self.closed.get())
    }

    /// Tests only: the bytes this row's caches hold as they stand: their tables whole
    /// ([`table_bytes`]) and each entry's heap, a kept programme as it has grown since.
    #[cfg(test)]
    pub(crate) fn held_bytes(&self) -> usize {
        let (j, s) = (self.judged.borrow(), self.scored.borrow());
        table_bytes(&j)
            + table_bytes(&s)
            + j.keys().map(|k| k.0.heap_bytes()).sum::<usize>()
            + s.iter().map(|(k, sc)| k.heap_bytes() + sc.heap_bytes()).sum::<usize>()
    }

    /// The verdict a read alike to `view`'s got at this row ([`Haplotypes::judged`]'s key).
    pub(crate) fn judged(&self, view: &JudgedKey) -> Option<decide::Verdict> {
        let got = self.judged.borrow().get(view).copied();
        self.looked(0, got.is_some());
        got
    }

    /// Inserts `k`, `v` into `map` where it fits the thread's budget: charged its heap
    /// bytes (`heap`) and what the table grows by to hold it ([`table_bytes`]: a table's
    /// buckets are allocated whole as it grows). Where it does not fit, the table is given back
    /// its earlier size and the row adds nothing more.
    fn insert<K: Eq + std::hash::Hash, V, S: std::hash::BuildHasher>(&self, map: &RefCell<HashMap<K, V, S>>, k: K, v: V, heap: usize) {
        if self.closed.get() {
            return;
        }
        let mut m = map.borrow_mut();
        let (before, cap) = (table_bytes(&m), m.capacity());
        m.reserve(1);
        let grown = table_bytes(&m) - before;
        if self.room(heap + grown) {
            m.insert(k, v);
        } else if grown > 0 {
            m.shrink_to(cap);
        }
    }

    /// Charges what a kept entry grew by since it was kept (a later read alike building more
    /// of a kept programme's haplotypes and alignments): held whether or not it fits, it is
    /// counted either way, and a row past the budget adds no more entries.
    pub(crate) fn grew(&self, add: usize) {
        if add == 0 {
            return;
        }
        CACHED.with(|c| c.set(c.get() + add));
        self.bytes.set(self.bytes.get() + add);
        if thread_budget().is_some_and(|budget| CACHED.with(std::cell::Cell::get) + work_bytes() > budget) {
            self.closed.set(true);
        }
    }

    pub(crate) fn keep_judged(&self, view: JudgedKey, verdict: decide::Verdict) {
        let heap = view.0.heap_bytes();
        self.insert(&self.judged, view, verdict, heap);
    }

    /// What the programmes gave a read alike to `placed` (bases and placement) at this row.
    pub(crate) fn scored(&self, placed: &ReadView) -> Option<std::rc::Rc<decide::Scored>> {
        let got = self.scored.borrow().get(placed).cloned();
        self.looked(2, got.is_some());
        got
    }

    pub(crate) fn keep_scored(&self, placed: ReadView, scored: std::rc::Rc<decide::Scored>) {
        let heap = placed.heap_bytes() + scored.heap_bytes();
        self.insert(&self.scored, placed, scored, heap);
    }

    /// The haplotypes when they were found for `v` (the dual-counted decomposed form of
    /// a variant has its own). None when its window cannot be read.
    pub(crate) fn get(&self, v: &Variant, rules: &ReadRules) -> Option<&Site> {
        let (pos, r, a) = &self.key;
        if *pos != v.pos || *r != v.ref_allele || *a != v.alt_allele {
            return None;
        }
        self.site
            .get_or_init(|| {
                let (site, views) = (self.build)(rules);
                // without a site no call reads a view: none is kept
                if site.is_some() {
                    let anchor = self.anchor;
                    self.views
                        .borrow_mut()
                        .extend(views.into_iter().filter_map(|k| anchor.get(k.at).map(|r| (address(r), k))));
                }
                site
            })
            .as_ref()
    }

    /// The view the site was built from for `record`, taken (the call reads it once), where
    /// it was read from this record with these qualities, `--min-baseq` and exon edges: then it
    /// is the view [`decide::read_view`] gives now, which is a function of these alone. None
    /// otherwise (the caller reads the record itself).
    pub(crate) fn view_of(&self, record: &Record, quals: &[u8], min_baseq: u8, rules: &ReadRules) -> Option<ReadView> {
        let key = address(record);
        let mut views = self.views.borrow_mut();
        let same = views.get(&key).is_some_and(|k| {
            self.anchor.get(k.at).is_some_and(|r| std::ptr::eq(r, record))
                && k.min_baseq == min_baseq
                && k.edges == edges_of(rules)
                && k.quals.as_deref().unwrap_or(record.qual()) == quals
        });
        if !same {
            return None;
        }
        views.remove(&key).map(|k| k.view)
    }
}

/// A read view a row's site was built from, with what it was read from: the record (its
/// index in the haplotypes' anchor), its qualities (None: the record's own, as stored),
/// `--min-baseq` and the exon edges its readable bases were cut at (by address).
pub(crate) struct SiteView {
    at: usize,
    quals: Option<Vec<u8>>,
    min_baseq: u8,
    edges: Option<usize>,
    view: ReadView,
}

/// A record's address: the key of its site view. Two records alive at once have two.
fn address(record: &Record) -> usize {
    std::ptr::from_ref(record) as usize
}

/// The address of the exon edges `rules` cut a read's readable bases at (RNA), None in DNA.
fn edges_of(rules: &ReadRules) -> Option<usize> {
    rules.clip_edges.map(|e| std::ptr::from_ref(e) as usize)
}

/// The variant's reads as the judge reads them, from `(index in the anchor, record, qualities)`,
/// each view with what it was read from: the views for the site's build, and per view its
/// record's index and its qualities (None where they are the record's own, as stored), for
/// [`kept_views`].
#[allow(clippy::type_complexity)]
pub(crate) fn site_views<'r>(
    reads: impl Iterator<Item = (usize, &'r Record, std::borrow::Cow<'r, [u8]>)>,
    min_baseq: u8,
    rules: &ReadRules,
) -> (Vec<ReadView>, Vec<(usize, Option<Vec<u8>>)>) {
    let (mut views, mut from) = (Vec::new(), Vec::new());
    for (at, record, quals) in reads {
        if let Some(view) = decide::read_view(record, &quals, min_baseq, rules) {
            views.push(view);
            let own = matches!(&quals, std::borrow::Cow::Borrowed(q) if std::ptr::eq(*q, record.qual()));
            from.push((at, (!own).then(|| quals.into_owned())));
        }
    }
    (views, from)
}

/// The site views of `views` read from `from` ([`site_views`]), with `--min-baseq` and the
/// exon edges of `rules`.
pub(crate) fn kept_views(views: Vec<ReadView>, from: Vec<(usize, Option<Vec<u8>>)>, min_baseq: u8, rules: &ReadRules) -> Vec<SiteView> {
    let edges = edges_of(rules);
    views.into_iter().zip(from).map(|(view, (at, quals))| SiteView { at, quals, min_baseq, edges, view }).collect()
}

/// `v`'s haplotypes: its window read from `reference`, its rows within reach
/// (`Variant::reach_rows`), and from its guard the other alleles the reads show at the
/// locus (site states) and the background changes recurring there (contexts). None, with
/// a warning, when the reference does not hold the window or the row's REF.
pub(crate) fn site_for(v: &Variant, guard: Option<&Guard>, reference: &CachedFasta, reads: &[ReadView], rules: &super::carrier::ReadRules) -> Option<Site> {
    let target = Row::new(v.pos, v.ref_allele.as_bytes(), v.alt_allele.as_bytes());
    let listed: Vec<Row> = v.reach_rows.iter().map(|(p, r, a)| Row::new(*p, r.as_bytes(), a.as_bytes())).collect();
    // the guard's other alleles as the judge takes them: past its masks, trimmed to the
    // bases each changes (`Guard::judge_others`, RJ-25)
    let discovered: Vec<Row> = guard
        .map(|g| g.judge_others.iter().chain(&g.judge_ref_others).map(|o| Row::new(o.pos, &o.ref_allele, &o.alt_allele)).collect())
        .unwrap_or_default();
    let ends = || std::iter::once(&target).chain(&listed).chain(&discovered);
    let want_lo = ends().map(|r| r.pos).min().unwrap_or(v.pos) - READ_REACH;
    let lo = want_lo.max(0);
    let hi = ends().map(|r| r.pos + r.ref_al.len() as i64).max().unwrap_or(v.pos + 1) + READ_REACH;
    let Some(window) = reference.window(&v.chrom, lo, hi) else {
        warn!(
            "sequence judge: the reference does not hold {}:{}-{} around {}:{} {}>{}; its reads are depth only",
            v.chrom, lo + 1, hi, v.chrom, v.pos + 1, v.ref_allele, v.alt_allele,
        );
        return None;
    };
    let base = |p: i64| usize::try_from(p - lo).ok().and_then(|i| window.get(i).copied());
    // The guard's recurring changes beside the event explain reads, never credit them:
    // a masked base taking only some bases is a context row per change; one taking any
    // base is any base in every haplotype; a recurring indel (a germline indel beside
    // the event) is a context row.
    let mut background: Vec<Row> = guard
        .map(|g| {
            g.background
                .iter()
                .filter_map(|&(p, set)| base(p).map(|r| (p, r, set)))
                .flat_map(|(p, r, set)| bases_in(set).filter(move |&b| b != r).map(move |b| Row::new(p, &[r], &[b])))
                .collect()
        })
        .unwrap_or_default();
    let masked: Vec<i64> = guard
        .map(|g| g.masked.iter().copied().filter(|p| !g.background.iter().any(|(q, _)| q == p)).collect())
        .unwrap_or_default();
    if let Some(g) = guard {
        background.extend(g.indels.iter().filter_map(|&(p, n)| indel_row(p, n, &base, reads)));
    }
    let mut guarded: Vec<i64> = guard.map(|g| g.masked.clone()).unwrap_or_default();
    guarded.sort_unstable();
    let found = found_indels(&base, reads, &guarded);
    // A contig edge inside the window: past it the reference is not known (a circular
    // contig runs on at its start), so a call resting on no base there is withdrawn (RJ-3).
    let right_edge = (window.len() as i64) < hi - lo;
    let edges = ((want_lo < 0).then_some(lo), right_edge.then_some(lo + window.len() as i64));
    let candidates = Candidates { listed, discovered, background, masked, found, edges };
    let site = Site::build(target, &candidates, (lo, window), reads).map(|s| s.with_rule_window(super::carrier::rule_window(v, rules)));
    match &site {
        Some(s) => debug!(
            "haplotype judge {}:{} {}>{}: {} state graphs ({} bases) from {} reads; site {}-{}",
            v.chrom, v.pos + 1, v.ref_allele, v.alt_allele, s.graphs.len(),
            s.graphs.iter().map(|g| g.graph.len()).sum::<usize>(),
            reads.len(), s.site_span().0 + 1, s.site_span().1,
        ),
        None => warn!(
            "sequence judge: the reference does not hold the REF of {}:{} {}>{}; its reads are depth only",
            v.chrom, v.pos + 1, v.ref_allele, v.alt_allele,
        ),
    }
    site
}

/// The alleles the reads' own bases spell at the indels their alignments write
/// (`ReadView::spelled_indels`), on [`haplotypes::FOUND_MIN_READS`] reads or more and
/// [`GUARD_REF_SHARE`] of them, each with the reads (indices into `reads`) spelling it:
/// alleles the reads show, whatever their length (a state where one lies at X's site and
/// the reads tell it apart from X and REF, `haplotypes::FoundRule`). X's own carriers,
/// however the aligner wrote them, spell X, or, ending inside it, the part of X they hold.
fn found_indels(base: &dyn Fn(i64) -> Option<u8>, reads: &[ReadView], masked: &[i64]) -> Vec<(Row, Vec<usize>)> {
    let mut tally: std::collections::BTreeMap<Row, Vec<usize>> = std::collections::BTreeMap::new();
    for (i, r) in reads.iter().enumerate() {
        let mut once = std::collections::BTreeSet::new();
        for row in r.spelled_indels(base, masked) {
            if once.insert(row.clone()) {
                tally.entry(row).or_default().push(i);
            }
        }
    }
    let floor = (GUARD_REF_SHARE * reads.len() as f64).max(f64::from(haplotypes::other_option().found_min));
    tally.into_iter().filter(|(_, by)| by.len() as f64 >= floor).collect()
}

/// A recurring indel the reads' own alignments write (`Guard::indels`: the genome
/// position after its anchor, its length, + inserted, - deleted) as a row: a deletion's
/// bases from the reference, an insertion's as the reads writing it there show them most
/// (the first such sequence on a tie).
fn indel_row(p: i64, n: i64, base: &dyn Fn(i64) -> Option<u8>, reads: &[ReadView]) -> Option<Row> {
    let anchor = base(p - 1)?;
    if n < 0 {
        let deleted: Option<Vec<u8>> = (p..p - n).map(base).collect();
        return Some(Row::new(p - 1, &[&[anchor][..], &deleted?].concat(), &[anchor]));
    }
    let mut seen: Vec<(&[u8], usize)> = Vec::new();
    for bases in reads.iter().flat_map(|r| &r.inserts).filter(|(q, b)| *q == p && b.len() as i64 == n).map(|(_, b)| &b[..]) {
        match seen.iter_mut().find(|(b, _)| *b == bases) {
            Some(s) => s.1 += 1,
            None => seen.push((bases, 1)),
        }
    }
    let most = seen.iter().map(|s| s.1).max()?;
    let bases = seen.iter().find(|s| s.1 == most)?.0;
    Some(Row::new(p - 1, &[anchor], &[&[anchor][..], bases].concat()))
}

#[cfg(test)]
mod tests {
    use super::decide::{judge, Call};
    use super::haplotypes::tests::{contig, random_seq, row, site};
    use super::haplotypes::ReadView;
    use super::*;
    use rust_htslib::bam::record::Cigar;

    #[test]
    fn the_read_judge_token_is_parsed_strictly() {
        assert_eq!(parse_read_judge("rules").unwrap(), ReadJudge::Rules);
        assert_eq!(parse_read_judge("sequence").unwrap(), ReadJudge::Haplotype);
        assert_eq!(parse_read_judge("haplotype").unwrap(), ReadJudge::Haplotype, "the former name");
        for bad in ["Sequence", "sequences", "Haplotype", "haplotypes", "", "rule"] {
            assert!(parse_read_judge(bad).is_err(), "{bad:?} must be rejected");
        }
    }

    const Q: u8 = 37;
    const MIN_BQ: u8 = 20;

    /// `contig` with `rows` applied, right to left.
    fn haplotype(contig: &[u8], rows: &[&Row]) -> Vec<u8> {
        let mut rows: Vec<&Row> = rows.to_vec();
        rows.sort_by_key(|r| std::cmp::Reverse(r.pos));
        let mut s = contig.to_vec();
        for r in rows {
            s.splice(r.pos as usize..r.pos as usize + r.ref_al.len(), r.alt_al.iter().copied());
        }
        s
    }

    /// A CIGAR string such as "75M6I70M".
    fn cigar(s: &str) -> Vec<Cigar> {
        let mut out = Vec::new();
        let mut n = 0u32;
        for b in s.bytes() {
            if b.is_ascii_digit() {
                n = n * 10 + u32::from(b - b'0');
            } else {
                out.push(match b {
                    b'M' => Cigar::Match(n),
                    b'I' => Cigar::Ins(n),
                    b'D' => Cigar::Del(n),
                    b'S' => Cigar::SoftClip(n),
                    _ => panic!("op {b}"),
                });
                n = 0;
            }
        }
        out
    }

    fn read_q(seq: &[u8], quals: Vec<u8>, ref_start: i64, cig: &str) -> ReadView {
        ReadView::new(seq, &quals, ref_start, &cigar(cig), (0, seq.len()), MIN_BQ).unwrap()
    }

    /// `len` bases of `hap` from its offset `from`, aligned at `ref_start` with `cig`.
    fn read(hap: &[u8], from: usize, len: usize, ref_start: i64, cig: &str) -> ReadView {
        read_q(&hap[from..from + len], vec![Q; len], ref_start, cig)
    }

    fn calls(contig: &[u8], rows: &[Row], target: &Row, reads: &[ReadView]) -> Vec<Call> {
        let l = reads.iter().map(ReadView::len).max().unwrap();
        let s = site(contig, target, rows, l);
        reads.iter().map(|r| judge(&s, r, MIN_BQ, false).call).collect()
    }

    /// An insertion A>ACGTTAG anchored at 0-based 299, and an SNV A>C at 300 whose ALT
    /// is the first inserted base: the shape an insertion carrier written through (no I
    /// in its CIGAR) takes.
    fn case_246() -> (Vec<u8>, Row, Row) {
        (contig(11, 299, b"AA"), row(300, "A", "ACGTTAG"), row(301, "A", "C"))
    }

    #[test]
    fn an_insertion_carrier_in_trans_is_alt_for_the_insertion_only() {
        use Call::*;
        let (c, ins, snv) = case_246();
        let rows = vec![ins.clone(), snv.clone()];
        let (h_ins, h_snv) = (haplotype(&c, &[&ins]), haplotype(&c, &[&snv]));
        let reads = vec![
            read(&h_ins, 220, 151, 220, "151M"), // written through
            read(&h_ins, 230, 151, 230, "151M"),
            read(&h_ins, 225, 151, 225, "75M6I70M"),
            read(&h_snv, 221, 151, 221, "151M"),
            read(&h_snv, 231, 151, 231, "151M"),
            read(&c, 222, 151, 222, "151M"),
            read(&c, 232, 151, 232, "151M"),
        ];
        assert_eq!(calls(&c, &rows, &ins, &reads), vec![Alt, Alt, Alt, Ref, Ref, Ref, Ref], "insertion row");
        assert_eq!(calls(&c, &rows, &snv, &reads), vec![Ref, Ref, Ref, Alt, Alt, Ref, Ref], "SNV row");
    }

    #[test]
    fn a_reads_name_never_changes_its_verdict() {
        // Reads alike but for their names (duplex reads of one start and end) share one
        // verdict per row (Haplotypes::judged): the judge reads no name.
        let (c, ins, snv) = case_246();
        let rows = vec![ins.clone(), snv.clone()];
        let (h_ins, h_snv) = (haplotype(&c, &[&ins]), haplotype(&c, &[&snv]));
        let mut quals = vec![Q; 151];
        quals[80] = 2;
        let reads = [
            read(&h_ins, 220, 151, 220, "151M"),
            read(&h_ins, 225, 151, 225, "75M6I70M"),
            read(&h_snv, 221, 151, 221, "151M"),
            read(&c, 232, 151, 232, "151M"),
            read_q(&h_snv[231..382], quals, 231, "151M"),
            read(&h_ins, 290, 60, 290, "10S50M"),
        ];
        // with V on and with V off: V settles some reads before any programme runs
        let settled = super::graph::v_on_and_off(|off| {
            for target in [&ins, &snv] {
                let s = site(&c, target, &rows, 151);
                for (k, r) in reads.iter().enumerate() {
                    for ask in [false, true] {
                        let (a, b) = (judge(&s, &r.clone().named(b"one"), MIN_BQ, ask), judge(&s, &r.clone().named(b"two"), MIN_BQ, ask));
                        assert_eq!(format!("{a:?}"), format!("{b:?}"), "read {k}, anchor asked {ask}, V off {off}");
                    }
                }
            }
        });
        // 24 first scorings settled by V here, all at the SNV's site
        assert!(settled >= 12, "{settled} first scorings settled by V: too few to test its verdicts");
    }

    /// Each read judged afresh, against the same read named otherwise and the same bases and
    /// placement with other qualities (none below the floor) judged on the first's kept
    /// scoring: the fast paths' verdicts are the slow path's. Each with V on and with V off: V
    /// settles some reads before any programme runs, and its scoring is the one kept for the read
    /// alike. Gives the first scorings V settled with it on.
    fn agrees_with_afresh(s: &Site, reads: &[ReadView], what: &str) -> usize {
        super::graph::v_on_and_off(|off| {
            for (k, r) in reads.iter().enumerate() {
                for ask in [false, true] {
                    let afresh = judge(s, r, MIN_BQ, ask);
                    let renamed = judge(s, &r.clone().named(b"another"), MIN_BQ, ask);
                    assert_eq!(format!("{afresh:?}"), format!("{renamed:?}"), "{what}: read {k}, anchor asked {ask}, V off {off}, renamed");
                    let (_, kept) = super::decide::judge_kept(s, r, MIN_BQ, ask, None);
                    let kept = kept.expect("the graph scorer keeps its scoring");
                    let mut other = r.clone();
                    for (i, q) in other.quals.iter_mut().enumerate() {
                        *q = if i % 3 == 0 { 25 } else { 41 };
                    }
                    assert_eq!(other.placed_alone(), r.placed_alone(), "{what}: read {k} alike");
                    let (on_kept, _) = super::decide::judge_kept(s, &other, MIN_BQ, ask, Some(kept));
                    let other_afresh = judge(s, &other, MIN_BQ, ask);
                    assert_eq!(format!("{other_afresh:?}"), format!("{on_kept:?}"), "{what}: read {k}, anchor asked {ask}, V off {off}, kept scoring");
                }
            }
        })
    }

    #[test]
    fn the_fast_paths_agree_with_judging_afresh_on_the_fix_rounds_sites() {
        use Call::*;
        let len = 120;
        // A change at a base an MNP keeps, on both haplotypes (a separate event): CAG>TAC
        // keeping its A, a germline A>T there on half the REF reads and half the carriers.
        let c = contig(21, 300, b"CAG");
        let x = Row::new(300, b"CAG", b"TAC");
        let h = haplotype(&c, &[&x]);
        let germ = |hap: &[u8], s: usize, on: bool| {
            let mut b = hap[s..s + len].to_vec();
            if on {
                b[301 - s] = b'T';
            }
            read_q(&b, vec![Q; len], s as i64, "120M")
        };
        let mut reads: Vec<ReadView> = (0..20).map(|i| germ(&c, 230 + i, i % 2 == 1)).collect();
        reads.extend((0..10).map(|i| germ(&h, 235 + i, i % 2 == 1)));
        let s = Site::build(x.clone(), &Candidates { listed: vec![Row::new(301, b"A", b"T")], ..Candidates::default() }, (0, c.clone()), &reads).unwrap();
        let got: Vec<Call> = reads.iter().map(|r| judge(&s, r, MIN_BQ, false).call).collect();
        assert!(got[..20].iter().all(|&g| g == Ref) && got[20..].iter().all(|&g| g == Alt), "kept-base change: {got:?}");
        let mut settled = agrees_with_afresh(&s, &reads, "kept-base change");

        // An indel the reads write beside the site, a context where they need it: an SNV at
        // 300 and a G inserted after 339 on ten REF reads.
        let c = random_seq(600, 22);
        let alt = if c[300] == b'A' { b'C' } else { b'A' };
        let x = Row::new(300, &c[300..301], &[alt]);
        let ins = Row::new(339, &c[339..340], &[c[339], b'G']);
        let (h, hi) = (haplotype(&c, &[&x]), haplotype(&c, &[&ins]));
        let mut reads: Vec<ReadView> = (0..10).map(|i| read(&c, 240 + i, len, 240 + i as i64, "120M")).collect();
        reads.extend((0..10).map(|i| {
            let s = 250 + i;
            read(&hi, s, len, s as i64, &format!("{}M1I{}M", 340 - s, len - (340 - s) - 1))
        }));
        reads.extend((0..10).map(|i| read(&h, 245 + i, len, 245 + i as i64, "120M")));
        let found = vec![(ins.clone(), (10..20).collect())];
        let s = Site::build(x.clone(), &Candidates { found, ..Candidates::default() }, (0, c.clone()), &reads).unwrap();
        let got: Vec<Call> = reads.iter().map(|r| judge(&s, r, MIN_BQ, false).call).collect();
        assert!(got[..20].iter().all(|&g| g == Ref) && got[20..].iter().all(|&g| g == Alt), "beside-site indel: {got:?}");
        settled += agrees_with_afresh(&s, &reads, "beside-site indel");

        // The REF-base option at a delins (CGC>T): two carriers showing REF's C where the ALT
        // has its T are another allele under `partial`.
        let mut c = random_seq(600, 23);
        c[299] = b'A';
        c[300..303].copy_from_slice(b"CGC");
        c[303] = b'A';
        let x = Row::new(300, b"CGC", b"T");
        let h = haplotype(&c, &[&x]);
        let carrier = |s: usize, odd: Option<u8>| {
            let mut b = h[s..s + len].to_vec();
            if let Some(o) = odd {
                b[300 - s] = o;
            }
            read_q(&b, vec![Q; len], s as i64, &format!("{}M1I3D{}M", 300 - s, len - (300 - s) - 1))
        };
        let mut reads: Vec<ReadView> = (0..20).map(|i| read(&c, 240 + i, len, 240 + i as i64, "120M")).collect();
        reads.extend((0..10).map(|i| carrier(245 + i, None)));
        reads.extend((0..2).map(|i| carrier(250 + i, Some(b'C'))));
        let mut s = Site::build(x.clone(), &Candidates::default(), (0, c.clone()), &reads).unwrap();
        s.ref_base = haplotypes::RefBaseRule::Partial;
        let got: Vec<Call> = reads.iter().map(|r| judge(&s, r, MIN_BQ, false).call).collect();
        assert!(got[30..].iter().all(|&g| g == Other), "REF-base option: {got:?}");
        settled += agrees_with_afresh(&s, &reads, "REF-base option");
        // 160 first scorings settled by V in the checks with V on, all at the beside-site indel's SNV
        assert!(settled > 80, "{settled} first scorings settled by V: too few to test its verdicts");
    }

    #[test]
    fn a_read_alike_in_bases_and_placement_is_called_on_the_kept_scoring_as_afresh() {
        // Reads alike in their bases (masked) and placement share their programmes' scores,
        // paths and alignments (decide::Scored); qualities above the floor, the aligner's
        // tags and the anchor asked are each read's own, and its call is as if judged afresh.
        let (c, ins, snv) = case_246();
        let rows = vec![ins.clone(), snv.clone()];
        let (h_ins, h_snv) = (haplotype(&c, &[&ins]), haplotype(&c, &[&snv]));
        let reads = [
            read(&h_ins, 220, 151, 220, "151M"),
            read(&h_ins, 225, 151, 225, "75M6I70M"),
            read(&h_snv, 221, 151, 221, "151M"),
            read(&c, 232, 151, 232, "151M"),
            read(&h_ins, 290, 60, 290, "10S50M"),
        ];
        let tags = [
            haplotypes::AlnTags { mapq: 60, best: Some(151), elsewhere: Some(40), nm: Some(0) },
            haplotypes::AlnTags { mapq: 0, best: Some(140), elsewhere: Some(140), nm: Some(2) },
        ];
        // with V on and with V off: V settles some reads before any programme runs, and its
        // scoring is the one kept for the reads alike
        let settled = super::graph::v_on_and_off(|off| {
            for target in [&ins, &snv] {
                let s = site(&c, target, &rows, 151);
                for (k, r) in reads.iter().enumerate() {
                    for ask in [false, true] {
                        let (_, kept) = decide::judge_kept(&s, r, MIN_BQ, ask, None);
                        let kept = kept.expect("the graph scorer keeps its scoring");
                        for (t, &tag) in tags.iter().enumerate() {
                            // the same bases and placement, other qualities (none below the floor)
                            let mut other = r.clone().tagged(tag);
                            for (i, q) in other.quals.iter_mut().enumerate() {
                                *q = if i % 3 == 0 { 25 } else { 41 };
                            }
                            assert_eq!(other.placed_alone(), r.placed_alone(), "read {k}: alike");
                            let afresh = judge(&s, &other, MIN_BQ, ask);
                            let (on_kept, _) = decide::judge_kept(&s, &other, MIN_BQ, ask, Some(kept.clone()));
                            assert_eq!(format!("{afresh:?}"), format!("{on_kept:?}"), "read {k}, tags {t}, anchor asked {ask}, V off {off}");
                        }
                    }
                }
            }
        });
        // 30 first scorings settled by V here, all at the SNV's site
        assert!(settled >= 15, "{settled} first scorings settled by V: too few to test its verdicts");
    }

    #[test]
    fn a_carrier_of_both_in_cis_is_alt_at_both_rows() {
        use Call::*;
        let (c, ins, snv) = case_246();
        let rows = vec![ins.clone(), snv.clone()];
        let both = haplotype(&c, &[&ins, &snv]);
        let reads = vec![
            read(&both, 220, 151, 220, "151M"),
            read(&both, 230, 151, 230, "70M6I75M"),
            read(&c, 222, 151, 222, "151M"),
            read(&c, 232, 151, 232, "151M"),
        ];
        assert_eq!(calls(&c, &rows, &ins, &reads), vec![Alt, Alt, Ref, Ref], "insertion row");
        assert_eq!(calls(&c, &rows, &snv, &reads), vec![Alt, Alt, Ref, Ref], "SNV row");
    }

    #[test]
    fn a_compound_het_counts_each_rows_own_carriers_and_the_others_as_other() {
        use Call::*;
        let c = contig(23, 299, b"AC");
        let (ins1, ins2) = (row(300, "A", "AGT"), row(300, "A", "ATTA"));
        let rows = vec![ins1.clone(), ins2.clone()];
        let (h1, h2) = (haplotype(&c, &[&ins1]), haplotype(&c, &[&ins2]));
        let reads = vec![
            read(&h1, 220, 151, 220, "80M2I69M"),
            read(&h1, 230, 151, 230, "151M"),
            read(&h2, 221, 151, 221, "79M3I69M"),
            read(&h2, 231, 151, 231, "151M"),
            read(&c, 225, 151, 225, "151M"),
        ];
        assert_eq!(calls(&c, &rows, &ins1, &reads), vec![Alt, Alt, Other, Other, Ref], "ins1");
        assert_eq!(calls(&c, &rows, &ins2, &reads), vec![Other, Other, Alt, Alt, Ref], "ins2");
    }

    #[test]
    fn a_read_one_repeat_unit_off_is_partial_evidence() {
        // Another length of the repeat is another allele: partial evidence, never REF or ALT.
        // G anchor at 299, (CA)x8 at 300..316, then a T.
        let c = contig(37, 297, b"TTGCACACACACACACACAT");
        let ins = row(300, "G", "GCA");
        let two_units = row(300, "G", "GCACA"); // not listed: the read's own allele
        let (h_off, h_alt) = (haplotype(&c, &[&two_units]), haplotype(&c, &[&ins]));
        let reads = vec![
            read(&h_off, 220, 151, 220, "80M4I67M"),
            read(&h_alt, 222, 151, 222, "78M2I71M"),
            read(&c, 224, 151, 224, "151M"),
        ];
        assert_eq!(calls(&c, std::slice::from_ref(&ins), &ins, &reads), vec![Call::Other, Call::Alt, Call::Ref]);
    }

    #[test]
    fn a_read_ending_before_the_telling_base_is_depth_only() {
        // A anchor at 299, T x6 at 300..306, then G (the telling base) at 306.
        let c = contig(41, 298, b"CATTTTTTG");
        let ins = row(300, "A", "AT");
        let h_alt = haplotype(&c, &[&ins]);
        let reads = vec![
            read(&c, 152, 151, 152, "151M"), // last base at 302, inside the run
            read(&h_alt, 153, 151, 153, "151M"),
            read(&c, 230, 151, 230, "151M"),
        ];
        assert_eq!(calls(&c, std::slice::from_ref(&ins), &ins, &reads), vec![Call::Depth, Call::Depth, Call::Ref]);
    }

    #[test]
    fn a_masked_telling_base_is_depth_only() {
        use Call::*;
        let c = contig(53, 299, b"GAT");
        let snv = row(301, "A", "C");
        let h_alt = haplotype(&c, &[&snv]);
        let mut with_n = h_alt[225..376].to_vec();
        with_n[300 - 225] = b'N';
        let q2: Vec<u8> = (0..151).map(|i| if i == 300 - 226 { 2 } else { Q }).collect();
        let reads = vec![
            read_q(&with_n, vec![Q; 151], 225, "151M"),
            read_q(&h_alt[226..377], q2, 226, "151M"),
            read(&h_alt, 227, 151, 227, "151M"),
            read(&c, 228, 151, 228, "151M"),
        ];
        assert_eq!(calls(&c, std::slice::from_ref(&snv), &snv, &reads), vec![Depth, Depth, Alt, Ref]);
    }

    #[test]
    fn a_linked_variant_never_credits_a_read_blind_at_x() {
        use Call::*;
        let c = contig(61, 299, b"GAT");
        let snv = row(301, "A", "C"); // X at 0-based 300
        let linked = row(251, &(c[250] as char).to_string(), if c[250] == b'G' { "T" } else { "G" });
        let rows = vec![linked.clone(), snv.clone()];
        let h = haplotype(&c, &[&linked, &snv]);
        let mut blind = h[200..351].to_vec();
        blind[300 - 200] = b'N';
        let reads = vec![
            read_q(&blind, vec![Q; 151], 200, "151M"),
            read(&h, 210, 151, 210, "151M"),
            read(&c, 220, 151, 220, "151M"),
        ];
        assert_eq!(calls(&c, &rows, &snv, &reads), vec![Depth, Alt, Ref]);
        // The linked row itself is read by all three.
        assert_eq!(calls(&c, &rows, &linked, &reads), vec![Alt, Alt, Ref]);
    }

    #[test]
    fn the_reads_spelling_of_a_listed_neighbour_with_the_row_is_theirs() {
        use Call::*;
        // The guard's other alleles at the insertion, spelled over its window: the
        // insertion with the SNV beside it (the cis carriers), and REF with the SNV (the
        // SNV's carriers). Each is a listed row's haplotype, never another allele: no state.
        let (c, ins, snv) = case_246();
        let (lo, hi) = (296usize, 304usize);
        let window = |h: &[u8], extra: usize| Row::new(lo as i64, &c[lo..hi], &h[lo..hi + extra]);
        let (both, h_snv) = (haplotype(&c, &[&ins, &snv]), haplotype(&c, &[&snv]));
        let candidates = Candidates {
            listed: vec![snv.clone()],
            discovered: vec![window(&both, 6), window(&h_snv, 0)],
            ..Candidates::default()
        };
        let reads = [read(&both, 220, 151, 220, "151M"), read(&h_snv, 221, 151, 221, "151M"), read(&c, 222, 151, 222, "151M")];
        let s = Site::build(ins.clone(), &candidates, (0, c.clone()), &reads).unwrap();
        let got: Vec<Call> = reads.iter().map(|r| judge(&s, r, MIN_BQ, false).call).collect();
        assert_eq!(got, vec![Alt, Ref, Ref]);
    }

    #[test]
    fn an_snv_in_a_repeat_is_read_beside_a_listed_expansion_on_either_side_of_it() {
        // G anchor at 299, (CA)x8 at 300..316, then T. X: unit 5's A. A listed one-unit
        // expansion (or contraction) sits left-aligned at the anchor; a molecule may carry
        // it after X's unit instead, the same row on the reference, another sequence with X.
        let c = contig(37, 299, b"GCACACACACACACACAT");
        let x = row(310, "A", "G");
        for (ctx, right_of_x) in
            [(row(300, "G", "GCA"), Row::new(315, b"A", b"ACA")), (row(300, "GCA", "G"), Row::new(313, b"ACA", b"A"))]
        {
            let s = site(&c, &x, std::slice::from_ref(&ctx), 151);
            for placed in [&ctx, &right_of_x] {
                let h = haplotype(&c, &[placed, &x]);
                let r = read(&h, 230, 151, 230, "151M");
                assert_eq!(judge(&s, &r, MIN_BQ, false).call, Call::Alt, "X beside {placed:?}: its bases say G at X");
            }
        }
    }

    #[test]
    #[ignore = "open: a junk clip next to X is absorbed through an insertion (a junk base \
                aligned, the rest inserted at one a base, X's base with it), which no end-gap \
                charge reaches; see the step 3 fix-round report"]
    fn a_junk_end_never_absorbs_x() {
        // A 40-base junk clip before the bases carrying X, two bases into them: the junk
        // should cost as much as mismatches would, so it cannot take X's base along.
        let c = random_seq(600, 3);
        let x = Row::new(301, &c[301..302], if c[301] == b'A' { b"C" } else { b"A" });
        let s = site(&c, &x, &[], 140);
        let h = haplotype(&c, &[&x]);
        let seq = [&random_seq(40, 77)[..], &h[299..399]].concat();
        let r = read_q(&seq, vec![Q; 140], 299, "40S100M");
        assert_eq!(judge(&s, &r, MIN_BQ, false).call, Call::Alt);
    }

    #[test]
    fn an_mnp_alt_call_needs_every_changed_base_read() {
        use Call::*;
        let c = random_seq(600, 5);
        let other = |b: u8| if b == b'A' { b'C' } else { b'A' };
        let alt: Vec<u8> = c[300..303].iter().map(|&b| other(b)).collect();
        let mnp = Row::new(300, &c[300..303], &alt);
        let h = haplotype(&c, &[&mnp]);
        let reads = vec![
            read(&h, 250, 100, 250, "100M"), // the whole MNP
            read(&h, 201, 100, 201, "100M"), // ends on its first base
            read(&c, 201, 100, 201, "100M"), // REF, ends on its first base
            read(&c, 250, 100, 250, "100M"),
        ];
        assert_eq!(calls(&c, std::slice::from_ref(&mnp), &mnp, &reads), vec![Alt, Depth, Depth, Ref]);
    }

    #[test]
    fn a_call_rests_on_the_quality_of_the_bases_that_decided_it() {
        let c = random_seq(600, 5);
        let alt = if c[299] == b'A' { "C" } else { "A" };
        let snv = row(300, &(c[299] as char).to_string(), alt);
        let h_alt = haplotype(&c, &[&snv]);
        let mut quals = vec![Q; 151];
        quals[299 - 220] = 25;
        quals[10] = 21; // a base both haplotypes read alike
        let carrier = read_q(&h_alt[220..371], quals, 220, "151M");
        let s = site(&c, &snv, &[], 151);
        let v = judge(&s, &carrier, MIN_BQ, false);
        assert_eq!((v.call, v.qual), (Call::Alt, 25));
    }

    /// A 113-base deletion after the anchor at 0-based 250 on a random contig.
    fn long_deletion() -> (Vec<u8>, Row) {
        let c = random_seq(700, 83);
        let del = Row::new(250, &c[250..364], &c[250..251]);
        (c, del)
    }

    #[test]
    fn a_substitution_inside_a_deletions_bases_is_a_context_on_refs_side() {
        use Call::*;
        // A listed SNV 86 bases into the deleted bases: REF's bases can carry it, X's
        // never hold them. Reads over the anchor short of it are REF, whatever it is.
        let (c, del) = long_deletion();
        let other = |b: u8| if b == b'A' { b'C' } else { b'A' };
        let snv = Row::new(336, &c[336..337], &[other(c[336])]);
        let rows = vec![del.clone(), snv.clone()];
        let (h_del, h_snv) = (haplotype(&c, &[&del]), haplotype(&c, &[&snv]));
        let reads = vec![
            read(&c, 180, 100, 180, "100M"),     // REF over the anchor, short of the SNV
            read(&c, 200, 100, 200, "100M"),
            read(&h_snv, 240, 100, 240, "100M"), // REF's bases with the SNV, over the anchor
            read(&h_del, 180, 100, 180, "71M113D29M"),
        ];
        assert_eq!(calls(&c, &rows, &del, &reads), vec![Ref, Ref, Ref, Alt], "the deletion's row");
        assert_eq!(calls(&c, &rows, &snv, &reads[2..]), vec![Alt, Other], "the SNV's row: the deletion is another allele there");
    }

    #[test]
    fn a_substitution_in_a_deletions_window_stays_another_allele() {
        use Call::*;
        // A 20-base deletion's bases are all its window (RJ-5), and a long deletion's first
        // bases its junction's (RJ-24): a listed SNV there is another allele, so a read over
        // the anchor carrying it is partial evidence; one short of it shows REF.
        let c = random_seq(700, 89);
        let other = |b: u8| if b == b'A' { b'C' } else { b'A' };
        let short = Row::new(250, &c[250..271], &c[250..251]);
        let (_, long) = long_deletion();
        let c_long = long_deletion().0;
        for (c, del, at, cig) in [(&c, &short, 262usize, "71M20D29M"), (&c_long, &long, 253, "71M113D29M")] {
            let snv = Row::new(at as i64, &c[at..=at], &[other(c[at])]);
            let rows = vec![del.clone(), snv.clone()];
            let (h_del, h_snv) = (haplotype(c, &[del]), haplotype(c, &[&snv]));
            let reads = vec![
                read(c, at - 100, 100, (at - 100) as i64, "100M"), // over the anchor, ends before the SNV
                read(&h_snv, 200, 100, 200, "100M"),
                read(&h_del, 180, 100, 180, cig),
            ];
            assert_eq!(calls(c, &rows, del, &reads), vec![Ref, Other, Alt], "SNV at {at}");
        }
    }

    #[test]
    fn a_long_deletion_starting_within_a_reads_reach_is_a_context() {
        use Call::*;
        // X: a 1-base deletion in an A run at 300; a listed 113-base deletion from 16 bases
        // on, its bases running past any read's reach of X. A read over X carrying the long
        // deletion fits REF (or X) with it, and is judged by its bases at X.
        let c = contig(97, 299, b"GAAAAAC");
        let x = Row::new(299, b"GA", b"G");
        let long = Row::new(316, &c[316..430], &c[316..317]);
        let rows = vec![x.clone(), long.clone()];
        let (h_ref, h_alt) = (haplotype(&c, &[&long]), haplotype(&c, &[&x, &long]));
        let reads = vec![
            read(&h_ref, 250, 100, 250, "67M113D33M"),
            read(&h_alt, 250, 100, 250, "50M1D16M113D34M"),
            read(&c, 251, 100, 251, "100M"),
        ];
        assert_eq!(calls(&c, &rows, &x, &reads), vec![Ref, Alt, Ref]);
    }

    #[test]
    fn a_tie_with_another_allele_the_read_never_reaches_is_no_evidence_of_it() {
        use Call::*;
        // A listed 60-base deletion from 80 bases into X's deleted bases to past X's end:
        // another allele at X's site. A REF read over X's anchor ending before it starts
        // reads nothing that tells REF from it: REF, X beaten. A read carrying it is it.
        let (c, del) = long_deletion();
        let sib = Row::new(330, &c[330..391], &c[330..331]);
        let rows = vec![del.clone(), sib.clone()];
        let (h_del, h_sib) = (haplotype(&c, &[&del]), haplotype(&c, &[&sib]));
        let reads = vec![
            read(&c, 180, 100, 180, "100M"),
            read(&c, 220, 100, 220, "100M"),
            read(&h_sib, 240, 100, 240, "91M60D9M"),
            read(&h_del, 180, 100, 180, "71M113D29M"),
        ];
        assert_eq!(calls(&c, &rows, &del, &reads), vec![Ref, Ref, Other, Alt]);
    }

    #[test]
    fn an_mnp_carrier_with_a_changed_base_below_the_quality_floor_is_alt() {
        use Call::*;
        // Every changed base covered, one below --min-baseq: the confident one decides,
        // as an MNP read with a differing base below the floor counts ALT under the rules
        // (RJ-25). A read short of a changed base stays depth only.
        let c = random_seq(600, 5);
        let other = |b: u8| if b == b'A' { b'C' } else { b'A' };
        let alt: Vec<u8> = c[300..302].iter().map(|&b| other(b)).collect();
        let mnp = Row::new(300, &c[300..302], &alt);
        let h = haplotype(&c, &[&mnp]);
        let low = |i: usize| -> Vec<u8> { (0..100).map(|k| if k == i { 2 } else { Q }).collect() };
        let reads = [
            read_q(&h[250..350], low(51), 250, "100M"), // the second changed base low
            read_q(&h[250..350], low(50), 250, "100M"), // the first
            read_q(&c[250..350], low(51), 250, "100M"), // REF, the second low
            read_q(&h[250..350], vec![Q; 100], 250, "100M"),
            read(&h, 201, 100, 201, "100M"), // ends on the first changed base
        ];
        let s = site(&c, &mnp, &[], 100);
        let got: Vec<(Call, bool)> = reads.iter().map(|r| judge(&s, r, MIN_BQ, false)).map(|v| (v.call, v.confirmed)).collect();
        assert_eq!(got, vec![(Alt, false), (Alt, false), (Ref, false), (Alt, true), (Depth, false)]);
    }

    #[test]
    fn a_change_another_allele_carries_beside_x_is_a_context_of_every_state() {
        use Call::*;
        // X: an MNP at 300-301. An allele the reads show over 298-305 (the guard's), with
        // X's second base, REF's first and a change at 304 beside X: another allele at X's
        // site. X's carriers carrying the change at 304 too are X's; the allele's own
        // carriers are another allele.
        let c = random_seq(600, 29);
        let other = |b: u8| if b == b'A' { b'C' } else { b'A' };
        let x = Row::new(300, &c[300..302], &[other(c[300]), other(c[301])]);
        let mut spelled = c[298..306].to_vec();
        spelled[3] = other(c[301]);
        spelled[6] = other(c[304]);
        let allele = Row::new(298, &c[298..306], &spelled);
        let beside = Row::new(304, &c[304..305], &[other(c[304])]);
        let candidates = Candidates { discovered: vec![allele.clone()], ..Candidates::default() };
        let (h_x, h_allele) = (haplotype(&c, &[&x, &beside]), haplotype(&c, &[&allele]));
        let reads = [read(&h_x, 250, 100, 250, "100M"), read(&h_allele, 251, 100, 251, "100M"), read(&c, 252, 100, 252, "100M")];
        let s = Site::build(x, &candidates, (0, c.clone()), &reads).unwrap();
        let got: Vec<Call> = reads.iter().map(|r| judge(&s, r, MIN_BQ, false).call).collect();
        assert_eq!(got, vec![Alt, Other, Ref]);
    }

    #[test]
    fn an_snvs_carriers_include_a_listed_mnv_holding_its_change() {
        use Call::*;
        // An SNV at 300 and a listed MNV over 300-301 with the SNV's base at 300. At the
        // SNV's row a read carrying the MNV carries its change: ALT, and it spells the MNV
        // whole. At the MNV's row a read carrying the SNV alone is another allele.
        let c = random_seq(600, 31);
        let other = |b: u8| if b == b'A' { b'C' } else { b'A' };
        let snv = Row::new(300, &c[300..301], &[other(c[300])]);
        let mnv = Row::new(300, &c[300..302], &[other(c[300]), other(c[301])]);
        let rows = vec![snv.clone(), mnv.clone()];
        let (h_snv, h_mnv) = (haplotype(&c, &[&snv]), haplotype(&c, &[&mnv]));
        let reads = vec![
            read(&h_mnv, 250, 100, 250, "100M"),
            read(&h_snv, 251, 100, 251, "100M"),
            read(&c, 252, 100, 252, "100M"),
            read(&h_mnv, 201, 100, 201, "100M"), // ends on the SNV's base: the SNV or the MNV
        ];
        assert_eq!(calls(&c, &rows, &snv, &reads), vec![Alt, Alt, Ref, Alt], "the SNV's row");
        assert_eq!(calls(&c, &rows, &mnv, &reads), vec![Alt, Other, Ref, Other], "the MNV's row");
        let s = site(&c, &snv, &rows, 100);
        let spells: Vec<u32> = reads.iter().map(|r| judge(&s, r, MIN_BQ, false).spells).collect();
        assert_eq!(spells, vec![1, 0, 0, 0], "only the read showing the MNV's second base spells it");
    }

    /// Calls on `x`'s site with the guard's background kept by `bg`.
    fn calls_backed(contig: &[u8], x: &Row, candidates: &Candidates, reads: &[ReadView], bg: haplotypes::BackgroundRule) -> Vec<Call> {
        let s = Site::build_backed(
            x.clone(),
            candidates,
            (0, contig.to_vec()),
            reads,
            haplotypes::other_option().rule,
            bg,
        )
        .unwrap();
        reads.iter().map(|r| judge(&s, r, MIN_BQ, false).call).collect()
    }

    #[test]
    fn a_background_change_respelling_the_rows_allele_is_left_out() {
        use haplotypes::BackgroundRule::{AsIs, Respell};
        use Call::*;
        // chr5:44868216 A>AT (#246 arm): with the guard's recurring T deletion two bases on
        // as a context, X spells the SNV haplotype (REF at X's row) exactly, so its reads
        // tie between X and REF. Left out, they are REF; the insertion's carriers stay ALT.
        let (c, x, listed, deletion) = haplotypes::tests::respelt_insertion();
        let h_snv = haplotype(&c, &[&listed[0], &listed[1], &listed[2]]);
        let h_ins = haplotype(&c, &[&listed[0], &x, &listed[2]]);
        let reads = vec![
            read(&h_snv, 250, 100, 250, "100M"),
            read(&h_snv, 256, 100, 256, "100M"),
            read(&h_ins, 250, 100, 250, "54M1I45M"),
            read(&h_ins, 257, 100, 257, "47M1I52M"),
        ];
        let candidates = Candidates { listed, background: vec![deletion], ..Candidates::default() };
        assert_eq!(calls_backed(&c, &x, &candidates, &reads, AsIs), vec![Depth, Depth, Alt, Alt]);
        assert_eq!(calls_backed(&c, &x, &candidates, &reads, Respell), vec![Ref, Ref, Alt, Alt]);
    }

    #[test]
    fn background_indels_spelling_a_carrier_together_are_left_out() {
        use haplotypes::BackgroundRule::{AsIs, Respell};
        use Call::*;
        // chr16:23024630 TA>AC (HG002): the carriers hold X with a 6 bp deletion beside
        // it, written as the guard's recurring 7 bp deletion and an inserted C. REF with
        // both spells a carrier exactly, so it scores REF. Left out, the carriers are X's
        // (X with a phased deletion beside it); REF's reads stay REF.
        let (c, x, carrier, background) = haplotypes::tests::split_carrier();
        let h = haplotype(&c, &[&carrier]);
        let reads = vec![
            read(&h, 240, 100, 240, "53M6D47M"),
            read(&h, 246, 100, 246, "47M6D53M"),
            read(&c, 241, 100, 241, "100M"),
        ];
        let candidates = Candidates { background: background.to_vec(), ..Candidates::default() };
        assert_eq!(calls_backed(&c, &x, &candidates, &reads, AsIs), vec![Ref, Ref, Ref]);
        assert_eq!(calls_backed(&c, &x, &candidates, &reads, Respell), vec![Alt, Alt, Ref]);
    }

    #[test]
    fn a_mask_on_a_duplications_one_telling_base_stays() {
        use haplotypes::BackgroundRule::{AsIs, Respell};
        use Call::*;
        // A 36 bp duplication differing from the bases it copies at one base, which the
        // guard masks (FLT3 ITD, gate set): a carrier ending 25 bases into it reads as REF
        // with the base masked, so it ties. The refinement keeps the mask: its reads cannot
        // be told from a germline SNP's whose haplotype reads as the insertion over a short
        // read, which never counts ALT (decided).
        let (c, x, telling) = haplotypes::tests::respelt_duplication();
        let h = haplotype(&c, &[&x]);
        let reads = vec![read(&h, 226, 100, 226, "100M"), read(&c, 226, 100, 226, "100M")];
        let candidates = Candidates { masked: vec![telling], ..Candidates::default() };
        assert_eq!(calls_backed(&c, &x, &candidates, &reads, AsIs), vec![Depth, Ref]);
        assert_eq!(calls_backed(&c, &x, &candidates, &reads, Respell), vec![Depth, Ref]);
    }

    #[test]
    fn a_germline_change_the_reads_need_stays_though_it_respells_over_a_read() {
        use haplotypes::BackgroundRule::{AsIs, Respell};
        use Call::*;
        // #278's shape: X deletes one G of GGG before eight Cs; every molecule carries a
        // germline C at the run's last G (the guard's background). With REF it reads as X
        // over a read ending in the Cs, but the REF molecules need it: without it they are
        // depth only. Kept, they are REF.
        let c = contig(91, 296, b"ACAGCGGGCCCCCCCCAGGG");
        let x = Row::new(300, b"CG", b"C");
        let germ = Row::new(303, b"G", b"C");
        let h = haplotype(&c, &[&germ]);
        let reads: Vec<ReadView> = (0..20).map(|i| read(&h, 240 + i, 100, 240 + i as i64, "100M")).collect();
        let candidates = Candidates { background: vec![germ], ..Candidates::default() };
        let want = vec![Ref; 20];
        assert_eq!(calls_backed(&c, &x, &candidates, &reads, AsIs), want);
        assert_eq!(calls_backed(&c, &x, &candidates, &reads, Respell), want);
    }

    #[test]
    fn a_read_carrying_some_of_an_mnvs_changes_but_not_all_is_another_allele() {
        use Call::*;
        // A read whose bases carry some of a substitution's changes and REF's bases at the
        // others is another allele (RJ-28), whichever of REF and X its margin favours: one
        // change of three (REF by a base), two of three (X by a base), one of two (a tie).
        // A changed base below --min-baseq weighs nothing, as before.
        let c = random_seq(600, 5);
        let other = |b: u8| if b == b'A' { b'C' } else { b'A' };
        let alt: Vec<u8> = c[300..303].iter().map(|&b| other(b)).collect();
        let carrying = |k: &[usize]| {
            let mut h = c.clone();
            for &i in k {
                h[300 + i] = alt[i];
            }
            h
        };
        let tnp = Row::new(300, &c[300..303], &alt);
        let low = |i: usize| -> Vec<u8> { (0..100).map(|k| if k == i { 2 } else { Q }).collect() };
        let reads = vec![
            read(&carrying(&[2]), 250, 100, 250, "100M"),
            read(&carrying(&[0]), 251, 100, 251, "100M"),
            read(&carrying(&[0, 1]), 252, 100, 252, "100M"),
            read(&carrying(&[0, 1, 2]), 253, 100, 253, "100M"),
            read(&c, 254, 100, 254, "100M"),
            read_q(&carrying(&[0])[250..350], low(50), 250, "100M"), // the change unread: REF
        ];
        assert_eq!(calls(&c, std::slice::from_ref(&tnp), &tnp, &reads), vec![Other, Other, Other, Alt, Ref, Ref], "TNP");
        let dnp = Row::new(300, &c[300..302], &alt[..2]);
        let reads = vec![
            read(&carrying(&[1]), 250, 100, 250, "100M"),
            read(&carrying(&[0]), 251, 100, 251, "100M"),
            read(&carrying(&[0, 1]), 252, 100, 252, "100M"),
            read(&c, 253, 100, 253, "100M"),
        ];
        assert_eq!(calls(&c, std::slice::from_ref(&dnp), &dnp, &reads), vec![Other, Other, Alt, Ref], "DNP");
    }

    #[test]
    #[ignore = "open: X with a listed change on its inserted copy is no candidate, so such a read \
                is REF by a base; as a candidate it cost 23 true-REF reads at HG002's 1 kb+ \
                insertions (truth v2db) and 23 on the gate set (oracle v3)"]
    fn a_listed_snv_inside_a_tandem_duplications_copied_bases_may_lie_on_either_copy() {
        use Call::*;
        // X: a 26 bp tandem duplication after 0-based 299, copying 300..326; a listed SNV 13
        // bases into the copied bases (0-based 313). X's molecules may carry it on either
        // copy: a read ending 20 bases past the anchor with the SNV's base reads as REF with
        // it and as X with it on the inserted copy alike, depth only. Reads past the copy
        // tell them apart.
        let c = random_seq(600, 71);
        let unit = c[300..326].to_vec();
        let x = Row::new(299, &c[299..300], &[&c[299..300], &unit[..]].concat());
        let alt = if c[313] == b'C' { b'G' } else { b'C' };
        let snv = Row::new(313, &c[313..314], &[alt]);
        let mut on_copy = unit.clone();
        on_copy[13] = alt;
        let x_copy = Row::new(299, &c[299..300], &[&c[299..300], &on_copy[..]].concat());
        let (h_snv, h_copy, h_orig) = (haplotype(&c, &[&snv]), haplotype(&c, &[&x_copy]), haplotype(&c, &[&x, &snv]));
        let reads = vec![
            read(&h_snv, 220, 100, 220, "100M"),
            read(&h_copy, 220, 100, 220, "100M"),
            read(&h_snv, 250, 100, 250, "100M"),
            read(&h_copy, 250, 100, 250, "50M26I24M"),
            read(&h_orig, 250, 100, 250, "50M26I24M"),
            read(&c, 250, 100, 250, "100M"),
        ];
        assert_eq!(calls(&c, &[x.clone(), snv], &x, &reads), vec![Depth, Depth, Ref, Alt, Alt, Ref]);
    }

    #[test]
    fn a_guard_indel_with_which_ref_reads_as_x_is_left_out_where_no_read_needs_it() {
        use haplotypes::BackgroundRule::AsIs;
        use Call::*;
        // AGCA>TGCT between a (GCT)3 run and a (GCA)20 run: X's ALT is (GCT)5 (GCA)20. The
        // guard's recurring indels there are two GCT units more in the first run and one GCA
        // unit more before X. REF with the GCT units is (GCT)5 (GCA)22: X's ALT over every
        // read ending inside the GCA run, so as a context it ties X's carriers with REF. No
        // read needs it for its call: it is left out, and X's carriers are X's. The GCA unit
        // spells no candidate and stays.
        let mut motif = b"GCGCCAGTTTGCTGCTGCTGCAGCA".to_vec();
        motif.extend(b"GCA".repeat(20));
        motif.extend(b"AGAGACTAGCCCC");
        let c = contig(53, 260, &motif);
        let x = row(282, "AGCA", "TGCT");
        let (units, unit) = (Row::new(268, b"T", b"TTGCTGC"), Row::new(278, b"T", b"TGCA"));
        let h_x = haplotype(&c, &[&x]);
        let mut reads: Vec<ReadView> = (226..236).map(|s| read(&h_x, s, 100, s as i64, "100M")).collect();
        reads.extend((228..238).map(|s| read(&c, s, 100, s as i64, "100M")));
        let candidates = Candidates { background: vec![units, unit], ..Candidates::default() };
        assert_eq!(calls_backed(&c, &x, &candidates, &reads, AsIs), [vec![Alt; 10], vec![Ref; 10]].concat());
    }

    #[test]
    fn a_read_tying_ref_with_another_allele_it_writes_its_own_indel_across_is_ref() {
        use Call::*;
        // X: a T inserted in a TT run (after 0-based 300). A listed 33 bp deletion from
        // 0-based 261 whose bases repeat their first seven after them: placed right, it
        // ends at X's anchor, so it is another allele at X's site. A read REF at X with an
        // unlisted 11 bp deletion ending 9 bases before X, starting inside the listed deletion's
        // bases, fits REF and that allele about as badly (each wants an indel of its own):
        // REF where X is beaten, never evidence of the deletion. A read carrying the
        // deletion itself is that allele.
        let c = contig(59, 261, b"CAGAGAACAAAAGAAAGAAAGATTTTCTTACTTCAGAGAATTCTTTGCCACGTATTTCTAGC");
        let x = row(301, "A", "AT");
        let del = Row::new(260, &c[260..294], &c[260..261]);
        let rows = vec![x.clone(), del.clone()];
        let own = [&c[275..281], &c[292..386]].concat();
        let h_del = haplotype(&c, &[&del]);
        let reads = vec![
            read_q(&own, vec![Q; 100], 275, "6M11D94M"),
            read(&c, 240, 100, 240, "100M"),
            read(&h_del, 200, 100, 200, "61M33D39M"),
        ];
        assert_eq!(calls(&c, &rows, &x, &reads), vec![Ref, Ref, Other]);
    }

    #[test]
    fn a_covered_telling_base_read_as_neither_allele_is_another_allele_under_the_switch() {
        use haplotypes::NeitherRule::{Margin, Other as Neither};
        use Call::*;
        // CCG>TTA-like: a read with a confident third base at one of X's changed bases and
        // REF's at the others is REF by a base under the margin (the default), and another
        // allele when the switch says such a base makes it one. X's carriers with a third
        // base are depth only under the margin. A delins likewise at REF's telling bases.
        let c = random_seq(600, 5);
        let other = |b: u8| if b == b'A' { b'C' } else { b'A' };
        let alt: Vec<u8> = c[300..303].iter().map(|&b| other(b)).collect();
        let third = |b: u8, a: u8| *b"ACGT".iter().find(|&&t| t != b && t != a).unwrap();
        let with = |h: &[u8], i: usize| {
            let mut h = h.to_vec();
            h[300 + i] = third(c[300 + i], alt[i]);
            h
        };
        let calls_under = |x: &Row, reads: &[ReadView], rule| {
            let mut s = site(&c, x, &[], 100);
            s.neither = rule;
            reads.iter().map(|r| judge(&s, r, MIN_BQ, false).call).collect::<Vec<_>>()
        };
        let tnp = Row::new(300, &c[300..303], &alt);
        let h_x = haplotype(&c, &[&tnp]);
        let reads = vec![
            read(&with(&c, 1), 250, 100, 250, "100M"),
            read(&with(&h_x, 1), 251, 100, 251, "100M"),
            read(&c, 252, 100, 252, "100M"),
            read(&h_x, 253, 100, 253, "100M"),
        ];
        assert_eq!(calls_under(&tnp, &reads, Margin), vec![Ref, Depth, Ref, Alt], "the margin");
        assert_eq!(calls_under(&tnp, &reads, Neither), vec![Other, Other, Ref, Alt], "the switch");
        let delins = Row::new(300, &c[300..304], b"GG");
        let h = haplotype(&c, &[&delins]);
        let reads = vec![read(&with(&c, 1), 250, 100, 250, "100M"), read(&c, 251, 100, 251, "100M"), read(&h, 252, 100, 252, "100M")];
        assert_eq!(calls_under(&delins, &reads, Margin), vec![Ref, Ref, Alt], "delins, the margin");
        assert_eq!(calls_under(&delins, &reads, Neither), vec![Other, Ref, Alt], "delins, the switch");
    }

    #[test]
    fn the_neither_switch_below_a_size_leaves_longer_alleles_to_the_margin() {
        use haplotypes::NeitherRule::{Below, Other as Neither};
        use Call::*;
        // A 4-base delins and a 24-base one (their size: the longer allele once the bases
        // both share at either end are set aside), each read by a REF read with a third base
        // at a REF telling base. Below 20 bases the switch makes the short one's read another
        // allele and leaves the long one's REF by the margin; at every size both move.
        let c = random_seq(600, 5);
        let other = |b: u8| if b == b'A' { b'C' } else { b'A' };
        let mut reread = c.clone();
        reread[302] = other(c[302]);
        let reads = [read(&reread, 250, 100, 250, "100M")];
        for (x, below_20, every) in [(Row::new(300, &c[300..304], b"GG"), Other, Other), (Row::new(300, &c[300..324], b"GG"), Ref, Other)] {
            let call = |rule| {
                let mut s = site(&c, &x, &[], 100);
                s.neither = rule;
                judge(&s, &reads[0], MIN_BQ, false).call
            };
            assert_eq!(call(Below(20)), below_20, "{} bases, other:20", x.ref_al.len());
            assert_eq!(call(Neither), every, "{} bases, other", x.ref_al.len());
        }
    }

    /// The calls of `reads` at `target` among `rows` on `contig` under an own-gap rule.
    fn calls_own_gap(contig: &[u8], rows: &[Row], target: &Row, reads: &[ReadView], rule: haplotypes::OwnGapRule) -> Vec<Call> {
        let l = reads.iter().map(ReadView::len).max().unwrap();
        let mut s = site(contig, target, rows, l);
        s.own_gap = rule;
        reads.iter().map(|r| judge(&s, r, MIN_BQ, false).call).collect()
    }

    #[test]
    fn under_the_general_own_gap_rule_a_read_beside_another_allele_by_its_own_indel_keeps_the_margins_call() {
        use haplotypes::OwnGapRule::{All, Others, Tie};
        use Call::*;
        // X a T inserted in a TT run (after 0-based 300), beside a listed 33 bp deletion
        // whose right placement ends at X's anchor (another allele at X's site). A read
        // with an unlisted 11 bp deletion inside the listed deletion's bases reaches that
        // allele only through its own gap at its change, and REF and X without one at
        // X's site. REF at X, it ties REF with that allele: REF under either rule (the
        // decided tie rule). Carrying X's T, X beats both: ALT under either. Alike where
        // the read begins two bases before its own gap (a read end), and where the bases
        // beside the gap are below --min-baseq.
        let c = contig(59, 261, b"CAGAGAACAAAAGAAAGAAAGATTTTCTTACTTCAGAGAATTCTTTGCCACGTATTTCTAGC");
        let x = row(301, "A", "AT");
        let del = Row::new(260, &c[260..294], &c[260..261]);
        let rows = vec![x.clone(), del.clone()];
        let hx = haplotype(&c, &[&x]);
        let low = |at: &[usize]| (0..100).map(|i| if at.contains(&i) { 5 } else { Q }).collect::<Vec<u8>>();
        let reads = vec![
            read_q(&[&c[275..281], &c[292..386]].concat(), vec![Q; 100], 275, "6M11D94M"),
            read_q(&[&c[279..281], &c[292..390]].concat(), vec![Q; 100], 279, "2M11D98M"),
            read_q(&[&c[275..281], &c[292..386]].concat(), low(&[4, 5, 6, 7]), 275, "6M11D94M"),
            read_q(&[&hx[275..281], &hx[292..386]].concat(), vec![Q; 100], 275, "6M11D9M1I84M"),
            read_q(&[&hx[279..281], &hx[292..390]].concat(), vec![Q; 100], 279, "2M11D9M1I88M"),
            read_q(&[&hx[275..281], &hx[292..386]].concat(), low(&[4, 5, 6, 7]), 275, "6M11D9M1I84M"),
        ];
        let want = vec![Ref, Ref, Ref, Alt, Alt, Alt];
        assert_eq!(calls_own_gap(&c, &rows, &x, &reads, All), want, "all");
        assert_eq!(calls_own_gap(&c, &rows, &x, &reads, Others), want, "others");
        assert_eq!(calls_own_gap(&c, &rows, &x, &reads, Tie), want, "tie");
    }

    #[test]
    fn under_the_general_own_gap_rule_a_read_writing_its_own_indel_at_x_carries_no_state() {
        use haplotypes::OwnGapRule::{All, Tie};
        use Call::*;
        // Unique sequence: an SNV whose base the read deletes, an MNV inside whose block it
        // inserts a base, a delins beside whose junction it deletes one: every state is
        // reached only through the read's own gap at X's change, so another allele. A read
        // deleting a base four bases from the SNV, outside its change, is a separate event
        // (RJ-8): REF. In a run: X one T inserted, a listed sibling of five; a read of every
        // other length (one to seven) is another allele (RJ-6), X's length ALT; alike for
        // deletions in a G run (X one G, the sibling three). Under either rule.
        let c = random_seq(600, 5);
        let other = |b: u8| if b == b'A' { b'C' } else { b'A' };
        let snv = Row::new(300, &c[300..301], &[other(c[300])]);
        let mnv = Row::new(300, &c[300..303], &c[300..303].iter().map(|&b| other(b)).collect::<Vec<_>>());
        let delins = Row::new(300, &c[300..304], b"GG");
        let hd = haplotype(&c, &[&delins]);
        let cases: Vec<(Row, ReadView, Call, &str)> = vec![
            (snv.clone(), read_q(&[&c[250..300], &c[301..351]].concat(), vec![Q; 100], 250, "50M1D50M"), Other, "SNV, its base deleted"),
            (snv.clone(), read_q(&[&c[250..304], &c[305..351]].concat(), vec![Q; 100], 250, "54M1D46M"), Ref, "SNV, a base four away deleted"),
            (mnv.clone(), read_q(&[&c[250..302], b"T".as_slice(), &c[302..349]].concat(), vec![Q; 100], 250, "52M1I47M"), Other, "MNV, a base inserted in its block"),
            (delins.clone(), read_q(&[&hd[250..302], &hd[303..351]].concat(), vec![Q; 100], 250, "52M1D48M"), Other, "delins, a base deleted at its junction"),
        ];
        for rule in [All, Tie] {
            for (x, r, want, what) in &cases {
                assert_eq!(calls_own_gap(&c, std::slice::from_ref(x), x, std::slice::from_ref(r), rule), vec![*want], "{what}, {rule:?}");
            }
        }
        let a = contig(61, 299, b"GCTTA");
        let x = row(301, "C", "CT");
        let sib = row(301, "C", "CTTTTT");
        let reads: Vec<ReadView> = (1..=7usize)
            .map(|n| {
                let h = [&a[..301], "T".repeat(n).as_bytes(), &a[301..]].concat();
                read_q(&h[220..320], vec![Q; 100], 220, &format!("81M{n}I{}M", 19 - n))
            })
            .collect();
        let want = vec![Alt, Other, Other, Other, Other, Other, Other];
        for rule in [All, Tie] {
            assert_eq!(calls_own_gap(&a, &[x.clone(), sib.clone()], &x, &reads, rule), want, "T run, {rule:?}");
        }
        let d = contig(62, 295, b"AGGGGGGGGC");
        let (xd, sd) = (row(296, "AG", "A"), row(296, "AGGG", "A"));
        let reads: Vec<ReadView> = (1..=5usize)
            .map(|n| read_q(&[&d[220..297], &d[297 + n..320 + n]].concat(), vec![Q; 100], 220, &format!("77M{n}D23M")))
            .collect();
        let want = vec![Alt, Other, Other, Other, Other];
        for rule in [All, Tie] {
            assert_eq!(calls_own_gap(&d, &[xd.clone(), sd.clone()], &xd, &reads, rule), want, "G run, {rule:?}");
        }
    }

    #[test]
    fn the_window_switch_moves_a_neither_base_only_where_both_alleles_reads_are_read_alike() {
        use haplotypes::NeitherRule::{Other as Neither, Window};
        use Call::*;
        // An MNV keeping its middle base: a REF read with a third base at the base it keeps
        // (the alleles agree there) stays REF under the window form, one at a base it changes
        // moves. A 24-base delins: a REF read with a third base two bases in (its junction
        // window) moves, one twelve bases in (bases X's molecules never hold) stays REF.
        // Every one moves under `other`.
        let c = random_seq(600, 5);
        let other = |b: u8| if b == b'A' { b'C' } else { b'A' };
        let third = |b: u8, a: u8| *b"ACGT".iter().find(|&&t| t != b && t != a).unwrap();
        let reread = |p: usize, b: u8| {
            let mut h = c.clone();
            h[p] = b;
            read(&h, 250, 100, 250, "100M")
        };
        let mnv = Row::new(300, &c[300..303], &[other(c[300]), c[301], other(c[302])]);
        let delins = Row::new(300, &c[300..324], b"GG");
        let cases = [
            (&mnv, reread(301, other(c[301])), Ref, "MNV, a kept base"),
            (&mnv, reread(302, third(c[302], other(c[302]))), Other, "MNV, a changed base"),
            (&delins, reread(302, other(c[302])), Other, "delins, its junction window"),
            (&delins, reread(312, other(c[312])), Ref, "delins, twelve bases in"),
        ];
        for (x, r, under_window, what) in cases {
            let call = |rule| {
                let mut s = site(&c, x, &[], 100);
                s.neither = rule;
                judge(&s, &r, MIN_BQ, false).call
            };
            assert_eq!(call(Window), under_window, "{what}, window");
            assert_eq!(call(Neither), Other, "{what}, other");
        }
    }

    #[test]
    fn the_recurrence_switch_moves_a_neither_base_only_where_other_reads_show_it() {
        use haplotypes::NeitherRule::Recur;
        use Call::*;
        // A TNP: three REF reads read the same third base at its second changed base, one
        // reads another third base at its third (alone). With one other read required, the
        // three are another allele and the lone one stays REF; with three required, all stay
        // REF by the margin.
        let c = random_seq(600, 5);
        let other = |b: u8| if b == b'A' { b'C' } else { b'A' };
        let alt: Vec<u8> = c[300..303].iter().map(|&b| other(b)).collect();
        let third = |b: u8, a: u8| *b"ACGT".iter().find(|&&t| t != b && t != a).unwrap();
        let tnp = Row::new(300, &c[300..303], &alt);
        let with = |i: usize| {
            let mut h = c.clone();
            h[300 + i] = third(c[300 + i], alt[i]);
            h
        };
        let mut reads: Vec<ReadView> = (0..3).map(|k| read(&with(1), 250 + k, 100, 250 + k as i64, "100M")).collect();
        reads.push(read(&with(2), 260, 100, 260, "100M"));
        reads.extend((0..4).map(|k| read(&c, 255 + k, 100, 255 + k as i64, "100M")));
        let calls_under = |rule| {
            let mut s = Site::build(tnp.clone(), &Candidates::default(), (0, c.clone()), &reads).unwrap();
            s.neither = rule;
            reads.iter().map(|r| judge(&s, r, MIN_BQ, false).call).collect::<Vec<_>>()
        };
        assert_eq!(calls_under(Recur(1)), [vec![Other; 3], vec![Ref; 5]].concat(), "one other read");
        assert_eq!(calls_under(Recur(3)), vec![Ref; 8], "three other reads");
    }

    #[test]
    fn an_allele_meeting_an_insertions_point_is_at_its_site() {
        use Call::*;
        // A listed 33 bp deletion whose right placement ends exactly where X inserts its T
        // (item 6's shape), another insertion at X's anchor, X's insertion behind a
        // substituted anchor, and a delins removing bases that replaces X's anchor: each
        // meets X's site by its placements, so its carriers are another allele.
        let c = contig(59, 261, b"CAGAGAACAAAAGAAAGAAAGATTTTCTTACTTCAGAGAATTCTTTGCCACGTATTTCTAGC");
        let x = row(301, "A", "AT");
        let del = Row::new(260, &c[260..294], &c[260..261]);
        let short = Row::new(297, &c[297..301], b"G");
        let cases: [(Row, &str); 4] =
            [(del.clone(), "61M33D39M"), (row(301, "A", "AG"), "61M1I38M"), (row(301, "A", "CT"), "61M1I38M"), (short, "57M3D43M")];
        for (allele, cig) in cases {
            let h = haplotype(&c, &[&allele]);
            let from = if allele == del { 200 } else { 240 };
            let reads = vec![read(&h, from, 100, from as i64, cig), read(&c, 240, 100, 240, "100M")];
            let candidates = Candidates { listed: vec![allele.clone()], ..Candidates::default() };
            let s = Site::build(x.clone(), &candidates, (0, c.clone()), &reads).unwrap();
            let calls: Vec<Call> = reads.iter().map(|r| judge(&s, r, MIN_BQ, false).call).collect();
            let name = format!("{}>{}", allele.ref_al.len(), allele.alt_al.len());
            assert_eq!(calls, vec![Other, Ref], "{name}");
        }
    }

    #[test]
    fn the_neither_switch_leaves_a_base_the_guards_background_explains_to_the_margin() {
        use haplotypes::NeitherRule::{Other as Neither, Recur};
        use Call::*;
        // A germline change in the guard's background at a base an MNV keeps, and one inside
        // a delins's deleted bases: REF reads carrying it read background there, no third
        // allele's base (the background at a base the MNV keeps is masked, decided
        // 2026-10-14), so the switch leaves them REF. A REF read with a base the background
        // does not explain there moves.
        let c = random_seq(600, 5);
        let other = |b: u8| if b == b'A' { b'C' } else { b'A' };
        let third = |b: u8, a: u8| *b"ACGT".iter().find(|&&t| t != b && t != a).unwrap();
        let mnv = Row::new(300, &c[300..303], &[other(c[300]), c[301], other(c[302])]);
        let delins = Row::new(300, &c[300..304], b"GG");
        for (x, g) in [(mnv, 301usize), (delins, 302)] {
            let germ = Row::new(g as i64, &c[g..=g], &[other(c[g])]);
            let h = haplotype(&c, &[&germ]);
            let mut reads: Vec<ReadView> = (0..6).map(|k| read(&h, 250 + k, 100, 250 + k as i64, "100M")).collect();
            let mut lone = c.clone();
            lone[g] = third(c[g], other(c[g]));
            reads.push(read(&lone, 260, 100, 260, "100M"));
            let candidates = Candidates { background: vec![germ], ..Candidates::default() };
            for rule in [Neither, Recur(0)] {
                let mut s = Site::build(x.clone(), &candidates, (0, c.clone()), &reads).unwrap();
                s.neither = rule;
                let calls: Vec<Call> = reads.iter().map(|r| judge(&s, r, MIN_BQ, false).call).collect();
                assert_eq!(calls, [vec![Ref; 6], vec![Other]].concat(), "{} bases, {rule:?}", x.ref_al.len());
            }
        }
    }

    #[test]
    fn two_reads_writing_an_indel_find_it_within_the_share_of_the_sites_reads() {
        let c = random_seq(600, 17);
        let base = |p: i64| c.get(p as usize).copied();
        let ins = Row::new(299, &c[299..300], &[&c[299..300], b"GG"].concat());
        let h = haplotype(&c, &[&ins]);
        let writer = |s: usize| read(&h, s, 150, s as i64, &format!("{}M2I{}M", 300 - s, 148 - (300 - s)));
        let plain = |s: usize| read(&c, s, 150, s as i64, "150M");
        let found = |reads: &[ReadView]| found_indels(&base, reads, &[]).into_iter().map(|(r, by)| (r, by.len())).collect::<Vec<_>>();
        // one read writing it is no candidate; two are, unless below the share of the site's
        let one = [writer(220), plain(230)];
        assert!(found(&one).is_empty());
        let two = [writer(220), writer(230), plain(240)];
        let got = found(&two);
        assert_eq!(got.len(), 1);
        assert_eq!(got[0].1, 2);
        let deep: Vec<ReadView> = [writer(220), writer(230)].into_iter().chain((0..60).map(|i| plain(200 + i))).collect();
        assert!(found(&deep).is_empty(), "2 of 62 is below the share");
    }

    /// A 60 bp duplication after the anchor at 0-based 299: a copy of the 60 bases after it
    /// but its last, so its run (the bases it slides over) is 300-358 and the base past it,
    /// 359, tells the alleles apart. RJ-23's equal windows from the anchor hold 61 bases:
    /// REF's 299-359, X's anchor and its first 60 bases. The contig, X, and X's base at 359.
    fn long_duplication() -> (Vec<u8>, Row, u8) {
        let c = random_seq(700, 264);
        let last = *b"ACGT".iter().find(|&&b| b != c[359] && b != c[299]).unwrap();
        let mut ins = c[300..360].to_vec();
        ins[59] = last;
        let x = Row::new(299, &c[299..300], &[&c[299..300], &ins[..]].concat());
        (c, x, last)
    }

    /// Calls on `x`'s site built from `reads` under the long-insertion rule `ins`, with the
    /// guard's masks `masked` (genome).
    fn calls_masked(c: &[u8], x: &Row, masked: Vec<i64>, reads: &[ReadView], ins: haplotypes::LongInsRule) -> Vec<Call> {
        let candidates = Candidates { masked, ..Candidates::default() };
        let s = haplotypes::Site::build_ins(x.clone(), &candidates, (0, c.to_vec()), reads, ins).unwrap();
        reads.iter().map(|r| judge(&s, r, MIN_BQ, false).call).collect()
    }

    #[test]
    fn long_insertion_reads_hold_the_equal_windows_from_the_anchor() {
        use haplotypes::LongInsRule::ReadOn;
        use Call::*;
        // RJ-23: a read holding the anchor and as many of X's bases as REF's window holds
        // counts ALT, not the whole insert; a read inside the insert (or holding only its far
        // junction) holds no window and is depth only, as a REF read starting inside the run.
        let (c, x, _) = long_duplication();
        let h = haplotype(&c, &[&x]);
        let reads = vec![
            read(&h, 280, 100, 280, "20M60I20M"), // over the anchor, through the insert
            read(&h, 260, 100, 260, "100M"),      // the anchor and X's window, ending at its last base
            read(&h, 241, 100, 241, "100M"),      // the anchor, ending inside the window: the run alone
            read(&h, 330, 100, 330, "100M"),      // inside the insert, through its far junction
            read(&h, 320, 40, 320, "40M"),        // inside the insert only
            read(&c, 260, 100, 260, "100M"),      // REF: the anchor, the run and the base past it
            read(&c, 241, 100, 241, "100M"),      // REF ending inside the run
            read(&c, 330, 100, 330, "100M"),      // REF starting inside the run
        ];
        assert_eq!(calls_masked(&c, &x, Vec::new(), &reads, ReadOn), vec![Alt, Alt, Depth, Depth, Depth, Ref, Depth, Depth]);
    }

    #[test]
    fn a_masked_telling_base_past_a_long_insertions_run_makes_both_windows_read_on() {
        use haplotypes::LongInsRule::{ReadOn, Window};
        use Call::*;
        // The guard masks 359, the base past the run that tells REF's window from X's (on X's
        // haplotype the mask lands past the insert, so X's own base sits there unmasked): read
        // there, it would tell REF's molecules apart and never X's. Both windows read on to the
        // next base telling them apart, 360, and a read short of it is depth only, a REF read
        // as a carrier (RJ-27's read-on, decided 2026-10-30 for both alleles alike). The first
        // build of the windows (`window`) left the REF read ending at 359 REF.
        let (c, x, _) = long_duplication();
        let h = haplotype(&c, &[&x]);
        assert_ne!(c[360], h[360], "360 tells the alleles apart");
        let mut reads: Vec<ReadView> = (0..3).map(|i| read(&c, 250 + i, 150, 250 + i as i64, "150M").named(format!("r{i}").as_bytes())).collect();
        reads.push(read(&h, 260, 100, 260, "100M").named(b"c0")); // X's window, ending at 359
        reads.push(read(&c, 260, 100, 260, "100M").named(b"r9")); // REF's window, ending at 359
        reads.push(read(&h, 261, 100, 261, "100M").named(b"c1")); // on to 360
        reads.push(read(&c, 261, 100, 261, "100M").named(b"r8")); // on to 360
        assert_eq!(calls_masked(&c, &x, vec![359], &reads, ReadOn), vec![Ref, Ref, Ref, Depth, Depth, Alt, Ref]);
        assert_eq!(calls_masked(&c, &x, vec![359], &reads, Window), vec![Ref, Ref, Ref, Depth, Ref, Alt, Ref]);
    }

    #[test]
    fn a_listed_insertion_inside_the_windows_lengthens_neither() {
        use haplotypes::LongInsRule::ReadOn;
        use Call::*;
        // The guard masks 359 (the windows read on to 360) and the input lists a 30-base
        // insertion after 359, inside the windows read on: a context REF's molecules may carry.
        // The windows are counted in columns of the called haplotype, so a REF read carrying
        // that insertion holds REF's window as soon as it holds as many of its own bases as an
        // ALT read must (HG002's chr2:111764847 +106 beside a listed +56 three bases on).
        let (c, x, _) = long_duplication();
        let h = haplotype(&c, &[&x]);
        let filler = random_seq(30, 2641);
        let ctx = Row::new(359, &c[359..360], &[&c[359..360], &filler[..]].concat());
        let hc = haplotype(&c, &[&ctx]);
        assert_ne!(c[360], h[360], "360 tells the alleles apart");
        let mut reads: Vec<ReadView> = (0..3).map(|i| read(&c, 250 + i, 150, 250 + i as i64, "150M").named(format!("r{i}").as_bytes())).collect();
        reads.push(read(&hc, 262, 100, 262, "98M2I").named(b"rc0")); // the anchor, 359, the insertion's first bases
        reads.push(read(&h, 262, 100, 262, "100M").named(b"c1")); // X's window read on, to 360
        let candidates = Candidates { listed: vec![ctx.clone()], masked: vec![359], ..Candidates::default() };
        let s = haplotypes::Site::build_ins(x.clone(), &candidates, (0, c.to_vec()), &reads, ReadOn).unwrap();
        let got: Vec<Call> = reads.iter().map(|r| judge(&s, r, MIN_BQ, false).call).collect();
        assert_eq!(got, vec![Ref, Ref, Ref, Ref, Alt]);
    }

    #[test]
    fn reads_inside_a_long_insert_tying_another_allele_are_depth_only() {
        use haplotypes::LongInsRule::ReadOn;
        use Call::*;
        // A listed allele of X's length at X's anchor, its insert differing from X's at its
        // 11th base. Reads lying inside the insert past that base hold no window from the
        // anchor on either allele: depth only (RJ-23), not another allele's partial evidence;
        // reads holding the windows keep their calls.
        let (c, x, _) = long_duplication();
        let mut ins2 = x.alt_al.clone();
        ins2[11] = *b"ACGT".iter().find(|&&b| b != ins2[11]).unwrap();
        let sib = Row::new(299, &c[299..300], &ins2);
        let (h, hs) = (haplotype(&c, &[&x]), haplotype(&c, &[&sib]));
        let reads = vec![
            read(&h, 330, 100, 330, "100M"),  // inside X's insert, through its far junction
            read(&h, 320, 40, 320, "40M"),    // inside the insert only
            read(&hs, 330, 100, 330, "100M"), // inside the other allele's insert
            read(&c, 330, 100, 330, "100M"),  // REF, starting inside the run
            read(&h, 260, 100, 260, "100M"),  // X's window from the anchor
            read(&hs, 260, 100, 260, "100M"), // the other allele's window from the anchor
        ];
        let candidates = Candidates { listed: vec![sib.clone()], ..Candidates::default() };
        let s = haplotypes::Site::build_ins(x.clone(), &candidates, (0, c.to_vec()), &reads, ReadOn).unwrap();
        let got: Vec<Call> = reads.iter().map(|r| judge(&s, r, MIN_BQ, false).call).collect();
        assert_eq!(got, vec![Depth, Depth, Depth, Depth, Alt, Other]);
    }

    /// Reads over the anchor to 361 of `long_duplication`'s alleles (`c` REF, `h` the ALT's
    /// haplotype), three REF reads behind them: with the base at 360 unreadable or a third
    /// base (no allele's), and clean.
    fn reads_with_the_base_at_360_unreadable_or_a_third(c: &[u8], h: &[u8]) -> Vec<ReadView> {
        let third = *b"ACGT".iter().find(|&&b| b != c[360] && b != h[360]).unwrap();
        let mut lowq = vec![Q; 100];
        lowq[98] = 5; // the base at 360
        let with = |hap: &[u8], base: u8| {
            let mut s = hap[262..362].to_vec();
            s[98] = base;
            s
        };
        let mut reads: Vec<ReadView> = (0..3).map(|i| read(c, 250 + i, 150, 250 + i as i64, "150M").named(format!("r{i}").as_bytes())).collect();
        reads.push(read_q(&c[262..362], lowq.clone(), 262, "100M").named(b"refLowQ"));
        reads.push(read_q(&h[262..362], lowq.clone(), 262, "100M").named(b"altLowQ"));
        reads.push(read_q(&with(c, third), vec![Q; 100], 262, "100M").named(b"refThird"));
        reads.push(read_q(&with(h, third), vec![Q; 100], 262, "100M").named(b"altThird"));
        reads.push(read(c, 262, 100, 262, "100M").named(b"refClean"));
        reads.push(read(h, 262, 100, 262, "100M").named(b"altClean"));
        reads
    }

    #[test]
    fn masks_past_a_long_insertions_run_weigh_on_both_windows_alike() {
        use haplotypes::LongInsRule::ReadOn;
        use Call::*;
        // Masks at 359 and 361; the windows read on to 360, the first base both haplotypes show
        // unmasked and differ. On X's haplotype those masks lie past the insert, so X's own
        // bases at their offsets stayed visible: a REF read whose base at 360 is unreadable, or
        // a third base, was weighed against X there and counted REF, while the ALT read alike
        // was depth. Laid on both windows by offset, the two are alike: depth only.
        let (c, x, _) = long_duplication();
        let h = haplotype(&c, &[&x]);
        let reads = reads_with_the_base_at_360_unreadable_or_a_third(&c, &h);
        assert_eq!(calls_masked(&c, &x, vec![359, 361], &reads, ReadOn), vec![Ref, Ref, Ref, Depth, Depth, Depth, Depth, Ref, Alt]);
    }

    #[test]
    fn an_insertion_written_right_of_its_runs_anchor_takes_the_masks_by_offset_too() {
        use haplotypes::LongInsRule::ReadOn;
        use Call::*;
        // The same haplotype as above, with X written three bases right of its run's anchor
        // (its insert rotated by three): a row normalization could not left-align, though none
        // reaches this today. The anchor is the run's, not X's position, so the masks are laid
        // by offset from it as for the left-aligned row, and the calls are the same.
        let (c, x, _) = long_duplication();
        let ins = &x.alt_al[1..];
        let rotated = [&ins[3..], &ins[..3]].concat();
        let right = Row::new(302, &c[302..303], &[&c[302..303], &rotated[..]].concat());
        let h = haplotype(&c, &[&x]);
        assert_eq!(haplotype(&c, &[&right]), h, "the same haplotype");
        let reads = reads_with_the_base_at_360_unreadable_or_a_third(&c, &h);
        let want = vec![Ref, Ref, Ref, Depth, Depth, Depth, Depth, Ref, Alt];
        assert_eq!(calls_masked(&c, &x, vec![359, 361], &reads, ReadOn), want, "left-aligned");
        assert_eq!(calls_masked(&c, &right, vec![359, 361], &reads, ReadOn), want, "written three bases right");
    }

    #[test]
    fn a_mask_inside_both_windows_of_a_run_longer_than_the_insert_weighs_alike() {
        use haplotypes::LongInsRule::ReadOn;
        use Call::*;
        // X inserts 10 units of a 6-base repeat 20 units long after the anchor at 300: its run
        // (120 bases) is longer than its insert (60), so the windows (122 bases) hold a mask at
        // 330 at offset 30 on REF's haplotype and at offset 90 on X's. Laid on both windows by
        // offset, a third base read at either offset weighs on neither allele: REF reads and
        // ALT reads alike are told by the base past the run.
        let unit = b"ACGTTG";
        let mut c = random_seq(700, 2642);
        for k in 0..120 {
            c[301 + k] = unit[k % 6];
        }
        c[300] = b'C'; // not the unit's last base: the insert does not slide left
        c[421] = b'T'; // not the unit's next base: the run ends at 420
        let ins: Vec<u8> = (0..60).map(|k| unit[k % 6]).collect();
        let x = Row::new(300, &c[300..301], &[&c[300..301], &ins[..]].concat());
        let h = haplotype(&c, &[&x]);
        // reads from 280 to 421: the anchor, the windows and no more, told by the base past the run
        let at = |hap: &[u8], col: usize, base: u8| {
            let mut s = hap[280..422].to_vec();
            s[col - 280] = base;
            s
        };
        let third_of = |b: u8| *b"ACGT".iter().find(|&&t| t != b).unwrap();
        let reads = vec![
            read_q(&at(&c, 390, third_of(c[390])), vec![Q; 142], 280, "142M").named(b"refAt90"),
            read_q(&at(&h, 390, third_of(h[390])), vec![Q; 142], 280, "142M").named(b"altAt90"),
            read_q(&at(&c, 330, third_of(c[330])), vec![Q; 142], 280, "142M").named(b"refAt30"),
            read_q(&at(&h, 330, third_of(h[330])), vec![Q; 142], 280, "142M").named(b"altAt30"),
            read(&c, 280, 142, 280, "142M").named(b"refClean"),
            read(&h, 280, 142, 280, "142M").named(b"altClean"),
        ];
        assert_eq!(calls_masked(&c, &x, vec![330], &reads, ReadOn), vec![Ref, Alt, Ref, Alt, Ref, Alt]);
    }

    /// A description, a read and the same read with a third base at the masked base.
    type ReadPair = (String, ReadView, ReadView);

    /// The guard masks 363, right past a listed deletion of two bases after 360 (a context of
    /// the duplication, outside its run), and reads of `long_duplication`'s contig that
    /// carry the deletion or not, with a third base (no allele's) at the masked base's place
    /// on their own haplotype, or the base itself: each pair differs there alone.
    fn pairs_at_the_masked_base_past_a_listed_deletion() -> (Vec<u8>, Row, Row, Vec<ReadPair>) {
        let (c, x, last) = long_duplication();
        let k = Row::new(360, &c[360..363], &c[360..361]);
        let hk = haplotype(&c, &[&k]);
        let third = |hap: &[u8], at: usize| *b"ACGT".iter().find(|&&b| b != hap[at] && b != last).unwrap();
        let pair = |name: &str, hap: &[u8], from: usize, len: usize, at: usize| {
            let mut changed = hap[from..from + len].to_vec();
            changed[at - from] = third(hap, at);
            (
                name.to_string(),
                read(hap, from, len, from as i64, &format!("{len}M")).named(b"same"),
                read_q(&changed, vec![Q; len], from as i64, &format!("{len}M")).named(b"third"),
            )
        };
        // 363 is at 361 on the haplotype carrying the deletion, at 363 on REF's
        let pairs = vec![
            pair("a read carrying the deletion", &hk, 262, 100, 361),
            pair("a read carrying the deletion, longer", &hk, 253, 110, 361),
            pair("a REF read", &c, 262, 104, 363),
        ];
        (c, x, k, pairs)
    }

    #[test]
    fn a_masked_base_weighs_alike_on_a_read_that_carries_a_listed_change_before_it() {
        use haplotypes::LongInsRule::ReadOn;
        // RJ-23's masks are laid on X's haplotype by offset from the anchor, so a base the
        // guard masks weighs on no haplotype, whichever the read is weighed against. Through
        // the deletion the masked base is two bases nearer the anchor, on every haplotype the
        // read lies on: the masks were laid at the offsets of the haplotypes without it, so
        // X's score for a read carrying the deletion and a third base at 363 was four lower
        // (-8 against -12 for the first pair), and the read with the base itself the same
        // against REF's. The scores of each class are now alike with and without that base.
        let (c, x, k, pairs) = pairs_at_the_masked_base_past_a_listed_deletion();
        for (what, same, third) in pairs {
            let reads = [same, third];
            let candidates = Candidates { listed: vec![k.clone()], masked: vec![363], ..Candidates::default() };
            let s = haplotypes::Site::build_ins(x.clone(), &candidates, (0, c.to_vec()), &reads, ReadOn).unwrap();
            let v: Vec<_> = reads.iter().map(|r| judge(&s, r, MIN_BQ, false)).collect();
            assert_eq!(v[0].best, v[1].best, "{what}: the scores of REF, X and another allele");
            assert_eq!((v[0].call, v[1].call), (Call::Ref, Call::Ref), "{what}");
        }
    }

    #[test]
    fn a_reads_alignment_is_scored_on_the_masks_of_the_path_it_ran_through() {
        use haplotypes::LongInsRule::ReadOn;
        // A path scores a masked base nothing, so the alignment read off it for the call is
        // the score of its path: the same haplotype with the same masks. That includes a path
        // of a state that does not take the change its read lies on (a read carrying the
        // deletion, scored on X's graph; a read ending before the deletion, scored on the
        // masks without it): the haplotype takes the masks of the copy the read lies on, not
        // of the changes this state's path took.
        let (c, x, k, pairs) = pairs_at_the_masked_base_past_a_listed_deletion();
        // reads of the haplotype carrying the deletion that end well before it, their last base
        // a third base (no allele's)
        let (hk, last) = (haplotype(&c, &[&k]), *b"ACGT".iter().find(|&&b| b != c[359] && b != c[299]).unwrap());
        let early: Vec<ReadView> = [60usize, 80, 99]
            .into_iter()
            .map(|len| {
                let mut s = hk[262..262 + len].to_vec();
                s[len - 1] = *b"ACGT".iter().find(|&&b| b != s[len - 1] && b != last).unwrap();
                read_q(&s, vec![Q; len], 262, &format!("{len}M"))
            })
            .collect();
        let reads: Vec<ReadView> = pairs.into_iter().flat_map(|(_, a, b)| [a, b]).chain(early).collect();
        let candidates = Candidates { listed: vec![k.clone()], masked: vec![363], ..Candidates::default() };
        let s = haplotypes::Site::build_ins(x.clone(), &candidates, (0, c.to_vec()), &reads, ReadOn).unwrap();
        for (i, r) in reads.iter().enumerate() {
            for (state, (score, path, _)) in decide::examined_alignments(&s, r, None).into_iter().enumerate() {
                if path.0.skipped_after.iter().all(|&n| n == 0) {
                    assert_eq!(path.0.costs.iter().sum::<i32>(), score, "read {i}, state {state}: the alignment's costs on the haplotype are its path's score");
                }
            }
        }
    }

    /// The review's shape (2026-11-02): X inserts 60 bases of new sequence after the anchor at
    /// 299 (a run of none: the equal windows hold the anchor and one base), the guard masks 340
    /// (41 bases from the anchor, so inserted base 40 on X's haplotype and on a sibling's), a
    /// listed sibling `y` equals X but at inserted base 40, and a 2 bp deletion `k` is listed
    /// after 310 (a context): through it the masked base is two bases nearer, at inserted base 38.
    /// The contig, X, the sibling, the deletion, and X's haplotype.
    fn new_insertion_with_a_sibling_and_a_listed_deletion() -> (Vec<u8>, Row, Row, Row, Vec<u8>) {
        let c = random_seq(700, 2645);
        let mut ins = random_seq(60, 2646);
        while ins[0] == c[300] || ins[59] == c[299] {
            ins.rotate_left(1);
        }
        let x = Row::new(299, &c[299..300], &[&c[299..300], &ins[..]].concat());
        let mut alt_y = x.alt_al.clone();
        alt_y[41] = *b"ACGT".iter().find(|&&b| b != alt_y[41]).unwrap(); // inserted base 40
        let y = Row::new(299, &c[299..300], &alt_y);
        let k = Row::new(310, &c[310..313], &c[310..311]);
        let hx = haplotype(&c, &[&x]);
        (c, x, y, k, hx)
    }

    #[test]
    fn a_read_that_never_reaches_a_listed_change_is_scored_on_the_masks_without_it() {
        use haplotypes::LongInsRule::ReadOn;
        // The graph holds a copy of the span the masks lie over per set of listed changes
        // that can lie together, each copy masked by the columns of its own set, and a state's
        // best path took whichever copy masked its own mismatches. An X read ending inside the
        // insert, long before the deletion listed past it, took the deletion's copy for X
        // (masking inserted base 38, where it has a third base) and the other copy for the
        // sibling (masking inserted base 40): X scored 0, the sibling -4, and the read was
        // ALT from a deletion it cannot carry. A read lies on the copy of the changes it
        // carries or spans, the same for every state: this one reaches none, so X and the
        // sibling both pay for the third base and are told apart by no base (inserted base 40
        // is masked), partial evidence of the sibling.
        let (c, x, y, k, hx) = new_insertion_with_a_sibling_and_a_listed_deletion();
        let third = |at: usize| *b"ACGT".iter().find(|&&b| b != hx[at]).unwrap();
        // X's haplotype from 290: the anchor, then inserted base i at 300 + i; a third base at 338
        let early = |len: usize, cig: &str| {
            let mut s = hx[290..290 + len].to_vec();
            s[338 - 290] = third(338);
            read_q(&s, vec![Q; len], 290, cig)
        };
        let reads = [
            early(55, "55M").named(b"written_through"),
            early(55, "10M45S").named(b"clipped"),
            early(55, "10M45I").named(b"inserted"),
            early(60, "10M50I").named(b"inserted_longer"),
        ];
        let candidates = Candidates { listed: vec![y.clone(), k.clone()], masked: vec![340], ..Candidates::default() };
        let s = haplotypes::Site::build_ins(x.clone(), &candidates, (0, c.to_vec()), &reads, ReadOn).unwrap();
        for r in &reads {
            let v = judge(&s, r, MIN_BQ, false);
            assert_eq!(v.call, Call::Other, "{}: scores X, REF and the sibling {:?}", String::from_utf8_lossy(&r.name), v.best);
            assert_eq!((v.best[0], v.best[2]), (Some(-4), Some(-4)), "{}: X and the sibling both pay for the third base", String::from_utf8_lossy(&r.name));
        }
    }

    #[test]
    fn a_read_ending_on_a_listed_deletions_padding_base_or_inside_its_repeat_carries_nothing() {
        use haplotypes::LongInsRule::ReadOn;
        // The copy laid for a listed deletion cuts the reference under it and holds its
        // padding base (the anchor), so a path that ends on that base, or inside the repeat the
        // deletion shortens, went through the deletion's segment at no cost and was held to its
        // copy, which masks inserted base 38. A read carries a change only where its bases span
        // the change's place (the anchor to the end of the repeat it slides over): these reads
        // span none, so a sequencing error at inserted base 38 weighs on X and the sibling
        // alike and the read stays partial evidence, with the error or without it.
        for repeat in [false, true] {
            let (mut c, x, y, _, _) = new_insertion_with_a_sibling_and_a_listed_deletion();
            if repeat {
                // 311-316 one base: the deletion of 311 and 312 slides over the whole tract
                let b = *b"ACGT".iter().find(|&&b| b != c[310] && b != c[317]).unwrap();
                c[311..317].fill(b);
            }
            let k = Row::new(310, &c[310..313], &c[310..311]);
            let hx = haplotype(&c, &[&x]);
            let end = if repeat { 312 } else { 310 };
            let third = *b"ACGT".iter().find(|&&b| b != hx[338]).unwrap();
            let read_to = |error: bool| {
                let mut s = hx[290..end + 61].to_vec();
                if error {
                    s[338 - 290] = third;
                }
                read_q(&s, vec![Q; s.len()], 290, &format!("10M60I{}M", end - 299))
            };
            let reads = [read_to(true).named(b"error"), read_to(false).named(b"plain")];
            let candidates = Candidates { listed: vec![y.clone(), k.clone()], masked: vec![340], ..Candidates::default() };
            let s = haplotypes::Site::build_ins(x.clone(), &candidates, (0, c.to_vec()), &reads, ReadOn).unwrap();
            let v: Vec<_> = reads.iter().map(|r| judge(&s, r, MIN_BQ, false)).collect();
            assert_eq!((v[0].call, v[1].call), (Call::Other, Call::Other), "repeat {repeat}: {:?} {:?}", v[0].best, v[1].best);
        }
    }

    #[test]
    fn a_read_that_carries_a_listed_change_is_told_the_alleles_apart_on_its_own_masks() {
        use haplotypes::LongInsRule::ReadOn;
        // The same shape, reads of X's haplotype that reach the deletion. One carrying it has
        // inserted base 38 masked (the guard's base is two nearer the anchor through the
        // deletion) and base 40 not: it is told X from the sibling there, ALT, with or without
        // a third base at 38. A read as long that does not carry it has base 40 masked and
        // tells them apart by no base, partial evidence, as the shorter reads do.
        let (c, x, y, k, hx) = new_insertion_with_a_sibling_and_a_listed_deletion();
        let hxk = haplotype(&c, &[&x, &k]);
        let third = |hap: &[u8], at: usize| *b"ACGT".iter().find(|&&b| b != hap[at]).unwrap();
        let carrier = |third_at_38: bool, cig: &str| {
            let mut s = hxk[290..400].to_vec();
            if third_at_38 {
                s[338 - 290] = third(&hxk, 338);
            }
            read_q(&s, vec![Q; 110], 290, cig)
        };
        let plain = {
            let s = hx[290..390].to_vec();
            read_q(&s, vec![Q; 100], 290, "10M60I11M2M17M")
        };
        let reads = [
            carrier(false, "10M60I11M2D29M").named(b"carrier_written"),
            carrier(true, "10M60I11M2D29M").named(b"carrier_third_at_38"),
            carrier(false, "110M").named(b"carrier_written_through"),
            plain.named(b"not_carrying"),
        ];
        let candidates = Candidates { listed: vec![y.clone(), k.clone()], masked: vec![340], ..Candidates::default() };
        let s = haplotypes::Site::build_ins(x.clone(), &candidates, (0, c.to_vec()), &reads, ReadOn).unwrap();
        let got: Vec<Call> = reads.iter().map(|r| judge(&s, r, MIN_BQ, false).call).collect();
        assert_eq!(got, vec![Call::Alt, Call::Alt, Call::Alt, Call::Other]);
    }

    /// `new_insertion_with_a_sibling_and_a_listed_deletion`'s shape with a second 2 bp deletion
    /// `k2` listed after 320, and reads of X's haplotype that carry neither, either or both: the
    /// reads that span a listed change span one, the other or both.
    fn two_listed_deletions_and_their_reads() -> (Vec<u8>, Row, Vec<Row>, Vec<ReadView>) {
        let (c, x, y, k, hx) = new_insertion_with_a_sibling_and_a_listed_deletion();
        let k2 = Row::new(320, &c[320..323], &c[320..321]);
        let on = |hap: &[u8], cigar: &str, len: usize, name: &[u8]| read_q(&hap[290..290 + len], vec![Q; len], 290, cigar).named(name);
        let reads = vec![
            on(&haplotype(&c, &[&x, &k]), "10M60I11M2D29M", 110, b"first"),
            on(&haplotype(&c, &[&x, &k2]), "10M60I21M2D19M", 110, b"second"),
            on(&haplotype(&c, &[&x, &k, &k2]), "10M60I11M2D8M2D21M", 110, b"both"),
            on(&hx, "10M60I30M", 100, b"neither"),
            on(&haplotype(&c, &[&k]), "11M2D99M", 110, b"ref_first"),
            on(&haplotype(&c, &[&k2]), "21M2D89M", 110, b"ref_second"),
            // reads that end between the deletions' places, or start after the first's
            on(&haplotype(&c, &[&x, &k]), "10M60I11M2D4M", 85, b"ends_after_first"),
            read_q(&haplotype(&c, &[&k2])[314..360], vec![Q; 46], 314, "7M2D39M").named(b"starts_after_first"),
        ];
        (c, x, vec![y, k, k2], reads)
    }

    #[test]
    fn the_graph_sets_a_site_keeps_are_charged_to_the_budget_once_and_stop_when_it_is_spent() {
        use haplotypes::LongInsRule::ReadOn;
        // A read that spans listed changes is scored again on graphs laid with copies of the
        // masks' zone for those changes only; a site keeps up to 32 such sets (one per set of
        // changes) so a read alike does not lay them again. They are caches, so the thread's
        // budget bounds them: each set is charged once when kept, and once the budget is spent
        // no more are kept and a read's set is laid for it alone. The budget decides only what
        // is cached: every read's call and scores are the same with no limit, with room for
        // one set, and with none.
        use super::BUDGET_FOR_TESTS;
        let (c, x, listed, reads) = two_listed_deletions_and_their_reads();
        let candidates = Candidates { listed, masked: vec![340], ..Candidates::default() };
        let build = || {
            let s = haplotypes::Site::build_ins(x.clone(), &candidates, (0, c.to_vec()), &reads, ReadOn).unwrap();
            assert!(s.scores_by_copy(), "the site lays its masks by copy");
            s
        };
        let verdicts = |s: &haplotypes::Site, from: &[ReadView]| -> Vec<_> {
            from.iter()
                .map(|r| {
                    let v = judge(s, r, MIN_BQ, false);
                    (v.call, v.best)
                })
                .collect()
        };
        let limit = |budget: Option<usize>| BUDGET_FOR_TESTS.with(|b| b.set(Some(budget)));
        let cached = || CACHED.with(std::cell::Cell::get);
        // no limit: the sets of the three spans the reads show ([first], [second], both) are kept
        limit(None);
        let s = build();
        let uncapped = verdicts(&s, &reads);
        let (sets, bytes) = s.kept_graphs();
        assert!(sets == 3 && bytes > 0, "no limit: {sets} sets, {bytes} bytes");
        assert_eq!(cached(), bytes, "the thread's budget counts what the site keeps");
        assert_eq!(verdicts(&s, &reads), uncapped, "a second pass over the reads");
        assert_eq!(s.kept_graphs(), (sets, bytes), "a second pass adds no set");
        drop(s);
        assert_eq!(cached(), 0, "the site gives its bytes back when it is dropped");
        // no room: no set is kept, and every read's call and scores are the same
        limit(Some(0));
        let s = build();
        assert_eq!(verdicts(&s, &reads), uncapped, "no room");
        assert_eq!((s.kept_graphs(), cached()), ((0, 0), 0), "no room: nothing is kept or charged");
        drop(s);
        // room for one set: one is kept while there is room; once the budget is spent no more
        // are kept, and the sets kept are not charged again
        limit(None);
        let s = build();
        verdicts(&s, &reads[6..7]);
        let (one, one_bytes) = s.kept_graphs();
        assert!(one == 1 && one_bytes < bytes, "one set kept: {one} sets, {one_bytes} bytes");
        limit(Some(0));
        assert_eq!(verdicts(&s, &reads), uncapped, "budget spent");
        assert_eq!(verdicts(&s, &reads), uncapped, "budget spent, a second pass");
        assert_eq!((s.kept_graphs(), cached()), ((one, one_bytes), one_bytes), "budget spent: the sets kept stop growing");
        drop(s);
        assert_eq!(cached(), 0);
        BUDGET_FOR_TESTS.with(|b| b.set(None));
    }

    #[test]
    fn a_graph_set_the_site_does_not_keep_is_counted_with_the_read_that_holds_it() {
        use haplotypes::LongInsRule::ReadOn;
        use super::BUDGET_FOR_TESTS;
        // A read's programmes (`Scored`) hold the graphs of its second scoring. Where the site
        // keeps them they are counted once, with the site; where it does not (no room) they are
        // the read's own and its programmes' bytes include them, so a row's cache that keeps the
        // read's programmes is charged for them.
        let (c, x, listed, reads) = two_listed_deletions_and_their_reads();
        let candidates = Candidates { listed, masked: vec![340], ..Candidates::default() };
        let s = haplotypes::Site::build_ins(x.clone(), &candidates, (0, c.to_vec()), &reads, ReadOn).unwrap();
        let read = &reads[0];
        let (kept, kept_bytes) = decide::second_scoring(&s, read).expect("the read spans a listed deletion");
        let (sets, charged) = s.kept_graphs();
        assert!(kept && sets == 1, "no limit: the site keeps the set the read was scored on");
        BUDGET_FOR_TESTS.with(|b| b.set(Some(Some(0))));
        let closed = haplotypes::Site::build_ins(x.clone(), &candidates, (0, c.to_vec()), &reads, ReadOn).unwrap();
        let (own, own_bytes) = decide::second_scoring(&closed, read).expect("the read spans a listed deletion");
        BUDGET_FOR_TESTS.with(|b| b.set(None));
        assert!(!own && closed.kept_graphs() == (0, 0), "no room: the set is the read's own");
        assert!(own_bytes > kept_bytes && own_bytes - kept_bytes <= charged && own_bytes - kept_bytes + 128 >= charged, "the read's programmes hold {own_bytes} bytes against {kept_bytes}; the set was charged {charged}");
    }

    #[test]
    fn a_read_is_weighed_beside_few_sets_of_neighbours_and_the_sets_kept_are_charged_once() {
        use super::BUDGET_FOR_TESTS;
        // X is an SNV inside twenty listed duplications, and the reads end inside the copy: they fit
        // REF, and X's ALT beside any of the twenty. Those that carry a listed SNV need it beside
        // REF. The twenty are not asked for one by one: a read is weighed beside no neighbour,
        // beside the few on REF's best path with one left out, beside those REF needs, and beside
        // all but the SNV. The graphs are caches as those laid for a read's span are: charged
        // once while kept, the read's own where not, and no call depends on it.
        let c = random_seq(700, 2649);
        let differs = |b: u8| *b"ACGT".iter().find(|&&t| t != b).unwrap();
        let x = Row::new(305, &c[305..306], &[differs(c[305])]);
        let snv = Row::new(270, &c[270..271], &[differs(c[270])]);
        let mut listed: Vec<Row> = (40..60).map(|k| Row::new(299, &c[299..300], &c[299..300].iter().chain(&c[300..300 + k]).copied().collect::<Vec<u8>>())).collect();
        listed.push(snv.clone());
        let (plain, carrying, alt) = (haplotype(&c, &[]), haplotype(&c, &[&snv]), haplotype(&c, &[&snv, &x]));
        let reads = [read(&plain, 260, 52, 260, "52M"), read(&carrying, 260, 52, 260, "52M"), read(&alt, 260, 52, 260, "52M")];
        let candidates = Candidates { listed, ..Candidates::default() };
        let build = || haplotypes::Site::build(x.clone(), &candidates, (0, c.to_vec()), &reads).unwrap();
        let verdicts = |s: &haplotypes::Site| -> Vec<_> { reads.iter().map(|r| judge(s, r, MIN_BQ, false)).map(|v| (v.call, v.best)).collect() };
        let cached = || CACHED.with(std::cell::Cell::get);
        BUDGET_FOR_TESTS.with(|b| b.set(Some(None)));
        decide::SETS_WEIGHED.with(|n| n.set(0));
        let s = build();
        let uncapped = verdicts(&s);
        assert_eq!(uncapped.iter().map(|v| v.0).collect::<Vec<_>>(), vec![Call::Ref, Call::Ref, Call::Alt]);
        let weighed = decide::SETS_WEIGHED.with(std::cell::Cell::get);
        assert!((1..=6).contains(&weighed), "one read was weighed beside {weighed} sets");
        let (_, bytes) = s.kept_graphs();
        assert!(bytes > 0 && cached() == bytes, "the thread's budget counts what the site keeps: {bytes} bytes");
        let (kept, kept_bytes) = decide::second_scoring(&s, &reads[1]).expect("the read is weighed beside the SNV");
        assert!(kept, "no limit: the site keeps the graphs");
        assert_eq!(verdicts(&s), uncapped, "a second pass over the reads");
        assert_eq!((s.kept_graphs().1, cached()), (bytes, bytes), "a second pass lays and charges nothing");
        drop(s);
        assert_eq!(cached(), 0, "the site gives its bytes back when it is dropped");
        BUDGET_FOR_TESTS.with(|b| b.set(Some(Some(0))));
        let s = build();
        assert_eq!(verdicts(&s), uncapped, "no room");
        assert_eq!((s.kept_graphs(), cached()), ((0, 0), 0), "no room: nothing is kept or charged");
        let (kept, own_bytes) = decide::second_scoring(&s, &reads[1]).expect("the read is weighed beside the SNV");
        assert!(!kept && own_bytes > kept_bytes, "no room: the read's programmes hold its graphs, {own_bytes} bytes against {kept_bytes}");
        BUDGET_FOR_TESTS.with(|b| b.set(None));
    }

    #[test]
    fn a_read_placed_off_its_bases_is_weighed_over_one_reach_beside_every_set_of_neighbours() {
        // The read ends inside a listed duplication that X lies in, so it fits REF, and X's ALT
        // beside the duplication. The aligner placed it 110 bases before the bases it holds, more
        // than its length: it is found there because a listed deletion where it was placed widens
        // its reach. REF needs neither neighbour, so the read is REF, as where it was placed on
        // its bases: leaving the deletion out of a graph takes no base out of the read's reach.
        let c = random_seq(900, 2651);
        let differs = |b: u8| *b"ACGT".iter().find(|&&t| t != b).unwrap();
        let x = Row::new(505, &c[505..506], &[differs(c[505])]);
        let copy = Row::new(499, &c[499..500], &[&c[499..500], &c[500..540]].concat());
        let deletion = Row::new(404, &c[404..485], &c[404..405]);
        let (plain, alt) = (haplotype(&c, &[]), haplotype(&c, &[&x]));
        let on = |hap: &[u8], at: i64| read(hap, 412, 100, at, "100M");
        let candidates = Candidates { listed: vec![copy, deletion], ..Candidates::default() };
        let call = |hap: &[u8], at: i64| {
            let r = [on(hap, at)];
            let s = haplotypes::Site::build(x.clone(), &candidates, (0, c.to_vec()), &r).unwrap();
            judge(&s, &r[0], MIN_BQ, false).call
        };
        assert_eq!([call(&plain, 412), call(&plain, 302), call(&alt, 412), call(&alt, 302)], [Call::Ref, Call::Ref, Call::Alt, Call::Alt]);
    }

    #[test]
    fn a_read_that_fits_a_copy_near_x_as_well_is_held_beside_every_set_of_neighbours() {
        // The read ends inside a listed duplication that X lies in, and shows three substitutions
        // no row lists. A copy of the stretch, further on, differs from the read at three bases
        // too, one in each piece the check for copies off the band looks for. So X's ALT fits it
        // as well as REF with no neighbour, by the copy, which says nothing of X: the read is
        // held. No band of the read's hides the copy, whatever a listed insertion the read does
        // not show does to the band: it widens it to the copy, or holds the read's first piece (no
        // band around the read stands beside it), or does neither.
        let differs = |b: u8| *b"ACGT".iter().find(|&&t| t != b).unwrap();
        let changed = |s: &[u8], at: &[usize]| {
            let mut s = s.to_vec();
            at.iter().for_each(|&k| s[k] = differs(s[k]));
            s
        };
        let call = |further: usize, copy_differs: &[usize], insertion: (usize, usize, bool)| {
            let mut c = random_seq(1100, 2652);
            let bases = changed(&c[412..512], &[30, 34, 70]);
            c.splice(412 + further..512 + further, changed(&bases, copy_differs));
            let x = Row::new(505, &c[505..506], &[differs(c[505])]);
            let copy = Row::new(499, &c[499..500], &[&c[499..500], &c[500..540]].concat());
            let (at, len, holds_piece) = insertion;
            let mut inserted = random_seq(len, 2653);
            if holds_piece {
                inserted.splice(5..25, bases[..20].iter().copied());
            }
            let insertion = Row::new(at as i64, &c[at..at + 1], &[&c[at..at + 1], &inserted[..]].concat());
            let r = [read(&bases, 0, 100, 412, "100M")];
            let s = haplotypes::Site::build(x, &Candidates { listed: vec![copy, insertion], ..Candidates::default() }, (0, c.clone()), &r).unwrap();
            judge(&s, &r[0], MIN_BQ, false).call
        };
        for (further, insertion) in [(140, (440, 130, false)), (130, (590, 30, true)), (150, (590, 30, false))] {
            assert_eq!(call(further, &[10, 50, 90], insertion), Call::Depth, "a copy {further} on, as good as the read's own place, {insertion:?}");
            assert_eq!(call(further, &[10, 20, 50, 90], insertion), Call::Ref, "a copy {further} on, worse by a base, {insertion:?}");
        }
    }

    #[test]
    fn a_read_that_shows_many_neighbours_and_ends_before_x_is_held_after_two_scorings() {
        // The read shows twelve listed SNVs and ends before X, so REF and X's ALT fit it alike,
        // each beside the twelve and only there. That each is needed is read off REF's best paths
        // at once, not asked one by one.
        let c = random_seq(700, 2650);
        let differs = |b: u8| *b"ACGT".iter().find(|&&t| t != b).unwrap();
        let snv = |p: usize| Row::new(p as i64, &c[p..p + 1], &[differs(c[p])]);
        let listed: Vec<Row> = (0..12).map(|k| snv(262 + 4 * k)).collect();
        let carrying = haplotype(&c, &listed.iter().collect::<Vec<_>>());
        let reads = [read(&carrying, 255, 60, 255, "60M")];
        let candidates = Candidates { listed, ..Candidates::default() };
        let s = haplotypes::Site::build(snv(320), &candidates, (0, c.to_vec()), &reads).unwrap();
        decide::SETS_WEIGHED.with(|n| n.set(0));
        assert_eq!(judge(&s, &reads[0], MIN_BQ, false).call, Call::Depth);
        let weighed = decide::SETS_WEIGHED.with(std::cell::Cell::get);
        assert!((1..=2).contains(&weighed), "the read was weighed beside {weighed} sets");
    }

    #[test]
    fn what_spares_a_scoring_leaves_every_verdict_as_asking_for_each_does() {
        use haplotypes::LongInsRule::ReadOn;
        let differs = |b: u8| *b"ACGT".iter().find(|&&t| t != b).unwrap();
        let end = |r: &Row| r.pos + r.ref_al.len() as i64;
        // each read's verdict, and the scorings the reads took in all
        let run = |s: &haplotypes::Site, reads: &[ReadView], off: bool| -> (Vec<_>, usize) {
            decide::SPARED_OFF.with(|c| c.set(off));
            let mut weighed = 0;
            let verdicts = reads.iter().map(|r| {
                decide::SETS_WEIGHED.with(|n| n.set(0));
                let v = judge(s, r, MIN_BQ, false);
                weighed += decide::SETS_WEIGHED.with(std::cell::Cell::get);
                (v.call, v.best)
            }).collect();
            decide::SPARED_OFF.with(|c| c.set(false));
            (verdicts, weighed)
        };
        // X inserts 60 bases after 299 and the guard masks 310, so a mask lies at 370 of REF's
        // haplotype too. Seven listed deletions make more sets than are laid side by side, so the
        // masks lie there for every path. The read carries the first deletion and a listed SNV, and
        // reads another base at 372: moved by the deletion the mask would hide it. Beside fewer
        // neighbours the masks must lie as beside all.
        let c = random_seq(800, 2651);
        let x = Row::new(299, &c[299..300], &[&c[299..300], &random_seq(60, 2652)[..]].concat());
        let deletion = |p: usize| Row::new(p as i64, &c[p..p + 3], &c[p..p + 1]);
        let snv = Row::new(312, &c[312..313], &[differs(c[312])]);
        let mut listed: Vec<Row> = (0..7).map(|k| deletion(330 + 10 * k)).collect();
        let mut molecule = haplotype(&c, &[&snv, &listed[0]]);
        molecule[370] = differs(molecule[370]);
        listed.push(snv);
        let reads = [read(&molecule, 305, 100, 305, "26M2D74M")];
        let s = haplotypes::Site::build_ins(x, &Candidates { listed, masked: vec![310], ..Candidates::default() }, (0, c.to_vec()), &reads, ReadOn).unwrap();
        assert!(!s.scores_by_copy(), "more sets than are laid side by side");
        assert_eq!(run(&s, &reads, false).0, run(&s, &reads, true).0, "a long insertion's masks past the cap");
        // Sites where sparing one scoring too many gives another verdict, by the bases from 120 on.
        // The bases of the read under the quality floor are in lower case.
        let hand = [
            // Nine rows at one place, more sets than are laid side by side, so one path may take a
            // neighbour at both ends of its run. Another allele's best path does (165:AATGTT>A,
            // three behind REF, whose own path takes it once). Beside that neighbour alone no path
            // can, the other allele falls four behind, and the read is REF.
            ("a neighbour taken twice past the cap", "180:A>T", "179:G>GAGATGTTGAGATGTTC 182:ATGTTG>A 165:AATGTT>A 189:G>GTCTTCGT 183:T>TGAACGTGGTC 196:AGATGTT>A 198:A>ATAACGC 172:A>ATGTCCGAAT 165:AATGTTGAG>A", vec![],
             "ACTGGTCGTCGTGTCAGACTACCAGAACCCCGGCAAGTCGGATTAAATGTTGAGATGTTGAGATGTTGAGATGTTCAGATGTTGAGATGTTGAGATGTTGAGATGTTGAGATGGAATCCTGGCTACTGTTTATCTTGAAC",
             178, "CGAGATGTTGAGTTGTTCAGATGGTGAGATGTTCAGATGTTGAGATGTTGAGATGTT", Call::Ref),
            // Beside no neighbour REF fits worse, which is asked first. A set further on asks it
            // again at a lower score: the first answer does not hold there.
            ("REF's score beside none, asked at two scores", "180:T>A", "175:T>TCCCCT 189:C>CTCCCCTCCC 196:C>A", vec![],
             "CCGTCACCCAACACAGCCAAACCGTATACCCGTGACACAGCGCCCTCCCCTCCCCTCCCCTCCCCTCCCCTCCCCTCCCCTCCAAGATCGATTCACTGAGATATTAAGTTATTCCCCTCCCCTCCCCTCCCCTCCCCTCC",
             175, "CTcCcCTCCCCTCCCCtCCCcACCCT", Call::Depth),
            // X inserts 52 bases and the masks lie by copy: they move with the neighbour left out,
            // so a tie beside all the neighbours says nothing of the scores beside fewer.
            ("a tie where the masks lie by copy", "180:T>TGTAAACAAACACAAACCCTACTCAGACCGGGAATACAGGTTTAATTGGAGAG", "169:A>ATTCATCCTTCTGTAAA 195:ACCCTAC>A", vec![216, 218, 229],
             "GCAATGCGAAGTCCTATTCATCCTACTGTATTATTCATCCTACTGTATTATTCATCCTACTGTAAACAAACACATACCCTACTCAGACCGGGAATACAGGTTTAATTGGAGAGCGGGGATCTGACTAAGAAGACCGGGGA",
             182, "AAATTCATCCTACTGTAACCAAAGCACATTCCCTACTCAGACCGGGGATACAGGTTTAATTGGAGA", Call::Other),
        ];
        for (what, x, listed, masked, site, from, bases, call) in hand {
            let row = |t: &str| {
                let (pos, alleles) = t.split_once(':').unwrap();
                let (r, a) = alleles.split_once('>').unwrap();
                Row::new(pos.parse().unwrap(), r.as_bytes(), a.as_bytes())
            };
            let c = [&random_seq(120, 1)[..], site.as_bytes(), &random_seq(160, 11)[..]].concat();
            let quals = bases.bytes().map(|b| if b.is_ascii_lowercase() { MIN_BQ - 1 } else { Q }).collect();
            let reads = [read_q(bases.to_uppercase().as_bytes(), quals, from, &format!("{}M", bases.len()))];
            let s = haplotypes::Site::build(row(x), &Candidates { listed: listed.split(' ').map(row).collect(), masked, ..Candidates::default() }, (0, c), &reads).unwrap();
            let each = run(&s, &reads, true).0;
            assert_eq!(each[0].0, call, "{what}: asked for each");
            assert_eq!(run(&s, &reads, false).0, each, "{what}");
        }
        // random SNV rows among listed SNVs, insertions, copies and deletions, and reads of
        // molecules that carry any of them, with an error now and then
        let mut st = 0x4062_2025u64;
        let mut roll = |n: usize| {
            st ^= st << 13;
            st ^= st >> 7;
            st ^= st << 17;
            (st % n as u64) as usize
        };
        let (mut at_once, mut one_by_one, mut called) = (0, 0, 0);
        for case in 0..60 {
            let mut c = random_seq(700, 3000 + case);
            if case % 3 == 0 {
                // a tandem repeat over the site
                let unit = 2 + roll(12);
                for i in 280..340 {
                    c[i] = c[i - unit];
                }
            }
            let snv = |p: usize| Row::new(p as i64, &c[p..p + 1], &[differs(c[p])]);
            let x = snv(305 + roll(20));
            let mut listed: Vec<Row> = Vec::new();
            for _ in 0..4 + roll(9) {
                let p = 262 + roll(90);
                let k = 1 + roll(12);
                let row = match roll(5) {
                    0 => Row::new(p as i64, &c[p..p + 1], &[&c[p..p + 1], &random_seq(k, 9000 + p as u64)[..]].concat()),
                    1 => Row::new(p as i64, &c[p..p + 1], &c[p..p + 1 + k]),
                    2 => Row::new(p as i64, &c[p..p + 1 + k], &c[p..p + 1]),
                    _ => snv(p),
                };
                if row.pos != x.pos && listed.iter().all(|l| l.pos != row.pos) {
                    listed.push(row);
                }
            }
            let mut reads = Vec::new();
            for _ in 0..12 {
                let mut on: Vec<&Row> = Vec::new();
                for l in listed.iter().chain([&x]) {
                    if roll(3) > 0 && on.iter().all(|o| end(l) < o.pos || end(o) < l.pos) {
                        on.push(l);
                    }
                }
                let mut m = haplotype(&c, &on);
                let (from, len) = (225 + roll(80), 40 + roll(60));
                if roll(3) == 0 {
                    let e = from + roll(len);
                    m[e] = differs(m[e]);
                }
                reads.push(read(&m, from, len, from as i64, &format!("{len}M")));
            }
            let Some(s) = haplotypes::Site::build(x, &Candidates { listed, ..Candidates::default() }, (0, c.to_vec()), &reads) else { continue };
            let (with, without) = (run(&s, &reads, false), run(&s, &reads, true));
            assert_eq!(with.0, without.0, "case {case}");
            called += with.0.iter().filter(|v| v.0 == Call::Ref).count();
            at_once += with.1;
            one_by_one += without.1;
        }
        assert!(called > 50 && 4 * at_once < 3 * one_by_one, "{called} REF reads, {at_once} scorings against {one_by_one}");
    }

    #[test]
    fn a_ref_read_weighed_beside_some_neighbours_keeps_the_masks_of_the_path_it_lies_on() {
        use haplotypes::LongInsRule::ReadOn;
        // X inserts 60 bases after the anchor at 299 that read as REF's haplotype with a listed
        // two-base deletion (303, 304) in it, but for a few bases, all of them masked by the
        // guard or past the reads' ends. Reads of the molecule that carries the deletion and a
        // listed SNV at 294 tie REF and X, so REF is weighed again beside the neighbours it
        // needs, those two. The masks must lie there as in the first scoring, moved by the
        // deletion: a read whose telling base is masked, and one that ends before it, are depth
        // only. Laid without the deletion's shift they left both a base that spoke for REF.
        let c = random_seq(700, 2647);
        let mut ins = random_seq(60, 2648);
        let differs = |b: u8| *b"ACGT".iter().find(|&&t| t != b).unwrap();
        for j in 1..=30 {
            ins[j - 1] = c[if j <= 3 { 299 + j } else { 301 + j }];
        }
        for (i, at) in [(0, 300), (3, 305), (4, 306), (6, 308), (59, 299)] {
            ins[i] = differs(c[at]);
        }
        let x = Row::new(299, &c[299..300], &[&c[299..300], &ins[..]].concat());
        let deletion = Row::new(302, &c[302..305], &c[302..303]);
        let snv = Row::new(294, &c[294..295], &[differs(c[294])]);
        let molecule = haplotype(&c, &[&snv, &deletion]);
        let on = |end: usize, low: Option<usize>| {
            let mut q = vec![Q; end - 290];
            if let Some(at) = low {
                q[at - 290] = 2;
            }
            read_q(&molecule[290..end], q, 290, &format!("13M2D{}M", end - 303))
        };
        let reads = [on(316, None), on(316, Some(306)), on(306, None)];
        let candidates = Candidates { listed: vec![snv, deletion], masked: vec![300, 305, 306], ..Candidates::default() };
        let s = haplotypes::Site::build_ins(x, &candidates, (0, c.to_vec()), &reads, ReadOn).unwrap();
        assert!(s.scores_by_copy(), "the site lays its masks by copy");
        let got: Vec<Call> = reads.iter().map(|r| judge(&s, r, MIN_BQ, false).call).collect();
        assert_eq!(got, vec![Call::Ref, Call::Depth, Call::Depth]);
    }

    #[test]
    fn the_windows_read_on_are_counted_in_the_columns_of_the_path_a_read_lies_on() {
        use haplotypes::LongInsRule::ReadOn;
        // X inserts 60 bases of new sequence after the anchor at 299 (a run of none, so the
        // windows hold the anchor and one base). The guard masks 300, 301, 305 and 306, and X's
        // inserted bases at the other columns up to 307 are REF's, so no base tells REF's window
        // from X's until 308: both read on to it, 10 columns from the anchor with the anchor.
        // A deletion listed inside them takes two bases (303, 304) out of the haplotype of a
        // read that carries it: 308 is two columns nearer the anchor there, and the windows,
        // counted in the columns of the path the read lies on as the masks are, hold 8 columns.
        // A REF molecule carrying the deletion that ends at 308 holds them; counted on the
        // haplotype without the deletion it was two columns short (depth only), while a molecule
        // without the deletion ending at 308 was REF.
        let c = random_seq(700, 2647);
        let mut ins = random_seq(60, 2648);
        // columns of X's haplotype are 1 + the inserted base's index
        for (i, at) in [(2, 302), (3, 303), (4, 304), (5, 307), (7, 307)] {
            ins[i] = c[at];
        }
        let differs = |b: u8| *b"ACGT".iter().find(|&&t| t != b).unwrap();
        ins[6] = differs(c[308]);
        ins[8] = differs(c[308]);
        ins[0] = differs(c[300]);
        ins[59] = differs(c[299]);
        let x = Row::new(299, &c[299..300], &[&c[299..300], &ins[..]].concat());
        let k = Row::new(302, &c[302..305], &c[302..303]);
        let hk = haplotype(&c, &[&k]);
        let reads = [
            // the deletion haplotype from 290: genome 290-302, the deletion, then 305 on
            read_q(&hk[290..307], vec![Q; 17], 290, "13M2D4M").named(b"deletion_308"),
            read_q(&hk[290..306], vec![Q; 16], 290, "13M2D3M").named(b"deletion_307"),
            read(&c, 290, 19, 290, "19M").named(b"plain_308"),
            read(&c, 290, 18, 290, "18M").named(b"plain_307"),
        ];
        let candidates = Candidates { listed: vec![k.clone()], masked: vec![300, 301, 305, 306], ..Candidates::default() };
        let s = haplotypes::Site::build_ins(x.clone(), &candidates, (0, c.to_vec()), &reads, ReadOn).unwrap();
        let got: Vec<Call> = reads.iter().map(|r| judge(&s, r, MIN_BQ, false).call).collect();
        assert_eq!(got, vec![Call::Ref, Call::Depth, Call::Ref, Call::Depth]);
    }

    #[test]
    fn a_sibling_allele_takes_the_masks_laid_on_both_windows_too() {
        use haplotypes::LongInsRule::ReadOn;
        use Call::*;
        // The guard masks 359, 60 bases from the anchor: REF's base there, and (laid by offset)
        // X's last inserted base. A listed allele of X's length at X's anchor, differing from X
        // at that base alone, is a haplotype a read is weighed against too, so it takes the
        // mask at that offset as REF and X do (RJ-27: the masks are read on every haplotype
        // alike). No base then tells X from the sibling, and a read with a third base there
        // (no allele's) weighs on neither: partial evidence, X or the sibling, never ALT
        // (RJ-25). Left unmasked on the sibling alone, that third base was an error against
        // the sibling and none against X, so the read counted ALT, and a clean X carrier did
        // too while the sibling's own carriers were partial evidence: [Ref, Ref, Ref, Alt,
        // Other, Alt, Ref, Ref] for the reads below.
        let (c, x, last) = long_duplication();
        let other = *b"ACGT".iter().find(|&&b| b != last && b != c[359]).unwrap();
        let third = *b"ACGT".iter().find(|&&b| b != last && b != c[359] && b != other).unwrap();
        let mut ins2 = x.alt_al.clone();
        *ins2.last_mut().unwrap() = other;
        let sib = Row::new(299, &c[299..300], &ins2);
        let (h, hs) = (haplotype(&c, &[&x]), haplotype(&c, &[&sib]));
        assert_eq!((h[359], hs[359]), (last, other), "the alleles differ at the masked offset alone");
        let with = |hap: &[u8], base: u8| {
            let mut v = hap[262..362].to_vec();
            v[97] = base; // the base at 359
            v
        };
        let mut reads: Vec<ReadView> = (0..3).map(|i| read(&c, 250 + i, 150, 250 + i as i64, "150M").named(format!("r{i}").as_bytes())).collect();
        reads.push(read(&h, 262, 100, 262, "100M").named(b"altClean"));
        reads.push(read(&hs, 262, 100, 262, "100M").named(b"sibClean"));
        reads.push(read_q(&with(&h, third), vec![Q; 100], 262, "100M").named(b"third"));
        reads.push(read(&c, 262, 100, 262, "100M").named(b"refClean"));
        reads.push(read_q(&with(&c, third), vec![Q; 100], 262, "100M").named(b"refThird"));
        let candidates = Candidates { listed: vec![sib.clone()], masked: vec![359], ..Candidates::default() };
        let s = haplotypes::Site::build_ins(x.clone(), &candidates, (0, c.to_vec()), &reads, ReadOn).unwrap();
        let got: Vec<Call> = reads.iter().map(|r| judge(&s, r, MIN_BQ, false).call).collect();
        assert_eq!(got, vec![Ref, Ref, Ref, Other, Other, Other, Ref, Ref], "{got:?}");
    }

    #[test]
    fn a_call_takes_the_view_its_site_was_read_from_and_only_that_one() {
        // Records of every shape (spliced, clipped, both alleles, random) with their own
        // qualities or changed ones, in DNA and with exon edges: the view a call takes is the
        // view it would read now, every field and every allocation alike; once only; none
        // where the record, its qualities, --min-baseq or the edges differ; none once dropped;
        // and none kept at all where the row has no site.
        use crate::counting::carrier::ClipEdges;
        use crate::shared::bam_utils::oracle::{allele_reads, cluster, reference, Lcg};
        let mut rng = Lcg::new(0x5eed_0501);
        let mut taken = 0;
        for trial in 0..60 {
            let ctx = reference(&mut rng, 600);
            let mut records = allele_reads(&mut rng, &ctx, 300, &ctx[300..302], &ctx[300..301], 60);
            records.extend(cluster(&mut rng, 30, 600, false));
            // changed qualities on some reads (as BAQ gives them), the record's own on others
            let quals: Vec<std::borrow::Cow<[u8]>> = records
                .iter()
                .map(|r| {
                    if rng.chance(1, 3) {
                        std::borrow::Cow::Owned(r.qual().iter().map(|&q| q.saturating_sub(7)).collect())
                    } else {
                        std::borrow::Cow::Borrowed(r.qual())
                    }
                })
                .collect();
            let edges = ClipEdges::new(|| (vec![250, 330], vec![280, 360]));
            let rna = ReadRules { clip_edges: Some(&edges), ..ReadRules::DNA };
            let rules = if trial % 2 == 0 { ReadRules::DNA } else { rna };
            let (r, a) = (String::from_utf8(ctx[300..302].to_vec()).unwrap(), String::from_utf8(ctx[300..301].to_vec()).unwrap());
            let v = Variant::new("1".into(), 300, r.clone(), a.clone(), "DEL".into(), None, 0, 0, None, None, None, None);
            let (all, qs) = (&records, &quals);
            let built = |with_site: bool| {
                let site = with_site.then(|| super::haplotypes::tests::site(&ctx, &row(301, &r, &a), &[], 60));
                move |rules: &ReadRules| {
                    let reads = all.iter().enumerate().map(|(i, r)| (i, r, qs[i].clone()));
                    let (views, from) = site_views(reads, MIN_BQ, rules);
                    (site.clone(), kept_views(views, from, MIN_BQ, rules))
                }
            };
            // no site: no view kept
            let bare = Haplotypes::with_views(&v, &records, built(false));
            assert!(bare.get(&v, &rules).is_none());
            assert!(records.iter().enumerate().all(|(i, r)| bare.view_of(r, &quals[i], MIN_BQ, &rules).is_none()), "no site, no view");
            let haps = Haplotypes::with_views(&v, &records, built(true));
            assert!(haps.get(&v, &rules).is_some(), "a site, the views kept");
            let other_rules = if trial % 2 == 0 { rna } else { ReadRules::DNA };
            for (i, record) in records.iter().enumerate() {
                let q = &quals[i][..];
                let now = decide::read_view(record, q, MIN_BQ, &rules);
                // another record alike, its qualities, --min-baseq or edges: none taken
                assert!(haps.view_of(&record.clone(), q, MIN_BQ, &rules).is_none());
                let shifted: Vec<u8> = q.iter().map(|&x| x ^ 1).collect();
                assert!(q.is_empty() || haps.view_of(record, &shifted, MIN_BQ, &rules).is_none());
                assert!(haps.view_of(record, q, MIN_BQ + 1, &rules).is_none());
                assert!(haps.view_of(record, q, MIN_BQ, &other_rules).is_none());
                let got = haps.view_of(record, q, MIN_BQ, &rules);
                match (&got, &now) {
                    (Some(g), Some(n)) => {
                        assert_eq!(g, n, "read {i}");
                        assert_eq!((g.heap_bytes(), g.name.capacity()), (n.heap_bytes(), n.name.capacity()), "read {i}");
                        taken += 1;
                    }
                    (None, None) => {}
                    _ => panic!("read {i}: taken {} against read now {}", got.is_some(), now.is_some()),
                }
                assert!(haps.view_of(record, q, MIN_BQ, &rules).is_none(), "taken once");
            }
        }
        assert!(taken > 2_500, "{taken} views taken");
    }
}
