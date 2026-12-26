//! The haplotypes a row X's reads are weighed against, built once per variant from its
//! prepared rows, its reads and its guard:
//!
//! - **The window:** the reference over X and every other listed row within a read's
//!   reach of it, [`READ_REACH`](super::READ_REACH) bases each side.
//! - **The site:** the states X's site can hold: REF, X, every listed row at the site,
//!   and, for an SNV, every other base; for an MNP, an indel or a delins, the other
//!   alleles at the locus the guard found in the reads. Two rows that both change the
//!   length are at one site when any of their equivalent placements meet (an insertion
//!   left-aligned one base before another's anchor is still at its place); otherwise
//!   when their REF spans meet (an insertion's span is its anchor base).
//! - **The contexts:** the other listed rows within the reads' reach, with the guard's
//!   recurring background changes (they explain reads but are never a site state). A
//!   listed length change whose run X lies inside is also placed at the run's other end:
//!   on the reference the two placements are one allele, beside X two molecules.
//! - **The graphs:** one per state, every context row a bubble a read's path may take or
//!   skip ([`super::graph`]), so every combination of them is weighed at once; but for a
//!   context row at the state's place, and but for another allele that spells X's or
//!   REF's sequence (the reads' spelling of X beside a listed neighbour is X's). Every
//!   context lies with REF and with X, so only a read's bases at X's site can tell those
//!   apart.

use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};

use rust_htslib::bam::record::Cigar;

use super::graph::{self, Graph, GraphBuilder, GraphRead, ShortReads, Workspace};
use super::score::{self, Alignment, Band, Placed, BAND_SLACK, DELTA, WILD};
use crate::counting::carrier::{is_found, GUARD_MIN_READS, GUARD_REF_SHARE};

/// The longest repeat period looked for in a window ([`score::tandem_tracts`]): the wide band's
/// slack (a longer one leaves the full programme to decide, as a band's own edge would).
pub(crate) const TRACT_MAX_PERIOD: usize = 4 * BAND_SLACK as usize;

/// A listed allele the haplotypes apply: its 0-based genome position and its REF and
/// ALT bases, upper case.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub(crate) struct Row {
    pub(crate) pos: i64,
    pub(crate) ref_al: Vec<u8>,
    pub(crate) alt_al: Vec<u8>,
}

impl Row {
    pub(crate) fn new(pos: i64, ref_al: &[u8], alt_al: &[u8]) -> Row {
        Row { pos, ref_al: ref_al.to_ascii_uppercase(), alt_al: alt_al.to_ascii_uppercase() }
    }

    fn end(&self) -> i64 {
        self.pos + self.ref_al.len() as i64
    }

    fn changes_length(&self) -> bool {
        self.ref_al.len() != self.alt_al.len()
    }
}

/// What a haplotype carries at X's site.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Class {
    /// X itself.
    Alt = 0,
    /// The reference's bases.
    Ref = 1,
    /// Another allele at the site.
    Other = 2,
}

/// A read as the judge reads it: its readable bases (masked to [`WILD`] below
/// `--min-baseq` or where not A, C, G or T) with their qualities, each base's reference
/// position (a soft clip's extrapolated, an inserted base's at its anchor), and its
/// aligned span.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct ReadView {
    pub(crate) seq: Vec<u8>,
    pub(crate) quals: Vec<u8>,
    refpos: Vec<i64>,
    ref_start: i64,
    ref_end: i64,
    /// The insertions its own alignment writes: the genome position after the anchor,
    /// and the inserted bases (upper case, as read).
    pub(crate) inserts: Vec<(i64, Vec<u8>)>,
    /// Per indel its own alignment writes, the bases (indices into `seq`) on either side
    /// of it: the last before it and the first after it (either may lie outside `seq`).
    indels: Vec<(isize, isize)>,
    /// Per base of `seq`, whether its alignment places it on a reference base.
    aligned: Vec<bool>,
    /// The read's name (its fragment), empty where not given.
    pub(crate) name: Vec<u8>,
    /// Its aligner's own evidence on where it belongs, for the "fits nothing" rule.
    pub(crate) tags: AlnTags,
}

/// What a read's aligner wrote about its placement: MAPQ, the AS and XS tags (the best
/// alignment's score and the best score elsewhere, BWA-MEM's scale) and NM. None where
/// the record carries no such tag.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Hash)]
pub(crate) struct AlnTags {
    pub(crate) mapq: u8,
    pub(crate) best: Option<i64>,
    pub(crate) elsewhere: Option<i64>,
    pub(crate) nm: Option<i64>,
}

impl AlnTags {
    /// Whether the aligner places the read elsewhere at least as well as here (XS at
    /// least AS); where it wrote no XS, whether it gave the read MAPQ 0.
    pub(crate) fn fits_elsewhere(&self) -> bool {
        match (self.best, self.elsewhere) {
            (Some(a), Some(x)) => x >= a,
            _ => self.mapq == 0,
        }
    }
}

/// Some of a view's fields (views equal in all are equal in these), for the judge's maps of
/// views alike (`judge::Haplotypes`), which compare views whole.
impl std::hash::Hash for ReadView {
    fn hash<H: std::hash::Hasher>(&self, state: &mut H) {
        self.seq.hash(state);
        self.quals.hash(state);
        self.ref_start.hash(state);
        self.ref_end.hash(state);
        self.tags.hash(state);
    }
}

impl ReadView {
    /// Where the read's alignment starts on the reference.
    pub(crate) fn start(&self) -> i64 {
        self.ref_start
    }

    /// The readable bases `[first, after)` of a read aligned at `ref_start` with `cigar`.
    /// None when none is readable.
    pub(crate) fn new(
        seq: &[u8],
        quals: &[u8],
        ref_start: i64,
        cigar: &[Cigar],
        (first, after): (usize, usize),
        min_baseq: u8,
    ) -> Option<ReadView> {
        let mut refpos = Vec::with_capacity(seq.len());
        let mut aligned = Vec::with_capacity(seq.len());
        let (mut inserts, mut indels) = (Vec::new(), Vec::new());
        let mut r = ref_start;
        // the read's bases either side of an indel, as indices into the readable bases
        let side = |q: usize| q as isize - first as isize;
        for op in cigar {
            match *op {
                Cigar::Match(n) | Cigar::Equal(n) | Cigar::Diff(n) => {
                    for _ in 0..n {
                        refpos.push(r);
                        aligned.push(true);
                        r += 1;
                    }
                }
                Cigar::Ins(n) => {
                    let q = refpos.len();
                    if let Some(bases) = seq.get(q..q + n as usize) {
                        inserts.push((r, bases.to_ascii_uppercase()));
                    }
                    indels.push((side(q) - 1, side(q + n as usize)));
                    refpos.extend(std::iter::repeat_n((r - 1).max(ref_start), n as usize));
                    aligned.extend(std::iter::repeat_n(false, n as usize));
                }
                Cigar::SoftClip(n) => {
                    let n = n as i64;
                    if refpos.is_empty() {
                        refpos.extend((0..n).map(|t| r - (n - t)));
                    } else {
                        refpos.extend((0..n).map(|t| r + t));
                    }
                    aligned.extend(std::iter::repeat_n(false, n as usize));
                }
                Cigar::Del(n) => {
                    let q = refpos.len();
                    indels.push((side(q) - 1, side(q)));
                    r += n as i64
                }
                Cigar::RefSkip(n) => r += n as i64,
                Cigar::HardClip(_) | Cigar::Pad(_) => {}
            }
        }
        // A CIGAR that disagrees with the bases' length: pad or cut, never fail.
        refpos.resize(seq.len(), r);
        aligned.resize(seq.len(), false);
        let after = after.min(seq.len()).min(quals.len());
        if first >= after {
            return None;
        }
        // where every base is readable and a vector holds no more than its bases, the view
        // keeps it as it is: what a copy would hold, length and capacity alike
        let whole = first == 0 && after == seq.len();
        let refpos = if whole && refpos.capacity() == refpos.len() { refpos } else { refpos[first..after].to_vec() };
        let aligned = if whole && aligned.capacity() == aligned.len() { aligned } else { aligned[first..after].to_vec() };
        let masked = seq[first..after]
            .iter()
            .zip(&quals[first..after])
            .map(|(&b, &q)| {
                let b = b.to_ascii_uppercase();
                if q < min_baseq || !matches!(b, b'A' | b'C' | b'G' | b'T') {
                    WILD
                } else {
                    b
                }
            })
            .collect();
        Some(ReadView {
            seq: masked,
            quals: quals[first..after].to_vec(),
            refpos,
            ref_start,
            ref_end: r.max(ref_start + 1),
            inserts,
            indels,
            aligned,
            name: Vec::new(),
            tags: AlnTags::default(),
        })
    }

    /// Measurement only: the readable bases its own alignment leaves unplaced at
    /// each end (its soft clips there), leading and trailing.
    pub(crate) fn clipped_ends(&self) -> (usize, usize) {
        let lead = self.aligned.iter().take_while(|&&a| !a).count();
        let tail = if lead == self.aligned.len() { 0 } else { self.aligned.iter().rev().take_while(|&&a| !a).count() };
        (lead, tail)
    }

    /// The view with the read's name (its fragment).
    pub(crate) fn named(mut self, name: &[u8]) -> Self {
        self.name = name.to_vec();
        self
    }

    /// The view with its aligner's placement evidence.
    pub(crate) fn tagged(mut self, tags: AlnTags) -> Self {
        self.tags = tags;
        self
    }

    /// Its bases read confidently (not masked).
    pub(crate) fn confident(&self) -> usize {
        self.seq.iter().filter(|&&b| b != WILD).count()
    }

    /// The confident mismatches its base qualities lead one to expect: the sum of each
    /// confident base's error probability.
    pub(crate) fn expected_errors(&self) -> f64 {
        self.seq.iter().zip(&self.quals).filter(|(&b, _)| b != WILD).map(|(_, &q)| 10f64.powf(-f64::from(q) / 10.0)).sum()
    }

    /// The allele the read's own bases spell at each indel its alignment writes: from the
    /// last base before it to the first after it that start [`SPELL_STOP`] bases reading
    /// the reference's (read confidently, aligned), the read's bases between them, as a
    /// row anchored on the base before. A mismatch the aligner wrote beside the gap is part of the allele (a
    /// delins written as a deletion and a substitution is that delins). None for an indel
    /// whose bases there are not all read. A base the guard masks (`masked`, genome
    /// positions sorted: a germline change beside the event) is no part of the allele.
    pub(crate) fn spelled_indels(&self, base: &dyn Fn(i64) -> Option<u8>, masked: &[i64]) -> Vec<Row> {
        let n = self.seq.len() as isize;
        let fits = |i: isize| (0..n).contains(&i) && self.aligned[i as usize] && self.seq[i as usize] != WILD;
        let matches = |i: isize| {
            let p = self.refpos[i as usize];
            base(p) == Some(self.seq[i as usize]) || masked.binary_search(&p).is_ok()
        };
        // The allele ends at SPELL_STOP read bases in a row that read the reference's (a
        // base of the allele may match the reference by chance).
        let stops = |i: isize, step: isize| (0..SPELL_STOP as isize).all(|k| fits(i + k * step) && matches(i + k * step));
        self.indels
            .iter()
            .filter_map(|&(l, r)| {
                let (mut l, mut r) = (l, r);
                while fits(l) && !stops(l, -1) {
                    l -= 1;
                }
                while fits(r) && !stops(r, 1) {
                    r += 1;
                }
                if !fits(l) || !fits(r) {
                    return None;
                }
                let bases = &self.seq[(l + 1) as usize..r as usize];
                if bases.contains(&WILD) {
                    return None;
                }
                let (a, b) = (self.refpos[l as usize], self.refpos[r as usize]);
                let reference: Option<Vec<u8>> = (a..b).map(base).collect();
                let reference = reference?;
                Some(Row::new(a, &reference, &[&reference[..1], bases].concat()))
            })
            .collect()
    }

    pub(crate) fn len(&self) -> usize {
        self.seq.len()
    }

    /// The bytes it holds on the heap (its capacities), for the row caches' budget.
    pub(crate) fn heap_bytes(&self) -> usize {
        let inserts: usize = self.inserts.iter().map(|(_, b)| b.capacity()).sum::<usize>() + self.inserts.capacity() * std::mem::size_of::<(i64, Vec<u8>)>();
        self.seq.capacity() + self.quals.capacity() + self.refpos.capacity() * 8 + inserts + self.indels.capacity() * 16 + self.aligned.capacity() + self.name.capacity()
    }

    /// The view without its qualities, its aligner's tags and its name: its bases (masked)
    /// and placement alone, which a read's programmes and alignments are fixed by.
    pub(crate) fn placed_alone(&self) -> ReadView {
        // field by field: the qualities and the name are not copied to be dropped (each copy
        // holds no more than its values, as a clone's)
        ReadView {
            seq: self.seq.clone(),
            quals: Vec::new(),
            refpos: self.refpos.clone(),
            ref_start: self.ref_start,
            ref_end: self.ref_end,
            inserts: self.inserts.clone(),
            indels: self.indels.clone(),
            aligned: self.aligned.clone(),
            name: Vec::new(),
            tags: AlnTags::default(),
        }
    }

    /// The genome position its own alignment places base `i` at; None for a base it leaves
    /// unplaced (inserted or clipped).
    pub(crate) fn own_position(&self, i: usize) -> Option<i64> {
        (i < self.seq.len() && self.aligned[i]).then(|| self.refpos[i])
    }

    /// The base its own alignment places at genome position `g`, read confidently; None
    /// where it places none there or reads it below `--min-baseq`.
    fn aligned_base(&self, g: i64) -> Option<u8> {
        (0..self.seq.len()).find(|&i| self.aligned[i] && self.refpos[i] == g).map(|i| self.seq[i]).filter(|&b| b != WILD)
    }
}

/// The window with a set of rows applied that can be applied together.
#[derive(Debug, Clone)]
pub(crate) struct Hap {
    /// The rows applied (indices into the site's rows), ascending.
    rows: Vec<usize>,
    pub(crate) class: Class,
    seq: Vec<u8>,
    /// Per applied row, ascending: its window-relative REF span and haplotype span.
    segs: Vec<(i64, i64, i64, i64)>,
    /// The row of each of `segs`.
    seg_rows: Vec<usize>,
    /// The listed changes the guard's masks were laid by the columns of on this haplotype
    /// ([`Site::mirror_for`]), which also fix the length of RJ-23's windows on it
    /// ([`Site::window_len`]); none where the masks are not laid by offset.
    ctx: Vec<usize>,
    /// X's allele's haplotype span, where X is applied.
    x_seg: Option<(i64, i64)>,
}

/// The first base past the event's run on one side of a haplotype's window, where the guard masks
/// it (see [`Site::rule_run_next`]).
pub(crate) struct RunNextCol<'a> {
    pub col: i64,
    pub right: bool,
    pub next: &'a [crate::counting::carrier::NextBase],
}

/// What a haplotype column holds: a window position's reference base, or one of an applied
/// row's own bases (the row, and the index in its ALT).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Source {
    Ref(i64),
    Row(usize, usize),
}

impl Hap {
    /// The bytes it holds on the heap (its capacities), for the row caches' budget.
    pub(crate) fn heap_bytes(&self) -> usize {
        self.rows.capacity() * 8 + self.seq.capacity() + self.segs.capacity() * 32 + self.seg_rows.capacity() * 8
    }

    /// The haplotype's base at column `c` (a masked base, or a column past its end, is WILD).
    pub(crate) fn base(&self, c: usize) -> u8 {
        self.seq.get(c).copied().unwrap_or(WILD)
    }

    /// The haplotype of `rows`, every mask taking any base (as the states' spellings are
    /// compared).
    fn build(site: &Site, rows: &[usize]) -> Hap {
        Self::build_with(site, rows, None)
    }

    /// The haplotype of `rows`; with `mirrored`, the guard's masks laid on it by offset from the
    /// anchor too ([`Site::mirror_for`]), as a read is scored on it: `mirrored` holds the rows
    /// among `rows` the masks' offsets count in (the context changes of the path it spells).
    fn build_with(site: &Site, rows: &[usize], mirrored: Option<&[usize]>) -> Hap {
        let class = if rows.contains(&0) || rows.iter().any(|&r| site.holds_x[r]) {
            Class::Alt
        } else if rows.iter().any(|&r| site.is_state(r)) {
            Class::Other
        } else {
            Class::Ref
        };
        let mut order: Vec<usize> = rows.to_vec();
        order.sort_by_key(|&r| site.spans[r].0);
        let mut seq = site.reference.clone();
        // A masked base takes any base where no applied row covers it.
        let covered = |m: i64| order.iter().any(|&r| site.spans[r].0 <= m && m < site.spans[r].1);
        for &m in &site.masked {
            if !covered(m) {
                seq[m as usize] = WILD;
            }
        }
        // the masks laid on the candidate haplotype by offset from the anchor, as a read is scored
        let key = site.mirror_key(rows);
        let mirror = mirrored.and_then(|ctx| site.mirror_for(key, ctx));
        for &m in mirror.as_ref().map_or(&[][..], |m| &m.positions) {
            if !covered(m) {
                seq[m as usize] = WILD;
            }
        }
        for &r in order.iter().rev() {
            let (s, e) = site.spans[r];
            seq.splice(s as usize..e as usize, site.row_bases(r));
        }
        let mut segs = Vec::with_capacity(order.len());
        let mut x_seg = None;
        let mut delta = 0i64;
        for &r in &order {
            let (s, e) = site.spans[r];
            let hs = s + delta;
            let he = hs + site.rows[r].alt_al.len() as i64;
            delta += site.rows[r].alt_al.len() as i64 - (e - s);
            segs.push((s, e, hs, he));
            if r == 0 {
                x_seg = Some((hs, he));
            }
        }
        // and the bases of the rows it applies that they hide
        if let Some(m) = &mirror {
            for &(r, i) in &m.row_bases {
                if let Some(&(_, _, hs, he)) = order.iter().position(|&o| o == r).map(|k| &segs[k]) {
                    let c = hs + i as i64;
                    if c < he {
                        seq[c as usize] = WILD;
                    }
                }
            }
        }
        let mut rows = rows.to_vec();
        rows.sort_unstable();
        let ctx = mirrored.map_or_else(Vec::new, |ctx| site.shifting(ctx));
        Hap { rows, class, seq, segs, seg_rows: order, ctx, x_seg }
    }

    /// What column `c` holds: a window position's reference base, or an applied row's own.
    fn source(&self, c: i64) -> Source {
        let mut delta = 0;
        for (&(_, re, hs, he), &r) in self.segs.iter().zip(&self.seg_rows) {
            if c < hs {
                break;
            }
            if c < he {
                return Source::Row(r, (c - hs) as usize);
            }
            delta = he - re;
        }
        Source::Ref(c - delta)
    }

    /// Window coordinate → haplotype coordinate. One inside an applied row maps to the
    /// row's haplotype start (for a start) or end (for an end), so a trimmed haplotype
    /// always holds an applied allele whole.
    fn to_hap(&self, p: i64, is_end: bool) -> i64 {
        let mut delta = 0;
        for &(rs, re, hs, he) in &self.segs {
            if p >= re {
                delta = he - re;
                continue;
            }
            if p > rs {
                return if is_end { he } else { hs };
            }
            break;
        }
        p + delta
    }

    /// The window's length.
    fn window_len(&self) -> i64 {
        self.seq.len() as i64 - self.segs.iter().map(|&(rs, re, hs, he)| (he - hs) - (re - rs)).sum::<i64>()
    }

    /// The part a read can reach: its aligned span `[s, e)` (window coordinates) mapped
    /// into the haplotype, widened by `l` haplotype bases each side.
    fn reach(&self, s: i64, e: i64, l: i64) -> (usize, usize) {
        let (n, wn) = (self.seq.len() as i64, self.window_len());
        let a = (self.to_hap(s.clamp(0, wn), false) - l).clamp(0, n) as usize;
        let b = (self.to_hap(e.clamp(0, wn), true) + l).clamp(0, n) as usize;
        (a, b.max(a))
    }
}

/// The most bases apart two haplotypes are told apart by ([`edit_distance`]): a farther pair is
/// as far as this.
const NEAR_CAP: usize = 1024;

/// The edit distance between two haplotypes (one for each base substituted, inserted or
/// deleted), a masked base ([`WILD`]) fitting any base, at most `cap`: a farther pair is
/// `cap + 1`. How near a found allele lies to REF and to X, as RJ-25 reads the allele it is
/// nearest ([`Site::nearer_given`]). The bases both share at the ends are set aside and the rest
/// is aligned in a band of `cap` either side of the diagonal.
fn edit_distance(a: &[u8], b: &[u8], cap: usize) -> usize {
    let fits = |x: u8, y: u8| x == y || x == WILD || y == WILD;
    let head = a.iter().zip(b).take_while(|&(&x, &y)| fits(x, y)).count();
    let (a, b) = (&a[head..], &b[head..]);
    let tail = a.iter().rev().zip(b.iter().rev()).take_while(|&(&x, &y)| fits(x, y)).count();
    let (a, b) = (&a[..a.len() - tail], &b[..b.len() - tail]);
    let (n, m) = (a.len(), b.len());
    if n.abs_diff(m) > cap {
        return cap + 1;
    }
    if n == 0 || m == 0 {
        return n.max(m);
    }
    const FAR: usize = usize::MAX / 2;
    // row i holds the cells j in [i - cap, i + cap], cell j at index j + cap - i
    let width = 2 * cap + 3;
    let (mut prev, mut cur) = (vec![FAR; width], vec![FAR; width]);
    for j in 0..=m.min(cap) {
        prev[j + cap] = j;
    }
    for i in 1..=n {
        cur.fill(FAR);
        for j in i.saturating_sub(cap)..=(i + cap).min(m) {
            let k = j + cap - i;
            cur[k] = if j == 0 {
                i
            } else {
                let from_left = if k >= 1 { cur[k - 1] + 1 } else { FAR };
                (prev[k] + usize::from(!fits(a[i - 1], b[j - 1]))).min(prev[k + 1] + 1).min(from_left)
            };
        }
        std::mem::swap(&mut prev, &mut cur);
    }
    prev[m + cap - n].min(cap + 1)
}

/// How one read bears on a found allele ([`Site::verdict`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Verdict {
    /// The found allele's graph beats every given allele's by [`DELTA`].
    Told,
    /// A given allele's graph beats it by [`DELTA`]: the classes scoring best on the read, as bits
    /// (REF 1, X 2; both on a tie).
    Beaten(u8),
    Silent,
}

/// What the reads of one fragment say of a found allele ([`FragmentTally`]).
#[derive(Debug, Clone, Copy, Default)]
struct FragmentCalls {
    /// A read of it tells the found allele.
    told: bool,
    /// The classes of given allele that every beaten read of it agrees on (None: none beaten).
    beaten: Option<u8>,
}

impl FragmentCalls {
    fn with(mut self, v: Verdict) -> Self {
        match v {
            Verdict::Told => self.told = true,
            Verdict::Beaten(classes) => self.beaten = Some(self.beaten.map_or(classes, |b| b & classes)),
            Verdict::Silent => {}
        }
        self
    }

    /// Mates that disagree spell neither: one telling the found allele and another beaten, or
    /// beaten by REF and by X (as the junction guard's `conflict`).
    fn conflict(self) -> bool {
        self.told && self.beaten.is_some() || self.beaten == Some(0)
    }

    /// What it counts for: the found allele told, and each class of given allele beating it.
    fn counts(self) -> (usize, [usize; 2]) {
        if self.conflict() {
            return (0, [0, 0]);
        }
        match self.beaten {
            Some(b) => (0, [usize::from(b & 1 != 0), usize::from(b & 2 != 0)]),
            None => (usize::from(self.told), [0, 0]),
        }
    }
}

/// A found allele's tally over fragments: those telling it, and those each class of given allele
/// (REF, X) beats it on, mates that disagree counted in none.
#[derive(Debug, Default)]
struct FragmentTally<'a> {
    fragments: HashMap<&'a Vec<u8>, FragmentCalls>,
    /// The fragments with a read that tells the allele, in the order they were first seen
    /// (their mates may yet disagree).
    told_order: Vec<&'a Vec<u8>>,
    told: usize,
    beaten: [usize; 2],
}

impl<'a> FragmentTally<'a> {
    fn add(&mut self, key: &'a Vec<u8>, v: Verdict) {
        let old = self.fragments.get(key).copied().unwrap_or_default();
        let new = old.with(v);
        if new.told && !old.told {
            self.told_order.push(key);
        }
        self.fragments.insert(key, new);
        let ((ot, ob), (nt, nb)) = (old.counts(), new.counts());
        self.told = self.told - ot + nt;
        for c in 0..2 {
            self.beaten[c] = self.beaten[c] - ob[c] + nb[c];
        }
    }
}

/// The guard's masks a candidate haplotype takes by offset from the anchor, besides the guard's
/// own ([`Site::mirror_for`]): window positions of its reference bases, and the bases of the
/// rows it applies (the row, and the index in its ALT), it takes any base at. Both sorted.
#[derive(Debug, Clone, Default)]
struct Mirror {
    positions: Vec<i64>,
    row_bases: Vec<(usize, usize)>,
}

/// The masks laid per candidate (its row; None for REF's) and the changes its path takes.
type MirrorCache = std::cell::RefCell<HashMap<(Option<usize>, Vec<usize>), std::rc::Rc<Mirror>>>;

/// How a long insertion's site lays the guard's masks on its candidate haplotypes by offset
/// from the anchor ([`Site::lay_mirror`], [`Site::mirror_for`]).
#[derive(Debug, Clone)]
struct MirrorLaying {
    /// The reach of a read: the offsets laid are under it.
    reach: i64,
    /// The context rows whose length changes can move a mask's offset: those meeting `zone`.
    /// Where a path takes any of them, its masks are laid by its own columns, so a graph
    /// holds a copy of `zone` per set of them that can lie together ([`Site::graph_of`]).
    shifters: Vec<usize>,
    /// Window coordinates `[lo, hi)` from the anchor on over which a mask can lie within a
    /// read's reach, whatever the path takes.
    zone: (i64, i64),
    /// The masks laid, per candidate and the shifters its path takes.
    cache: MirrorCache,
    /// The windows' length, per set of shifters a path takes ([`Site::window_len`]).
    windows: std::cell::RefCell<HashMap<Vec<usize>, i64>>,
}

/// X's haplotypes over its window.
#[derive(Debug, Clone)]
pub(crate) struct Site {
    /// Genome start of the window, and its reference.
    start: i64,
    reference: Vec<u8>,
    /// X (index 0), the other site states, then the context rows.
    rows: Vec<Row>,
    n_states: usize,
    /// Per row, whether it is a state holding X's change at X's site (a substitution X:
    /// an allele of the same length over X's bases with X's bases there, such as an MNV
    /// listed beside its component SNV). Its haplotypes are X's ALT (decided 2026-10-25).
    holds_x: Vec<bool>,
    /// Window-relative REF spans of `rows`, and the spans their equivalent placements
    /// cover (a length change's; any other row's REF span).
    spans: Vec<(i64, i64)>,
    places: Vec<(i64, i64)>,
    /// The most any haplotype's rows change the window's length by.
    max_shift: i64,
    /// Window positions every haplotype takes any base at (the guard's masks), sorted.
    masked: Vec<i64>,
    /// At a long insertion with guard masks within a read's reach past the anchor: how the
    /// guard's masks are laid on every candidate haplotype by offset from the anchor
    /// ([`Site::lay_mirror`]). None elsewhere.
    mirror: Option<MirrorLaying>,
    /// Whether any state's graph holds copies of the masks' zone (by the listed changes that
    /// can move a mask's offset): a read is then scored on one copy for every state
    /// ([`Site::taken_changes`]).
    by_copy: bool,
    /// The context rows in the reads' reach, kept to lay the graphs per set of changes a read
    /// spans ([`Site::graphs_over`]).
    rest: Vec<usize>,
    /// Where `by_copy`: each state's graph with no copy of the masks' zone, the changes that
    /// move a mask's offset plain alternatives and the masks at the offsets without them, as
    /// on develop. A read is scored on these first; it is scored again on the graphs laid for
    /// the changes it spans ([`Site::graphs_over`]) only where it spans one.
    plain: Vec<StateGraph>,
    /// The graphs laid per set of changes a read spans, by that set (a few kept, charged once
    /// to the thread's budget: [`KeptGraphs`]).
    over: KeptGraphs,
    /// The first graphs laid again with one listed neighbour left out, by that row (a few
    /// kept, charged once to the thread's budget): what a held-back read's scores are without
    /// it ([`Site::graphs_without`]). Diagnostic only (TIED_WITH).
    without: KeptGraphs,
    /// The first graphs laid again with some neighbours alone, by the context rows laid (a few
    /// kept, charged once to the thread's budget): what a tied read is weighed on
    /// ([`Site::graphs_beside`]).
    beside: KeptGraphs,
    /// Per row, the input row whose haplotype over the window it spells (an index into
    /// `Variant::reach_rows`, the order the site was given them; an allele the reads show that
    /// is a listed row written another way is that row), None for X and for any allele the
    /// input does not list: the rows a diagnostic may name as listed (TIED_WITH, OBSERVED_ALLELE).
    listed_from: Vec<Option<usize>>,
    /// Per row, the first row that spells the same haplotype over the window: a length change
    /// placed at both ends of its run is two context rows and one neighbour, listed or not
    /// ([`Site::neighbour`]).
    first_alike: Vec<usize>,
    /// At a long insertion, whether no base within the haplotypes tells the equal windows
    /// apart once the guard's masks are read (every read is depth only).
    untold: bool,
    /// At a long insertion, the windows' length before reading on where the masks hide the
    /// base that tells them apart (the run and the base past it); `long_ins` holds the length
    /// read on, on the haplotypes without the listed changes ([`Site::window_len`]).
    window0: i64,
    /// Where X is a pure insertion of [`LONG_EVENT`] bases or more: the first base of its run
    /// (genome; the anchor is the base before it) and the length of RJ-23's equal windows
    /// from the anchor, the anchor included ([`Site::equal_window`]): the run and the base
    /// past it, read on where the guard's masks hide that base ([`Site::read_on`]).
    long_ins: Option<(i64, i64)>,
    /// X's site, `[s, e)` window coordinates: the bases it changes and, for a length
    /// change, every place it can sit and the repeat it changes, a base each side.
    site_window: (i64, i64),
    /// The graph scorer's graphs, one per state of X's site: REF's bases, X, then the
    /// other states.
    pub(crate) graphs: Vec<StateGraph>,
    /// The other states whose allele is X with listed neighbours ([`Site::drop_spelled_states`],
    /// RJ-28's indel twin): each state's row, and the context rows that with X spell it.
    /// Their carriers are X's ALT reads; the diagnostic INDEL_SHARED names how many spell
    /// each whole ([`Site::spelled_x_spellings`]).
    pub(crate) x_spellings: Vec<(usize, Vec<usize>)>,
    /// What a covered telling base read confidently as neither allele does to a REF or ALT
    /// call ([`neither_rule`]).
    pub(crate) neither: NeitherRule,
    /// Which states a read reaching them only through an indel of its own loses
    /// ([`own_gap_rule`]).
    pub(crate) own_gap: OwnGapRule,
    /// The tandem repeats of the window ([`score::tandem_tracts`]): how far a read in reach
    /// of one may sit off its best alignment at no cost ([`score::stand_floor`]).
    tracts: Vec<(usize, usize, usize)>,
    /// Measurement only (`GBCMS_JUDGE_BAND=full`): every read on the full programme over its
    /// reach, no band (the yardstick of the band's rule).
    pub(crate) band_full: bool,
    /// What a confident base of the other allele, or a third, at X's telling bases does to
    /// a call ([`ref_base_rule`]).
    pub(crate) ref_base: RefBaseRule,
    /// At a substitution of two bases or more or a delins X: per genome position over the
    /// window and base, the reads whose own alignments read that base there confidently.
    tally: HashMap<(i64, u8), u32>,
    /// The guard's background, genome coordinates: its recurring single-base changes, and
    /// the positions it masks (any base). A base it explains is no allele's third base.
    background_bases: HashSet<(i64, u8)>,
    background_masks: Vec<i64>,
    /// Where a pure indel X's placements touch a contig edge (its repeat running to it, or X
    /// at the contig's first or last base: the base that tells its lengths apart lies past
    /// the edge, where a circular contig runs on at its start): that edge, genome
    /// coordinates, as (first base, one past the last).
    edge: (Option<i64>, Option<i64>),
    /// The rules' window of X's event (RJ-36), set once per site ([`Site::with_rule_window`]); None
    /// for an SNV, or where the rules lay none. A REF or ALT call holds it on every haplotype
    /// the call needs it on ([`Site::rule_columns`]).
    rule_window: Option<crate::counting::carrier::RuleWindow>,
}

/// Measurement only, TEMPORARY: what a covered telling base read confidently as neither
/// of the row's alleles there does to a REF or ALT call on a substitution of two bases or
/// more or a delins (`GBCMS_JUDGE_NEITHER`): `margin` (the default, decided 2026-10-24: the
/// margin alone decides, so a read one confident base from REF there is REF, and an ALT
/// call needing every changed base read leaves it depth only), or `other` (such a base
/// makes the read another allele, partial evidence, as an MNV read whose block is neither
/// allele counts under the rules and in GetBaseCounts). An SNV's third base is a state of
/// its site under either. Read when a site is built.
///
/// `other:N` moves such reads only at rows whose allele is under N bases ([`Site::x_size`]);
/// `recur:K` only where a neither base it reads is read the same at the same place by K
/// other reads of the row, by their own alignments ([`Site::recurrence`]); `window` only where
/// a neither base lies where both alleles' reads are read alike: a base a substitution changes
/// (not one it keeps, where the alleles agree), or within [`JUNCTION_WINDOW`] telling bases of
/// either end of a length change's (its junctions, as RJ-24 reads a long deletion; deeper in,
/// REF's molecules hold bases X's never do, so an error there would weigh on REF alone).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum NeitherRule {
    Margin,
    Other,
    Below(usize),
    Recur(u32),
    Window,
}

pub(crate) fn neither_rule() -> NeitherRule {
    let v = std::env::var("GBCMS_JUDGE_NEITHER").unwrap_or_default();
    match v.split_once(':') {
        None if v == "other" => NeitherRule::Other,
        None if v == "window" => NeitherRule::Window,
        Some(("other", n)) => n.parse().map_or(NeitherRule::Margin, NeitherRule::Below),
        Some(("recur", k)) => k.parse().map_or(NeitherRule::Margin, NeitherRule::Recur),
        _ => NeitherRule::Margin,
    }
}

/// Measurement only, TEMPORARY: with `GBCMS_JUDGE_NEITHER_TRACE=1`, every REF or ALT call on
/// a substitution of two bases or more or a delins traces what the read shows at X's telling
/// bases that is neither allele's (each such base's quality, place and recurrence), and its
/// mismatches elsewhere on the called haplotype ("judge neither" lines).
/// Measurement only, TEMPORARY: which states a read loses that it reaches only through an
/// indel of its own at the state's change (`GBCMS_JUDGE_OWNGAP`): `tie`, the default, another
/// allele tied with REF where X is beaten (the decided tie rule); `all`, any state (REF, X or
/// another allele) within the margin of the read's best, before the margin decides, for every
/// pair of states and for wins as for ties; `others`, as `all` for another allele's states
/// only, REF and X staying for the margin to weigh against each other. Read when a site is
/// built.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum OwnGapRule {
    Tie,
    All,
    Others,
}

/// RJ-23's equal windows at a long insertion (`GBCMS_JUDGE_LONG_INS`, read when a site is
/// built): `ReadOn`, the default (a REF or ALT call holds its allele's window from the anchor,
/// [`Site::equal_window`], read on for both alleles where the guard's masks hide the base
/// telling them apart, [`Site::read_on`]). Measurement only, TEMPORARY: `window` (the windows,
/// never read on: the first build of the windows); `off` (none of them: the judge before the
/// windows). The switch is retired when the sequence judge becomes the default (planned for
/// 6.8.0): `ReadOn`'s behaviour stays, and this enum, the switch and the tests of its other
/// values go.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum LongInsRule {
    ReadOn,
    Window,
    Off,
}

/// The long-insertion rule `GBCMS_JUDGE_LONG_INS` names (TEMPORARY, measurement only: see
/// [`LongInsRule`]); the default when unset or not one of `window` and `off`.
pub(crate) fn long_ins_rule() -> LongInsRule {
    match std::env::var("GBCMS_JUDGE_LONG_INS").as_deref() {
        Ok("window") => LongInsRule::Window,
        Ok("off") => LongInsRule::Off,
        _ => LongInsRule::ReadOn,
    }
}

pub(crate) fn own_gap_rule() -> OwnGapRule {
    match std::env::var("GBCMS_JUDGE_OWNGAP").as_deref() {
        Ok("all") => OwnGapRule::All,
        Ok("others") => OwnGapRule::Others,
        _ => OwnGapRule::Tie,
    }
}

/// Measurement only, TEMPORARY: what a confident base at one of X's telling bases that is
/// not the called allele's does to a REF or ALT call at a substitution of two bases or more
/// or a delins (`GBCMS_JUDGE_REFBASE`). `margin`, the default: the margin alone decides a
/// delins call, and an MNP's ALT call needs every base X changes read as X's (a third base
/// there leaves it depth only). `partial`: the other allele's base there (under the read's
/// own placement: at a delins, the other allele's base at the same telling index counted
/// from either end) is that allele's evidence, not an error, so the read is another
/// allele (RJ-25, RJ-28); a third base, neither allele's, is an error the margin forgives
/// (RJ-26), at an MNP as at a delins. Read when a site is built.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum RefBaseRule {
    Margin,
    Partial,
}

pub(crate) fn ref_base_rule() -> RefBaseRule {
    match std::env::var("GBCMS_JUDGE_REFBASE").as_deref() {
        Ok("partial") => RefBaseRule::Partial,
        _ => RefBaseRule::Margin,
    }
}

/// Measurement only: whether to trace each background item the respelling check weighs
/// (`GBCMS_JUDGE_RESPELL_TRACE=1`): its kind, direction, state and fate.
pub(crate) fn respell_trace() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var("GBCMS_JUDGE_RESPELL_TRACE").is_ok_and(|v| v == "1"))
}

pub(crate) fn neither_trace() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var("GBCMS_JUDGE_NEITHER_TRACE").is_ok_and(|v| v == "1"))
}

impl StateGraph {
    /// The bytes it holds on the heap (its graph's arrays and itself).
    fn heap_bytes(&self) -> usize {
        self.graph.heap_bytes() + std::mem::size_of::<StateGraph>()
    }
}

/// The bytes a set of state graphs holds.
pub(crate) fn graphs_bytes(graphs: &[StateGraph]) -> usize {
    graphs.iter().map(StateGraph::heap_bytes).sum::<usize>() + std::mem::size_of::<Vec<StateGraph>>()
}

/// The graph sets a site keeps, by the set of changes a read spans ([`Site::graphs_over`]): at
/// most [`OVER_KEPT`], each charged once to the thread's budget when it is kept (a
/// [`Scored`](super::decide::Scored) holding it again does not count it). Where a set does not
/// fit the budget none is kept from then on: a read's set is laid for it alone and dropped. The
/// bytes are given back when the site is dropped. A clone keeps none.
#[derive(Debug, Default)]
struct KeptGraphs {
    sets: std::cell::RefCell<HashMap<Vec<usize>, std::rc::Rc<Vec<StateGraph>>>>,
    /// The bytes charged for the sets kept.
    bytes: std::cell::Cell<usize>,
    /// Whether a set did not fit the budget (no more are kept).
    closed: std::cell::Cell<bool>,
}

impl Clone for KeptGraphs {
    fn clone(&self) -> Self {
        Self::default()
    }
}

impl Drop for KeptGraphs {
    fn drop(&mut self) {
        super::release_kept(self.bytes.get());
    }
}

impl KeptGraphs {
    /// The set kept for `spanned`, if any.
    fn get(&self, spanned: &[usize]) -> Option<std::rc::Rc<Vec<StateGraph>>> {
        self.sets.borrow().get(spanned).cloned()
    }

    /// Keeps `graphs` for `spanned` where fewer than [`OVER_KEPT`] are kept and the set fits the
    /// thread's budget, charging it once; whether it was kept.
    fn keep(&self, spanned: &[usize], graphs: &std::rc::Rc<Vec<StateGraph>>) -> bool {
        let mut sets = self.sets.borrow_mut();
        if self.closed.get() || sets.len() >= OVER_KEPT {
            return false;
        }
        let add = graphs_bytes(graphs) + spanned.len() * 8 + 64;
        if !super::charge_kept(add) {
            self.closed.set(true);
            return false;
        }
        self.bytes.set(self.bytes.get() + add);
        sets.insert(spanned.to_vec(), graphs.clone());
        true
    }

    /// Tests only: the sets kept and the bytes charged for them.
    #[cfg(test)]
    fn state(&self) -> (usize, usize) {
        (self.sets.borrow().len(), self.bytes.get())
    }
}

/// One state of X's site and its graph: the window with the state's row applied (none for
/// REF's bases) and every context row in reach that can lie with it as a bubble.
#[derive(Debug, Clone)]
pub(crate) struct StateGraph {
    pub(crate) class: Class,
    /// The state's row (X is 0), None for REF's bases.
    pub(crate) row: Option<usize>,
    pub(crate) graph: Graph,
    /// An earlier state whose graph is laid out alike, and the first base where their bases
    /// differ ([`Graph::layout_until`]): a substitution's site states differ at its bases
    /// alone, so a read's programme takes the band and the columns before them from that
    /// state's ([`graph::decided_states`]); and the first earlier state of its frame
    /// ([`graph::Kin`]: REF's graph, not cut at a substitution's span, beside its states), whose
    /// band and first columns it takes where the read's band over the two is equal.
    pub(crate) share: graph::Share,
}

/// A site's state graphs read where they are ([`graph::decided_over`]).
impl graph::States for [StateGraph] {
    fn count(&self) -> usize {
        self.len()
    }
    fn graph(&self, i: usize) -> &Graph {
        &self[i].graph
    }
    fn share(&self, i: usize) -> graph::Share {
        self[i].share
    }
}

/// The rows a site is built from, besides X: the input's other rows within reach (a
/// state where at X's site, else a context), the other alleles the reads show at the
/// locus (states), and the background changes recurring there (contexts only).
#[derive(Debug, Default, Clone)]
pub(crate) struct Candidates {
    pub(crate) listed: Vec<Row>,
    pub(crate) discovered: Vec<Row>,
    pub(crate) background: Vec<Row>,
    /// Genome positions where a change recurs beside the event that may take any base
    /// (the guard's masks): every haplotype takes any base there, unless a row it applies
    /// covers it, so a read's base there tells no haplotype from another.
    pub(crate) masked: Vec<i64>,
    /// Indels the reads' own alignments write recurringly (any length), each with the
    /// reads (indices into the site's reads) that write it: states where they lie at X's
    /// site and those reads' bases tell them from X and REF, else left out.
    pub(crate) found: Vec<(Row, Vec<usize>)>,
    /// The contig's edges inside the window, genome coordinates: its first base where the
    /// window would run past its start, one past its last where it would run past its end.
    pub(crate) edges: (Option<i64>, Option<i64>),
}

/// Measurement only, TEMPORARY: which of the judge's other-allele options are on
/// (`GBCMS_JUDGE_OTHER`, comma-separated: `runs` the other lengths of X's repeat as
/// states, `found` the indels the reads write at X's site as states (`foundK`: written by
/// K reads, default [`FOUND_MIN_READS`]; `found3` the guard's floor), `told` or `toldK`
/// for which of them stay states ([`FoundRule`]), `fit` the absolute-fit check, `edges` the check
/// passing over indels inside a long event's own bases; `none`; `both` runs, found and
/// fit). Default `found,fit,told,edges`.
#[derive(Clone, Copy, Debug)]
pub(crate) struct OtherOption {
    pub(crate) runs: bool,
    pub(crate) found: bool,
    pub(crate) fit: bool,
    /// Which found alleles stay states ([`Site::drop_graph_spellings`]).
    pub(crate) rule: FoundRule,
    /// The fit check passes over an indel wholly inside a long event's own bases
    /// ([`Site::long_interior`]).
    pub(crate) edges: bool,
    /// The reads that must write an indel (and [`GUARD_REF_SHARE`] of the site's) for it to
    /// be found (`foundK`; default [`FOUND_MIN_READS`]).
    pub(crate) found_min: u32,
}

/// Reads whose own alignments write an indel (with [`GUARD_REF_SHARE`] of the site's
/// reads) that make it a candidate state: two reads writing one allele make it a
/// candidate, as two reads showing an allele do for the community's callers (GATK's
/// assembly-graph pruning, FreeBayes's `--min-alternate-count`); whether it is a state is
/// the reads' telling it from X and REF ([`FoundRule`]), not the aligner's writing it. A
/// sibling allele whose carriers mostly end inside a repeat, or soft-clip its end, is
/// written whole by few reads but told apart by many.
pub(crate) const FOUND_MIN_READS: u32 = 2;

/// Measurement only, TEMPORARY: which found alleles stay site states. A read ending inside
/// X's own bases (a long insertion's first bases, one copy of a deleted duplication, a
/// repeat X lengthens) writes the part of X it holds as another indel; that spelling is
/// X's, never another allele, while a sibling allele its few reads spell partially is
/// another allele all the same. A read *tells* a found allele where its best haplotype
/// holding it beats every haplotype carrying X and every one holding REF's bases by
/// [`DELTA`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum FoundRule {
    /// Every found allele at X's site is a state (no token).
    All,
    /// `told`: RJ-25's presence test ([`is_found`]) over fragments, those a read of which tells
    /// it against those spelling the allele it is nearest (the given allele that beats it on
    /// them, [`Site::nearer_given`]); `toldK`: K reads.
    Told(usize),
}

pub(crate) fn other_option() -> OtherOption {
    static OPT: std::sync::OnceLock<OtherOption> = std::sync::OnceLock::new();
    *OPT.get_or_init(|| parse_other(&std::env::var("GBCMS_JUDGE_OTHER").unwrap_or_else(|_| "found,fit,told,edges".into())))
}

fn parse_other(v: &str) -> OtherOption {
    let v = match v {
        "both" => "runs,found,fit".to_string(),
        "states" => "runs,found".to_string(),
        other => other.to_string(),
    };
    let tokens: Vec<&str> = v.split(',').map(str::trim).collect();
    let on = |k: &str| tokens.contains(&k);
    let numbered = |stem: &str| {
        tokens.iter().find_map(|t| t.strip_prefix(stem).and_then(|n| if n.is_empty() { Some(0) } else { n.parse().ok() }))
    };
    let rule = numbered("told").map_or(FoundRule::All, FoundRule::Told);
    let found = numbered("found");
    let found_min = found.filter(|&k| k > 0).map_or(FOUND_MIN_READS, |k| k as u32);
    OtherOption { runs: on("runs"), found: found.is_some(), fit: on("fit"), rule, edges: on("edges"), found_min }
}

/// An event's own bases from which an indel inside them, away from its ends, is a change
/// on its molecule rather than another allele of it (the length from which the rules
/// judge a deletion at its junction and expect no read to hold an allele whole).
const LONG_EVENT: i64 = crate::counting::junction::LONG_DELETION as i64;
/// Bases inside a long event's ends where an indel still meets its junction.
const EDGE: i64 = 1;
/// A long deletion's deleted bases, past its microhomology, that a read over its anchor
/// reads to tell REF from it (RJ-24's REF window: four clean bases of the deleted bases).
pub(crate) const JUNCTION_WINDOW: i64 = 4;

/// Read bases in a row reading the reference that end an allele the read spells.
const SPELL_STOP: usize = 3;

/// Masks this many bases in a row or more are a shifted molecule's, not applied.
const MASK_RUN: usize = 3;

/// The longest repeat the most units may be added to or taken from: unit length.
const RUN_MAX_UNIT: usize = 6;
/// Units added to or taken from a run for the other lengths of it a site holds.
const RUN_STEPS: [i64; 4] = [-2, -1, 1, 2];

/// The longest tandem run of unit `p` in `h` with a unit starting or ending at the
/// boundary `edge` (before base `edge`): `[lo, hi)`, at least that one unit long.
fn run_through(h: &[u8], edge: usize, p: usize) -> (usize, usize) {
    let grow = |mut lo: usize, mut hi: usize| {
        while lo >= 1 && h[lo - 1] == h[lo - 1 + p] {
            lo -= 1;
        }
        while hi < h.len() && h[hi] == h[hi - p] {
            hi += 1;
        }
        (lo, hi)
    };
    let right = (edge + p <= h.len()).then(|| grow(edge, edge + p));
    let left = (edge >= p).then(|| grow(edge - p, edge));
    [right, left].into_iter().flatten().max_by_key(|&(lo, hi)| hi - lo).unwrap_or((edge, edge))
}

/// The repeat X's length change lengthens or shortens: the longest run (unit `p` up to
/// [`RUN_MAX_UNIT`], dividing the change, two copies or more) on the longer allele that
/// holds as many of the bases where the alleles differ as the change adds, and the run
/// of that unit through the same place on the shorter allele. Per allele (REF, then X),
/// its run `[lo, hi)` in that allele's coordinates, with the unit length. None when X
/// keeps the length or lies in no such repeat.
fn x_run(x: &Row, start: i64, w: &[u8]) -> Option<([(usize, usize); 2], usize)> {
    let d = x.alt_al.len() as i64 - x.ref_al.len() as i64;
    if d == 0 {
        return None;
    }
    let (xs, xe) = ((x.pos - start) as usize, (x.end() - start) as usize);
    let (on_ref, on_alt) = telling(x);
    let hx: Vec<u8> = [&w[..xs], &x.alt_al[..], &w[xe..]].concat();
    let alleles = [(w, xs + on_ref.start, xs + on_ref.end), (&hx[..], xs + on_alt.start, xs + on_alt.end)];
    let (long, short) = if d > 0 { (1, 0) } else { (0, 1) };
    let k = d.unsigned_abs() as usize;
    let (h, a, b) = alleles[long];
    let mut best: Option<(usize, usize, usize)> = None;
    for p in (1..=RUN_MAX_UNIT).filter(|p| k.is_multiple_of(*p)) {
        for edge in [a, b] {
            let (lo, hi) = run_through(h, edge, p);
            let held = hi.min(b).saturating_sub(lo.max(a));
            if hi - lo >= 2 * p && hi - lo >= 3 && held >= k && best.is_none_or(|(l, e, _)| hi - lo > e - l) {
                best = Some((lo, hi, p));
            }
        }
    }
    let (lo, hi, p) = best?;
    let (hs, sa, sb) = alleles[short];
    let on_short = [sa, sb].into_iter().map(|edge| run_through(hs, edge, p)).max_by_key(|&(l, e)| e - l)?;
    let mut runs = [(0, 0); 2];
    runs[long] = (lo, hi);
    runs[short] = on_short;
    Some((runs, p))
}

/// The other lengths of the repeat X's change lengthens or shortens ([`x_run`]), on REF
/// and on X: each allele with one or two units of it more or fewer, as rows over the
/// window. Another length of the repeat is another allele (partial evidence), never
/// REF or X.
fn run_alleles(x: &Row, start: i64, w: &[u8]) -> Vec<Row> {
    let Some((runs, p)) = x_run(x, start, w) else {
        return Vec::new();
    };
    let (xs, xe) = ((x.pos - start) as usize, (x.end() - start) as usize);
    let hx: Vec<u8> = [&w[..xs], &x.alt_al[..], &w[xe..]].concat();
    let mut out = Vec::new();
    for (h, (lo, hi)) in [(w, runs[0]), (&hx[..], runs[1])] {
        for k in RUN_STEPS {
            let alt: Vec<u8> = if k > 0 {
                if hi - lo < p {
                    continue;
                }
                let unit = &h[lo..lo + p];
                [&h[..lo], &unit.repeat(k as usize)[..], &h[lo..]].concat()
            } else {
                let cut = p * k.unsigned_abs() as usize;
                if hi - lo < cut {
                    continue;
                }
                [&h[..lo], &h[lo + cut..]].concat()
            };
            if let Some(r) = row_between(w, &alt, start) {
                out.push(r);
            }
        }
    }
    out
}

/// The longest unit an imperfect repeat's period is looked for up to.
const APPROX_MAX_UNIT: usize = 50;

/// The repeat, perfect or not, holding the bases `[a, b)` of `h`: the longest stretch
/// around them where each base mostly repeats the one a unit before it (a unit of up to
/// [`APPROX_MAX_UNIT`] bases; a unit of 5 or more may differ at one base in a unit's
/// length, as the units of a VNTR do), the smallest unit reaching it; at least two units
/// past the bases. `[lo, hi)`, or None.
fn approx_repeat(h: &[u8], a: usize, b: usize) -> Option<(usize, usize)> {
    let k = b - a;
    let mut best: Option<(usize, usize)> = None;
    for p in 1..=APPROX_MAX_UNIT.min(h.len() / 2) {
        let slack = usize::from(p >= 5);
        // right: base i repeats base i - p
        let mut hi = b.max(p);
        let mut misses: std::collections::VecDeque<usize> = std::collections::VecDeque::new();
        let mut last_good = hi;
        while hi < h.len() {
            if h[hi] != h[hi - p] {
                misses.push_back(hi);
            }
            while misses.front().is_some_and(|&m| m + p <= hi) {
                misses.pop_front();
            }
            if misses.len() > slack {
                break;
            }
            if h[hi] == h[hi - p] {
                last_good = hi + 1;
            }
            hi += 1;
        }
        let hi = last_good;
        // left: base j repeats base j + p
        let mut lo = a;
        misses.clear();
        let mut first_good = lo;
        while lo >= 1 && lo - 1 + p < h.len() {
            let j = lo - 1;
            if h[j] != h[j + p] {
                misses.push_back(j);
            }
            while misses.front().is_some_and(|&m| m >= j + p) {
                misses.pop_front();
            }
            if misses.len() > slack {
                break;
            }
            if h[j] == h[j + p] {
                first_good = j;
            }
            lo -= 1;
        }
        let lo = first_good;
        // the changed bases must follow the period too
        let inside = (a.max(p)..b).filter(|&i| h[i] == h[i - p]).count();
        let checked = b.saturating_sub(a.max(p));
        if checked > 0 && inside * 10 < checked * 9 {
            continue;
        }
        if hi - lo >= k + 2 * p && best.is_none_or(|(l, e)| hi - lo > e - l) {
            best = Some((lo, hi));
        }
    }
    best
}

/// X's site in window coordinates `[s, e)`, where another indel in a read makes it
/// another allele (RJ-7; #290: another length of the repeat X lengthens, wherever it is
/// written in it): for a length change its discrimination window (every place it can
/// sit, `place` in genome coordinates, with a base each side), the repeat it lengthens
/// or shortens ([`x_run`]) and the repeat, perfect or not, its changed bases lie in
/// ([`approx_repeat`]), on REF, with a base each side; else its REF span.
fn x_site(x: &Row, start: i64, w: &[u8], place: (i64, i64)) -> (i64, i64) {
    let (xs, xe) = (x.pos - start, x.end() - start);
    if !x.changes_length() {
        return (xs, xe);
    }
    let (mut s, mut e) = (place.0 - start, place.1 - start + 1);
    if let Some((runs, _)) = x_run(x, start, w) {
        s = s.min(runs[0].0 as i64 - 1);
        e = e.max(runs[0].1 as i64 + 1);
    }
    // the repeat on the longer allele, in REF coordinates
    let d = x.alt_al.len() as i64 - x.ref_al.len() as i64;
    let (on_ref, on_alt) = telling(x);
    let (xs_u, xe_u) = (xs as usize, xe as usize);
    // REF's repeat at the bases X changes (for an insertion, at its junction), and the
    // longer allele's, in REF coordinates.
    let mut found = vec![approx_repeat(w, xs_u + on_ref.start, xs_u + on_ref.end).map(|(lo, hi)| (lo as i64, hi as i64))];
    if d > 0 {
        let hx: Vec<u8> = [&w[..xs_u], &x.alt_al[..], &w[xe_u..]].concat();
        let (a, b) = (xs_u + on_alt.start, xs_u + on_alt.end);
        found.push(approx_repeat(&hx, a, b).map(|(lo, hi)| {
            let back = |p: usize| if p <= a { p as i64 } else if p >= b { p as i64 - d } else { a as i64 };
            (back(lo), back(hi))
        }));
    }
    for (lo, hi) in found.into_iter().flatten() {
        s = s.min(lo - 1);
        e = e.max(hi + 1);
    }
    (s.max(0), e.min(w.len() as i64))
}

/// Where `r` (a same-length change over every base a substitution `x` changes) reads
/// X's or REF's bases at X's changed bases: its other changes, one row per base; else
/// None.
fn split_beside(x: &Row, r: &Row) -> Option<Vec<Row>> {
    if x.changes_length() || r.changes_length() || r.pos > x.pos || r.end() < x.end() {
        return None;
    }
    let at = |p: i64| (p - r.pos) as usize;
    let (on_ref, _) = telling(x);
    let span = (x.pos + on_ref.start as i64)..(x.pos + on_ref.end as i64);
    let reads_x = span.clone().all(|p| r.alt_al[at(p)] == x.alt_al[(p - x.pos) as usize]);
    let reads_ref = span.clone().all(|p| r.alt_al[at(p)] == r.ref_al[at(p)]);
    if !(reads_x || reads_ref) {
        return None;
    }
    Some(
        (r.pos..r.end())
            .filter(|p| !span.contains(p) && r.alt_al[at(*p)] != r.ref_al[at(*p)])
            .map(|p| Row::new(p, &r.ref_al[at(p)..=at(p)], &r.alt_al[at(p)..=at(p)]))
            .collect(),
    )
}

/// The row turning `w` (starting at genome `start`) into `h`: their differing bases,
/// anchored on the base before them when one side is empty. None when they are equal.
fn row_between(w: &[u8], h: &[u8], start: i64) -> Option<Row> {
    let short = w.len().min(h.len());
    let pre = w.iter().zip(h).take_while(|(a, b)| a == b).count().min(short);
    if pre == short && w.len() == h.len() {
        return None;
    }
    let suf = w.iter().rev().zip(h.iter().rev()).take(short - pre).take_while(|(a, b)| a == b).count();
    let (mut s, we, he) = (pre, w.len() - suf, h.len() - suf);
    if s == we || s == he {
        s = s.checked_sub(1)?;
    }
    Some(Row::new(start + s as i64, &w[s..we], &h[s..he]))
}

/// Which of the guard's background (its recurring changes, any-base masks and recurring
/// indels beside the event) and of the found alleles the judge keeps as contexts
/// (`GBCMS_JUDGE_BACKGROUND`): `respell`, the default (decided 2026-10-27), all but the items
/// that respell the site's own candidate sequences ([`respellings`]), alone or joined into
/// one change at X's site, either way, for any state and any X, where no read needs them, the
/// masks kept; and, for measurement only, `asis` (the narrow rule it generalises: at a
/// substitution X, a recurring indel with which REF reads as X, left out where no read needs
/// it, the rest kept) and `off` (none of the background, the found alleles kept). Read when
/// a site is built.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum BackgroundRule {
    AsIs,
    Respell,
    Off,
}

pub(crate) fn background_rule() -> BackgroundRule {
    static RULE: std::sync::OnceLock<BackgroundRule> = std::sync::OnceLock::new();
    *RULE.get_or_init(|| {
        let v = std::env::var("GBCMS_JUDGE_BACKGROUND").unwrap_or_default();
        parse_background(&v).unwrap_or_else(|| {
            log::warn!("GBCMS_JUDGE_BACKGROUND={v:?} is not respell, asis or off; the default, respell, is used");
            BackgroundRule::Respell
        })
    })
}

fn parse_background(v: &str) -> Option<BackgroundRule> {
    match v {
        "respell" | "" => Some(BackgroundRule::Respell),
        "asis" => Some(BackgroundRule::AsIs),
        "off" => Some(BackgroundRule::Off),
        _ => None,
    }
}

/// Context rows nearest X's site, every set of them weighed on each side, when asking
/// whether a background item respells a candidate sequence ([`respellings`]).
const RESPELL_MAX_ROWS: usize = 5;

/// The stretch of the window a read over X's site can reach (genome `[lo, hi)`), spelled
/// with rows applied.
struct Stretch<'a> {
    reference: &'a [u8],
    start: i64,
    lo: i64,
    hi: i64,
}

impl Stretch<'_> {
    /// The stretch with `rows` applied (none meeting another, each inside it) and `wild`
    /// taking any base where no applied row covers it; None otherwise.
    fn spell(&self, rows: &[&Row], wild: &[i64]) -> Option<Vec<u8>> {
        let mut order: Vec<&Row> = rows.to_vec();
        order.sort_by_key(|r| (r.pos, r.end()));
        if order.iter().any(|r| r.pos < self.lo || r.end() > self.hi) || order.windows(2).any(|w| w[0].end() > w[1].pos) {
            return None;
        }
        let at = |p: i64| (p - self.start) as usize;
        let mut seq = self.reference[at(self.lo)..at(self.hi)].to_vec();
        for &m in wild {
            if (self.lo..self.hi).contains(&m) && !order.iter().any(|r| r.pos <= m && m < r.end()) {
                seq[(m - self.lo) as usize] = WILD;
            }
        }
        for r in order.iter().rev() {
            seq.splice((r.pos - self.lo) as usize..(r.end() - self.lo) as usize, r.alt_al.iter().copied());
        }
        Some(seq)
    }

    /// Genome position `p` in the stretch spelled with `rows`: past each row ending at or
    /// before it by the row's length change (one inside a row at the row's start).
    fn at(&self, rows: &[&Row], p: i64) -> i64 {
        let mut q = p - self.lo;
        for r in rows {
            if r.end() <= p {
                q += r.alt_al.len() as i64 - r.ref_al.len() as i64;
            } else if r.pos < p {
                q -= p - r.pos;
            }
        }
        q
    }
}

/// Spellings of the stretch: the rows applied to each, and its bases.
type Spellings<'r> = Vec<(Vec<&'r Row>, Vec<u8>)>;

/// How far two spellings agree from their left (or, `right`, their right) end, a
/// [`WILD`] base on either side matching any.
fn agree(a: &[u8], b: &[u8], right: bool) -> usize {
    let eq = |(x, y): (&u8, &u8)| x == y || *x == WILD || *y == WILD;
    if right {
        a.iter().rev().zip(b.iter().rev()).take_while(|&p| eq(p)).count()
    } else {
        a.iter().zip(b.iter()).take_while(|&p| eq(p)).count()
    }
}

/// Which of the guard's background items respell the site's own candidate sequences:
/// per change row in `rows` and per any-base mask in `masks` (genome positions), whether
/// with it one of REF and another candidate sequence (X, or another allele at X's site,
/// `states` with X first) spells the other over a read reaching X's site, where without
/// it the two differ there: 2 where it turns one into the other whole (a recurring
/// indel with which X spells REF's haplotype in a repeat), 1 where only over a read (a
/// mask on a duplication's one telling base; also a real change beside a repeat, which
/// only the reads can tell apart: [`Site::build_backed`] asks them), 0 where not. Such an
/// item is the aligner's respelling of the row's allele, not a change beside the event:
/// as a context it would tie the reads that tell the candidates apart.
///
/// With `one_way`, only REF with the item spelling a candidate counts (not a candidate with
/// it spelling REF); [`respell_directions`] weighs either direction alone.
///
/// Reads are taken as placed, of length `l`: one reading in from the left flank tells two
/// spellings apart once it passes the first base where they differ, so an item that moves
/// that base on, where it lies at X's site or within a read of it, unmakes the telling
/// (and from the right flank alike). Contexts are the other rows (`others`, the
/// [`RESPELL_MAX_ROWS`] nearest X's site), every set of them that can lie together, on
/// either side, so a read's other differences are explained as the judge would.
#[allow(clippy::too_many_arguments)]
fn respellings<'r>(
    reference: &[u8],
    start: i64,
    site: (i64, i64),
    l: i64,
    states: &'r [Row],
    others: &'r [Row],
    rows: &'r [Row],
    masks: &[i64],
) -> (Vec<u8>, Vec<u8>) {
    respell_levels(reference, start, site, l, states, others, rows, masks, false)
}

/// [`respellings`], with `one_way` as it says.
#[allow(clippy::too_many_arguments)]
fn respell_levels<'r>(
    reference: &[u8],
    start: i64,
    site: (i64, i64),
    l: i64,
    states: &'r [Row],
    others: &'r [Row],
    rows: &'r [Row],
    masks: &[i64],
    one_way: bool,
) -> (Vec<u8>, Vec<u8>) {
    respell_directions(reference, start, site, l, states, others, rows, masks, (true, !one_way))
}

/// Measurement only: [`respell_levels`] weighing REF with the item spelling a candidate
/// (`dirs.0`) and a candidate with it spelling REF (`dirs.1`), each where asked.
#[allow(clippy::too_many_arguments)]
fn respell_directions<'r>(
    reference: &[u8],
    start: i64,
    site: (i64, i64),
    l: i64,
    states: &'r [Row],
    others: &'r [Row],
    rows: &'r [Row],
    masks: &[i64],
    dirs: (bool, bool),
) -> (Vec<u8>, Vec<u8>) {
    let st = Stretch { reference, start, lo: (site.0 - l).max(start), hi: (site.1 + l).min(start + reference.len() as i64) };
    let inside = |r: &Row| r.pos >= st.lo && r.end() <= st.hi;
    let meet = |a: &Row, b: &Row| a.pos < b.end() && b.pos < a.end();
    let near = |r: &Row| (r.pos - site.1).max(site.0 - r.end()).max(0);
    let (mut out_rows, mut out_masks) = (vec![0u8; rows.len()], vec![0u8; masks.len()]);
    if !states.iter().all(&inside) {
        return (out_rows, out_masks);
    }
    // The context pool: the other rows and the background, each once, nearest first.
    let mut all: Vec<&'r Row> = Vec::new();
    for r in others.iter().chain(rows).filter(|r| inside(r)) {
        if !all.contains(&r) {
            all.push(r);
        }
    }
    all.sort_by_key(|r| (near(r), r.pos));
    // Every set of the pool (the item weighed left out) that can lie together.
    let sets_without = |item: Option<&Row>| -> Vec<Vec<&'r Row>> {
        let pool: Vec<&'r Row> = all.iter().copied().filter(|r| item.is_none_or(|b| *r != b)).take(RESPELL_MAX_ROWS).collect();
        (0u32..1 << pool.len())
            .map(|m| (0..pool.len()).filter(|i| m >> i & 1 == 1).map(|i| pool[i]).collect::<Vec<_>>())
            .filter(|c| c.iter().enumerate().all(|(i, a)| c[i + 1..].iter().all(|b| !meet(a, b))))
            .collect()
    };
    // A side's spellings: (its rows, the stretch spelled) for each set it can lie with.
    let side = |sets: &[Vec<&'r Row>], state: Option<&'r Row>, item: Option<&'r Row>, wild: &[i64]| -> Spellings<'r> {
        sets.iter()
            .filter_map(|c| {
                let rows: Vec<&Row> = state.into_iter().chain(item).chain(c.iter().copied()).collect();
                st.spell(&rows, wild).map(|h| (rows, h))
            })
            .collect()
    };
    // How far `with` reads into one of `target`'s spellings past where `without` does,
    // from a first difference at X's site or within a read of it (`target_m`: the target
    // spelled with the item, where the item is a mask on every spelling): 2 where a `with`
    // spelling is the target whole (the item turns one candidate into the other), 1
    // where it reads further over a read only, 0 where it does not.
    let unmakes = |target: &Spellings, target_m: Option<&Spellings>, without: &Spellings, with: &Spellings| -> u8 {
        let mut level = 0u8;
        for (k, (t_rows, t)) in target.iter().enumerate() {
            let tm = target_m.map_or(t, |m| &m[k].1);
            let (ts, te) = (st.at(t_rows, site.0), st.at(t_rows, site.1));
            let n = t.len() as i64;
            for right in [false, true] {
                let (Some(before), Some(after)) = (
                    without.iter().map(|(_, h)| agree(h, t, right) as i64).max(),
                    with.iter().map(|(_, h)| agree(h, tm, right) as i64).max(),
                ) else {
                    continue;
                };
                // the first difference reading in from that side, as a position from it
                let (s0, e0) = if right { (n - te, n - ts) } else { (ts, te) };
                if after > before && before + 1 >= s0 && before < e0 + l - 1 {
                    let whole = with.iter().any(|(_, h)| h.len() == tm.len() && agree(h, tm, false) == h.len());
                    level = level.max(if whole { 2 } else { 1 });
                }
            }
        }
        level
    };
    for state in states {
        for (i, b) in rows.iter().enumerate() {
            if out_rows[i] == 2 || !inside(b) {
                continue;
            }
            let sets = sets_without(Some(b));
            let (refs, alts) = (side(&sets, None, None, &[]), side(&sets, Some(state), None, &[]));
            // REF with the item spells the candidate, or the candidate with it spells REF.
            let with_b: Vec<Vec<&'r Row>> = sets.iter().filter(|c| c.iter().all(|r| !meet(r, b))).cloned().collect();
            let ref_b = side(&with_b, None, Some(b), &[]);
            let alt_b = if meet(b, state) { Vec::new() } else { side(&with_b, Some(state), Some(b), &[]) };
            let back = if dirs.1 { unmakes(&refs, None, &alts, &alt_b) } else { 0 };
            let forth = if dirs.0 { unmakes(&alts, None, &refs, &ref_b) } else { 0 };
            out_rows[i] = out_rows[i].max(forth).max(back);
        }
        let sets = sets_without(None);
        let (refs, alts) = (side(&sets, None, None, &[]), side(&sets, Some(state), None, &[]));
        for (i, &m) in masks.iter().enumerate() {
            if out_masks[i] == 2 || !(st.lo..st.hi).contains(&m) {
                continue;
            }
            // the mask on every spelling: REF's against the candidate's, both masked
            let (refs_m, alts_m) = (side(&sets, None, None, &[m]), side(&sets, Some(state), None, &[m]));
            if alts_m.len() == alts.len() {
                out_masks[i] = out_masks[i].max(unmakes(&alts, Some(&alts_m), &refs, &refs_m));
            }
        }
    }
    (out_rows, out_masks)
}

/// The context rows a site is built without (the respelling check's).
#[derive(Debug, Clone, Default)]
struct Dropped {
    rows: Vec<Row>,
}

/// Whether a read's aligned span reaches `r`.
fn reaches(read: &ReadView, r: &Row) -> bool {
    read.ref_start < r.end() && r.pos < read.ref_end
}

/// A row's type as a trace names it: SNV, MNV, INS, DEL or DELINS.
fn x_type(r: &Row) -> &'static str {
    let (on_ref, on_alt) = telling(r);
    match (r.ref_al.len() == r.alt_al.len(), on_ref.is_empty(), on_alt.is_empty()) {
        (true, _, _) if on_ref.len() <= 1 => "SNV",
        (true, _, _) => "MNV",
        (false, true, _) => "INS",
        (false, _, true) => "DEL",
        _ => "DELINS",
    }
}

/// A row as a trace names it.
fn named(r: &Row) -> String {
    format!("{}:{}>{}", r.pos + 1, String::from_utf8_lossy(&r.ref_al), String::from_utf8_lossy(&r.alt_al))
}

/// The read-need test over one site build's reads ([`ReadNeed::needed_by`]), its work shared
/// across the items it weighs: the reads alike in all the graph scorer reads of them (their
/// bases, masked, their aligned positions and their span) scored once and weighed by their
/// number, and each such group's call on the site with every item (`kept`) made once.
struct ReadNeed<'r> {
    /// One read per group of reads alike, with the number of reads it stands for, in the order
    /// the reads first give them.
    groups: Vec<(&'r ReadView, usize)>,
    /// Each group's call on `kept`, once made.
    kept: Vec<Option<super::decide::Call>>,
    /// A workspace per state graph, reused across the reads and the items.
    wss: Vec<Workspace>,
}

/// What the graph scorer reads of a read ([`Site::graph_read`]): its bases (masked), their
/// aligned positions, and its aligned span.
type GraphReadKey<'r> = (&'r [u8], &'r [i64], i64, i64);

impl<'r> ReadNeed<'r> {
    fn new(reads: &'r [ReadView]) -> Self {
        let mut at: HashMap<GraphReadKey<'r>, usize, std::hash::BuildHasherDefault<super::ViewHasher>> = HashMap::default();
        let mut groups: Vec<(&'r ReadView, usize)> = Vec::new();
        for r in reads {
            let g = *at.entry((&r.seq[..], &r.refpos[..], r.ref_start, r.ref_end)).or_insert_with(|| {
                groups.push((r, 0));
                groups.len() - 1
            });
            groups[g].1 += 1;
        }
        let kept = vec![None; groups.len()];
        ReadNeed { groups, kept, wss: Vec::new() }
    }

    /// Whether the reads reaching `item` need it, every read reaching it weighed, in no order
    /// (a cap on the reads, or an order among them, would make the answer depend on the site's
    /// depth and on which reads come first): on [`FOUND_MIN_READS`] of them and
    /// [`GUARD_REF_SHARE`] of all of them, a read the site's candidate sequences call REF or ALT
    /// with it (`kept`, the same site for every item asked) gets another call without it
    /// (`without`). An item no read needs for its call (a germline deletion beside the row
    /// does: its reads keep their call only with it) explains none of their differences. The
    /// reads are weighed until the answer is fixed ([`weighed`]).
    fn needed_by(&mut self, kept: &Site, without: &Site, item: &Row) -> bool {
        let near: Vec<usize> = (0..self.groups.len()).filter(|&g| reaches(self.groups[g].0, item)).collect();
        let weights: Vec<usize> = near.iter().map(|&g| self.groups[g].1).collect();
        let floor = GUARD_REF_SHARE * weights.iter().sum::<usize>() as f64;
        let met = |need: usize| need as u32 >= FOUND_MIN_READS && need as f64 >= floor;
        weighed(&weights, met, |i| {
            let (g, read) = (near[i], self.groups[near[i]].0);
            let with = *self.kept[g].get_or_insert_with(|| call(kept, read, &mut self.wss));
            matches!(with, super::decide::Call::Alt | super::decide::Call::Ref) && call(without, read, &mut self.wss) != with
        })
    }
}

/// Whether `met` holds of the reads `needs` holds of, counted: the reads come in groups, group
/// `i` of `weights[i]` reads, each read of a group as its group. `met` holds of any count at or
/// above the least it holds of (as the read-need test's floors do), and the count only grows as
/// groups are weighed, so the weighing stops once the count meets it, or once the groups not yet
/// weighed cannot bring it there: the answer is the one every group gives.
fn weighed(weights: &[usize], met: impl Fn(usize) -> bool, mut needs: impl FnMut(usize) -> bool) -> bool {
    let (mut need, mut left) = (0usize, weights.iter().sum::<usize>());
    for (i, &n) in weights.iter().enumerate() {
        if met(need) {
            return true;
        }
        if !met(need + left) {
            return false;
        }
        left -= n;
        if needs(i) {
            need += n;
        }
    }
    met(need)
}

/// A read's call on a site's graphs from its best score per class, every state scored at once
/// ([`graph::decided_states`]: each state's score is the one it gets alone), a workspace per
/// state from `wss` (grown to the site's states).
fn call(site: &Site, read: &ReadView, wss: &mut Vec<Workspace>) -> super::decide::Call {
    let gr = site.graph_read(read);
    let k = site.graphs.len();
    if wss.len() < k {
        wss.resize_with(k, Workspace::default);
    }
    let decided = graph::decided_over(&ShortReads, &gr, &site.graphs[..], &mut wss[..k]);
    let mut best: [Option<i32>; 3] = [None; 3];
    for (g, &(s, _)) in site.graphs.iter().zip(&decided) {
        let b = &mut best[g.class as usize];
        *b = Some(b.map_or(s, |v| v.max(s)));
    }
    super::decide::decide(best)
}

/// Context items (the guard's background, the found contexts) weighed together when
/// asking whether a set of them spells one change at X's site ([`joined_at_site`]).
const JOINED_MAX_ROWS: usize = 6;

/// Per item of `items` (context rows none of which meets X alone), whether it belongs to a
/// set of them that, applied to REF together, spells one change (the minimal row between
/// REF and that spelling) that `meets_x`, the set's every item needed for it: a carrier's
/// event the aligner wrote as two indels on either side of X (chr16:23024630 TA>AC, HG002:
/// a 7 bp deletion and an inserted C spelling X with a 6 bp deletion beside it). Such a
/// set is an allele at X's site, not context: with REF it would spell the carrier.
/// Weighed over the [`JOINED_MAX_ROWS`] items nearest X's `site` within a read (`l`) of it.
fn joined_at_site(reference: &[u8], start: i64, site: (i64, i64), l: i64, items: &[Row], meets_x: impl Fn(&Row) -> bool) -> Vec<bool> {
    let mut out = vec![false; items.len()];
    let near = |r: &Row| (r.pos - site.1).max(site.0 - r.end()).max(0);
    let mut idx: Vec<usize> = (0..items.len()).filter(|&i| near(&items[i]) <= l).collect();
    idx.sort_by_key(|&i| (near(&items[i]), items[i].pos));
    idx.dedup_by(|a, b| items[*a] == items[*b]);
    idx.truncate(JOINED_MAX_ROWS);
    if idx.len() < 2 {
        return out;
    }
    let whole = Stretch { reference, start, lo: start, hi: start + reference.len() as i64 };
    let n = idx.len();
    // Per set (bitmask over `idx`), whether REF with it spells one change meeting X.
    let mut at_site = vec![false; 1 << n];
    for m in 1usize..1 << n {
        let set: Vec<&Row> = (0..n).filter(|k| m >> k & 1 == 1).map(|k| &items[idx[k]]).collect();
        if set.len() < 2 {
            continue;
        }
        let Some(spelled) = whole.spell(&set, &[]) else { continue };
        at_site[m] = row_between(reference, &spelled, start).is_some_and(|r| meets_x(&r));
        // every item needed: no set of one fewer does it already
        let minimal = (0..n).filter(|k| m >> k & 1 == 1).all(|k| !at_site[m & !(1 << k)]);
        if at_site[m] && minimal {
            for k in (0..n).filter(|k| m >> k & 1 == 1) {
                out[idx[k]] = true;
            }
        }
    }
    out
}

/// The bases a row's alleles differ at, as offsets into REF and into ALT: past the
/// bases they share at the start, then at the end. Empty on one side for a pure
/// insertion or deletion.
fn telling(r: &Row) -> (std::ops::Range<usize>, std::ops::Range<usize>) {
    let (a, b) = (&r.ref_al, &r.alt_al);
    let short = a.len().min(b.len());
    let p = a.iter().zip(b.iter()).take_while(|(x, y)| x == y).count().min(short);
    let s = a.iter().rev().zip(b.iter().rev()).take_while(|(x, y)| x == y).count().min(short - p);
    (p..a.len() - s, p..b.len() - s)
}

/// The bases a substitution or delins `x` keeps among those it changes: pairs of offsets
/// (into REF, into ALT) inside its telling bases where its two alleles read alike, aligned
/// from the left and, for a delins, from the right. A change there that the REF molecules
/// carry too is a separate event on both haplotypes (RJ-25), never another allele. Empty
/// for a pure insertion or deletion.
fn kept_bases(x: &Row) -> Vec<(usize, usize)> {
    if pure_indel(x) {
        return Vec::new();
    }
    let (on_ref, on_alt) = telling(x);
    let n = on_ref.len().min(on_alt.len());
    let mut out: Vec<(usize, usize)> = (0..n)
        .map(|j| (on_ref.start + j, on_alt.start + j))
        .filter(|&(i, k)| x.ref_al[i] == x.alt_al[k])
        .collect();
    if x.changes_length() {
        for j in 0..n {
            let (i, k) = (on_ref.end - 1 - j, on_alt.end - 1 - j);
            if x.ref_al[i] == x.alt_al[k] && !out.iter().any(|&(a, _)| a == i) {
                out.push((i, k));
            }
        }
    }
    out
}

/// Whether `r` changes the length alone: its alleles, the bases they share at either end set
/// aside, one empty and the other not. A pure insertion or deletion anchored on the base before
/// it, or, at a contig's first base, on the base after it (the base-after form, which
/// [`pure_indel`] calls complex).
fn length_change_only(r: &Row) -> bool {
    let (on_ref, on_alt) = telling(r);
    on_ref.is_empty() != on_alt.is_empty()
}

fn pure_indel(r: &Row) -> bool {
    super::super::window::is_pure_indel(&String::from_utf8_lossy(&r.ref_al), &String::from_utf8_lossy(&r.alt_al))
}

impl Site {
    fn is_state(&self, r: usize) -> bool {
        r >= 1 && r <= self.n_states
    }

    /// Whether two rows are at one place: never on one haplotype.
    fn conflict(&self, a: usize, b: usize) -> bool {
        let meet = |(s, e): (i64, i64), (t, f): (i64, i64)| s < f && t < e;
        if self.rows[a].changes_length() && self.rows[b].changes_length() {
            meet(self.places[a], self.places[b])
        } else {
            meet(self.spans[a], self.spans[b])
        }
    }

    /// Whether the rows of one path can all lie on one haplotype. A path takes two that cannot only
    /// where a place has more sets than are laid side by side ([`ZONE_MAX_ALTS`]).
    pub(crate) fn lie_together(&self, rows: &[usize]) -> bool {
        rows.iter().enumerate().all(|(i, &a)| rows[..i].iter().all(|&b| !self.conflict(a, b)))
    }

    /// Whether X substitutes bases without changing the length (an SNV or an MNP).
    pub(crate) fn is_substitution(&self) -> bool {
        !self.rows[0].changes_length()
    }

    /// The site with the rules' window of its event ([`crate::counting::carrier::rule_window`]).
    pub(crate) fn with_rule_window(mut self, window: Option<crate::counting::carrier::RuleWindow>) -> Site {
        self.rule_window = window;
        self
    }

    /// Whether the rules lay a window for X's event that a call must hold.
    pub(crate) fn has_rule_window(&self) -> bool {
        self.rule_window.is_some()
    }

    /// Whether the rules' window for X's event is a complex site's (a delins's; RJ-36).
    pub(crate) fn rule_window_complex(&self) -> bool {
        self.rule_window.as_ref().is_some_and(|w| w.complex)
    }

    /// The columns `[a, b]` (inclusive) of `hap` the rules' window holds for a read starting at
    /// `read_start`: as many columns as the window's held bases, from where its first base lies in
    /// `hap` (back from where its last does, when read from the right), as RJ-23 counts a long
    /// insertion's equal windows. A read starting at an exon start that cuts the window's left flank
    /// holds the window cut there (its bases before the start are the intron's).
    pub(crate) fn rule_columns(&self, hap: &Hap, read_start: i64) -> Option<(i64, i64)> {
        let w = self.rule_window.as_ref()?;
        let cut = w.cut_for(read_start);
        let shrunk = w.lens.0.min(w.lens.1) - cut.min(w.lens.0.min(w.lens.1));
        if w.tail {
            let hold = w.hold.min(shrunk) as i64;
            let b = self.column_in(hap, w.to - 1 - self.start);
            Some((b - hold + 1, b))
        } else {
            let hold = w.hold.saturating_sub(cut).min(shrunk) as i64;
            let a = self.column_in(hap, w.from + cut as i64 - self.start);
            Some((a, a + hold - 1))
        }
    }

    /// `hap`'s own bases, before the guard's masks: each masked column holds the reference's base
    /// there, or the applied row's own. The runs a mask lies in are the allele's: the masks weigh on
    /// the reads alone (RJ-23, RJ-36).
    pub(crate) fn own_bases(&self, hap: &Hap) -> Vec<u8> {
        let mut own = hap.seq.clone();
        for (c, b) in own.iter_mut().enumerate().filter(|(_, b)| **b == WILD) {
            *b = match hap.source(c as i64) {
                Source::Ref(p) => usize::try_from(p).ok().and_then(|p| self.reference.get(p)).copied().unwrap_or(WILD),
                Source::Row(r, i) => self.rows[r].alt_al.get(i).copied().unwrap_or(WILD),
            };
        }
        own
    }

    /// The columns of `hap` of the first base past each run the rules' window grew through.
    pub(crate) fn rule_telling(&self, hap: &Hap) -> Vec<i64> {
        self.rule_window.as_ref().map_or_else(Vec::new, |w| w.telling.iter().map(|&p| self.column_in(hap, p - self.start)).collect())
    }

    /// The first base past the event's run on each side where the guard masks it: its column in
    /// `hap`, the side it lies on, and the bases that would run the run on there, each with the base
    /// past it that tells it from the allele with that base there (as the rules find them, on the
    /// alleles' own bases).
    pub(crate) fn rule_run_next(&self, hap: &Hap) -> Vec<RunNextCol<'_>> {
        self.rule_window.as_ref().map_or_else(Vec::new, |w| {
            w.run_next
                .iter()
                .filter(|n| self.masked.contains(&(n.genome - self.start)))
                .map(|n| RunNextCol { col: self.column_in(hap, n.genome - self.start), right: n.right, next: &n.next[..] })
                .collect()
        })
    }

    /// Whether X is a pure insertion of [`LONG_EVENT`] bases or more read over equal windows.
    pub(crate) fn long_insertion(&self) -> bool {
        self.long_ins.is_some()
    }

    /// Where X is a pure insertion of [`LONG_EVENT`] bases or more: the columns `[a, b]`
    /// (inclusive) of `hap` a REF or ALT call on it must cover (RJ-23's equal windows, read
    /// from the anchor): the base before X's run and as many columns on as REF's window holds
    /// (the run and the base past it, read on where masks hide that base). On REF's
    /// haplotype that is the run read through; on X's, the insert's first bases, never the
    /// whole insert, which a read is not expected to hold. Both are counted in columns of
    /// the called haplotype, so a listed change the haplotype takes inside the windows (an
    /// insertion beside X's run) lengthens neither allele's window: equal windows hold as many
    /// bases of each read.
    pub(crate) fn equal_window(&self, hap: &Hap) -> Option<(i64, i64)> {
        let (lo, _) = self.long_ins?;
        let w = self.window_len(&hap.ctx);
        let a = self.column_in(hap, lo - 1 - self.start);
        Some((a, a + w - 1))
    }

    /// The windows' length on a haplotype whose masks are laid by the columns of the listed
    /// changes `ctx` ([`Hap::ctx`]): the length they read on to where the masks hide the base
    /// telling REF's window from X's ([`Site::read_on`]), counted on the haplotypes with those
    /// changes, as the masks are. A listed deletion between the anchor and that base moves it
    /// nearer on a haplotype that carries it, and the window with it. The length on the
    /// haplotypes without them (the site's) where `ctx` is empty or no masks are laid.
    fn window_len(&self, ctx: &[usize]) -> i64 {
        let Some((lo, w)) = self.long_ins else { return 0 };
        let Some(laying) = self.mirror.as_ref().filter(|_| !ctx.is_empty() && !self.untold) else { return w };
        if let Some(&n) = laying.windows.borrow().get(ctx) {
            return n;
        }
        let n = self.read_on(lo, self.window0, ctx).unwrap_or(i64::MAX / 4);
        laying.windows.borrow_mut().insert(ctx.to_vec(), n);
        n
    }

    /// Of `ctx`, the listed changes that move the guard's masks by their length
    /// ([`MirrorLaying::shifters`]), sorted.
    fn shifting(&self, ctx: &[usize]) -> Vec<usize> {
        let mut ctx: Vec<usize> = self.mirror.as_ref().map_or_else(Vec::new, |m| ctx.iter().copied().filter(|r| m.shifters.contains(r)).collect());
        ctx.sort_unstable();
        ctx.dedup();
        ctx
    }

    /// The candidate a haplotype of `rows` is: the row of X or of the other state it applies (X
    /// first, then a state holding X's change, then any other state), None for REF's.
    fn mirror_key(&self, rows: &[usize]) -> Option<usize> {
        rows.iter()
            .copied()
            .find(|&r| r == 0)
            .or_else(|| rows.iter().copied().find(|&r| self.holds_x[r]))
            .or_else(|| rows.iter().copied().find(|&r| self.is_state(r)))
    }

    /// Sets up the guard's masks laid on every candidate haplotype by offset from the anchor
    /// (RJ-23: "masked in both windows"; RJ-27: the masks are read on every haplotype alike),
    /// over the reach of a read `l` bases long holding them; `rest` are the context rows in
    /// its reach. A change past X's run masked at genome `g` sits at offset `g − anchor` on
    /// REF's haplotype and, past X's insert, at `g − anchor + n` on X's: read as the guard has
    /// it, REF's reads over it were weighed against X's base at that offset while no ALT read
    /// was against REF's (and a mask X's haplotype takes inside its window, where X's run is
    /// longer than its insert, the other way round). Each offset either haplotype masks is
    /// now masked at that offset on every candidate ([`Site::mirror_for`]): an inserted base
    /// or a reference base of its own, wherever its row puts them. A listed allele of X's
    /// length differing from X at a masked offset is then told from X by no base there, as REF
    /// is not; a read with a third base at that offset weighs on none of them. The anchor is
    /// the base before X's run, wherever X is written in it: a row that was not left-aligned
    /// still takes the masks.
    ///
    /// The offsets are the read's, so they count the length changes of the path it lies on
    /// between the anchor and the mask: a listed insertion or deletion there moves a mask to
    /// another offset on every candidate that takes it. Nothing is laid where the guard masks
    /// no base within the read's reach past the anchor.
    fn lay_mirror(&mut self, l: i64, rest: &[usize]) {
        let Some((lo, _)) = self.long_ins else { return };
        let (anchor, wn) = (lo - 1 - self.start, self.reference.len() as i64);
        // the bases past the anchor a mask can lie at within a read's reach, whatever the path
        // takes (the most it shifts them either way is every row's length change)
        let zone = (anchor, (anchor + l + self.max_shift + 2).min(wn));
        if !self.masked.iter().any(|&m| m > anchor && m < zone.1) {
            return;
        }
        let shifters: Vec<usize> = rest
            .iter()
            .copied()
            .filter(|&r| self.rows[r].changes_length() && self.spans[r].0 < zone.1 && self.spans[r].1 > zone.0)
            .collect();
        self.mirror = Some(MirrorLaying { reach: l, shifters, zone, cache: Default::default(), windows: Default::default() });
        let x = &self.rows[0];
        let mirror = self.mirror_for(None, &[]).map(|m| (m.positions.len(), m.row_bases.len()));
        log::debug!(
            "haplotype judge {}>{} at {}: the guard's masks laid on every candidate haplotype by offset (REF's: {:?}), by the columns of each path through {} context changes",
            String::from_utf8_lossy(&x.ref_al),
            String::from_utf8_lossy(&x.alt_al),
            x.pos + 1,
            mirror,
            self.mirror.as_ref().map_or(0, |m| m.shifters.len()),
        );
    }

    /// The masks the guard's masks lay on the candidate `key` (its row, X's or another state's;
    /// None: REF's) with the path's context changes `ctx` applied (those the laying counts,
    /// [`MirrorLaying::shifters`], the rest set aside): the offsets from the anchor that REF's
    /// haplotype or X's masks, each with `ctx` applied (a context that cannot lie with X's
    /// left out of X's), are masked at the same offsets on the candidate with `ctx` applied.
    /// So a read lying on that path is weighed on every candidate alike at the base it reads
    /// there. None where no masks are laid.
    fn mirror_for(&self, key: Option<usize>, ctx: &[usize]) -> Option<std::rc::Rc<Mirror>> {
        let laying = self.mirror.as_ref()?;
        let (lo, _) = self.long_ins?;
        let ctx = self.shifting(ctx);
        if let Some(m) = laying.cache.borrow().get(&(key, ctx.clone())) {
            return Some(m.clone());
        }
        let (anchor, wn) = (lo - 1 - self.start, self.reference.len() as i64);
        // the haplotype of `base` (None: REF's) with the path's changes that can lie with it
        let with = |base: Option<usize>| {
            let mut rows: Vec<usize> = ctx.iter().copied().filter(|&c| base.is_none_or(|b| b != c && !self.conflict(b, c))).collect();
            rows.extend(base);
            Hap::build(self, &rows)
        };
        // the offsets from the anchor, within a read's reach, that REF's haplotype or X's mask
        let mut offsets: BTreeSet<i64> = BTreeSet::new();
        for hap in [with(None), with(Some(0))] {
            let at = self.column_in(&hap, anchor);
            for &m in self.masked.iter().filter(|&&m| m > anchor) {
                let covered = hap.rows.iter().any(|&r| self.spans[r].0 <= m && m < self.spans[r].1);
                let k = self.column_in(&hap, m) - at;
                if !covered && 0 < k && k < laying.reach {
                    offsets.insert(k);
                }
            }
        }
        // what sits at those offsets on the candidate: a reference base, or one of its rows' own
        let cand = with(key);
        let at = self.column_in(&cand, anchor);
        let mut mirror = Mirror::default();
        for &k in &offsets {
            let col = at + k;
            if !(0..cand.seq.len() as i64).contains(&col) {
                continue;
            }
            match cand.source(col) {
                Source::Row(r, i) => mirror.row_bases.push((r, i)),
                Source::Ref(pos) if (0..wn).contains(&pos) && self.masked.binary_search(&pos).is_err() => mirror.positions.push(pos),
                Source::Ref(_) => {}
            }
        }
        mirror.positions.sort_unstable();
        mirror.positions.dedup();
        mirror.row_bases.sort_unstable();
        mirror.row_bases.dedup();
        let mirror = std::rc::Rc::new(mirror);
        laying.cache.borrow_mut().insert((key, ctx), mirror.clone());
        Some(mirror)
    }

    /// The equal windows' length `w` from the anchor (the base before `lo`), read on where
    /// the guard's masks hide every base telling REF's window from X's (RJ-27's read-on,
    /// 2026-10-20, for REF and ALT alike): to the first base past them where REF's haplotype
    /// and X's, read from the anchor, differ with neither masked. A read short of it holds no
    /// window and is depth only, whichever allele its bases fit: a mask on REF's haplotype
    /// alone (a change past an insertion's run lies, on X's, past the insert) would let REF's
    /// molecules be told by that base while X's are not. None where no base within the
    /// haplotypes tells them apart: no read holds the windows.
    fn read_on(&self, lo: i64, w: i64, ctx: &[usize]) -> Option<i64> {
        // the haplotypes of REF and X with the path's changes that can lie with each
        let with = |base: Option<usize>| {
            let mut rows: Vec<usize> = ctx.iter().copied().filter(|&c| base.is_none_or(|b| b != c && !self.conflict(b, c))).collect();
            rows.extend(base);
            Hap::build(self, &rows)
        };
        let (r, x) = (with(None), with(Some(0)));
        let (ar, ax) = (self.column_in(&r, lo - 1 - self.start), self.column_in(&x, lo - 1 - self.start));
        let n = (r.seq.len() as i64 - ar).min(x.seq.len() as i64 - ax);
        let tells = |k: i64| {
            let (a, b) = (r.base((ar + k) as usize), x.base((ax + k) as usize));
            a != WILD && b != WILD && a != b
        };
        if (0..w.min(n)).any(tells) {
            return Some(w);
        }
        (w..n).find(|&k| tells(k)).map(|k| k + 1)
    }

    /// At a long insertion, whether no base within the haplotypes tells the equal windows
    /// apart, so every read is depth only (the row's `NO_TELLING_BASE` diagnostic).
    pub(crate) fn windows_untold(&self) -> bool {
        self.untold
    }

    /// X's anchor (its first REF base) in `hap`: X's own first base where X is applied.
    pub(crate) fn anchor_in(&self, hap: &Hap) -> i64 {
        hap.x_seg.map_or_else(|| self.column_in(hap, self.spans[0].0), |(hs, _)| hs)
    }

    /// The column of window position `p` in `hap`: inside an applied row that keeps the
    /// length (a state holding X's change), the base at its offset there; else as
    /// [`Hap::to_hap`] maps it.
    fn column_in(&self, hap: &Hap, p: i64) -> i64 {
        hap.segs
            .iter()
            .find(|&&(rs, re, hs, he)| rs <= p && p < re && he - hs == re - rs)
            .map_or_else(|| hap.to_hap(p, false), |&(rs, _, hs, _)| hs + (p - rs))
    }

    /// The haplotype positions, with their bases, where `hap` tells X from REF at X's
    /// site: X's own differing bases (ALT) or REF's (REF). None for a pure insertion or
    /// deletion (its tract is read by the scores) and for another allele's haplotype. A
    /// base a substitution keeps tells nothing (REF's and X's read alike there): a change
    /// there is a separate event or another allele, the scores weighing it on both sides.
    pub(crate) fn telling_in(&self, hap: &Hap) -> Vec<(i64, u8)> {
        let x = &self.rows[0];
        if x.changes_length() && super::super::window::is_pure_indel(
            &String::from_utf8_lossy(&x.ref_al),
            &String::from_utf8_lossy(&x.alt_al),
        ) {
            return Vec::new();
        }
        let (on_ref, on_alt) = telling(x);
        let same = !x.changes_length();
        let on_ref = on_ref.filter(|&k| !same || x.ref_al[k] != x.alt_al[k]);
        let on_alt = on_alt.filter(|&k| !same || x.ref_al[k] != x.alt_al[k]);
        match (hap.class, hap.x_seg) {
            (Class::Alt, Some((hs, _))) => on_alt.map(|k| (hs + k as i64, x.alt_al[k])).collect(),
            // a state holding X's change: X's bases at their places in it
            (Class::Alt, None) if !x.changes_length() => {
                on_alt.map(|k| (self.column_in(hap, self.spans[0].0 + k as i64), x.alt_al[k])).collect()
            }
            (Class::Ref, _) => on_ref.map(|k| (hap.to_hap(self.spans[0].0 + k as i64, false), x.ref_al[k])).collect(),
            _ => Vec::new(),
        }
    }

    /// For a substitution X, the haplotype positions of X's telling bases in `hap` (a
    /// haplotype carrying X or holding REF's bases there), each with REF's base and X's
    /// there; empty for a length change and on another allele's haplotype.
    pub(crate) fn telling_pairs(&self, hap: &Hap) -> Vec<(i64, u8, u8)> {
        let x = &self.rows[0];
        if x.changes_length() || hap.class == Class::Other {
            return Vec::new();
        }
        let (on_ref, _) = telling(x);
        on_ref
            .map(|k| {
                let p = self.spans[0].0 + k as i64;
                let col = match (hap.class, hap.x_seg) {
                    (Class::Alt, Some((hs, _))) => hs + k as i64,
                    (Class::Alt, None) => self.column_in(hap, p),
                    _ => hap.to_hap(p, false),
                };
                (col, x.ref_al[k], x.alt_al[k])
            })
            .collect()
    }

    /// For a delins X, the haplotype positions of the telling bases of the allele `hap`
    /// carries (X's on a haplotype carrying X, REF's on REF's), each with that allele's base
    /// and the other allele's bases at the same telling index counted from the left and from
    /// the right (where a read's own placement of the length change may put them). Bases X
    /// keeps (its two alleles alike there from one end) are left out: they tell nothing.
    /// Empty for a substitution, a pure indel and another allele's haplotype.
    pub(crate) fn telling_with_other(&self, hap: &Hap) -> Vec<(i64, u8, [Option<u8>; 2])> {
        let x = &self.rows[0];
        if !x.changes_length() || pure_indel(x) {
            return Vec::new();
        }
        let (on_ref, on_alt) = telling(x);
        let kept = kept_bases(x);
        // the other allele's bases at telling index `k` of a range `own`, over `other`
        let at = |own: &std::ops::Range<usize>, k: usize, other: &std::ops::Range<usize>, bases: &[u8]| -> [Option<u8>; 2] {
            let (j, from_end) = (k - own.start, own.end - 1 - k);
            [(j < other.len()).then(|| bases[other.start + j]), (from_end < other.len()).then(|| bases[other.end - 1 - from_end])]
        };
        match (hap.class, hap.x_seg) {
            (Class::Alt, Some((hs, _))) => on_alt
                .clone()
                .filter(|&k| !kept.iter().any(|&(_, a)| a == k))
                .map(|k| (hs + k as i64, x.alt_al[k], at(&on_alt, k, &on_ref, &x.ref_al)))
                .collect(),
            (Class::Ref, _) => on_ref
                .clone()
                .filter(|&i| !kept.iter().any(|&(r, _)| r == i))
                .map(|i| (hap.to_hap(self.spans[0].0 + i as i64, false), x.ref_al[i], at(&on_ref, i, &on_alt, &x.alt_al)))
                .collect(),
            _ => Vec::new(),
        }
    }

    /// X's first base, 0-based.
    pub(crate) fn x_pos(&self) -> i64 {
        self.rows[0].pos
    }

    /// The read's alignment to state `k`'s haplotype `hap` (the one its best path spells,
    /// [`Site::hap_on_path_in`]) read off that path (`steps`, [`graph::kept_path_steps`]) on the graphs
    /// `graphs` the read was scored on: each read base's graph base mapped to its column in `hap`
    /// (a reference base by its coordinate past the rows applied before it, an allele's by its
    /// place in the row's span on `hap`); columns are `hap`'s own (the trim starts at 0). The
    /// read's call is examined on it: the alignment its score came from, not a second one.
    pub(crate) fn alignment_on_path_in(&self, graphs: &[StateGraph], k: usize, steps: &graph::PathSteps, hap: &Hap, read: &[u8]) -> (Alignment, usize) {
        let g = &graphs[k].graph;
        let column = |v: usize| -> usize {
            let seg = g.segment_of(v);
            let c = match seg.row {
                None => hap.to_hap(g.coord[v], false),
                Some(r) => {
                    let (s, e) = self.spans[r];
                    let hs = hap.segs.iter().find(|q| q.0 == s && q.1 == e).map_or(0, |q| q.2);
                    hs + g.offset_in_segment(v) as i64
                }
            };
            debug_assert_eq!(hap.base(c as usize), g.bases[v], "a path's base is its haplotype's");
            c as usize
        };
        let placed: Vec<Placed> = steps
            .steps
            .iter()
            .map(|s| match *s {
                graph::Step::At(v) => Placed::At(column(v as usize)),
                graph::Step::Inserted => Placed::Inserted,
                graph::Step::LeftOver => Placed::LeftOver,
            })
            .collect();
        let costs = (0..read.len())
            .map(|i| match placed[i] {
                Placed::At(c) => score::substitution_cost(read[i], hap.base(c)),
                Placed::Inserted if i > 0 && placed[i - 1] == Placed::Inserted => -score::GAP_EXTEND,
                Placed::Inserted => -(score::GAP_OPEN + score::GAP_EXTEND),
                Placed::LeftOver => score::overhang_cost(read[i]),
            })
            .collect();
        (Alignment { score: steps.score, placed, skipped_after: steps.skipped_after.clone(), costs }, 0)
    }

    /// X's size, as the class bins measure it: the longer of its two alleles once the bases
    /// they share at either end are set aside (its telling bases on each allele).
    pub(crate) fn x_size(&self) -> usize {
        let (on_ref, on_alt) = telling(&self.rows[0]);
        on_ref.len().max(on_alt.len())
    }

    /// How many reads besides the one asking read `base` at genome position `pos` by their
    /// own alignments (at a substitution of two bases or more or a delins X).
    pub(crate) fn recurrence(&self, pos: i64, base: u8) -> u32 {
        self.tally.get(&(pos, base)).map_or(0, |n| n.saturating_sub(1))
    }

    /// Whether the guard's background explains `base` at genome position `pos`: one of its
    /// recurring changes there, or any base where it masks.
    pub(crate) fn background_explains(&self, pos: i64, base: u8) -> bool {
        self.background_bases.contains(&(pos, base)) || self.background_masks.binary_search(&pos).is_ok()
    }

    /// The bases X changes (REF's and X's differ), for a substitution X; 0 for a length
    /// change.
    pub(crate) fn changed_bases(&self) -> usize {
        let x = &self.rows[0];
        if x.changes_length() {
            return 0;
        }
        x.ref_al.iter().zip(&x.alt_al).filter(|(a, b)| a != b).count()
    }

    /// The alleles that are X with listed neighbours ([`Site::x_spellings`]), in order.
    pub(crate) fn x_spelling_rows(&self) -> Vec<&Row> {
        self.x_spellings.iter().map(|&(o, _)| &self.rows[o]).collect()
    }

    /// The states holding X's change (`holds_x`), in order.
    pub(crate) fn holders(&self) -> Vec<&Row> {
        (1..=self.n_states).filter(|&r| self.holds_x[r]).map(|r| &self.rows[r]).collect()
    }

    /// Which of [`Site::holders`] (a bit each, in order, the first 32) `read` spells whole
    /// on its alignment `al` (columns offset by `off`) to `hap`: every base such a state
    /// changes, X's own included, read confidently (at or above `--min-baseq`) as the
    /// state's. An ALT call does not vouch for X's bases: an MNP read with a changed base
    /// below the floor counts ALT, and spells no longer MNV there.
    pub(crate) fn spelled_holders(&self, read: &ReadView, hap: &Hap, al: &Alignment, off: usize) -> u32 {
        if !self.holds_x.contains(&true) {
            return 0;
        }
        let at: HashMap<i64, u8> = al
            .placed
            .iter()
            .enumerate()
            .filter_map(|(i, p)| if let Placed::At(c) = *p { Some(((c + off) as i64, read.seq[i])) } else { None })
            .collect();
        let spells = |r: usize| {
            let row = &self.rows[r];
            if row.changes_length() {
                // X with a change at a base it keeps (a delins): no listed MNV
                return false;
            }
            let (s, _) = self.spans[r];
            (0..row.ref_al.len()).filter(|&i| row.ref_al[i] != row.alt_al[i]).all(|i| {
                let col = self.column_in(hap, s + i as i64);
                at.get(&col).is_some_and(|&b| b != WILD && b == row.alt_al[i])
            })
        };
        (1..=self.n_states)
            .filter(|&r| self.holds_x[r])
            .take(32)
            .enumerate()
            .filter(|&(_, r)| spells(r))
            .fold(0u32, |m, (k, _)| m | 1 << k)
    }

    /// X's site in `hap`'s columns, `[a, b)`: the bases X changes and, for a length
    /// change, every place it can sit and the repeat it lengthens or shortens, with a base
    /// each side.
    /// X's site in genome coordinates, `[s, e)`.
    pub(crate) fn site_span(&self) -> (i64, i64) {
        (self.site_window.0 + self.start, self.site_window.1 + self.start)
    }

    /// The read's best fit anywhere on the window's reference (every row's REF, no
    /// context), whole read, ends free: its fit to the local reference neighbourhood.
    pub(crate) fn neighbourhood_fit(&self, read: &ReadView) -> i32 {
        super::score::full_score(&read.seq, &self.reference)
    }

    /// The columns of `hap` inside a long event's own bases, more than [`EDGE`] from
    /// either end: X's inserted (or substituted) bases on a haplotype carrying X, its
    /// deleted (or substituted) REF bases on one holding REF's, where they number
    /// [`LONG_EVENT`] or more (an event a read is not expected to hold whole, told from
    /// REF at its junctions). None for a shorter event, and on another allele's haplotype.
    fn long_interior(&self, hap: &Hap) -> Option<(i64, i64)> {
        let (on_ref, on_alt) = telling(&self.rows[0]);
        let (c0, c1) = match (hap.class, hap.x_seg) {
            (Class::Alt, Some((hs, _))) => (hs + on_alt.start as i64, hs + on_alt.end as i64),
            (Class::Ref, _) => {
                let xs = self.spans[0].0;
                (hap.to_hap(xs + on_ref.start as i64, false), hap.to_hap(xs + on_ref.end as i64, true))
            }
            _ => return None,
        };
        (c1 - c0 >= LONG_EVENT).then_some((c0 + EDGE, c1 - EDGE))
    }

    fn site_columns(&self, hap: &Hap) -> (i64, i64) {
        let (s, e) = self.site_window;
        (hap.to_hap(s, false), hap.to_hap(e, true))
    }

    /// Whether an alignment of a read to `hap` (its columns offset by `off`) inserts or
    /// deletes bases at X's site: at any place the indel can slide to (an indel in a
    /// repeat is one allele wherever it is written in it).
    pub(crate) fn gap_at_site(&self, hap: &Hap, read: &[u8], al: &Alignment, off: usize) -> bool {
        // a gap lying wholly inside a long event's own bases is a change on that molecule,
        // never another allele of X
        let interior = if other_option().edges { self.long_interior(hap) } else { None };
        let inside = |lo: i64, hi: i64| interior.is_some_and(|(i0, i1)| i0 <= lo && hi <= i1);
        gap_between(hap, read, al, off, self.site_columns(hap), inside, false)
    }

    /// Measurement only (`GBCMS_JUDGE_OWNGAP=all`): whether an alignment of a read to the
    /// state `hap` is (its columns offset by `off`) inserts or deletes bases of its own at
    /// that state's change, wherever the indel can slide to, read bases inserted before its
    /// first aligned base included. REF's and X's change is X's site (the bases a
    /// substitution changes; a length change's run and a base each side, the discrimination
    /// window); another allele's is the bases it changes, and for one changing the length a
    /// base each side too ([`Site::gap_at_state`]). An indel beside a substitution's bases is
    /// a separate event (RJ-8), never a reason the read does not carry it. A gap wholly
    /// inside a long event's own bases is a change on that molecule, as the fit check has it.
    pub(crate) fn own_gap_at(&self, hap: &Hap, read: &[u8], al: &Alignment, off: usize) -> bool {
        if hap.class == Class::Other || (hap.class == Class::Alt && hap.x_seg.is_none()) {
            let Some(&r) = hap.rows.iter().find(|&&r| self.is_state(r)) else {
                return false;
            };
            if self.rows[r].changes_length() {
                return self.gap_at_state(hap, read, al, off);
            }
            let Some(&(_, _, hs, he)) = hap.segs.iter().find(|&&(rs, re, _, _)| (rs, re) == self.spans[r]) else {
                return false;
            };
            return gap_between(hap, read, al, off, (hs, he), |_, _| false, true);
        }
        let interior = if other_option().edges { self.long_interior(hap) } else { None };
        let inside = |lo: i64, hi: i64| interior.is_some_and(|(i0, i1)| i0 <= lo && hi <= i1);
        gap_between(hap, read, al, off, self.site_columns(hap), inside, true)
    }

    /// Whether an alignment of a read to another allele's haplotype `hap` (its columns
    /// offset by `off`) inserts or deletes bases of its own where that allele changes the
    /// window, a base each side, wherever the indel can slide to, read bases inserted before
    /// its first aligned base included: the read writes another indel across the allele's
    /// change rather than carrying it.
    pub(crate) fn gap_at_state(&self, hap: &Hap, read: &[u8], al: &Alignment, off: usize) -> bool {
        let Some(&r) = hap.rows.iter().find(|&&r| self.is_state(r)) else {
            return false;
        };
        let Some(&(_, _, hs, he)) = hap.segs.iter().find(|&&(rs, re, _, _)| (rs, re) == self.spans[r]) else {
            return false;
        };
        gap_between(hap, read, al, off, (hs - 1, he + 1), |_, _| false, true)
    }
}

/// Whether an alignment of `read` to `hap` (its columns offset by `off`) inserts or deletes
/// bases meeting the columns `[a, b)`, at any place the indel can slide to, but for one lying
/// wholly where `inside` says; with `leading`, read bases inserted before the alignment's
/// first column too.
#[allow(clippy::too_many_arguments)]
fn gap_between(
    hap: &Hap,
    read: &[u8],
    al: &Alignment,
    off: usize,
    (a, b): (i64, i64),
    inside: impl Fn(i64, i64) -> bool,
    leading: bool,
) -> bool {
    let h = &hap.seq;
    let m = h.len() as i64;
    let at = |c: i64| (0..m).contains(&c).then(|| h[c as usize]);
    let mut last: Option<i64> = None;
    let mut i = 0;
    while i < al.placed.len() {
        match al.placed[i] {
            Placed::At(c) => {
                let c = (c + off) as i64;
                let k = i64::from(al.skipped_after[i]);
                if k > 0 {
                    // hap columns [lo, lo + k) skipped, slid each way
                    let (mut lo, mut hi) = (c + 1, c + 1);
                    while at(lo - 1).is_some() && at(lo - 1) == at(lo - 1 + k) {
                        lo -= 1;
                    }
                    while at(hi + k).is_some() && at(hi) == at(hi + k) {
                        hi += 1;
                    }
                    if lo < b && hi + k > a && !inside(lo, hi + k) {
                        return true;
                    }
                }
                last = Some(c);
                i += 1;
            }
            Placed::Inserted => {
                // the read bases [i, j) inserted before column `last` + 1
                let j = (i..al.placed.len()).find(|&t| al.placed[t] != Placed::Inserted).unwrap_or(al.placed.len());
                let first = || match al.placed.get(j) {
                    Some(&Placed::At(c)) if leading => Some((c + off) as i64 - 1),
                    _ => None,
                };
                if let Some(c) = last.or_else(first) {
                    let ins = &read[i..j];
                    let n = ins.len();
                    // slide left: the base before the boundary equals the insert's last
                    // base (rotated as it slides); right: the base after it its first
                    let mut lo = c + 1;
                    let mut rot = n;
                    while lo > 0 && at(lo - 1) == Some(ins[(rot - 1) % n]) {
                        lo -= 1;
                        rot = if rot == 1 { n } else { rot - 1 };
                    }
                    let mut hi = c + 1;
                    let mut r = 0;
                    while at(hi) == Some(ins[r % n]) {
                        hi += 1;
                        r += 1;
                    }
                    if a < hi && lo < b && !inside(lo, hi) {
                        return true;
                    }
                }
                i = j;
            }
            Placed::LeftOver => i += 1,
        }
    }
    false
}

impl Site {
    /// Whether `read` reaches where another state's haplotype `other` differs from REF's:
    /// on REF's haplotype with `other`'s contexts (its rows but the state's), its aligned
    /// bases reach past their common prefix and start before their common suffix. In a
    /// repeat the two differ only past its end (reading in from either side), so a read
    /// ending inside it reaches nothing that tells them apart.
    pub(crate) fn reaches_state(&self, read: &ReadView, other: &Hap) -> bool {
        let rows: Vec<usize> = other.rows.iter().copied().filter(|&r| !self.is_state(r)).collect();
        let reference = Hap::build(self, &rows);
        let (a, b) = (&reference.seq, &other.seq);
        if a == b {
            return false;
        }
        let prefix = a.iter().zip(b).take_while(|(x, y)| x == y).count();
        let suffix = a.iter().rev().zip(b.iter().rev()).take_while(|(x, y)| x == y).count();
        let (al, off) = Scorer::new(read).align(self, &reference);
        al.covers().is_some_and(|(f, l)| l + off >= prefix && f + off + suffix < a.len())
    }

    /// The haplotypes of `target` over the window `(start, reference)` (upper case),
    /// from `candidates` and the variant's `reads`. None when the window does not hold
    /// the target's REF.
    pub(crate) fn build(target: Row, candidates: &Candidates, window: (i64, Vec<u8>), reads: &[ReadView]) -> Option<Site> {
        Site::build_backed(target, candidates, window, reads, other_option().rule, background_rule())
    }

    /// [`Site::build`] under the long-insertion rule `ins_rule` (the tests' options).
    #[cfg(test)]
    pub(crate) fn build_ins(
        target: Row,
        candidates: &Candidates,
        window: (i64, Vec<u8>),
        reads: &[ReadView],
        ins_rule: LongInsRule,
    ) -> Option<Site> {
        Site::build_core(target, candidates, window, reads, other_option().rule, background_rule(), ins_rule, None)
    }

    /// [`Site::build`] with the found alleles kept as states by `rule` and the guard's
    /// background kept by `bg_rule`.
    pub(crate) fn build_backed(
        target: Row,
        candidates: &Candidates,
        window: (i64, Vec<u8>),
        reads: &[ReadView],
        rule: FoundRule,
        bg_rule: BackgroundRule,
    ) -> Option<Site> {
        Site::build_core(target, candidates, window, reads, rule, bg_rule, long_ins_rule(), None)
    }

    /// [`Site::build_backed`], the context items in `dropped` left out where given (the
    /// respelling check's own builds).
    #[allow(clippy::too_many_arguments)]
    fn build_core(
        target: Row,
        candidates: &Candidates,
        (start, reference): (i64, Vec<u8>),
        reads: &[ReadView],
        rule: FoundRule,
        bg_rule: BackgroundRule,
        ins_rule: LongInsRule,
        dropped: Option<&Dropped>,
    ) -> Option<Site> {
        let wn = reference.len() as i64;
        let holds = |r: &Row| {
            let (s, e) = (r.pos - start, r.end() - start);
            s >= 0 && e <= wn && reference[s as usize..e as usize] == r.ref_al[..] && r.ref_al != r.alt_al
        };
        if !holds(&target) || target.ref_al.is_empty() {
            return None;
        }
        let base = |g: i64| usize::try_from(g - start).ok().and_then(|i| reference.get(i).copied());
        let pure = |r: &Row| {
            super::super::window::is_pure_indel(&String::from_utf8_lossy(&r.ref_al), &String::from_utf8_lossy(&r.alt_al))
        };
        // A pure length change's run: the boundaries an insertion slides over, or the
        // bases a deletion slides through (genome, [lo, hi)).
        let run = |r: &Row| -> (i64, i64) {
            let (ref_s, alt_s) = (String::from_utf8_lossy(&r.ref_al), String::from_utf8_lossy(&r.alt_al));
            super::super::window::shift_region_over(r.pos, &ref_s, &alt_s, base)
        };
        // A length change's equivalent placements: from the anchor before the first
        // place it can sit to the end of the last (the slide runs over the window).
        let place = |r: &Row| -> (i64, i64) {
            if !r.changes_length() {
                return (r.pos, r.end());
            }
            let (lo, hi) = run(r);
            ((lo - 1).min(r.pos), hi.max(r.end()))
        };
        let meets = |a: &Row, b: &Row| {
            let m = |(s, e): (i64, i64), (t, f): (i64, i64)| s < f && t < e;
            if a.changes_length() && b.changes_length() {
                m(place(a), place(b))
            } else {
                m((a.pos, a.end()), (b.pos, b.end()))
            }
        };
        // The bases a long pure deletion X removes wherever it sits (genome, [lo, hi)), past
        // the window its junctions are read by at each end; for a delins replacing 50 REF
        // bases or more, the replaced bases past [`JUNCTION_WINDOW`] at each end (RJ-24,
        // extended 2026-11-02). A substitution there changes bases only REF's molecules
        // hold, never X's, and away from the junctions it is no allele at X's site (as
        // RJ-24 has a co-annotated sibling claim REF reads only through REF's window): a
        // context on REF's side, lying with REF and with any state keeping those bases,
        // never with X. A shorter event's bases are all its window: a row there stays
        // another allele, as RJ-5 has it.
        let deleted_core: Option<(i64, i64)> = (pure(&target)
            && target.ref_al.len() >= target.alt_al.len() + LONG_EVENT as usize)
            .then(|| {
                let (lo, hi) = run(&target);
                let k = (target.ref_al.len() - target.alt_al.len()) as i64;
                (hi - k + JUNCTION_WINDOW, lo + k - JUNCTION_WINDOW)
            })
            .filter(|(a, b)| a < b)
            .or_else(|| {
                super::super::window::delins_core(
                    target.pos,
                    &String::from_utf8_lossy(&target.ref_al),
                    &String::from_utf8_lossy(&target.alt_al),
                )
            });
        let in_deleted = |r: &Row| {
            let (on_ref, _) = telling(r);
            let (s, e) = (r.pos + on_ref.start as i64, r.pos + on_ref.end as i64);
            !r.changes_length() && s < e && deleted_core.is_some_and(|(a, b)| a <= s && e <= b)
        };
        // The site's states and the contexts' rows, each once.
        let mut seen: BTreeSet<Row> = BTreeSet::from([target.clone()]);
        let (mut states, mut contexts): (Vec<Row>, Vec<Row>) = (Vec::new(), Vec::new());
        let mut take = |r: &Row, state: bool| -> bool {
            if holds(r) && seen.insert(r.clone()) {
                if state {
                    states.push(r.clone());
                } else {
                    contexts.push(r.clone());
                }
                return true;
            }
            false
        };
        // A pure indel anchored on a substitution X's last base changes no base X names:
        // anchored on the base after it instead (the same haplotype), it is beside X, so it
        // can lie with X and is weighed with every state (a germline indel written right
        // after the block).
        let beside = |r: &Row| -> Row {
            let xe = target.end();
            if target.changes_length() || r.pos != xe - 1 || !pure(r) {
                return r.clone();
            }
            let at = |g: i64| usize::try_from(g - start).ok().filter(|&i| i < reference.len());
            let moved = if r.alt_al.len() > r.ref_al.len() {
                at(xe).map(|i| Row::new(xe, &reference[i..=i], &[&r.alt_al[1..], &reference[i..=i]].concat()))
            } else {
                let k = (r.ref_al.len() - 1) as i64;
                at(xe).zip(at(xe + k)).map(|(i, j)| Row::new(xe, &reference[i..=j], &reference[j..=j]))
            };
            moved.unwrap_or_else(|| r.clone())
        };
        let listed_rows: Vec<Row> = candidates.listed.iter().map(beside).collect();
        for r in &listed_rows {
            let state = meets(&target, r) && !in_deleted(r);
            take(r, state);
        }
        if target.ref_al.len() == 1 && target.alt_al.len() == 1 {
            // An SNV's site holds every base (a third base is another allele).
            for &b in b"ACGT" {
                take(&Row::new(target.pos, &target.ref_al, &[b]), true);
            }
        }
        // The contexts the reads' own alleles supply (the found source), each once.
        let mut found_contexts: Vec<Row> = Vec::new();
        // The found indels clear of X's site taken as contexts: each stays only where the
        // reads need it (below).
        let mut beside_found: Vec<Row> = Vec::new();
        // An allele the guard found, spelled over a window: a state where the bases it
        // changes meet X's site, else a change beside X (RJ-8: another indel outside the
        // window is a separate event), a context.
        for r in &candidates.discovered {
            let (s0, e0) = ((r.pos - start) as usize, (r.end() - start) as usize);
            if s0 > e0 || e0 > reference.len() {
                continue;
            }
            let spelled = [&reference[..s0], &r.alt_al[..], &reference[e0..]].concat();
            match row_between(&reference, &spelled, start) {
                Some(minimal) if !meets(&target, &minimal) || in_deleted(&minimal) => {
                    if take(&minimal, false) {
                        found_contexts.push(minimal);
                    }
                }
                _ => {
                    take(r, true);
                }
            }
        }
        // Another length of X's repeat, and an indel the reads write recurringly at X's
        // site: other alleles, which explain their reads as neither REF nor X.
        if other_option().runs {
            for r in run_alleles(&target, start, &reference) {
                take(&r, true);
            }
        }
        // The found states, each with the reads that spell it.
        let mut found_states: Vec<(Row, &[usize])> = Vec::new();
        if other_option().found {
            // X's site: where another indel makes a read another allele (its discrimination
            // window, the repeat it changes, perfect or not: #290).
            let (site_s, site_e) = {
                let (s0, e0) = x_site(&target, start, &reference, place(&target));
                (s0 + start, e0 + start)
            };
            for (r, by) in candidates.found.iter().map(|(r, by)| (beside(r), &by[..])) {
                // An indel the reads write recurringly clear of X's site is a separate event
                // (RJ-8): a context explaining the reads that carry it, wherever their
                // aligner wrote it (one written inside the site, its bases placing it
                // beside, fits a state with it there; RJ-27). One meeting the site but not
                // X stays out, as before (another length of the repeat X changes is another
                // allele wherever written, #290).
                if !meets(&target, &r) {
                    let (ps, pe) = place(&r);
                    if (pe <= site_s || ps >= site_e) && take(&r, false) {
                        beside_found.push(r.clone());
                        found_contexts.push(r);
                    }
                    continue;
                }
                // An allele of the same length over the bases a substitution X changes,
                // which reads X's (or REF's) bases there, is X (or REF) with a change
                // beside it, a phased neighbour: each change beside X is a context, never
                // a state.
                if let Some(beside_x) = split_beside(&target, &r) {
                    for c in beside_x {
                        if !meets(&target, &c) && take(&c, false) {
                            found_contexts.push(c);
                        }
                    }
                    continue;
                }
                if in_deleted(&r) {
                    take(&r, false);
                    continue;
                }
                if take(&r, true) {
                    found_states.push((r, by));
                }
            }
        }
        // A change at a base X keeps (REF's and X's alleles read alike there, inside the
        // bases X changes) that the REF molecules carry too is a separate event on both
        // haplotypes, not another allele (RJ-25; operator, 2026-10-14). It explains a read's
        // base there on REF and on X alike: a context lying with REF (and any state keeping
        // that base), and X with it, a state of X's class. A listed, found or discovered
        // allele that is REF or X but for such changes is that, never another allele. The
        // REF molecules carry it where the guard's background holds it, or where it recurs
        // ([`GUARD_MIN_READS`] fragments and [`GUARD_REF_SHARE`] of those reading the base)
        // on reads showing REF's bases where X changes them.
        let kept = kept_bases(&target);
        let spell = |r: &Row| -> Vec<u8> {
            let (s, e) = ((r.pos - start) as usize, (r.end() - start) as usize);
            [&reference[..s], &r.alt_al[..], &reference[e..]].concat()
        };
        let mut x_kept: BTreeSet<Vec<u8>> = BTreeSet::new();
        if !kept.is_empty() {
            let (on_ref, _) = telling(&target);
            let x0 = target.pos - start;
            let x_hap = spell(&target);
            // (REF offset, ALT offset, base) of each change at a kept base a candidate shows
            let mut changes: BTreeSet<(usize, usize, u8)> = BTreeSet::new();
            for r in candidates.background.iter().chain(&candidates.listed) {
                if !r.changes_length() && r.ref_al.len() == 1 {
                    if let Some(&(i, k)) = kept.iter().find(|&&(i, _)| target.pos + i as i64 == r.pos) {
                        changes.insert((i, k, r.alt_al[0]));
                    }
                }
            }
            for s in &states {
                let h = spell(s);
                let diff = |a: &[u8], b: &[u8]| -> Vec<usize> { (0..a.len()).filter(|&c| a[c] != b[c]).collect() };
                if h.len() == reference.len() {
                    let d = diff(&h, &reference);
                    let at: Vec<Option<&(usize, usize)>> = d.iter().map(|&c| kept.iter().find(|&&(i, _)| x0 + i as i64 == c as i64)).collect();
                    if !d.is_empty() && at.iter().all(Option::is_some) {
                        for (&c, k) in d.iter().zip(at) {
                            let &(i, k) = k.expect("checked");
                            changes.insert((i, k, h[c]));
                        }
                    }
                }
                if h.len() == x_hap.len() {
                    let d = diff(&h, &x_hap);
                    let at: Vec<Option<&(usize, usize)>> = d.iter().map(|&c| kept.iter().find(|&&(_, k)| x0 + k as i64 == c as i64)).collect();
                    if !d.is_empty() && at.iter().all(Option::is_some) {
                        for (&c, k) in d.iter().zip(at) {
                            let &(i, k) = k.expect("checked");
                            changes.insert((i, k, h[c]));
                        }
                    }
                }
            }
            // Fragments reading base `b` at genome `p` among those whose own alignments read
            // `want` there (each position its base): (carrying it, reading p).
            let carried = |p: i64, b: u8, want: &[(i64, u8)]| -> (usize, usize) {
                let (mut reading, mut carrying): (BTreeSet<Vec<u8>>, BTreeSet<Vec<u8>>) = Default::default();
                for (n, r) in reads.iter().enumerate() {
                    if !want.iter().all(|&(g, w)| r.aligned_base(g) == Some(w)) {
                        continue;
                    }
                    let Some(c) = r.aligned_base(p) else { continue };
                    let key = if r.name.is_empty() { n.to_string().into_bytes() } else { r.name.clone() };
                    if c == b {
                        carrying.insert(key.clone());
                    }
                    reading.insert(key);
                }
                (carrying.len(), reading.len())
            };
            let recurs = |(c, r): (usize, usize)| c as u32 >= GUARD_MIN_READS && c as f64 >= GUARD_REF_SHARE * r as f64;
            // REF's bases where X changes them, and (a substitution) X's
            let on_ref_side: Vec<(i64, u8)> = on_ref
                .clone()
                .filter(|i| !kept.iter().any(|&(a, _)| a == *i))
                .filter_map(|i| base(target.pos + i as i64).map(|b| (target.pos + i as i64, b)))
                .collect();
            let on_alt_side: Vec<(i64, u8)> = if target.changes_length() {
                Vec::new()
            } else {
                (0..target.ref_al.len()).filter(|&i| target.ref_al[i] != target.alt_al[i]).map(|i| (target.pos + i as i64, target.alt_al[i])).collect()
            };
            let with = |set: &[(usize, usize, u8)]| -> Row {
                let mut alt = target.alt_al.clone();
                for &(_, k, b) in set {
                    alt[k] = b;
                }
                Row::new(target.pos, &target.ref_al, &alt)
            };
            let ref_with = |set: &[(usize, usize, u8)]| -> Vec<u8> {
                let mut h = reference.clone();
                for &(i, _, b) in set {
                    h[(x0 + i as i64) as usize] = b;
                }
                h
            };
            let state_spells: BTreeSet<Vec<u8>> = states.iter().map(spell).collect();
            let listed_spells: BTreeSet<Vec<u8>> = candidates.listed.iter().filter(|r| holds(r)).map(spell).collect();
            // A change on both haplotypes (the REF molecules and the ALT's, each on the
            // floor), or the guard's background there (a base it masks as REF's or the
            // change's) unless the input lists REF with it (a co-annotated sibling, RJ-5).
            let mut both: BTreeSet<(usize, usize, u8)> = BTreeSet::new();
            let changes: Vec<(usize, usize, u8)> = changes
                .into_iter()
                .filter(|&(i, k, b)| {
                    let p = target.pos + i as i64;
                    if b == target.ref_al[i] {
                        return false;
                    }
                    let alt_side = (!on_alt_side.is_empty() && recurs(carried(p, b, &on_alt_side)))
                        || state_spells.contains(&spell(&with(&[(i, k, b)])));
                    if alt_side && recurs(carried(p, b, &on_ref_side)) {
                        both.insert((i, k, b));
                        return true;
                    }
                    let bg = candidates.background.iter().any(|r| !r.changes_length() && r.ref_al.len() == 1 && r.pos == p && r.alt_al[0] == b);
                    bg && !listed_spells.contains(&ref_with(&[(i, k, b)]))
                })
                .collect();
            let mut sets: Vec<Vec<(usize, usize, u8)>> = changes.iter().map(|&c| vec![c]).collect();
            if changes.len() > 1 {
                sets.push(changes.clone());
            }
            for set in &sets {
                let row = with(set);
                x_kept.insert(spell(&row));
                if holds(&row) && seen.insert(row.clone()) {
                    states.push(row);
                }
            }
            if !changes.is_empty() {
                // REF but for such changes: REF with a separate event, a context's work (a
                // listed one stays a state unless the change is on both haplotypes).
                let ref_kept: BTreeSet<Vec<u8>> = sets.iter().map(|set| ref_with(set)).collect();
                let ref_both: BTreeSet<Vec<u8>> =
                    sets.iter().filter(|set| set.iter().all(|c| both.contains(c))).map(|set| ref_with(set)).collect();
                states.retain(|s| {
                    let h = spell(s);
                    !(ref_both.contains(&h) || (ref_kept.contains(&h) && !listed_spells.contains(&h)))
                });
                found_states.retain(|(r, _)| !x_kept.contains(&spell(r)) && !ref_kept.contains(&spell(r)));
                for &(i, _, b) in &changes {
                    let c = Row::new(target.pos + i as i64, &target.ref_al[i..=i], &[b]);
                    seen.insert(c.clone());
                    if !contexts.contains(&c) {
                        contexts.push(c);
                    }
                }
                log::debug!(
                    "haplotype judge {}: {} change(s) at bases it keeps that the REF molecules carry: separate events",
                    named(&target),
                    changes.len(),
                );
            }
        }
        // A co-annotated sibling at X's site is another allele always: the input is taken as
        // correct, so no fragment need spell it apart (the 1-fragment-and-5% floor of
        // 2026-10-14 is gone; RJ-25, operator 2026-11-02). It stays a state above, and a
        // read that cannot tell it from X is partial evidence, as the rules path reads it.
        // A background change at X's place cannot share a haplotype with X: crossed with
        // REF alone it would favour REF, so it is left to the reads' bases there. Under the
        // default (`respell`) an item of the guard's background or of the found contexts that
        // respells the site's own candidate sequences ([`respellings`]) is left out where no
        // read needs it; the guard's masks stay.
        let background: Vec<Row> = match bg_rule {
            BackgroundRule::Off => Vec::new(),
            _ => candidates.background.iter().map(beside).filter(|r| !meets(&target, r)).collect(),
        };
        let nb = background.len();
        let items: Vec<Row> = background.iter().chain(&found_contexts).cloned().collect();
        // A whole respelling is left out; one over a read only where no reads need it: an
        // item the reads attest (a real change beside a repeat, a germline SNP whose haplotype
        // reads as X over a short read) explains them.
        let settle = |whole: Dropped, partial: Vec<&Row>| -> Dropped {
            if partial.is_empty() {
                return whole;
            }
            let build = |d: &Dropped| {
                Site::build_core(target.clone(), candidates, (start, reference.clone()), reads, rule, bg_rule, ins_rule, Some(d))
            };
            let Some(kept) = build(&whole) else { return whole };
            let mut out = whole.clone();
            let mut need = ReadNeed::new(reads);
            for item in partial {
                let mut d = whole.clone();
                d.rows.push(item.clone());
                let attested = build(&d).is_some_and(|without| need.needed_by(&kept, &without, item));
                log::debug!(
                    "haplotype judge {}: {} respells a candidate sequence over a read; {}",
                    named(&target),
                    named(item),
                    if attested { "the reads need it, kept" } else { "no reads need it, left out" },
                );
                if !attested {
                    out.rows.push(item.clone());
                }
            }
            out
        };
        let drop: Dropped = match dropped {
            Some(d) => d.clone(),
            None if bg_rule == BackgroundRule::Respell && !(items.is_empty() && candidates.masked.is_empty()) => {
                let l = reads.iter().map(|r| r.len() as i64).max().unwrap_or(0);
                let (s0, e0) = x_site(&target, start, &reference, place(&target));
                let all_states: Vec<Row> = std::iter::once(target.clone()).chain(states.iter().cloned()).collect();
                let listed: Vec<Row> = contexts.iter().filter(|r| !found_contexts.contains(r)).cloned().collect();
                let site = (s0 + start, e0 + start);
                // The guard's masks stay whatever they spell: a masked germline SNP whose
                // haplotype reads as X over a short read never counts ALT (decided), and its
                // reads cannot be told from a duplication's carriers at its one telling base.
                let (mut rows, _) = respellings(&reference, start, site, l, &all_states, &listed, &items, &[]);
                // Items that together, with REF, spell one change meeting X (a carrier's
                // event the aligner wrote as indels on either side of X): an allele at X's
                // site, never contexts.
                for (i, joined) in joined_at_site(&reference, start, site, l, &items, |r| meets(&target, r)).into_iter().enumerate() {
                    if joined {
                        rows[i] = 2;
                    }
                }
                let whole = Dropped { rows: items.iter().zip(&rows).filter(|(_, &k)| k == 2).map(|(r, _)| r.clone()).collect() };
                // An indel the reads write beside X's site is a separate event only where the
                // reads need it for their calls, as a respelling over a read is: one the event's
                // own reads write (a long insertion's copy of its flank, read into the
                // reference) is explained by X already, and as a context it would tie them.
                let settled = settle(
                    whole,
                    items.iter().zip(&rows).filter(|(r, &k)| k == 1 || (k == 0 && beside_found.contains(r))).map(|(r, _)| r).collect(),
                );
                if respell_trace() {
                    let (forth, _) = respell_directions(&reference, start, site, l, &all_states, &listed, &items, &[], (true, false));
                    let (back, _) = respell_directions(&reference, start, site, l, &all_states, &listed, &items, &[], (false, true));
                    let (on_x, _) = respellings(&reference, start, site, l, std::slice::from_ref(&target), &listed, &items, &[]);
                    let joined = joined_at_site(&reference, start, site, l, &items, |r| meets(&target, r));
                    for (i, item) in items.iter().enumerate().filter(|&(i, _)| rows[i] > 0) {
                        let kind = if i >= nb { "found" } else if item.changes_length() { "indel" } else { "substitution" };
                        let dir = match (forth[i] > 0, back[i] > 0) {
                            (true, true) => "both",
                            (true, false) => "ref_to_state",
                            (false, true) => "state_to_ref",
                            (false, false) => "joined_only",
                        };
                        log::trace!(
                            "judge respell {} xtype={} rule=respell item={} kind={kind} level={} joined={} dir={dir} state={} fate={}",
                            named(&target), x_type(&target), named(item), if rows[i] == 2 { "whole" } else { "read" },
                            u8::from(joined[i]), if on_x[i] > 0 { "x" } else { "other" },
                            if settled.rows.contains(item) { "left_out" } else { "kept" },
                        );
                    }
                }
                settled
            }
            // Under `asis` (the narrow rule `respell` generalises, kept for measurement), at a
            // substitution X, a recurring indel of the guard's with which REF reads as X over
            // a read reaching X's site is X's change respelled (a repeat X lengthens, written
            // as more units of it beside X: AGCA>TGCT between a GCT run and a GCA run, REF
            // with two GCT units more reads as X into the GCA run), never a context: left out
            // where no reads need it for their call. A substitution's carriers hold its bases
            // at X; an indel there is a shift of the repeat beside it. The masks, the
            // substitutions and the found alleles stay contexts, and an indel X's site keeps
            // its background as it is.
            None if bg_rule == BackgroundRule::AsIs && !target.changes_length() && background.iter().any(|r| r.changes_length()) => {
                let l = reads.iter().map(|r| r.len() as i64).max().unwrap_or(0);
                let (s0, e0) = x_site(&target, start, &reference, place(&target));
                let site = (s0 + start, e0 + start);
                let indels: Vec<Row> = background.iter().filter(|r| r.changes_length()).cloned().collect();
                let others: Vec<Row> = contexts
                    .iter()
                    .filter(|r| !found_contexts.contains(r))
                    .chain(items.iter().filter(|r| !r.changes_length() || found_contexts.contains(r)))
                    .cloned()
                    .collect();
                let (rows, _) = respell_levels(&reference, start, site, l, std::slice::from_ref(&target), &others, &indels, &[], true);
                let whole = Dropped { rows: indels.iter().zip(&rows).filter(|(_, &k)| k == 2).map(|(r, _)| r.clone()).collect() };
                let settled = settle(whole, indels.iter().zip(&rows).filter(|(_, &k)| k == 1).map(|(r, _)| r).collect());
                if respell_trace() {
                    for (i, item) in indels.iter().enumerate().filter(|&(i, _)| rows[i] > 0) {
                        log::trace!(
                            "judge respell {} xtype={} rule=asis item={} kind=indel level={} joined=0 dir=ref_to_state state=x fate={}",
                            named(&target), x_type(&target), named(item), if rows[i] == 2 { "whole" } else { "read" },
                            if settled.rows.contains(item) { "left_out" } else { "kept" },
                        );
                    }
                }
                settled
            }
            None => Dropped::default(),
        };
        let respelt: Vec<bool> = items.iter().map(|r| drop.rows.contains(r)).collect();
        let left_out = |r: &Row, whose: &str| {
            log::debug!(
                "haplotype judge {}:{}>{}: {whose} {}:{}>{} respells a candidate sequence; left out",
                target.pos + 1, String::from_utf8_lossy(&target.ref_al), String::from_utf8_lossy(&target.alt_al),
                r.pos + 1, String::from_utf8_lossy(&r.ref_al), String::from_utf8_lossy(&r.alt_al),
            );
        };
        for (r, &respells) in found_contexts.iter().zip(&respelt[nb..]) {
            if respells {
                left_out(r, "the found allele");
                contexts.retain(|c| c != r);
            }
        }
        for (r, &respells) in background.into_iter().zip(&respelt[..nb]) {
            if respells {
                left_out(&r, "the guard's");
            } else if holds(&r) && seen.insert(r.clone()) {
                contexts.push(r);
            }
        }
        let kept_masks: Vec<i64> = match bg_rule {
            BackgroundRule::Off => Vec::new(),
            _ => candidates.masked.clone(),
        };
        // A state of a substitution X's site that keeps the length may also change bases
        // beside X's (an allele spelled over a window, a listed MNV reaching past X): each
        // such change is a separate event, so it is also a context of every state, and a
        // read carrying X (or REF) with it is X's (or REF's) beside a phased neighbour,
        // never left tied between X and that state.
        if !target.changes_length() {
            let beside_x: Vec<Row> = states
                .iter()
                .filter(|r| !r.changes_length())
                .flat_map(|r| {
                    (0..r.ref_al.len())
                        .filter(|&i| r.ref_al[i] != r.alt_al[i])
                        .map(|i| Row::new(r.pos + i as i64, &r.ref_al[i..=i], &r.alt_al[i..=i]))
                        .filter(|c| c.pos < target.pos || c.pos >= target.end())
                        .collect::<Vec<_>>()
                })
                .collect();
            for c in beside_x {
                if holds(&c) && seen.insert(c.clone()) {
                    contexts.push(c);
                }
            }
        }
        states.sort();
        contexts.sort();
        // A row spelling REF, X, or an earlier row of its kind over the window is that
        // one. (A state spelling a context row's haplotype stays a row: its haplotypes
        // that spell X's or REF's are dropped below, never the listed context.)
        let spelled = |r: &Row| -> Vec<u8> {
            let (s, e) = ((r.pos - start) as usize, (r.end() - start) as usize);
            [&reference[..s], &r.alt_al[..], &reference[e..]].concat()
        };
        let given: BTreeSet<Vec<u8>> = BTreeSet::from([reference.clone(), spelled(&target)]);
        let distinct = |rows: Vec<Row>| -> Vec<Row> {
            let mut seen = given.clone();
            rows.into_iter().filter(|r| seen.insert(spelled(r))).collect()
        };
        let (states, mut contexts) = (distinct(states), distinct(contexts));
        // A pure length change whose run X lies inside sits on the reference at either end
        // of it alike, but beside X they are two molecules: the other end's placement joins
        // the contexts (at one place with the row, so never with it), where it can lie with X.
        let (xs, xe) = (target.pos, target.end());
        let mut others_side: Vec<Row> = Vec::new();
        for r in contexts.iter().filter(|r| pure(r)) {
            let (lo, hi) = run(r);
            if !(xs < hi && lo < xe) {
                continue;
            }
            let k = r.ref_al.len().abs_diff(r.alt_al.len()) as i64;
            let hap = spelled(r);
            let at = |g: i64| usize::try_from(g - start).ok();
            let ends = if r.alt_al.len() > r.ref_al.len() {
                // inserted after the anchor before boundary b: the haplotype's bases there
                [lo, hi].map(|b| {
                    let (a, b0) = (at(b - 1)?, at(b)?);
                    let inserted = hap.get(b0..b0 + k as usize)?;
                    Some(Row::new(b - 1, &reference[a..a + 1], &[&reference[a..a + 1], inserted].concat()))
                })
            } else {
                // the deleted bases [d, d + k) with the anchor before them
                [lo, hi - k].map(|d| {
                    let (a, e) = (at(d - 1)?, at(d + k)?);
                    Some(Row::new(d - 1, &reference[a..e], &reference[a..a + 1]))
                })
            };
            for placed in ends.into_iter().flatten() {
                let beside_x = placed.end() <= xs || placed.pos >= xe;
                if placed != *r && beside_x && holds(&placed) && !others_side.contains(&placed) && !contexts.contains(&placed) {
                    others_side.push(placed);
                }
            }
        }
        contexts.extend(others_side);
        contexts.sort();
        let n_states = states.len();
        let rows: Vec<Row> = std::iter::once(target).chain(states).chain(contexts).collect();
        // the input row each row spells, by its haplotype over the window (an allele the reads
        // show that is a listed row written another way, such as anchored a base earlier, is
        // that row); X and the rows the input does not list: None
        let listed_haps: Vec<Option<Vec<u8>>> = listed_rows.iter().map(|l| holds(l).then(|| spelled(l))).collect();
        let haps: Vec<Vec<u8>> = rows.iter().map(&spelled).collect();
        let listed_from: Vec<Option<usize>> =
            haps.iter().enumerate().map(|(k, h)| listed_haps.iter().position(|l| k > 0 && l.as_ref() == Some(h))).collect();
        let mut by_hap: HashMap<&[u8], usize> = HashMap::new();
        let first_alike: Vec<usize> = haps.iter().enumerate().map(|(k, h)| *by_hap.entry(h).or_insert(k)).collect();
        // A state holding X's change at X's site: for a substitution X, an allele of the
        // same length over X's bases that reads X's bases where X changes them; and X with
        // a change both haplotypes carry at a base it keeps (above).
        let holds_x: Vec<bool> = {
            let x = &rows[0];
            let (on_ref, _) = telling(x);
            rows.iter()
                .enumerate()
                .map(|(r, row)| {
                    (1..=n_states).contains(&r)
                        && ((!x.changes_length()
                            && !row.changes_length()
                            && row.pos <= x.pos
                            && row.end() >= x.end()
                            && on_ref.clone().all(|k| row.alt_al[(x.pos + k as i64 - row.pos) as usize] == x.alt_al[k]))
                            || x_kept.contains(&spelled(row)))
                })
                .collect()
        };
        let spans: Vec<(i64, i64)> = rows.iter().map(|r| (r.pos - start, r.end() - start)).collect();
        let places = rows.iter().map(place).map(|(s, e)| (s - start, e - start)).collect();
        let max_shift = rows.iter().map(|r| r.ref_al.len().abs_diff(r.alt_al.len()) as i64).sum();
        // A mask where a row changes a base is that row's base: the row explains the reads
        // carrying it (a context with every state, or a state of the site). A row spelled
        // over a wider window (an allele the guard found) changes only some of its bases.
        // A base a row of the same length keeps (its two alleles alike there) it does not
        // change: a mask there stays, on that row's haplotypes as on the rest.
        let changed: Vec<(i64, i64)> = rows
            .iter()
            .map(|r| {
                let (on_ref, _) = telling(r);
                (r.pos - start + on_ref.start as i64, r.pos - start + on_ref.end as i64)
            })
            .collect();
        let mut masked: Vec<i64> = kept_masks
            .iter()
            .map(|&p| p - start)
            .filter(|&m| {
                m >= 0
                    && m < wn
                    && rows.iter().zip(&changed).all(|(r, &(s, e))| {
                        !(s <= m && m < e)
                            || (!r.changes_length() && r.ref_al[(m - (r.pos - start)) as usize] == r.alt_al[(m - (r.pos - start)) as usize])
                    })
            })
            .collect();
        masked.sort_unstable();
        masked.dedup();
        // A run of masks (three bases or more in a row) is no germline change beside the
        // event but the shifted bases of reads of another length written without their
        // gap: any base there would make those reads fit X and REF alike. Left unmasked,
        // the reads' bases there are weighed.
        let run_at = |i: usize| {
            let (mut lo, mut hi) = (i, i);
            while lo > 0 && masked[lo - 1] + 1 == masked[lo] {
                lo -= 1;
            }
            while hi + 1 < masked.len() && masked[hi] + 1 == masked[hi + 1] {
                hi += 1;
            }
            hi - lo + 1
        };
        let masked: Vec<i64> = (0..masked.len()).filter(|&i| run_at(i) < MASK_RUN).map(|i| masked[i]).collect();
        // RJ-23's equal windows at a long insertion: the windows' first base past the anchor,
        // and their length (the run and the base past it)
        let x = &rows[0];
        let long_ins = (ins_rule != LongInsRule::Off && pure(x) && x.alt_al.len() >= x.ref_al.len() + LONG_EVENT as usize)
            .then(|| run(x))
            .map(|(lo, hi)| (lo, hi - lo + 2));
        let site_window = x_site(&rows[0], start, &reference, place(&rows[0]));
        // Per position and base over the window, the reads whose own alignments read it there:
        // a neither base's recurrence, and a mismatch's elsewhere (measurement only).
        let tally = {
            let x = &rows[0];
            let (on_ref, on_alt) = telling(x);
            let changes = x.ref_al.iter().zip(&x.alt_al).filter(|(a, b)| a != b).count();
            let applicable = if x.changes_length() { !on_ref.is_empty() && !on_alt.is_empty() } else { changes >= 2 };
            let mut t: HashMap<(i64, u8), u32> = HashMap::new();
            if applicable {
                let (lo, hi) = (start, start + reference.len() as i64);
                for r in reads {
                    for i in 0..r.seq.len() {
                        if r.aligned[i] && r.seq[i] != WILD && (lo..hi).contains(&r.refpos[i]) {
                            *t.entry((r.refpos[i], r.seq[i])).or_insert(0) += 1;
                        }
                    }
                }
            }
            t
        };
        let (background_bases, background_masks) = if bg_rule == BackgroundRule::Off {
            (HashSet::new(), Vec::new())
        } else {
            let bases: HashSet<(i64, u8)> = candidates
                .background
                .iter()
                .filter(|r| !r.changes_length())
                .flat_map(|r| {
                    let changed = r.ref_al.iter().zip(&r.alt_al).enumerate().filter(|(_, (a, b))| a != b);
                    changed.map(move |(k, (_, &b))| (r.pos + k as i64, b))
                })
                .collect();
            let mut masks = candidates.masked.clone();
            masks.sort_unstable();
            (bases, masks)
        };
        // X's placements, its anchor included, touching a contig edge: its repeat running to
        // the edge, or X itself at the contig's first or last base (a MAF insertion at Start
        // 0, the base-after form at position 1, anchored on the base after it).
        let edge = if length_change_only(&rows[0]) {
            let (lo, hi) = place(&rows[0]);
            (candidates.edges.0.filter(|&first| lo <= first), candidates.edges.1.filter(|&end| hi >= end))
        } else {
            (None, None)
        };
        let tracts = score::tandem_tracts(&reference, TRACT_MAX_PERIOD);
        let mut site = Site {
            start,
            reference,
            tracts,
            band_full: std::env::var("GBCMS_JUDGE_BAND").is_ok_and(|v| v == "full"),
            rows,
            n_states,
            holds_x,
            spans,
            places,
            max_shift,
            masked,
            mirror: None,
            by_copy: false,
            rest: Vec::new(),
            plain: Vec::new(),
            over: KeptGraphs::default(),
            without: KeptGraphs::default(),
            beside: KeptGraphs::default(),
            listed_from,
            first_alike,
            untold: false,
            window0: 0,
            long_ins,
            site_window,
            graphs: Vec::new(),
            x_spellings: Vec::new(),
            neither: neither_rule(),
            own_gap: own_gap_rule(),
            ref_base: ref_base_rule(),
            tally,
            background_bases,
            background_masks,
            edge,
            rule_window: None,
        };

        // The context rows a read over X can reach: REF span meeting X's ± the longest read
        // (a long deletion starting there runs past it, yet a read over X can carry its
        // junction).
        let l = reads.iter().map(|r| r.len() as i64).max().unwrap_or(0);
        let (xs, xe) = site.spans[0];
        let rest: Vec<usize> = (1 + site.n_states..site.rows.len())
            .filter(|&r| site.spans[r].1 > xs - l && site.spans[r].0 < xe + l)
            .collect();
        // Every context at once: one graph per state, no enumeration.
        if let Some((lo, w)) = site.long_ins.filter(|_| ins_rule != LongInsRule::Window) {
            site.window0 = w;
            match site.read_on(lo, w, &[]) {
                Some(read) => {
                    if read != w {
                        log::debug!("haplotype judge: the guard's masks hide the base telling a long insertion's windows apart; both read on, {w} -> {read} bases from the anchor");
                    }
                    site.long_ins = Some((lo, read));
                }
                None => {
                    log::debug!("haplotype judge: no base within reach tells a long insertion's windows apart; every read is depth only");
                    site.untold = true;
                    site.long_ins = Some((lo, i64::MAX / 4));
                }
            }
        }
        if site.long_ins.is_some() && ins_rule != LongInsRule::Window {
            site.lay_mirror(l, &rest);
        }
        site.graphs = site.state_graphs(&rest);
        site.by_copy = site.graphs.iter().any(|g| g.graph.has_copies());
        site.drop_spelled_states(&rest);
        site.drop_graph_spellings(&found_states, reads, rule);
        site.link_layouts();
        site.rest = rest;
        if site.by_copy {
            site.plain = site.laid_over(&[]);
        }
        Some(site)
    }

}

/// Per state, the earlier state whose graph is laid out as its own and the first base they
/// differ at ([`Graph::layout_until`]), and the first earlier state of its frame
/// ([`graph::Kin`]), for the programme to take its band and first columns from.
fn link_all(graphs: &mut [StateGraph]) {
    let shares = graph::links(&graphs.iter().map(|st| &st.graph).collect::<Vec<_>>());
    for (st, share) in graphs.iter_mut().zip(shares) {
        st.share = share;
    }
}

/// A zone's alternatives (the sets of its rows at one place that can lie together) up to
/// which it is laid out as parallel copies; past it the zone's rows are plain bubbles, so
/// two of them at one place may share a path (a haplotype more, never one fewer).
const ZONE_MAX_ALTS: usize = 64;
/// Sets of changes a read spans whose graphs a site keeps (the rest are laid again for each read).
const OVER_KEPT: usize = 32;
/// Rows inside an other state's span up to which every set of them is tried when asking
/// whether the state spells X or REF beside them.
const SPELL_MAX_ROWS: usize = 6;

/// The graph scorer's side of a site.
impl Site {
    /// The graph per state of X's site: REF's bases, X, then each other state; each with
    /// every row of `rest` (the context rows in the reads' reach) that can lie with the
    /// state as a bubble.
    fn state_graphs(&self, rest: &[usize]) -> Vec<StateGraph> {
        let mut states: Vec<(Class, Option<usize>)> = vec![(Class::Ref, None), (Class::Alt, Some(0))];
        states.extend((1..=self.n_states).map(|r| (if self.holds_x[r] { Class::Alt } else { Class::Other }, Some(r))));
        states
            .into_iter()
            .map(|(class, row)| {
                let optional: Vec<usize> = rest.iter().copied().filter(|&c| row.is_none_or(|s| !self.conflict(s, c))).collect();
                StateGraph { class, row, graph: self.graph_of(row, &optional), share: graph::Share::default() }
            })
            .collect()
    }

    /// The graph per remaining state, laid with copies of the masks' zone for the changes
    /// `copied` only (the others plain alternatives, the masks at the offsets without them).
    fn laid_over(&self, copied: &[usize]) -> Vec<StateGraph> {
        let mut graphs: Vec<StateGraph> = self
            .graphs
            .iter()
            .map(|st| {
                let optional: Vec<usize> = self.rest.iter().copied().filter(|&c| st.row.is_none_or(|s| !self.conflict(s, c))).collect();
                StateGraph { class: st.class, row: st.row, graph: self.graph_over(st.row, &optional, copied), share: graph::Share::default() }
            })
            .collect();
        link_all(&mut graphs);
        graphs
    }

    /// The graphs a read that spans the changes `spanned` is scored on the second time: copies
    /// of the masks' zone for those changes only. Laid once per set where kept.
    ///
    /// A set is kept (and charged to the thread's budget, once) while the site keeps fewer than
    /// [`OVER_KEPT`] and the budget has room; otherwise it is laid for the read alone. The graphs
    /// and whether they were kept: a set not kept is the read's own, and whoever holds it counts it.
    pub(crate) fn graphs_over(&self, spanned: &[usize]) -> (std::rc::Rc<Vec<StateGraph>>, bool) {
        if let Some(g) = self.over.get(spanned) {
            return (g, true);
        }
        let g = std::rc::Rc::new(self.laid_over(spanned));
        let kept = self.over.keep(spanned, &g);
        (g, kept)
    }

    /// The first graphs ([`Site::first_graphs`]) laid again with context row `left_out` out of
    /// every state's bubbles, and every other context that spells the same listed row (a length
    /// change placed at both ends of a run): a read scored on them shows how it fits each class
    /// without that neighbour (TIED_WITH). Laid once per row where kept, as
    /// [`Site::graphs_over`]'s sets.
    pub(crate) fn graphs_without(&self, left_out: usize) -> std::rc::Rc<Vec<StateGraph>> {
        if let Some(g) = self.without.get(&[left_out]) {
            return g;
        }
        let g = self.laid_beside(|c| self.neighbour(c) != self.neighbour(left_out), &[], false);
        self.without.keep(&[left_out], &g);
        g
    }

    /// The graphs with the context rows `keep` alone as bubbles, laid with copies of the masks'
    /// zone for the changes `copied` of them ([`Site::graphs_over`]; none: as the first graphs):
    /// a read scored on them shows how it fits each class beside those neighbours and no other.
    /// Laid once per set where kept; the graphs and whether they were, as [`Site::graphs_over`].
    pub(crate) fn graphs_beside(&self, keep: &[usize], copied: &[usize]) -> (std::rc::Rc<Vec<StateGraph>>, bool) {
        // no row has the number that parts the two
        let set = if copied.is_empty() { keep.to_vec() } else { [keep, &[usize::MAX], copied].concat() };
        if let Some(g) = self.beside.get(&set) {
            return (g, true);
        }
        let g = self.laid_beside(|c| keep.contains(&c), copied, true);
        let kept = self.beside.keep(&set, &g);
        (g, kept)
    }

    /// The graphs with the context rows `keeps` holds true for as their only bubbles, and copies
    /// of the masks' zone for the changes `copied` of them. With `one_reach`, a read's reach and
    /// bands are the first graphs' on each, so a row left out takes away its own paths alone (and,
    /// where a place comes under the cap of sets, those of rows that cannot lie together). Without,
    /// they are what the rows laid give (a diagnostic's: [`Site::graphs_without`]).
    fn laid_beside(&self, keeps: impl Fn(usize) -> bool, copied: &[usize], one_reach: bool) -> std::rc::Rc<Vec<StateGraph>> {
        let mut graphs: Vec<StateGraph> = self
            .graphs
            .iter()
            .map(|st| {
                let optional: Vec<usize> = self.rest.iter().copied().filter(|&c| keeps(c) && st.row.is_none_or(|s| !self.conflict(s, c))).collect();
                let graph = self.graph_over(st.row, &optional, copied);
                let graph = if one_reach { graph.reaching_as(&st.graph) } else { graph };
                StateGraph { class: st.class, row: st.row, graph, share: graph::Share::default() }
            })
            .collect();
        link_all(&mut graphs);
        std::rc::Rc::new(graphs)
    }

    /// The context rows in the reads' reach: the neighbours every state is weighed with.
    pub(crate) fn contexts(&self) -> &[usize] {
        &self.rest
    }

    /// The neighbour context row `r` is, named by its first row: a length change placed at both
    /// ends of its run is one, whether the input lists it or the reads show it.
    pub(crate) fn neighbour(&self, r: usize) -> usize {
        self.first_alike[r]
    }

    /// The input row whose haplotype site row `r` spells (an index into `Variant::reach_rows`);
    /// None for X and for an allele the input does not list.
    pub(crate) fn listed_row(&self, r: usize) -> Option<usize> {
        self.listed_from.get(r).copied().flatten()
    }

    /// Whether site row `r` is a context row (not X, not a state of X's site).
    pub(crate) fn is_context(&self, r: usize) -> bool {
        r > self.n_states && r < self.rows.len()
    }

    /// Tests only: the graph sets the site keeps for the reads' spans, and the bytes charged to
    /// the budget for every graph set it keeps (those, and the first graphs laid again without
    /// one listed neighbour, [`Site::graphs_without`], or beside some alone,
    /// [`Site::graphs_beside`]): what the thread's budget holds for it.
    #[cfg(test)]
    pub(crate) fn kept_graphs(&self) -> (usize, usize) {
        let ((sets, bytes), (_, without), (_, beside)) = (self.over.state(), self.without.state(), self.beside.state());
        (sets, bytes + without + beside)
    }

    /// The graphs a read is scored on first: with no copy of the masks' zone where the site
    /// lays masks by copy, else the site's.
    pub(crate) fn first_graphs(&self) -> &[StateGraph] {
        if self.by_copy {
            &self.plain
        } else {
            &self.graphs
        }
    }

    /// Whether a read's first scoring over `graphs` is one V may settle ([`graph::v_scan`]): X is
    /// an SNV; the states are REF, X and X's two other bases, in that order, neither of those a
    /// listed row; and the own-gap rule is the default tie rule. Asked per scoring, not set when
    /// the site is built: a test sets the own-gap rule after the build.
    pub(crate) fn v_strict(&self, graphs: &[StateGraph]) -> bool {
        let x = &self.rows[0];
        // another base at X's place: one base over X's REF, an allele the input does not list
        let third = |st: &StateGraph| {
            st.class == Class::Other
                && st.row.is_some_and(|r| {
                    let o = &self.rows[r];
                    o.pos == x.pos && o.ref_al == x.ref_al && o.alt_al.len() == 1 && self.listed_row(r).is_none()
                })
        };
        x.ref_al.len() == 1
            && x.alt_al.len() == 1
            && self.own_gap == OwnGapRule::Tie
            && graphs.len() == 4
            && graphs[0].class == Class::Ref
            && graphs[1].class == Class::Alt
            && third(&graphs[2])
            && third(&graphs[3])
    }

    /// Row `r`'s bases as its haplotypes spell them: its ALT, a base it keeps (a row of
    /// one length, its alleles alike there) taking any base where the guard masks it, as
    /// REF's haplotypes take it there.
    fn row_bases(&self, r: usize) -> Vec<u8> {
        let row = &self.rows[r];
        let mut b = row.alt_al.clone();
        if !row.changes_length() {
            let s = self.spans[r].0;
            for (i, c) in b.iter_mut().enumerate() {
                if row.ref_al[i] == *c && self.masked.binary_search(&(s + i as i64)).is_ok() {
                    *c = WILD;
                }
            }
        }
        b
    }

    fn spans_meet(&self, a: usize, b: usize) -> bool {
        let ((s, e), (t, f)) = (self.spans[a], self.spans[b]);
        s < f && t < e
    }

    /// The window's graph with `forced` applied and `optional` as bubbles. A path cannot
    /// take two rows whose REF spans meet; two rows at one place whose spans do not meet
    /// (two length changes in one repeat) are kept apart by a zone: the window over them
    /// laid out once per set of them that can lie together, each copy with the zone's
    /// other rows as bubbles. Where the guard's masks are laid by offset from the anchor
    /// ([`Site::lay_mirror`]), the length changes among `optional` that can move a mask's
    /// offset are laid out so too, over the zone where a mask can lie: each copy takes the
    /// masks by the columns of its own set (the copy of no change too, so a read can be held to
    /// the changes it carries: [`graph::GraphRead::lies_in`]); a segment of a copy says which
    /// ([`graph::Segment::copy`]), so a path's haplotype is laid the masks of the copy it ran
    /// through, the same for every state a read is scored on.
    pub(crate) fn graph_of(&self, forced: Option<usize>, optional: &[usize]) -> Graph {
        let copied: Vec<usize> = self.mirror.as_ref().map_or_else(Vec::new, |m| m.shifters.clone());
        self.graph_over(forced, optional, &copied)
    }

    /// [`Site::graph_of`] with copies of the masks' zone for the changes `copied` only: the
    /// other changes are laid as without the zone (rows at one place in alternatives, the rest
    /// bubbles), their masks at the offsets without them.
    pub(crate) fn graph_over(&self, forced: Option<usize>, optional: &[usize], copied: &[usize]) -> Graph {
        let mut all: Vec<usize> = forced.into_iter().chain(optional.iter().copied()).collect();
        all.sort_by_key(|&r| (self.spans[r], r));
        all.dedup();
        // rows at one place whose spans do not meet, joined
        let mut parent: Vec<usize> = (0..all.len()).collect();
        fn find(p: &mut [usize], x: usize) -> usize {
            let mut r = x;
            while p[r] != r {
                r = p[r];
            }
            p[x] = r;
            r
        }
        let mut paired = vec![false; all.len()];
        for i in 0..all.len() {
            for j in i + 1..all.len() {
                let (a, b) = (all[i], all[j]);
                if self.conflict(a, b) && !self.spans_meet(a, b) {
                    let (ri, rj) = (find(&mut parent, i), find(&mut parent, j));
                    parent[ri] = rj;
                    paired[i] = true;
                    paired[j] = true;
                }
            }
        }
        // zones: [lo, hi) and the rows at one place in it
        let mut groups: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
        for i in 0..all.len() {
            if paired[i] {
                let r = find(&mut parent, i);
                groups.entry(r).or_default().push(all[i]);
            }
        }
        let mut zones: Vec<((i64, i64), Vec<usize>)> = groups
            .into_values()
            .map(|rows| {
                let lo = rows.iter().map(|&r| self.spans[r].0).min().unwrap_or(0);
                let hi = rows.iter().map(|&r| self.spans[r].1).max().unwrap_or(0);
                ((lo, hi), rows)
            })
            .collect();
        // the masks' zone: the changes that move a mask's offset, laid out by copy with it
        let mirror_zone = self.mirror_zone(forced, &all, copied);
        zones.extend(mirror_zone);
        // merged where they meet, widened over every row reaching across an end
        loop {
            zones.sort_by_key(|z| z.0);
            let mut merged: Vec<((i64, i64), Vec<usize>)> = Vec::new();
            for z in zones {
                match merged.last_mut() {
                    Some(m) if z.0 .0 < m.0 .1 => {
                        m.0 .1 = m.0 .1.max(z.0 .1);
                        m.1.extend(z.1);
                    }
                    _ => merged.push(z),
                }
            }
            let mut grew = false;
            for z in merged.iter_mut() {
                for &r in &all {
                    let (s, e) = self.spans[r];
                    if s < z.0 .1 && e > z.0 .0 && (s < z.0 .0 || e > z.0 .1) {
                        z.0 = (z.0 .0.min(s), z.0 .1.max(e));
                        grew = true;
                    }
                }
            }
            zones = merged;
            if !grew {
                break;
            }
        }
        // a zone holds every change that moves a mask's offset within it among its rows
        if self.mirror.is_some() {
            for z in zones.iter_mut() {
                let inside_z = |r: usize| self.spans[r].0 >= z.0 .0 && self.spans[r].1 <= z.0 .1;
                z.1.extend(all.iter().copied().filter(|&r| copied.contains(&r) && inside_z(r)));
                z.1.sort_unstable();
                z.1.dedup();
            }
        }
        // each zone's alternatives; a zone with too many is left to plain bubbles
        // per zone, its span and the sets of its rows at one place laid out side by side
        type Zone = ((i64, i64), Vec<Vec<usize>>);
        let laid: Vec<Zone> = zones
            .into_iter()
            .filter_map(|(span, at_one)| {
                let alts = self.lying_together(&at_one, forced, ZONE_MAX_ALTS);
                if alts.is_none() {
                    log::debug!("haplotype judge: a zone of {} rows at one place has over {} sets; its rows are bubbles", at_one.len(), ZONE_MAX_ALTS);
                }
                alts.map(|a| (span, a))
            })
            .collect();
        let wn = self.reference.len() as i64;
        let inside = |r: usize, (lo, hi): (i64, i64)| self.spans[r].0 >= lo && self.spans[r].1 <= hi;
        let mut gb = GraphBuilder::default();
        let mut prev: Vec<usize> = Vec::new();
        let mut pos = 0i64;
        fn join(gb: &mut GraphBuilder, prev: &mut Vec<usize>, entry: Vec<usize>, exit: Vec<usize>) {
            for &a in prev.iter() {
                for &b in &entry {
                    gb.edge(a, b);
                }
            }
            *prev = exit;
        }
        for ((lo, hi), alts) in &laid {
            if pos < *lo {
                let f: Vec<usize> = forced.into_iter().filter(|&r| inside(r, (pos, *lo))).collect();
                let o: Vec<usize> = all.iter().copied().filter(|&r| Some(r) != forced && inside(r, (pos, *lo))).collect();
                let (entry, exit) = self.region(&mut gb, (pos, *lo), &f, &o, forced, 0, copied);
                join(&mut gb, &mut prev, entry, exit);
            }
            let zone_rows: Vec<usize> = all.iter().copied().filter(|&r| inside(r, (*lo, *hi))).collect();
            // a zone holding changes that move a mask's offset is laid out by copy, each one
            // tagged (the copy of no change too), so a read can be held to one of them
            let by_copy = zone_rows.iter().any(|r| copied.contains(r));
            let (mut entries, mut exits) = (Vec::new(), Vec::new());
            for set in alts {
                let mut f: Vec<usize> = set.clone();
                if let Some(x) = forced.filter(|&x| inside(x, (*lo, *hi)) && !set.contains(&x)) {
                    f.push(x);
                }
                // the zone's other rows: those at one place with none of the set's
                let o: Vec<usize> = zone_rows
                    .iter()
                    .copied()
                    .filter(|&r| !f.contains(&r) && !alts.iter().flatten().any(|&c| c == r))
                    .filter(|&r| f.iter().all(|&c| !self.conflict(c, r)))
                    .collect();
                // the copy's masks are laid by the columns of the changes it takes
                let shifters: Vec<usize> = f.iter().copied().filter(|r| copied.contains(r)).collect();
                let copy = if by_copy { gb.copy({ let mut c = shifters; c.sort_unstable(); c }) } else { 0 };
                let (entry, exit) = self.region(&mut gb, (*lo, *hi), &f, &o, forced, copy, copied);
                entries.extend(entry);
                exits.extend(exit);
            }
            join(&mut gb, &mut prev, entries, exits);
            pos = *hi;
        }
        if pos < wn {
            let f: Vec<usize> = forced.into_iter().filter(|&r| inside(r, (pos, wn))).collect();
            let o: Vec<usize> = all.iter().copied().filter(|&r| Some(r) != forced && inside(r, (pos, wn))).collect();
            let (entry, exit) = self.region(&mut gb, (pos, wn), &f, &o, forced, 0, copied);
            join(&mut gb, &mut prev, entry, exit);
        }
        gb.finish()
    }

    /// The zone of the mirror's masks in a graph of `forced` over `all`: the window span where a
    /// mask can lie within a read's reach, widened to hold whole the changes among `all` that
    /// can move a mask's offset ([`MirrorLaying::shifters`]) and `forced` where it meets the
    /// span (its own bases take masks by offset too), with those changes as its rows. None
    /// where no masks are laid or `all` holds none of them: the graph's masks are the same
    /// whatever its path takes.
    fn mirror_zone(&self, forced: Option<usize>, all: &[usize], copied: &[usize]) -> Option<((i64, i64), Vec<usize>)> {
        let laying = self.mirror.as_ref()?;
        let rows: Vec<usize> = all.iter().copied().filter(|r| copied.contains(r)).collect();
        if rows.is_empty() {
            return None;
        }
        let (mut lo, mut hi) = laying.zone;
        for &r in rows.iter().chain(forced.iter()) {
            let (s, e) = self.spans[r];
            if s < hi && e > lo {
                (lo, hi) = (lo.min(s), hi.max(e));
            }
        }
        Some(((lo, hi), rows))
    }

    /// The sets of `rows` (rows at one place) that can lie together, `forced` in each
    /// where it is one of them; None past `cap`.
    fn lying_together(&self, rows: &[usize], forced: Option<usize>, cap: usize) -> Option<Vec<Vec<usize>>> {
        let mut rows: Vec<usize> = rows.to_vec();
        rows.sort_unstable();
        rows.dedup();
        let must = forced.filter(|f| rows.contains(f));
        let mut out: Vec<Vec<usize>> = Vec::new();
        fn rec(site: &Site, rows: &[usize], i: usize, chosen: &mut Vec<usize>, must: Option<usize>, out: &mut Vec<Vec<usize>>, cap: usize) -> bool {
            if out.len() > cap {
                return false;
            }
            if i == rows.len() {
                if must.is_none_or(|m| chosen.contains(&m)) {
                    out.push(chosen.clone());
                }
                return out.len() <= cap;
            }
            let r = rows[i];
            if chosen.iter().all(|&c| !site.conflict(c, r)) {
                chosen.push(r);
                let ok = rec(site, rows, i + 1, chosen, must, out, cap);
                chosen.pop();
                if !ok {
                    return false;
                }
            }
            if Some(r) == must {
                return true;
            }
            rec(site, rows, i + 1, chosen, must, out, cap)
        }
        rec(self, &rows, 0, &mut Vec::new(), must, &mut out, cap).then_some(out)
    }

    /// The window `[a, b)` as reference segments with `forced` applied (the reference cut
    /// under them) and `optional` as bubbles (those meeting a forced row left out). Its
    /// entry segments (starting at `a`) and exit segments (ending at `b`). `state` is the
    /// candidate the graph is of (its row, None for REF's), which takes the masks laid on it
    /// by offset ([`Site::mirror_for`]) with the changes `forced` applies: over the copies of
    /// a graph's mirror zone, the path's own.
    #[allow(clippy::too_many_arguments)]
    fn region(&self, gb: &mut GraphBuilder, (a, b): (i64, i64), forced: &[usize], optional: &[usize], state: Option<usize>, copy: u32, copied: &[usize]) -> (Vec<usize>, Vec<usize>) {
        // the masks are laid by the columns of the changes `copied` among those it applies only
        let ctx: Vec<usize> = forced.iter().copied().filter(|r| copied.contains(r)).collect();
        let mirror = self.mirror_for(state, &ctx);
        let rows: Vec<usize> = forced
            .iter()
            .copied()
            .chain(optional.iter().copied().filter(|&o| forced.iter().all(|&f| !self.spans_meet(f, o) && f != o)))
            .collect();
        let mut cuts: BTreeSet<i64> = BTreeSet::from([a, b]);
        for &r in &rows {
            cuts.insert(self.spans[r].0);
            cuts.insert(self.spans[r].1);
        }
        let cuts: Vec<i64> = cuts.into_iter().collect();
        let covered = |p: i64| forced.iter().any(|&f| self.spans[f].0 <= p && p < self.spans[f].1);
        let (mut starting, mut ending): (BTreeMap<i64, Vec<usize>>, BTreeMap<i64, Vec<usize>>) = Default::default();
        for w in cuts.windows(2) {
            let (p, q) = (w[0], w[1]);
            if covered(p) {
                continue;
            }
            let bases: Vec<u8> = (p..q)
                .map(|c| {
                    let hidden = self.masked.binary_search(&c).is_ok() || mirror.as_ref().is_some_and(|m| m.positions.binary_search(&c).is_ok());
                    if hidden { WILD } else { self.reference[c as usize] }
                })
                .collect();
            let id = gb.segment_in(None, (p, q), bases, copy);
            starting.entry(p).or_default().push(id);
            ending.entry(q).or_default().push(id);
        }
        for &r in &rows {
            let (s, e) = self.spans[r];
            if self.rows[r].alt_al.is_empty() {
                continue;
            }
            let mut bases = self.row_bases(r);
            if let Some(m) = &mirror {
                for &(_, i) in m.row_bases.iter().filter(|&&(row, _)| row == r) {
                    if let Some(b) = bases.get_mut(i) {
                        *b = WILD;
                    }
                }
            }
            let id = gb.segment_in(Some(r), (s, e), bases, copy);
            starting.entry(s).or_default().push(id);
            ending.entry(e).or_default().push(id);
        }
        for (p, ins) in &ending {
            if *p == b {
                continue;
            }
            if let Some(outs) = starting.get(p) {
                for &x in ins {
                    for &y in outs {
                        gb.edge(x, y);
                    }
                }
            }
        }
        (starting.remove(&a).unwrap_or_default(), ending.remove(&b).unwrap_or_default())
    }

    /// Whether a read is scored on one copy of the masks' zone for every state
    /// ([`Site::taken_changes`]).
    pub(crate) fn scores_by_copy(&self) -> bool {
        self.by_copy
    }

    /// Of `rows` (a path's), the listed changes that move the guard's masks by their length
    /// ([`MirrorLaying::shifters`]) and that the path carries: it takes the change's segment
    /// and its bases span the change's place ([`Site::spans_place`]). A path that only touches
    /// the place carries nothing: in the copy laid for a deletion the reference under it is cut
    /// and its segment holds the padding base, so a path ending on that base, or inside the
    /// repeat the deletion slides over, goes through the segment at no cost, and a read's
    /// sequencing error would be hidden by the masks of a change its bases cannot show.
    pub(crate) fn taken_changes(&self, rows: &[usize], reach: (i64, i64)) -> Vec<usize> {
        self.shifting(rows).into_iter().filter(|&r| self.spans_place(r, reach)).collect()
    }

    /// The listed changes that move the guard's masks and whose place lies inside `reach`, the
    /// stretch of the window a path spans: those a read on it passes, carrying them or not.
    pub(crate) fn spanned_changes(&self, reach: (i64, i64)) -> Vec<usize> {
        self.mirror.as_ref().map_or_else(Vec::new, |m| m.shifters.iter().copied().filter(|&r| self.spans_place(r, reach)).collect())
    }

    /// Whether `reach` (the least and greatest reference coordinate of the bases a path visits)
    /// holds the whole place of change `r`: from the anchor before the first place it can sit
    /// to the base past the last (the repeat it slides over). Short of that a read cannot tell
    /// the change from its absence.
    fn spans_place(&self, r: usize, reach: (i64, i64)) -> bool {
        let (s, e) = (self.places[r].0.min(self.spans[r].0), self.places[r].1.max(self.spans[r].1));
        reach.0 <= s && e <= reach.1
    }

    /// The haplotype the graph of `state` spells along a path taking `rows`: the state's
    /// row with them.
    #[cfg(test)]
    pub(crate) fn hap_on_path(&self, state: usize, rows: &[usize], copy: u32) -> Hap {
        self.hap_on_path_in(&self.graphs, state, rows, copy)
    }

    /// [`Site::hap_on_path`] on the graphs `graphs` the read was scored on.
    pub(crate) fn hap_on_path_in(&self, graphs: &[StateGraph], state: usize, rows: &[usize], copy: u32) -> Hap {
        let mut all: Vec<usize> = graphs[state].row.into_iter().chain(rows.iter().copied()).collect();
        all.sort_unstable();
        all.dedup();
        // the masks laid by the columns of the copy of the graph's mirror zone the path ran through
        Hap::build_with(self, &all, Some(graphs[state].graph.copy_set(copy)))
    }

    /// The read as the graph scorer reads it: its aligned positions in window coordinates,
    /// made non-decreasing.
    pub(crate) fn graph_read<'r>(&self, read: &'r ReadView) -> GraphRead<'r> {
        let mut rp: Vec<i64> = Vec::with_capacity(read.refpos.len());
        let mut last = i64::MIN;
        for &p in &read.refpos {
            last = last.max(p - self.start);
            rp.push(last);
        }
        let first = read.refpos.iter().copied().min().unwrap_or(read.ref_start).min(read.ref_start);
        let end = read.refpos.iter().copied().max().unwrap_or(read.ref_end).max(read.ref_end);
        let span = (first - self.start, end - self.start);
        let mut gr = GraphRead { seq: &read.seq, rp, span, free_shift: self.free_shift(read), full: self.band_full, long: true, lies_in: None };
        // where any state's graph holds a long insertion past the read's band, every state runs
        // the full programme: one exactness for the read's call, the found-allele check
        // and the read-need test alike
        if !gr.full {
            gr.full = self.graphs.iter().any(|g| graph::skips_bands(&g.graph, &gr));
        }
        gr
    }

    /// Tests only: [`Site::graph_read`] without the long-insertion rule (the band as it stood
    /// before it).
    #[cfg(test)]
    pub(crate) fn graph_read_banded<'r>(&self, read: &'r ReadView) -> GraphRead<'r> {
        GraphRead { long: false, full: self.band_full, ..self.graph_read(read) }
    }

    /// Trace: per state whose graph sends the read to the full programme, the length
    /// changes in the read's reach past its band's window (1-based REF span, the change: + an
    /// insertion, - a deletion); X by its position and allele lengths, the read by its name and
    /// mate (`name`, `mate`: the view itself is unnamed) and REF span.
    pub(crate) fn trace_far(&self, name: &str, mate: u8, gr: &GraphRead) {
        let x = &self.rows[0];
        for (k, st) in self.graphs.iter().enumerate() {
            if !graph::skips_bands(&st.graph, gr) {
                continue;
            }
            let far = graph::far_changes(&st.graph, gr);
            let list: Vec<String> = far.iter().map(|&(s, e, d)| format!("{}-{}:{:+}", self.start + s + 1, self.start + e, d)).collect();
            log::trace!(
                "judge far {} {}/{} read={name} mate={mate} span={}-{} state={k} class={:?} whole={} far={}",
                x.pos + 1,
                x.ref_al.len(),
                x.alt_al.len(),
                self.start + gr.span.0 + 1,
                self.start + gr.span.1,
                st.class,
                gr.full,
                list.join(","),
            );
        }
    }

    /// Whether the linear aligner aligns `read` with no band, as the graph scorer runs the read's
    /// states in full: a listed insertion of the site longer than the band's slack inside
    /// the read's reach (its span and its length each side) but outside the window its band widens
    /// for (the slack and two bases, and twice the rows' length changes there, each side).
    pub(crate) fn long_skips(&self, read: &ReadView) -> bool {
        let change = |r: usize| self.rows[r].alt_al.len() as i64 - self.rows[r].ref_al.len() as i64;
        if !(0..self.rows.len()).any(|r| change(r) > BAND_SLACK) {
            return false;
        }
        let first = read.refpos.iter().copied().min().unwrap_or(read.ref_start).min(read.ref_start) - self.start;
        let end = read.refpos.iter().copied().max().unwrap_or(read.ref_end).max(read.ref_end) - self.start;
        let near = |r: usize, by: i64| self.spans[r].0 < end + by && self.spans[r].1 > first - by;
        let mut shifts = 0;
        loop {
            let more: i64 = (0..self.rows.len()).filter(|&r| near(r, BAND_SLACK + 2 + 2 * shifts)).map(|r| change(r).abs()).sum();
            if more == shifts {
                break;
            }
            shifts = more;
        }
        let l = read.seq.len() as i64;
        (0..self.rows.len()).any(|r| {
            let (s, e) = self.spans[r];
            let in_reach = s < end + l + shifts && e > first - l - shifts;
            in_reach && !near(r, BAND_SLACK + 2 + 2 * shifts) && change(r) > BAND_SLACK
        })
    }

    /// The longest tandem-repeat period in the read's reach (its reference span, soft clips
    /// extrapolated, widened by its length): how far its own placement may sit off its best
    /// alignment at no cost ([`score::stand_floor`]).
    pub(crate) fn free_shift(&self, read: &ReadView) -> i64 {
        let first = read.refpos.iter().copied().min().unwrap_or(read.ref_start).min(read.ref_start);
        let end = read.refpos.iter().copied().max().unwrap_or(read.ref_end).max(read.ref_end);
        let (l, wn) = (read.seq.len() as i64, self.reference.len() as i64);
        let (lo, hi) = ((first - self.start - l).clamp(0, wn) as usize, (end - self.start + l).clamp(0, wn) as usize);
        score::free_shift(&self.tracts, lo, hi)
    }

    /// Per state graph, the first earlier one laid out alike that shares from none itself,
    /// and where their bases first differ ([`StateGraph::share`]).
    fn link_layouts(&mut self) {
        link_all(&mut self.graphs);
    }

    /// An other state whose allele spells X's haplotype (or REF's) with rows of the reads'
    /// reach meeting its place (an allele the reads spell over X with a listed neighbour
    /// beside it) is that haplotype: X's or REF's, never another allele's. Its graph is
    /// dropped. A row counts where it, or one of its equivalent placements, meets the
    /// place: an allele the guard found is written as the bases it changes (RJ-25), and a
    /// neighbour may run on past its last (a delins over an insertion's run, beside an SNV
    /// written with its next base) or be written before its first (an insertion written at
    /// the start of the run it slides through).
    fn drop_spelled_states(&mut self, rest: &[usize]) {
        let mut dropped: Vec<usize> = Vec::new();
        let mut spelled_x: Vec<(usize, Vec<usize>)> = Vec::new();
        for (k, st) in self.graphs.iter().enumerate() {
            let Some(o) = st.row.filter(|_| st.class == Class::Other) else { continue };
            let (ps, pe) = (self.spans[o].0.min(self.places[o].0), self.spans[o].1.max(self.places[o].1));
            // a row's span with its equivalent placements (a length change slides over its run)
            let reach = |r: usize| (self.spans[r].0.min(self.places[r].0), self.spans[r].1.max(self.places[r].1));
            let inside: Vec<usize> = rest
                .iter()
                .copied()
                .filter(|&r| {
                    let (rs, re) = reach(r);
                    rs < pe && re > ps
                })
                .take(SPELL_MAX_ROWS)
                .collect();
            let own = Hap::build(self, &[o]).seq;
            let sets = self.lying_together(&inside, None, 1 << SPELL_MAX_ROWS).unwrap_or_else(|| vec![Vec::new()]);
            let with_x = |c: &[usize]| {
                c.iter().all(|&r| !self.conflict(0, r)) && {
                    let mut h: Vec<usize> = std::iter::once(0).chain(c.iter().copied()).collect();
                    h.sort_unstable();
                    Hap::build(self, &h).seq == own
                }
            };
            if let Some(c) = sets.iter().find(|c| with_x(c)) {
                spelled_x.push((o, c.clone()));
                dropped.push(k);
            } else if sets.iter().any(|c| Hap::build(self, c).seq == own) {
                dropped.push(k);
            }
        }
        for k in dropped.into_iter().rev() {
            self.graphs.remove(k);
        }
        if spelled_x.len() > 64 {
            log::warn!(
                "sequence judge: {} alleles at one site are X with listed neighbours; INDEL_SHARED names the reads of the first 64",
                spelled_x.len()
            );
        }
        self.x_spellings = spelled_x;
    }

    /// Which of [`Site::x_spellings`] (a bit each, in order, the first 64) `read` spells
    /// whole on its alignment `al` (columns offset by `off`) to `hap`: `hap` holds X with
    /// every context row that makes the allele, and the read places a base, read
    /// confidently as `hap`'s, at every column from the base before the allele's REF span
    /// to the base after it (both junctions of a deletion, every base a delins writes).
    pub(crate) fn spelled_x_spellings(&self, read: &ReadView, hap: &Hap, al: &Alignment, off: usize) -> u64 {
        if self.x_spellings.is_empty() || hap.rows.first() != Some(&0) {
            return 0;
        }
        let at: HashMap<i64, u8> = al
            .placed
            .iter()
            .enumerate()
            .filter_map(|(i, p)| if let Placed::At(c) = *p { Some(((c + off) as i64, read.seq[i])) } else { None })
            .collect();
        let spells = |o: usize, c: &[usize]| {
            if !c.iter().all(|r| hap.rows.binary_search(r).is_ok()) {
                return false;
            }
            let (s, e) = self.spans[o];
            let (a, b) = (self.column_in(hap, s - 1), self.column_in(hap, e));
            a < b && (a..=b).all(|col| at.get(&col).is_some_and(|&x| x != WILD && Some(x) == hap.seq.get(col as usize).copied()))
        };
        self.x_spellings.iter().take(64).enumerate().filter(|(_, (o, c))| spells(*o, c)).fold(0u64, |m, (k, _)| m | 1 << k)
    }

    /// A found allele stays a state only where the reads tell it from X and from REF by
    /// [`DELTA`], the state's graph beating REF's and X's. `told`: RJ-25's presence test
    /// ([`is_found`]) over fragments: those with a read that tells it, against those spelling the
    /// allele it is nearest ([`Site::nearer_given`]; the larger when as near), the ones with a
    /// read that scores that given allele best, [`DELTA`] over the found one. Mates that
    /// disagree (one telling the found allele and the other beaten, or beaten by REF and by X)
    /// spell neither and count nowhere, as the junction guard's `conflict`. `toldK`
    /// (measurement only): K reads. Those that write it first, then the rest.
    fn drop_graph_spellings(&mut self, found: &[(Row, &[usize])], reads: &[ReadView], rule: FoundRule) {
        let fixed = match rule {
            FoundRule::All => return,
            FoundRule::Told(k) if k > 0 => Some(k),
            FoundRule::Told(_) => None,
        };
        // a read's fragment: its name (the mates share it); a read with none stands alone
        let keys: Vec<Vec<u8>> = reads
            .iter()
            .enumerate()
            .map(|(i, r)| if r.name.is_empty() { i.to_string().into_bytes() } else { r.name.clone() })
            .collect();
        let fragments = keys.iter().collect::<HashSet<_>>().len();
        let mut mates: HashMap<&Vec<u8>, Vec<usize>> = HashMap::new();
        for (i, key) in keys.iter().enumerate() {
            mates.entry(key).or_default().push(i);
        }
        let mut ws = Workspace::default();
        let mut dropped: Vec<usize> = Vec::new();
        let given: Vec<usize> = (0..self.graphs.len()).filter(|&k| self.graphs[k].class != Class::Other).collect();
        // per read, its best score on the given graphs, scored once for every found allele
        let mut given_best: Vec<Option<[Option<i32>; 2]>> = vec![None; reads.len()];
        for (row, by) in found {
            let Some(o) = self.rows.iter().position(|r| r == row).filter(|&o| self.is_state(o)) else {
                continue;
            };
            let Some(k) = self.graphs.iter().position(|g| g.row == Some(o)) else { continue };
            let rest = (0..reads.len()).filter(|i| by.binary_search(i).is_err());
            let order = by.iter().copied().chain(rest).filter(|&i| i < reads.len());
            let (keep, told, nearest) = if let Some(min_reads) = fixed {
                let told_reads = order
                    .map(|i| self.verdict(&reads[i], k, &given, &mut ws, &mut given_best[i]))
                    .filter(|&v| v == Verdict::Told)
                    .take(min_reads)
                    .count();
                (told_reads >= min_reads, told_reads, None)
            } else {
                let mut tally = FragmentTally::default();
                let mut scored = vec![false; reads.len()];
                let mut settled = 0usize;
                let mut present = false;
                for i in order {
                    if scored[i] {
                        continue;
                    }
                    scored[i] = true;
                    let v = self.verdict(&reads[i], k, &given, &mut ws, &mut given_best[i]);
                    tally.add(&keys[i], v);
                    // the fragments of the site are at least those spelling the allele it is
                    // nearest: found against all of them is found against those. Fragments
                    // with a telling read are settled first: a mate not yet read may disagree.
                    if v == Verdict::Told && is_found(tally.told_order.len(), fragments) {
                        while settled < tally.told_order.len() {
                            let key = tally.told_order[settled];
                            settled += 1;
                            for &j in &mates[key] {
                                if !scored[j] {
                                    scored[j] = true;
                                    let w = self.verdict(&reads[j], k, &given, &mut ws, &mut given_best[j]);
                                    tally.add(&keys[j], w);
                                }
                            }
                        }
                        if is_found(tally.told, fragments) {
                            present = true;
                            break;
                        }
                    }
                }
                if present {
                    (true, tally.told, None)
                } else {
                    // under the floor of fragments the nearest allele's are not asked for
                    let larger = tally.beaten[0].max(tally.beaten[1]);
                    let nearest = if tally.told < GUARD_MIN_READS as usize {
                        larger
                    } else {
                        match self.nearer_given(o) {
                            std::cmp::Ordering::Less => tally.beaten[0],
                            std::cmp::Ordering::Greater => tally.beaten[1],
                            std::cmp::Ordering::Equal => larger,
                        }
                    };
                    (is_found(tally.told, nearest), tally.told, Some(nearest))
                }
            };
            log::debug!(
                "haplotype judge: the found allele {}:{}>{} at {}:{}>{} (written by {} of {} reads, told on {} fragments, beaten by the allele it is nearest on {}) → {}",
                row.pos + 1,
                String::from_utf8_lossy(&row.ref_al),
                String::from_utf8_lossy(&row.alt_al),
                self.rows[0].pos + 1,
                String::from_utf8_lossy(&self.rows[0].ref_al),
                String::from_utf8_lossy(&self.rows[0].alt_al),
                by.len(),
                reads.len(),
                told,
                nearest.map_or_else(|| "-".to_string(), |n| n.to_string()),
                if keep { "another allele, a state" } else { "X's or REF's spelling, not a state" },
            );
            if !keep {
                dropped.push(k);
            }
        }
        dropped.sort_unstable();
        dropped.dedup();
        let gone: Vec<usize> = dropped.iter().filter_map(|&k| self.graphs[k].row).collect();
        for k in dropped.into_iter().rev() {
            self.graphs.remove(k);
        }
        if !gone.is_empty() {
            self.max_shift = (0..self.rows.len())
                .filter(|r| !gone.contains(r))
                .map(|r| self.rows[r].ref_al.len().abs_diff(self.rows[r].alt_al.len()) as i64)
                .sum();
        }
    }

    /// How one read bears on the found allele with graph `k`: its graph beats every given
    /// allele's (`given`: the graphs of REF, X and the states holding X) by [`DELTA`] on the
    /// read (`Told`), a given allele's beats it by [`DELTA`] (`Beaten`, by the classes of given
    /// allele that score best on the read, both on a tie), or neither. `given_best`: the read's
    /// best score per class of given allele (REF, X), scored here where not yet: the same for
    /// every found allele, as no graph is dropped until every found allele is weighed.
    fn verdict(&self, read: &ReadView, k: usize, given: &[usize], ws: &mut Workspace, given_best: &mut Option<[Option<i32>; 2]>) -> Verdict {
        let gr = self.graph_read(read);
        let own = graph::score(&ShortReads, &gr, &self.graphs[k].graph, ws);
        let best = *given_best.get_or_insert_with(|| {
            let mut best: [Option<i32>; 2] = [None, None];
            for &g in given {
                let score = graph::score(&ShortReads, &gr, &self.graphs[g].graph, ws);
                let class = usize::from(self.graphs[g].class != Class::Ref);
                best[class] = best[class].max(Some(score));
            }
            best
        });
        match best.iter().flatten().max().copied() {
            None => Verdict::Told,
            Some(top) if top <= own - DELTA => Verdict::Told,
            Some(top) if top >= own + DELTA => Verdict::Beaten((0..2).filter(|&c| best[c] == Some(top)).fold(0, |m, c| m | 1 << c)),
            Some(_) => Verdict::Silent,
        }
    }

    /// Which of REF and X the found allele with row `o` lies nearer, by the bases its haplotype
    /// differs from each over the window ([`edit_distance`], the guard's masks fitting any
    /// base): `Less` REF, `Greater` X, `Equal` as near (RJ-25: the allele it is nearest, the
    /// larger when as near).
    fn nearer_given(&self, o: usize) -> std::cmp::Ordering {
        let found = Hap::build(self, &[o]);
        let distance = |rows: &[usize]| edit_distance(&found.seq, &Hap::build(self, rows).seq, NEAR_CAP);
        distance(&[]).cmp(&distance(&[0]))
    }

    /// Whether the genome span `[s, e)` of a read reaches a contig edge X's placements touch
    /// ([`Site::edge`]; RJ-3).
    pub(crate) fn edge_reached(&self, s: i64, e: i64) -> bool {
        self.edge.0.is_some_and(|first| s <= first) || self.edge.1.is_some_and(|end| e >= end)
    }
}

/// Aligns one read to a haplotype of the site, trimmed to the read's reach and banded
/// around its own alignment mapped into the haplotype (the alignments a call is examined
/// on).
pub(crate) struct Scorer<'r> {
    read: &'r ReadView,
    /// The read's reference positions, first and last (soft clips extrapolated).
    span: (i64, i64),
}

impl<'r> Scorer<'r> {
    pub(crate) fn new(read: &'r ReadView) -> Self {
        let first = read.refpos.iter().copied().min().unwrap_or(read.ref_start);
        let last = read.refpos.iter().copied().max().unwrap_or(read.ref_end);
        Scorer { read, span: (first.min(read.ref_start), last.max(read.ref_end)) }
    }

    /// The rows `hap` applies whose REF span meets the read's reference span widened by
    /// `by` (window coordinates).
    fn rows_within(&self, site: &Site, hap: &Hap, by: i64) -> Vec<usize> {
        let (lo, hi) = (self.span.0 - site.start - by, self.span.1 - site.start + by);
        hap.rows.iter().copied().filter(|&r| site.spans[r].0 < hi && site.spans[r].1 > lo).collect()
    }

    /// The haplotype trimmed to the read's reach (and where the trim starts), and the
    /// read's band in it: per row of the programme the column its own alignment puts it
    /// at, the band's half-width the slack plus the length changes the rows within the
    /// band (`near`) carry.
    fn prepare<'h>(&self, site: &Site, hap: &'h Hap, near: &[usize]) -> (&'h [u8], usize, Band) {
        self.prepare_with(site, hap, near, BAND_SLACK)
    }

    /// [`Scorer::prepare`] with `slack` columns each side of the diagonal.
    fn prepare_with<'h>(&self, site: &Site, hap: &'h Hap, near: &[usize], slack: i64) -> (&'h [u8], usize, Band) {
        let read = self.read;
        let l = read.len() as i64;
        let (a, b) = hap.reach(read.ref_start - site.start, read.ref_end - site.start, l);
        let wn = hap.window_len();
        let at = |p: i64| hap.to_hap((p - site.start).clamp(0, wn), false) - a as i64;
        let mut centers = Vec::with_capacity(read.len() + 1);
        centers.push(at(read.refpos[0]));
        centers.extend(read.refpos.iter().map(|&p| at(p) + 1));
        let shifts: i64 = near.iter().map(|&r| site.rows[r].ref_al.len().abs_diff(site.rows[r].alt_al.len()) as i64).sum();
        let mut band = Band::around(&centers, slack + shifts, b - a);
        // the repeats the read can slide along in its reach ([`score::stand_floor`])
        band.free = site.free_shift(read);
        (&hap.seq[a..b], a, band)
    }

    /// The rows within the band's reach: its slack and every length change the site's
    /// rows could carry, twice (the band's width and the read's mapped span).
    fn near(&self, site: &Site, hap: &Hap) -> Vec<usize> {
        self.rows_within(site, hap, BAND_SLACK + 2 * site.max_shift + 2)
    }

    /// The read's alignment in `hap`, and where its trimmed haplotype starts (add it to an
    /// aligned column for the column in `hap`).
    pub(crate) fn align(&self, site: &Site, hap: &Hap) -> (Alignment, usize) {
        let near = self.near(site, hap);
        let (seq, a, band) = self.prepare(site, hap, &near);
        // no band where a long insertion lies past the read's band, and for measurement
        // (GBCMS_JUDGE_BAND=full)
        let banded = !site.band_full && !site.long_skips(self.read);
        (score::align(&self.read.seq, seq, banded.then_some(&band)), a)
    }

    /// Tests only: [`Scorer::align`] with the band's repeat forced to `free` (0: the floor
    /// before the repeat-aware one).
    #[cfg(test)]
    pub(crate) fn align_with_free(&self, site: &Site, hap: &Hap, free: i64) -> (Alignment, usize) {
        let near = self.near(site, hap);
        let (seq, a, mut band) = self.prepare(site, hap, &near);
        band.free = free;
        (score::align(&self.read.seq, seq, (!site.band_full).then_some(&band)), a)
    }
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;

    /// Deterministic pseudo-random bases.
    pub(crate) fn random_seq(n: usize, mut state: u64) -> Vec<u8> {
        (0..n)
            .map(|_| {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                b"ACGT"[(state >> 33) as usize % 4]
            })
            .collect()
    }

    /// A 600-base contig with `motif` written at 0-based `at`.
    pub(crate) fn contig(seed: u64, at: usize, motif: &[u8]) -> Vec<u8> {
        let mut s = random_seq(600, seed);
        s[at..at + motif.len()].copy_from_slice(motif);
        s
    }

    /// A row at 1-based `pos`, as a VCF writes it.
    pub(crate) fn row(pos: i64, r: &str, a: &str) -> Row {
        Row::new(pos - 1, r.as_bytes(), a.as_bytes())
    }

    /// The site of `target` among `listed` rows on `contig`, with reads of `l` bases.
    pub(crate) fn site(contig: &[u8], target: &Row, listed: &[Row], l: usize) -> Site {
        let others: Vec<Row> = listed.iter().filter(|r| *r != target).cloned().collect();
        let read = ReadView::new(&vec![b'A'; l], &vec![30; l], 0, &[Cigar::Match(l as u32)], (0, l), 20).unwrap();
        let candidates = Candidates { listed: others, ..Candidates::default() };
        Site::build(target.clone(), &candidates, (0, contig.to_vec()), &[read]).unwrap()
    }

    #[test]
    fn the_kept_other_allele_tokens_parse() {
        let o = parse_other("found,fit,told,edges");
        assert!(o.found && o.fit && o.edges && !o.runs);
        assert_eq!((o.rule, o.found_min), (FoundRule::Told(0), FOUND_MIN_READS));
        let o = parse_other("found3,fit,told2,edges");
        assert_eq!((o.found, o.rule, o.found_min), (true, FoundRule::Told(2), 3));
        let o = parse_other("none");
        assert_eq!((o.found, o.fit, o.rule), (false, false, FoundRule::All));
    }

    /// A 60 bp duplication after the anchor at 0-based 299, a copy of the 60 bases after it but
    /// its last (RJ-23's shape: its run is 300-358 and the base past it tells the alleles
    /// apart), on a 700-base contig.
    fn long_duplication() -> (Vec<u8>, Row) {
        let c = random_seq(700, 264);
        let last = *b"ACGT".iter().find(|&&b| b != c[359] && b != c[299]).unwrap();
        let mut ins = c[300..360].to_vec();
        ins[59] = last;
        let x = Row::new(299, &c[299..300], &[&c[299..300], &ins[..]].concat());
        (c, x)
    }

    /// The columns of `hap` past its anchor, within `reach`, whose base is masked, as offsets
    /// from its anchor.
    fn masked_offsets(site: &Site, hap: &Hap, reach: usize) -> Vec<usize> {
        let a = site.anchor_in(hap) as usize;
        (1..reach).filter(|&k| a + k < hap.seq.len() && hap.seq[a + k] == WILD).collect()
    }

    #[test]
    fn the_masks_lie_at_the_same_offsets_on_every_haplotype_of_a_path_through_a_listed_change() {
        // The guard masks 365, 66 bases from the anchor, past the duplication's run. A 2 bp
        // deletion listed after 360 lies between: a context (it meets no place of X's), which a
        // read may carry. On a path through it the masked base is 64 bases from the anchor on
        // REF's haplotype, and the masks laid on X's haplotype by offset (RJ-23: "masked in both
        // windows"; RJ-27: the masks are read on every haplotype alike) must be 64 bases from
        // its anchor too. They were laid at the offset the haplotypes show without the deletion
        // (66), where a read carrying it has its base for 365 two bases earlier.
        let (c, x) = long_duplication();
        let k = Row::new(360, &c[360..363], &c[360..361]);
        let read = ReadView::new(&[b'A'; 100], &[30; 100], 0, &[Cigar::Match(100)], (0, 100), 20).unwrap();
        let candidates = Candidates { listed: vec![k.clone()], masked: vec![365], ..Candidates::default() };
        let site = Site::build_ins(x, &candidates, (0, c), std::slice::from_ref(&read), LongInsRule::ReadOn).unwrap();
        let li = site.rows.iter().position(|r| *r == k).unwrap();
        // the copy of each state's graph a path through the deletion runs through
        let on_path = |state: usize| {
            let copy = (0..8).find(|&copy| site.graphs[state].graph.copy_set(copy) == [li]).expect("a copy for the deletion");
            site.hap_on_path(state, &[li], copy)
        };
        let (reference, alt) = (on_path(0), on_path(1));
        assert_eq!(masked_offsets(&site, &reference, 100), vec![64], "REF's haplotype, through the deletion");
        assert_eq!(masked_offsets(&site, &alt, 100), vec![64], "X's haplotype, through the deletion");
        // a path that does not take it keeps the offsets without it
        let plain = |state: usize| site.hap_on_path(state, &[], 0);
        assert_eq!(masked_offsets(&site, &plain(0), 100), vec![66]);
        assert_eq!(masked_offsets(&site, &plain(1), 100), vec![66]);
    }

    #[test]
    fn every_context_source_adds_its_rows() {
        let c = random_seq(600, 31);
        let other = |p: usize| if c[p] == b'A' { b"C".to_vec() } else { b"A".to_vec() };
        let x = Row::new(300, &c[300..301], &other(300));
        // A listed deletion over X (a state) and a listed SNV beside it (a context).
        let over_x = Row::new(298, &c[298..303], &c[298..299]);
        let beside = Row::new(330, &c[330..331], &other(330));
        // The guard's: a recurring change, a mask, and another allele spelled over a window
        // that changes one base beside X only.
        let background = Row::new(270, &c[270..271], &other(270));
        let mut spelled = c[340..350].to_vec();
        spelled[5] = other(345)[0];
        let discovered = Row::new(340, &c[340..350], &spelled);
        let candidates = Candidates {
            listed: vec![over_x, beside],
            discovered: vec![discovered],
            background: vec![background],
            masked: vec![250],
            found: Vec::new(),
            edges: (None, None),
        };
        let read = ReadView::new(&[b'A'; 150], &[30; 150], 230, &[Cigar::Match(150)], (0, 150), 20).unwrap();
        // Before the respelling check (the default) leaves out the items no read needs: the
        // narrow background rule keeps every one here. The site's states (the two other
        // bases and the deletion); the contexts (the listed SNV beside X, the guard's
        // recurring change and its allele changing one base beside X); the guard's mask.
        let (window, reads) = ((0, c.clone()), std::slice::from_ref(&read));
        let s = Site::build_backed(x.clone(), &candidates, window, reads, FoundRule::All, BackgroundRule::AsIs)
            .unwrap();
        assert_eq!((s.n_states, s.rows.len() - 1 - s.n_states, s.masked.len()), (3, 3, 1));
    }

    /// The chr10:12910609 A>ATTT shape (HG002 c246 arm): an insertion of TTT after the
    /// ninth A of an A x11 run meeting a T x14 run, with a listed A>T on the next A and a
    /// listed AT>TT on the one after (an A>T written with its next base). The guard's allele
    /// X with both, written as the bases it changes (RJ-25), is AA>TTTTT over the run's last
    /// two A's, which the AT>TT runs one base past: it spells X with its listed neighbours,
    /// so it is X's, never another allele's (else every carrier ties X with it).
    #[test]
    fn an_other_state_that_is_x_with_neighbours_running_past_its_changes_is_dropped() {
        let c = contig(10, 290, b"AAAAAAAAAAATTTTTTTTTTTTTT");
        let x = Row::new(298, b"A", b"ATTT");
        let candidates = Candidates {
            listed: vec![Row::new(299, b"A", b"T"), Row::new(300, b"AT", b"TT")],
            discovered: vec![Row::new(299, b"AA", b"TTTTT")],
            background: Vec::new(),
            masked: Vec::new(),
            found: Vec::new(),
            edges: (None, None),
        };
        let read = ReadView::new(&c[230..380], &[30; 150], 230, &[Cigar::Match(150)], (0, 150), 20).unwrap();
        let s = Site::build_backed(x, &candidates, (0, c.clone()), std::slice::from_ref(&read), FoundRule::All, BackgroundRule::AsIs).unwrap();
        assert_eq!(s.n_states, 1, "the allele taken as a state");
        assert_eq!(s.graphs.len(), 2, "its graph dropped: REF's and X's alone");
    }

    /// The chr10:83775882 A>AC shape (HG002 c246 arm, at `--min-baseq` 0): an insertion of
    /// C in an A x11 run after CAAAA units, with a listed T>TA four bases before the units
    /// (an A inserted in the A run it slides through) and a listed A>C on the next base. The
    /// guard's allele of REF's length, REF with both, written as the bases it changes, starts
    /// at the units' first C: the T>TA's written base lies before it, its placements inside
    /// it. It spells REF with its listed neighbours, so it is REF's (else every REF read
    /// carrying them ties REF with it).
    #[test]
    fn an_other_state_that_is_ref_with_a_neighbour_written_before_it_is_dropped() {
        let c = contig(11, 290, b"CCTAAAACAAAACAAAACAAAAAAAAAAACCC");
        let x = Row::new(311, b"A", b"AC");
        let candidates = Candidates {
            listed: vec![Row::new(292, b"T", b"TA"), Row::new(312, b"A", b"C")],
            discovered: vec![Row::new(297, b"CAAAACAAAACAAAAA", b"ACAAAACAAAACAAAAC")],
            background: Vec::new(),
            masked: Vec::new(),
            found: Vec::new(),
            edges: (None, None),
        };
        let read = ReadView::new(&c[230..380], &[30; 150], 230, &[Cigar::Match(150)], (0, 150), 20).unwrap();
        let s = Site::build_backed(x, &candidates, (0, c.clone()), std::slice::from_ref(&read), FoundRule::All, BackgroundRule::AsIs).unwrap();
        assert_eq!(s.n_states, 1, "the allele taken as a state");
        assert_eq!(s.graphs.len(), 2, "its graph dropped: REF's and X's alone");
    }

    /// The chr5:44868216 A>AT shape (#246 arm, HG002): an insertion of T in an A run
    /// beside a T, with homozygous SNVs at the bases before and two after it and a listed
    /// SNV A>T on the next base. 0-based: A x12 at 290..302, T 302, A 303, A 304, T 305,
    /// A x13 at 306..319, T 319.
    pub(crate) fn respelt_insertion() -> (Vec<u8>, Row, Vec<Row>, Row) {
        let c = contig(43, 290, b"AAAAAAAAAAAATAATAAAAAAAAAAAAAT");
        let x = Row::new(303, b"A", b"AT");
        let listed = vec![Row::new(302, b"T", b"A"), Row::new(304, b"A", b"T"), Row::new(305, b"T", b"A")];
        // The guard's recurring 1 bp T deletion at 305: X with it spells the SNV haplotype.
        let deletion = Row::new(304, b"AT", b"A");
        (c, x, listed, deletion)
    }

    /// The FLT3-ITD shape (gate set): a 36 bp insertion after 0-based 300 copying the next
    /// 36 bases but one (offset 15), whose base the guard masks: REF with that base masked
    /// spells the insertion's first 36 bases.
    pub(crate) fn respelt_duplication() -> (Vec<u8>, Row, i64) {
        let c = random_seq(600, 61);
        let mut copy = c[301..337].to_vec();
        copy[15] = if copy[15] == b'A' { b'C' } else { b'A' };
        let x = Row::new(300, &c[300..301], &[&c[300..301], &copy[..]].concat());
        (c, x, 316)
    }

    /// The chr16:23024630 TA>AC shape (HG002, the clip audit): its carriers hold X with a
    /// 6 bp deletion beside it, which the reads write as a 7 bp deletion and a C inserted
    /// after X. 0-based, from 290: ATTGTAGTTT, X's TA at 299, ACTTGCATTT.
    pub(crate) fn split_carrier() -> (Vec<u8>, Row, Row, [Row; 2]) {
        let c = contig(47, 290, b"ATTGTAGTTTAACTTGCATTT");
        let x = Row::new(299, b"TA", b"AC");
        let carrier = Row::new(293, b"GTAGTTTA", b"AC");
        (c, x, carrier, [Row::new(290, b"ATTGTAGT", b"A"), Row::new(300, b"A", b"AC")])
    }

    #[test]
    fn items_spelling_one_change_at_xs_site_together_are_found() {
        let (c, x, _, [deletion, raw]) = split_carrier();
        // the insertion as the site takes it, anchored past X's last base
        let insertion = Row::new(301, b"A", &[b"C", &c[301..302]].concat());
        assert_eq!((raw.pos, &raw.alt_al[..]), (300, &b"AC"[..]));
        assert_eq!(insertion.alt_al, b"CA");
        let far = Row::new(420, &c[420..421], if c[420] == b'A' { b"C" } else { b"A" });
        let meets_x = |r: &Row| r.pos < x.end() && x.pos < r.end();
        let got = joined_at_site(&c, 0, (x.pos, x.end()), 100, &[deletion.clone(), insertion.clone(), far.clone()], meets_x);
        assert_eq!(got, vec![true, true, false], "the deletion and the insertion spell X's carrier together");
        // alone, neither does
        assert_eq!(joined_at_site(&c, 0, (x.pos, x.end()), 100, &[deletion, far], meets_x), vec![false, false]);
    }

    #[test]
    fn the_default_background_rule_is_respell() {
        // Decided 2026-10-27: `respell` is the default; `asis` and `off` stay for measurement,
        // and an unknown value falls back to the default.
        assert_eq!(parse_background(""), Some(BackgroundRule::Respell));
        assert_eq!(parse_background("respell"), Some(BackgroundRule::Respell));
        assert_eq!(parse_background("asis"), Some(BackgroundRule::AsIs));
        assert_eq!(parse_background("off"), Some(BackgroundRule::Off));
        assert_eq!(parse_background("other"), None);
    }

    #[test]
    fn a_background_item_respelling_a_candidate_sequence_is_found() {
        // A recurring deletion with which X spells REF's SNV haplotype; a mask on the one
        // base telling a duplication from the bases it copies.
        let (c, x, listed, deletion) = respelt_insertion();
        let far = Row::new(420, &c[420..421], if c[420] == b'A' { b"C" } else { b"A" });
        let near_snv = Row::new(298, &c[298..299], b"G");
        let site = |x: &Row| (x.pos - 12, x.end() + 20);
        let (rows, masks) = respellings(&c, 0, site(&x), 100, std::slice::from_ref(&x), &listed, &[deletion, far, near_snv], &[]);
        assert_eq!(rows, vec![2, 0, 0], "only the deletion respells, turning X into REF's SNV haplotype whole");
        assert!(masks.is_empty());
        let (c, x, telling) = respelt_duplication();
        let site = (x.pos - 1, x.pos + 17);
        let (_, masks) = respellings(&c, 0, site, 100, std::slice::from_ref(&x), &[], &[], &[telling, 250, 330]);
        assert_eq!(masks, vec![1, 0, 0], "only the mask on the telling base, over a read");
    }

    /// An indel the reads write beside X's site is a context only where the reads need it
    /// for their calls (as a respelling over a read is): a one-base deletion 40 bases past
    /// an SNV, on six REF reads, costs REF and X alike and changes no read's call, so it
    /// explains none of their differences and is left out. One the event's own reads write
    /// (a long insertion's copy of its flank, read into the reference: HG002 chr16:34590143,
    /// a 1,795-bp insertion whose reads write a 1-bp insertion four bases before it) would,
    /// as a context, tie the carriers it does not explain.
    #[test]
    fn a_found_indel_beside_the_site_no_read_needs_is_no_context() {
        let c = random_seq(600, 31);
        let x = Row::new(299, &[c[299]], &[if c[299] == b'A' { b'C' } else { b'A' }]);
        let del = Row::new(338, &c[338..340], &c[338..339]);
        let alt: Vec<u8> = [&c[..299], &x.alt_al[..], &c[300..]].concat();
        let read = |h: &[u8], s: usize, with_del: bool| {
            if with_del {
                let seq: Vec<u8> = [&h[s..339], &h[340..s + 101]].concat();
                let a = 339 - s;
                ReadView::new(&seq, &[30; 100], s as i64, &[Cigar::Match(a as u32), Cigar::Del(1), Cigar::Match((100 - a) as u32)], (0, 100), 20).unwrap()
            } else {
                ReadView::new(&h[s..s + 100], &[30; 100], s as i64, &[Cigar::Match(100)], (0, 100), 20).unwrap()
            }
        };
        let mut reads: Vec<ReadView> = (0..10).map(|i| read(&c, 250 + i, i < 6)).collect();
        reads.extend((0..10).map(|i| read(&alt, 250 + i, false)));
        let candidates = Candidates { found: vec![(del.clone(), (0..6).collect())], ..Candidates::default() };
        let s = Site::build(x.clone(), &candidates, (0, c.clone()), &reads).unwrap();
        assert!(!s.rows.contains(&del), "no read needs the deletion: no context");
    }

    /// The reads that need a found deletion are weighed however deep the site is, and however
    /// many reads that do not need it reach it first: in coordinate order, as a BAM gives
    /// them, 380 REF reads and 20 of X (starting 210 to 249) reach a 100-base deletion before
    /// the 80 carriers of X and the deletion do (starting 250 to 289), so a weighing of only
    /// the first 400 reaching it saw none that needed it and left it out. The 80 are over a
    /// twentieth of the 480: the deletion is a context.
    #[test]
    fn a_found_deletion_the_last_reads_need_is_a_context_at_any_depth() {
        let mut c = random_seq(1200, 77);
        // no slide: the anchor base differs from the last deleted base, the first deleted
        // base from the base after it
        let other = |b: u8| if b == b'A' { b'C' } else { b'A' };
        c[408] = other(c[308]);
        c[409] = other(c[309]);
        let x = Row::new(299, &[c[299]], &[other(c[299])]);
        let del = Row::new(308, &c[308..409], &c[308..309]);
        let alt: Vec<u8> = [&c[..299], &x.alt_al[..], &c[300..]].concat();
        let carrier_hap: Vec<u8> = [&alt[..309], &alt[409..]].concat();
        let whole = |h: &[u8], s: usize| ReadView::new(&h[s..s + 100], &[30; 100], s as i64, &[Cigar::Match(100)], (0, 100), 20).unwrap();
        let carrier = |k: usize| {
            let s = 309 - k;
            let cigar = [Cigar::Match(k as u32), Cigar::Del(100), Cigar::Match((100 - k) as u32)];
            ReadView::new(&carrier_hap[s..s + 100], &[30; 100], s as i64, &cigar, (0, 100), 20).unwrap()
        };
        let mut reads: Vec<ReadView> = (0..380).map(|i| whole(&c, 210 + i % 40)).collect();
        reads.extend((0..20).map(|i| whole(&alt, 210 + i % 40)));
        reads.extend((0..80).map(|i| carrier(20 + i % 40)));
        reads.sort_by_key(|r| r.ref_start);
        assert!(reads[400..].iter().all(|r| r.ref_start >= 250), "the carriers come last");
        let candidates = Candidates { found: vec![(del.clone(), (400..480).collect())], ..Candidates::default() };
        let s = Site::build(x.clone(), &candidates, (0, c.clone()), &reads).unwrap();
        assert!(s.rows.contains(&del), "the 80 carriers need the deletion: it is a context");
    }

    /// The contig, X (a 4-base insertion after base 300) and the found alleles of the
    /// presence tests: `near_x`, X with one base more (1 base from X, 5 from REF) and `near_ref`, one
    /// inserted base (1 from REF, 4 from X's 5-base form, which is X here).
    fn presence_site() -> (Vec<u8>, Row, Row) {
        let c = random_seq(600, 61);
        let ins = |bases: &[u8]| Row::new(300, &c[300..301], &[&c[300..301], bases].concat());
        (c.clone(), ins(b"TGCA"), ins(b"TGCAC"))
    }

    /// A 100-base read from the haplotype `c` with `n` bases inserted after base 300, starting
    /// at base `s` (as its aligner writes it: the insertion as an I op), named `name`.
    fn read_with_insertion(c: &[u8], bases: &[u8], s: usize, name: &str) -> ReadView {
        let hap: Vec<u8> = [&c[..301], bases, &c[301..]].concat();
        let (n, before) = (bases.len(), 301 - s);
        let cigar = if n == 0 {
            vec![Cigar::Match(100)]
        } else {
            vec![Cigar::Match(before as u32), Cigar::Ins(n as u32), Cigar::Match((100 - before - n) as u32)]
        };
        ReadView::new(&hap[s..s + 100], &[30; 100], s as i64, &cigar, (0, 100), 20).unwrap().named(name.as_bytes())
    }

    /// The graphs of the site built over `reads`, with the found allele `found` written by the
    /// first `by` reads and kept by RJ-25's presence test.
    fn states_with_found(c: &[u8], x: &Row, found: &Row, reads: &[ReadView], by: usize) -> usize {
        let candidates = Candidates { found: vec![(found.clone(), (0..by).collect())], ..Candidates::default() };
        let s = Site::build_backed(x.clone(), &candidates, (0, c.to_vec()), reads, FoundRule::Told(0), BackgroundRule::AsIs).unwrap();
        s.graphs.len()
    }

    /// RJ-25's presence test divides by the fragments spelling the allele the found one is
    /// nearest (C1a): a 5% site, 570 REF fragments, 30 of X and 3 of an allele one base from X
    /// (five from REF). 3 is at least 5% of 30, so it is at the site: a state. The judge divided
    /// by the fragments that either REF or X beats it on, 600, and dropped it.
    #[test]
    fn a_found_allele_near_x_is_found_against_the_fragments_of_x() {
        let (c, x, f) = presence_site();
        let mut reads: Vec<ReadView> = (0..3).map(|i| read_with_insertion(&c, b"TGCAC", 250 + i, &format!("f{i}"))).collect();
        reads.extend((0..30).map(|i| read_with_insertion(&c, b"TGCA", 250 + i % 45, &format!("x{i}"))));
        reads.extend((0..570).map(|i| read_with_insertion(&c, b"", 250 + i % 45, &format!("r{i}"))));
        assert_eq!(states_with_found(&c, &x, &f, &reads, 3), 3, "REF, X and the found allele");
    }

    /// The mirror: an allele one base inserted (1 from REF, 4 from X's five-base form) is
    /// nearest REF, so the fragments of REF are the bar: 30 REF fragments, 570 of X, 3 of it.
    #[test]
    fn a_found_allele_near_ref_is_found_against_the_fragments_of_ref() {
        let c = random_seq(600, 61);
        let ins = |bases: &[u8]| Row::new(300, &c[300..301], &[&c[300..301], bases].concat());
        let (x, f) = (ins(b"TGCAC"), ins(b"T"));
        let mut reads: Vec<ReadView> = (0..3).map(|i| read_with_insertion(&c, b"T", 250 + i, &format!("f{i}"))).collect();
        reads.extend((0..570).map(|i| read_with_insertion(&c, b"TGCAC", 250 + i % 45, &format!("x{i}"))));
        reads.extend((0..30).map(|i| read_with_insertion(&c, b"", 250 + i % 45, &format!("r{i}"))));
        assert_eq!(states_with_found(&c, &x, &f, &reads, 3), 3, "REF, X and the found allele");
    }

    /// Above the share it is still not found: 3 fragments against 61 of the nearest (5% of 61 is
    /// more than 3).
    #[test]
    fn a_found_allele_under_a_twentieth_of_the_nearest_is_no_state() {
        let (c, x, f) = presence_site();
        let mut reads: Vec<ReadView> = (0..3).map(|i| read_with_insertion(&c, b"TGCAC", 250 + i, &format!("f{i}"))).collect();
        reads.extend((0..61).map(|i| read_with_insertion(&c, b"TGCA", 250 + i % 45, &format!("x{i}"))));
        reads.extend((0..300).map(|i| read_with_insertion(&c, b"", 250 + i % 45, &format!("r{i}"))));
        assert_eq!(states_with_found(&c, &x, &f, &reads, 3), 2, "REF and X only");
    }

    /// Mates that disagree spell neither (the junction guard's `conflict`): three fragments whose
    /// first mate spells the found allele and whose second spells X are no fragments telling it,
    /// and no fragments X beats it on; with them counted in both, the allele was found (3 of
    /// 33). Fragments whose mates agree find it.
    #[test]
    fn mates_that_disagree_count_for_neither() {
        let (c, x, f) = presence_site();
        let site = |second: &[u8]| {
            let mut reads: Vec<ReadView> = (0..3).map(|i| read_with_insertion(&c, b"TGCAC", 250 + i, &format!("m{i}"))).collect();
            reads.extend((0..3).map(|i| read_with_insertion(&c, second, 260 + i, &format!("m{i}"))));
            reads.extend((0..10).map(|i| read_with_insertion(&c, b"TGCA", 250 + i, &format!("x{i}"))));
            reads.extend((0..20).map(|i| read_with_insertion(&c, b"", 250 + i, &format!("r{i}"))));
            states_with_found(&c, &x, &f, &reads, 3)
        };
        assert_eq!(site(b"TGCAC"), 3, "mates that agree on the found allele find it");
        assert_eq!(site(b"TGCA"), 2, "mates that disagree find nothing");
    }

    #[test]
    fn the_edit_distance_between_haplotypes_counts_the_bases_that_differ() {
        let a = b"ACGTACGTAC";
        assert_eq!(edit_distance(a, a, 8), 0);
        assert_eq!(edit_distance(a, b"ACGTTCGTAC", 8), 1, "a substitution");
        assert_eq!(edit_distance(a, b"ACGTCGTAC", 8), 1, "a deletion");
        assert_eq!(edit_distance(b"ACGTAACGTAC", a, 8), 1, "an insertion");
        assert_eq!(edit_distance(a, b"ACNTACGTAC", 8), 0, "a masked base fits any base");
        assert_eq!(edit_distance(b"ACGTACGTAC", b"ACGTAC", 8), 4, "four bases deleted");
        assert_eq!(edit_distance(b"AAAAAAAAAAAA", b"CCCCCCCCCCCC", 5), 6, "past the cap: cap + 1");
        assert_eq!(edit_distance(b"ACGTACGTAC", b"AC", 5), 6, "lengths further apart than the cap");
        assert_eq!(edit_distance(b"", b"ACG", 5), 3);
    }
}

/// Tests of a band's floor beside the full programme (`score::stand_floor`).
#[cfg(test)]
mod band_tests {
    use super::tests::random_seq;
    use super::*;

    /// A shape of a read a band may miss: a read over a tandem repeat of `unit` bases with
    /// `flank` bases of unique sequence on one side of it (`short_at_start`) and 40 on the
    /// other, X (an SNV) among those; its haplotype carries one unit deleted or inserted (`own`,
    /// bases: negative deleted) in the repeat; its aligner wrote it gapless, its bases on the
    /// long side at their own places (`anchor_long`) or those on the short side; `blind`: 0
    /// clean, 1 every 7th base masked, 2 an error in each of the three pieces the copy check
    /// reads; `alt`: X on the read.
    #[derive(Debug, Clone, Copy)]
    struct BandShape {
        unit: usize,
        own: i64,
        flank: usize,
        short_at_start: bool,
        anchor_long: bool,
        blind: u8,
        alt: bool,
    }

    /// The contig, X and the read of a [`BandShape`].
    fn band_shape(sh: BandShape, seed: u64) -> (Vec<u8>, Row, ReadView) {
        let mut c = random_seq(600, seed);
        let unit = random_seq(sh.unit, seed ^ 0x5eed);
        let copies = (60 / sh.unit).max(4);
        let (r0, r1) = (250usize, 250 + copies * sh.unit);
        for i in r0..r1 {
            c[i] = unit[(i - r0) % sh.unit];
        }
        let xp = if sh.short_at_start { r1 + 12 } else { r0 - 13 };
        let x = Row::new(xp as i64, &c[xp..=xp], &[*b"ACGT".iter().find(|&&b| b != c[xp]).unwrap()]);
        let mut h: Vec<u8> = c.clone();
        if sh.alt {
            h[xp] = x.alt_al[0];
        }
        let mid = r0 + (copies / 2) * sh.unit;
        if sh.own < 0 {
            h.drain(mid..mid + (-sh.own) as usize);
        } else {
            let ins: Vec<u8> = (0..sh.own as usize).map(|k| unit[k % sh.unit]).collect();
            h.splice(mid..mid, ins);
        }
        let (s, e) = if sh.short_at_start { (r0 - sh.flank, (r1 as i64 + 40 + sh.own) as usize) } else { (r0 - 40, (r1 as i64 + sh.flank as i64 + sh.own) as usize) };
        let mut seq = h[s..e].to_vec();
        let n = seq.len();
        let mut quals = vec![30u8; n];
        match sh.blind {
            1 => (0..n).step_by(7).for_each(|i| quals[i] = 2),
            2 => {
                for i in [5, n / 2 + 1, n - 6] {
                    seq[i] = *b"ACGT".iter().find(|&&b| b != seq[i]).unwrap();
                }
            }
            _ => {}
        }
        let first_at_own = sh.short_at_start != sh.anchor_long;
        let start = if first_at_own { s as i64 } else { (e as i64 - sh.own) - n as i64 };
        let read = ReadView::new(&seq, &quals, start, &[Cigar::Match(n as u32)], (0, n), 20).unwrap();
        (c, x, read)
    }

    /// Per state of the site, the score its band decides and the full programme's over the
    /// read's reach.
    fn band_scores(site: &Site, read: &ReadView) -> Vec<(i32, i32)> {
        let gr = site.graph_read(read);
        let mut ws = Workspace::default();
        site.graphs.iter().map(|g| (graph::score(&ShortReads, &gr, &g.graph, &mut ws), graph::reach_score(&ShortReads, &gr, &g.graph))).collect()
    }

    /// The seed the band shapes' contigs are drawn from.
    const SHAPE_SEED: u64 = 701;

    #[test]
    fn a_repeat_in_reach_lowers_what_a_band_answers_for() {
        // The band's floor is what an indel long enough to leave the band costs. A read its
        // aligner placed a repeat unit off can leave it at no cost but a shorter indel: the
        // repeat's period comes off the slack. Repeats are stretches repeating at a period for
        // two periods and 20 bases at least (one of the copy check's pieces).
        assert_eq!(score::stand_floor(16, 0), -23, "no repeat: an indel of 17");
        assert_eq!(score::stand_floor(16, 13), -10, "period 13: an indel of 4");
        assert_eq!((score::stand_floor(16, 16), score::stand_floor(16, 40)), (0, 0), "a period of the slack or more: no score short of a perfect one");
        assert_eq!(score::stand_floor(64, 13), -58);
        let mut s = random_seq(200, 9);
        let unit = b"CAGTTAGCCATGA";
        for i in 0..52 {
            s[100 + i] = unit[i % 13];
        }
        let tracts = score::tandem_tracts(&s, 64);
        assert!(tracts.iter().any(|&(a, b, p)| p == 13 && a <= 100 && b >= 152), "the 13-base repeat: {tracts:?}");
        assert!(tracts.iter().any(|&(_, _, p)| p == 26), "two units: a shift of 26");
        assert_eq!(score::free_shift(&tracts, 90, 160), 26, "four units hold a shift of two (a stretch two shifts long), not of three");
        assert_eq!(score::free_shift(&tracts, 0, 60), tracts.iter().filter(|t| t.1 > 0 && t.0 < 60).map(|t| t.2 as i64).max().unwrap_or(0));
        // a short accidental repeat is no repeat: under 20 bases
        assert!(score::tandem_tracts(b"ACGTTACGTTACG", 64).is_empty());
    }

    #[test]
    fn a_read_placed_a_repeat_unit_off_reaches_its_best_score() {
        // The red shape. A period-13 repeat with 11 unique bases before it; the read carries one
        // unit deleted, its aligner wrote it gapless from its first base (past the deletion its
        // bases sit a unit off), and every 7th base is masked, so each of the three 20-base
        // pieces the copy check reads holds a masked base and it reads none. Its best alignment
        // (-16 on REF's state) moves its first bases a unit along (free in the repeat) and takes
        // 10 unique bases as an insertion, its first base matching 23 off its own placement:
        // off the band. Under the 16-base floor alone (-23) the band stood on the alignment with
        // the unit deleted (-19). With the repeat's 13 off the slack it stands only down to -10,
        // so the wider band decides, and on the read's best.
        let sh = BandShape { unit: 13, own: -13, flank: 11, short_at_start: true, anchor_long: false, blind: 1, alt: false };
        let (c, x, read) = band_shape(sh, SHAPE_SEED);
        let site = Site::build(x.clone(), &Candidates::default(), (0, c.clone()), std::slice::from_ref(&read)).unwrap();
        assert_eq!(band_scores(&site, &read)[0], (-16, -16), "REF's state: the band's score and the full programme's");
        assert!(band_scores(&site, &read).iter().all(|&(d, f)| d == f));
    }

    #[test]
    fn every_band_shape_class_reaches_the_full_programmes_score() {
        // The classes around that shape: repeat units of 2 to 20 bases, one unit deleted or
        // inserted, the unique bases before the repeat or past it (the read's start or end),
        // the read placed by either side (an aligner seeds from either end, as from either
        // strand), the copy check blind through masks, through errors (one in each of its
        // pieces) or not, REF or X on the read. Every state's band reaches the full programme.
        let mut missed = Vec::new();
        let mut shapes = 0usize;
        for unit in 2..=20usize {
            for own in [-(unit as i64), unit as i64] {
                for flank in [5usize, 11] {
                    for short_at_start in [true, false] {
                        for anchor_long in [true, false] {
                            for blind in 0..3u8 {
                                let sh = BandShape { unit, own, flank, short_at_start, anchor_long, blind, alt: false };
                                let (c, x, read) = band_shape(sh, SHAPE_SEED);
                                let site = Site::build(x.clone(), &Candidates::default(), (0, c.clone()), std::slice::from_ref(&read)).unwrap();
                                shapes += 1;
                                if band_scores(&site, &read).iter().any(|&(d, f)| d < f) {
                                    missed.push(sh);
                                }
                            }
                        }
                    }
                }
            }
        }
        assert!(missed.is_empty(), "{} of {shapes} shapes short: {:?}", missed.len(), &missed[..missed.len().min(6)]);
    }

    /// The band shapes of every class [`every_band_shape_class_reaches_the_full_programmes_score`]
    /// walks, each with its contig, X and read.
    fn band_shape_classes() -> Vec<(BandShape, Vec<u8>, Row, ReadView)> {
        let mut out = Vec::new();
        for unit in 2..=20usize {
            for own in [-(unit as i64), unit as i64] {
                for flank in [5usize, 11] {
                    for short_at_start in [true, false] {
                        for anchor_long in [true, false] {
                            for blind in 0..3u8 {
                                let sh = BandShape { unit, own, flank, short_at_start, anchor_long, blind, alt: false };
                                let (c, x, read) = band_shape(sh, SHAPE_SEED);
                                out.push((sh, c, x, read));
                            }
                        }
                    }
                }
            }
        }
        out
    }

    /// Per state of the site, the score the judge's batch scoring decides for `gr`
    /// ([`graph::decided_states`], as a read's programmes run it) and the full programme's over
    /// the read's reach.
    fn decided_scores(site: &Site, gr: &GraphRead) -> Vec<(i32, i32)> {
        let graphs: Vec<&Graph> = site.graphs.iter().map(|g| &g.graph).collect();
        let shares: Vec<graph::Share> = site.graphs.iter().map(|g| g.share).collect();
        let decided = graph::with_workspaces(graphs.len(), |wss| graph::decided_states(&ShortReads, gr, &graphs, &shares, wss));
        decided.iter().zip(&graphs).map(|(&(d, _), g)| (d, graph::reach_score(&ShortReads, gr, g))).collect()
    }

    /// Per state of the site, the linear aligner's score on the state's haplotype (`align`:
    /// [`Scorer::align`], as `Site::reaches_state` and a call's fallback run it) and the full
    /// programme's on the same trimmed haplotype.
    fn aligned_scores(site: &Site, read: &ReadView, align: impl Fn(&Scorer, &Hap) -> (Alignment, usize)) -> Vec<(i32, i32)> {
        let sc = Scorer::new(read);
        (0..site.graphs.len())
            .map(|k| {
                let hap = site.hap_on_path(k, &[], 0);
                let near = sc.near(site, &hap);
                let (seq, _, _) = sc.prepare(site, &hap, &near);
                (align(&sc, &hap).0.score, score::align(&read.seq, seq, None).score)
            })
            .collect()
    }

    #[test]
    fn every_band_shape_class_is_decided_at_the_full_programmes_score() {
        // The judge's own batch scoring (decided_states, on the read the site gives the graph
        // scorer, its repeat counted) over the same classes: every state's decided score is the
        // full programme's.
        let classes = band_shape_classes();
        let missed: Vec<BandShape> = classes
            .iter()
            .filter(|(_, c, x, read)| {
                let site = Site::build(x.clone(), &Candidates::default(), (0, c.clone()), std::slice::from_ref(read)).unwrap();
                decided_scores(&site, &site.graph_read(read)).iter().any(|&(d, f)| d < f)
            })
            .map(|t| t.0)
            .collect();
        assert!(missed.is_empty(), "{} of {} shapes short: {:?}", missed.len(), classes.len(), &missed[..missed.len().min(6)]);
    }

    #[test]
    fn every_band_shape_class_aligns_at_the_full_programmes_score() {
        // The linear aligner (Scorer::align, its band's floor counting the repeat) over the same
        // classes: on every state's haplotype it reaches the full programme's score.
        let classes = band_shape_classes();
        let missed: Vec<BandShape> = classes
            .iter()
            .filter(|(_, c, x, read)| {
                let site = Site::build(x.clone(), &Candidates::default(), (0, c.clone()), std::slice::from_ref(read)).unwrap();
                aligned_scores(&site, read, |sc, hap| sc.align(&site, hap)).iter().any(|&(a, f)| a < f)
            })
            .map(|t| t.0)
            .collect();
        assert!(missed.is_empty(), "{} of {} shapes short: {:?}", missed.len(), classes.len(), &missed[..missed.len().min(6)]);
    }

    #[test]
    fn the_full_band_switch_scores_by_the_full_programme_in_batch_and_alignment() {
        // GBCMS_JUDGE_BAND=full (measurement only): the site's reads carry the switch, and both
        // the batch scoring and the linear aligner take the full programme with no band. With
        // the site's repeats not counted (the floor before the repeat-aware one) the red shape's
        // bands fall short; under the switch both reach the full programme.
        let sh = BandShape { unit: 13, own: -13, flank: 11, short_at_start: true, anchor_long: false, blind: 1, alt: false };
        let (c, x, read) = band_shape(sh, SHAPE_SEED);
        let mut site = Site::build(x.clone(), &Candidates::default(), (0, c.clone()), std::slice::from_ref(&read)).unwrap();
        site.tracts.clear();
        assert_eq!(site.graph_read(&read).free_shift, 0, "no repeat counted");
        assert_eq!(decided_scores(&site, &site.graph_read(&read))[0], (-19, -16), "batch: the band without the repeat falls short");
        assert!(aligned_scores(&site, &read, |sc, hap| sc.align(&site, hap)).iter().any(|&(a, f)| a < f), "linear: the band without the repeat falls short");
        site.band_full = true;
        let gr = site.graph_read(&read);
        assert!(gr.full, "the site's reads carry the switch");
        assert!(decided_scores(&site, &gr).iter().all(|&(d, f)| d == f), "batch: the full programme, every state");
        assert!(aligned_scores(&site, &read, |sc, hap| sc.align(&site, hap)).iter().all(|&(a, f)| a == f), "linear: no band");
    }

    /// A read the long-insertion rule is for: its 100 bases written by its aligner on a planted
    /// copy of them in the reference (three bases more at two places: 30M3D37M3D33M, `clip` bases
    /// of it soft-clipped at its start and end), while the haplotype with a listed insertion of `len`
    /// bases holds them `inside` bases into the insertion (100: a copy inside it; fewer: the
    /// insertion's first or last bases, the rest on the reference beside its anchor). The
    /// insertion's segment starts `gap` bases past the end of the read's REF span as the band
    /// reads it (`before`: ends `gap` bases ahead of its start): 17 is inside the window the band
    /// widens for, 18 past it; 99 inside the read's reach, 100 past it. `blind`: 0 the insertion's
    /// copy is the read's bases (the copy check sees it); 1 every 7th of the read's bases masked
    /// (from its 4th); 2 a base changed in each of the copy check's three pieces in the
    /// insertion's copy. X: an SNV on the read's aligned base nearest the insertion (within a
    /// read's length of it, a context row).
    #[derive(Debug, Clone, Copy)]
    struct LongShape {
        before: bool,
        gap: i64,
        len: usize,
        inside: usize,
        clip: (u32, u32),
        blind: u8,
    }

    const LONG_Q: usize = 400;

    /// The contig, X, the listed insertion and the read of a [`LongShape`].
    fn long_shape(sh: LongShape, seed: u64) -> (Vec<u8>, Row, Row, ReadView) {
        let other = |b: u8| *b"ACGT".iter().find(|&&x| x != b).unwrap();
        let mut c = random_seq(1200, seed);
        let s = random_seq(100, seed ^ 0x5eed);
        let mut held = s.clone();
        if sh.blind == 2 {
            for i in [5, 50, 95] {
                held[i] = other(held[i]);
            }
        }
        // the decoy: the read's bases with three more after its 30th and 67th
        let q = LONG_Q;
        let decoy: Vec<u8> = [&s[..30], &random_seq(3, seed ^ 1)[..], &s[30..67], &random_seq(3, seed ^ 2)[..], &s[67..]].concat();
        c[q..q + 106].copy_from_slice(&decoy);
        let (c0, c1) = sh.clip;
        let mut cigar = Vec::new();
        if c0 > 0 {
            cigar.push(Cigar::SoftClip(c0));
        }
        cigar.extend([Cigar::Match(30 - c0), Cigar::Del(3), Cigar::Match(37), Cigar::Del(3), Cigar::Match(33 - c1)]);
        if c1 > 0 {
            cigar.push(Cigar::SoftClip(c1));
        }
        let mut quals = vec![30u8; 100];
        if sh.blind == 1 {
            // from its 4th base (X's bases stay readable); each copy-check piece holds some
            (3..100).step_by(7).for_each(|i| quals[i] = 2);
        }
        // the read's REF span as the band reads it (soft clips extrapolated): [q, q + 106)
        let (lo, hi) = (q as i64, q as i64 + 106);
        let m = sh.inside.min(sh.len);
        let filler = random_seq(sh.len.max(m) - m + 20, seed ^ 3);
        let (p, ins) = if !sh.before {
            // the insertion after the anchor p (its segment's span starts there)
            let p = (hi + sh.gap) as usize;
            let ins: Vec<u8> = if m == 100 {
                [&filler[..10], &held[..], &filler[10..10 + sh.len - 110]].concat()
            } else {
                // the read's first 100 - m bases on the reference up to the anchor, the rest
                // the insertion's first bases
                c[p + 1 - (100 - m)..=p].copy_from_slice(&held[..100 - m]);
                [&held[100 - m..], &filler[..sh.len - m]].concat()
            };
            (p, ins)
        } else {
            // the insertion's segment ends at p + 1, `gap` bases ahead of the read's span
            let p = (lo - sh.gap - 1) as usize;
            let ins: Vec<u8> = if m == 100 {
                [&filler[..10], &held[..], &filler[10..10 + sh.len - 110]].concat()
            } else {
                // the insertion's last m bases the read's first, the rest on the reference after
                c[p + 1..p + 1 + (100 - m)].copy_from_slice(&held[m..]);
                [&filler[..sh.len - m], &held[..m]].concat()
            };
            (p, ins)
        };
        let listed = Row::new(p as i64, &c[p..=p], &[&c[p..=p], &ins[..]].concat());
        let xp = if sh.before { q + c0 as usize } else { q + 105 - c1 as usize };
        let x = Row::new(xp as i64, &c[xp..=xp], &[other(c[xp])]);
        let read = ReadView::new(&s, &quals, (q + c0 as usize) as i64, &cigar, (0, 100), 20).unwrap();
        (c, x, listed, read)
    }

    /// The read's call from per-state scores (the best per class, [`super::super::decide::decide`]).
    fn call_of(site: &Site, scores: &[i32]) -> super::super::decide::Call {
        let mut best: [Option<i32>; 3] = [None; 3];
        for (g, &s) in site.graphs.iter().zip(scores) {
            let b = &mut best[g.class as usize];
            *b = Some(b.map_or(s, |v| v.max(s)));
        }
        super::super::decide::decide(best)
    }

    /// With the long-insertion rule (`on`) or the band as it stood before it: every state's
    /// decided score against its full programme's (one graph at a time, and the batch), whether
    /// any state skips its bands, the decided and full calls, and each state's far length changes.
    #[allow(clippy::type_complexity)]
    fn long_outcome(sh: LongShape, seed: u64, on: bool) -> (Vec<(i32, i32)>, Vec<(i32, i32)>, bool, super::super::decide::Call, super::super::decide::Call, Vec<Vec<(i64, i64, i64)>>) {
        let (c, x, listed, read) = long_shape(sh, seed);
        let cand = Candidates { listed: vec![listed.clone()], ..Candidates::default() };
        let site = Site::build(x, &cand, (0, c), std::slice::from_ref(&read)).unwrap();
        assert!(site.rows.contains(&listed), "{sh:?}: the insertion is a context row");
        let gr = if on { site.graph_read(&read) } else { site.graph_read_banded(&read) };
        let mut ws = Workspace::default();
        let single: Vec<(i32, i32)> = site.graphs.iter().map(|g| (graph::score(&ShortReads, &gr, &g.graph, &mut ws), graph::reach_score(&ShortReads, &gr, &g.graph))).collect();
        let batch = decided_scores(&site, &gr);
        let skips = site.graphs.iter().any(|g| graph::skips_bands(&g.graph, &gr));
        let far = site.graphs.iter().map(|g| graph::far_changes(&g.graph, &gr)).collect();
        let decided: Vec<i32> = batch.iter().map(|b| b.0).collect();
        let full: Vec<i32> = batch.iter().map(|b| b.1).collect();
        (single, batch, skips, call_of(&site, &decided), call_of(&site, &full), far)
    }

    /// The class's checks on one shape: without the rule a state's band stands short of its full
    /// programme where `miss` (and the call differs from the full programme's); with it the read
    /// skips its bands where `fires`, and then every state's decided score and the call are the
    /// full programme's.
    fn check_long(sh: LongShape, fires: bool, miss: bool) {
        let (single, batch, skips, call, full_call, far) = long_outcome(sh, 7101, false);
        assert!(!skips, "{sh:?}: without the rule nothing skips");
        assert_eq!(single, batch, "{sh:?}: single and batch scoring agree");
        let short = batch.iter().any(|&(d, f)| d < f);
        assert_eq!(short, miss, "{sh:?}: develop's band stands short: {batch:?} (far {far:?})");
        assert_eq!(call != full_call, miss, "{sh:?}: develop's call {call:?} against the full programme's {full_call:?}");
        let (single, batch, skips, call, full_call, far) = long_outcome(sh, 7101, true);
        assert_eq!(skips, fires, "{sh:?}: skips (far {far:?})");
        assert_eq!(single, batch, "{sh:?}: single and batch scoring agree");
        if fires {
            assert!(batch.iter().all(|&(d, f)| d == f), "{sh:?}: {batch:?}");
            assert_eq!(call, full_call, "{sh:?}: the call");
        } else {
            assert_eq!(batch.iter().any(|&(d, f)| d < f), miss, "{sh:?}: unchanged where it does not fire: {batch:?}");
        }
    }

    const LONG: LongShape = LongShape { before: false, gap: 40, len: 228, inside: 100, clip: (0, 0), blind: 2 };

    #[test]
    fn a_read_inside_a_long_listed_insertion_past_its_band_gets_the_full_programmes_score_and_call() {
        // The class of HG002 3:38084467 (a VNTR; listed insertions of 2,178 and 4,071 bases 112
        // bases on; one read ALT 0 and REF -56 in its band, both 0 with none): a read whose body
        // is a copy of a stretch inside a long listed insertion, written by its aligner on a
        // reference copy with that copy's two gaps. Its band, not widened for an insertion past
        // its window, stands on the reference copy's alignment (REF -18, ALT -22: called REF); the
        // full programme runs it through the insertion (every state -12: depth only).
        for before in [false, true] {
            check_long(LongShape { before, ..LONG }, true, true);
        }
    }

    #[test]
    fn the_rule_fires_exactly_past_the_bands_window_and_within_the_reads_reach() {
        for before in [false, true] {
            // 17 bases on: the band widens for it already; 18: past its window
            check_long(LongShape { before, gap: 17, ..LONG }, false, false);
            check_long(LongShape { before, gap: 18, ..LONG }, true, true);
            // the read's length less one: in its reach; its length: past it, out of the full
            // programme's reach too, so nothing is missed and nothing fires
            check_long(LongShape { before, gap: 99, ..LONG }, true, true);
            check_long(LongShape { before, gap: 100, ..LONG }, false, false);
        }
    }

    #[test]
    fn the_rule_fires_whether_the_copy_check_sees_the_copy_or_not() {
        for before in [false, true] {
            // the insertion holds the read's own bases: the copy check sends develop to the full
            // programme already; the rule fires, to the same scores
            check_long(LongShape { before, blind: 0, ..LONG }, true, false);
            // every 7th base masked, or an error in each of the copy check's pieces: blind
            check_long(LongShape { before, blind: 1, ..LONG }, true, true);
            check_long(LongShape { before, blind: 2, ..LONG }, true, true);
        }
    }

    #[test]
    fn a_read_partly_inside_a_long_listed_insertion_gets_the_full_programmes_call() {
        // 20 to 60 of its bases the insertion's first (after the read) or last (before it), the
        // rest the reference beside the insertion's anchor
        for before in [false, true] {
            for inside in [20, 40, 60] {
                check_long(LongShape { before, inside, gap: 105 - inside as i64, ..LONG }, true, true);
            }
        }
    }

    #[test]
    fn the_rule_takes_insertions_longer_than_the_bands_slack() {
        for before in [false, true] {
            // 16 bases: no longer than the slack, the rule does not fire and the band stays short
            // (a read can hold at most 16 bases of it; the rest lies on the reference beside it)
            check_long(LongShape { before, len: 16, inside: 16, gap: 89, ..LONG }, false, true);
            check_long(LongShape { before, len: 17, inside: 17, gap: 88, ..LONG }, true, true);
            check_long(LongShape { before, len: 64, inside: 60, gap: 45, ..LONG }, true, true);
            check_long(LongShape { before, len: 65, inside: 60, gap: 45, ..LONG }, true, true);
        }
    }

    #[test]
    fn soft_clips_extend_the_reads_span_and_the_rule_still_fires() {
        for before in [false, true] {
            for clip in [(10, 0), (0, 10), (10, 10)] {
                check_long(LongShape { before, clip, ..LONG }, true, true);
            }
        }
    }

    #[test]
    fn the_whole_read_runs_every_state_in_full_and_the_linear_aligner_drops_its_band() {
        let (c, x, listed, read) = long_shape(LONG, 7101);
        let cand = Candidates { listed: vec![listed.clone()], ..Candidates::default() };
        let site = Site::build(x, &cand, (0, c), std::slice::from_ref(&read)).unwrap();
        let li = site.rows.iter().position(|r| *r == listed).unwrap();
        assert!(site.graph_read(&read).full, "the read runs whole");
        assert!(!site.graph_read_banded(&read).full, "without the rule it does not");
        // the linear aligner on each state's haplotype holding the insertion: no band, as the
        // graph scorer runs the read in full
        assert!(site.long_skips(&read), "the linear aligner drops its band");
        let sc = Scorer::new(&read);
        for k in 0..site.graphs.len() {
            let hap = site.hap_on_path(k, &[li], 0);
            let near = sc.near(&site, &hap);
            let (seq, _, _) = sc.prepare(&site, &hap, &near);
            let (got, full) = (sc.align(&site, &hap).0.score, score::align(&read.seq, seq, None).score);
            assert_eq!(got, full, "state {k}: the linear aligner's score");
        }
    }

    #[test]
    fn a_long_listed_deletion_past_the_band_holds_no_better_path_and_does_not_fire() {
        // The mirror: a read at its own place, a listed deletion past its band's window within its
        // reach. A path to the deletion pays the gap to it (the window's 18 bases at least: -24 or
        // worse) and gains nothing, so the band's score is the full programme's; the rule, on
        // insertions alone, does not fire.
        let other = |b: u8| *b"ACGT".iter().find(|&&x| x != b).unwrap();
        for before in [false, true] {
            for len in [17usize, 65, 150] {
                for gap in [18i64, 60, 99] {
                    let c = random_seq(1200, 7103);
                    let q = LONG_Q;
                    let (lo, hi) = (q as i64, q as i64 + 100);
                    // the deletion's REF span [p, p + len + 1), its anchor p
                    let p = if before { (lo - gap - len as i64 - 1) as usize } else { (hi + gap) as usize };
                    let listed = Row::new(p as i64, &c[p..=p + len], &c[p..=p]);
                    let xp = if before { q } else { q + 99 };
                    let x = Row::new(xp as i64, &c[xp..=xp], &[other(c[xp])]);
                    let read = ReadView::new(&c[q..q + 100], &[30; 100], q as i64, &[Cigar::Match(100)], (0, 100), 20).unwrap();
                    let cand = Candidates { listed: vec![listed.clone()], ..Candidates::default() };
                    let site = Site::build(x, &cand, (0, c.clone()), std::slice::from_ref(&read)).unwrap();
                    assert!(site.rows.contains(&listed), "before {before} len {len} gap {gap}: a context row");
                    assert!(!site.long_skips(&read), "before {before} len {len} gap {gap}: the linear aligner keeps its band");
                    for on in [false, true] {
                        let gr = if on { site.graph_read(&read) } else { site.graph_read_banded(&read) };
                        let skips = site.graphs.iter().any(|g| graph::skips_bands(&g.graph, &gr));
                        assert!(!skips && !gr.full, "before {before} len {len} gap {gap} on {on}: nothing skips");
                        let batch = decided_scores(&site, &gr);
                        assert!(batch.iter().all(|&(d, f)| d == f), "before {before} len {len} gap {gap} on {on}: {batch:?}");
                    }
                }
            }
        }
    }
}

/// Tests of the call examined on the traced path (`graph::kept_path_steps`, `Site::alignment_on_path_in`).
#[cfg(test)]
mod path_tests {
    use super::super::decide::judge;
    use super::tests::random_seq;
    use super::*;

    /// `c` with `rows` applied, and per base its reference offset (None inserted).
    fn applied(c: &[u8], rows: &[&Row]) -> (Vec<u8>, Vec<Option<i64>>) {
        let mut rows: Vec<&Row> = rows.to_vec();
        rows.sort_by_key(|r| r.pos);
        let (mut h, mut o, mut at) = (Vec::new(), Vec::new(), 0i64);
        for r in rows {
            h.extend_from_slice(&c[at as usize..r.pos as usize]);
            o.extend((at..r.pos).map(Some));
            let shared = r.ref_al.len().min(r.alt_al.len());
            h.extend_from_slice(&r.alt_al);
            o.extend((0..r.alt_al.len()).map(|k| (k < shared).then_some(r.pos + k as i64)));
            at = r.end();
        }
        h.extend_from_slice(&c[at as usize..]);
        o.extend((at..c.len() as i64).map(Some));
        (h, o)
    }

    /// A read of `len` bases of a haplotype from offset `s`, its CIGAR from the bases'
    /// origins (`gapless`: written with no gap at its first base's origin, as an aligner
    /// without the indel would), its quality 2 at `masked` offsets.
    fn read_on(h: &[u8], o: &[Option<i64>], s: usize, len: usize, gapless: bool, masked: &[usize]) -> Option<ReadView> {
        let s = (s..h.len()).find(|&i| o[i].is_some())?;
        let mut e = (s + len).min(h.len());
        while e > s && o[e - 1].is_none() {
            e -= 1;
        }
        let seq = &h[s..e];
        let quals: Vec<u8> = (0..seq.len()).map(|i| if masked.contains(&i) { 2 } else { 30 }).collect();
        let start = o[s]?;
        let cigar = if gapless {
            vec![Cigar::Match(seq.len() as u32)]
        } else {
            let mut ops: Vec<Cigar> = Vec::new();
            let mut last: Option<i64> = None;
            let push = |ops: &mut Vec<Cigar>, op: Cigar| match (ops.last_mut(), op) {
                (Some(Cigar::Match(n)), Cigar::Match(1)) => *n += 1,
                (Some(Cigar::Ins(n)), Cigar::Ins(1)) => *n += 1,
                _ => ops.push(op),
            };
            for &x in &o[s..e] {
                match x {
                    None => push(&mut ops, Cigar::Ins(1)),
                    Some(p) => {
                        if let Some(l) = last.filter(|&l| p > l + 1) {
                            ops.push(Cigar::Del((p - l - 1) as u32));
                        }
                        push(&mut ops, Cigar::Match(1));
                        last = Some(p);
                    }
                }
            }
            ops
        };
        ReadView::new(seq, &quals, start, &cigar, (0, seq.len()), 20)
    }

    fn roll(state: &mut u64, n: u64) -> u64 {
        *state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (*state >> 33) % n
    }

    /// A random row at `p`: an SNV, an MNP, an insertion or a deletion.
    fn random_row(c: &[u8], p: usize, st: &mut u64) -> Row {
        let other = |b: u8, k: u64| *b"ACGT".iter().filter(|&&x| x != b).nth(k as usize % 3).unwrap();
        match roll(st, 4) {
            0 => Row::new(p as i64, &c[p..=p], &[other(c[p], roll(st, 3))]),
            1 => {
                let n = 2 + roll(st, 2) as usize;
                let alt: Vec<u8> = c[p..p + n].iter().map(|&b| other(b, roll(st, 3))).collect();
                Row::new(p as i64, &c[p..p + n], &alt)
            }
            2 => {
                let n = 1 + roll(st, 6) as usize;
                let ins: Vec<u8> = (0..n).map(|_| b"ACGT"[roll(st, 4) as usize]).collect();
                Row::new(p as i64, &c[p..=p], &[&c[p..=p], &ins[..]].concat())
            }
            _ => {
                let n = 1 + roll(st, 8) as usize;
                Row::new(p as i64, &c[p..=p + n], &c[p..=p])
            }
        }
    }

    /// An alignment's columns as haplotype columns (its trim's start added), its costs and skips.
    fn laid(a: &(Alignment, usize)) -> (Vec<Placed>, Vec<i32>, Vec<u32>) {
        let cols = a.0.placed.iter().map(|p| if let Placed::At(c) = *p { Placed::At(c + a.1) } else { *p }).collect();
        (cols, a.0.costs.clone(), a.0.skipped_after.clone())
    }

    /// An alignment's score from its own costs and deletions.
    fn summed(a: &Alignment) -> i32 {
        let gaps: i32 = a.skipped_after.iter().filter(|&&k| k > 0).map(|&k| -(score::GAP_OPEN + score::GAP_EXTEND * k as i32)).sum();
        a.costs.iter().sum::<i32>() + gaps
    }

    #[test]
    fn a_reads_call_is_examined_on_the_alignment_its_score_came_from() {
        // The call (X's telling bases, the anchor, the deciding quality) is read off the read's
        // alignment to the haplotype a state's best path spells. That alignment is the path
        // itself: its bases are the haplotype's, its costs sum to the state's score. Random
        // sites of every kind of row, reads with errors, masks and indels of their own; and a
        // 4-base deletion's site in an 18-base repeat beside a listed 14-base deletion, whose
        // read the linear aligner aligns below its state's score (-20 against -17: its band
        // misses the path the graph finds), so a second alignment would examine the call on
        // other bases than its score's.
        let mut st = 83u64;
        let mut seen = 0usize;
        for case in 0..48u64 {
            let c = random_seq(700, 7300 + case);
            let x = match case % 3 {
                0 => Row::new(350, &c[350..351], &[*b"ACGT".iter().find(|&&b| b != c[350]).unwrap()]),
                1 => Row::new(350, &c[350..351], &[&c[350..351], b"TGA"].concat()),
                _ => Row::new(350, &c[350..356], &c[350..351]),
            };
            let mut rows: Vec<Row> = Vec::new();
            for _ in 0..roll(&mut st, 3) {
                let p = if roll(&mut st, 2) == 0 { 300 + roll(&mut st, 40) } else { 362 + roll(&mut st, 40) } as usize;
                let r = random_row(&c, p, &mut st);
                if !rows.contains(&r) && (r.end() < 345 || r.pos > 360) {
                    rows.push(r);
                }
            }
            let mut reads = Vec::new();
            for k in 0..10 {
                let mut on: Vec<&Row> = rows.iter().filter(|_| roll(&mut st, 2) == 0).take(1).collect();
                if k % 2 == 0 && on.iter().all(|o| o.end() <= x.pos || x.end() <= o.pos) {
                    on.push(&x);
                }
                let (mut h, mut o) = applied(&c, &on);
                if roll(&mut st, 3) == 0 {
                    let at = 335 + roll(&mut st, 30) as usize;
                    h.insert(at, h[at]);
                    o.insert(at, None);
                }
                let s = 250 + roll(&mut st, 90) as usize;
                for _ in 0..roll(&mut st, 3) {
                    let i = (s + roll(&mut st, 110) as usize).min(h.len() - 1);
                    h[i] = b"ACGT"[roll(&mut st, 4) as usize];
                }
                let masked: Vec<usize> = (0..roll(&mut st, 3)).map(|_| roll(&mut st, 110) as usize).collect();
                if let Some(r) = read_on(&h, &o, s, 100 + roll(&mut st, 40) as usize, k % 3 == 0, &masked) {
                    reads.push(r);
                }
            }
            let cand = Candidates { listed: rows.clone(), ..Candidates::default() };
            let site = Site::build(x.clone(), &cand, (0, c.clone()), &reads).unwrap();
            for read in &reads {
                for (k, (score, ex, _)) in super::super::decide::examined_alignments(&site, read, None).into_iter().enumerate() {
                    assert_eq!((ex.0.score, summed(&ex.0)), (score, score), "case {case} state {k}: the examined alignment is the state's path");
                    seen += 1;
                }
            }
        }
        assert!(seen > 1000, "{seen} alignments");
        // the deletion beside a listed deletion, in a repeat
        let mut c = random_seq(700, 31167);
        let unit = random_seq(18, 167);
        for i in 0..60 {
            c[320 + i] = unit[i % 18];
        }
        let x = Row::new(350, &c[350..355], &c[350..351]);
        let listed = Row::new(301, &c[301..316], &c[301..302]);
        let seq = b"TNCANNCTNCGNNTANCANNCTNCGNNTANCCNNCANACNNCGNCTNNCCNCCNNACNACNNTCNTGNNGCNTANNTCNCTNNGCNTGNNCTNTTNNGGNAANNAGNCCNNCGNCCNNGANTCNNAGNACNNGTNG";
        let quals: Vec<u8> = (0..seq.len()).map(|i| [30, 2, 22, 25, 2, 2, 21][i % 7]).collect();
        let cigar = [Cigar::Match(17), Cigar::Del(4), Cigar::Match(1), Cigar::Ins(18), Cigar::Match(83), Cigar::SoftClip(17)];
        let read = ReadView::new(seq, &quals, 334, &cigar, (0, seq.len()), 20).unwrap();
        let cand = Candidates { listed: vec![listed], ..Candidates::default() };
        let site = Site::build(x.clone(), &cand, (0, c.clone()), std::slice::from_ref(&read)).unwrap();
        // develop's floor for the linear aligner: the repeat-aware floor closes this gap in it too
        let both = super::super::decide::examined_alignments(&site, &read, Some(0));
        let (score, ex, lin) = &both[0];
        assert_eq!((*score, ex.0.score, lin.0.score), (-17, -17, -20), "REF's state: its score, the examined alignment's, the linear aligner's");
    }

    #[test]
    fn on_tied_placements_in_a_run_the_traced_path_is_the_aligners_own_alignment() {
        // A base more in a G run (or two, or a T more in the T run beside it) can be inserted at
        // any of the run's bases at one cost. The graph's traceback and the linear aligner take
        // the same one (both read back from the last base: an aligned base before a deletion
        // before an insertion), on every state's haplotype: these calls are as they were.
        let c = super::tests::contig(5, 344, b"GGGGGGTTTTTT");
        let x = Row::new(350, b"T", b"C");
        for (name, base, extra, at) in [("X, a G more", b'C', b"G".as_slice(), 344usize), ("X, two Gs more", b'C', b"GG", 344), ("REF, a G more", b'T', b"G", 344), ("X, a T more", b'C', b"T", 351)] {
            let mut h = c.clone();
            h[350] = base;
            let seq: Vec<u8> = [&h[290..at], extra, &h[at..410]].concat();
            let cigar = [Cigar::Match((at - 290) as u32), Cigar::Ins(extra.len() as u32), Cigar::Match((410 - at) as u32)];
            let read = ReadView::new(&seq, &vec![30; seq.len()], 290, &cigar, (0, seq.len()), 20).unwrap();
            let site = Site::build(x.clone(), &Candidates::default(), (0, c.clone()), std::slice::from_ref(&read)).unwrap();
            for (k, (_, ex, lin)) in super::super::decide::examined_alignments(&site, &read, None).into_iter().enumerate() {
                assert_eq!(laid(&ex), laid(&lin), "{name}, state {k}");
            }
        }
    }

    #[test]
    fn a_deletion_tied_across_repeat_units_is_called_on_the_paths_placement() {
        // A period-17 repeat ends 13 bases before X (C>G); the read carries X and one unit
        // deleted, its aligner writing the deletion at one unit's end (71M17D63M). Every
        // unit's end gives the same score. The call's quality is the lowest of the read's
        // confident bases where the winning alignment (X's) and the best losing one (REF's)
        // differ: X, and the bases either side of each alignment's deletion. On the traced
        // paths X's own quality, 25, is the lowest; on the linear aligner's placements (a
        // second alignment, the deletion placed apart on the two haplotypes another way) a
        // base of quality 21 beside a deletion was.
        let mut c = random_seq(700, 31072);
        let unit = random_seq(17, 72);
        for i in 0..60 {
            c[320 + i] = unit[i % 17];
        }
        let x = Row::new(350, &c[350..351], b"G");
        assert_eq!(&c[350..351], b"C");
        let seq = b"AAAGAAGTTGGACTTCGATGCACTCACTCCGGAGATCCCGTTTCCCCGCAGATCCCGTTTCCCGGCAGATCCCGTTTTAAAGCGACTACGGGTGGCCTCTGCTTTGACAAACCTGCACCGAGAACCAGCACCAC";
        let quals: Vec<u8> = (0..seq.len()).map(|i| [25, 30, 21, 30, 30, 30, 25][i % 7]).collect();
        let read = ReadView::new(seq, &quals, 287, &[Cigar::Match(71), Cigar::Del(17), Cigar::Match(63)], (0, seq.len()), 20).unwrap();
        let at_x = read.refpos.iter().position(|&p| p == 350).unwrap();
        let site = Site::build(x.clone(), &Candidates::default(), (0, c.clone()), std::slice::from_ref(&read)).unwrap();
        let v = judge(&site, &read, 20, true);
        assert_eq!((v.call, v.qual, read.quals[at_x]), (super::super::decide::Call::Alt, 25, 25), "ALT at X's own quality");
        // develop's floor for the linear aligner: the repeat-aware floor closes this gap in it too
        let both = super::super::decide::examined_alignments(&site, &read, Some(0));
        let deleted_after = |a: &Alignment| a.skipped_after.iter().position(|&k| k > 0);
        let path = (deleted_after(&both[0].1 .0), deleted_after(&both[1].1 .0));
        let lin = (deleted_after(&both[0].2 .0), deleted_after(&both[1].2 .0));
        assert!(path != lin, "the deletion's places on REF's and X's haplotypes: paths {path:?}, aligner {lin:?}");
    }
}

/// Tests of the site build's shared scoring: the read-need test against develop's, every read
/// scored alone, and the found-allele check against develop's, the given alleles scored for
/// every found allele.
#[cfg(test)]
pub(crate) mod shared_work_tests {
    use super::tests::random_seq;
    use super::*;
    use crate::shared::bam_utils::oracle::Lcg;

    /// develop's read-need test (returning its count of reads that need the item and of reads
    /// reaching it beside its answer), and its found-allele check and per-read verdict, as
    /// free functions of the site.
    mod develop {
        use super::super::*;

        pub(super) fn needed_by(kept: &Site, without: &Site, reads: &[ReadView], item: &Row) -> (bool, usize, usize) {
            let near: Vec<&ReadView> = reads.iter().filter(|r| reaches(r, item)).collect();
            let mut ws = Workspace::default();
            let mut call = |site: &Site, read: &ReadView| {
                let gr = site.graph_read(read);
                let mut best: [Option<i32>; 3] = [None; 3];
                for g in &site.graphs {
                    let s = graph::decided(&ShortReads, &gr, &g.graph, &mut ws).0;
                    let b = &mut best[g.class as usize];
                    *b = Some(b.map_or(s, |v| v.max(s)));
                }
                super::super::super::decide::decide(best)
            };
            let need = near
                .iter()
                .filter(|r| {
                    let with = call(kept, r);
                    matches!(with, super::super::super::decide::Call::Alt | super::super::super::decide::Call::Ref) && call(without, r) != with
                })
                .count();
            (need as u32 >= FOUND_MIN_READS && need as f64 >= GUARD_REF_SHARE * near.len() as f64, need, near.len())
        }

        pub(super) fn drop_graph_spellings(site: &mut Site, found: &[(Row, &[usize])], reads: &[ReadView], rule: FoundRule) {
            let fixed = match rule {
                FoundRule::All => return,
                FoundRule::Told(k) if k > 0 => Some(k),
                FoundRule::Told(_) => None,
            };
            // a read's fragment: its name (the mates share it); a read with none stands alone
            let keys: Vec<Vec<u8>> = reads
                .iter()
                .enumerate()
                .map(|(i, r)| if r.name.is_empty() { i.to_string().into_bytes() } else { r.name.clone() })
                .collect();
            let fragments = keys.iter().collect::<HashSet<_>>().len();
            let mut mates: HashMap<&Vec<u8>, Vec<usize>> = HashMap::new();
            for (i, key) in keys.iter().enumerate() {
                mates.entry(key).or_default().push(i);
            }
            let mut ws = Workspace::default();
            let mut dropped: Vec<usize> = Vec::new();
            let given: Vec<usize> = (0..site.graphs.len()).filter(|&k| site.graphs[k].class != Class::Other).collect();
            for (row, by) in found {
                let Some(o) = site.rows.iter().position(|r| r == row).filter(|&o| site.is_state(o)) else {
                    continue;
                };
                let Some(k) = site.graphs.iter().position(|g| g.row == Some(o)) else { continue };
                let rest = (0..reads.len()).filter(|i| by.binary_search(i).is_err());
                let order = by.iter().copied().chain(rest).filter(|&i| i < reads.len());
                let (keep, told, nearest) = if let Some(min_reads) = fixed {
                    let told_reads = order
                        .map(|i| verdict(site, &reads[i], k, &given, &mut ws))
                        .filter(|&v| v == Verdict::Told)
                        .take(min_reads)
                        .count();
                    (told_reads >= min_reads, told_reads, None)
                } else {
                    let mut tally = FragmentTally::default();
                    let mut scored = vec![false; reads.len()];
                    let mut settled = 0usize;
                    let mut present = false;
                    for i in order {
                        if scored[i] {
                            continue;
                        }
                        scored[i] = true;
                        let v = verdict(site, &reads[i], k, &given, &mut ws);
                        tally.add(&keys[i], v);
                        // the fragments of the site are at least those spelling the allele it is
                        // nearest: found against all of them is found against those. Fragments
                        // with a telling read are settled first: a mate not yet read may disagree.
                        if v == Verdict::Told && is_found(tally.told_order.len(), fragments) {
                            while settled < tally.told_order.len() {
                                let key = tally.told_order[settled];
                                settled += 1;
                                for &j in &mates[key] {
                                    if !scored[j] {
                                        scored[j] = true;
                                        let w = verdict(site, &reads[j], k, &given, &mut ws);
                                        tally.add(&keys[j], w);
                                    }
                                }
                            }
                            if is_found(tally.told, fragments) {
                                present = true;
                                break;
                            }
                        }
                    }
                    if present {
                        (true, tally.told, None)
                    } else {
                        // under the floor of fragments the nearest allele's are not asked for
                        let larger = tally.beaten[0].max(tally.beaten[1]);
                        let nearest = if tally.told < GUARD_MIN_READS as usize {
                            larger
                        } else {
                            match site.nearer_given(o) {
                                std::cmp::Ordering::Less => tally.beaten[0],
                                std::cmp::Ordering::Greater => tally.beaten[1],
                                std::cmp::Ordering::Equal => larger,
                            }
                        };
                        (is_found(tally.told, nearest), tally.told, Some(nearest))
                    }
                };
                log::debug!(
                    "haplotype judge: the found allele {}:{}>{} at {}:{}>{} (written by {} of {} reads, told on {} fragments, beaten by the allele it is nearest on {}) → {}",
                    row.pos + 1,
                    String::from_utf8_lossy(&row.ref_al),
                    String::from_utf8_lossy(&row.alt_al),
                    site.rows[0].pos + 1,
                    String::from_utf8_lossy(&site.rows[0].ref_al),
                    String::from_utf8_lossy(&site.rows[0].alt_al),
                    by.len(),
                    reads.len(),
                    told,
                    nearest.map_or_else(|| "-".to_string(), |n| n.to_string()),
                    if keep { "another allele, a state" } else { "X's or REF's spelling, not a state" },
                );
                if !keep {
                    dropped.push(k);
                }
            }
            dropped.sort_unstable();
            dropped.dedup();
            let gone: Vec<usize> = dropped.iter().filter_map(|&k| site.graphs[k].row).collect();
            for k in dropped.into_iter().rev() {
                site.graphs.remove(k);
            }
            if !gone.is_empty() {
                site.max_shift = (0..site.rows.len())
                    .filter(|r| !gone.contains(r))
                    .map(|r| site.rows[r].ref_al.len().abs_diff(site.rows[r].alt_al.len()) as i64)
                    .sum();
            }
        }

        pub(super) fn verdict(site: &Site, read: &ReadView, k: usize, given: &[usize], ws: &mut Workspace) -> Verdict {
            let gr = site.graph_read(read);
            let own = graph::score(&ShortReads, &gr, &site.graphs[k].graph, ws);
            let mut best: [Option<i32>; 2] = [None, None];
            for &g in given {
                let score = graph::score(&ShortReads, &gr, &site.graphs[g].graph, ws);
                let class = usize::from(site.graphs[g].class != Class::Ref);
                best[class] = best[class].max(Some(score));
            }
            match best.iter().flatten().max().copied() {
                None => Verdict::Told,
                Some(top) if top <= own - DELTA => Verdict::Told,
                Some(top) if top >= own + DELTA => Verdict::Beaten((0..2).filter(|&c| best[c] == Some(top)).fold(0, |m, c| m | 1 << c)),
                Some(_) => Verdict::Silent,
            }
        }

    }

    /// `contig` with `rows` applied, right to left.
    pub(crate) fn applied(contig: &[u8], rows: &[&Row]) -> Vec<u8> {
        let mut rows: Vec<&Row> = rows.to_vec();
        rows.sort_by_key(|r| std::cmp::Reverse(r.pos));
        let mut s = contig.to_vec();
        for r in rows {
            s.splice(r.pos as usize..r.pos as usize + r.ref_al.len(), r.alt_al.iter().copied());
        }
        s
    }

    fn other(b: u8) -> u8 {
        if b == b'A' {
            b'C'
        } else {
            b'A'
        }
    }

    fn bases(rng: &mut Lcg, n: usize) -> Vec<u8> {
        (0..n).map(|_| b"ACGT"[rng.below(4) as usize]).collect()
    }

    /// A row at 0-based `at` of `c`: an SNV, an MNV, an insertion or a deletion of 1 to 3 bases,
    /// or (`long`) a deletion of 15 to 80 bases now and then.
    fn random_row(rng: &mut Lcg, c: &[u8], at: usize, long: bool) -> Row {
        if long && rng.chance(1, 2) {
            return Row::new(at as i64, &c[at..at + 16 + rng.below(65) as usize], &c[at..=at]);
        }
        match rng.below(4) {
            0 => Row::new(at as i64, &c[at..=at], &[other(c[at])]),
            1 => Row::new(at as i64, &c[at..at + 2], &[other(c[at]), other(c[at + 1])]),
            2 => {
                let n = 1 + rng.below(3) as usize;
                Row::new(at as i64, &c[at..=at], &[&c[at..=at], &bases(rng, n)[..]].concat())
            }
            _ => Row::new(at as i64, &c[at..at + 2 + rng.below(3) as usize], &c[at..=at]),
        }
    }

    /// The haplotype `rows` (none overlapping) make of `c`, and the reference position of each
    /// of its bases (None for an inserted one): the alignment an aligner writes for its reads.
    fn haplotype_on(c: &[u8], rows: &[&Row]) -> (Vec<u8>, Vec<Option<i64>>) {
        let mut sorted: Vec<&Row> = rows.to_vec();
        sorted.sort_by_key(|r| r.pos);
        let (mut h, mut at) = (Vec::new(), Vec::new());
        let mut cursor = 0usize;
        for r in sorted {
            let p = r.pos as usize;
            h.extend_from_slice(&c[cursor..p]);
            at.extend((cursor..p).map(|g| Some(g as i64)));
            let common = r.ref_al.len().min(r.alt_al.len());
            h.extend_from_slice(&r.alt_al);
            at.extend((0..r.alt_al.len()).map(|i| (i < common).then_some((p + i) as i64)));
            cursor = p + r.ref_al.len();
        }
        h.extend_from_slice(&c[cursor..]);
        at.extend((cursor..c.len()).map(|g| Some(g as i64)));
        (h, at)
    }

    /// A read of `len` bases of the haplotype `rows` make of `c` from its position `s`: as its
    /// aligner writes it (its indels as I and D ops, an inserted run at an end as a soft clip),
    /// or aligned through in one block, or that block with an inserted and a deleted base (the
    /// same span, other positions); a base or three read below `--min-baseq` now and then.
    fn read_of(rng: &mut Lcg, c: &[u8], rows: &[&Row], s: usize, len: usize) -> Option<ReadView> {
        let (h, at) = haplotype_on(c, rows);
        let seq = h.get(s..s + len)?;
        let pos = &at[s..s + len];
        let mut quals = vec![30u8; len];
        if rng.chance(1, 6) {
            for _ in 0..1 + rng.below(3) {
                quals[rng.below(len as u64) as usize] = 10;
            }
        }
        let first = pos.iter().position(Option::is_some)?;
        let start = pos[first]?;
        let (cigar, ref_start) = match rng.below(8) {
            0 => (vec![Cigar::Match(len as u32)], start - first as i64),
            1 if len > 20 => {
                let a = 5 + rng.below(len as u64 / 2) as u32;
                let b = 3 + rng.below(len as u64 / 4) as u32;
                (vec![Cigar::Match(a), Cigar::Ins(1), Cigar::Match(b), Cigar::Del(1), Cigar::Match(len as u32 - a - b - 1)], start - first as i64)
            }
            _ => {
                let mut ops: Vec<Cigar> = Vec::new();
                let push = |ops: &mut Vec<Cigar>, op: Cigar| match (ops.last_mut(), op) {
                    (Some(Cigar::Match(k)), Cigar::Match(n)) | (Some(Cigar::Ins(k)), Cigar::Ins(n)) | (Some(Cigar::SoftClip(k)), Cigar::SoftClip(n)) => *k += n,
                    _ => ops.push(op),
                };
                let last = pos.iter().rposition(Option::is_some)?;
                let mut prev: Option<i64> = None;
                for (i, p) in pos.iter().enumerate() {
                    match *p {
                        _ if i < first || i > last => push(&mut ops, Cigar::SoftClip(1)),
                        None => push(&mut ops, Cigar::Ins(1)),
                        Some(g) => {
                            if let Some(q) = prev.filter(|&q| g > q + 1) {
                                ops.push(Cigar::Del((g - q - 1) as u32));
                            }
                            push(&mut ops, Cigar::Match(1));
                            prev = Some(g);
                        }
                    }
                }
                (ops, start)
            }
        };
        ReadView::new(seq, &quals, ref_start.max(0), &cigar, (0, len), 20)
    }

    /// Another read alike to `r`, or one differing in a way the scorer reads: its qualities
    /// changed where no base's masking changes (alike), a base masked more (not alike), or its
    /// bases placed with an inserted and a deleted base over the same span (not alike).
    fn twin(rng: &mut Lcg, r: &ReadView) -> ReadView {
        let mut t = r.clone();
        match rng.below(4) {
            0 => {}
            1 => {
                for q in t.quals.iter_mut() {
                    *q = if *q >= 20 { 35 + rng.below(6) as u8 } else { 2 + rng.below(15) as u8 };
                }
            }
            2 => {
                let i = rng.below(t.seq.len() as u64) as usize;
                t.quals[i] = 5;
                t.seq[i] = WILD;
            }
            _ => {
                let n = t.seq.len();
                if n > 20 && t.refpos.windows(2).all(|w| w[1] == w[0] + 1) {
                    let a = 5 + rng.below(n as u64 / 2) as usize;
                    let b = a + 2 + rng.below(4) as usize;
                    let start = t.refpos[0];
                    let cigar = [Cigar::Match(a as u32), Cigar::Ins(1), Cigar::Match((b - a - 1) as u32), Cigar::Del(1), Cigar::Match((n - b) as u32)];
                    if let Some(v) = ReadView::new(&r.seq, &r.quals, start, &cigar, (0, n), 20) {
                        t = v;
                    }
                }
            }
        }
        t
    }

    /// `r` placed as it is (its positions and span) with the bases of haplotype `h` from `s` in
    /// place of its own, masked where its qualities are below `--min-baseq`: a read the scorer
    /// reads apart from `r`, though its aligner placed it alike.
    fn placed_like(r: &ReadView, h: &[u8], s: usize) -> Option<ReadView> {
        let bases = h.get(s..s + r.seq.len())?;
        let seq = bases.iter().zip(&r.quals).map(|(&b, &q)| if q < 20 { WILD } else { b }).collect();
        Some(ReadView { seq, ..r.clone() })
    }

    /// The bases a read takes before the junction of the long deletion past X (haplotype
    /// position `junction`), X's own among them: from those reaching back to X's first base to
    /// some 20 more.
    fn least_pre(rng: &mut Lcg, junction: usize) -> usize {
        junction - 299 + rng.below(20) as usize
    }

    /// A read-need case: X (an SNV, an MNV, an insertion or a deletion) at 0-based 299 of a
    /// 700-base contig; one to three items beside it (rows of the same kinds, 6 to 60 bases
    /// off); reads of REF and of X, and of each with one item, their numbers about the read-need
    /// test's bar (two reads, and a twentieth of those reaching the item), placed over X and
    /// the items or past them; some reads repeated alike or nearly alike ([`twin`]); in BAM
    /// order, in no order, or the item's carriers last.
    pub(crate) fn need_case(rng: &mut Lcg) -> (Vec<u8>, Row, Vec<Row>, Vec<ReadView>) {
        let c = random_seq(700, rng.below(1 << 40));
        let x = random_row(rng, &c, 299, false);
        let mut items: Vec<Row> = Vec::new();
        // half the cases: a long deletion just past X, which its carriers holding X on the
        // deletion's shorter side need (their count drawn about the bar)
        let bar = rng.chance(1, 2);
        if bar {
            let at = 299 + x.ref_al.len() + 3 + rng.below(12) as usize;
            items.push(Row::new(at as i64, &c[at..at + 26 + rng.below(35) as usize], &c[at..=at]));
        }
        for _ in 0..rng.below(3) {
            // a long deletion near X: the carriers holding X on its shorter side need it
            let d = if rng.chance(1, 2) { 2 + rng.below(25) as i64 } else { 6 + rng.below(55) as i64 };
            let item = if rng.chance(1, 2) { random_row(rng, &c, (299 + d + 4) as usize, true) } else {
                let r = random_row(rng, &c, (299 - d - 4) as usize, true);
                if r.end() > 297 {
                    continue;
                }
                r
            };
            if items.iter().all(|r| item.pos > r.end() + 3 || r.pos > item.end() + 3) {
                items.push(item);
            }
        }
        let mut reads: Vec<ReadView> = Vec::new();
        let mut carriers: Vec<ReadView> = Vec::new();
        let mut add = |rng: &mut Lcg, rows: &[&Row], n: u64, into_carriers: bool| {
            for _ in 0..n {
                let len = 50 + rng.below(51) as usize;
                let s = (299 + 12 - len as i64 + rng.below(len as u64 + 60) as i64 - 30).max(0) as usize;
                // the haplotype's own coordinates: an item before X shifts X along it
                let s = (s as i64 + rows.iter().filter(|r| r.pos < 299).map(|r| r.alt_al.len() as i64 - r.ref_al.len() as i64).sum::<i64>()).max(0) as usize;
                let Some(r) = read_of(rng, &c, rows, s, len) else { continue };
                let copies = if rng.chance(1, 4) { 1 + rng.below(3) } else { 0 };
                let out = if into_carriers { &mut carriers } else { &mut reads };
                for _ in 0..copies {
                    out.push(twin(rng, &r));
                }
                out.push(r);
            }
        };
        let (n_ref, n_x) = (rng.below(50), rng.below(30));
        add(rng, &[], n_ref, false);
        add(rng, &[&x], n_x, false);
        for item in items.clone() {
            let (n_both, n_item, last) = (rng.below(9), rng.below(6), rng.chance(1, 2));
            add(rng, &[&x, &item], n_both, true);
            add(rng, &[&item], n_item, last);
        }
        if bar {
            // The reads across the deletion's junction holding X on its shorter side, which need
            // it, their number drawn about the bar; each drawn as one of three shapes.
            let item = &items[0];
            let junction = (item.pos + 1 + x.alt_al.len() as i64 - x.ref_al.len() as i64) as usize;
            let h = applied(&c, &[&x, item]);
            let (end, at, gap) = (item.end(), item.pos, (item.ref_al.len() - item.alt_al.len()) as u32);
            // a pair in either order; a read whose pair is not drawn, alone
            let mut pair = |rng: &mut Lcg, a: Option<ReadView>, b: Option<ReadView>| match (a, b) {
                (Some(a), Some(b)) if rng.chance(1, 2) => carriers.extend([a, b]),
                (Some(a), Some(b)) => carriers.extend([b, a]),
                (Some(a), None) => carriers.push(a),
                _ => {}
            };
            for _ in 0..rng.below(6) {
                let (pre, post) = (least_pre(rng, junction), 30 + rng.below(50) as usize);
                let len = pre + post;
                let Some(bases) = h.get(junction - pre..junction + post) else { continue };
                let quals = vec![30u8; len];
                let view = |start: i64, cigar: &[Cigar]| ReadView::new(bases, &quals, start, cigar, (0, len), 20);
                match rng.below(5) {
                    // as its aligner writes it, now and then beside a read placed alike that holds
                    // REF's or X's bases alone (which needs no item)
                    0 | 1 => {
                        let Some(r) = read_of(rng, &c, &[&x, item], junction - pre, len) else { continue };
                        let other = if rng.chance(1, 2) { c.clone() } else { applied(&c, &[&x]) };
                        let twin = if rng.chance(1, 2) { placed_like(&r, &other, junction - pre) } else { None };
                        pair(rng, Some(r), twin);
                    }
                    // alike in bases, positions and span but for a clip: written through (the bases
                    // before the junction placed over the deleted ones), or with the aligner's clip
                    // of the bases before the junction, which starts it where the deletion ends,
                    // so it does not reach it
                    2 => {
                        let (through, clipped) = (view(end - pre as i64, &[Cigar::Match(len as u32)]), view(end, &[Cigar::SoftClip(pre as u32), Cigar::Match(post as u32)]));
                        assert!(through.as_ref().is_some_and(|r| reaches(r, item)) && clipped.as_ref().is_some_and(|r| !reaches(r, item)));
                        pair(rng, through, clipped);
                    }
                    // the same, the clip of the anchor and the bases after it, which ends it before
                    // the deletion's first base
                    3 => {
                        let s = at - (pre as i64 - 1);
                        let (through, clipped) = (view(s, &[Cigar::Match(len as u32)]), view(s, &[Cigar::Match(pre as u32 - 1), Cigar::SoftClip(post as u32 + 1)]));
                        assert!(through.as_ref().is_some_and(|r| reaches(r, item)) && clipped.as_ref().is_some_and(|r| !reaches(r, item)));
                        pair(rng, through, clipped);
                    }
                    // alike but for their positions: the deletion written where it lies, or at the
                    // read's end (the bases past the junction placed over the deleted ones), over
                    // the same span. Without the deletion as a row the first read's band, around
                    // its bases' places, may stand on leaving X's side over; the second's cannot.
                    _ => {
                        let s = at + 1 - pre as i64;
                        let placed = view(s, &[Cigar::Match(pre as u32), Cigar::Del(gap), Cigar::Match(post as u32)]);
                        let moved = view(s, &[Cigar::Match(len as u32), Cigar::Del(gap)]);
                        assert!(placed.as_ref().zip(moved.as_ref()).is_some_and(|(p, m)| (p.ref_start, p.ref_end) == (m.ref_start, m.ref_end) && p.refpos != m.refpos));
                        pair(rng, placed, moved);
                    }
                }
            }
        }
        match rng.below(3) {
            0 => {
                reads.extend(carriers);
                reads.sort_by_key(|r| r.ref_start);
            }
            1 => {
                reads.extend(carriers);
                for i in (1..reads.len()).rev() {
                    reads.swap(i, rng.below(i as u64 + 1) as usize);
                }
            }
            _ => reads.extend(carriers),
        }
        (c, x, items, reads)
    }

    /// The site with `whole` left out, as the read-need test builds it.
    pub(crate) fn built(c: &[u8], x: &Row, items: &[Row], reads: &[ReadView], whole: &[Row]) -> Option<Site> {
        let candidates = Candidates { background: items.to_vec(), ..Candidates::default() };
        let d = Dropped { rows: whole.to_vec() };
        Site::build_core(x.clone(), &candidates, (0, c.to_vec()), reads, other_option().rule, background_rule(), long_ins_rule(), Some(&d))
    }

    #[test]
    fn reads_are_scored_as_one_only_where_the_scorer_reads_them_alike() {
        // The read-need test scores one read per group and weighs it by its group's reads. Reads
        // alike in their bases (as masked), their aligned positions and their span are one group,
        // whatever their qualities (masking alike), tags and names; a read differing in any of
        // those is a group of its own: the scorer reads each of them ([`Site::graph_read`]).
        let c = random_seq(400, 0x3a07);
        let view = |seq: &[u8], quals: &[u8], start: i64, cigar: &[Cigar]| ReadView::new(seq, quals, start, cigar, (0, seq.len()), 20).unwrap();
        let bases = &c[100..200];
        let one = view(bases, &[30; 100], 100, &[Cigar::Match(100)]);
        let mut another = bases.to_vec();
        another[50] = other(another[50]);
        let (mut low, mut high) = ([30u8; 100], [38u8; 100]);
        low[50] = 10;
        high[7] = 21;
        let tags = AlnTags { mapq: 3, best: Some(5), elsewhere: None, nm: Some(2) };
        let reads = vec![
            one.clone(),
            // other qualities (no base masked), tags and name: alike
            view(bases, &high, 100, &[Cigar::Match(100)]).named(b"m").tagged(tags),
            // another base
            view(&another, &[30; 100], 100, &[Cigar::Match(100)]),
            // a base masked
            view(bases, &low, 100, &[Cigar::Match(100)]),
            // other positions over the same span
            view(bases, &[30; 100], 100, &[Cigar::Match(40), Cigar::Ins(1), Cigar::Match(30), Cigar::Del(1), Cigar::Match(29)]),
            // the same positions, a longer span
            view(bases, &[30; 100], 100, &[Cigar::Match(100), Cigar::Del(2)]),
            // another start
            view(bases, &[30; 100], 101, &[Cigar::Match(100)]),
            one.clone(),
            // its first five bases clipped: the same positions (a clip's are extrapolated) and
            // end, another start
            view(bases, &[30; 100], 105, &[Cigar::SoftClip(5), Cigar::Match(95)]),
            // its last five bases clipped: the same positions and start, another end
            view(bases, &[30; 100], 100, &[Cigar::Match(95), Cigar::SoftClip(5)]),
        ];
        assert!(reads[4].ref_end == reads[0].ref_end && reads[4].refpos != reads[0].refpos);
        assert!(reads[5].refpos == reads[0].refpos && reads[5].ref_end != reads[0].ref_end);
        let (lead, trail) = (&reads[8], &reads[9]);
        assert!((&lead.seq, &lead.refpos, lead.ref_end) == (&one.seq, &one.refpos, one.ref_end) && lead.ref_start != one.ref_start);
        assert!((&trail.seq, &trail.refpos, trail.ref_start) == (&one.seq, &one.refpos, one.ref_start) && trail.ref_end != one.ref_end);
        let need = ReadNeed::new(&reads);
        let groups: Vec<(usize, usize)> = need.groups.iter().map(|&(r, n)| (reads.iter().position(|x| std::ptr::eq(x, r)).unwrap(), n)).collect();
        assert_eq!(groups, vec![(0, 3), (2, 1), (3, 1), (4, 1), (5, 1), (6, 1), (8, 1), (9, 1)]);
    }

    #[test]
    fn the_weighing_stops_only_where_every_group_gives_the_answer() {
        // Random groups of reads (weights 1 to 4), random needs, and random bars of the
        // read-need test's form (at least `min` reads and a `share` of all of them): the answer
        // with the weighing cut short is the one counting every group, each group is asked about
        // once and in order, and none is asked about once the answer is fixed.
        let mut rng = Lcg::new(0x5eed_3a01);
        let (mut early, mut met_cases) = (0usize, 0usize);
        for case in 0..40_000 {
            let weights: Vec<usize> = (0..rng.below(30)).map(|_| 1 + rng.below(4) as usize).collect();
            let odds = 1 + rng.below(3);
            let needs: Vec<bool> = weights.iter().map(|_| rng.chance(odds, 4)).collect();
            let total: usize = weights.iter().sum();
            let (min, share) = (rng.below(5) as u32, [0.0, 0.05, 0.1, 0.3, 0.5][rng.below(5) as usize]);
            let floor = share * total as f64;
            let met = |n: usize| n as u32 >= min && n as f64 >= floor;
            let all: usize = weights.iter().zip(&needs).filter(|(_, &b)| b).map(|(w, _)| w).sum();
            let mut asked: Vec<usize> = Vec::new();
            let got = weighed(&weights, met, |i| {
                asked.push(i);
                needs[i]
            });
            assert_eq!(got, met(all), "case {case}: {weights:?} {needs:?} {min} {share}");
            assert!(asked.iter().enumerate().all(|(k, &i)| k == i), "case {case}: asked out of order");
            // the answer was open before the last group asked about was weighed
            let before: usize = asked.iter().take(asked.len().saturating_sub(1)).filter(|&&i| needs[i]).map(|&i| weights[i]).sum();
            let left: usize = asked.last().map_or(0, |&l| weights[l..].iter().sum());
            assert!(asked.is_empty() || (!met(before) && met(before + left)), "case {case}: asked past the answer");
            early += usize::from(asked.len() < weights.len());
            met_cases += usize::from(got);
        }
        assert!(early > 10_000 && met_cases > 10_000 && met_cases < 35_000, "{early} stopped early, {met_cases} met");
    }

    #[test]
    fn the_read_need_test_answers_as_develops_every_read_scored_alone() {
        // Random sites and reads about the bar (above): for every item, in random order, the
        // test with its work shared (reads alike scored once, each read's call with every item
        // made once for every item, the states scored together) answers as develop's, which
        // scored every reaching read on both sites, each state alone.
        let mut rng = Lcg::new(0x5eed_3a02);
        let (mut asked, mut at_bar, mut yes, mut alike) = (0usize, 0usize, 0usize, 0usize);
        for case in 0..160 {
            let (c, x, items, reads) = need_case(&mut rng);
            let Some(kept) = built(&c, &x, &items, &reads, &[]) else { continue };
            let mut need = ReadNeed::new(&reads);
            alike += need.groups.iter().filter(|g| g.1 > 1).count();
            let mut order: Vec<usize> = (0..items.len()).collect();
            order.extend(0..items.len());
            for i in (1..order.len()).rev() {
                order.swap(i, rng.below(i as u64 + 1) as usize);
            }
            for &k in &order {
                let item = &items[k];
                let Some(without) = built(&c, &x, &items, &reads, std::slice::from_ref(item)) else { continue };
                let (want, n, near) = develop::needed_by(&kept, &without, &reads, item);
                // its score tables are its own: the thread's pooled ones, which the budget charges,
                // are as they were
                let pool = graph::pool_bytes();
                assert_eq!(need.needed_by(&kept, &without, item), want, "case {case} item {k}: {n} of {near} reads need it");
                assert_eq!(graph::pool_bytes(), pool, "case {case} item {k}: the thread's pooled work space");
                let bar = (0..=near).find(|&m| m as u32 >= FOUND_MIN_READS && m as f64 >= GUARD_REF_SHARE * near as f64).unwrap_or(usize::MAX);
                asked += 1;
                at_bar += usize::from(n.abs_diff(bar) <= 1);
                yes += usize::from(want);
            }
        }
        assert!(asked > 250 && at_bar > 60 && yes > 30 && yes + 30 < asked, "{asked} asked, {at_bar} at the bar, {yes} needed");
        assert!(alike > 300, "{alike} groups of reads alike");
    }

    /// A found-allele case: X an insertion of 2 to 5 bases after 0-based 300 of a 600-base
    /// contig, and two to four other insertions or deletions there (the found alleles); reads of
    /// REF, of X and of each found allele, as their aligners write them (an I or a D op), some
    /// repeated; the found alleles' writers first named.
    #[allow(clippy::type_complexity)]
    fn found_case(rng: &mut Lcg) -> (Vec<u8>, Row, Vec<(Row, Vec<usize>)>, Vec<ReadView>) {
        let c = random_seq(600, rng.below(1 << 40));
        let n = 2 + rng.below(4) as usize;
        let unit = bases(rng, n);
        let ins = |b: &[u8]| Row::new(300, &c[300..301], &[&c[300..301], b].concat());
        let x = ins(&unit);
        let mut found: Vec<Row> = Vec::new();
        for _ in 0..2 + rng.below(3) {
            let r = if rng.chance(1, 3) {
                Row::new(300, &c[300..302 + rng.below(3) as usize], &c[300..301])
            } else {
                let mut b = unit.clone();
                match rng.below(3) {
                    0 => b.push(b"ACGT"[rng.below(4) as usize]),
                    1 => {
                        b.pop();
                    }
                    _ => {
                        let n = 1 + rng.below(6) as usize;
                        b = bases(rng, n);
                    }
                }
                if b.is_empty() {
                    b.push(b'T');
                }
                ins(&b)
            };
            if r != x && !found.contains(&r) {
                found.push(r);
            }
        }
        let mut reads: Vec<ReadView> = Vec::new();
        let mut by: Vec<Vec<usize>> = vec![Vec::new(); found.len()];
        let write = |rng: &mut Lcg, row: Option<&Row>, name: String| -> Option<ReadView> {
            let len = 60 + rng.below(41) as usize;
            let s = 301 - 10 - rng.below(len as u64 - 20) as usize;
            let rows: Vec<&Row> = row.into_iter().collect();
            let h = applied(&c, &rows);
            let seq = h.get(s..s + len)?;
            let before = (301 - s) as u32;
            let cigar = match row {
                Some(r) if r.alt_al.len() > r.ref_al.len() => {
                    let k = (r.alt_al.len() - r.ref_al.len()) as u32;
                    vec![Cigar::Match(before), Cigar::Ins(k), Cigar::Match(len as u32 - before - k)]
                }
                Some(r) if r.alt_al.len() < r.ref_al.len() => {
                    let k = (r.ref_al.len() - r.alt_al.len()) as u32;
                    vec![Cigar::Match(before), Cigar::Del(k), Cigar::Match(len as u32 - before)]
                }
                _ => vec![Cigar::Match(len as u32)],
            };
            let quals: Vec<u8> = (0..len).map(|_| if rng.chance(1, 40) { 10 } else { 30 }).collect();
            ReadView::new(seq, &quals, s as i64, &cigar, (0, len), 20).map(|v| v.named(name.as_bytes()))
        };
        for (j, f) in found.iter().enumerate() {
            for i in 0..1 + rng.below(6) {
                if let Some(r) = write(rng, Some(f), format!("f{j}.{i}")) {
                    by[j].push(reads.len());
                    reads.push(r);
                }
            }
        }
        for i in 0..rng.below(40) {
            if let Some(r) = write(rng, Some(&x), format!("x{i}")) {
                reads.push(r);
            }
        }
        for i in 0..rng.below(60) {
            if let Some(r) = write(rng, None, format!("r{i}")) {
                reads.push(r);
            }
        }
        // reads alike, and the mates of some fragments: a read of another allele (REF, X or
        // another found allele) under the name of one that writes a found allele
        for _ in 0..rng.below(8) {
            if reads.is_empty() {
                break;
            }
            let k = rng.below(reads.len() as u64) as usize;
            let t = reads[k].clone();
            reads.push(t);
        }
        let writers: Vec<usize> = by.iter().flatten().copied().collect();
        for _ in 0..rng.below(6) {
            let Some(&w) = writers.get(rng.below(writers.len() as u64) as usize) else { break };
            let pick = rng.below(found.len() as u64 + 2) as usize;
            let row = match pick {
                0 => None,
                1 => Some(&x),
                k => Some(&found[k - 2]),
            };
            let name = String::from_utf8_lossy(&reads[w].name).into_owned();
            if let Some(m) = write(rng, row, name) {
                reads.push(m);
            }
        }
        (c, x, found.into_iter().zip(by).collect(), reads)
    }

    #[test]
    fn the_found_allele_check_scores_each_reads_given_alleles_once_as_develop_scored_them_for_each() {
        // Random found-allele sites (all found alleles kept as states): each read's verdict on
        // each found allele, asked in random order with its given alleles' scores kept from its
        // first verdict, is develop's verdict scored afresh; and the check itself, under every
        // rule, drops the graphs develop's drops.
        let mut rng = Lcg::new(0x5eed_3a03);
        let (mut verdicts, mut kinds, mut sites, mut dropped) = (0usize, [0usize; 3], 0usize, 0usize);
        for case in 0..80 {
            let (c, x, found, reads) = found_case(&mut rng);
            let candidates = Candidates { found: found.clone(), ..Candidates::default() };
            let Some(site) = Site::build_backed(x.clone(), &candidates, (0, c.clone()), &reads, FoundRule::All, BackgroundRule::AsIs) else { continue };
            let given: Vec<usize> = (0..site.graphs.len()).filter(|&k| site.graphs[k].class != Class::Other).collect();
            let others: Vec<usize> = (0..site.graphs.len()).filter(|&k| site.graphs[k].class == Class::Other).collect();
            if others.len() < 2 {
                continue;
            }
            sites += 1;
            let (mut ws, mut ws0) = (Workspace::default(), Workspace::default());
            let mut kept: Vec<Option<[Option<i32>; 2]>> = vec![None; reads.len()];
            for _ in 0..others.len() * reads.len() {
                let (k, i) = (others[rng.below(others.len() as u64) as usize], rng.below(reads.len() as u64) as usize);
                let got = site.verdict(&reads[i], k, &given, &mut ws, &mut kept[i]);
                let want = develop::verdict(&site, &reads[i], k, &given, &mut ws0);
                assert_eq!(got, want, "case {case}: read {i}, state {k}");
                verdicts += 1;
                kinds[match want {
                    Verdict::Told => 0,
                    Verdict::Beaten(_) => 1,
                    Verdict::Silent => 2,
                }] += 1;
            }
            let found_at: Vec<(Row, &[usize])> = found.iter().map(|(r, b)| (r.clone(), &b[..])).collect();
            // a fixed number of telling reads past the allele's writers weighs X's and the other
            // alleles' reads too
            for rule in [FoundRule::Told(0), FoundRule::Told(1), FoundRule::Told(2), FoundRule::Told(4), FoundRule::Told(8)] {
                let (mut ours, mut theirs) = (site.clone(), site.clone());
                let pool = graph::pool_bytes();
                ours.drop_graph_spellings(&found_at, &reads, rule);
                assert_eq!(graph::pool_bytes(), pool, "case {case}, {rule:?}: the thread's pooled work space");
                develop::drop_graph_spellings(&mut theirs, &found_at, &reads, rule);
                let rows = |s: &Site| s.graphs.iter().map(|g| (g.class as u8, g.row)).collect::<Vec<_>>();
                assert_eq!((rows(&ours), ours.max_shift), (rows(&theirs), theirs.max_shift), "case {case}, {rule:?}");
                dropped += site.graphs.len() - ours.graphs.len();
            }
        }
        let [told, beaten, silent] = kinds;
        assert!(sites > 60 && verdicts > 8_000, "{sites} sites, {verdicts} verdicts");
        assert!(told > 400 && beaten > 4_000 && silent > 300 && dropped > 50, "told {told}, beaten {beaten}, silent {silent}, dropped {dropped}");
    }
}

/// Tests of a read's view against develop's build of it (the view keeping its vectors as they
/// are where every base is readable, the key built field by field): every field, every capacity
/// and the bytes held the same.
#[cfg(test)]
pub(crate) mod view_tests {
    use super::*;
    use crate::shared::bam_utils::oracle::{query_len, random_cigar, Lcg};

    /// develop's [`ReadView::new`].
    pub(crate) fn new_develop(seq: &[u8], quals: &[u8], ref_start: i64, cigar: &[Cigar], (first, after): (usize, usize), min_baseq: u8) -> Option<ReadView> {
        let mut refpos = Vec::with_capacity(seq.len());
        let mut aligned = Vec::with_capacity(seq.len());
        let (mut inserts, mut indels) = (Vec::new(), Vec::new());
        let mut r = ref_start;
        let side = |q: usize| q as isize - first as isize;
        for op in cigar {
            match *op {
                Cigar::Match(n) | Cigar::Equal(n) | Cigar::Diff(n) => {
                    for _ in 0..n {
                        refpos.push(r);
                        aligned.push(true);
                        r += 1;
                    }
                }
                Cigar::Ins(n) => {
                    let q = refpos.len();
                    if let Some(bases) = seq.get(q..q + n as usize) {
                        inserts.push((r, bases.to_ascii_uppercase()));
                    }
                    indels.push((side(q) - 1, side(q + n as usize)));
                    refpos.extend(std::iter::repeat_n((r - 1).max(ref_start), n as usize));
                    aligned.extend(std::iter::repeat_n(false, n as usize));
                }
                Cigar::SoftClip(n) => {
                    let n = n as i64;
                    if refpos.is_empty() {
                        refpos.extend((0..n).map(|t| r - (n - t)));
                    } else {
                        refpos.extend((0..n).map(|t| r + t));
                    }
                    aligned.extend(std::iter::repeat_n(false, n as usize));
                }
                Cigar::Del(n) => {
                    let q = refpos.len();
                    indels.push((side(q) - 1, side(q)));
                    r += n as i64
                }
                Cigar::RefSkip(n) => r += n as i64,
                Cigar::HardClip(_) | Cigar::Pad(_) => {}
            }
        }
        refpos.resize(seq.len(), r);
        aligned.resize(seq.len(), false);
        let after = after.min(seq.len()).min(quals.len());
        if first >= after {
            return None;
        }
        let masked = seq[first..after]
            .iter()
            .zip(&quals[first..after])
            .map(|(&b, &q)| {
                let b = b.to_ascii_uppercase();
                if q < min_baseq || !matches!(b, b'A' | b'C' | b'G' | b'T') {
                    WILD
                } else {
                    b
                }
            })
            .collect();
        Some(ReadView {
            seq: masked,
            quals: quals[first..after].to_vec(),
            refpos: refpos[first..after].to_vec(),
            ref_start,
            ref_end: r.max(ref_start + 1),
            inserts,
            indels,
            aligned: aligned[first..after].to_vec(),
            name: Vec::new(),
            tags: AlnTags::default(),
        })
    }

    /// develop's [`ReadView::placed_alone`].
    pub(crate) fn placed_alone_develop(v: &ReadView) -> ReadView {
        ReadView { quals: Vec::new(), tags: AlnTags::default(), name: Vec::new(), ..v.clone() }
    }

    /// `a` and `b` alike in every field, every capacity (each insertion's bases too) and the
    /// bytes they hold.
    pub(crate) fn assert_same(a: &ReadView, b: &ReadView, what: &str) {
        assert_eq!((&a.seq, a.seq.capacity()), (&b.seq, b.seq.capacity()), "{what}: bases");
        assert_eq!((&a.quals, a.quals.capacity()), (&b.quals, b.quals.capacity()), "{what}: qualities");
        assert_eq!((&a.refpos, a.refpos.capacity()), (&b.refpos, b.refpos.capacity()), "{what}: positions");
        assert_eq!((a.ref_start, a.ref_end), (b.ref_start, b.ref_end), "{what}: reference span");
        assert_eq!((&a.inserts, a.inserts.capacity()), (&b.inserts, b.inserts.capacity()), "{what}: insertions");
        let caps = |v: &ReadView| v.inserts.iter().map(|(_, s)| s.capacity()).collect::<Vec<_>>();
        assert_eq!(caps(a), caps(b), "{what}: insertions' bases");
        assert_eq!((&a.indels, a.indels.capacity()), (&b.indels, b.indels.capacity()), "{what}: indels");
        assert_eq!((&a.aligned, a.aligned.capacity()), (&b.aligned, b.aligned.capacity()), "{what}: aligned");
        assert_eq!((&a.name, a.name.capacity()), (&b.name, b.name.capacity()), "{what}: name");
        assert_eq!(a.tags, b.tags, "{what}: tags");
        assert_eq!(a.heap_bytes(), b.heap_bytes(), "{what}: bytes held");
    }

    #[test]
    fn a_reads_view_and_its_key_are_develops_in_every_field_and_capacity() {
        // Random CIGARs (every op), bases as long as the CIGAR's query or longer or shorter,
        // qualities as many as the bases or fewer, the readable range whole or part (an exon
        // edge's cut) or past the bases, lower and mixed-case bases and N: the view and its key
        // (named and tagged first) are develop's, field by field and capacity by capacity.
        let mut rng = Lcg::new(0x335a_5a6a);
        // kept as built (every base readable, a CIGAR no longer than the bases), copied whole
        // (a CIGAR longer than the bases), part, none
        let mut seen = [0usize; 4];
        for case in 0..30_000 {
            let cigar = random_cigar(&mut rng);
            let q = query_len(&cigar);
            let len = match rng.below(4) {
                0 => q + 1 + rng.below(30) as usize,
                1 => q.saturating_sub(1 + rng.below(30) as usize),
                _ => q,
            };
            let seq: Vec<u8> = (0..len).map(|_| b"ACGTNacgtn"[rng.below(10) as usize]).collect();
            let nq = if rng.chance(1, 5) { len.saturating_sub(1 + rng.below(20) as usize) } else { len };
            let quals: Vec<u8> = (0..nq).map(|_| rng.below(42) as u8).collect();
            let first = if rng.chance(1, 3) { rng.below(len as u64 + 1) as usize } else { 0 };
            let after = if rng.chance(1, 3) { first + rng.below((len - first) as u64 + 5) as usize } else { len };
            let (pos, min_bq) = (rng.below(5_000) as i64, rng.below(35) as u8);
            let what = format!("case {case}");
            match (ReadView::new(&seq, &quals, pos, &cigar, (first, after), min_bq), new_develop(&seq, &quals, pos, &cigar, (first, after), min_bq)) {
                (None, None) => seen[3] += 1,
                (Some(a), Some(b)) => {
                    assert_same(&a, &b, &what);
                    let whole = first == 0 && after.min(len).min(nq) == len;
                    seen[if !whole { 2 } else if q <= len { 0 } else { 1 }] += 1;
                    let tags = AlnTags { mapq: rng.below(61) as u8, best: Some(rng.below(150) as i64), elsewhere: rng.chance(1, 2).then(|| rng.below(150) as i64), nm: Some(rng.below(9) as i64) };
                    let (a, b) = (a.named(b"read/1").tagged(tags), b.named(b"read/1").tagged(tags));
                    assert_same(&a, &b, &format!("{what}, named and tagged"));
                    assert_same(&a.placed_alone(), &placed_alone_develop(&b), &format!("{what}, its key"));
                }
                (a, b) => panic!("{what}: a view {} against develop's {}", a.is_some(), b.is_some()),
            }
        }
        let [kept, copied, part, none] = seen;
        assert!(kept > 5_000 && copied > 1_000 && part > 3_000 && none > 500, "kept {kept}, copied whole {copied}, part {part}, none {none}");
    }
}
