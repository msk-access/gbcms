//! The judge's scorer: per state of X's site, one dynamic programme of the read over a
//! small local sequence graph, in place of enumerating the contexts of the other rows and
//! scoring the read against each haplotype.
//!
//! - **The graph** is segments joined by edges: reference segments, and a segment per
//!   allele a row spells, its edges leaving the reference before the row's REF span and
//!   rejoining it after (a bubble the read may take or skip). A masked base is a wildcard
//!   in the reference segment. A path through the graph spells one haplotype of the window,
//!   so the best path is the best of every combination of the rows at once. Segments and
//!   edges are the whole model: a splice (RNA) or a breakend junction (an SV) is one more
//!   edge, joining two reference segments that are not adjacent.
//! - **The programme** is the linear scorer's (`score::run`) over a DAG: the read consumed
//!   whole, the graph's ends free, affine gaps, a read base left over at either end
//!   costing as the error model says; costs come from one [`ErrorModel`] so a long-read
//!   model can stand in for [`ShortReads`].
//! - **The band:** each graph base holds a reference coordinate (an allele's bases spread
//!   over the REF span they replace); read base i meets the graph bases whose coordinate
//!   lies within the band's half-width of its own aligned position. As in the linear
//!   scorer, the band's result stands only where its best path stays off the band's edge,
//!   scores above what leaving the band costs and (short of exact) no copy of the read's
//!   bases lies on the graph off the band; else a wider band, then every base in the
//!   read's reach.

use std::collections::BTreeMap;

use super::score::{self, BAND_SLACK, COPY_K, GAP_EXTEND, GAP_OPEN, WILD};

mod cert;
mod columns;
mod gaps;
mod scan;

pub(crate) use scan::{free_scan, scan_bytes, v_derive, v_scan};

/// The costs a read is scored with: what a read base costs against a graph base, what a
/// read base left over at an end of the alignment costs, and a gap's opening and
/// extension. One interface for every read technology's error model.
pub(crate) trait ErrorModel {
    fn substitution(&self, read_base: u8, graph_base: u8) -> i32;
    fn overhang(&self, read_base: u8) -> i32;
    /// A gap's first base: opening plus one extension.
    fn gap_open(&self) -> i32;
    fn gap_extend(&self) -> i32;
    /// Where a read base costs nothing against its own base or a masked one ([`WILD`]) on
    /// either side and one cost against any other: that cost (so a column's substitutions
    /// are compared bases alone). None where costs depend on the bases otherwise.
    fn uniform_mismatch(&self) -> Option<i32> {
        None
    }
    /// Whether the certificate ([`cert`]) can stand in for the programme under these costs: a
    /// mismatch and a base left over 4 (nothing where masked), a gap of k bases 6 + k.
    fn certifies(&self) -> bool {
        false
    }
}

/// Short reads: a confident mismatch 4, a gap of k bases 6 + k, a masked base (below
/// `--min-baseq`, or N) nothing; a base left over at an end as a mismatch.
#[derive(Debug, Clone, Copy, Default)]
pub(crate) struct ShortReads;

impl ErrorModel for ShortReads {
    #[inline]
    fn substitution(&self, read_base: u8, graph_base: u8) -> i32 {
        score::substitution_cost(read_base, graph_base)
    }
    #[inline]
    fn overhang(&self, read_base: u8) -> i32 {
        score::overhang_cost(read_base)
    }
    #[inline]
    fn gap_open(&self) -> i32 {
        GAP_OPEN + GAP_EXTEND
    }
    #[inline]
    fn gap_extend(&self) -> i32 {
        GAP_EXTEND
    }
    #[inline]
    fn uniform_mismatch(&self) -> Option<i32> {
        Some(score::MISMATCH)
    }
    #[inline]
    fn certifies(&self) -> bool {
        true
    }
}

/// Unreachable.
const NEG: i32 = i32::MIN / 4;

/// The empty cell of the programme's arrays ([`run_from`]): each cell holds 2 × its value + its
/// edge flag, so the empty cell reads back as [`NEG`].
const NEG2: i32 = 2 * NEG;

/// A cell's value: the cell without its edge flag ([`run_from`]).
#[inline(always)]
fn value(cell: i32) -> i32 {
    cell >> 1
}

/// One segment of the graph: the reference's bases over a span, or the allele a row
/// spells in place of the REF bases over its span.
#[derive(Debug, Clone)]
pub(crate) struct Segment {
    /// The row (an index into the site's rows) whose allele it spells; None for the
    /// reference.
    pub(crate) row: Option<usize>,
    /// The reference span it stands for, window coordinates `[s, e)`.
    pub(crate) span: (i64, i64),
    /// Its bases, indices into the graph's bases `[first, after)`.
    first: u32,
    after: u32,
    /// The copy of the graph's masks zone it lies in ([`Graph::copy_set`]); 0 outside one.
    pub(crate) copy: u32,
}

/// A segment before it is laid out: its row, its reference span and its bases.
type Pending = (Option<usize>, (i64, i64), Vec<u8>);

/// Segments and the edges between them, before the bases are laid out.
#[derive(Debug, Default)]
pub(crate) struct GraphBuilder {
    segments: Vec<Pending>,
    /// Per segment, its copy ([`Segment::copy`]).
    copies: Vec<u32>,
    /// The rows each copy's path takes, by copy (copy 0: none).
    copy_sets: Vec<Vec<usize>>,
    edges: Vec<(usize, usize)>,
}

impl GraphBuilder {
    /// A segment: the bases spelled over the reference span `span` (window coordinates),
    /// for `row` (None: the reference). Its id.
    #[cfg(test)]
    pub(crate) fn segment(&mut self, row: Option<usize>, span: (i64, i64), bases: Vec<u8>) -> usize {
        self.segment_in(row, span, bases, 0)
    }

    /// [`GraphBuilder::segment`] in the copy `copy` of a zone ([`GraphBuilder::copy`]).
    pub(crate) fn segment_in(&mut self, row: Option<usize>, span: (i64, i64), bases: Vec<u8>, copy: u32) -> usize {
        self.segments.push((row, span, bases));
        self.copies.push(copy);
        self.segments.len() - 1
    }

    /// The copy of a zone laid out for the path that takes `rows` (sorted; none: the copy
    /// of no change): a segment in it says which, so a path's haplotype can be built as the
    /// copy it ran through. Copy 0 is no zone's.
    pub(crate) fn copy(&mut self, rows: Vec<usize>) -> u32 {
        if self.copy_sets.is_empty() {
            self.copy_sets.push(Vec::new());
        }
        // copy 0 stays the segments outside a zone: a zone's copy of no change has its own
        match self.copy_sets.iter().skip(1).position(|c| *c == rows) {
            Some(i) => i as u32 + 1,
            None => {
                self.copy_sets.push(rows);
                (self.copy_sets.len() - 1) as u32
            }
        }
    }

    /// An edge from the end of segment `from` to the start of `to`. Edges run forward: `to`
    /// starts where `from` ends or later (a splice or a deletion junction jumps ahead).
    pub(crate) fn edge(&mut self, from: usize, to: usize) {
        self.edges.push((from, to));
    }

    /// The graph: segments in order of their spans (a topological order, as every edge
    /// runs forward), their bases laid out, each base's predecessors (the reference's
    /// first, so a traceback prefers it on a tie).
    pub(crate) fn finish(self) -> Graph {
        let mut order: Vec<usize> = (0..self.segments.len()).filter(|&s| !self.segments[s].2.is_empty()).collect();
        // an empty segment (an allele of no bases) joins its neighbours directly
        let empty: Vec<bool> = self.segments.iter().map(|s| s.2.is_empty()).collect();
        order.sort_by_key(|&s| (self.segments[s].1 .0, self.segments[s].1 .1, self.segments[s].0.is_some(), s));
        let mut at = vec![u32::MAX; self.segments.len()];
        let mut segments = Vec::with_capacity(order.len());
        let (mut bases, mut coord, mut seg_of) = (Vec::new(), Vec::new(), Vec::new());
        for (k, &s) in order.iter().enumerate() {
            let (row, span, b) = &self.segments[s];
            at[s] = k as u32;
            let first = bases.len() as u32;
            let width = span.1 - span.0;
            for (j, &x) in b.iter().enumerate() {
                bases.push(x);
                // the allele's bases spread over the REF span they replace
                coord.push(span.0 + (j as i64 * width) / b.len() as i64);
                seg_of.push(k as u32);
            }
            segments.push(Segment { row: *row, span: *span, first, after: bases.len() as u32, copy: self.copies[s] });
        }
        // Per segment, its predecessors (empty ones resolved through), the reference first.
        let mut into: Vec<Vec<usize>> = vec![Vec::new(); self.segments.len()];
        for &(a, b) in &self.edges {
            debug_assert!(self.segments[b].1 .0 >= self.segments[a].1 .1 || empty[a] || empty[b], "edges run forward");
            into[b].push(a);
        }
        fn ends(s: usize, into: &[Vec<usize>], empty: &[bool], out: &mut Vec<usize>, depth: usize) {
            if !empty[s] {
                out.push(s);
            } else if depth < 64 {
                for &p in &into[s] {
                    ends(p, into, empty, out, depth + 1);
                }
            }
        }
        let n = bases.len();
        let mut pred_off = Vec::with_capacity(n + 1);
        let mut preds: Vec<u32> = Vec::new();
        pred_off.push(0u32);
        for &s in &order {
            let k = at[s] as usize;
            let seg = &segments[k];
            let mut from: Vec<usize> = Vec::new();
            for &p in &into[s] {
                ends(p, &into, &empty, &mut from, 0);
            }
            from.sort_by_key(|&p| (segments[at[p] as usize].row.is_some(), at[p]));
            from.dedup();
            for j in seg.first..seg.after {
                if j == seg.first {
                    preds.extend(from.iter().map(|&p| segments[at[p] as usize].after - 1));
                } else {
                    preds.push(j - 1);
                }
                pred_off.push(preds.len() as u32);
            }
        }
        // successors, for the band's edge
        let mut succ_count = vec![0u32; n + 1];
        for &p in &preds {
            succ_count[p as usize + 1] += 1;
        }
        for v in 0..n {
            succ_count[v + 1] += succ_count[v];
        }
        let mut succs = vec![0u32; preds.len()];
        let mut fill = succ_count.clone();
        for v in 0..n {
            for &p in &preds[pred_off[v] as usize..pred_off[v + 1] as usize] {
                succs[fill[p as usize] as usize] = v as u32;
                fill[p as usize] += 1;
            }
        }
        // each row's length change once, for the band's half-width
        let (mut shifts, mut grows): (Vec<(i64, i64, i64)>, Vec<bool>) = (Vec::new(), Vec::new());
        let mut seen = std::collections::BTreeSet::new();
        for seg in &segments {
            if let Some(r) = seg.row {
                if seen.insert(r) {
                    let d = (seg.after - seg.first) as i64 - (seg.span.1 - seg.span.0);
                    if d != 0 {
                        shifts.push((seg.span.0, seg.span.1, d.abs()));
                        grows.push(d > 0);
                    }
                }
            }
        }
        let mut end_max = Vec::with_capacity(segments.len());
        for seg in &segments {
            let last: i64 = end_max.last().copied().unwrap_or(i64::MIN);
            end_max.push(last.max(seg.span.1));
        }
        // every predecessor laid out before its base (edges run forward)
        let topological = (0..n).all(|v| preds[pred_off[v] as usize..pred_off[v + 1] as usize].iter().all(|&u| (u as usize) < v));
        let mut copy_sets = self.copy_sets;
        if copy_sets.is_empty() {
            copy_sets.push(Vec::new());
        }
        let gaps = gaps::Gaps::of(&segments, &bases, &coord, &shifts, &grows);
        let mut g = Graph { segments, bases, coord, seg_of, pred_off, preds, succ_off: succ_count, succs, shifts, grows, end_max, topological, copy_sets, gaps, place: Vec::new(), places: 0 };
        if g.has_copies() && g.topological {
            (g.place, g.places) = columns::places(&g);
        }
        g
    }
}

/// A local sequence graph laid out for the programme: its bases in a topological order.
#[derive(Debug, Clone, Default)]
pub(crate) struct Graph {
    pub(crate) segments: Vec<Segment>,
    pub(crate) bases: Vec<u8>,
    /// Per base, the reference coordinate it stands at (window coordinates).
    pub(crate) coord: Vec<i64>,
    seg_of: Vec<u32>,
    pred_off: Vec<u32>,
    preds: Vec<u32>,
    succ_off: Vec<u32>,
    succs: Vec<u32>,
    /// Per row the graph holds (once), its REF span and the bases it changes the length by; in a
    /// graph laid with some of a site's rows, those of all of them ([`Graph::reaching_as`]).
    shifts: Vec<(i64, i64, i64)>,
    /// Per entry of `shifts`, whether the row lengthens the haplotype (an insertion).
    grows: Vec<bool>,
    /// Per segment (in order), the furthest end of it and those before it.
    end_max: Vec<i64>,
    /// Whether every base's predecessors lie before it: [`run`] fills a column from the
    /// columns before it, so a graph that is not (none the builder makes) is scored by
    /// [`run_reference`].
    topological: bool,
    /// The rows the path of each copy of a zone takes ([`GraphBuilder::copy`]); copy 0, none.
    copy_sets: Vec<Vec<usize>>,
    /// The places inside its span that hold no base, for the gate before the narrow band's
    /// certificate ([`gated`]).
    gaps: gaps::Gaps,
    /// Per base, its place, and their number: bases of different copies of a zone share one where
    /// their columns can be equal ([`columns::places`]). Empty where the graph holds no copies, or
    /// is not laid out in order.
    place: Vec<u32>,
    places: usize,
}

impl Graph {
    pub(crate) fn len(&self) -> usize {
        self.bases.len()
    }

    /// The graph with the length changes of `other` in place of its own, so that a read has the same
    /// reach and the same bands ([`bands`]) on both: laid with some of `other`'s rows, it holds some
    /// of `other`'s paths, and with no band each scores the same on both.
    pub(crate) fn reaching_as(mut self, other: &Graph) -> Graph {
        self.shifts.clone_from(&other.shifts);
        self.grows.clone_from(&other.grows);
        self
    }

    /// The bytes it holds on the heap (its arrays' capacities), for the budget of the graphs a
    /// site keeps.
    pub(crate) fn heap_bytes(&self) -> usize {
        let u32s = self.seg_of.capacity() + self.pred_off.capacity() + self.preds.capacity() + self.succ_off.capacity() + self.succs.capacity();
        self.segments.capacity() * std::mem::size_of::<Segment>()
            + self.bases.capacity()
            + (self.coord.capacity() + self.end_max.capacity()) * 8
            + u32s * 4
            + self.shifts.capacity() * std::mem::size_of::<(i64, i64, i64)>()
            + self.grows.capacity()
            + self.copy_sets.capacity() * std::mem::size_of::<Vec<usize>>()
            + self.copy_sets.iter().map(|c| c.capacity() * 8).sum::<usize>()
            + self.gaps.heap_bytes()
            + self.place.capacity() * 4
    }

    #[inline]
    pub(crate) fn preds(&self, v: usize) -> &[u32] {
        &self.preds[self.pred_off[v] as usize..self.pred_off[v + 1] as usize]
    }

    #[inline]
    fn succs(&self, v: usize) -> &[u32] {
        &self.succs[self.succ_off[v] as usize..self.succ_off[v + 1] as usize]
    }

    /// The segment base `v` lies in.
    pub(crate) fn segment_of(&self, v: usize) -> &Segment {
        &self.segments[self.seg_of[v] as usize]
    }

    /// Base `v`'s place in its segment (0 for its first base).
    pub(crate) fn offset_in_segment(&self, v: usize) -> usize {
        v - self.segment_of(v).first as usize
    }

    /// The bases `[v0, v1)` of the segments meeting the reference span `trim`.
    fn range(&self, trim: (i64, i64)) -> (usize, usize) {
        let k0 = self.end_max.partition_point(|&e| e <= trim.0);
        let k1 = self.segments.partition_point(|s| s.span.0 < trim.1);
        if k0 >= k1 {
            return (0, 0);
        }
        (self.segments[k0].first as usize, self.segments[k1 - 1].after as usize)
    }

    /// Whether base `v` lies in the read's reach `trim`: a reference base by its
    /// coordinate, an allele's with its whole segment where it meets the reach.
    #[inline]
    fn in_reach(&self, v: usize, trim: (i64, i64)) -> bool {
        let seg = self.segment_of(v);
        if seg.row.is_some() {
            seg.span.0 < trim.1 && seg.span.1 > trim.0
        } else {
            trim.0 <= self.coord[v] && self.coord[v] < trim.1
        }
    }

    /// Where `other`'s bases first differ from this graph's (its length where none does),
    /// where the two are laid out alike: the same segments (spans, bases' places, whether
    /// each spells a row, the copy of a zone it lies in), coordinates, edges, length changes
    /// and copies (the changes each is laid for), so a programme over them differs only from
    /// that base on, and a band that bars a read from some copies bars the same bases of both. None where they are not laid out alike (as REF's
    /// graph, not cut at X's span, and X's).
    pub(crate) fn layout_until(&self, other: &Graph) -> Option<usize> {
        let segments = self.segments.len() == other.segments.len()
            && self.segments.iter().zip(&other.segments).all(|(a, b)| {
                (a.span, a.first, a.after, a.row.is_some(), a.copy) == (b.span, b.first, b.after, b.row.is_some(), b.copy)
            });
        let alike = segments
            && self.topological
            && other.topological
            && self.coord == other.coord
            && self.seg_of == other.seg_of
            && self.pred_off == other.pred_off
            && self.preds == other.preds
            && self.succ_off == other.succ_off
            && self.succs == other.succs
            && self.shifts == other.shifts
            && self.grows == other.grows
            && self.end_max == other.end_max
            && self.copy_sets == other.copy_sets;
        alike.then(|| self.bases.iter().zip(&other.bases).position(|(a, b)| a != b).unwrap_or(self.bases.len()))
    }

    /// Whether `other` is in this graph's frame: both laid out in order, with the same length,
    /// coordinates, edges (each base's predecessors and successors, in order), copy of a zone
    /// per base and copies. Their segments may be cut otherwise (REF's graph, not cut at X's
    /// span, and a substitution's states), so a read's band over the two is equal only where
    /// [`Kin::bands_alike`] says so.
    fn frame_alike(&self, other: &Graph) -> bool {
        self.topological
            && other.topological
            && self.len() == other.len()
            && self.coord == other.coord
            && self.pred_off == other.pred_off
            && self.preds == other.preds
            && self.succ_off == other.succ_off
            && self.succs == other.succs
            && self.copy_sets == other.copy_sets
            && (0..self.len()).all(|v| self.segment_of(v).copy == other.segment_of(v).copy)
    }

    /// The reference stretch `[lo, hi)` base `v` stands for when [`Graph::in_reach`] asks
    /// whether it meets a read's reach (`lo < trim.1 && hi > trim.0`): its coordinate's for a
    /// reference base, its segment's span for an allele's.
    fn reach_rule(&self, v: usize) -> (i64, i64) {
        let seg = self.segment_of(v);
        if seg.row.is_some() {
            seg.span
        } else {
            (self.coord[v], self.coord[v] + 1)
        }
    }

    /// The rows the path through copy `copy` of a zone takes ([`Segment::copy`]).
    pub(crate) fn copy_set(&self, copy: u32) -> &[usize] {
        self.copy_sets.get(copy as usize).map_or(&[][..], |c| &c[..])
    }

    /// Whether a read that carries the changes `taken` (and may lie on any of `free`, which it
    /// spans without carrying) is scored on copy `c` of a zone: the copy is laid for all of
    /// `taken` that this graph can carry (a change conflicting with the state's row is in none
    /// of its copies) and for no change outside `taken` and `free`. Copy 0 (outside a zone)
    /// always.
    pub(crate) fn allows(&self, c: u32, taken: &[usize], free: &[usize]) -> bool {
        let Some(set) = self.copy_sets.get(c as usize).filter(|_| c != 0) else { return true };
        let carries = |r: &usize| self.copy_sets.iter().any(|s| s.contains(r));
        set.iter().all(|r| taken.contains(r) || free.contains(r)) && taken.iter().filter(|r| carries(r)).all(|r| set.contains(r))
    }

    /// Per copy of a zone, whether a read is barred from it ([`Graph::allows`]). Empty where
    /// the graph holds no copy, or none is allowed (nothing is barred, so no path is cut).
    pub(crate) fn barring(&self, taken: &[usize], free: &[usize]) -> Vec<bool> {
        let allowed: Vec<bool> = (0..self.copy_sets.len() as u32).map(|c| self.allows(c, taken, free)).collect();
        if allowed.iter().skip(1).any(|&a| a) {
            allowed.into_iter().map(|a| !a).collect()
        } else {
            Vec::new()
        }
    }

    /// The stretch of the window the bases `visited` span: the least reference coordinate they
    /// stand at to the greatest. A base of an allele longer than the span it replaces (an
    /// insertion's inserted bases) stands one coordinate further on for each base past the
    /// first, up to the end of the span: a path that reads inserted bases has passed the
    /// anchor, where the bases themselves all stand at the anchor's coordinate.
    pub(crate) fn reach_of(&self, visited: &[u32]) -> (i64, i64) {
        visited.iter().fold((i64::MAX, i64::MIN), |(lo, hi), &v| {
            let v = v as usize;
            let seg = self.segment_of(v);
            let (width, len) = (seg.span.1 - seg.span.0, (seg.after - seg.first) as i64);
            let at = if seg.row.is_some() && len > width { seg.span.0 + (self.offset_in_segment(v) as i64).min(width) } else { self.coord[v] };
            (lo.min(self.coord[v]), hi.max(at))
        })
    }

    /// Whether the graph holds copies of a zone ([`Segment::copy`]).
    pub(crate) fn has_copies(&self) -> bool {
        self.copy_sets.len() > 1
    }

    /// Whether a run over it fills and keeps each different column once ([`columns`]): it holds
    /// copies of a zone and is laid out in order. Two graphs laid out alike or of one frame hold
    /// the same copies, so both do or neither.
    #[inline]
    fn shares_columns(&self) -> bool {
        !self.place.is_empty()
    }

    /// The length changes of the rows within `by` of the reference span `[lo, hi]`.
    pub(crate) fn shifts_near(&self, lo: i64, hi: i64, by: i64) -> i64 {
        self.shifts.iter().filter(|&&(s, e, _)| s < hi + by && e > lo - by).map(|s| s.2).sum()
    }
}

/// A state's graph against the first earlier state of its frame ([`Graph::frame_alike`]), its
/// root. Where a read's band over the two is equal ([`Kin::bands_alike`]), the state takes the
/// root's band and the root's columns before the first base where their bases differ, and its
/// check for copies off the band starts from an earlier check of the frame ([`decided_states`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct Kin {
    /// The root's index among the site's states.
    pub(crate) root: usize,
    /// The first and last base whose base differs from the root's; None where none does.
    bases: Option<(usize, usize)>,
    /// The first and last base whose reach rule differs from the root's
    /// ([`Graph::reach_rule`]); None where none does.
    reach: Option<(usize, usize)>,
}

impl Kin {
    /// `g` against the graph `root_graph` of the state at `root`: None where the two are not in
    /// one frame.
    pub(crate) fn of(root: usize, root_graph: &Graph, g: &Graph) -> Option<Kin> {
        if !root_graph.frame_alike(g) {
            return None;
        }
        let hull = |differs: &dyn Fn(usize) -> bool| Some(((0..g.len()).find(|&v| differs(v))?, (0..g.len()).rev().find(|&v| differs(v))?));
        Some(Kin { root, bases: hull(&|v| g.bases[v] != root_graph.bases[v]), reach: hull(&|v| g.reach_rule(v) != root_graph.reach_rule(v)) })
    }

    /// The first base where the state's bases differ from the root's (`len` where none does).
    fn first(&self, len: usize) -> usize {
        self.bases.map_or(len, |(p, _)| p)
    }

    /// Whether a read's band over `g` (planned `plan`, [`bands`]) is its band over the root's
    /// graph `rg` (planned `root_plan`), array for array: the same planned reach and
    /// half-widths, the same bases in range, and each base whose reach rule differs in the
    /// reach of both or of neither. The rest of the band is fixed by the frame.
    fn bands_alike(&self, g: &Graph, rg: &Graph, plan: &Planned, root_plan: &Planned) -> bool {
        let trim = plan.0;
        plan == root_plan && g.range(trim) == rg.range(trim) && self.reach.is_none_or(|(a, b)| (a..=b).all(|v| g.in_reach(v, trim) == rg.in_reach(v, trim)))
    }
}

/// The smallest stretch of bases holding both stretches (None for none).
fn hull(a: Option<(usize, usize)>, b: Option<(usize, usize)>) -> Option<(usize, usize)> {
    match (a, b) {
        (Some((a0, a1)), Some((b0, b1))) => Some((a0.min(b0), a1.max(b1))),
        (a, None) => a,
        (None, b) => b,
    }
}

/// A state's links to the earlier states of its site, for a read's programmes
/// ([`decided_states`]).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub(crate) struct Share {
    /// An earlier state whose graph is laid out alike ([`Graph::layout_until`]) and the first
    /// base where their bases differ.
    pub(crate) layout: Option<(usize, usize)>,
    /// The first earlier state of its frame ([`Kin`]).
    pub(crate) kin: Option<Kin>,
}

/// Per state graph of a site (in order), its links ([`Share`]). The layout link: the first
/// earlier state whose graph is laid out as this one's, among the states that have no layout
/// link. The frame link: the first earlier state whose graph is in this one's frame, among the
/// states that have no frame link (each frame's first state, its root).
pub(crate) fn links(graphs: &[&Graph]) -> Vec<Share> {
    let mut shares: Vec<Share> = Vec::with_capacity(graphs.len());
    for k in 0..graphs.len() {
        let layout = (0..k).filter(|&s| shares[s].layout.is_none()).find_map(|s| graphs[s].layout_until(graphs[k]).map(|p| (s, p)));
        let kin = (0..k).filter(|&s| shares[s].kin.is_none()).find_map(|s| Kin::of(s, graphs[s], graphs[k]));
        shares.push(Share { layout, kin });
    }
    shares
}

/// A read's reach in a graph and the half-widths of its two bands ([`bands`]).
type Planned = ((i64, i64), [i64; 2]);

/// Per graph base in the read's reach, the programme's rows (read bases consumed,
/// `1..=n`) it holds: `[lo, hi]`, empty where `lo > hi`; and where each base's cells start
/// in the arrays. Bases `[v0, v1)` cover the reach; a base outside holds no row.
#[derive(Debug, Clone)]
pub(crate) struct GraphBand {
    v0: usize,
    v1: usize,
    lo: Vec<u32>,
    hi: Vec<u32>,
    off: Vec<u32>,
    cells: usize,
    trim: (i64, i64),
    /// Per copy of a zone ([`Graph::barring`]), whether the read is barred from it: its bases
    /// hold no row and are no neighbour. Empty where none is.
    barred: Vec<bool>,
}

impl GraphBand {
    /// The bytes it holds (its arrays' capacities and itself), for the work space's count.
    fn heap_bytes(&self) -> usize {
        (self.lo.capacity() + self.hi.capacity() + self.off.capacity()) * 4 + self.barred.capacity() + std::mem::size_of::<GraphBand>()
    }

    /// The band `half` coordinates each side of each read base's aligned position (`rp`,
    /// window coordinates, non-decreasing), over the bases in the read's reach `trim`;
    /// None for every row of every base in reach (the full programme).
    #[cfg(test)]
    pub(crate) fn new(g: &Graph, rp: &[i64], half: Option<i64>, trim: (i64, i64)) -> GraphBand {
        Self::new_barring(g, rp, half, trim, Vec::new())
    }

    /// [`GraphBand::new`] for `read`: its band, with the copies of a zone it is barred from
    /// ([`GraphRead::lies_in`]) left out.
    pub(crate) fn reading(g: &Graph, read: &GraphRead, half: Option<i64>, trim: (i64, i64)) -> GraphBand {
        let barred = read.lies_in.as_ref().map_or_else(Vec::new, |(taken, free)| g.barring(taken, free));
        Self::new_barring(g, &read.rp, half, trim, barred)
    }

    fn new_barring(g: &Graph, rp: &[i64], half: Option<i64>, trim: (i64, i64), barred: Vec<bool>) -> GraphBand {
        let n = rp.len() as u32;
        let (v0, v1) = g.range(trim);
        let len = v1 - v0;
        let (mut lo, mut hi, mut off) = (Vec::with_capacity(len), Vec::with_capacity(len), Vec::with_capacity(len + 1));
        let mut cells = 0usize;
        // The rows a base holds are the read bases whose positions lie within `half` of its
        // coordinate: two partition points of `rp`. A segment's coordinates do not fall, so
        // within one the points only move on (found by search at its first base).
        let (mut seg, mut p_lo, mut p_hi) = (u32::MAX, 0usize, 0usize);
        for v in v0..v1 {
            let c = g.coord[v];
            let (a, b) = if !g.in_reach(v, trim) || n == 0 || (!barred.is_empty() && barred[g.segment_of(v).copy as usize]) {
                (1, 0)
            } else if let Some(h) = half {
                if g.seg_of[v] != seg {
                    seg = g.seg_of[v];
                    p_lo = rp.partition_point(|&p| p < c - h);
                    p_hi = rp.partition_point(|&p| p <= c + h);
                } else {
                    while p_lo < rp.len() && rp[p_lo] < c - h {
                        p_lo += 1;
                    }
                    while p_hi < rp.len() && rp[p_hi] <= c + h {
                        p_hi += 1;
                    }
                }
                (1 + p_lo as u32, p_hi as u32)
            } else {
                (1, n)
            };
            off.push(cells as u32);
            if a <= b {
                cells += (b - a + 1) as usize;
            }
            lo.push(a);
            hi.push(b);
        }
        off.push(cells as u32);
        GraphBand { v0, v1, lo, hi, off, cells, trim, barred }
    }

    /// [`GraphBand::new`] as first written, two searches per base (for tests).
    #[cfg(test)]
    fn new_reference(g: &Graph, rp: &[i64], half: Option<i64>, trim: (i64, i64)) -> GraphBand {
        let n = rp.len() as u32;
        let (v0, v1) = g.range(trim);
        let (mut lo, mut hi, mut off) = (Vec::new(), Vec::new(), Vec::new());
        let mut cells = 0usize;
        for v in v0..v1 {
            let c = g.coord[v];
            let (a, b) = if !g.in_reach(v, trim) || n == 0 {
                (1, 0)
            } else if let Some(h) = half {
                (1 + rp.partition_point(|&p| p < c - h) as u32, rp.partition_point(|&p| p <= c + h) as u32)
            } else {
                (1, n)
            };
            off.push(cells as u32);
            if a <= b {
                cells += (b - a + 1) as usize;
            }
            lo.push(a);
            hi.push(b);
        }
        off.push(cells as u32);
        GraphBand { v0, v1, lo, hi, off, cells, trim, barred: Vec::new() }
    }

    #[inline]
    fn holds(&self, v: usize, i: u32) -> bool {
        v >= self.v0 && v < self.v1 && self.lo[v - self.v0] <= i && i <= self.hi[v - self.v0]
    }

    #[inline]
    fn cell(&self, v: usize, i: u32) -> Option<usize> {
        self.holds(v, i).then(|| (self.off[v - self.v0] + i - self.lo[v - self.v0]) as usize)
    }

    /// Whether base `v` is in the read's reach at all: a base out of reach is no neighbour.
    #[inline]
    fn reached(&self, g: &Graph, v: usize) -> bool {
        v >= self.v0 && v < self.v1 && g.in_reach(v, self.trim) && (self.barred.is_empty() || !self.barred[g.segment_of(v).copy as usize])
    }
}

/// The best alignment of a read in a graph: its score, where it ends (row, base), and
/// whether its path (or one as good) touched the band's edge.
#[derive(Debug, Clone, Copy)]
pub(crate) struct GraphRun {
    pub(crate) score: i32,
    end: Option<(u32, u32)>,
    clipped: bool,
}

/// Traceback bits per cell: 0-1 where the cell's best path came from (0 the diagonal, 1 a
/// deletion, 2 an insertion), 2 a deletion extended, 3 an insertion extended, 4 the
/// diagonal started there (the read bases before it left over).
const FROM_E: u8 = 1;
const FROM_F: u8 = 2;
const E_EXT: u8 = 4;
const F_EXT: u8 = 8;
const D_START: u8 = 16;

thread_local! {
    /// The thread's workspaces, one per state ([`with_workspaces`]); each grows to the largest
    /// band a read has needed of it, never to the full programme ahead of need.
    static POOL: std::cell::RefCell<Vec<Workspace>> = const { std::cell::RefCell::new(Vec::new()) };
}

/// The bytes this thread's pooled workspaces hold (their capacities, and the bands they keep
/// for the paths, a band states laid out alike share counted once), for the row caches' budget.
pub(crate) fn pool_bytes() -> usize {
    POOL.with(|p| {
        let pool = p.borrow();
        let mut seen: Vec<*const GraphBand> = Vec::new();
        let mut bands = 0;
        for (b, _) in pool.iter().filter_map(|ws| ws.last.as_ref()) {
            if !seen.contains(&std::rc::Rc::as_ptr(b)) {
                seen.push(std::rc::Rc::as_ptr(b));
                bands += b.heap_bytes();
            }
        }
        pool.iter().map(Workspace::heap_bytes).sum::<usize>() + bands
    })
}

thread_local! {
    /// The graph bases a walk back visits ([`traceback`], [`traceback_in`]): scratch, cleared
    /// for each walk and kept for the next; not a workspace's, so no byte count reads it.
    static VISITED: std::cell::RefCell<Vec<u32>> = const { std::cell::RefCell::new(Vec::new()) };
}

/// Frees this thread's pooled workspaces (they grow again as reads need them).
pub(crate) fn free_pool() {
    POOL.with(|p| p.borrow_mut().clear());
}

#[cfg(test)]
thread_local! {
    /// Tests only: where not 0, the state of a generator whose garbage [`poison`] and
    /// `score`'s kept values take at the start of each programme; and the values it wrote.
    pub(crate) static POISON: std::cell::Cell<(u64, usize)> = const { std::cell::Cell::new((0, 0)) };
}

/// Tests only: the next garbage word, where [`POISON`] is set.
#[cfg(test)]
pub(crate) fn garbage() -> Option<u64> {
    POISON.with(|p| {
        let (x, n) = p.get();
        (x != 0).then(|| {
            let x = x.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1_442_695_040_888_963_407);
            p.set((x, n + 1));
            x >> 33
        })
    })
}

/// Tests only: `ws`'s reused arrays filled with garbage (their lengths kept), where
/// [`POISON`] is set: the values, the read's leftover costs, the predecessor columns, the
/// traceback bits, the best ends, the snapshot, the edge search's stack and columns, and
/// marks of earlier edge searches (a mark of the next search is never garbage). A cell read
/// before the programme writes it shows as another score, path or call.
#[cfg(test)]
fn poison(ws: &mut Workspace) {
    if garbage().is_none() {
        return;
    }
    let g = || garbage().unwrap_or(0);
    for v in [&mut ws.a, &mut ws.e, &mut ws.f, &mut ws.lead, &mut ws.col.diag, &mut ws.col.en] {
        v.iter_mut().for_each(|c| *c = (g() % 2_001) as i32 - 1_000);
    }
    for v in [&mut ws.touched, &mut ws.dir, &mut ws.dpred, &mut ws.epred] {
        v.iter_mut().for_each(|c| *c = g() as u8);
    }
    let stale = (u64::from(ws.mark_gen) + 1) << 4;
    ws.marks.iter_mut().for_each(|c| *c = (g() % stale) as u32);
    ws.ends.iter_mut().chain(ws.interiors.iter_mut()).for_each(|c| *c = (g() as u32, g() as u32));
    ws.stack.iter_mut().for_each(|c| *c = (g() as u32, g() as u32, g() as u8));
    ws.snap = ((g() % 2_001) as i32 - 1_000, (0..g() % 8).map(|_| (g() as u32, g() as u32)).collect(), g() % 2 == 0);
    ws.copy_reach.iter_mut().for_each(|c| *c = g() % 2 == 0);
    ws.copy_states.iter_mut().for_each(|c| *c = g());
    ws.cert.poison(g);
    ws.columns.poison(g);
}

impl Workspace {
    /// The bytes it holds on the heap (its capacities).
    fn heap_bytes(&self) -> usize {
        let words = self.a.capacity() + self.e.capacity() + self.f.capacity() + self.lead.capacity() + self.col.diag.capacity() + self.col.en.capacity() + self.marks.capacity();
        let bytes = self.touched.capacity() + self.dir.capacity() + self.dpred.capacity() + self.epred.capacity() + self.copy_reach.capacity();
        words * 4 + bytes + (self.ends.capacity() + self.interiors.capacity() + self.snap.1.capacity() + self.copy_states.capacity()) * 8 + self.stack.capacity() * 12 + self.mark_at.capacity() * 4 + self.cert.heap_bytes() + self.columns.heap_bytes()
    }

    /// The programme's arrays, as cells.
    #[inline]
    fn arrays(&self) -> Arrays<'_> {
        Arrays { a: &self.a, e: &self.e, f: &self.f }
    }

    /// The band through which the last run's cells are read back: the run's own (`band`), and where
    /// that run kept each different column once ([`columns`]), the same rows with each base's column
    /// where this run put it. Such a band is this workspace's alone: states of one band keep their
    /// columns at different places.
    fn kept_band(&mut self, g: &Graph, band: std::rc::Rc<GraphBand>) -> std::rc::Rc<GraphBand> {
        if !g.shares_columns() {
            return band;
        }
        let (off, cells) = (self.columns.take_starts(), self.columns.cells);
        std::rc::Rc::new(match std::rc::Rc::try_unwrap(band) {
            Ok(b) => GraphBand { off, cells, ..b },
            Err(b) => GraphBand { v0: b.v0, v1: b.v1, lo: b.lo.clone(), hi: b.hi.clone(), off, cells, trim: b.trim, barred: b.barred.clone() },
        })
    }

    /// The path traced back over the cells of the kept run: the certificate's sets where it
    /// decided the run ([`traceback_in`]), else the programme's arrays ([`traceback`]).
    fn kept_traceback<M: ErrorModel>(&self, m: &M, read: &[u8], g: &Graph, band: &GraphBand, r: GraphRun, steps: Option<&mut PathSteps>) -> GraphPath {
        if self.last_cert {
            traceback_in(m, read, g, band, &self.lead, &self.cert, r, steps)
        } else {
            traceback(m, read, g, band, self, r, steps)
        }
    }
}

/// Reusable arrays for the programme: per cell of the band, A, E and F (the insertion; each
/// 2 × its value + its edge flag after [`run_from`], the values alone after [`run_reference`]), the
/// read's leftover costs, one column's view of its predecessors, the cells the best ends
/// lie at, and the edge search's marks and stack; the reference programme's edge bits and
/// directions.
#[derive(Debug, Default)]
pub(crate) struct Workspace {
    a: Vec<i32>,
    e: Vec<i32>,
    f: Vec<i32>,
    lead: Vec<i32>,
    col: Column,
    ends: Vec<(u32, u32)>,
    /// Per cell, the edge search that last marked it (above the low four bits) and the
    /// kinds it marked (D, E, F, A), so no search clears the marks of the one before.
    marks: Vec<u32>,
    mark_gen: u32,
    /// Per base of the band, where its marks start, over a graph laid in copies of a zone: a
    /// stretch of its own from the search's first visit on (`u32::MAX`: none yet), as few of the
    /// copies' bases are visited. Empty over another graph, whose marks lie as the band's cells do.
    mark_at: Vec<u32>,
    stack: Vec<(u32, u32, u8)>,
    interiors: Vec<(u32, u32)>,
    /// The band that decided the last score ([`decided`]) and its run, whose values the
    /// arrays still hold (the certificate's, where `last_cert`): the path is traced back from
    /// them ([`kept_path`]).
    last: Option<(std::rc::Rc<GraphBand>, GraphRun)>,
    last_cert: bool,
    /// The certificate's sets ([`cert::certify`]): the last band it was run over.
    cert: cert::Cert,
    /// The columns the last run over a graph laid in copies of a zone kept, the certificate's or
    /// the programme's.
    columns: columns::Columns,
    /// The programme's best total, ends and edge flag as they stood before a base's column,
    /// kept for the states laid out alike that start from it ([`decided_states`]).
    snap: (i32, Vec<(u32, u32)>, bool),
    /// The last full check for copies off the band ([`Lanes::scan`]): whether each base of its
    /// band is in the read's reach, and each base's lanes up to the copy it found; a check
    /// started from another's ([`Lanes::scan_after`]) keeps its own lanes in the second.
    copy_reach: Vec<bool>,
    copy_states: Vec<u64>,
    touched: Vec<u8>,
    dir: Vec<u8>,
    dpred: Vec<u8>,
    epred: Vec<u8>,
}

/// One column's view of its predecessors, per row (`0..=n`): the best aligned path one row
/// up (the diagonal) and the best deletion at the row.
#[derive(Debug, Default)]
struct Column {
    diag: Vec<i32>,
    en: Vec<i32>,
}

/// A band's cells as the walks back read them ([`sources_in`], [`edge_walk`], [`traceback_in`]):
/// A, E and F of the cell of base `v` and row `i`, index `x` of the band's cells. The
/// programme's arrays hold every value; the certificate ([`cert`]) holds every value of its
/// level or more, and a value below the level where the programme's is below it. The
/// certificate's bands are walked over its sets this way; the programme's bands keep their own
/// walks over the arrays ([`sources`], [`touches_edge`], [`traceback`]), as the walks over
/// these cells cost more on x86. A test keeps the two walks in step over the arrays.
pub(super) trait Cells {
    fn a(&self, v: usize, i: u32, x: usize) -> i32;
    fn e(&self, v: usize, i: u32, x: usize) -> i32;
    fn f(&self, v: usize, i: u32, x: usize) -> i32;
}

/// The programme's arrays, their values ([`value`]).
struct Arrays<'w> {
    a: &'w [i32],
    e: &'w [i32],
    f: &'w [i32],
}

impl Cells for Arrays<'_> {
    #[inline(always)]
    fn a(&self, _: usize, _: u32, x: usize) -> i32 {
        value(self.a[x])
    }
    #[inline(always)]
    fn e(&self, _: usize, _: u32, x: usize) -> i32 {
        value(self.e[x])
    }
    #[inline(always)]
    fn f(&self, _: usize, _: u32, x: usize) -> i32 {
        value(self.f[x])
    }
}

/// The rows `[i0, i1]` of base `v`'s column (rows `lo..=hi` of `n`) holding no cell with a
/// neighbour in the read's reach that the band leaves out: the cells off the band's edge,
/// one interval (empty where `i0 > i1`). A row is on the edge where it is the column's first
/// (past row 1) or last (short of row n), or where a predecessor in reach lacks the row or
/// the row above it, or a successor in reach lacks the row or the row below it.
/// Always inlined: it runs once per base on every band, and with two callers the x86 build
/// made it a separate call (about 3% of the judge's cycles on the production cells).
#[inline(always)]
fn interior(g: &Graph, band: &GraphBand, v: usize, lo: u32, hi: u32, n: u32) -> (u32, u32) {
    let mut i0 = if lo > 1 { lo + 1 } else { lo };
    let mut i1 = if hi < n { hi - 1 } else { hi };
    for &u in g.preds(v) {
        let u = u as usize;
        if band.reached(g, u) {
            let (ulo, uhi) = (band.lo[u - band.v0], band.hi[u - band.v0]);
            // the row and the row above it (none above row 1)
            i0 = i0.max(if ulo <= 1 { ulo } else { ulo + 1 });
            i1 = i1.min(uhi);
        }
    }
    for &w in g.succs(v) {
        let w = w as usize;
        if band.reached(g, w) {
            let (wlo, whi) = (band.lo[w - band.v0], band.hi[w - band.v0]);
            // the row and the row below it (none below row n)
            i0 = i0.max(wlo);
            i1 = i1.min(if whi >= n { whi } else { whi.saturating_sub(1) });
        }
    }
    (i0, i1)
}

/// The programme over `band`. `TRACK`: whether a best path (or one as good) touches the
/// band's edge (`GraphRun::clipped`).
///
/// Per cell (row i, base v): D, a path whose last move aligned read base i - 1 to v
/// (after an aligned path at a predecessor, or starting there after the read bases before
/// it left over); E, a deletion (v skipped after an aligned base); F, an insertion (read
/// base i - 1 after an aligned base at v); A the best of them. A path ends on an aligned
/// base, the read bases after it left over.
///
/// Column by column (each base's rows in one pass): the predecessors' cells are read a
/// predecessor at a time over the rows it holds, into the column's diagonal and deletion,
/// then the column's rows are filled in order (the insertion runs down the column). A, E
/// and F are kept per cell, each as 2 × its value + its edge flag: the flag is set on the
/// cells on the band's edge ([`interior`], where `TRACK`), and the maximum of two cells is the
/// maximum value with the OR of the flags of those that tie, so the flag is carried through
/// every cell at the cost of the values. The traceback ([`traceback`]) reads the values back
/// for the cells it needs ([`sources`]). Every value, the best end and the edge flag are
/// [`run_reference`]'s, cell for cell: a maximum keeps the first predecessor reaching it,
/// the edge flag is the OR over every tie, and the best end the first by row, then base.
fn run<M: ErrorModel, const TRACK: bool>(m: &M, read: &[u8], g: &Graph, band: &GraphBand, ws: &mut Workspace) -> GraphRun {
    run_from::<M, TRACK>(m, read, g, band, ws, None, None)
}

/// [`run`], its columns before base `start.1` taken from `start.0`'s run over the same
/// band of a graph laid out alike whose bases are the same before it ([`Graph::layout_until`];
/// its best total, ends and edge flag there from its snapshot), and with `snap_at` its own best
/// total, ends and edge flag kept as they stand before that base's column. Every cell, the
/// score, its end and the edge flag are [`run`]'s. Without `TRACK` the cells are doubled too,
/// every flag 0, so the readers ([`value`]) read every run's cells alike.
///
/// The fill runs in one of two copies of one body ([`fill`]): on x86-64, where the CPU has
/// AVX2, the copy built for it ([`run_from_avx2`]); otherwise the copy built for the target's
/// baseline ([`run_from_scalar`]). The body holds integer additions, maximums, comparisons and
/// ORs only, so both copies give every cell, end and flag alike; a copy differs only in how many
/// cells one instruction takes.
///
/// Over a graph laid in copies of a zone the fill keeps each different column once (`SHARE`,
/// [`columns`]): its cells are read back through [`Workspace::kept_band`]. Such a run neither takes
/// another state's columns nor keeps its totals for one (`start`, `snap_at`: None).
fn run_from<M: ErrorModel, const TRACK: bool>(
    m: &M,
    read: &[u8],
    g: &Graph,
    band: &GraphBand,
    ws: &mut Workspace,
    start: Option<(&Workspace, usize)>,
    snap_at: Option<usize>,
) -> GraphRun {
    #[cfg(target_arch = "x86_64")]
    if std::arch::is_x86_feature_detected!("avx2") {
        // SAFETY: the AVX2 copy needs only AVX2, and the CPU has it (checked just above; std
        // keeps the answer). Outside its cell-for-cell test this is the only call of that copy.
        return unsafe {
            if g.shares_columns() {
                run_from_avx2::<M, TRACK, true>(m, read, g, band, ws, start, snap_at)
            } else {
                run_from_avx2::<M, TRACK, false>(m, read, g, band, ws, start, snap_at)
            }
        };
    }
    if g.shares_columns() {
        run_from_scalar::<M, TRACK, true>(m, read, g, band, ws, start, snap_at)
    } else {
        run_from_scalar::<M, TRACK, false>(m, read, g, band, ws, start, snap_at)
    }
}

/// The fill's copy built for the target's baseline ([`run_from`]): on x86-64, SSE2.
fn run_from_scalar<M: ErrorModel, const TRACK: bool, const SHARE: bool>(
    m: &M,
    read: &[u8],
    g: &Graph,
    band: &GraphBand,
    ws: &mut Workspace,
    start: Option<(&Workspace, usize)>,
    snap_at: Option<usize>,
) -> GraphRun {
    fill::<M, TRACK, SHARE>(m, read, g, band, ws, start, snap_at)
}

/// The fill's copy built for x86-64 CPUs with AVX2 ([`run_from`]): the same body ([`fill`]) on
/// 8 lanes of 32 bits, with a signed maximum in one instruction.
///
/// # Safety
///
/// The CPU must have AVX2.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn run_from_avx2<M: ErrorModel, const TRACK: bool, const SHARE: bool>(
    m: &M,
    read: &[u8],
    g: &Graph,
    band: &GraphBand,
    ws: &mut Workspace,
    start: Option<(&Workspace, usize)>,
    snap_at: Option<usize>,
) -> GraphRun {
    #[cfg(test)]
    tally(&AVX2_RUNS);
    let r = fill::<M, TRACK, SHARE>(m, read, g, band, ws, start, snap_at);
    #[cfg(test)]
    if AVX2_BREAK.with(std::cell::Cell::get) && band.cells > 0 {
        ws.a[0] ^= 2;
    }
    r
}

/// The body of [`run_from`], built into each of its copies. Keep it to integer arithmetic: no
/// floating point, no `cfg(target_feature)` and no feature check here, so every copy gives the
/// same cells. `SHARE`: each different column filled and kept once ([`columns`]).
#[inline(always)]
fn fill<M: ErrorModel, const TRACK: bool, const SHARE: bool>(
    m: &M,
    read: &[u8],
    g: &Graph,
    band: &GraphBand,
    ws: &mut Workspace,
    start: Option<(&Workspace, usize)>,
    snap_at: Option<usize>,
) -> GraphRun {
    let n = read.len() as u32;
    // the costs as the cells hold them: doubled, the edge flag below them
    let (open, ext) = (2 * m.gap_open(), 2 * m.gap_extend());
    ws.lead.clear();
    ws.lead.push(0);
    for &b in read {
        let last = *ws.lead.last().unwrap();
        ws.lead.push(last + m.overhang(b));
    }
    debug_assert!(!SHARE || (start.is_none() && snap_at.is_none()), "a run that shares its own columns takes and gives none");
    // where each different column is kept once, the arrays grow as columns are kept
    let cells = if SHARE { 0 } else { band.cells };
    // Every cell of the band is written before it is read (a predecessor's column comes
    // first, a row's cell before the next row's), so the arrays need no clearing.
    for v in [&mut ws.a, &mut ws.e, &mut ws.f] {
        if v.len() < cells {
            v.resize(cells, NEG2);
        }
    }
    let rows = n as usize + 1;
    for v in [&mut ws.col.diag, &mut ws.col.en] {
        if v.len() < rows {
            v.resize(rows, NEG2);
        }
    }
    ws.ends.clear();
    let total_lead = ws.lead[n as usize];
    let mut score = total_lead;
    // whether the path of a cell scoring the best total (or one as good) touches the band's edge
    let mut clipped = false;
    let mut from = band.v0;
    if let Some((src, q)) = start {
        let q = q.clamp(band.v0, band.v1);
        let cells = band.off[q - band.v0] as usize;
        ws.a[..cells].copy_from_slice(&src.a[..cells]);
        ws.e[..cells].copy_from_slice(&src.e[..cells]);
        ws.f[..cells].copy_from_slice(&src.f[..cells]);
        score = src.snap.0;
        ws.ends.extend_from_slice(&src.snap.1);
        clipped = src.snap.2;
        from = q;
    }
    let snap_at = snap_at.map(|q| q.clamp(band.v0, band.v1));
    if SHARE {
        ws.columns.begin(g, band);
    }
    {
        let Workspace { a, e, f, lead, col, ends, snap, columns, .. } = &mut *ws;
        let lead = &lead[..];
        for v in from..band.v1 {
            if snap_at == Some(v) {
                *snap = (score, ends.clone(), clipped);
            }
            let (lo, hi) = (band.lo[v - band.v0], band.hi[v - band.v0]);
            if lo > hi {
                if SHARE {
                    columns.skip();
                }
                continue;
            }
            let len = (hi - lo + 1) as usize;
            let lo_u = lo as usize;
            let off = if SHARE {
                if let Some(kept) = columns.take(g, band, v) {
                    kept.end_at(v, score, ends);
                    continue;
                }
                let at = columns.cells;
                for w in [&mut *a, &mut *e, &mut *f] {
                    columns::grow(w, at + len);
                }
                at
            } else {
                band.off[v - band.v0] as usize
            };
            let base = g.bases[v];
            // The predecessors' diagonal (row i from row i - 1, from row 2 on) and deletion,
            // over this column's rows (index j: row lo + j).
            let diag = &mut col.diag[lo_u..lo_u + len];
            let en = &mut col.en[lo_u..lo_u + len];
            diag.fill(NEG2);
            en.fill(NEG2);
            for &u in g.preds(v) {
                let u = u as usize;
                if u < band.v0 || u >= band.v1 {
                    continue;
                }
                let (ulo, uhi) = (band.lo[u - band.v0], band.hi[u - band.v0]);
                if ulo > uhi {
                    continue;
                }
                let uoff = if SHARE { columns.start(u - band.v0) } else { band.off[u - band.v0] as usize };
                // diagonal: rows i in [max(lo, ulo + 1, 2), min(hi, uhi + 1)] read row i - 1
                let (d0, d1) = (lo.max(ulo + 1).max(2), hi.min(uhi + 1));
                if d0 <= d1 {
                    let cnt = (d1 - d0 + 1) as usize;
                    let (j0, x0) = ((d0 - lo) as usize, uoff + (d0 - 1 - ulo) as usize);
                    for (dst, &val) in diag[j0..j0 + cnt].iter_mut().zip(&a[x0..x0 + cnt]) {
                        *dst = (*dst).max(val);
                    }
                }
                // deletion: rows i in [max(lo, ulo), min(hi, uhi)] read row i
                let (e0, e1) = (lo.max(ulo), hi.min(uhi));
                if e0 <= e1 {
                    let cnt = (e1 - e0 + 1) as usize;
                    let (j0, x0) = ((e0 - lo) as usize, uoff + (e0 - ulo) as usize);
                    for ((dst, &sa), &se) in en[j0..j0 + cnt].iter_mut().zip(&a[x0..x0 + cnt]).zip(&e[x0..x0 + cnt]) {
                        *dst = (*dst).max((sa - open).max(se - ext));
                    }
                }
            }
            // The column's rows: D and the best of D and E first, row by row; then the
            // insertion down the column, as the best opening above with its extensions:
            // F at row t is max over k < t of (D-or-E at k) - open - (t - 1 - k) * ext. An
            // insertion is never opened from one (open is at least ext), so the best of A
            // above, F included, is the best of D and E above: the same F, row for row, as
            // extending it a row at a time.
            let a_col = &mut a[off..off + len];
            let e_col = &mut e[off..off + len];
            let f_col = &mut f[off..off + len];
            let (lead_up, lead_at, rd) = (&lead[lo_u - 1..lo_u - 1 + len], &lead[lo_u..lo_u + len], &read[lo_u - 1..lo_u - 1 + len]);
            let (diag, en) = (&*diag, &*en);
            // D (kept in F's place for now), the best of D and E (in A's), and the column's
            // best total
            let mut col_best = NEG2;
            let rows = diag.iter().zip(lead_up).zip(lead_at).zip(rd).zip(en.iter());
            let cells = a_col.iter_mut().zip(e_col.iter_mut()).zip(f_col.iter_mut());
            // the substitution as compared bases where the model allows (no branch per row)
            let mismatch = m.uniform_mismatch().map(|c| if base == WILD { 0 } else { 2 * c });
            for (((((&dg, &lu), &la), &r), &enj), ((ao, eo), fo)) in rows.zip(cells) {
                let sub = match mismatch {
                    Some(c) => {
                        if r == base || r == WILD {
                            0
                        } else {
                            c
                        }
                    }
                    None => 2 * m.substitution(r, base),
                };
                let d = dg.max(2 * lu) + sub;
                *ao = d.max(enj);
                *eo = enj;
                *fo = d;
                col_best = col_best.max(d - 2 * la);
            }
            // The column's rows on the band's edge (where `TRACK`): the rows before `j0` and
            // from `j1` on ([`interior`]). Their D, E and so A take the flag here, their F below.
            let (j0, j1) = if TRACK {
                let (i0, i1) = interior(g, band, v, lo, hi, n);
                if i0 > i1 {
                    (len, len)
                } else {
                    ((i0 - lo) as usize, (i1 - lo) as usize + 1)
                }
            } else {
                (0, len)
            };
            for j in (0..j0).chain(j1..len) {
                a_col[j] |= 1;
                e_col[j] |= 1;
                f_col[j] |= 1;
            }
            // the best ends: every cell scoring the best total (a tie with the read left over
            // whole keeps that, no base aligned), and whether one's path touches the edge. The
            // column's best total is `col_best`'s, so a row's cell scores it exactly when the cell
            // less twice the row's lead is `col_best` but for the flag bit: a test that needs no
            // other row, made on 8 rows at once. A block of 8 with an end, and the short last
            // block, push their ends in row order.
            let best = value(col_best) + total_lead;
            #[cfg(test)]
            let before = (best >= score).then(|| (score, ends.clone(), clipped));
            let ends_at = if best > score { 0 } else { ends.len() };
            if best >= score {
                if best > score {
                    score = best;
                    ends.clear();
                    clipped = false;
                }
                let key = col_best | 1;
                let (f_blocks, f_rest) = f_col.as_chunks::<8>();
                let (l_blocks, l_rest) = lead_at.as_chunks::<8>();
                for (b, (fb, lb)) in f_blocks.iter().zip(l_blocks).enumerate() {
                    if fb.iter().zip(lb).fold(false, |any, (&c, &l)| any | (((c - 2 * l) | 1) == key)) {
                        push_ends(ends, &mut clipped, key, fb, lb, lo + 8 * b as u32, v as u32);
                    }
                }
                push_ends(ends, &mut clipped, key, f_rest, l_rest, lo + 8 * f_blocks.len() as u32, v as u32);
            }
            #[cfg(test)]
            if let Some(before) = before {
                same_best_ends(before, f_col, lead_at, total_lead, (lo, v as u32), (score, &ends[..], clipped));
            }
            if open >= ext {
                // the edge rows apart, so the interior's rows add no work
                let mut best = NEG2;
                insertions::<true>(a_col, f_col, 0..j0, &mut best, open, ext);
                insertions::<false>(a_col, f_col, j0..j1, &mut best, open, ext);
                insertions::<true>(a_col, f_col, j1..len, &mut best, open, ext);
            } else {
                let (mut fv, mut a_prev) = (NEG2, NEG2);
                for j in 0..len {
                    let mut fnew = if j > 0 { (a_prev - open).max(fv - ext) } else { NEG2 };
                    if j < j0 || j >= j1 {
                        fnew |= 1;
                    }
                    let av = a_col[j].max(fnew);
                    a_col[j] = av;
                    f_col[j] = fnew;
                    a_prev = av;
                    fv = fnew;
                }
            }
            if SHARE {
                // F follows from A within the column
                let same = |at: usize| a[at..at + len] == a[off..off + len] && e[at..at + len] == e[off..off + len];
                columns.settle(g, band, v, len, best, (ends_at, ends.len()), false, same);
            }
        }
    }
    if snap_at == Some(band.v1) {
        ws.snap = (score, ws.ends.clone(), clipped);
    }
    #[cfg(test)]
    if let Some((src, _)) = start {
        if src.snap.2 && ws.ends.iter().any(|&(_, v)| (v as usize) < from) {
            tally(&SNAP_FLAG_KEPT);
        }
        if score > src.snap.0 {
            tally(&SNAP_BEATEN);
        }
    }
    // The first end by row, then base; none where the read left over whole scores as well.
    let end = if score > total_lead { ws.ends.iter().copied().min() } else { None };
    GraphRun { score, end, clipped: TRACK && clipped }
}

/// The ends among a run of a column's rows (`f` and `lead`, from row `row` of base `v`): each
/// cell whose value less twice its row's lead is the column's best (`key`: `col_best` with the
/// flag bit set), in row order, with its edge flag.
#[inline(always)]
fn push_ends(ends: &mut Vec<(u32, u32)>, clipped: &mut bool, key: i32, f: &[i32], lead: &[i32], row: u32, v: u32) {
    for (k, (&c, &l)) in f.iter().zip(lead).enumerate() {
        if ((c - 2 * l) | 1) == key {
            ends.push((row + k as u32, v));
            *clipped |= c & 1 != 0;
        }
    }
}

/// Tests only: the best ends a row at a time (the fill's first form), on a copy of the state
/// before the column (`before`: score, ends, edge flag), must give what the lanes gave
/// (`after`): the same score, every end in the same order, the same flag. It counts the cases
/// the lanes must meet: a tie with the best kept from earlier columns, two rises or more inside
/// the column, two ends or more in the column, an end in the short last block.
#[cfg(test)]
fn same_best_ends(before: (i32, Vec<(u32, u32)>, bool), f_col: &[i32], lead_at: &[i32], total_lead: i32, (lo, v): (u32, u32), after: (i32, &[(u32, u32)], bool)) {
    let (mut score, mut ends, mut clipped) = before;
    let kept = !ends.is_empty();
    let mut rises = 0;
    for (j, (&f, &l)) in f_col.iter().zip(lead_at).enumerate() {
        let cell = f + 2 * (total_lead - l);
        let total = value(cell);
        if total >= score {
            if total > score {
                score = total;
                ends.clear();
                clipped = false;
                rises += 1;
            }
            ends.push((lo + j as u32, v));
            clipped |= cell & 1 != 0;
        }
    }
    assert_eq!((score, &ends[..], clipped), after, "the best ends of base {v}");
    let here = ends.iter().filter(|&&(_, u)| u == v).count();
    let short = (f_col.len() / 8 * 8) as u32;
    if kept && rises == 0 {
        tally(&BEST_TIES);
    }
    if rises >= 2 {
        tally(&BEST_RISES);
    }
    if here >= 2 {
        tally(&BEST_MANY);
    }
    if ends.iter().any(|&(i, u)| u == v && i >= lo + short) {
        tally(&BEST_SHORT);
    }
}

/// The insertion down rows `rows` of a column ([`run_from`], the costs doubled): F at row j is
/// `best`, the best of D and E above lifted by the rows from it, less the opening and the
/// extensions down to row j; then row j's D and E join `best`. `EDGE`: the rows are on the
/// band's edge, so each F takes the flag, as do the openings above it, whose insertions run
/// through it to the rows below.
#[inline(always)]
fn insertions<const EDGE: bool>(a_col: &mut [i32], f_col: &mut [i32], rows: std::ops::Range<usize>, best: &mut i32, open: i32, ext: i32) {
    for j in rows {
        let a0 = a_col[j];
        let mut fnew = if j > 0 { *best - open - (j as i32 - 1) * ext } else { NEG2 };
        if EDGE {
            fnew |= 1;
            *best |= 1;
        }
        a_col[j] = a0.max(fnew);
        f_col[j] = fnew;
        *best = (*best).max(a0 + j as i32 * ext);
    }
}

/// A cell's sources, read back from the programme's arrays: its diagonal (the best of its
/// predecessors' A one row up, [`NEG`] where none holds that row), D and whether D extends
/// an aligned path (else it starts there), E, the insertion's opening and extension and F,
/// and A.
#[derive(Debug, Clone, Copy)]
struct Sources {
    diag: i32,
    d: i32,
    from_a: bool,
    en: i32,
    fo: i32,
    fe: i32,
    f: i32,
    a: i32,
}

/// The greatest of the values `cells` gives (`NEG` where none is above it) and the first item
/// holding it, in one pass: a cell's diagonal ([`Sources::diag`]) and the predecessor a walk
/// back takes for it ([`traceback`]). An item is taken where its value is above the greatest
/// so far, or equal to it with none taken yet; so the item taken is the first whose value is
/// the greatest, and where every value is below `NEG` none is.
#[inline]
fn greatest_and_first<T>(cells: impl Iterator<Item = (T, i32)>) -> (i32, Option<T>) {
    let mut best = NEG;
    let mut first = None;
    for (u, a) in cells {
        if a > best || (a == best && first.is_none()) {
            best = a;
            first = Some(u);
        }
    }
    (best, first)
}

/// A cell's sources ([`Sources`]), read from `cells` (the read's leftover costs `lead`).
#[inline]
#[allow(clippy::too_many_arguments)]
fn sources_in<M: ErrorModel, C: Cells + ?Sized>(m: &M, read: &[u8], g: &Graph, band: &GraphBand, lead: &[i32], cells: &C, v: usize, i: u32) -> Sources {
    let mut diag = NEG;
    if i >= 2 {
        for &u in g.preds(v) {
            if let Some(x) = band.cell(u as usize, i - 1) {
                diag = diag.max(cells.a(u as usize, i - 1, x));
            }
        }
    }
    sources_in_at(m, read, g, band, lead, cells, v, i, diag)
}

/// [`sources_in`] given the cell's diagonal `diag` (the greatest of its predecessors' A one
/// row up, `NEG` where none is above it): a walk back finds it with the predecessor it takes
/// ([`greatest_and_first`]).
#[inline]
#[allow(clippy::too_many_arguments)]
fn sources_in_at<M: ErrorModel, C: Cells + ?Sized>(m: &M, read: &[u8], g: &Graph, band: &GraphBand, lead: &[i32], cells: &C, v: usize, i: u32, diag: i32) -> Sources {
    let (open, ext) = (m.gap_open(), m.gap_extend());
    let lo = band.lo[v - band.v0];
    let idx = (band.off[v - band.v0] + i - lo) as usize;
    let start = lead[i as usize - 1];
    let sub = m.substitution(read[i as usize - 1], g.bases[v]);
    let (d, from_a) = if diag >= start { (diag + sub, true) } else { (start + sub, false) };
    let (fo, fe) = if i > lo { (cells.a(v, i - 1, idx - 1) - open, cells.f(v, i - 1, idx - 1) - ext) } else { (NEG, NEG) };
    Sources { diag, d, from_a, en: cells.e(v, i, idx), fo, fe, f: cells.f(v, i, idx), a: cells.a(v, i, idx) }
}

/// A cell's sources ([`Sources`]), read from the programme's arrays (their values,
/// [`value`]): [`sources_in`] for the tests' [`touches_edge`] and develop's walks. The
/// programme's own walk ([`traceback`]) reads them with [`sources_at`].
#[cfg(test)]
#[inline]
fn sources<M: ErrorModel>(m: &M, read: &[u8], g: &Graph, band: &GraphBand, ws: &Workspace, v: usize, i: u32) -> Sources {
    let mut diag = NEG;
    if i >= 2 {
        for &u in g.preds(v) {
            if let Some(x) = band.cell(u as usize, i - 1) {
                diag = diag.max(value(ws.a[x]));
            }
        }
    }
    sources_at(m, read, g, band, ws, v, i, diag)
}

/// [`sources`] given the cell's diagonal `diag` (the greatest of its predecessors' A one row
/// up, `NEG` where none is above it): a walk back finds it with the predecessor it takes
/// ([`greatest_and_first`]).
#[inline]
#[allow(clippy::too_many_arguments)]
fn sources_at<M: ErrorModel>(m: &M, read: &[u8], g: &Graph, band: &GraphBand, ws: &Workspace, v: usize, i: u32, diag: i32) -> Sources {
    let (open, ext) = (m.gap_open(), m.gap_extend());
    let lo = band.lo[v - band.v0];
    let idx = (band.off[v - band.v0] + i - lo) as usize;
    let start = ws.lead[i as usize - 1];
    let sub = m.substitution(read[i as usize - 1], g.bases[v]);
    let (d, from_a) = if diag >= start { (diag + sub, true) } else { (start + sub, false) };
    let (fo, fe) = if i > lo { (value(ws.a[idx - 1]) - open, value(ws.f[idx - 1]) - ext) } else { (NEG, NEG) };
    #[cfg(test)]
    {
        let tied: Vec<i32> = if i >= 2 { g.preds(v).iter().filter_map(|&u| band.cell(u as usize, i - 1)).map(|x| ws.a[x]).filter(|&c| value(c) == diag).collect() } else { Vec::new() };
        let (ra, rf, re) = (ws.a[idx], ws.f[idx], ws.e[idx]);
        if tied.iter().any(|&c| c != tied[0]) || (value(ra) == value(rf) && ra != rf) || (value(ra) == value(re) && ra != re) {
            tally(&TIE_FLAGS_DIFFER);
        }
    }
    Sources { diag, d, from_a, en: value(ws.e[idx]), fo, fe, f: value(ws.f[idx]), a: value(ws.a[idx]) }
}

/// Whether a best end's path (or one as good) touches the band's edge: from each cell
/// scoring the best total, back through every source that ties (D through the
/// predecessors' A one row up when it extends an aligned path; E through each tying
/// predecessor's A by an opening or its E by an extension; F through the cell above's A by
/// an opening or its F by an extension; A through whichever of D, E and F it equals), to
/// any cell on the edge ([`interior`]). The programmes carry the same flag through every cell
/// instead ([`run_from`], [`run_reference`]); the walk stays as the tests' check of it.
#[cfg(test)]
fn touches_edge<M: ErrorModel>(m: &M, read: &[u8], g: &Graph, band: &GraphBand, ws: &mut Workspace) -> bool {
    let n = read.len() as u32;
    let (open, ext) = (m.gap_open(), m.gap_extend());
    const D: u8 = 1;
    const E: u8 = 2;
    const F: u8 = 4;
    const A: u8 = 8;
    let mut marks = std::mem::take(&mut ws.marks);
    let mut stack = std::mem::take(&mut ws.stack);
    let mut interiors = std::mem::take(&mut ws.interiors);
    ws.mark_gen += 1;
    if ws.mark_gen >= 1 << 27 {
        marks.fill(0);
        ws.mark_gen = 1;
    }
    if marks.len() < band.cells {
        marks.resize(band.cells, 0);
    }
    let gen = ws.mark_gen;
    stack.clear();
    stack.extend(ws.ends.iter().map(|&(i, v)| (i, v, D)));
    // per column, its cells off the edge, once asked (u32::MAX: not yet)
    interiors.clear();
    interiors.resize(band.v1 - band.v0, (u32::MAX, 0));
    let mut found = false;
    while let Some((i, v, kind)) = stack.pop() {
        let vu = v as usize;
        let (lo, hi) = (band.lo[vu - band.v0], band.hi[vu - band.v0]);
        let idx = (band.off[vu - band.v0] + i - lo) as usize;
        let held = if marks[idx] >> 4 == gen { marks[idx] & 15 } else { 0 };
        if held & u32::from(kind) != 0 {
            continue;
        }
        marks[idx] = gen << 4 | held | u32::from(kind);
        let slot = &mut interiors[vu - band.v0];
        if slot.0 == u32::MAX {
            *slot = interior(g, band, vu, lo, hi, n);
        }
        let (i0, i1) = *slot;
        if i < i0 || i > i1 {
            found = true;
            break;
        }
        let c = sources(m, read, g, band, ws, vu, i);
        match kind {
            D => {
                if c.from_a {
                    for &u in g.preds(vu) {
                        if band.cell(u as usize, i - 1).is_some_and(|x| value(ws.a[x]) == c.diag) && c.diag > NEG / 2 {
                            stack.push((i - 1, u, A));
                        }
                    }
                }
            }
            E => {
                for &u in g.preds(vu) {
                    if let Some(x) = band.cell(u as usize, i) {
                        let (eo, ee) = (value(ws.a[x]) - open, value(ws.e[x]) - ext);
                        let val = eo.max(ee);
                        if val == c.en {
                            if eo == val {
                                stack.push((i, u, A));
                            }
                            if ee == val {
                                stack.push((i, u, E));
                            }
                        }
                    }
                }
            }
            F => {
                if i > lo {
                    if c.fo == c.f {
                        stack.push((i - 1, v, A));
                    }
                    if c.fe == c.f {
                        stack.push((i - 1, v, F));
                    }
                }
            }
            _ => {
                if c.d == c.a {
                    stack.push((i, v, D));
                }
                if c.en == c.a {
                    stack.push((i, v, E));
                }
                if c.f == c.a {
                    stack.push((i, v, F));
                }
            }
        }
    }
    ws.marks = marks;
    ws.stack = stack;
    ws.interiors = interiors;
    found
}

/// [`touches_edge`] from the ends `ws` holds, over the certificate's sets (`cert`: its stand
/// test, [`certified`]) or the programme's arrays (the tests' check that this walk keeps step
/// with the programme's own).
fn edge_search<M: ErrorModel>(m: &M, read: &[u8], g: &Graph, band: &GraphBand, ws: &mut Workspace, cert: bool) -> bool {
    let mut marks = std::mem::take(&mut ws.marks);
    let mut stack = std::mem::take(&mut ws.stack);
    let mut interiors = std::mem::take(&mut ws.interiors);
    ws.mark_gen += 1;
    if ws.mark_gen >= 1 << 27 {
        marks.fill(0);
        ws.mark_gen = 1;
    }
    let mut mark_at = std::mem::take(&mut ws.mark_at);
    mark_at.clear();
    if g.shares_columns() {
        mark_at.resize(band.v1 - band.v0, u32::MAX);
    } else if marks.len() < band.cells {
        marks.resize(band.cells, 0);
    }
    let gen = ws.mark_gen;
    stack.clear();
    stack.extend(ws.ends.iter().map(|&(i, v)| (i, v, EDGE_D)));
    // per column, its cells off the edge, once asked (u32::MAX: not yet)
    interiors.clear();
    interiors.resize(band.v1 - band.v0, (u32::MAX, 0));
    let found = if cert {
        edge_walk(m, read, g, band, &ws.lead, &ws.cert, &mut marks, &mut mark_at, &mut stack, &mut interiors, gen)
    } else {
        edge_walk(m, read, g, band, &ws.lead, &ws.arrays(), &mut marks, &mut mark_at, &mut stack, &mut interiors, gen)
    };
    ws.marks = marks;
    ws.mark_at = mark_at;
    ws.stack = stack;
    ws.interiors = interiors;
    found
}

/// The kinds of the edge search's nodes: D, E, F and A of a cell.
const EDGE_D: u8 = 1;
const EDGE_E: u8 = 2;
const EDGE_F: u8 = 4;
const EDGE_A: u8 = 8;

/// The edge search's walk from the nodes on `stack`, over `cells` ([`touches_edge`]). Its marks are
/// per base and row, never per kept cell: the certificate's sets hold no edge flag, so of two bases
/// that share a column one can lead to the edge and the other not.
#[allow(clippy::too_many_arguments)]
fn edge_walk<M: ErrorModel, C: Cells>(
    m: &M,
    read: &[u8],
    g: &Graph,
    band: &GraphBand,
    lead: &[i32],
    cells: &C,
    marks: &mut Vec<u32>,
    mark_at: &mut [u32],
    stack: &mut Vec<(u32, u32, u8)>,
    interiors: &mut [(u32, u32)],
    gen: u32,
) -> bool {
    let n = read.len() as u32;
    let (open, ext) = (m.gap_open(), m.gap_extend());
    // the marks given out so far to bases with a stretch of their own (`mark_at`)
    let mut given = 0u32;
    while let Some((i, v, kind)) = stack.pop() {
        let vu = v as usize;
        let (lo, hi) = (band.lo[vu - band.v0], band.hi[vu - band.v0]);
        let at = match mark_at.get_mut(vu - band.v0) {
            None => band.off[vu - band.v0],
            Some(at) => {
                if *at == u32::MAX {
                    *at = given;
                    given += hi - lo + 1;
                    if marks.len() < given as usize {
                        marks.resize(given as usize, 0);
                    }
                }
                *at
            }
        };
        let idx = (at + i - lo) as usize;
        let held = if marks[idx] >> 4 == gen { marks[idx] & 15 } else { 0 };
        if held & u32::from(kind) != 0 {
            continue;
        }
        marks[idx] = gen << 4 | held | u32::from(kind);
        let slot = &mut interiors[vu - band.v0];
        if slot.0 == u32::MAX {
            *slot = interior(g, band, vu, lo, hi, n);
        }
        let (i0, i1) = *slot;
        if i < i0 || i > i1 {
            return true;
        }
        let c = sources_in(m, read, g, band, lead, cells, vu, i);
        match kind {
            EDGE_D => {
                if c.from_a {
                    for &u in g.preds(vu) {
                        if band.cell(u as usize, i - 1).is_some_and(|x| cells.a(u as usize, i - 1, x) == c.diag) && c.diag > NEG / 2 {
                            stack.push((i - 1, u, EDGE_A));
                        }
                    }
                }
            }
            EDGE_E => {
                for &u in g.preds(vu) {
                    if let Some(x) = band.cell(u as usize, i) {
                        let (eo, ee) = (cells.a(u as usize, i, x) - open, cells.e(u as usize, i, x) - ext);
                        let val = eo.max(ee);
                        if val == c.en {
                            if eo == val {
                                stack.push((i, u, EDGE_A));
                            }
                            if ee == val {
                                stack.push((i, u, EDGE_E));
                            }
                        }
                    }
                }
            }
            EDGE_F => {
                if i > lo {
                    if c.fo == c.f {
                        stack.push((i - 1, v, EDGE_A));
                    }
                    if c.fe == c.f {
                        stack.push((i - 1, v, EDGE_F));
                    }
                }
            }
            _ => {
                if c.d == c.a {
                    stack.push((i, v, EDGE_D));
                }
                if c.en == c.a {
                    stack.push((i, v, EDGE_E));
                }
                if c.f == c.a {
                    stack.push((i, v, EDGE_F));
                }
            }
        }
    }
    false
}

/// The programme as first written, cell by cell: the reference [`run`] is checked against
/// (every cell, every bit, the score and its end), and the programme of a graph whose
/// layout is not topological. `TRACK`: follow whether paths touch the band's edge.
/// `TRACE`: keep the directions for [`traceback`].
///
/// Per cell (row i, base v): D, a path whose last move aligned read base i - 1 to v
/// (after an aligned path at a predecessor, or starting there after the read bases before
/// it left over); E, a deletion (v skipped after an aligned base); F, an insertion (read
/// base i - 1 after an aligned base at v); A the best of them. A path ends on an aligned
/// base, the read bases after it left over.
fn run_reference<M: ErrorModel, const TRACK: bool, const TRACE: bool>(
    m: &M,
    read: &[u8],
    g: &Graph,
    band: &GraphBand,
    ws: &mut Workspace,
) -> GraphRun {
    let n = read.len() as u32;
    let (open, ext) = (m.gap_open(), m.gap_extend());
    ws.lead.clear();
    ws.lead.push(0);
    for &b in read {
        let last = *ws.lead.last().unwrap();
        ws.lead.push(last + m.overhang(b));
    }
    let lead = &ws.lead;
    let cells = band.cells;
    ws.a.clear();
    ws.a.resize(cells, NEG);
    ws.e.clear();
    ws.e.resize(cells, NEG);
    if TRACK {
        ws.touched.clear();
        ws.touched.resize(cells, 0);
    }
    if TRACE {
        for v in [&mut ws.dir, &mut ws.dpred, &mut ws.epred] {
            v.clear();
            v.resize(cells, 0);
        }
    }
    let total_lead = lead[n as usize];
    let (mut score, mut end, mut clipped): (i32, Option<(u32, u32)>, bool) = (total_lead, None, false);
    for v in band.v0..band.v1 {
        let (lo, hi) = (band.lo[v - band.v0], band.hi[v - band.v0]);
        if lo > hi {
            continue;
        }
        let base = g.bases[v];
        let preds = g.preds(v);
        let (mut f, mut tf_prev) = (NEG, 0u8);
        for i in lo..=hi {
            let idx = (band.off[v - band.v0] + i - lo) as usize;
            // D: from a predecessor's aligned path at row i - 1, or starting here
            let (mut diag, mut dk, mut dt) = (NEG, 0usize, 0u8);
            if i >= 2 {
                for (k, &u) in preds.iter().enumerate() {
                    if let Some(x) = band.cell(u as usize, i - 1) {
                        let val = ws.a[x];
                        if val > diag {
                            (diag, dk) = (val, k);
                            if TRACK {
                                dt = ws.touched[x] & 1;
                            }
                        } else if TRACK && val == diag && val > NEG / 2 {
                            dt |= ws.touched[x] & 1;
                        }
                    }
                }
            }
            let start = lead[i as usize - 1];
            let sub = m.substitution(read[i as usize - 1], base);
            let (d, from_a) = if diag >= start { (diag + sub, true) } else { (start + sub, false) };
            // E: v skipped after a predecessor's aligned base (or deletion) at row i
            let (mut en, mut ek, mut e_ext, mut te) = (NEG, 0usize, false, 0u8);
            for (k, &u) in preds.iter().enumerate() {
                if let Some(x) = band.cell(u as usize, i) {
                    let (eo, ee) = (ws.a[x] - open, ws.e[x] - ext);
                    let val = eo.max(ee);
                    let tt = if TRACK {
                        let t = ws.touched[x];
                        (u8::from(eo == val) & t) | (u8::from(ee == val) & (t >> 2) & 1)
                    } else {
                        0
                    };
                    if val > en {
                        (en, ek, e_ext, te) = (val, k, ee > eo, tt);
                    } else if TRACK && val == en {
                        te |= tt;
                    }
                }
            }
            // F: read base i - 1 inserted after an aligned base at v
            let (fo, fe) = if i > lo { (ws.a[idx - 1] - open, f - ext) } else { (NEG, NEG) };
            let fnew = fo.max(fe);
            let a = d.max(en).max(fnew);
            let mut td = 0u8;
            if TRACK {
                let edge = u8::from(edge_cell(g, band, v, i, lo, hi, n));
                let tf = edge | if i > lo { (u8::from(fo == fnew) & ws.touched[idx - 1] & 1) | (u8::from(fe == fnew) & tf_prev) } else { 0 };
                te |= edge;
                td = edge | if from_a { dt } else { 0 };
                let ta = (u8::from(d == a) & td) | (u8::from(en == a) & te) | (u8::from(fnew == a) & tf);
                ws.touched[idx] = (ta & 1) | ((tf & 1) << 1) | ((te & 1) << 2);
                tf_prev = tf & 1;
            }
            if TRACE {
                let src = if d == a {
                    0
                } else if en == a {
                    FROM_E
                } else {
                    FROM_F
                };
                ws.dir[idx] = src
                    | if e_ext { E_EXT } else { 0 }
                    | if fe > fo { F_EXT } else { 0 }
                    | if from_a { 0 } else { D_START };
                ws.dpred[idx] = dk as u8;
                ws.epred[idx] = ek as u8;
            }
            ws.a[idx] = a;
            ws.e[idx] = en;
            f = fnew;
            if d > NEG / 2 {
                // the best end, the first (row, then base) on a tie, as the linear scorer's;
                // a tie with the read left over whole keeps that (no base aligned)
                let total = d + (total_lead - lead[i as usize]);
                if total > score {
                    (score, end, clipped) = (total, Some((i, v as u32)), td != 0);
                } else if total == score {
                    clipped |= td != 0;
                    if end.is_some_and(|e| (i, v as u32) < e) {
                        end = Some((i, v as u32));
                    }
                }
            }
        }
    }
    GraphRun { score, end, clipped }
}

/// Whether a cell has a neighbour in the read's reach that the band leaves out: a path
/// through it may leave the band, or enter it from outside.
#[inline]
fn edge_cell(g: &Graph, band: &GraphBand, v: usize, i: u32, lo: u32, hi: u32, n: u32) -> bool {
    if (i == lo && lo > 1) || (i == hi && hi < n) {
        return true;
    }
    let out = |u: usize, r: u32| !band.holds(u, r) && band.reached(g, u);
    g.preds(v).iter().any(|&u| out(u as usize, i) || (i >= 2 && out(u as usize, i - 1)))
        || g.succs(v).iter().any(|&w| out(w as usize, i) || (i < n && out(w as usize, i + 1)))
}

/// The lowest score a band of `slack` answers for by its edge alone, for `read` (as the linear
/// scorer's: [`score::stand_floor`], the read's free shift along a repeat counted).
fn floor_for(slack: i64, read: &GraphRead) -> i32 {
    score::stand_floor(slack, read.free_shift)
}

/// Whether one of the read's exact k-mers (at its start, middle and end, unmasked) lies
/// along a path of the graph ending where the band does not hold it: a copy of the read's
/// bases elsewhere, which an alignment reaches with no indel. Shift-And over the DAG.
fn copy_off_band(read: &[u8], g: &Graph, band: &GraphBand) -> bool {
    if g.topological {
        copy_off_band_lanes(read, g, band)
    } else {
        copy_off_band_reference(read, g, band)
    }
}

/// [`copy_off_band`] with the three k-mers run at once ([`Lanes`]).
fn copy_off_band_lanes(read: &[u8], g: &Graph, band: &GraphBand) -> bool {
    Lanes::of(read).is_some_and(|l| l.scan(g, band, &mut Vec::new(), &mut Vec::new()).is_some())
}

/// The read's side of [`copy_off_band`] with the three k-mers run at once, one 21-bit lane of a
/// word each (Shift-And: a lane's bit j says the k-mer's first j + 1 bases end at the base; bit
/// 20 takes the shift out of bit 19 and is cleared, so no lane reaches the next). A base's
/// lanes are its predecessors' in reach ORed, shifted a base, each lane's first bit set, and
/// kept where its base matches; a lane's last bit at a base whose row past that k-mer the band
/// does not hold is a copy off the band. The same bases and rows as one k-mer at a time.
struct Lanes {
    /// Each lane's first bit.
    firsts: u64,
    /// Each lane's last bit (none for a lane left out), and all of them.
    tops: [u64; 3],
    top_any: u64,
    /// Per base A, C, G, T, the bits of each lane whose k-mer holds it there.
    pick: [u64; 4],
    /// Each lane's row past its k-mer.
    rows: [u32; 3],
    /// Every bit of every lane but the one a shift takes out: a masked graph base matches them all.
    lanes: u64,
}

impl Lanes {
    const LANE: u32 = 21;

    /// The lanes of the read's k-mers at its start, middle and end (a k-mer with a masked base
    /// left out); None where the read is shorter than a k-mer or every k-mer is left out.
    fn of(read: &[u8]) -> Option<Lanes> {
        let n = read.len();
        if n < COPY_K {
            return None;
        }
        // three lanes at most, consecutive equal offsets dropped (they never fall)
        let mut offsets = [0usize; 3];
        let mut kept = 0;
        for o in [0, (n - COPY_K) / 2, n - COPY_K] {
            if kept == 0 || offsets[kept - 1] != o {
                offsets[kept] = o;
                kept += 1;
            }
        }
        let offsets = &offsets[..kept];
        let (mut firsts, mut tops, mut pick, mut rows) = (0u64, [0u64; 3], [0u64; 4], [u32::MAX; 3]);
        let mut any = false;
        for (l, &o) in offsets.iter().enumerate() {
            let kmer = &read[o..o + COPY_K];
            if kmer.contains(&WILD) {
                continue;
            }
            any = true;
            let shift = Self::LANE * l as u32;
            firsts |= 1u64 << shift;
            tops[l] = 1u64 << (shift + COPY_K as u32 - 1);
            rows[l] = (o + COPY_K) as u32;
            for (j, &b) in kmer.iter().enumerate() {
                let c = match b {
                    b'A' => 0,
                    b'C' => 1,
                    b'G' => 2,
                    _ => 3,
                };
                pick[c] |= 1u64 << (shift + j as u32);
            }
        }
        any.then(|| Lanes { firsts, tops, top_any: tops[0] | tops[1] | tops[2], pick, rows, lanes: firsts * ((1u64 << COPY_K) - 1) })
    }

    /// Base `v`'s lanes from its predecessors' (`state_of`, read for those in the band and in
    /// the read's reach `reach`, by base from the band's first).
    #[inline]
    fn state(&self, g: &Graph, band: &GraphBand, reach: &[bool], v: usize, state_of: impl Fn(usize) -> u64) -> u64 {
        let mut from = 0u64;
        for &u in g.preds(v) {
            let u = u as usize;
            if u >= band.v0 && u < band.v1 && reach[u - band.v0] {
                from |= state_of(u);
            }
        }
        let mask = match g.bases[v] {
            b'A' => self.pick[0],
            b'C' => self.pick[1],
            b'G' => self.pick[2],
            b'T' => self.pick[3],
            _ => self.lanes,
        };
        ((from << 1) | self.firsts) & mask & self.lanes
    }

    /// Whether lanes `st` at base `v` end a k-mer whose next row the band does not hold there.
    #[inline]
    fn off_band(&self, band: &GraphBand, v: usize, st: u64) -> bool {
        st & self.top_any != 0 && (0..3).any(|l| st & self.tops[l] != 0 && !band.holds(v, self.rows[l]))
    }

    /// The check over the band of `g` (laid out in order): `reach` holds whether each base is in
    /// the read's reach, and `state` each base's lanes up to the copy found, none past it (0 out
    /// of reach). The base of the first copy off the band, if any.
    fn scan(&self, g: &Graph, band: &GraphBand, reach: &mut Vec<bool>, state: &mut Vec<u64>) -> Option<usize> {
        debug_assert!(g.topological, "the check reads a base's predecessors before the base");
        #[cfg(test)]
        let room = (reach.capacity(), state.capacity());
        reach.clear();
        reach.extend((band.v0..band.v1).map(|v| band.reached(g, v)));
        // each base's lanes pushed in turn (its predecessors lie before it), in the room of the
        // whole band: the row caches' budget reads the capacity
        state.clear();
        state.reserve(band.v1 - band.v0);
        let hit = 'check: {
            for v in band.v0..band.v1 {
                if !reach[v - band.v0] {
                    state.push(0);
                    continue;
                }
                let st = self.state(g, band, reach, v, |u| state[u - band.v0]);
                state.push(st);
                if self.off_band(band, v, st) {
                    break 'check Some(v);
                }
            }
            None
        };
        #[cfg(test)]
        {
            let (mut r, mut s) = (Vec::with_capacity(room.0), Vec::with_capacity(room.1));
            assert_eq!(self.scan_zeroed(g, band, &mut r, &mut s), hit, "the copy");
            assert_eq!((&r, r.capacity()), (&*reach, reach.capacity()), "the reach");
            same_lanes(state, &s);
        }
        hit
    }

    /// [`Lanes::scan`]'s answer for `g`, from a check over the same band of a graph of `g`'s
    /// frame ([`Graph::frame_alike`]) whose bases are `g`'s outside the stretch `seeds` (None
    /// where they are `g`'s throughout): `reach` and `prev` hold that check's reach and lanes,
    /// and `prev_hit` the copy it found. The lanes before the stretch are `prev`'s, so a copy
    /// found there is `g`'s; from the stretch on they are computed (in `own`). Where `prev`
    /// found no copy, past the stretch and past every successor of a base whose lanes differ
    /// from `prev`'s, every base's lanes are `prev`'s (a base's lanes are its predecessors' and
    /// its own base's), so no copy lies past it.
    #[allow(clippy::too_many_arguments)]
    fn scan_after(&self, g: &Graph, band: &GraphBand, reach: &[bool], prev: &[u64], prev_hit: Option<usize>, seeds: Option<(usize, usize)>, own: &mut Vec<u64>) -> bool {
        debug_assert!(g.topological, "the check reads a base's predecessors before the base");
        let Some((d0, d1)) = seeds.map(|(a, b)| (a.max(band.v0), b.min(band.v1.max(1) - 1))).filter(|&(a, b)| a <= b && a < band.v1) else {
            return prev_hit.is_some();
        };
        if prev_hit.is_some_and(|h| h < d0) {
            return true;
        }
        let whole = prev_hit.is_none();
        #[cfg(test)]
        let room = own.capacity();
        // as in `scan`: each base's lanes pushed in turn, in the room of the stretch to the
        // band's end
        own.clear();
        own.reserve(band.v1 - d0);
        // the last base whose lanes may differ from `prev`'s
        let mut far = d1;
        let hit = 'check: {
            for v in d0..band.v1 {
                if whole && v > far {
                    #[cfg(test)]
                    tally(&COPY_STOPPED);
                    break 'check false;
                }
                let k = v - band.v0;
                if !reach[k] {
                    own.push(0);
                    continue;
                }
                let st = self.state(g, band, reach, v, |u| if u >= d0 { own[u - d0] } else { prev[u - band.v0] });
                own.push(st);
                if self.off_band(band, v, st) {
                    break 'check true;
                }
                if whole && st != prev[k] {
                    far = far.max(g.succs(v).iter().max().map_or(0, |&w| w as usize));
                }
            }
            false
        };
        #[cfg(test)]
        {
            let mut o = Vec::with_capacity(room);
            assert_eq!(self.scan_after_zeroed(g, band, reach, prev, prev_hit, seeds, &mut o), hit, "the check after another");
            same_lanes(own, &o);
        }
        hit
    }
}

/// Tests only: the two checks as first written (the lanes zeroed to the band's end before the
/// loop), which each check runs beside itself on vectors of their own.
#[cfg(test)]
impl Lanes {
    fn scan_zeroed(&self, g: &Graph, band: &GraphBand, reach: &mut Vec<bool>, state: &mut Vec<u64>) -> Option<usize> {
        reach.clear();
        reach.extend((band.v0..band.v1).map(|v| band.reached(g, v)));
        state.clear();
        state.resize(band.v1 - band.v0, 0);
        for v in band.v0..band.v1 {
            let k = v - band.v0;
            if !reach[k] {
                continue;
            }
            let st = self.state(g, band, reach, v, |u| state[u - band.v0]);
            state[k] = st;
            if self.off_band(band, v, st) {
                return Some(v);
            }
        }
        None
    }

    #[allow(clippy::too_many_arguments)]
    fn scan_after_zeroed(&self, g: &Graph, band: &GraphBand, reach: &[bool], prev: &[u64], prev_hit: Option<usize>, seeds: Option<(usize, usize)>, own: &mut Vec<u64>) -> bool {
        let Some((d0, d1)) = seeds.map(|(a, b)| (a.max(band.v0), b.min(band.v1.max(1) - 1))).filter(|&(a, b)| a <= b && a < band.v1) else {
            return prev_hit.is_some();
        };
        if prev_hit.is_some_and(|h| h < d0) {
            return true;
        }
        let whole = prev_hit.is_none();
        own.clear();
        own.resize(band.v1 - d0, 0);
        // the last base whose lanes may differ from `prev`'s
        let mut far = d1;
        for v in d0..band.v1 {
            if whole && v > far {
                return false;
            }
            let k = v - band.v0;
            if !reach[k] {
                continue;
            }
            let st = self.state(g, band, reach, v, |u| if u >= d0 { own[u - d0] } else { prev[u - band.v0] });
            own[v - d0] = st;
            if self.off_band(band, v, st) {
                return true;
            }
            if whole && st != prev[k] {
                far = far.max(g.succs(v).iter().max().map_or(0, |&w| w as usize));
            }
        }
        false
    }
}

/// Tests only: the lanes a check left in `own` against those the check as first written left
/// in `old` (the two vectors of one capacity before): the same capacity, and the same lanes
/// where `own` holds them, 0 past them.
#[cfg(test)]
fn same_lanes(own: &Vec<u64>, old: &Vec<u64>) {
    assert_eq!(own.capacity(), old.capacity(), "the lanes' capacity");
    assert!(own.len() <= old.len() && own[..] == old[..own.len()] && old[own.len()..].iter().all(|&s| s == 0), "the lanes");
}

/// [`copy_off_band`] one k-mer at a time, as first written (and for a graph not laid out
/// in order, whose predecessors' states it reads as they stand).
fn copy_off_band_reference(read: &[u8], g: &Graph, band: &GraphBand) -> bool {
    let n = read.len();
    if n < COPY_K {
        return false;
    }
    let mut offsets = vec![0, (n - COPY_K) / 2, n - COPY_K];
    offsets.dedup();
    let top = 1u32 << (COPY_K - 1);
    let mut state = vec![0u32; band.v1 - band.v0];
    // which bases are in the read's reach, once for the three k-mers
    let reach: Vec<bool> = (band.v0..band.v1).map(|v| band.reached(g, v)).collect();
    let reached = |u: usize| u >= band.v0 && u < band.v1 && reach[u - band.v0];
    offsets.into_iter().any(|o| {
        let kmer = &read[o..o + COPY_K];
        if kmer.contains(&WILD) {
            return false;
        }
        let mask = |b: u8| -> u32 {
            if b == WILD {
                return u32::MAX;
            }
            kmer.iter().enumerate().filter(|(_, &k)| k == b).fold(0u32, |m, (j, _)| m | (1 << j))
        };
        let masks = (*b"ACGT").map(mask);
        let pick = |b: u8| match b {
            b'A' => masks[0],
            b'C' => masks[1],
            b'G' => masks[2],
            b'T' => masks[3],
            _ => u32::MAX,
        };
        let row = (o + COPY_K) as u32;
        for v in band.v0..band.v1 {
            if !reach[v - band.v0] {
                state[v - band.v0] = 0;
                continue;
            }
            let from = g.preds(v).iter().filter(|&&u| reached(u as usize)).fold(0u32, |s, &u| s | state[u as usize - band.v0]);
            let s = ((from << 1) | 1) & pick(g.bases[v]);
            state[v - band.v0] = s;
            if s & top != 0 && !band.holds(v, row) {
                return true;
            }
        }
        false
    })
}

/// A read as the graph scorer reads it: its bases (masked to [`WILD`]) and each base's
/// aligned position in window coordinates, non-decreasing.
pub(crate) struct GraphRead<'r> {
    pub(crate) seq: &'r [u8],
    pub(crate) rp: Vec<i64>,
    /// Its reference span (soft clips extrapolated), window coordinates.
    pub(crate) span: (i64, i64),
    /// The longest tandem-repeat period in its reach: how far its own placement may sit off its
    /// best alignment at no cost, which lowers what a band answers for ([`score::stand_floor`]).
    pub(crate) free_shift: i64,
    /// No band; the full programme over its reach: where any state of the read's site holds a
    /// long insertion past its band ([`skips_bands`], set by `Site::graph_read`), where a tied read
    /// is weighed beside some of its neighbours ([`GraphRead::unbanded`]), and for measurement
    /// under `GBCMS_JUDGE_BAND=full`.
    pub(crate) full: bool,
    /// A listed insertion longer than the band's slack in the read's reach but past the window
    /// its band widens for sends the read to the full programme ([`skips_bands`]). On for
    /// every read a site scores; off only in tests, to show what the band misses without it.
    pub(crate) long: bool,
    /// The changes of a masks zone the read lies on, the same for every candidate: those it
    /// carries and those it spans without carrying. It is scored on the copies of each
    /// state's graph laid for them ([`Graph::allows`]) and no other. None: on whichever copy
    /// each state's best path takes.
    pub(crate) lies_in: Option<(Vec<usize>, Vec<usize>)>,
}

impl GraphRead<'_> {
    /// The read lying on the changes `taken` it carries, and `free` it spans.
    pub(crate) fn lying_in(&self, taken: Vec<usize>, free: Vec<usize>) -> GraphRead<'_> {
        GraphRead { seq: self.seq, rp: self.rp.clone(), lies_in: Some((taken, free)), ..*self }
    }

    /// The read scored with no band, by the full programme over its reach ([`GraphRead::full`]).
    pub(crate) fn unbanded(&self) -> GraphRead<'_> {
        GraphRead { seq: self.seq, rp: self.rp.clone(), lies_in: self.lies_in.clone(), full: true, ..*self }
    }
}


/// Half-width of the wider band tried before the full programme (past the length changes).
const WIDE_SLACK: i64 = 4 * BAND_SLACK;

/// The read's reach in the graph (its reference span widened by its length and by the
/// length changes of the rows near it: a deletion's far side lies that much further along
/// the reference) and the half-widths of the band and the wider band.
fn bands(g: &Graph, read: &GraphRead) -> ((i64, i64), [i64; 2]) {
    let l = read.seq.len() as i64;
    let shifts = near_shift(g, read);
    let trim = (read.span.0 - l - shifts, read.span.1 + l + shifts);
    (trim, [BAND_SLACK + shifts, WIDE_SLACK + shifts])
}

/// The length changes the read's band widens for: the rows the read can pass, those over its
/// span, widened by what they shift it (the slack and two bases, and twice the shift, each side).
fn near_shift(g: &Graph, read: &GraphRead) -> i64 {
    let mut shifts = 0;
    loop {
        let more = g.shifts_near(read.span.0, read.span.1, BAND_SLACK + 2 + 2 * shifts);
        if more == shifts {
            return shifts;
        }
        shifts = more;
    }
}

/// The rows' length changes in the read's reach ([`bands`]) but outside the window its band
/// widens for ([`near_shift`]): per row its REF span and its change (positive: an insertion;
/// negative: a deletion).
pub(crate) fn far_changes(g: &Graph, read: &GraphRead) -> Vec<(i64, i64, i64)> {
    if g.shifts.is_empty() {
        return Vec::new();
    }
    let l = read.seq.len() as i64;
    let shifts = near_shift(g, read);
    let by = BAND_SLACK + 2 + 2 * shifts;
    let trim = (read.span.0 - l - shifts, read.span.1 + l + shifts);
    let near = |s: i64, e: i64| s < read.span.1 + by && e > read.span.0 - by;
    g.shifts
        .iter()
        .zip(&g.grows)
        .filter(|(&(s, e, _), _)| s < trim.1 && e > trim.0 && !near(s, e))
        .map(|(&(s, e, d), &grows)| (s, e, if grows { d } else { -d }))
        .collect()
}

/// Whether `g` sends the read straight to the full programme: a listed insertion longer
/// than the band's slack in the read's reach but past the window its band widens for. All of an
/// insertion's bases stand at its anchor's coordinate, so a near one widens the band already; a
/// far one can hold the read's best path where the read's body is a copy of a stretch inside it
/// (an expanded repeat, a duplication), which no band around the read's own placement reaches.
/// A path to a far deletion pays the gap to it, so a deletion never sends the read on.
pub(crate) fn skips_bands(g: &Graph, read: &GraphRead) -> bool {
    read.long && !g.shifts.is_empty() && far_changes(g, read).iter().any(|&(_, _, d)| d > BAND_SLACK)
}

/// The read's best score in `g`: in the band where it stands, else the wider band where
/// it stands, else the full programme over the read's reach.
pub(crate) fn score<M: ErrorModel>(m: &M, read: &GraphRead, g: &Graph, ws: &mut Workspace) -> i32 {
    decided(m, read, g, ws).0
}

/// The banded programme, its edge flag read only where the band could stand on it (the score
/// at least `floor`): below it the band falls to the next whatever the flag.
fn run_tracked<M: ErrorModel>(m: &M, read: &[u8], g: &Graph, band: &GraphBand, ws: &mut Workspace, floor: i32) -> GraphRun {
    let r = run::<M, true>(m, read, g, band, ws);
    GraphRun { clipped: r.clipped && r.score >= floor, ..r }
}

#[cfg(test)]
thread_local! {
    /// Tests only: the certificate off (every band by the programme), and the bands it decided.
    pub(crate) static CERT_OFF: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
    pub(crate) static CERT_DECIDED: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
    /// Tests only: the gate off (the certificate on every band it certifies), and the bands the
    /// gate sent to the programme.
    pub(crate) static GATE_OFF: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
    pub(crate) static GATE_SENT: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
    /// Tests only: the shift rule off (the certificate on every narrow band, [`widened`]), and
    /// the narrow bands the rule sent to the programme.
    pub(crate) static WIDE_OFF: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
    pub(crate) static WIDE_SENT: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
    /// Tests only: the bands a state took from its frame's root ([`Kin`]); the root's columns a
    /// state took only before an earlier base than its own first difference (for a state laid
    /// out as it); the columns a state took from one that took columns itself; the columns
    /// refused because that one started its run past them; the copy checks started from an
    /// earlier one ([`Lanes::scan_after`]), and those of them that stopped before the band's end.
    pub(crate) static KIN_TAKEN: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
    /// Tests only: the step loop of [`decided_over`] run to its last step though every state is
    /// decided (off: it stops there), and the calls it stopped early.
    pub(crate) static EARLY_STOP_OFF: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
    pub(crate) static EARLY_STOPPED: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
    /// Tests only: V off (every read's first scoring by the programmes, [`v_scan`]), and the
    /// first scorings V settled.
    pub(crate) static V_OFF: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
    pub(crate) static V_SETTLED: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
    pub(crate) static KIN_LOWERED: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
    pub(crate) static CHAIN_TAKEN: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
    pub(crate) static CHAIN_HELD: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
    pub(crate) static COPY_AFTER: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
    /// Tests only: the runs started from another's columns ([`run_from`]) whose best ends keep an
    /// end from the snapshot with its edge flag set; and those a column past the snapshot beat.
    pub(crate) static SNAP_FLAG_KEPT: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
    pub(crate) static SNAP_BEATEN: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
    /// Tests only: the cells [`sources_at`] reads (a walk back reads each of its cells once)
    /// where values tie and the cells' edge flags differ (predecessors tying for the diagonal, or
    /// A and its F or E), so a reader comparing encoded cells would choose otherwise.
    pub(crate) static TIE_FLAGS_DIFFER: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
    /// Tests only: the columns whose best ends [`same_best_ends`] checked that keep a tie with
    /// the best of earlier columns; rise two times or more; hold two ends or more; hold an end
    /// in the short last block.
    pub(crate) static BEST_TIES: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
    pub(crate) static BEST_RISES: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
    pub(crate) static BEST_MANY: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
    pub(crate) static BEST_SHORT: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
    pub(crate) static COPY_STOPPED: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
    /// Tests only: the entries the search for an earlier full check of a band reads (the
    /// frame's full checks back to the one found), and those the search as first written read
    /// (every earlier state back to it); the entries the least base taken over from a state
    /// reads (one pass at a step, from the first state that needs it), and those it read as
    /// first written (every later state, per state that needs it).
    pub(crate) static COPY_LOOKED: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
    pub(crate) static COPY_LOOKED_OLD: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
    pub(crate) static LAID_LOOKED: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
    pub(crate) static LAID_LOOKED_OLD: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

#[cfg(all(test, target_arch = "x86_64"))]
thread_local! {
    /// Tests only: the runs the fill's AVX2 copy made ([`run_from_avx2`]); and, where set, a
    /// break in that copy (one cell's value changed after it runs), which the cell-for-cell
    /// test must find.
    pub(crate) static AVX2_RUNS: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
    pub(crate) static AVX2_BREAK: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// Tests only: one more in a counter.
#[cfg(test)]
fn tally(c: &'static std::thread::LocalKey<std::cell::Cell<usize>>) {
    c.with(|c| c.set(c.get() + 1));
}

/// Tests only: `n` more in a counter.
#[cfg(test)]
fn tally_by(c: &'static std::thread::LocalKey<std::cell::Cell<usize>>, n: usize) {
    c.with(|c| c.set(c.get() + n));
}

/// Tests only: `f` run with the certificate off (every band by the programme).
#[cfg(test)]
pub(crate) fn cert_off<T>(f: impl FnOnce() -> T) -> T {
    CERT_OFF.with(|c| c.set(true));
    let out = f();
    CERT_OFF.with(|c| c.set(false));
    out
}

/// Tests only: `f` run with V on, then with V off ([`V_OFF`]), told which; V is on again after.
/// V settles some reads before any programme runs, so a test run both ways holds for the
/// verdicts V settles and for the programmes' verdicts on those reads too. Gives the first
/// scorings V settled in the run with V on (added to [`V_SETTLED`] as well); the run with V off
/// settles none.
#[cfg(test)]
pub(crate) fn v_on_and_off(mut f: impl FnMut(bool)) -> usize {
    let before = V_SETTLED.with(|c| c.replace(0));
    let mut settled = 0;
    for off in [false, true] {
        V_OFF.with(|c| c.set(off));
        f(off);
        V_OFF.with(|c| c.set(false));
        let n = V_SETTLED.with(|c| c.replace(0));
        if off {
            assert_eq!(n, 0, "{n} first scorings settled by V with V off");
        } else {
            settled = n;
        }
    }
    V_SETTLED.with(|c| c.set(before + settled));
    settled
}

/// Whether the certificate ([`cert`]) stands in for the programme of `g` under `m`.
#[inline]
fn certifies<M: ErrorModel>(m: &M, g: &Graph) -> bool {
    let on = m.certifies() && g.topological;
    #[cfg(test)]
    let on = on && !CERT_OFF.with(std::cell::Cell::get);
    on
}

/// The gate before the narrow band's certificate: whether the read has fewer than
/// [`gaps::ABSENT_MAX`] unexplained absent bases on `g` ([`gaps::Gaps::under`]). Where it has
/// more, the certificate would leave the band open, so the programme runs the band at once.
/// Either gives the band's same result; the gate only picks which runs.
#[inline]
fn gated(read: &GraphRead, g: &Graph) -> bool {
    let on = g.gaps.under(read.seq, &read.rp, gaps::ABSENT_MAX);
    #[cfg(test)]
    let on = on || GATE_OFF.with(std::cell::Cell::get);
    #[cfg(test)]
    if !on {
        GATE_SENT.with(|c| c.set(c.get() + 1));
    }
    on
}

/// The least shift at which the certificate runs on the narrow band: the bases the band widens
/// by past [`BAND_SLACK`] for the length changes near the read ([`bands`]). Where none widens
/// it, the certificate's fill costs what the programme's costs (the programme takes the columns
/// of a state laid out alike, [`decided_states`]), and the walks back over its cells (the stand
/// test's edge walk, the kept path) cost more than over the programme's arrays; so the
/// programme runs the band. Either gives the band's same result; the rule only picks which runs.
/// The value is measured: on deep IMPACT and ACCESS samples a lower one made the judge slower.
const CERT_SHIFT_MIN: i64 = 16;

/// Whether the certificate runs on the narrow band of half-width `half` ([`CERT_SHIFT_MIN`]).
#[inline]
fn widened(half: i64) -> bool {
    let on = half - BAND_SLACK >= CERT_SHIFT_MIN;
    #[cfg(test)]
    let on = on || WIDE_OFF.with(std::cell::Cell::get);
    #[cfg(test)]
    if !on {
        WIDE_SENT.with(|c| c.set(c.get() + 1));
    }
    on
}

/// What the certificate says of a band: it stands, with the run (the programme's own); it
/// falls; or it leaves the band to the programme.
enum Certified {
    Stands(GraphRun),
    Falls,
    Open,
}

/// The certificate's answer for `band` with the floor `floor`. A score of [`cert::LEVEL`] or
/// more is the programme's, so the band's stand test is the programme's: the edge flag searched
/// over the certificate where the score reaches the floor, the copy check as ever. A score below
/// the level is below a floor of the level or more (the band falls); below a lower floor it is
/// open. Where the band stands, `ws` keeps the certificate for the path ([`kept_path`]).
fn certified<M: ErrorModel>(m: &M, read: &GraphRead, g: &Graph, band: &GraphBand, ws: &mut Workspace, floor: i32) -> Certified {
    match cert::certify(m, read.seq, g, band, ws) {
        Some(r) => {
            let stands = r.score >= floor && !edge_search(m, read.seq, g, band, ws, true) && (r.score == 0 || !copy_off_band(read.seq, g, band));
            if stands {
                #[cfg(test)]
                CERT_DECIDED.with(|c| c.set(c.get() + 1));
                Certified::Stands(r)
            } else {
                Certified::Falls
            }
        }
        None if floor >= cert::LEVEL => Certified::Falls,
        None => Certified::Open,
    }
}

/// [`decided`] for each of a site's state graphs at once (`graphs[k]`, its workspace
/// `wss[k]`, which keeps its deciding run for [`kept_path`]): every state's narrow band,
/// then the wider band of those it did not decide, then the full programme of the rest. A
/// graph laid out as an earlier one (`shares[k].layout = Some((s, p))`: state `s`'s graph, its
/// bases the same before base `p`, [`Graph::layout_until`]) takes state `s`'s band at that
/// step and the columns before that base from `s`'s run over it, where `s` runs it (the same
/// band: bands are fixed by the layout). Where `s` does not run it, or the graph is laid out
/// as no earlier one, a graph of an earlier one's frame (`shares[k].kin`, its root) takes the
/// root's band and columns the same way where the read's band over the two is equal
/// ([`Kin::bands_alike`]). A state whose band an earlier state of its frame checked in full for
/// copies off the band starts its check from that one ([`Lanes::scan_after`]). Each state's
/// score and band are its [`decided`]'s.
#[cfg(test)]
pub(crate) fn decided_states<M: ErrorModel>(m: &M, read: &GraphRead, graphs: &[&Graph], shares: &[Share], wss: &mut [Workspace]) -> Vec<(i32, Option<i64>)> {
    decided_over(m, read, &(graphs, shares), wss)
}

/// The states a read's programmes run over together ([`decided_over`]): per state, its graph
/// and what it shares with the earlier ones.
pub(crate) trait States {
    /// The states' number.
    fn count(&self) -> usize;
    /// State `i`'s graph.
    fn graph(&self, i: usize) -> &Graph;
    /// What state `i` shares with the earlier states.
    fn share(&self, i: usize) -> Share;
}

/// The graphs and their shares as two lists ([`decided_states`]).
#[cfg(test)]
impl States for (&[&Graph], &[Share]) {
    fn count(&self) -> usize {
        self.0.len()
    }
    fn graph(&self, i: usize) -> &Graph {
        self.0[i]
    }
    fn share(&self, i: usize) -> Share {
        self.1[i]
    }
}

/// [`decided_states`] over `states` read where they are (no list of their graphs and shares
/// made for the call).
pub(crate) fn decided_over<M: ErrorModel, S: States + ?Sized>(m: &M, read: &GraphRead, states: &S, wss: &mut [Workspace]) -> Vec<(i32, Option<i64>)> {
    let k = states.count();
    let mut out: Vec<Option<(i32, Option<i64>)>> = vec![None; k];
    for ws in wss.iter_mut() {
        ws.last = None;
        ws.last_cert = false;
        #[cfg(test)]
        poison(ws);
    }
    if read.seq.is_empty() {
        return vec![(0, None); k];
    }
    let planned: Vec<Planned> = (0..k).map(|i| bands(states.graph(i), read)).collect();
    // per state of a frame, whether the read's band over it is its root's (asked once, where needed)
    let mut alike: Vec<Option<bool>> = vec![None; k];
    // per state, its frame's root (itself for a root) and the stretch its bases differ from the root's in
    let root = |i: usize| states.share(i).kin.map_or(i, |kin| kin.root);
    let differs = |i: usize| states.share(i).kin.and_then(|kin| kin.bases);
    let lanes = Lanes::of(read.seq);
    // per state, whether the programme ran at this step (its arrays hold this step's band),
    // and the base its run started from
    let mut filled = vec![false; k];
    let mut began = vec![0usize; k];
    // the per-step vectors below, made once and filled again at each step
    let mut runs: Vec<bool> = Vec::with_capacity(k);
    let mut stepped: Vec<Option<std::rc::Rc<GraphBand>>> = Vec::with_capacity(k);
    let mut from: Vec<Option<(usize, usize)>> = Vec::with_capacity(k);
    let mut snap_at: Vec<Option<usize>> = Vec::with_capacity(k);
    let mut checked: Vec<Option<(std::rc::Rc<GraphBand>, Option<usize>)>> = Vec::with_capacity(k);
    // per frame root, the last state of the frame that checked its band in full at this step;
    // per such state, the state of its frame that did before it (the frame's full checks,
    // newest first)
    let mut last_full: Vec<Option<usize>> = Vec::with_capacity(k);
    let mut full_before: Vec<Option<usize>> = vec![None; k];
    // per state, the least base the running states laid out as it take over from (usize::MAX
    // for none), made at a step from the first state that needs it
    let mut least_laid: Vec<usize> = Vec::with_capacity(k);
    for step in (if read.full { 2 } else { 0 })..3 {
        // every state decided: no state runs at a later step, which then changes nothing
        #[cfg(not(test))]
        let stop = true;
        #[cfg(test)]
        let stop = !EARLY_STOP_OFF.with(std::cell::Cell::get);
        if stop && out.iter().all(Option::is_some) {
            #[cfg(test)]
            tally(&EARLY_STOPPED);
            break;
        }
        filled.fill(false);
        // a state that skips its bands runs the full programme alone
        runs.clear();
        runs.extend(out.iter().enumerate().map(|(i, o)| o.is_none() && !(step < 2 && skips_bands(states.graph(i), read))));
        // this step's band per state; a state that takes another's band has that band
        stepped.clear();
        stepped.resize(k, None);
        // a state takes at this step from one that runs it too (the state laid out alike, else
        // its frame's root where their bands are equal), and from the first base where their
        // bases differ; that state keeps its total and ends before the first base any of them
        // takes over. A state that takes from its root takes no further than the first base the
        // states laid out as it take over from it (their bases the same as its own before that
        // base, its own the same as the root's): it keeps its total and ends from where it starts
        from.clear();
        from.resize(k, None);
        least_laid.clear();
        for i in (0..k).filter(|&i| runs[i]) {
            from[i] = states.share(i).layout.filter(|&(s, _)| runs[s]).or_else(|| {
                let kin = states.share(i).kin.filter(|kin| runs[kin.root])?;
                let ok = *alike[i].get_or_insert_with(|| kin.bands_alike(states.graph(i), states.graph(kin.root), &planned[i], &planned[kin.root]));
                #[cfg(test)]
                if ok {
                    tally(&KIN_TAKEN);
                }
                // one pass over the running states after the first state that needs it: per
                // state from it on, the least base the states laid out as it take over from
                if least_laid.is_empty() {
                    least_laid.resize(k, usize::MAX);
                    for j in (i + 1..k).filter(|&j| runs[j]) {
                        if let Some((s, p)) = states.share(j).layout.filter(|&(s, _)| s >= i && s < j) {
                            least_laid[s] = least_laid[s].min(p);
                        }
                    }
                    #[cfg(test)]
                    tally_by(&LAID_LOOKED, k - i - 1);
                }
                let p = least_laid[i].min(kin.first(states.graph(i).len()));
                #[cfg(test)]
                {
                    let laid = (i + 1..k).filter_map(|j| states.share(j).layout.filter(|&(s, _)| s == i && runs[j]).map(|(_, p)| p));
                    assert_eq!(p, laid.fold(kin.first(states.graph(i).len()), usize::min), "state {i}: the least base taken over from it");
                    tally_by(&LAID_LOOKED_OLD, k - i - 1);
                }
                #[cfg(test)]
                if ok && p < kin.first(states.graph(i).len()) {
                    tally(&KIN_LOWERED);
                }
                ok.then_some((kin.root, p))
            });
        }
        snap_at.clear();
        snap_at.resize(k, None);
        for &(s, p) in from.iter().flatten() {
            snap_at[s] = Some(snap_at[s].map_or(p, |q: usize| q.min(p)));
        }
        // per state, the band it checked in full for copies off the band at this step and the
        // copy it found ([`Lanes::scan`]: its workspace keeps the check's reach and lanes)
        checked.clear();
        checked.resize(k, None);
        last_full.clear();
        last_full.resize(k, None);
        for i in 0..k {
            if !runs[i] {
                continue;
            }
            let g = states.graph(i);
            let (trim, halves) = planned[i];
            let half = (step < 2).then(|| halves[step]);
            let band = match from[i].and_then(|(s, _)| stepped[s].clone()) {
                Some(b) => b,
                None => std::rc::Rc::new(GraphBand::reading(g, read, half, trim)),
            };
            stepped[i] = Some(band.clone());
            let (head, rest) = wss.split_at_mut(i);
            let ws = &mut rest[0];
            // the certificate first on a narrow band the length changes near the read widen (past
            // the narrow band it decides few bands), where the gate lets it; the programme where
            // it leaves the band open or the rule or the gate sends the band on, and on the wider
            // band
            if step == 0 && certifies(m, g) && widened(halves[0]) && gated(read, g) {
                match certified(m, read, g, &band, ws, floor_for(BAND_SLACK, read)) {
                    Certified::Stands(r) => {
                        out[i] = Some((r.score, half));
                        ws.last = Some((band, r));
                        ws.last_cert = true;
                        continue;
                    }
                    Certified::Falls => continue,
                    Certified::Open => {}
                }
            }
            // a read with no band has the certificate first over its whole reach: a score it holds
            // is the full programme's, with its ends and paths
            if step == 2 && read.full && certifies(m, g) {
                if let Some(r) = cert::certify(m, read.seq, g, &band, ws) {
                    out[i] = Some((r.score, None));
                    ws.last = Some((band, r));
                    ws.last_cert = true;
                    continue;
                }
            }
            // columns are taken over only from a state whose programme ran at this step and kept
            // its total and ends where they are taken from: a state that took columns itself
            // started its run at a base, and keeps them only from that base on
            // (over graphs laid in copies of a zone none is: each run shares its own columns)
            let apart = g.shares_columns();
            let start = from[i]
                .filter(|_| !apart)
                .map(|(s, _)| s)
                .filter(|&s| filled[s] && snap_at[s].is_some_and(|q| q.clamp(band.v0, band.v1) >= began[s]))
                .map(|s| (&head[s], snap_at[s].unwrap_or(0)));
            #[cfg(test)]
            if from[i].is_some_and(|(s, _)| filled[s] && began[s] > band.v0) {
                tally(if start.is_some() { &CHAIN_TAKEN } else { &CHAIN_HELD });
            }
            let snap = snap_at[i].filter(|_| !apart);
            began[i] = start.map_or(band.v0, |(_, q)| q.clamp(band.v0, band.v1));
            let r = if !g.topological {
                if step < 2 {
                    run_reference::<M, true, false>(m, read.seq, g, &band, ws)
                } else {
                    run_reference::<M, false, false>(m, read.seq, g, &band, ws)
                }
            } else {
                // the edge flag carried where a band could stand on it (steps 0 and 1)
                if step < 2 {
                    run_from::<M, true>(m, read.seq, g, &band, ws, start, snap)
                } else {
                    run_from::<M, false>(m, read.seq, g, &band, ws, start, snap)
                }
            };
            filled[i] = true;
            let stands = match step {
                0 | 1 => {
                    let floor = floor_for([BAND_SLACK, WIDE_SLACK][step], read);
                    !r.clipped
                        && r.score >= floor
                        && (r.score == 0 || {
                            let off = match &lanes {
                                _ if !g.topological => copy_off_band(read.seq, g, &band),
                                None => false,
                                Some(l) => {
                                    // an earlier state of the frame that checked this band in
                                    // full: the frame's full checks, newest first
                                    let same = |j: usize| checked[j].as_ref().is_some_and(|(b, _)| std::rc::Rc::ptr_eq(b, &band));
                                    let prev = std::iter::successors(last_full[root(i)], |&j| full_before[j]).find(|&j| same(j));
                                    #[cfg(test)]
                                    {
                                        assert_eq!(prev, (0..i).rev().find(|&j| root(j) == root(i) && same(j)), "state {i}: the earlier full check of its band");
                                        let found = usize::from(prev.is_some());
                                        let looked = std::iter::successors(last_full[root(i)], |&j| full_before[j]).take_while(|&j| Some(j) != prev).count() + found;
                                        let walked = (0..i).rev().take_while(|&j| Some(j) != prev).count() + found;
                                        assert!(looked <= walked, "state {i}: the frame's full checks are among the earlier states");
                                        tally_by(&COPY_LOOKED, looked);
                                        tally_by(&COPY_LOOKED_OLD, walked);
                                    }
                                    match prev {
                                        Some(j) => {
                                            #[cfg(test)]
                                            tally(&COPY_AFTER);
                                            let hit = checked[j].as_ref().and_then(|c| c.1);
                                            l.scan_after(g, &band, &head[j].copy_reach, &head[j].copy_states, hit, hull(differs(i), differs(j)), &mut ws.copy_states)
                                        }
                                        None => {
                                            let hit = l.scan(g, &band, &mut ws.copy_reach, &mut ws.copy_states);
                                            checked[i] = Some((band.clone(), hit));
                                            full_before[i] = last_full[root(i)];
                                            last_full[root(i)] = Some(i);
                                            hit.is_some()
                                        }
                                    }
                                }
                            };
                            !off
                        })
                }
                _ => true,
            };
            if stands {
                out[i] = Some((r.score, half));
                if g.topological {
                    ws.last = Some((ws.kept_band(g, band), r));
                }
            }
        }
    }
    out.into_iter().map(|o| o.expect("the full programme decides every state")).collect()
}

/// [`score`], with the band that decided it (its half-width; None for the full
/// programme), which [`path`] traces in.
pub(crate) fn decided<M: ErrorModel>(m: &M, read: &GraphRead, g: &Graph, ws: &mut Workspace) -> (i32, Option<i64>) {
    ws.last = None;
    ws.last_cert = false;
    #[cfg(test)]
    poison(ws);
    if read.seq.is_empty() {
        return (0, None);
    }
    let (trim, halves) = bands(g, read);
    let steps = if read.full || skips_bands(g, read) { 0 } else { 2 };
    // the certificate first on the narrow band only, where the length changes near the read
    // widen it and the gate lets it; the programme past it
    let cert = certifies(m, g) && widened(halves[0]) && gated(read, g);
    for (step, (half, slack)) in halves.into_iter().zip([BAND_SLACK, WIDE_SLACK]).take(steps).enumerate() {
        let band = GraphBand::reading(g, read, Some(half), trim);
        let floor = floor_for(slack, read);
        if step == 0 && cert {
            match certified(m, read, g, &band, ws, floor) {
                Certified::Stands(r) => {
                    ws.last = Some((std::rc::Rc::new(band), r));
                    ws.last_cert = true;
                    return (r.score, Some(half));
                }
                Certified::Falls => continue,
                Certified::Open => {}
            }
        }
        let r = if g.topological { run_tracked(m, read.seq, g, &band, ws, floor) } else { run_reference::<M, true, false>(m, read.seq, g, &band, ws) };
        if !r.clipped && r.score >= floor && (r.score == 0 || !copy_off_band(read.seq, g, &band)) {
            if g.topological {
                ws.last = Some((ws.kept_band(g, std::rc::Rc::new(band)), r));
            }
            return (r.score, Some(half));
        }
    }
    let full = GraphBand::reading(g, read, None, trim);
    let r = if g.topological { run::<M, false>(m, read.seq, g, &full, ws) } else { run_reference::<M, false, false>(m, read.seq, g, &full, ws) };
    if g.topological {
        ws.last = Some((ws.kept_band(g, std::rc::Rc::new(full)), r));
    }
    (r.score, None)
}

/// Tests only: the full programme over the read's reach (the last of [`decided`]'s steps,
/// what its bands stand for).
#[cfg(test)]
pub(crate) fn reach_score<M: ErrorModel>(m: &M, read: &GraphRead, g: &Graph) -> i32 {
    if read.seq.is_empty() {
        return 0;
    }
    let (trim, _) = bands(g, read);
    let full = GraphBand::reading(g, read, None, trim);
    let mut ws = Workspace::default();
    if g.topological {
        run::<M, false>(m, read.seq, g, &full, &mut ws).score
    } else {
        run_reference::<M, false, false>(m, read.seq, g, &full, &mut ws).score
    }
}

/// The best path of the read in a graph: its score and the rows whose alleles it takes.
#[derive(Debug, Clone)]
pub(crate) struct GraphPath {
    pub(crate) score: i32,
    pub(crate) rows: Vec<usize>,
    /// The copy of a zone the path runs through ([`Segment::copy`]); 0 for none.
    pub(crate) copy: u32,
    /// The least and greatest reference coordinate of the bases it visits (`i64::MAX` and
    /// `i64::MIN` for none; [`Graph::reach_of`]): the stretch of the window it spans.
    pub(crate) reach: (i64, i64),
}

/// Tests only: the read's best path in `g` traced back from the values `ws` still holds from
/// [`decided`] on this read and graph (its band and run, the band `half`): the programme
/// [`path`] would run again holds the same values. Where `ws` holds none (an empty read, a
/// graph not laid out in order), [`path`] runs it. A read's scoring traces only the states a
/// call can be examined on, with their steps ([`kept_path_steps`]).
#[cfg(test)]
pub(crate) fn kept_path<M: ErrorModel>(m: &M, read: &GraphRead, g: &Graph, half: Option<i64>, ws: &Workspace) -> GraphPath {
    match &ws.last {
        Some((band, r)) => ws.kept_traceback(m, read.seq, g, band, *r, None),
        None => path(m, read, g, half, &mut Workspace::default()),
    }
}

/// [`kept_path`], and the same path read base by read base ([`PathSteps`]), from one walk
/// back: the path's moves are read off the same cells either way. The steps are None where
/// `ws` keeps no run (an empty read, a graph not laid out in order), where [`path`] runs
/// the programme again for the path.
pub(crate) fn kept_path_steps<M: ErrorModel>(m: &M, read: &GraphRead, g: &Graph, half: Option<i64>, ws: &Workspace) -> (GraphPath, Option<PathSteps>) {
    match &ws.last {
        Some((band, r)) => {
            let n = read.seq.len();
            let mut steps = PathSteps { score: r.score, steps: vec![Step::LeftOver; n], skipped_after: vec![0u32; n] };
            let p = ws.kept_traceback(m, read.seq, g, band, *r, Some(&mut steps));
            (p, Some(steps))
        }
        None => (path(m, read, g, half, &mut Workspace::default()), None),
    }
}

/// Workspaces for `k` programmes (one per state of a site), reused across reads on this
/// thread: their arrays only grow.
pub(crate) fn with_workspaces<R>(k: usize, f: impl FnOnce(&mut [Workspace]) -> R) -> R {
    // taken out for the call (a call inside it starts a pool of its own)
    let mut pool = POOL.with(|p| std::mem::take(&mut *p.borrow_mut()));
    if pool.len() < k {
        pool.resize_with(k, Workspace::default);
    }
    let out = f(&mut pool[..k]);
    POOL.with(|p| *p.borrow_mut() = pool);
    out
}

/// The read's best path in `g`, traced back in the band [`decided`] chose (`half`).
pub(crate) fn path<M: ErrorModel>(m: &M, read: &GraphRead, g: &Graph, half: Option<i64>, ws: &mut Workspace) -> GraphPath {
    // the run below takes the cells the kept band is read through
    ws.last = None;
    if read.seq.is_empty() {
        return GraphPath { score: 0, rows: Vec::new(), copy: 0, reach: (i64::MAX, i64::MIN) };
    }
    let (trim, _) = bands(g, read);
    let band = GraphBand::reading(g, read, half, trim);
    if !g.topological {
        let r = run_reference::<M, false, true>(m, read.seq, g, &band, ws);
        return traceback_reference(g, &band, ws, r);
    }
    let r = run::<M, false>(m, read.seq, g, &band, ws);
    let band = ws.kept_band(g, std::rc::Rc::new(band));
    traceback(m, read.seq, g, &band, ws, r, None)
}

/// Whether the read scores `least` or more in `g` by the full programme over its reach, whatever
/// band it has: on the certificate where that holds such a score ([`cert`]), else on the programme.
pub(crate) fn fits_in_full<M: ErrorModel>(m: &M, read: &GraphRead, g: &Graph, least: i32, ws: &mut Workspace) -> bool {
    ws.last = None;
    ws.last_cert = false;
    if read.seq.is_empty() {
        return least <= 0;
    }
    let band = GraphBand::reading(g, read, None, bands(g, read).0);
    let score = if least >= cert::LEVEL && certifies(m, g) {
        cert::certify(m, read.seq, g, &band, ws).map(|r| r.score)
    } else if g.topological {
        Some(run::<M, false>(m, read.seq, g, &band, ws).score)
    } else {
        Some(run_reference::<M, false, false>(m, read.seq, g, &band, ws).score)
    };
    score.is_some_and(|s| s >= least)
}

/// The rows on every best path of the read through `g`, as the bits `bit` names them by (rows with
/// one bit are one change; None: not asked for): beside any choice of `g`'s rows that leaves such a
/// change out, the read fits worse than `best`, its score through `g`. By the full programme, so a
/// best path no band holds is counted; None (nothing known) where that scores better than the band
/// that gave `best`, and for a graph not laid out in order.
///
/// The best paths are walked back from every cell that ends one, through every source that ties
/// (as [`edge_walk`]), a cell only after all that lead to it (by row, then base, the aligned value
/// first): it holds the changes on every way there. A path can start at a cell as good as it goes
/// on from there, so both count.
pub(crate) fn on_every_best_path<M: ErrorModel>(m: &M, read: &GraphRead, g: &Graph, best: i32, bit: impl Fn(usize) -> Option<u32>, ws: &mut Workspace) -> Option<u64> {
    if !g.topological {
        return None;
    }
    if read.seq.is_empty() {
        return Some(0);
    }
    let seq = read.seq;
    let band = GraphBand::reading(g, read, None, bands(g, read).0);
    // a best score the certificate holds is found on it, a best path's cells with it
    let by_cert = best >= cert::LEVEL && certifies(m, g);
    let r = if by_cert { cert::certify(m, seq, g, &band, ws)? } else { run::<M, false>(m, seq, g, &band, ws) };
    if r.score != best {
        return None;
    }
    // a read best left over whole takes no row
    if r.end.is_none() {
        return Some(0);
    }
    Some(if by_cert {
        always_on(m, read.seq, g, &band, &ws.lead, &ws.cert, &ws.ends, bit)
    } else {
        let band = ws.kept_band(g, std::rc::Rc::new(band));
        always_on(m, read.seq, g, &band, &ws.lead, &ws.arrays(), &ws.ends, bit)
    })
}

/// The rows on every path of `read` back from its best ends `ends` over a run's cells
/// ([`on_every_best_path`]).
#[allow(clippy::too_many_arguments)]
fn always_on<M: ErrorModel, C: Cells>(m: &M, seq: &[u8], g: &Graph, band: &GraphBand, lead: &[i32], cells: &C, ends: &[(u32, u32)], bit: impl Fn(usize) -> Option<u32>) -> u64 {
    let (open, ext) = (m.gap_open(), m.gap_extend());
    let taken = |v: u32| g.segment_of(v as usize).row.and_then(&bit).filter(|&b| b < 64).map_or(0, |b| 1u64 << b);
    let mut open_cells: BTreeMap<(u32, u32, u8), u64> = BTreeMap::new();
    fn reach(open_cells: &mut BTreeMap<(u32, u32, u8), u64>, cell: (u32, u32, u8), held: u64) {
        open_cells.entry(cell).and_modify(|h| *h &= held).or_insert(held);
    }
    for &(i, v) in ends {
        reach(&mut open_cells, (i, v, EDGE_D), 0);
    }
    let mut always = u64::MAX;
    while let Some(((i, v, kind), held)) = open_cells.pop_last() {
        let c = sources_in(m, seq, g, band, lead, cells, v as usize, i);
        match kind {
            EDGE_D => {
                let held = held | taken(v);
                if c.diag <= lead[i as usize - 1] {
                    always &= held;
                }
                if c.from_a {
                    for &u in g.preds(v as usize) {
                        if band.cell(u as usize, i - 1).is_some_and(|x| cells.a(u as usize, i - 1, x) == c.diag) {
                            reach(&mut open_cells, (i - 1, u, EDGE_A), held);
                        }
                    }
                }
            }
            EDGE_E => {
                let held = held | taken(v);
                for &u in g.preds(v as usize) {
                    if let Some(x) = band.cell(u as usize, i) {
                        if cells.a(u as usize, i, x) - open == c.en {
                            reach(&mut open_cells, (i, u, EDGE_A), held);
                        }
                        if cells.e(u as usize, i, x) - ext == c.en {
                            reach(&mut open_cells, (i, u, EDGE_E), held);
                        }
                    }
                }
            }
            EDGE_F => {
                if c.fo == c.f {
                    reach(&mut open_cells, (i - 1, v, EDGE_A), held);
                }
                if c.fe == c.f {
                    reach(&mut open_cells, (i - 1, v, EDGE_F), held);
                }
            }
            _ => {
                for (value, kind) in [(c.d, EDGE_D), (c.en, EDGE_E), (c.f, EDGE_F)] {
                    if value == c.a {
                        reach(&mut open_cells, (i, v, kind), held);
                    }
                }
            }
        }
    }
    always
}

/// The best path back from its end, each cell's move read back from the programme's arrays
/// ([`sources_at`]) as the reference programme's directions hold it: D extends an aligned path
/// from the first predecessor reaching the diagonal, else starts there; A is D where they
/// are equal, else E, else F; E extends a deletion where the first predecessor reaching it
/// does so by more than by opening one; F extends an insertion where that beats opening one.
/// Each cell's sources are read once: A does not move, so the move it picks is taken in the
/// same pass; the diagonal's first predecessor is found with the diagonal
/// ([`greatest_and_first`]). Where `steps` is given (every read base left over, nothing
/// skipped), the walk also writes what the path does with each read base it passes
/// ([`PathSteps`]).
fn traceback<M: ErrorModel>(m: &M, read: &[u8], g: &Graph, band: &GraphBand, ws: &Workspace, r: GraphRun, mut steps: Option<&mut PathSteps>) -> GraphPath {
    let (open, ext) = (m.gap_open(), m.gap_extend());
    let Some((mut i, mut v)) = r.end else {
        return GraphPath { score: r.score, rows: Vec::new(), copy: 0, reach: (i64::MAX, i64::MIN) };
    };
    // the bases visited: the thread's scratch, cleared for this walk
    VISITED.with_borrow_mut(|visited| {
        visited.clear();
        // states: 0 D, 1 A, 2 E, 3 F
        let mut state = 0u8;
        while i > 0 {
            if band.cell(v as usize, i).is_none() {
                break;
            }
            // the cell's diagonal and the first predecessor reaching it, in one pass
            let (diag, first) = if i >= 2 { greatest_and_first(g.preds(v as usize).iter().filter_map(|&u| band.cell(u as usize, i - 1).map(|x| (u, value(ws.a[x]))))) } else { (NEG, None) };
            let c = sources_at(m, read, g, band, ws, v as usize, i, diag);
            if state == 1 {
                // A moves nowhere: D, E or F goes on from the same cell, with the same sources
                state = if c.d == c.a {
                    0
                } else if c.en == c.a {
                    2
                } else {
                    3
                };
            }
            match state {
                0 => {
                    visited.push(v);
                    if let Some(s) = steps.as_deref_mut() {
                        s.steps[i as usize - 1] = Step::At(v);
                    }
                    if !c.from_a || i == 1 {
                        break;
                    }
                    let Some(u) = first else { break };
                    v = u;
                    i -= 1;
                    state = 1;
                }
                2 => {
                    visited.push(v);
                    // graph base v skipped after read base i - 1
                    if let Some(s) = steps.as_deref_mut() {
                        s.skipped_after[i as usize - 1] += 1;
                    }
                    // the first predecessor reaching the deletion, and whether it extends one
                    let first = g.preds(v as usize).iter().copied().find_map(|u| {
                        let x = band.cell(u as usize, i)?;
                        let (eo, ee) = (value(ws.a[x]) - open, value(ws.e[x]) - ext);
                        (eo.max(ee) == c.en).then_some((u, ee > eo))
                    });
                    let Some((u, extends)) = first else { break };
                    state = if extends { 2 } else { 1 };
                    v = u;
                }
                _ => {
                    if let Some(s) = steps.as_deref_mut() {
                        s.steps[i as usize - 1] = Step::Inserted;
                    }
                    state = if c.fe > c.fo { 3 } else { 1 };
                    i -= 1;
                }
            }
        }
        let mut rows: Vec<usize> = visited.iter().filter_map(|&v| g.segment_of(v as usize).row).collect();
        rows.sort_unstable();
        rows.dedup();
        let copy = visited.iter().map(|&v| g.segment_of(v as usize).copy).find(|&c| c != 0).unwrap_or(0);
        let reach = g.reach_of(visited);
        GraphPath { score: r.score, rows, copy, reach }
    })
}

/// [`traceback`] over `cells` (the read's leftover costs `lead`): the certificate's bands' walk.
#[allow(clippy::too_many_arguments)]
fn traceback_in<M: ErrorModel, C: Cells>(m: &M, read: &[u8], g: &Graph, band: &GraphBand, lead: &[i32], cells: &C, r: GraphRun, mut steps: Option<&mut PathSteps>) -> GraphPath {
    let (open, ext) = (m.gap_open(), m.gap_extend());
    let Some((mut i, mut v)) = r.end else {
        return GraphPath { score: r.score, rows: Vec::new(), copy: 0, reach: (i64::MAX, i64::MIN) };
    };
    // the bases visited: the thread's scratch, cleared for this walk
    VISITED.with_borrow_mut(|visited| {
        visited.clear();
        // states: 0 D, 1 A, 2 E, 3 F
        let mut state = 0u8;
        while i > 0 {
            if band.cell(v as usize, i).is_none() {
                break;
            }
            // the cell's diagonal and the first predecessor reaching it, in one pass
            let (diag, first) = if i >= 2 { greatest_and_first(g.preds(v as usize).iter().filter_map(|&u| band.cell(u as usize, i - 1).map(|x| (u, cells.a(u as usize, i - 1, x))))) } else { (NEG, None) };
            let c = sources_in_at(m, read, g, band, lead, cells, v as usize, i, diag);
            if state == 1 {
                // A moves nowhere: D, E or F goes on from the same cell, with the same sources
                state = if c.d == c.a {
                    0
                } else if c.en == c.a {
                    2
                } else {
                    3
                };
            }
            match state {
                0 => {
                    visited.push(v);
                    if let Some(s) = steps.as_deref_mut() {
                        s.steps[i as usize - 1] = Step::At(v);
                    }
                    if !c.from_a || i == 1 {
                        break;
                    }
                    let Some(u) = first else { break };
                    v = u;
                    i -= 1;
                    state = 1;
                }
                2 => {
                    visited.push(v);
                    // graph base v skipped after read base i - 1
                    if let Some(s) = steps.as_deref_mut() {
                        s.skipped_after[i as usize - 1] += 1;
                    }
                    // the first predecessor reaching the deletion, and whether it extends one
                    let first = g.preds(v as usize).iter().copied().find_map(|u| {
                        let x = band.cell(u as usize, i)?;
                        let (eo, ee) = (cells.a(u as usize, i, x) - open, cells.e(u as usize, i, x) - ext);
                        (eo.max(ee) == c.en).then_some((u, ee > eo))
                    });
                    let Some((u, extends)) = first else { break };
                    state = if extends { 2 } else { 1 };
                    v = u;
                }
                _ => {
                    if let Some(s) = steps.as_deref_mut() {
                        s.steps[i as usize - 1] = Step::Inserted;
                    }
                    state = if c.fe > c.fo { 3 } else { 1 };
                    i -= 1;
                }
            }
        }
        let mut rows: Vec<usize> = visited.iter().filter_map(|&v| g.segment_of(v as usize).row).collect();
        rows.sort_unstable();
        rows.dedup();
        let copy = visited.iter().map(|&v| g.segment_of(v as usize).copy).find(|&c| c != 0).unwrap_or(0);
        let reach = g.reach_of(visited);
        GraphPath { score: r.score, rows, copy, reach }
    })
}

/// What a read's best path does with each of its bases: aligned to a graph base, inserted, or
/// left over at an end; and the graph bases it skips right after each (a deletion). The
/// read's call is examined on this alignment ([`Site::alignment_on_path_in`]).
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct PathSteps {
    pub(crate) score: i32,
    pub(crate) steps: Vec<Step>,
    pub(crate) skipped_after: Vec<u32>,
}

/// One read base's step on a path.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Step {
    At(u32),
    Inserted,
    LeftOver,
}

/// The traceback over the reference programme's directions.
fn traceback_reference(g: &Graph, band: &GraphBand, ws: &Workspace, r: GraphRun) -> GraphPath {
    let mut visited: Vec<u32> = Vec::new();
    let Some((mut i, mut v)) = r.end else {
        return GraphPath { score: r.score, rows: Vec::new(), copy: 0, reach: (i64::MAX, i64::MIN) };
    };
    // states: 0 D, 1 A, 2 E, 3 F
    let mut state = 0u8;
    while i > 0 {
        let Some(idx) = band.cell(v as usize, i) else { break };
        let dir = ws.dir[idx];
        match state {
            0 => {
                visited.push(v);
                if dir & D_START != 0 || i == 1 {
                    break;
                }
                v = g.preds(v as usize)[ws.dpred[idx] as usize];
                i -= 1;
                state = 1;
            }
            1 => {
                state = match dir & 3 {
                    0 => 0,
                    FROM_E => 2,
                    _ => 3,
                }
            }
            2 => {
                visited.push(v);
                state = if dir & E_EXT != 0 { 2 } else { 1 };
                v = g.preds(v as usize)[ws.epred[idx] as usize];
            }
            _ => {
                state = if dir & F_EXT != 0 { 3 } else { 1 };
                i -= 1;
            }
        }
    }
    let mut rows: Vec<usize> = visited.iter().filter_map(|&v| g.segment_of(v as usize).row).collect();
    rows.sort_unstable();
    rows.dedup();
    let copy = visited.iter().map(|&v| g.segment_of(v as usize).copy).find(|&c| c != 0).unwrap_or(0);
    let reach = g.reach_of(&visited);
    GraphPath { score: r.score, rows, copy, reach }
}

/// The full programme over every base of the graph, scores only (for tests).
#[cfg(test)]
pub(crate) fn full_score<M: ErrorModel>(m: &M, read: &[u8], g: &Graph) -> i32 {
    let rp: Vec<i64> = vec![0; read.len()];
    let full = GraphBand::new(g, &rp, None, (i64::MIN / 4, i64::MAX / 4));
    run::<M, false>(m, read, g, &full, &mut Workspace::default()).score
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;

    #[test]
    fn a_threads_work_space_counts_the_bands_its_workspaces_keep() {
        // A read's programmes leave each state's deciding band in its workspace (`last`), its
        // path traced back from it; the bands stay in the thread's pool with the arrays, and
        // the work space the budget counts holds them, a band states laid out alike share once.
        use super::super::haplotypes::tests::{random_seq, site};
        use super::super::haplotypes::{ReadView, Row};
        use rust_htslib::bam::record::Cigar;
        free_pool();
        let c = random_seq(600, 51);
        let x = Row::new(300, &c[300..301], if c[300] == b'A' { b"C" } else { b"A" });
        let s = site(&c, &x, &[], 100);
        let read = ReadView::new(&c[250..350], &[30; 100], 250, &[Cigar::Match(100)], (0, 100), 20).unwrap();
        let gr = s.graph_read(&read);
        let graphs: Vec<&Graph> = s.graphs.iter().map(|g| &g.graph).collect();
        let shares: Vec<Share> = s.graphs.iter().map(|g| g.share).collect();
        with_workspaces(graphs.len(), |wss| decided_states(&ShortReads, &gr, &graphs, &shares, wss));
        let (arrays, bands) = POOL.with(|p| {
            let pool = p.borrow();
            let mut seen: Vec<*const GraphBand> = Vec::new();
            let mut bands = 0;
            for ws in pool.iter() {
                if let Some((b, _)) = &ws.last {
                    if !seen.contains(&std::rc::Rc::as_ptr(b)) {
                        seen.push(std::rc::Rc::as_ptr(b));
                        bands += (b.lo.capacity() + b.hi.capacity() + b.off.capacity()) * 4 + std::mem::size_of::<GraphBand>();
                    }
                }
            }
            (pool.iter().map(Workspace::heap_bytes).sum::<usize>(), bands)
        });
        assert!(bands > 0, "the workspaces keep their bands");
        assert_eq!(pool_bytes(), arrays + bands, "the work space counted, against the arrays and bands the pool holds");
    }

    #[test]
    fn a_substitutions_state_takes_refs_band_at_a_site_the_judge_builds() {
        // a site the judge builds for an SNV: X's graph is in the frame of REF's (which is not
        // cut at X's span), so a read over X takes REF's band and the columns before X's base,
        // and each state decides as it does alone
        use super::super::haplotypes::tests::{random_seq, site};
        use super::super::haplotypes::{ReadView, Row};
        use rust_htslib::bam::record::Cigar;
        let c = random_seq(600, 51);
        let x = Row::new(300, &c[300..301], if c[300] == b'A' { b"C" } else { b"A" });
        let s = site(&c, &x, &[], 100);
        assert_eq!(s.graphs[1].share.kin.map(|k| k.root), Some(0), "X's frame root is REF's graph");
        assert_eq!(s.graphs[1].share.layout, None, "X's graph is not laid out as REF's");
        let read = ReadView::new(&c[250..350], &[30; 100], 250, &[Cigar::Match(100)], (0, 100), 20).unwrap();
        let gr = s.graph_read(&read);
        let graphs: Vec<&Graph> = s.graphs.iter().map(|g| &g.graph).collect();
        let shares: Vec<Share> = s.graphs.iter().map(|g| g.share).collect();
        let taken = KIN_TAKEN.with(std::cell::Cell::get);
        // the band each state decided on (its workspace keeps it), and whether REF and X keep
        // the same band itself: an equal band built again would pass every other check here
        let (all, one_band) = with_workspaces(graphs.len(), |wss| {
            let all = decided_states(&ShortReads, &gr, &graphs, &shares, wss);
            let kept = |ws: &Workspace| ws.last.as_ref().map(|(b, _)| std::rc::Rc::clone(b));
            let one = matches!((kept(&wss[0]), kept(&wss[1])), (Some(a), Some(b)) if std::rc::Rc::ptr_eq(&a, &b));
            (all, one)
        });
        assert!(KIN_TAKEN.with(std::cell::Cell::get) > taken, "X's band over the read is REF's");
        assert_eq!(all[0].1, all[1].1, "REF and X decide on the same step's band");
        assert!(one_band, "X decides on REF's band itself, not on an equal band built again");
        for (k, g) in graphs.iter().enumerate() {
            let mut ws = Workspace::default();
            assert_eq!(all[k], decided(&ShortReads, &gr, g, &mut ws), "state {k}");
        }
    }

    /// Links of states laid out alike alone (no frame links), as [`decided_states`] takes them.
    fn laid_out(layouts: &[Option<(usize, usize)>]) -> Vec<Share> {
        layouts.iter().map(|&layout| Share { layout, kin: None }).collect()
    }

    fn linear(seq: &[u8]) -> Graph {
        let mut b = GraphBuilder::default();
        b.segment(None, (0, seq.len() as i64), seq.to_vec());
        b.finish()
    }

    #[test]
    fn a_linear_graph_scores_as_the_linear_scorer() {
        for (read, hap) in [
            (&b"GGATCC"[..], &b"AAAGGATCCTTT"[..]),
            (b"GGTTCC", b"AAAGGATCCTTT"),
            (b"CTAGGATCCTGA", b"TTCTAGGTCCTGATT"),
            (b"CTAGGTCCTGA", b"TTCTAGGATTCCTGATT"),
            (b"TTTGG", b"AAATTT"),
            (b"NNNNNNAAAT", b"AAATTT"),
        ] {
            assert_eq!(full_score(&ShortReads, read, &linear(hap)), score::full_score(read, hap), "{read:?} in {hap:?}");
        }
    }

    #[test]
    fn a_bubble_scores_the_best_of_its_two_paths() {
        // AAAC[G|T]TTTA: a read with G or with T fits exactly; one with A mismatches once.
        let mut b = GraphBuilder::default();
        let l = b.segment(None, (0, 4), b"AAAC".to_vec());
        let g = b.segment(None, (4, 5), b"G".to_vec());
        let t = b.segment(Some(1), (4, 5), b"T".to_vec());
        let r = b.segment(None, (5, 9), b"TTTA".to_vec());
        for s in [g, t] {
            b.edge(l, s);
            b.edge(s, r);
        }
        let gr = b.finish();
        assert_eq!(full_score(&ShortReads, b"AACGTTT", &gr), 0);
        assert_eq!(full_score(&ShortReads, b"AACTTTT", &gr), 0);
        assert_eq!(full_score(&ShortReads, b"AACATTT", &gr), score::MISMATCH);
    }

    /// 30 bases of reference with a zone over `[10, 20)` laid out twice, as a masks zone is per
    /// set of listed changes (row 7): copy `a` (that change taken) masks the base at 13, copy
    /// `b` (none) masks the base at 17. Returns the graph, the reference, and the copies.
    fn two_copies_of_a_zone() -> (Graph, Vec<u8>, u32, u32) {
        let reference = b"ACGTTGCAACGTGACCTAGTCAGGTACCATGC".to_vec();
        let mut b = GraphBuilder::default();
        let head = b.segment(None, (0, 10), reference[0..10].to_vec());
        let a = b.copy(vec![7]);
        let none = b.copy(Vec::new());
        assert_ne!((a, none), (0, 0), "a zone's copy of no change is not copy 0");
        let mut zone = |copy: u32, wild: usize| {
            let mut bases = reference[10..20].to_vec();
            bases[wild - 10] = WILD;
            b.segment_in(None, (10, 20), bases, copy)
        };
        let (za, zb) = (zone(a, 13), zone(none, 17));
        let tail = b.segment(None, (20, 30), reference[20..30].to_vec());
        for z in [za, zb] {
            b.edge(head, z);
            b.edge(z, tail);
        }
        (b.finish(), reference, a, none)
    }

    #[test]
    fn a_read_held_to_one_copy_of_a_zone_is_scored_on_its_masks_alone() {
        let (g, reference, a, none) = two_copies_of_a_zone();
        // the reference from 4 to 26 with a mismatch at 13 (masked in copy a) or at 17 (in copy none)
        let read_with = |at: usize| {
            let mut r = reference[4..26].to_vec();
            r[at - 4] = *b"ACGT".iter().find(|&&b| b != r[at - 4]).unwrap();
            r
        };
        let rp: Vec<i64> = (4..26).collect();
        let held = |read: &[u8], lies_in: Option<(Vec<usize>, Vec<usize>)>| {
            let gr = GraphRead { seq: read, rp: rp.clone(), span: (4, 26), free_shift: 0, full: false, long: true, lies_in };
            let mut ws = Workspace::default();
            let (score, half) = decided(&ShortReads, &gr, &g, &mut ws);
            let p = path(&ShortReads, &gr, &g, half, &mut Workspace::default());
            assert_eq!(p.score, score, "the traced path scores the score");
            // the same score from the cell programme, over the full band
            let band = GraphBand::reading(&g, &gr, None, bands(&g, &gr).0);
            assert_eq!(run_reference::<ShortReads, false, false>(&ShortReads, read, &g, &band, &mut Workspace::default()).score, run::<ShortReads, false>(&ShortReads, read, &g, &band, &mut Workspace::default()).score);
            (score, p.copy)
        };
        let (at13, at17) = (read_with(13), read_with(17));
        // free to take either copy, a read takes the one that masks its mismatch
        assert_eq!(held(&at13, None), (0, a));
        assert_eq!(held(&at17, None), (0, none));
        // held to the copy of the change it carries, it is scored on that copy's masks
        assert_eq!(held(&at13, Some((vec![7], Vec::new()))), (0, a));
        assert_eq!(held(&at17, Some((vec![7], Vec::new()))), (score::MISMATCH, a));
        // held to the copy of none, on that copy's
        assert_eq!(held(&at13, Some((Vec::new(), Vec::new()))), (score::MISMATCH, none));
        assert_eq!(held(&at17, Some((Vec::new(), Vec::new()))), (0, none));
        // spanning the change without carrying it, either copy
        assert_eq!(held(&at13, Some((Vec::new(), vec![7]))), (0, a));
        assert_eq!(held(&at17, Some((Vec::new(), vec![7]))), (0, none));
        // carrying a change this graph holds no copy of (row 9), a read is on the copy of none:
        // the copy laid for a change it neither carries nor spans (row 7) is barred
        assert_eq!(held(&at13, Some((vec![9], Vec::new()))), (score::MISMATCH, none));
        assert_eq!(g.barring(&[9], &[]), vec![false, true, false]);
    }

    #[test]
    fn graphs_laid_for_other_copies_of_a_zone_share_no_columns() {
        // A state reuses another state's band, and with it the copies a read is barred from.
        // Two graphs with the same segments, edges and bases whose copies are laid for other
        // changes, or tagged otherwise, bar other bases: the band of one is not the other's.
        let (g, _, _, _) = two_copies_of_a_zone();
        assert_eq!(g.layout_until(&g.clone()), Some(g.len()), "a graph laid out as itself");
        let mut other = g.clone();
        other.copy_sets[1] = vec![8];
        assert_eq!(g.layout_until(&other), None, "the first copy laid for another change");
        let mut swapped = g.clone();
        for s in swapped.segments.iter_mut().filter(|s| s.copy != 0) {
            s.copy = 3 - s.copy;
        }
        assert_eq!(g.layout_until(&swapped), None, "the copies tagged the other way round");
    }

    /// Deterministic pseudo-random numbers (xorshift), `0..n`.
    fn roll(state: &mut u64, n: u64) -> u64 {
        *state ^= *state << 13;
        *state ^= *state >> 7;
        *state ^= *state << 17;
        *state % n.max(1)
    }

    fn base(st: &mut u64) -> u8 {
        if roll(st, 20) == 0 {
            WILD
        } else {
            b"ACGT"[roll(st, 4) as usize]
        }
    }

    /// A random sequence graph as a site lays one out: a reference of up to 90 bases (some
    /// masked) cut where the rows' spans start and end, a segment per row's allele (an SNV,
    /// an MNV, an insertion, a deletion to an anchor, an empty allele, rows overlapping one
    /// another), each joined to the segments ending where it starts and starting where it
    /// ends; a repeat now and then, so copies of a read's bases lie off its band.
    fn random_graph(st: &mut u64) -> Graph {
        random_graph_of(st, 90, 7)
    }

    /// [`random_graph`] up to `max_len` bases and `max_rows` rows.
    fn random_graph_of(st: &mut u64, max_len: u64, max_rows: u64) -> Graph {
        let (reference, rows) = random_parts(st, max_len, max_rows);
        graph_of_parts(&reference, &rows, None)
    }

    /// The reference and the rows (span, allele) of a [`random_graph_of`].
    #[allow(clippy::type_complexity)]
    fn random_parts(st: &mut u64, max_len: u64, max_rows: u64) -> (Vec<u8>, Vec<((i64, i64), Vec<u8>)>) {
        let len = 4 + roll(st, max_len - 3) as i64;
        let unit: Vec<u8> = (0..1 + roll(st, 4)).map(|_| base(st)).collect();
        let repeat = roll(st, 3) == 0;
        let reference: Vec<u8> = (0..len).map(|i| if repeat { unit[i as usize % unit.len()] } else { base(st) }).collect();
        let mut rows: Vec<((i64, i64), Vec<u8>)> = Vec::new();
        for _ in 0..roll(st, max_rows) {
            let s = roll(st, len as u64) as i64;
            let e = (s + 1 + roll(st, 4) as i64).min(len);
            let alt: Vec<u8> = (0..roll(st, 7)).map(|_| base(st)).collect();
            rows.push(((s, e), alt));
        }
        (reference, rows)
    }

    /// The graph of `reference` and `rows` ([`random_parts`]), row `without` left out: the
    /// reference is cut where that row's span starts and ends all the same.
    fn graph_of_parts(reference: &[u8], rows: &[((i64, i64), Vec<u8>)], without: Option<usize>) -> Graph {
        let len = reference.len() as i64;
        let mut cuts: Vec<i64> = vec![0, len];
        for ((s, e), _) in rows {
            cuts.push(*s);
            cuts.push(*e);
        }
        cuts.sort_unstable();
        cuts.dedup();
        let mut b = GraphBuilder::default();
        let mut starting: Vec<(i64, usize)> = Vec::new();
        let mut ending: Vec<(i64, usize)> = Vec::new();
        for w in cuts.windows(2) {
            let id = b.segment(None, (w[0], w[1]), reference[w[0] as usize..w[1] as usize].to_vec());
            starting.push((w[0], id));
            ending.push((w[1], id));
        }
        for (r, ((s, e), alt)) in rows.iter().enumerate().filter(|&(r, _)| Some(r) != without) {
            let id = b.segment(Some(r), (*s, *e), alt.clone());
            starting.push((*s, id));
            ending.push((*e, id));
        }
        for &(p, x) in &ending {
            for &(q, y) in &starting {
                if p == q && p < len && x != y {
                    b.edge(x, y);
                }
            }
        }
        b.finish()
    }

    /// A random read over `g`: a path's bases from a random start, mutated (substitutions,
    /// indels, masked bases, a junk end), and each base's aligned position (the path's
    /// coordinates, shifted at random, made non-decreasing).
    fn random_read(g: &Graph, st: &mut u64) -> (Vec<u8>, Vec<i64>) {
        random_read_of(g, st, 60)
    }

    /// [`random_read`] of up to `max_take` path bases.
    fn random_read_of(g: &Graph, st: &mut u64, max_take: u64) -> (Vec<u8>, Vec<i64>) {
        let mut path: Vec<usize> = Vec::new();
        let starts: Vec<usize> = (0..g.len()).filter(|&v| g.preds(v).is_empty()).collect();
        let mut v = if starts.is_empty() || roll(st, 4) == 0 { roll(st, g.len() as u64) as usize } else { starts[roll(st, starts.len() as u64) as usize] };
        loop {
            path.push(v);
            let next = g.succs(v);
            if next.is_empty() || path.len() > 2000 {
                break;
            }
            v = next[roll(st, next.len() as u64) as usize] as usize;
        }
        let from = roll(st, path.len() as u64) as usize;
        let take = (1 + roll(st, max_take) as usize).min(path.len() - from);
        let (mut seq, mut rp): (Vec<u8>, Vec<i64>) = (Vec::new(), Vec::new());
        let shift = roll(st, 9) as i64 - 4;
        for &v in &path[from..from + take] {
            match roll(st, 30) {
                0 => {}
                1 => {
                    seq.push(base(st));
                    rp.push(g.coord[v] + shift);
                    seq.push(g.bases[v]);
                    rp.push(g.coord[v] + shift);
                }
                2 | 3 => {
                    seq.push(b"ACGT"[roll(st, 4) as usize]);
                    rp.push(g.coord[v] + shift);
                }
                4 => {
                    seq.push(WILD);
                    rp.push(g.coord[v] + shift);
                }
                _ => {
                    seq.push(if g.bases[v] == WILD { b"ACGT"[roll(st, 4) as usize] } else { g.bases[v] });
                    rp.push(g.coord[v] + shift);
                }
            }
        }
        if roll(st, 5) == 0 {
            for _ in 0..1 + roll(st, 8) {
                seq.push(b"ACGT"[roll(st, 4) as usize]);
                rp.push(rp.last().copied().unwrap_or(0) + 1);
            }
        }
        if seq.is_empty() {
            seq.push(b'A');
            rp.push(0);
        }
        if roll(st, 6) == 0 {
            let at = roll(st, 100) as i64 - 10;
            rp = (0..seq.len() as i64).map(|i| at + i).collect();
        }
        let mut last = i64::MIN;
        for p in rp.iter_mut() {
            last = last.max(*p);
            *p = last;
        }
        (seq, rp)
    }

    /// Both programmes over one band, every output compared: the score, its end and the edge
    /// flag (searched for, and carried through every cell), A and E per cell, and the best
    /// path traced back (read back from the values, and from the directions).
    fn same_run(read: &[u8], g: &Graph, band: &GraphBand, ws: &mut Workspace, case: u64) {
        let mut w0 = Workspace::default();
        let r0 = run_reference::<ShortReads, true, true>(&ShortReads, read, g, band, &mut w0);
        let r1 = run::<ShortReads, true>(&ShortReads, read, g, band, ws);
        let c = band.cells;
        assert_eq!((r0.score, r0.end, r0.clipped), (r1.score, r1.end, r1.clipped), "case {case}");
        let values = |cells: &[i32]| cells.iter().map(|&x| value(x)).collect::<Vec<i32>>();
        assert_eq!(w0.a[..c], values(&ws.a[..c])[..], "A, case {case}");
        assert_eq!(w0.e[..c], values(&ws.e[..c])[..], "E, case {case}");
        // each cell's flags (A, F, E) are the cell programme's
        for x in 0..c {
            let t = w0.touched[x];
            assert_eq!((ws.a[x] & 1, ws.f[x] & 1, ws.e[x] & 1), (i32::from(t & 1), i32::from(t >> 1 & 1), i32::from(t >> 2 & 1)), "flags of cell {x}, case {case}");
        }
        let (p0, p1) = (traceback_reference(g, band, &w0, r0), traceback(&ShortReads, read, g, band, ws, r1, None));
        assert_eq!((p0.score, &p0.rows), (p1.score, &p1.rows), "path, case {case}");
        // the plain programme: the same values and end, no flag
        let r2 = run::<ShortReads, false>(&ShortReads, read, g, band, ws);
        assert_eq!((r0.score, r0.end, false), (r2.score, r2.end, r2.clipped), "plain, case {case}");
        assert_eq!(w0.a[..c], values(&ws.a[..c])[..], "plain A, case {case}");
        assert!(ws.a[..c].iter().chain(&ws.e[..c]).chain(&ws.f[..c]).all(|&x| x & 1 == 0), "plain flags, case {case}");
    }

    /// [`decided`] and [`path`] on the reference programme.
    fn decided_reference(read: &GraphRead, g: &Graph) -> (i32, Option<i64>, GraphPath) {
        let mut ws = Workspace::default();
        let (trim, halves) = bands(g, read);
        let steps = if skips_bands(g, read) { 0 } else { 2 };
        for (half, slack) in halves.into_iter().zip([BAND_SLACK, WIDE_SLACK]).take(steps) {
            let band = GraphBand::new(g, &read.rp, Some(half), trim);
            let r = run_reference::<ShortReads, true, true>(&ShortReads, read.seq, g, &band, &mut ws);
            if !r.clipped && r.score >= floor_for(slack, read) && (r.score == 0 || !copy_off_band(read.seq, g, &band)) {
                return (r.score, Some(half), traceback_reference(g, &band, &ws, r));
            }
        }
        let full = GraphBand::new(g, &read.rp, None, trim);
        let r = run_reference::<ShortReads, false, true>(&ShortReads, read.seq, g, &full, &mut ws);
        (r.score, None, traceback_reference(g, &full, &ws, r))
    }

    /// Graph bytes other than A, C, G, T and N: IUPAC codes and lowercase bases. Each matches only
    /// itself and a read's N ([`score::substitution_cost`]).
    const ODD_BASES: &[u8] = b"RYMKSWBDHVacgtn";

    /// A long draw's graph ([`random_graph_of`]): a reference of 300 to 400 bases.
    fn long_graph(st: &mut u64) -> Graph {
        loop {
            let g = random_graph_of(st, 400, 16);
            if g.segments.iter().any(|s| s.span.1 >= 300) {
                return g;
            }
        }
    }

    /// A long draw's read over `g`: 65 to 256 of a path's bases (cores of 2 to 4 words), over base
    /// `through` where the path passes it, its aligned positions shifted by up to 40, so its path may
    /// lie off its narrow band. Its bases mutated as [`random_read_of`] mutates them; or, where
    /// `exact`, copied with no edit: a base of [`ODD_BASES`] as N, the only read base that matches it.
    fn long_read(g: &Graph, st: &mut u64, through: usize, exact: bool) -> (Vec<u8>, Vec<i64>) {
        let starts: Vec<usize> = (0..g.len()).filter(|&v| g.preds(v).is_empty()).collect();
        let mut v = starts[roll(st, starts.len() as u64) as usize];
        let mut path: Vec<usize> = Vec::new();
        loop {
            path.push(v);
            let next = g.succs(v);
            if next.is_empty() {
                break;
            }
            v = next[roll(st, next.len() as u64) as usize] as usize;
        }
        let take = (65 + roll(st, 192) as usize).min(path.len());
        // a read over the SNV tells REF from ALT, so V can settle it
        let (a, b) = match path.iter().position(|&u| u == through) {
            Some(i) => ((i + 1).saturating_sub(take), i.min(path.len() - take)),
            None => (0, path.len() - take),
        };
        let from = a + roll(st, (b - a + 1) as u64) as usize;
        let shift = roll(st, 81) as i64 - 40;
        let (mut seq, mut rp): (Vec<u8>, Vec<i64>) = (Vec::new(), Vec::new());
        for &v in &path[from..from + take] {
            let b = g.bases[v];
            let copy = if b == WILD {
                b"ACGT"[roll(st, 4) as usize]
            } else if ODD_BASES.contains(&b) {
                WILD
            } else {
                b
            };
            let at = g.coord[v] + shift;
            match if exact { 30 } else { roll(st, 30) } {
                0 => {}
                1 => {
                    seq.extend([b"ACGT"[roll(st, 4) as usize], copy]);
                    rp.extend([at, at]);
                }
                2 | 3 => {
                    seq.push(b"ACGT"[roll(st, 4) as usize]);
                    rp.push(at);
                }
                4 => {
                    seq.push(WILD);
                    rp.push(at);
                }
                _ => {
                    seq.push(copy);
                    rp.push(at);
                }
            }
        }
        if !exact && roll(st, 5) == 0 {
            for _ in 0..1 + roll(st, 8) {
                seq.push(b"ACGT"[roll(st, 4) as usize]);
                rp.push(rp.last().copied().unwrap_or(0) + 1);
            }
        }
        if seq.is_empty() {
            seq.push(b'A');
            rp.push(0);
        }
        let mut last = i64::MIN;
        for p in rp.iter_mut() {
            last = last.max(*p);
            *p = last;
        }
        (seq, rp)
    }

    /// What the scan's oracle counted over its cases ([`v_case`]).
    #[derive(Debug, Default)]
    struct VTally {
        /// Cases scanned (`why` 0).
        scanned: usize,
        /// Settled cases per word count of the core (1 to 4).
        settled: [usize; 5],
        /// Cases whose one exact path lies off the narrow band.
        off_band: usize,
        /// Settled cases whose read runs the full step alone ([`GraphRead::full`]).
        full: usize,
        /// Settled cases whose read holds an N.
        with_n: usize,
        /// Settled cases whose winner's path crosses a graph byte of [`ODD_BASES`].
        odd_path: usize,
    }

    /// One case of the scan's oracle: a random plain SNV site and a read over it, then V against the
    /// programme. Its lean scan against its reference scan, field by field; each lane against the full
    /// programme's score; and wherever V settles, the winner's and the loser's scores, paths and steps
    /// against the programme's. A short case: a graph of up to 90 bases, a read of up to 60 path bases.
    /// A long case: a graph of 300 to 400 bases, a read of 65 to 256 bases over the SNV placed up to 40
    /// bases off its path, half of them exact copies. Every second case's read runs the full step alone
    /// ([`GraphRead::full`]), as under a long listed insertion past its band: there the programme decides
    /// no band, and V must still give its scores, paths and steps.
    fn v_case(st: &mut u64, case: u64, long: bool, wss: &mut [Workspace], tally: &mut VTally) {
        let clean = if long { long_graph(st) } else { random_graph(st) };
        // about 1 base in 40 an IUPAC code or a lowercase base; the SNV's base is none of them
        let mut g = clean.clone();
        for b in g.bases.iter_mut() {
            if roll(st, 40) == 0 {
                *b = ODD_BASES[roll(st, ODD_BASES.len() as u64) as usize];
            }
        }
        let sites: Vec<usize> = (0..g.len()).filter(|&v| g.segment_of(v).row.is_none() && matches!(g.bases[v], b'A' | b'C' | b'G' | b'T')).collect();
        if sites.is_empty() {
            return;
        }
        let s = sites[roll(st, sites.len() as u64) as usize];
        let others: Vec<u8> = b"ACGT".iter().copied().filter(|&b| b != g.bases[s]).collect();
        let alt = others[roll(st, 3) as usize];
        let rest: Vec<u8> = others.iter().copied().filter(|&b| b != alt).collect();
        let with = |h: &Graph, b: u8| {
            let mut h = h.clone();
            h.bases[s] = b;
            h
        };
        let four = [g.clone(), with(&g, alt), with(&g, rest[0]), with(&g, rest[1])];
        let gs: [&Graph; 4] = [&four[0], &four[1], &four[2], &four[3]];
        // The read spells REF or ALT. It is drawn from the graph without the odd bases, so it holds
        // an A, C, G or T where the graph holds one of them (a mismatch); an exact long read is drawn
        // from the graph itself.
        let src = gs[roll(st, 2) as usize];
        let (mut read, rp) = if long && roll(st, 2) == 0 {
            long_read(src, st, s, true)
        } else if long {
            long_read(&with(&clean, src.bases[s]), st, s, false)
        } else if roll(st, 3) == 0 {
            random_read_of(&with(&clean, src.bases[s]), st, 30)
        } else {
            random_read(&with(&clean, src.bases[s]), st)
        };
        // about 1 read in 50 with a byte other than A, C, G, T and N in its core
        let odd_read = roll(st, 50) == 0 && read.iter().any(|&c| c != WILD);
        if odd_read {
            let a = read.iter().position(|&c| c != WILD).unwrap_or(0);
            let b = read.iter().rposition(|&c| c != WILD).unwrap_or(a);
            read[a + roll(st, (b - a + 1) as u64) as usize] = b"RY="[roll(st, 3) as usize];
        }
        let (lo, hi) = (rp[0], *rp.last().unwrap());
        let free_shift = if long { roll(st, 9) as i64 } else { 0 };
        // by the case's number, not a draw: the draws, so the cases, stay as they were
        let full = case % 2 == 1;
        let gr = GraphRead { seq: &read, rp: rp.clone(), span: (lo, hi + 1), free_shift, full, long: true, lies_in: None };
        let shares = links(&gs);
        let v = v_scan(gs, [shares[1].kin, shares[2].kin, shares[3].kin], &gr);
        assert_eq!(v, scan::v_scan_ref(gs, &gr), "case {case}: the lean scan against the reference scan");
        // such a byte matches only itself and a graph N, which no mask of the scan says
        assert!(!odd_read || v.why != 0, "case {case}: a read holding a byte other than A, C, G, T and N was scanned: {}", String::from_utf8_lossy(&read));
        if v.why != 0 {
            return;
        }
        tally.scanned += 1;
        for (k, &g) in gs.iter().enumerate().take(2) {
            let full = reach_score(&ShortReads, &gr, g);
            assert_eq!(v.hit[k], full == 0, "case {case}: state {k}'s lane against its full programme ({full})");
        }
        if !v.other {
            let other = reach_score(&ShortReads, &gr, gs[2]).max(reach_score(&ShortReads, &gr, gs[3]));
            assert!(other <= -4, "case {case}: no exact path in the other bases' lane, yet {other}");
        }
        if v.settles() {
            let d = decided_over(&ShortReads, &gr, &(&gs[..], &shares[..]), wss);
            let (w, l) = (v.winner(), 1 - v.winner());
            assert_eq!((d[w].0, d[l].0), (0, -4), "case {case}: the winner's and the loser's decided scores");
            for (k, score) in [(w, 0), (l, -4)] {
                let (p, steps) = kept_path_steps(&ShortReads, &gr, gs[k], d[k].1, &wss[k]);
                let (dp, ds) = v_derive(gs[k], &v.path, score);
                assert_eq!((p.score, &p.rows, p.copy, p.reach), (dp.score, &dp.rows, dp.copy, dp.reach), "case {case}: state {k}'s path");
                assert_eq!(steps.as_ref(), Some(&ds), "case {case}: state {k}'s steps; read {}; path {:?}", String::from_utf8_lossy(&read), v.path);
            }
            tally.settled[v.path.len().div_ceil(64)] += 1;
            tally.full += usize::from(full);
            tally.with_n += usize::from(read.contains(&WILD));
            tally.odd_path += usize::from(v.path.iter().any(|&u| ODD_BASES.contains(&gs[w].bases[u as usize])));
        }
        if v.deep && v.winner_paths == 1 && !v.flank && !v.in_band {
            tally.off_band += 1;
        }
    }

    #[test]
    fn v_the_scan_rebuilds_the_programmes_paths_wherever_it_settles() {
        // V against the programme on short draws ([`v_case`]), in every build. The long draws have a
        // test of their own.
        let mut st = 0x5eed_7777_0000_0001u64;
        let mut wss: Vec<Workspace> = (0..4).map(|_| Workspace::default()).collect();
        let mut tally = VTally::default();
        for case in 0..60000u64 {
            v_case(&mut st, case, false, &mut wss, &mut tally);
        }
        eprintln!("short draws: {tally:?}");
        assert!(tally.settled[1] > 300 && tally.full > 300, "{tally:?}: too few settled cases with a core of one word, or run by the full step alone, to test");
    }

    #[test]
    #[cfg_attr(debug_assertions, ignore = "long draws: optimised builds only; CI runs them in its release step")]
    fn v_the_scan_rebuilds_the_programmes_paths_on_long_reads() {
        // V against the programme on long draws ([`v_case`]): cores of 2 to 4 words, paths off the
        // narrow band, reads holding an N, and paths over an odd graph byte. A long case costs about
        // 22 ms in a debug build (0.5 ms in an optimised one), so these run only where the build is
        // optimised.
        let mut st = 0x5eed_7777_0000_0004u64;
        let mut wss: Vec<Workspace> = (0..4).map(|_| Workspace::default()).collect();
        let mut tally = VTally::default();
        for case in 0..30000u64 {
            v_case(&mut st, case, true, &mut wss, &mut tally);
        }
        eprintln!("long draws: {tally:?}");
        assert!(tally.settled[2..].iter().all(|&n| n > 300) && tally.off_band > 300, "{tally:?}: too few settled cases with a core of 2, 3 or 4 words, or paths off the band, to test");
        assert!(tally.full > 300 && tally.with_n > 300 && tally.odd_path > 300, "{tally:?}: too few settled cases run by the full step alone, with an N in the read, or over an odd graph byte, to test");
    }

    #[test]
    fn v_each_later_band_holds_the_narrow_bands_rows() {
        // V settles a read only where the winner's one exact path lies in its narrow band. Its
        // score 0 then holds at whichever step it stands, as each later step's band holds the
        // narrow band's rows at each read base: the wider band, then the full programme.
        let mut st = 0x5eed_7777_0000_0002u64;
        let mut held = 0usize;
        for case in 0..20000u64 {
            let g = random_graph(&mut st);
            let (read, rp) = if roll(&mut st, 3) == 0 { random_read_of(&g, &mut st, 30) } else { random_read(&g, &mut st) };
            let (lo, hi) = (rp[0], *rp.last().unwrap());
            let gr = GraphRead { seq: &read, rp: rp.clone(), span: (lo, hi + 1), free_shift: 0, full: false, long: true, lies_in: None };
            let (trim, halves) = bands(&g, &gr);
            let [narrow, wide, full] = [Some(halves[0]), Some(halves[1]), None].map(|half| GraphBand::reading(&g, &gr, half, trim));
            for i in 1..=read.len() as u32 {
                for v in 0..g.len() {
                    let (a, b, c) = (narrow.holds(v, i), wide.holds(v, i), full.holds(v, i));
                    assert!((!a || b) && (!b || c), "case {case}: read base {i} on graph base {v}: narrow {a}, wider {b}, full {c}");
                    held += usize::from(a);
                }
            }
        }
        assert!(held > 1_000_000, "{held} rows held by the narrow bands: too few to test");
    }

    #[test]
    fn v_reused_buffer_gives_a_fresh_scan() {
        // V's lanes live in a buffer kept per thread, reused by each read. A short read scanned
        // after a long one finds none of the long one's bits: its verdict is a new thread's.
        fn scan(four: &[Graph; 4], seq: &[u8], at: i64) -> scan::VScan {
            let gs: [&Graph; 4] = [&four[0], &four[1], &four[2], &four[3]];
            let shares = links(&gs);
            let rp: Vec<i64> = (at..at + seq.len() as i64).collect();
            let gr = GraphRead { seq, rp, span: (at, at + seq.len() as i64), free_shift: 0, full: false, long: true, lies_in: None };
            v_scan(gs, [shares[1].kin, shares[2].kin, shares[3].kin], &gr)
        }
        let mut st = 0x5eed_7777_0000_0003u64;
        let reference: Vec<u8> = (0..400).map(|_| b"ACGT"[roll(&mut st, 4) as usize]).collect();
        let mut b = GraphBuilder::default();
        b.segment(None, (0, 400), reference.clone());
        let g = b.finish();
        // an SNV at 200: REF, ALT and the two other bases
        let alt = if reference[200] == b'A' { b'G' } else { b'A' };
        let rest: Vec<u8> = b"ACGT".iter().copied().filter(|&c| c != reference[200] && c != alt).collect();
        let with = |c: u8| {
            let mut h = g.clone();
            h.bases[200] = c;
            h
        };
        let four = [g.clone(), with(alt), with(rest[0]), with(rest[1])];
        // the long read spells REF from 100 to 300, the short one ALT from 180 to 220
        let long = scan(&four, &reference[100..300], 100);
        assert!(long.settles() && long.winner() == 0, "the long read: {long:?}");
        let mut short = reference[180..220].to_vec();
        short[20] = alt;
        let reused = scan(&four, &short, 180);
        let fresh = std::thread::spawn(move || scan(&four, &short, 180)).join().expect("the scan on a new thread");
        assert!(fresh.settles() && fresh.winner() == 1, "the short read: {fresh:?}");
        assert_eq!(reused, fresh, "the short read after the long one, against a new thread's");
    }

    #[test]
    fn v_does_not_settle_where_the_losers_one_path_is_not_the_winners() {
        // V writes the loser's values from the winner's path P. At a site, REF's and ALT's graphs
        // differ at the SNV alone, so the loser's one path with one mismatch is P. Here they also
        // differ at a second base on P, and a one-base allele beside it holds the read's base in
        // ALT's graph. ALT's one path with one mismatch then runs through that allele, not P: V
        // does not settle, and the programme keeps that path for ALT, not P.
        let mut st = 0x5eed_7777_0000_0005u64;
        let reference: Vec<u8> = (0..400).map(|_| b"ACGT"[roll(&mut st, 4) as usize]).collect();
        let other = |b: u8, not: u8| *b"ACGT".iter().find(|&&c| c != b && c != not).unwrap();
        // the SNV at 200, its ALT and the two other bases; at 210 the read's base and another
        let (snv, read_base) = (reference[200], reference[210]);
        let alt = other(snv, snv);
        let rest: Vec<u8> = b"ACGT".iter().copied().filter(|&c| c != snv && c != alt).collect();
        let beside = other(read_base, read_base);
        // one frame: the reference to 210, then the reference base at 210 and a one-base allele
        // there (row 0), then the rest; `on` the base at 210 on the reference, `off` the allele's
        let graph = |at_snv: u8, on: u8, off: u8| {
            let mut head = reference[..210].to_vec();
            head[200] = at_snv;
            let mut b = GraphBuilder::default();
            let s0 = b.segment(None, (0, 210), head);
            let s1 = b.segment(None, (210, 211), vec![on]);
            let s2 = b.segment(Some(0), (210, 211), vec![off]);
            let s3 = b.segment(None, (211, 400), reference[211..].to_vec());
            for (p, q) in [(s0, s1), (s0, s2), (s1, s3), (s2, s3)] {
                b.edge(p, q);
            }
            b.finish()
        };
        // REF: the read's base on P (the reference's); ALT: the read's base on the allele only
        let four = [graph(snv, read_base, beside), graph(alt, beside, read_base), graph(rest[0], read_base, beside), graph(rest[1], read_base, beside)];
        let gs: [&Graph; 4] = [&four[0], &four[1], &four[2], &four[3]];
        let shares = links(&gs);
        assert!(shares[1..].iter().all(|s| s.kin.is_some_and(|k| k.root == 0)), "one frame, linked to REF");
        // the read spells REF from 100 to 300, placed on its path
        let read = reference[100..300].to_vec();
        let gr = GraphRead { seq: &read, rp: (100..300).collect(), span: (100, 300), free_shift: 0, full: false, long: true, lies_in: None };
        let v = v_scan(gs, [shares[1].kin, shares[2].kin, shares[3].kin], &gr);
        assert_eq!(v, scan::v_scan_ref(gs, &gr), "the lean scan against the reference scan");
        // every other condition holds: the loser's path alone turns the read away
        assert!(v.why == 0 && v.deep && v.winner() == 0 && v.winner_paths == 1 && v.in_band && !v.lead && !v.tail && !v.flank, "{v:?}");
        assert_eq!(v.loser_paths, 2, "the loser's one path with one mismatch is not P: {v:?}");
        assert!(!v.settles(), "{v:?}");
        // the programme: ALT scores -4 on the allele's path, not on P (two mismatches there)
        let mut wss: Vec<Workspace> = (0..4).map(|_| Workspace::default()).collect();
        let d = decided_over(&ShortReads, &gr, &(&gs[..], &shares[..]), &mut wss);
        assert_eq!((d[0].0, d[1].0), (0, -4), "REF's and ALT's decided scores");
        let (p, _) = kept_path_steps(&ShortReads, &gr, gs[1], d[1].1, &wss[1]);
        let (dp, _) = v_derive(gs[1], &v.path, -4);
        assert_eq!((&p.rows, &dp.rows), (&vec![0], &vec![]), "ALT's kept path takes the allele; P does not");
    }

    #[test]
    fn a_row_is_on_every_best_path_where_the_read_fits_worse_without_it() {
        // By its definition: the full programme scores less on the graph without the row. (A row
        // of no bases shows on no path, so it is never named.) Two rows named as one are on every
        // path where the read fits worse without both.
        let (mut st, mut ws) = (0x4061_2025u64, Workspace::default());
        fn as_read<'r>(seq: &'r [u8], rp: &[i64]) -> GraphRead<'r> {
            GraphRead { seq, rp: rp.to_vec(), span: (rp[0], rp[rp.len() - 1] + 1), free_shift: 0, full: false, long: true, lies_in: None }
        }
        // a masked first base costs nothing on the row's base or left over: a best path starts after it
        let reference = b"GATTACACCGTAGGCTTACGATCAGTCCAA";
        let mut b = GraphBuilder::default();
        let (row, rest) = (b.segment(Some(0), (0, 0), vec![b'A']), b.segment(None, (0, 30), reference.to_vec()));
        b.edge(row, rest);
        let seq = [&[WILD], &reference[..20]].concat();
        assert_eq!(on_every_best_path(&ShortReads, &as_read(&seq, &(-1..20).collect::<Vec<i64>>()), &b.finish(), 0, |r| Some(r as u32), &mut ws), Some(0), "a start as good");
        // a read that lacks six bases skips the one base the row has in their place: the row is
        // on its best path by a base it does not align
        let g = graph_of_parts(reference, &[((10, 16), vec![b'T'])], None);
        let (seq, rp): (Vec<u8>, Vec<i64>) = (0..10).chain(16..30).map(|i| (reference[i as usize], i)).unzip();
        let skips = -(GAP_OPEN + GAP_EXTEND);
        assert_eq!(on_every_best_path(&ShortReads, &as_read(&seq, &rp), &g, skips, |r| Some(r as u32), &mut ws), Some(1), "a base skipped");
        assert_eq!(on_every_best_path(&ShortReads, &as_read(&seq, &rp), &g, skips - 1, |r| Some(r as u32), &mut ws), None, "a band that missed the best path");
        let (mut on, mut off, mut pairs, mut held) = (0, 0, 0, 0);
        for case in 0..6000 {
            let (reference, rows) = random_parts(&mut st, 90, 7);
            let g = graph_of_parts(&reference, &rows, None);
            let (seq, rp) = random_read(&g, &mut st);
            let read = as_read(&seq, &rp);
            let trim = bands(&g, &read).0;
            let full = |g: &Graph| run::<ShortReads, false>(&ShortReads, &seq, g, &GraphBand::new(g, &rp, None, trim), &mut Workspace::default()).score;
            let best = full(&g);
            let fits = [best, best + 1].map(|least| fits_in_full(&ShortReads, &read, &g, least, &mut ws));
            assert_eq!(fits, [true, false], "the full score {best}, case {case}");
            held += usize::from(best >= cert::LEVEL && !seq.is_empty());
            let named = on_every_best_path(&ShortReads, &read, &g, best, |r| Some(r as u32), &mut ws).expect("the full score");
            for (r, (_, alt)) in rows.iter().enumerate() {
                let worse = full(&graph_of_parts(&reference, &rows, Some(r))) < best;
                assert_eq!(named >> r & 1 == 1, worse && !alt.is_empty(), "row {r}, case {case}");
                *(if worse { &mut on } else { &mut off }) += 1;
            }
            if rows.len() == 2 && rows.iter().all(|(_, alt)| !alt.is_empty()) {
                let neither = graph_of_parts(&reference, &rows[..1], Some(0));
                let one = on_every_best_path(&ShortReads, &read, &g, best, |_| Some(0), &mut ws).expect("the full score");
                assert_eq!(one & 1 == 1, full(&neither) < best, "both rows, case {case}");
                pairs += usize::from(one & 1 == 1);
            }
        }
        assert!(on > 500 && off > 5000 && pairs > 50, "the cases hold both answers: {on}, {off}, {pairs}");
        assert!(held > 500 && held < 5500, "scores the certificate holds and scores it does not: {held} of 6000");
    }

    #[test]
    fn the_column_programme_is_the_cell_programme_on_random_graphs_reads_and_bands() {
        let mut st = 0x9e37_79b9_7f4a_7c15u64;
        // one workspace throughout: what an earlier read left in it never reaches a score
        let mut ws = Workspace::default();
        let (mut clipped, mut copies) = (0, 0);
        for case in 0..6000u64 {
            let g = random_graph(&mut st);
            assert!(g.topological, "case {case}: the builder lays a graph out in order");
            let (read, rp) = random_read(&g, &mut st);
            let half = match roll(&mut st, 5) {
                0 => None,
                _ => Some(roll(&mut st, 24) as i64),
            };
            let (lo, hi) = (rp[0], *rp.last().unwrap());
            let trim = match roll(&mut st, 4) {
                0 => (i64::MIN / 4, i64::MAX / 4),
                _ => (lo - roll(&mut st, 70) as i64, hi + 1 + roll(&mut st, 70) as i64),
            };
            let band = GraphBand::new(&g, &rp, half, trim);
            let b0 = GraphBand::new_reference(&g, &rp, half, trim);
            assert_eq!((&b0.lo, &b0.hi, &b0.off, b0.cells, b0.v0, b0.v1), (&band.lo, &band.hi, &band.off, band.cells, band.v0, band.v1), "band, case {case}");
            // the edge rows, cell by cell
            let n = read.len() as u32;
            for v in band.v0..band.v1 {
                let (lo, hi) = (band.lo[v - band.v0], band.hi[v - band.v0]);
                if lo > hi {
                    continue;
                }
                let (i0, i1) = interior(&g, &band, v, lo, hi, n);
                for i in lo..=hi {
                    assert_eq!(edge_cell(&g, &band, v, i, lo, hi, n), i < i0 || i > i1, "case {case} base {v} row {i}");
                }
            }
            same_run(&read, &g, &band, &mut ws, case);
            clipped += usize::from(run::<ShortReads, true>(&ShortReads, &read, &g, &band, &mut ws).clipped);
            let copy = copy_off_band_reference(&read, &g, &band);
            assert_eq!(copy_off_band_lanes(&read, &g, &band), copy, "copy off the band, case {case}");
            copies += usize::from(copy);
            // and the scores, bands and paths the judge reads
            let gr = GraphRead { seq: &read, rp: rp.clone(), span: (lo, hi + 1), free_shift: 0, full: false, long: true, lies_in: None };
            let (s0, h0, p0) = decided_reference(&gr, &g);
            let (s1, h1) = decided(&ShortReads, &gr, &g, &mut ws);
            assert_eq!((s0, h0), (s1, h1), "decided, case {case}");
            let kept = kept_path(&ShortReads, &gr, &g, h1, &ws);
            assert_eq!((p0.score, &p0.rows), (kept.score, &kept.rows), "kept path, case {case}");
            let p1 = path(&ShortReads, &gr, &g, h1, &mut ws);
            assert_eq!((p0.score, &p0.rows), (p1.score, &p1.rows), "path, case {case}");
        }
        assert!(clipped > 600, "the cases reach the band's edge ({clipped})");
        assert!(copies > 30, "the cases find copies off the band ({copies})");
        // where the CPU has AVX2, these runs went to the fill's AVX2 copy
        #[cfg(target_arch = "x86_64")]
        if std::arch::is_x86_feature_detected!("avx2") {
            assert!(AVX2_RUNS.with(std::cell::Cell::get) > 0, "the fill ran its AVX2 copy");
        }
    }

    #[test]
    fn the_best_ends_on_lanes_are_the_row_loops_in_every_column() {
        // random graphs, reads and bands, with and without the edge flag: in every column the
        // fill checks its best ends on lanes against the row loop ([`same_best_ends`]); the
        // cases reach ties kept from earlier columns, rises inside a column, columns with many
        // ends and ends in the short last block
        let mut st = 0x4b31_c0de_0b1e_0001u64;
        let mut ws = Workspace::default();
        let counters = [&BEST_TIES, &BEST_RISES, &BEST_MANY, &BEST_SHORT];
        let before: Vec<usize> = counters.iter().map(|c| c.with(std::cell::Cell::get)).collect();
        for case in 0..3000u64 {
            let (g, (read, rp)) = if case % 2 == 0 {
                let g = random_graph(&mut st);
                let r = random_read(&g, &mut st);
                (g, r)
            } else {
                let g = random_graph_of(&mut st, 300, 12);
                let r = random_read_of(&g, &mut st, 120);
                (g, r)
            };
            let half = match roll(&mut st, 3) {
                0 => None,
                _ => Some(roll(&mut st, 30) as i64),
            };
            let (lo, hi) = (rp[0], *rp.last().unwrap());
            let band = GraphBand::new(&g, &rp, half, (lo - 70, hi + 70));
            run::<ShortReads, true>(&ShortReads, &read, &g, &band, &mut ws);
            run::<ShortReads, false>(&ShortReads, &read, &g, &band, &mut ws);
        }
        let seen: Vec<usize> = counters.iter().zip(&before).map(|(c, b)| c.with(std::cell::Cell::get) - b).collect();
        eprintln!("best ends: ties kept, rises, many ends, short-block ends {seen:?}");
        for (name, n) in ["ties kept", "rises", "many ends", "short-block ends"].iter().zip(&seen) {
            assert!(*n > 100, "the cases reach {name} ({n})");
        }
    }

    #[test]
    fn the_column_programme_is_the_cell_programme_on_windows_and_reads_of_a_sites_size() {
        // windows of up to 700 bases with up to 40 rows, reads of up to 160 bases, bands from
        // the narrow to the full: as the judge's sites and reads are
        let mut st = 0x5151_2626_3737_4848u64;
        let mut ws = Workspace::default();
        for case in 0..150u64 {
            let g = random_graph_of(&mut st, 700, 40);
            let (read, rp) = random_read_of(&g, &mut st, 160);
            let (lo, hi) = (rp[0], *rp.last().unwrap());
            for half in [Some(16), Some(40 + roll(&mut st, 40) as i64), None] {
                let band = GraphBand::new(&g, &rp, half, (lo - 170, hi + 170));
                same_run(&read, &g, &band, &mut ws, case);
            }
            let gr = GraphRead { seq: &read, rp: rp.clone(), span: (lo, hi + 1), free_shift: 0, full: false, long: true, lies_in: None };
            let (s0, h0, p0) = decided_reference(&gr, &g);
            let (s1, h1) = decided(&ShortReads, &gr, &g, &mut ws);
            assert_eq!((s0, h0), (s1, h1), "decided, case {case}");
            let kept = kept_path(&ShortReads, &gr, &g, h1, &ws);
            assert_eq!((p0.score, &p0.rows), (kept.score, &kept.rows), "kept path, case {case}");
            let p1 = path(&ShortReads, &gr, &g, h1, &mut ws);
            assert_eq!((p0.score, &p0.rows), (p1.score, &p1.rows), "path, case {case}");
        }
    }

    #[test]
    fn the_copy_check_by_lanes_is_the_check_a_k_mer_at_a_time_in_repeats() {
        // repeats with bubbles, reads from them placed a few bases off: copies off the band
        let mut st = 0x7777_1234_abcd_0001u64;
        let mut copies = 0;
        for case in 0..8000u64 {
            let g = random_graph_of(&mut st, 300, 12);
            let (mut read, rp) = random_read_of(&g, &mut st, 120);
            if roll(&mut st, 3) == 0 && read.len() > 25 {
                let k = roll(&mut st, read.len() as u64) as usize;
                read[k] = WILD;
            }
            let (lo, hi) = (rp[0], *rp.last().unwrap());
            let shift = roll(&mut st, 40) as i64 - 20;
            let rp: Vec<i64> = rp.iter().map(|p| p + shift).collect();
            let half = Some(roll(&mut st, 20) as i64);
            let band = GraphBand::new(&g, &rp, half, (lo - 150, hi + 150));
            let copy = copy_off_band_reference(&read, &g, &band);
            assert_eq!(copy_off_band_lanes(&read, &g, &band), copy, "case {case}");
            copies += usize::from(copy);
        }
        assert!(copies > 300, "the cases find copies off the band ({copies})");
    }

    #[test]
    fn states_laid_out_alike_take_their_first_columns_from_one_another_and_decide_alike() {
        // a substitution's site: graphs laid out alike whose bases differ from some base on
        // (one base, or a base and the bases after it), beside a graph laid out otherwise
        let mut st = 0x2468_ace0_1357_9bdfu64;
        let mut shared = 0;
        for case in 0..1500u64 {
            let g0 = random_graph_of(&mut st, 200, 6);
            let mut graphs: Vec<Graph> = vec![g0.clone()];
            for _ in 0..1 + roll(&mut st, 3) {
                let mut g = g0.clone();
                let p = roll(&mut st, g.len() as u64) as usize;
                for v in p..(p + 1 + roll(&mut st, 3) as usize).min(g.len()) {
                    g.bases[v] = b"ACGT"[roll(&mut st, 4) as usize];
                }
                graphs.push(g);
            }
            if roll(&mut st, 2) == 0 {
                graphs.insert(roll(&mut st, graphs.len() as u64 + 1) as usize, random_graph_of(&mut st, 200, 6));
            }
            let mut shares: Vec<Option<(usize, usize)>> = Vec::new();
            for k in 0..graphs.len() {
                let share = (0..k).filter(|&s| shares[s].is_none()).find_map(|s| graphs[s].layout_until(&graphs[k]).map(|p| (s, p)));
                shares.push(share);
            }
            shared += shares.iter().flatten().count();
            let base = &graphs[shares.iter().position(|s| s.is_some()).map_or(0, |k| shares[k].unwrap().0)];
            let (read, rp) = random_read_of(base, &mut st, 100);
            let (lo, hi) = (rp[0], *rp.last().unwrap());
            let gr = GraphRead { seq: &read, rp: rp.clone(), span: (lo, hi + 1), free_shift: 0, full: false, long: true, lies_in: None };
            let refs: Vec<&Graph> = graphs.iter().collect();
            let mut wss: Vec<Workspace> = (0..graphs.len()).map(|_| Workspace::default()).collect();
            let all = decided_states(&ShortReads, &gr, &refs, &laid_out(&shares), &mut wss);
            for (k, g) in graphs.iter().enumerate() {
                let mut ws = Workspace::default();
                let one = decided(&ShortReads, &gr, g, &mut ws);
                assert_eq!(all[k], one, "case {case} state {k}: score and band");
                let (p0, p1) = (kept_path(&ShortReads, &gr, g, one.1, &ws), kept_path(&ShortReads, &gr, g, all[k].1, &wss[k]));
                assert_eq!((p0.score, p0.rows), (p1.score, p1.rows), "case {case} state {k}: path");
            }
        }
        assert!(shared > 1500, "the cases share layouts ({shared})");
    }

    /// A frame index where a segment starts or ends, and the segment's id.
    type Cut = (i64, usize);

    /// A read from [`frame_read`]: its bases, their positions, whether it runs the full
    /// programme alone, and the zone copies it is held to.
    type FrameRead = (Vec<u8>, Vec<i64>, bool, Option<(Vec<usize>, Vec<usize>)>);

    /// A made-up site's state graphs on one frame: a reference of 30 to `max_len` bases (a
    /// repeat now and then, a few bases masked) on one exon, or (`spliced`) on two to four exons
    /// joined where the coordinates jump by an intron of 60 to 5,059 bases (a spliced frame on
    /// the genome's coordinates; on its own coordinates a spliced frame is a one-exon frame);
    /// context rows inside the exons (substitutions, deletions, insertions, overlapping one
    /// another, now and then one insertion longer than the band's slack), now and then a zone
    /// laid as two copies; and at one place inside an exon REF's bases and one to three states
    /// spelling 1-4 bases there (now and then one changing the length; now and then the states
    /// after the first at places of their own near it). REF's graph is cut only where the
    /// context rows' spans start and end; each state's also at its own span, and leaves out the
    /// context rows that meet it (now and then one does, which REF's graph holds).
    fn random_frames(st: &mut u64, max_len: u64, spliced: bool) -> Vec<Graph> {
        frames_of(st, max_len, spliced, None)
    }

    /// [`random_frames`] with `alts` states besides REF's where given (one to three where not).
    fn frames_of(st: &mut u64, max_len: u64, spliced: bool, alts: Option<u64>) -> Vec<Graph> {
        let len = 30 + roll(st, max_len - 29) as i64;
        let unit: Vec<u8> = (0..1 + roll(st, 4)).map(|_| base(st)).collect();
        let repeat = roll(st, 3) == 0;
        let reference: Vec<u8> = (0..len).map(|i| if repeat { unit[i as usize % unit.len()] } else { base(st) }).collect();
        // the exons' first bases (frame indices) and how far each one's coordinates jump
        let mut starts: Vec<i64> = vec![0];
        if spliced {
            for _ in 0..1 + roll(st, 3) {
                starts.push(5 + roll(st, len as u64 - 10) as i64);
            }
            starts.sort_unstable();
            starts.dedup();
        }
        let mut jump = vec![0i64; starts.len()];
        for e in 1..starts.len() {
            jump[e] = jump[e - 1] + 60 + roll(st, 5000) as i64;
        }
        let exon = |f: i64| starts.partition_point(|&s| s <= f) - 1;
        let end_of = |f: i64| starts.get(exon(f) + 1).copied().unwrap_or(len);
        let span_of = |a: i64, z: i64| (a + jump[exon(a)], a + jump[exon(a)] + (z - a));
        // the site's place, and the context rows (away from it, or now and then meeting it)
        let x = 1 + roll(st, len as u64 - 2) as i64;
        let w = (1 + roll(st, 4) as i64).min(end_of(x) - x);
        let meets = |s: i64, e: i64| s < x + w && e > x;
        let near = roll(st, 6) == 0;
        let mut rows: Vec<(i64, i64, Vec<u8>)> = Vec::new();
        for n in 0..roll(st, 7) {
            let s = roll(st, len as u64) as i64;
            let e = (s + 1 + roll(st, 3) as i64).min(end_of(s));
            // now and then an insertion longer than the band's slack (a read past the window
            // its band widens for runs the full programme alone, [`skips_bands`])
            let long = if n == 0 && roll(st, 3) == 0 { e - s + BAND_SLACK + 1 + roll(st, 24) as i64 } else { roll(st, 6) as i64 };
            if near || !meets(s, e) {
                rows.push((s, e, (0..long).map(|_| base(st)).collect()));
            }
        }
        // a zone of two copies (the reference's bases, and a row's), clear of the rest
        let zone = (roll(st, 4) == 0)
            .then(|| {
                let z0 = roll(st, len as u64 - 1) as i64;
                let z1 = (z0 + 1 + roll(st, 3) as i64).min(end_of(z0));
                let clear = !meets(z0, z1) && rows.iter().all(|r| r.1 <= z0 || r.0 >= z1);
                clear.then(|| (z0, z1, (z0..z1).map(|_| base(st)).collect::<Vec<u8>>()))
            })
            .flatten();
        // a state: its bases, and the place it spells them at
        let build = |state: Option<(&Vec<u8>, i64, i64)>| -> Graph {
            let ctx: Vec<_> = rows.iter().enumerate().filter(|(_, r)| state.is_none_or(|(_, xs, ws)| !(r.0 < xs + ws && r.1 > xs))).collect();
            let mut cuts: Vec<i64> = vec![0, len];
            cuts.extend(&starts);
            for (_, r) in &ctx {
                cuts.extend([r.0, r.1]);
            }
            if let Some((_, xs, ws)) = state {
                cuts.extend([xs, xs + ws]);
            }
            if let Some((z0, z1, _)) = &zone {
                cuts.extend([*z0, *z1]);
            }
            cuts.sort_unstable();
            cuts.dedup();
            let mut b = GraphBuilder::default();
            let (mut starting, mut ending): (Vec<Cut>, Vec<Cut>) = (Vec::new(), Vec::new());
            for c in cuts.windows(2) {
                let (a, z) = (c[0], c[1]);
                let bases = reference[a as usize..z as usize].to_vec();
                let ids = match (state, &zone) {
                    (Some((alt, xs, _)), _) if a == xs => vec![b.segment(Some(0), span_of(a, z), alt.clone())],
                    (_, Some((z0, _, alt))) if a == *z0 => {
                        let (c0, c1) = (b.copy(vec![]), b.copy(vec![99]));
                        vec![b.segment_in(None, span_of(a, z), bases, c0), b.segment_in(Some(99), span_of(a, z), alt.clone(), c1)]
                    }
                    _ => vec![b.segment(None, span_of(a, z), bases)],
                };
                for id in ids {
                    starting.push((a, id));
                    ending.push((z, id));
                }
            }
            for (r, (s, e, alt)) in ctx {
                let id = b.segment(Some(r + 1), span_of(*s, *e), alt.clone());
                starting.push((*s, id));
                ending.push((*e, id));
            }
            for &(p, from) in &ending {
                for &(q, to) in &starting {
                    if p == q && p < len && from != to {
                        b.edge(from, to);
                    }
                }
            }
            b.finish()
        };
        // now and then the states after the first spell their bases at places of their own near
        // the site's (states of one frame not laid out alike), kept clear of the zone
        let apart = roll(st, 4) == 0;
        let mut graphs = vec![build(None)];
        for n in 0..alts.unwrap_or_else(|| 1 + roll(st, 3)) {
            let (mut xs, mut ws) = (x, w);
            if apart && n > 0 {
                xs = (x + roll(st, 5) as i64 - 2).clamp(1, len - 2);
                ws = (1 + roll(st, 4) as i64).min(end_of(xs) - xs);
                if zone.as_ref().is_some_and(|z| xs < z.1 && xs + ws > z.0) {
                    (xs, ws) = (x, w);
                }
            }
            let wl = if roll(st, 8) == 0 { (ws + roll(st, 3) as i64 - 1).max(0) } else { ws };
            let alt: Vec<u8> = (0..wl).map(|_| base(st)).collect();
            graphs.push(build(Some((&alt, xs, ws))));
        }
        graphs
    }

    /// A read from one of `graphs` ([`random_read_of`]), as the judge scores it: now and then
    /// shifted off its placement, run on the full programme alone, or held to a zone's copies.
    fn frame_read(graphs: &[Graph], st: &mut u64) -> FrameRead {
        let (read, rp) = random_read_of(&graphs[roll(st, graphs.len() as u64) as usize], st, 120);
        let shift = if roll(st, 4) == 0 { roll(st, 40) as i64 - 20 } else { 0 };
        let rp: Vec<i64> = rp.iter().map(|p| p + shift).collect();
        let lies_in = match roll(st, 6) {
            0 => Some((vec![99], vec![])),
            1 => Some((vec![], vec![99])),
            _ => None,
        };
        (read, rp, roll(st, 12) == 0, lies_in)
    }

    #[test]
    fn a_states_band_is_its_frame_roots_wherever_it_takes_it() {
        // REF's graph (not cut at the states' place) beside states spelling bases there, on
        // plain and spliced frames: wherever a state may take its root's band, the band it
        // would build itself is equal on every field, and every base's reach is equal
        let mut st = 0x5eed_0f4a_3e00_0001u64;
        let (mut linked, mut alike, mut spliced) = (0, 0, 0);
        for case in 0..4000u64 {
            let graphs = random_frames(&mut st, 160, case % 2 == 1);
            let refs: Vec<&Graph> = graphs.iter().collect();
            let shares = links(&refs);
            let (read, rp, _, lies_in) = frame_read(&graphs, &mut st);
            let gr = GraphRead { seq: &read, rp: rp.clone(), span: (rp[0], rp[rp.len() - 1] + 1), free_shift: 0, full: false, long: true, lies_in };
            for (k, share) in shares.iter().enumerate() {
                let Some(kin) = share.kin else { continue };
                linked += 1;
                let (g, rg) = (&graphs[k], &graphs[kin.root]);
                let (plan, root_plan) = (bands(g, &gr), bands(rg, &gr));
                if !kin.bands_alike(g, rg, &plan, &root_plan) {
                    continue;
                }
                alike += 1;
                spliced += usize::from(case % 2 == 1 && rp.windows(2).any(|p| p[1] - p[0] > 50));
                for half in [Some(plan.1[0]), Some(plan.1[1]), None] {
                    let (own, roots) = (GraphBand::reading(g, &gr, half, plan.0), GraphBand::reading(rg, &gr, half, plan.0));
                    assert_eq!(
                        (own.v0, own.v1, &own.lo, &own.hi, &own.off, own.cells, own.trim, &own.barred),
                        (roots.v0, roots.v1, &roots.lo, &roots.hi, &roots.off, roots.cells, roots.trim, &roots.barred),
                        "case {case} state {k} half {half:?}: the band"
                    );
                    for v in 0..g.len() {
                        let reached = own.reached(g, v);
                        assert_eq!((roots.reached(g, v), roots.reached(rg, v)), (reached, reached), "case {case} state {k} half {half:?} base {v}: reach");
                    }
                }
            }
        }
        assert!(linked > 4000 && alike > 3000 && spliced > 300, "the cases link frames ({linked}), take the root's band ({alike}), across a junction ({spliced})");
    }

    #[test]
    fn a_sites_states_decide_alike_with_their_frame_roots_band_first_columns_and_copy_check() {
        // each state's score, band, path and steps as it decides alone, with the frame links
        // and with today's links alone, on plain and spliced frames, the arrays poisoned now
        // and then, the certificate on every narrow band now and then (the shift rule off)
        let mut st = 0x0dec_1ded_5a3e_0003u64;
        let counters = [&KIN_TAKEN, &CHAIN_TAKEN, &CHAIN_HELD, &COPY_AFTER, &COPY_STOPPED, &CERT_DECIDED, &KIN_LOWERED];
        let before: Vec<usize> = counters.iter().map(|c| c.with(std::cell::Cell::get)).collect();
        let (mut skipping, mut apart) = (0, 0);
        for case in 0..4000u64 {
            let graphs = random_frames(&mut st, 200, case % 2 == 1);
            let refs: Vec<&Graph> = graphs.iter().collect();
            let shares = links(&refs);
            let layouts: Vec<Option<(usize, usize)>> = shares.iter().map(|s| s.layout).collect();
            let (read, rp, full, lies_in) = frame_read(&graphs, &mut st);
            let gr = GraphRead { seq: &read, rp: rp.clone(), span: (rp[0], rp[rp.len() - 1] + 1), free_shift: 0, full, long: true, lies_in };
            skipping += usize::from(!full && graphs.iter().any(|g| skips_bands(g, &gr)));
            apart += usize::from(shares.iter().filter(|s| s.kin.is_some() && s.layout.is_none()).count() > 1);
            let mut wss: Vec<Workspace> = (0..graphs.len()).map(|_| Workspace::default()).collect();
            let mut wss0: Vec<Workspace> = (0..graphs.len()).map(|_| Workspace::default()).collect();
            WIDE_OFF.with(|w| w.set(case % 4 == 1));
            if case % 3 == 0 {
                POISON.with(|p| p.set((case + 1, 0)));
            }
            let all = decided_states(&ShortReads, &gr, &refs, &shares, &mut wss);
            let laid = decided_states(&ShortReads, &gr, &refs, &laid_out(&layouts), &mut wss0);
            POISON.with(|p| p.set((0, 0)));
            for (k, g) in graphs.iter().enumerate() {
                let mut ws = Workspace::default();
                let one = decided(&ShortReads, &gr, g, &mut ws);
                assert_eq!((all[k], laid[k]), (one, one), "case {case} state {k}: score and band");
                let (p0, s0) = kept_path_steps(&ShortReads, &gr, g, one.1, &ws);
                let (p1, s1) = kept_path_steps(&ShortReads, &gr, g, all[k].1, &wss[k]);
                assert_eq!((p0.score, &p0.rows, p0.copy, p0.reach, &s0), (p1.score, &p1.rows, p1.copy, p1.reach, &s1), "case {case} state {k}: path and steps");
            }
            WIDE_OFF.with(|w| w.set(false));
        }
        let seen: Vec<usize> = counters.iter().zip(&before).map(|(c, b)| c.with(std::cell::Cell::get) - b).collect();
        assert!(
            seen[0] > 2000 && seen[1] > 300 && seen[3] > 500 && seen[4] > 300 && seen[5] > 300 && seen[6] > 100 && skipping > 50 && apart > 200,
            "the cases take the root's band, chained columns, a check from another, stopped early, the certificate decides, the root's columns only before a taker's base, a read runs the full programme alone, states of one frame not laid out alike ({seen:?}, {skipping}, {apart})"
        );
        // a state that takes its root's columns starts no later than the states laid out as it
        // take over from it (seen[6] times before its own first difference), so none of them is
        // refused its columns
        assert_eq!(seen[2], 0, "columns refused");
    }

    #[test]
    fn many_states_at_one_site_decide_alike_and_their_lookups_read_fewer_entries() {
        // 32 to 47 states at one site (frames of their own, states of one frame laid out alike
        // and not): each state's score, band, path and steps as it decides alone; the search for
        // an earlier full check of a band and the least base taken over from a state answer as
        // first written ([`decided_over`] asserts it) and read fewer entries
        let mut st = 0x0c1a_5eed_0000_0032u64;
        let counters = [&COPY_LOOKED, &COPY_LOOKED_OLD, &LAID_LOOKED, &LAID_LOOKED_OLD, &COPY_AFTER, &KIN_LOWERED];
        let before: Vec<usize> = counters.iter().map(|c| c.with(std::cell::Cell::get)).collect();
        let (mut roots, mut apart) = (0, 0);
        for case in 0..300u64 {
            let alts = 31 + roll(&mut st, 16);
            let graphs = frames_of(&mut st, 200, case % 2 == 1, Some(alts));
            let refs: Vec<&Graph> = graphs.iter().collect();
            let shares = links(&refs);
            let (read, rp, full, lies_in) = frame_read(&graphs, &mut st);
            let gr = GraphRead { seq: &read, rp: rp.clone(), span: (rp[0], rp[rp.len() - 1] + 1), free_shift: 0, full, long: true, lies_in };
            roots += shares.iter().skip(1).filter(|s| s.kin.is_none()).count();
            apart += shares.iter().filter(|s| s.kin.is_some() && s.layout.is_none()).count();
            let mut wss: Vec<Workspace> = (0..graphs.len()).map(|_| Workspace::default()).collect();
            if case % 3 == 0 {
                POISON.with(|p| p.set((case + 1, 0)));
            }
            let all = decided_states(&ShortReads, &gr, &refs, &shares, &mut wss);
            POISON.with(|p| p.set((0, 0)));
            for (k, g) in graphs.iter().enumerate() {
                let mut ws = Workspace::default();
                let one = decided(&ShortReads, &gr, g, &mut ws);
                assert_eq!(all[k], one, "case {case} state {k}: score and band");
                let (p0, s0) = kept_path_steps(&ShortReads, &gr, g, one.1, &ws);
                let (p1, s1) = kept_path_steps(&ShortReads, &gr, g, all[k].1, &wss[k]);
                assert_eq!((p0.score, &p0.rows, p0.copy, p0.reach, &s0), (p1.score, &p1.rows, p1.copy, p1.reach, &s1), "case {case} state {k}: path and steps");
            }
        }
        let seen: Vec<usize> = counters.iter().zip(&before).map(|(c, b)| c.with(std::cell::Cell::get) - b).collect();
        eprintln!("entries read, now and as first written: the earlier full check {} and {}, the least base taken over {} and {}; checks after another {}, roots' columns lowered {}, frames of their own {roots}, states of one frame not laid out alike {apart}", seen[0], seen[1], seen[2], seen[3], seen[4], seen[5]);
        assert!(seen[4] > 1000 && seen[5] > 100 && roots > 200 && apart > 500, "the cases check after another, lower a root's columns, hold frames of their own and states of one frame not laid out alike ({seen:?}, {roots}, {apart})");
        // seen 3,330 against 58,948 and 18,554 against 65,404
        assert!(seen[0] * 10 < seen[1] && seen[2] * 2 < seen[3], "fewer entries read ({seen:?})");
    }

    /// Costs no read technology has: a gap's opening below its extension, and substitutions and
    /// bases left over that depend on the bases, so the insertion's row-by-row branch and the
    /// substitution by the model run in the column programme.
    #[derive(Debug, Clone, Copy)]
    pub(super) struct OddCosts;

    impl ErrorModel for OddCosts {
        fn substitution(&self, read_base: u8, graph_base: u8) -> i32 {
            if read_base == graph_base {
                0
            } else {
                -((i32::from(read_base) + 3 * i32::from(graph_base)) % 5) - 1
            }
        }
        fn overhang(&self, read_base: u8) -> i32 {
            -(i32::from(read_base) % 3) - 2
        }
        fn gap_open(&self) -> i32 {
            2
        }
        fn gap_extend(&self) -> i32 {
            3
        }
    }

    #[test]
    fn the_edge_flag_is_carried_under_costs_no_read_technology_has() {
        // the column programme against the cell programme under OddCosts: the score, its end and
        // the edge flag, every cell's values and flags, and the path
        let mut st = 0x0dd5_c057_e1e1_0001u64;
        let mut ws = Workspace::default();
        let mut clipped = 0;
        for case in 0..3000u64 {
            let g = random_graph(&mut st);
            let (read, rp) = random_read(&g, &mut st);
            let half = (roll(&mut st, 5) != 0).then(|| roll(&mut st, 24) as i64);
            let (lo, hi) = (rp[0], *rp.last().unwrap());
            let trim = if roll(&mut st, 4) == 0 { (i64::MIN / 4, i64::MAX / 4) } else { (lo - roll(&mut st, 70) as i64, hi + 1 + roll(&mut st, 70) as i64) };
            let band = GraphBand::new(&g, &rp, half, trim);
            let mut w0 = Workspace::default();
            let r0 = run_reference::<OddCosts, true, true>(&OddCosts, &read, &g, &band, &mut w0);
            let r1 = run::<OddCosts, true>(&OddCosts, &read, &g, &band, &mut ws);
            assert_eq!((r0.score, r0.end, r0.clipped), (r1.score, r1.end, r1.clipped), "case {case}");
            clipped += usize::from(r1.clipped);
            for x in 0..band.cells {
                let tb = w0.touched[x];
                assert_eq!((w0.a[x], w0.e[x]), (value(ws.a[x]), value(ws.e[x])), "values of cell {x}, case {case}");
                assert_eq!((ws.a[x] & 1, ws.f[x] & 1, ws.e[x] & 1), (i32::from(tb & 1), i32::from(tb >> 1 & 1), i32::from(tb >> 2 & 1)), "flags of cell {x}, case {case}");
            }
            let (p0, p1) = (traceback_reference(&g, &band, &w0, r0), traceback(&OddCosts, &read, &g, &band, &ws, r1, None));
            assert_eq!((p0.score, &p0.rows), (p1.score, &p1.rows), "path, case {case}");
        }
        assert!(clipped > 300, "the cases reach the band's edge ({clipped})");
    }

    /// The fill's outputs ([`run_from`]): every cell of A, E and F, the best ends, the snapshot
    /// (where the run takes one), and the score, its end and the edge flag.
    #[cfg(target_arch = "x86_64")]
    type FillOut = (Vec<i32>, Vec<i32>, Vec<i32>, Vec<(u32, u32)>, Option<(i32, Vec<(u32, u32)>, bool)>, (i32, Option<(u32, u32)>, bool));

    /// The fill's two copies on one input, the scalar copy into `w[0]` (started from `starts[0]`)
    /// and the AVX2 copy into `w[1]` (from `starts[1]`): whether every output ([`FillOut`]) is
    /// the same.
    #[cfg(target_arch = "x86_64")]
    pub(super) fn fills_agree<M: ErrorModel, const TRACK: bool>(
        m: &M,
        read: &[u8],
        g: &Graph,
        band: &GraphBand,
        w: [&mut Workspace; 2],
        starts: [Option<(&Workspace, usize)>; 2],
        snap_at: Option<usize>,
    ) -> bool {
        assert!(std::arch::is_x86_feature_detected!("avx2"), "the AVX2 copy runs only where the CPU has AVX2");
        let [w0, w1] = w;
        let share = g.shares_columns();
        let r0 = if share { run_from_scalar::<M, TRACK, true>(m, read, g, band, w0, starts[0], snap_at) } else { run_from_scalar::<M, TRACK, false>(m, read, g, band, w0, starts[0], snap_at) };
        // SAFETY: the CPU has AVX2 (asserted above).
        let r1 = unsafe {
            if share {
                run_from_avx2::<M, TRACK, true>(m, read, g, band, w1, starts[1], snap_at)
            } else {
                run_from_avx2::<M, TRACK, false>(m, read, g, band, w1, starts[1], snap_at)
            }
        };
        let out = |ws: &Workspace, r: GraphRun| -> FillOut {
            let c = if share { ws.columns.cells } else { band.cells };
            (ws.a[..c].to_vec(), ws.e[..c].to_vec(), ws.f[..c].to_vec(), ws.ends.clone(), snap_at.map(|_| ws.snap.clone()), (r.score, r.end, r.clipped))
        };
        out(&*w0, r0) == out(&*w1, r1)
    }

    /// The fill's two copies ([`fills_agree`]) on a run of graph `g` with its snapshot at base
    /// `q`, then on runs of `g1` (laid out as `g`, its bases the same before `q`) started from
    /// those columns: each copy from its own source's, and each from the other copy's. Whether
    /// each of the three agrees.
    #[cfg(target_arch = "x86_64")]
    #[allow(clippy::too_many_arguments)]
    fn chain_agrees<const TRACK: bool>(
        read: &[u8],
        g: &Graph,
        g1: &Graph,
        band: &GraphBand,
        q: usize,
        snap_at: Option<usize>,
        src: &mut [Workspace; 2],
        ws: &mut [Workspace; 2],
    ) -> [bool; 3] {
        let [s0, s1] = &mut *src;
        let first = fills_agree::<ShortReads, TRACK>(&ShortReads, read, g, band, [s0, s1], [None, None], Some(q));
        let (s0, s1) = (&src[0], &src[1]);
        let [w0, w1] = &mut *ws;
        let own = fills_agree::<ShortReads, TRACK>(&ShortReads, read, g1, band, [&mut *w0, &mut *w1], [Some((s0, q)), Some((s1, q))], snap_at);
        let other = fills_agree::<ShortReads, TRACK>(&ShortReads, read, g1, band, [w0, w1], [Some((s1, q)), Some((s0, q))], snap_at);
        [first, own, other]
    }

    /// The fill's two copies compared over `cases` random inputs from `seed`: the column
    /// programme's graphs, reads and bands, with and without the edge flag, under both cost
    /// models, a snapshot now and then; and runs started from the columns of a graph laid out
    /// alike ([`chain_agrees`]). The runs compared alone, those started from another's columns,
    /// and those whose outputs differ.
    #[cfg(target_arch = "x86_64")]
    fn avx2_against_scalar(seed: u64, cases: u64) -> (usize, usize, usize) {
        fn alone<M: ErrorModel>(m: &M, read: &[u8], g: &Graph, band: &GraphBand, ws: &mut [Workspace; 2], st: &mut u64, seen: &mut (usize, usize, usize)) {
            let snap_at = (roll(st, 3) == 0).then(|| band.v0 + roll(st, (band.v1 - band.v0 + 1) as u64) as usize);
            let [w0, w1] = ws;
            for same in [
                fills_agree::<M, true>(m, read, g, band, [&mut *w0, &mut *w1], [None, None], snap_at),
                fills_agree::<M, false>(m, read, g, band, [&mut *w0, &mut *w1], [None, None], snap_at),
            ] {
                seen.0 += 1;
                seen.2 += usize::from(!same);
            }
        }
        let mut st = seed;
        // one pair of workspaces throughout, as a thread's pool keeps them
        let (mut ws, mut src) = ([Workspace::default(), Workspace::default()], [Workspace::default(), Workspace::default()]);
        let mut seen = (0, 0, 0);
        for _ in 0..cases {
            let g = random_graph(&mut st);
            let (read, rp) = random_read(&g, &mut st);
            let half = (roll(&mut st, 5) != 0).then(|| roll(&mut st, 24) as i64);
            let (lo, hi) = (rp[0], *rp.last().unwrap());
            let trim = if roll(&mut st, 4) == 0 { (i64::MIN / 4, i64::MAX / 4) } else { (lo - roll(&mut st, 70) as i64, hi + 1 + roll(&mut st, 70) as i64) };
            let band = GraphBand::new(&g, &rp, half, trim);
            alone(&ShortReads, &read, &g, &band, &mut ws, &mut st, &mut seen);
            alone(&OddCosts, &read, &g, &band, &mut ws, &mut st, &mut seen);
            // a graph laid out alike, its bases changed from some base on
            let mut g1 = g.clone();
            let p = roll(&mut st, g1.len() as u64) as usize;
            for v in p..(p + 1 + roll(&mut st, 3) as usize).min(g1.len()) {
                g1.bases[v] = b"ACGT"[roll(&mut st, 4) as usize];
            }
            let Some(until) = g.layout_until(&g1) else { continue };
            let q = band.v0 + roll(&mut st, (until.clamp(band.v0, band.v1) - band.v0 + 1) as u64) as usize;
            let snap_at = (roll(&mut st, 2) == 0).then(|| q + roll(&mut st, (band.v1 - q + 1) as u64) as usize);
            let tracked = chain_agrees::<true>(&read, &g, &g1, &band, q, snap_at, &mut src, &mut ws);
            let untracked = chain_agrees::<false>(&read, &g, &g1, &band, q, snap_at, &mut src, &mut ws);
            for same in tracked.into_iter().chain(untracked) {
                seen.1 += 1;
                seen.2 += usize::from(!same);
            }
        }
        seen
    }

    #[test]
    fn the_avx2_fill_is_the_scalar_fill_cell_for_cell() {
        // the fill's two copies on one input, every output compared (A, E and F per cell, the
        // best ends, the snapshot, the score, its end and the edge flag): runs alone and runs
        // started from another's columns, with and without the edge flag, under both cost models
        #[cfg(target_arch = "x86_64")]
        {
            if !std::arch::is_x86_feature_detected!("avx2") {
                eprintln!("the AVX2 fill: this CPU has no AVX2, so the test did not run");
                return;
            }
            let (alone, chained, differ) = avx2_against_scalar(0x5eed_a5c2_f111_0001, 3000);
            assert_eq!(alone, 12_000, "the runs compared alone");
            assert!(chained > 12_000, "the runs compared started from another's columns ({chained})");
            assert_eq!(differ, 0, "runs whose outputs differ, of {}", alone + chained);
        }
        #[cfg(not(target_arch = "x86_64"))]
        eprintln!("the AVX2 fill is x86-64 only: the test did not run");
    }

    #[test]
    fn a_break_in_the_avx2_fill_is_found_cell_for_cell() {
        // the comparison catches a copy that gives one cell otherwise (a test-only break in the
        // AVX2 copy, after it runs)
        #[cfg(target_arch = "x86_64")]
        {
            if !std::arch::is_x86_feature_detected!("avx2") {
                eprintln!("the AVX2 fill: this CPU has no AVX2, so the test did not run");
                return;
            }
            AVX2_BREAK.with(|b| b.set(true));
            let (alone, chained, differ) = avx2_against_scalar(0x5eed_a5c2_f111_0002, 200);
            AVX2_BREAK.with(|b| b.set(false));
            assert!(differ * 2 > alone + chained, "runs found to differ ({differ} of {})", alone + chained);
        }
        #[cfg(not(target_arch = "x86_64"))]
        eprintln!("the AVX2 fill is x86-64 only: the test did not run");
    }

    #[test]
    fn the_diagonal_and_its_first_predecessor_come_from_one_pass_as_from_two() {
        // random predecessors' cells (absent ones, ties, `NEG` and values below it): the one
        // pass's greatest value and first item are the greatest of the values and the first item
        // holding it found again, as the walk back found them in two passes
        let mut st = 0x7105_f1a6_d1ff_0005u64;
        let (mut tied, mut none) = (0usize, 0usize);
        for case in 0..20_000u64 {
            let n = roll(&mut st, 6) as u32;
            let cells: Vec<(u32, Option<i32>)> = (0..n)
                .map(|u| {
                    let a = match roll(&mut st, 6) {
                        0 => None,
                        1 => Some(NEG),
                        2 => Some(NEG - 1 - roll(&mut st, 3) as i32),
                        _ => Some(roll(&mut st, 4) as i32 - 2),
                    };
                    (u, a)
                })
                .collect();
            let mut diag = NEG;
            for a in cells.iter().filter_map(|c| c.1) {
                diag = diag.max(a);
            }
            let first = cells.iter().find(|c| c.1 == Some(diag)).map(|c| c.0);
            assert_eq!(greatest_and_first(cells.iter().filter_map(|&(u, a)| a.map(|a| (u, a)))), (diag, first), "case {case}: {cells:?}");
            tied += usize::from(cells.iter().filter(|c| c.1 == Some(diag)).count() > 1);
            none += usize::from(first.is_none() && cells.iter().any(|c| c.1.is_some()));
        }
        assert!(tied > 2_000 && none > 200, "{tied} cases tying for the greatest, {none} with values and none taken");
    }

    #[test]
    fn the_walk_meets_ties_whose_edge_flags_differ_and_keeps_the_cell_programmes_path() {
        // the path read back from the encoded cells (values only) against the cell programme's,
        // on random cases where the walk meets cells whose values tie and whose flags differ
        // (each cell counted once: 83 at this seed)
        let mut st = 0x7105_f1a6_d1ff_0003u64;
        let mut ws = Workspace::default();
        let before = TIE_FLAGS_DIFFER.with(std::cell::Cell::get);
        for case in 0..6000u64 {
            let g = random_graph(&mut st);
            let (read, rp) = random_read(&g, &mut st);
            let half = (roll(&mut st, 5) != 0).then(|| roll(&mut st, 24) as i64);
            let (lo, hi) = (rp[0], *rp.last().unwrap());
            let band = GraphBand::new(&g, &rp, half, (lo - roll(&mut st, 70) as i64, hi + 1 + roll(&mut st, 70) as i64));
            let mut w0 = Workspace::default();
            let r0 = run_reference::<ShortReads, true, true>(&ShortReads, &read, &g, &band, &mut w0);
            let r1 = run::<ShortReads, true>(&ShortReads, &read, &g, &band, &mut ws);
            let (p0, p1) = (traceback_reference(&g, &band, &w0, r0), traceback(&ShortReads, &read, &g, &band, &ws, r1, None));
            assert_eq!((r0.clipped, p0.score, &p0.rows), (r1.clipped, p1.score, &p1.rows), "case {case}");
        }
        let seen = TIE_FLAGS_DIFFER.with(std::cell::Cell::get) - before;
        assert!(seen > 30, "the walk meets ties whose flags differ ({seen})");
    }

    #[test]
    fn a_taking_state_carries_its_sources_edge_flag_from_the_snapshot() {
        // states of one frame decided together (taking columns, their sources' snapshots holding
        // the edge flag, the arrays poisoned now and then) and each alone: the same score, band
        // and path; the cases keep a flagged end from a snapshot and beat a snapshot's total
        let mut st = 0x5a9f_1a6e_0e1e_0002u64;
        let counters = [&SNAP_FLAG_KEPT, &SNAP_BEATEN, &CHAIN_TAKEN, &KIN_TAKEN, &KIN_LOWERED];
        let before: Vec<usize> = counters.iter().map(|c| c.with(std::cell::Cell::get)).collect();
        for case in 0..4000u64 {
            let graphs = random_frames(&mut st, 200, case % 2 == 1);
            let refs: Vec<&Graph> = graphs.iter().collect();
            let shares = links(&refs);
            let (read, rp, full, lies_in) = frame_read(&graphs, &mut st);
            let gr = GraphRead { seq: &read, rp: rp.clone(), span: (rp[0], rp[rp.len() - 1] + 1), free_shift: 0, full, long: true, lies_in };
            let mut wss: Vec<Workspace> = (0..graphs.len()).map(|_| Workspace::default()).collect();
            if case % 3 == 0 {
                POISON.with(|p| p.set((case + 7, 0)));
            }
            let all = cert_off(|| decided_states(&ShortReads, &gr, &refs, &shares, &mut wss));
            POISON.with(|p| p.set((0, 0)));
            for (k, g) in graphs.iter().enumerate() {
                let mut ws = Workspace::default();
                let one = cert_off(|| decided(&ShortReads, &gr, g, &mut ws));
                assert_eq!(all[k], one, "case {case} state {k}: score and band");
                let (p0, p1) = (kept_path(&ShortReads, &gr, g, one.1, &ws), kept_path(&ShortReads, &gr, g, all[k].1, &wss[k]));
                assert_eq!((p0.score, &p0.rows, p0.copy, p0.reach), (p1.score, &p1.rows, p1.copy, p1.reach), "case {case} state {k}: path");
            }
        }
        let seen: Vec<usize> = counters.iter().zip(&before).map(|(c, b)| c.with(std::cell::Cell::get) - b).collect();
        assert!(seen.iter().all(|&n| n > 0), "a flagged end kept from a snapshot, a snapshot's total beaten, chained columns, the root's columns, the root's columns before a taker's base ({seen:?})");
    }

    #[test]
    fn a_copy_check_from_an_earlier_states_check_is_the_full_check() {
        // two graphs of one frame over one band (the same bases in reach): the check from the
        // other's lanes is the full check, whether the other found a copy before the first base
        // where their bases differ, at or past it, or none, and with no such base in the band;
        // the band as the judge builds it for the read (a zone's copies barred where the read is
        // held to the other), its reach now and then cut close to the read
        let mut st = 0x7777_5eed_c0b1_0002u64;
        let mut seen = [0usize; 7];
        for case in 0..6000u64 {
            let graphs = random_frames(&mut st, 220, case % 2 == 1);
            let refs: Vec<&Graph> = graphs.iter().collect();
            let shares = links(&refs);
            let (mut read, rp, _, lies_in) = frame_read(&graphs, &mut st);
            if roll(&mut st, 3) == 0 && read.len() > 25 {
                let k = roll(&mut st, read.len() as u64) as usize;
                read[k] = WILD;
            }
            let Some(l) = Lanes::of(&read) else { continue };
            let half = Some(roll(&mut st, 20) as i64);
            let by = if roll(&mut st, 2) == 0 { roll(&mut st, 30) as i64 } else { 150 };
            let trim = (rp[0] - by, rp[rp.len() - 1] + by);
            let gr = GraphRead { seq: &read, rp: rp.clone(), span: (rp[0], rp[rp.len() - 1] + 1), free_shift: 0, full: false, long: true, lies_in };
            let root = |i: usize| shares[i].kin.map_or(i, |kin| kin.root);
            let differs = |i: usize| shares[i].kin.and_then(|kin| kin.bases);
            for j in 0..graphs.len() {
                let band = GraphBand::reading(&graphs[j], &gr, half, trim);
                let barring = band.barred.iter().any(|&b| b);
                let cut = (band.v0..band.v1).any(|v| !band.reached(&graphs[j], v));
                let (mut reach, mut states) = (Vec::new(), Vec::new());
                let hit = l.scan(&graphs[j], &band, &mut reach, &mut states);
                for i in (0..graphs.len()).filter(|&i| i != j && root(i) == root(j)) {
                    let g = &graphs[i];
                    if (band.v0..band.v1).any(|v| band.reached(g, v) != reach[v - band.v0]) {
                        continue;
                    }
                    let seeds = hull(differs(i), differs(j));
                    let first = seeds.map(|(a, b)| (a.max(band.v0), b.min(band.v1.max(1) - 1))).filter(|&(a, b)| a <= b && a < band.v1).map(|(a, _)| a);
                    seen[match (first, hit) {
                        (None, _) => 0,
                        (Some(_), None) => 1,
                        (Some(d), Some(h)) if h < d => 2,
                        _ => 3,
                    }] += 1;
                    let want = copy_off_band_lanes(&read, g, &band);
                    assert_eq!(want, copy_off_band_reference(&read, g, &band), "case {case}: the two full checks");
                    let mut own = vec![u64::MAX; 7];
                    assert_eq!(l.scan_after(g, &band, &reach, &states, hit, seeds, &mut own), want, "case {case} state {i} from {j}: the check");
                    seen[4] += usize::from(want);
                    seen[5] += usize::from(barring);
                    seen[6] += usize::from(cut);
                }
            }
        }
        assert!(
            seen.iter().all(|&n| n > 100),
            "the cases cover no base differing in the band, none found, found before, at or past it, copies, a copy barred, the reach cut ({seen:?})"
        );
    }

    #[test]
    fn a_graph_laid_out_out_of_order_is_scored_by_the_reference_programme() {
        // A base whose predecessor lies after it (none the builder makes from a site): the
        // column programme needs every predecessor first, so the reference one runs.
        let mut b = GraphBuilder::default();
        let x = b.segment(None, (0, 3), b"ACG".to_vec());
        let y = b.segment(None, (3, 6), b"TTA".to_vec());
        b.edge(x, y);
        let mut g = b.finish();
        assert!(g.topological);
        g.pred_off = vec![0, 1, 2, 3, 4, 5, 6];
        g.preds = vec![4, 0, 1, 2, 3, 4];
        g.topological = false;
        let gr = GraphRead { seq: b"ACGTA", rp: (0..5).collect(), span: (0, 5), free_shift: 0, full: false, long: true, lies_in: None };
        let mut ws = Workspace::default();
        let (s0, h0, p0) = decided_reference(&gr, &g);
        let (s1, h1) = decided(&ShortReads, &gr, &g, &mut ws);
        assert_eq!((s0, h0), (s1, h1));
        let p1 = path(&ShortReads, &gr, &g, h1, &mut ws);
        assert_eq!((p0.score, p0.rows), (p1.score, p1.rows));
    }

    /// The certificate against both programmes over one band (`ws`: the column programme's
    /// arrays; the cell programme's, with its edge flag and directions, beside them): it
    /// certifies exactly where the score is its level or more, and there gives the score, its
    /// end, every cell scoring it in the programme's order, the edge flag, every cell's A, E and
    /// F of the level or more (below the level where the programme's is), and the path and its
    /// steps traced back, as the programmes do. `wc` holds the certificate. Whether it certified.
    fn same_certificate(read: &[u8], g: &Graph, band: &GraphBand, ws: &mut Workspace, wc: &mut Workspace, case: u64) -> bool {
        let mut w0 = Workspace::default();
        let r0 = run_reference::<ShortReads, true, true>(&ShortReads, read, g, band, &mut w0);
        let r1 = run::<ShortReads, false>(&ShortReads, read, g, band, ws);
        // the band the column programme's cells are read back through
        let kept = ws.kept_band(g, std::rc::Rc::new(band.clone()));
        // ([`touches_edge`] marks kept cells, so it walks no graph whose bases share them)
        let flag = if g.shares_columns() { edge_search(&ShortReads, read, g, &kept, ws, false) } else { touches_edge(&ShortReads, read, g, &kept, ws) };
        assert_eq!((r0.score, r0.end, r0.clipped), (r1.score, r1.end, flag), "the programmes, case {case}");
        let Some(rc) = cert::certify(&ShortReads, read, g, band, wc) else {
            assert!(r0.score < cert::LEVEL, "case {case}: no certificate for a score of {}", r0.score);
            return false;
        };
        assert!(r0.score >= cert::LEVEL, "case {case}: a certificate for a score of {}", r0.score);
        assert_eq!((rc.score, rc.end, rc.clipped), (r0.score, r0.end, false), "score and end, case {case}");
        assert_eq!(wc.ends, ws.ends, "every cell scoring it, case {case}");
        assert_eq!(edge_search(&ShortReads, read, g, band, wc, true), r0.clipped, "edge flag, case {case}");
        let (open, ext) = (ShortReads.gap_open(), ShortReads.gap_extend());
        for v in band.v0..band.v1 {
            let (lo, hi) = (band.lo[v - band.v0], band.hi[v - band.v0]);
            // the cell programme keeps no F: F by its rule, over the cell programme's A
            let mut f = NEG;
            for i in lo..=hi {
                let x = band.cell(v, i).expect("a cell of the band");
                f = if i > lo { (w0.a[band.cell(v, i - 1).expect("the cell above")] - open).max(f - ext) } else { NEG };
                let y = kept.cell(v, i).expect("a cell the run kept");
                let cells = [("A", w0.a[x], value(ws.a[y]), wc.cert.a(v, i, x)), ("E", w0.e[x], value(ws.e[y]), wc.cert.e(v, i, x)), ("F", f, value(ws.f[y]), wc.cert.f(v, i, x))];
                for (what, reference, column, got) in cells {
                    assert_eq!(reference, column, "{what} of base {v} row {i}, case {case}");
                    if reference >= cert::LEVEL {
                        assert_eq!(got, reference, "{what} of base {v} row {i}, case {case}");
                    } else {
                        assert!(got < cert::LEVEL, "{what} of base {v} row {i}: {got} for {reference}, case {case}");
                    }
                }
            }
        }
        let n = read.len();
        let fresh = || PathSteps { score: r0.score, steps: vec![Step::LeftOver; n], skipped_after: vec![0u32; n] };
        let p0 = traceback_reference(g, band, &w0, r0);
        let (mut s1, mut sc) = (fresh(), fresh());
        let p1 = traceback(&ShortReads, read, g, &kept, ws, r1, Some(&mut s1));
        let pc = traceback_in(&ShortReads, read, g, band, &wc.lead, &wc.cert, rc, Some(&mut sc));
        assert_eq!((pc.score, &pc.rows, pc.copy, pc.reach), (p0.score, &p0.rows, p0.copy, p0.reach), "path, case {case}");
        assert_eq!((p1.score, &p1.rows, p1.copy, p1.reach), (p0.score, &p0.rows, p0.copy, p0.reach), "path of the columns, case {case}");
        assert_eq!(sc, s1, "steps, case {case}");
        true
    }

    /// What the certificate cases reached: certified, not certified, certified and touching the
    /// band's edge, certified with the read left over whole as good (no end), columns of more
    /// than one word, a base outside A, C, G, T and N in the read or in a column of the band,
    /// such a base of the graph in a column past the first word of rows; bands the certificate
    /// says nothing of that fall at a floor of the level or more.
    #[derive(Default, Debug)]
    struct CertSeen {
        certified: usize,
        open: usize,
        clipped: usize,
        no_end: usize,
        words: usize,
        other: usize,
        odd_words: usize,
        fell: usize,
    }

    fn certificate_case(read: &[u8], g: &Graph, band: &GraphBand, ws: &mut Workspace, wc: &mut Workspace, case: u64, seen: &mut CertSeen) {
        let certified = same_certificate(read, g, band, ws, wc, case);
        same_stand(read, g, band, ws, wc, case, seen);
        if certified {
            let odd = |b: u8| !b"ACGTN".contains(&b);
            let held = |v: usize| band.lo[v - band.v0] <= band.hi[v - band.v0];
            seen.certified += 1;
            seen.clipped += usize::from(edge_search(&ShortReads, read, g, band, wc, true));
            seen.no_end += usize::from(run::<ShortReads, false>(&ShortReads, read, g, band, ws).end.is_none());
            seen.words += usize::from((band.v0..band.v1).any(|v| held(v) && band.lo[v - band.v0] / 64 != band.hi[v - band.v0] / 64));
            seen.other += usize::from(read.iter().any(|&b| odd(b)) || (band.v0..band.v1).any(|v| held(v) && odd(g.bases[v])));
            seen.odd_words += usize::from((band.v0..band.v1).any(|v| held(v) && odd(g.bases[v]) && band.hi[v - band.v0] >= 64));
        } else {
            seen.open += 1;
        }
    }

    /// The certificate's answer for a band ([`certified`]) against the programme's stand test
    /// (its run, the edge flag where the score reaches the floor, the copy check), on floors
    /// about the level: a band stands on the certificate where it
    /// stands on the programme, with the programme's run, and the certificate leaves a band to
    /// the programme only where it scores below the level and the floor is below it too.
    fn same_stand(read: &[u8], g: &Graph, band: &GraphBand, ws: &mut Workspace, wc: &mut Workspace, case: u64, seen: &mut CertSeen) {
        let gr = GraphRead { seq: read, rp: Vec::new(), span: (0, 0), free_shift: 0, full: false, long: true, lies_in: None };
        for floor in [0, -4, cert::LEVEL, cert::LEVEL - 1, -16] {
            let r = run_tracked(&ShortReads, read, g, band, ws, floor);
            let stands = !r.clipped && r.score >= floor && (r.score == 0 || !copy_off_band(read, g, band));
            match certified(&ShortReads, &gr, g, band, wc, floor) {
                Certified::Stands(rc) => {
                    assert!(stands, "floor {floor}: the certificate stands where the programme falls, case {case}");
                    assert_eq!((rc.score, rc.end, rc.clipped), (r.score, r.end, r.clipped), "floor {floor}: the run, case {case}");
                }
                Certified::Falls => {
                    assert!(!stands, "floor {floor}: the certificate falls where the programme stands, case {case}");
                    seen.fell += usize::from(r.score < cert::LEVEL);
                }
                Certified::Open => assert!(r.score < cert::LEVEL && floor < cert::LEVEL, "floor {floor}: open at a score of {}, case {case}", r.score),
            }
        }
    }

    #[test]
    fn the_certificate_is_the_programme_at_its_level_on_random_graphs_reads_and_bands() {
        // Random graphs and reads (substitutions, indels, masked bases on either side, bases
        // outside A, C, G, T and N, reads masked nearly whole, junk ends, reads placed off their
        // path), bands from none to the full, small and of a site's size (reads across a word of
        // rows), and a zone laid out twice with copies barred: the certificate is the programmes'
        // run at its level, and says nothing below it; its answer for a band is the programme's
        // stand test. One pair of workspaces throughout.
        let mut st = 0xce27_1f1c_a7e0_0001u64;
        let (mut ws, mut wc) = (Workspace::default(), Workspace::default());
        let mut seen = CertSeen::default();
        let odd = |st: &mut u64| b"RaYc"[roll(st, 4) as usize];
        for case in 0..6000u64 {
            let mut g = random_graph(&mut st);
            let (mut read, rp) = random_read(&g, &mut st);
            if roll(&mut st, 12) == 0 {
                let v = roll(&mut st, g.len() as u64) as usize;
                g.bases[v] = odd(&mut st);
            }
            if roll(&mut st, 12) == 0 {
                let k = roll(&mut st, read.len() as u64) as usize;
                read[k] = odd(&mut st);
            }
            if roll(&mut st, 25) == 0 {
                let keep = roll(&mut st, 3) as usize;
                read.iter_mut().skip(keep).for_each(|b| *b = WILD);
            }
            let half = match roll(&mut st, 5) {
                0 => None,
                _ => Some(roll(&mut st, 24) as i64),
            };
            let (lo, hi) = (rp[0], *rp.last().unwrap());
            let trim = match roll(&mut st, 4) {
                0 => (i64::MIN / 4, i64::MAX / 4),
                _ => (lo - roll(&mut st, 70) as i64, hi + 1 + roll(&mut st, 70) as i64),
            };
            let band = GraphBand::new(&g, &rp, half, trim);
            certificate_case(&read, &g, &band, &mut ws, &mut wc, case, &mut seen);
        }
        // a site's size: reads across a word of rows (63 to 129 bases and longer), three bands each
        for case in 0..150u64 {
            let g = random_graph_of(&mut st, 700, 40);
            let (read, rp) = loop {
                let (read, rp) = random_read_of(&g, &mut st, 200);
                if case % 3 != 0 || [63, 64, 65, 127, 128, 129].contains(&read.len()) || roll(&mut st, 40) == 0 {
                    break (read, rp);
                }
            };
            let (lo, hi) = (rp[0], *rp.last().unwrap());
            for half in [Some(16), Some(40 + roll(&mut st, 40) as i64), None] {
                let band = GraphBand::new(&g, &rp, half, (lo - 170, hi + 170));
                certificate_case(&read, &g, &band, &mut ws, &mut wc, 10_000 + case, &mut seen);
            }
        }
        // reads of 60 to 200 bases along a path with at most two changes (scores the level
        // reaches, over rows past a word), placed a few bases off, three bands each
        for case in 0..300u64 {
            let mut g = random_graph_of(&mut st, 700, 40);
            let mut v = roll(&mut st, (g.len() / 3).max(1) as u64) as usize;
            let mut path = vec![v];
            while !g.succs(v).is_empty() {
                v = g.succs(v)[roll(&mut st, g.succs(v).len() as u64) as usize] as usize;
                path.push(v);
            }
            let take = (60 + roll(&mut st, 141) as usize).min(path.len());
            let mut read: Vec<u8> = path[..take].iter().map(|&v| if g.bases[v] == WILD { b"ACGT"[roll(&mut st, 4) as usize] } else { g.bases[v] }).collect();
            for _ in 0..roll(&mut st, 3) {
                let k = roll(&mut st, read.len() as u64) as usize;
                read[k] = base(&mut st);
            }
            // a base outside A, C, G, T and N on the path past the first word of rows, the
            // read's base there the same or not
            if take > 70 && roll(&mut st, 3) == 0 {
                let k = 64 + roll(&mut st, (take - 64) as u64) as usize;
                g.bases[path[k]] = odd(&mut st);
                if roll(&mut st, 2) == 0 {
                    read[k] = g.bases[path[k]];
                }
            }
            let shift = roll(&mut st, 7) as i64 - 3;
            let mut last = i64::MIN;
            let rp: Vec<i64> = path[..take].iter().map(|&v| {
                last = last.max(g.coord[v] + shift);
                last
            }).collect();
            let (lo, hi) = (rp[0], *rp.last().unwrap());
            for half in [Some(16), Some(40 + roll(&mut st, 40) as i64), None] {
                let band = GraphBand::new(&g, &rp, half, (lo - 170, hi + 170));
                certificate_case(&read, &g, &band, &mut ws, &mut wc, 15_000 + case, &mut seen);
            }
        }
        // a zone laid out twice, a read held to one copy (the other barred) or free
        let (g, reference, _, _) = two_copies_of_a_zone();
        for case in 0..400u64 {
            let s = roll(&mut st, 12) as usize;
            let e = (s + 8 + roll(&mut st, 12) as usize).min(reference.len());
            let mut read = reference[s..e].to_vec();
            for _ in 0..roll(&mut st, 3) {
                let k = roll(&mut st, read.len() as u64) as usize;
                read[k] = base(&mut st);
            }
            let rp: Vec<i64> = (s as i64..e as i64).collect();
            let lies_in = match roll(&mut st, 4) {
                0 => None,
                1 => Some((vec![7], Vec::new())),
                2 => Some((Vec::new(), Vec::new())),
                _ => Some((vec![9], Vec::new())),
            };
            let gr = GraphRead { seq: &read, rp: rp.clone(), span: (s as i64, e as i64), free_shift: 0, full: false, long: true, lies_in };
            let half = (roll(&mut st, 3) != 0).then(|| roll(&mut st, 6) as i64);
            let band = GraphBand::reading(&g, &gr, half, (s as i64 - 30, e as i64 + 30));
            certificate_case(&read, &g, &band, &mut ws, &mut wc, 20_000 + case, &mut seen);
        }
        let CertSeen { certified, open, clipped, no_end, words, other, odd_words, fell } = seen;
        assert!(certified > 3_000 && open > 2_000 && clipped > 300 && no_end > 100 && words > 300 && other > 200 && odd_words > 100 && fell > 4_000, "{seen:?}");
    }

    #[test]
    fn the_generic_walks_over_the_arrays_keep_step_with_the_programmes_own_walks() {
        // The programme's bands are walked by their own code ([`sources`], [`touches_edge`],
        // [`traceback`]); the certificate's by the walks over any cells ([`edge_walk`],
        // [`traceback_in`]). Over the programme's arrays the two give the same edge flag, path
        // and steps, on random graphs and reads and on reads across a word of rows.
        let mut st = 0x9a1c_5e7e_0b5e_7e01u64;
        let mut ws = Workspace::default();
        let (mut clipped, mut inside, mut ended) = (0usize, 0usize, 0usize);
        for case in 0..4000u64 {
            let (g, read, rp, half, trim) = if case % 10 == 9 {
                let g = random_graph_of(&mut st, 700, 40);
                let (read, rp) = random_read_of(&g, &mut st, 200);
                let (lo, hi) = (rp[0], *rp.last().unwrap());
                let half = [Some(16), Some(40 + roll(&mut st, 40) as i64), None][roll(&mut st, 3) as usize];
                (g, read, rp, half, (lo - 170, hi + 170))
            } else {
                let g = random_graph(&mut st);
                let (read, rp) = random_read(&g, &mut st);
                let (lo, hi) = (rp[0], *rp.last().unwrap());
                let half = (roll(&mut st, 5) != 0).then(|| roll(&mut st, 24) as i64);
                let trim = if roll(&mut st, 4) == 0 { (i64::MIN / 4, i64::MAX / 4) } else { (lo - roll(&mut st, 70) as i64, hi + 1 + roll(&mut st, 70) as i64) };
                (g, read, rp, half, trim)
            };
            let band = GraphBand::new(&g, &rp, half, trim);
            let r = run::<ShortReads, false>(&ShortReads, &read, &g, &band, &mut ws);
            let own = touches_edge(&ShortReads, &read, &g, &band, &mut ws);
            assert_eq!(edge_search(&ShortReads, &read, &g, &band, &mut ws, false), own, "edge flag, case {case}");
            if own {
                clipped += 1;
            } else {
                inside += 1;
            }
            let n = read.len();
            let fresh = || PathSteps { score: r.score, steps: vec![Step::LeftOver; n], skipped_after: vec![0u32; n] };
            let (mut s0, mut s1) = (fresh(), fresh());
            let p0 = traceback(&ShortReads, &read, &g, &band, &ws, r, Some(&mut s0));
            let p1 = traceback_in(&ShortReads, &read, &g, &band, &ws.lead, &ws.arrays(), r, Some(&mut s1));
            assert_eq!((p0.score, &p0.rows, p0.copy, p0.reach), (p1.score, &p1.rows, p1.copy, p1.reach), "path, case {case}");
            assert_eq!(s0, s1, "steps, case {case}");
            ended += usize::from(r.end.is_some());
        }
        assert!(clipped > 300 && inside > 1_500 && ended > 3_000, "clipped {clipped}, inside {inside}, ended {ended}");
    }

    #[test]
    fn every_pair_of_bytes_costs_in_the_certificate_what_it_costs_in_the_programme() {
        // The certificate builds in the short reads' costs (a mismatch 4, nothing where either
        // base is masked or the bytes are the same; a base left over 4, nothing where masked; a
        // gap of k bases 6 + k), not only their constants: a graph base of every byte against a
        // read base of every byte, in the read's first row, in its second after a base left
        // over, and in a row past the first word, is the programme's cell for cell.
        assert_eq!((ShortReads.gap_open(), ShortReads.gap_extend()), (7, 1), "a gap's costs");
        let (mut ws, mut wc) = (Workspace::default(), Workspace::default());
        let mut certified = 0usize;
        for h in 0..=255u8 {
            let mut b = GraphBuilder::default();
            b.segment(None, (0, 1), vec![h]);
            let g = b.finish();
            for r in 0..=255u8 {
                for read in [vec![r], vec![r, r], [vec![WILD; 69], vec![r]].concat()] {
                    let rp = vec![0i64; read.len()];
                    let band = GraphBand::new(&g, &rp, None, (i64::MIN / 4, i64::MAX / 4));
                    assert_eq!((band.lo[0], band.hi[0]), (1, read.len() as u32), "the band holds every row");
                    certified += usize::from(same_certificate(&read, &g, &band, &mut ws, &mut wc, u64::from(h) << 8 | u64::from(r)));
                }
            }
        }
        assert_eq!(certified, 3 * 256 * 256, "every case scores the level or more");
    }

    #[test]
    fn the_certificate_holds_an_end_on_a_words_last_row_and_a_start_at_its_level() {
        // Two edges random cases seldom reach, each the programmes' run ([`same_certificate`]).
        // (1) The only best end on the last row of a word, the first row whose read left over
        // reaches the level: a read whose first 63 (127) bases are the graph's and whose last two
        // fall past it (-8). (2) The only cell of the level or more from a start of the level
        // exactly (two read bases left over before it, -8), in a column after every column with an
        // earlier start and past every successor of a column with a cell of the level or more: the
        // score -8 comes from that start alone. Each base of (2) holds its own read base's row.
        let mut st = 0x5eed_ed9e_0000_0001u64;
        let mut seq = |len: usize| -> Vec<u8> { (0..len).map(|_| b"ACGT"[roll(&mut st, 4) as usize]).collect() };
        let trim = (i64::MIN / 4, i64::MAX / 4);
        let (mut ws, mut wc) = (Workspace::default(), Workspace::default());
        for len in [63usize, 127] {
            let hap = seq(len);
            let g = linear(&hap);
            let read: Vec<u8> = hap.iter().chain(b"AC").copied().collect();
            let rp: Vec<i64> = (0..read.len() as i64).collect();
            let band = GraphBand::new(&g, &rp, None, trim);
            assert!(same_certificate(&read, &g, &band, &mut ws, &mut wc, len as u64), "certified, {len}");
            assert_eq!(wc.ends, vec![(len as u32, len as u32 - 1)], "the one end, on row {len}");
            assert_eq!(cert::certify(&ShortReads, &read, &g, &band, &mut wc).map(|r| r.score), Some(cert::LEVEL));
        }
        let hap = seq(30);
        let g = linear(&hap);
        for junk in [*b"TT", *b"GA", [hap[0], hap[1]]] {
            let read: Vec<u8> = junk.iter().chain(&hap[10..22]).copied().collect();
            let rp: Vec<i64> = [0, 1].into_iter().chain(10..22).collect();
            let band = GraphBand::new(&g, &rp, Some(0), trim);
            assert_eq!((band.lo[10], band.hi[10], band.lo[2], band.hi[2]), (3, 3, 3, 2), "base 10 holds row 3 alone; bases 2 to 9 none");
            assert!(same_certificate(&read, &g, &band, &mut ws, &mut wc, 1_000), "certified, {junk:?}");
            assert_eq!(cert::certify(&ShortReads, &read, &g, &band, &mut wc).map(|r| (r.score, r.end)), Some((cert::LEVEL, Some((14, 21)))));
        }
    }

    /// develop's two walks back over a kept run, the references the one walk is held to: the
    /// path (develop's `traceback`, a walk of its own) and the steps (develop's `kept_steps`, a
    /// second walk over the same cells).
    pub(crate) mod develop {
        use super::super::*;

        pub(super) fn traceback<M: ErrorModel>(m: &M, read: &[u8], g: &Graph, band: &GraphBand, ws: &Workspace, r: GraphRun) -> GraphPath {
            let (open, ext) = (m.gap_open(), m.gap_extend());
            let mut visited: Vec<u32> = Vec::new();
            let Some((mut i, mut v)) = r.end else {
                return GraphPath { score: r.score, rows: Vec::new(), copy: 0, reach: (i64::MAX, i64::MIN) };
            };
            let mut state = 0u8;
            while i > 0 {
                if band.cell(v as usize, i).is_none() {
                    break;
                }
                let c = sources(m, read, g, band, ws, v as usize, i);
                match state {
                    0 => {
                        visited.push(v);
                        if !c.from_a || i == 1 {
                            break;
                        }
                        let first = g.preds(v as usize).iter().copied().find(|&u| band.cell(u as usize, i - 1).is_some_and(|x| value(ws.a[x]) == c.diag));
                        let Some(u) = first else { break };
                        v = u;
                        i -= 1;
                        state = 1;
                    }
                    1 => {
                        state = if c.d == c.a {
                            0
                        } else if c.en == c.a {
                            2
                        } else {
                            3
                        }
                    }
                    2 => {
                        visited.push(v);
                        let first = g.preds(v as usize).iter().copied().find_map(|u| {
                            let x = band.cell(u as usize, i)?;
                            let (eo, ee) = (value(ws.a[x]) - open, value(ws.e[x]) - ext);
                            (eo.max(ee) == c.en).then_some((u, ee > eo))
                        });
                        let Some((u, extends)) = first else { break };
                        state = if extends { 2 } else { 1 };
                        v = u;
                    }
                    _ => {
                        state = if c.fe > c.fo { 3 } else { 1 };
                        i -= 1;
                    }
                }
            }
            let mut rows: Vec<usize> = visited.iter().filter_map(|&v| g.segment_of(v as usize).row).collect();
            rows.sort_unstable();
            rows.dedup();
            let copy = visited.iter().map(|&v| g.segment_of(v as usize).copy).find(|&c| c != 0).unwrap_or(0);
            let reach = g.reach_of(&visited);
            GraphPath { score: r.score, rows, copy, reach }
        }

        pub(crate) fn kept_path<M: ErrorModel>(m: &M, read: &GraphRead, g: &Graph, half: Option<i64>, ws: &Workspace) -> GraphPath {
            match &ws.last {
                Some((band, r)) => traceback(m, read.seq, g, band, ws, *r),
                None => path(m, read, g, half, &mut Workspace::default()),
            }
        }

        pub(crate) fn kept_steps<M: ErrorModel>(m: &M, read: &GraphRead, g: &Graph, ws: &Workspace) -> Option<PathSteps> {
            let (band, r) = ws.last.as_ref()?;
            let (open, ext) = (m.gap_open(), m.gap_extend());
            let n = read.seq.len();
            let mut steps = vec![Step::LeftOver; n];
            let mut skipped_after = vec![0u32; n];
            if let Some((mut i, mut v)) = r.end {
                let mut state = 0u8;
                while i > 0 {
                    if band.cell(v as usize, i).is_none() {
                        break;
                    }
                    let c = sources(m, read.seq, g, band, ws, v as usize, i);
                    match state {
                        0 => {
                            steps[i as usize - 1] = Step::At(v);
                            if !c.from_a || i == 1 {
                                break;
                            }
                            let first = g.preds(v as usize).iter().copied().find(|&u| band.cell(u as usize, i - 1).is_some_and(|x| value(ws.a[x]) == c.diag));
                            let Some(u) = first else { break };
                            v = u;
                            i -= 1;
                            state = 1;
                        }
                        1 => {
                            state = if c.d == c.a {
                                0
                            } else if c.en == c.a {
                                2
                            } else {
                                3
                            }
                        }
                        2 => {
                            skipped_after[i as usize - 1] += 1;
                            let first = g.preds(v as usize).iter().copied().find_map(|u| {
                                let x = band.cell(u as usize, i)?;
                                let (eo, ee) = (value(ws.a[x]) - open, value(ws.e[x]) - ext);
                                (eo.max(ee) == c.en).then_some((u, ee > eo))
                            });
                            let Some((u, extends)) = first else { break };
                            state = if extends { 2 } else { 1 };
                            v = u;
                        }
                        _ => {
                            steps[i as usize - 1] = Step::Inserted;
                            state = if c.fe > c.fo { 3 } else { 1 };
                            i -= 1;
                        }
                    }
                }
            }
            Some(PathSteps { score: r.score, steps, skipped_after })
        }
    }

    /// The path and steps of one walk against develop's two walks over the kept run's arrays
    /// (`ws0`, the read run with the certificate off): the one walk over the same run (`ws0`),
    /// and over the run with the certificate on (`ws`, which reads its sets where it decided
    /// the run); every field, and the capacity of every list (a kept programme's bytes are
    /// charged to the thread's budget by them). Counts what the case exercised: (inserted,
    /// skipped, left over, rows on the path).
    #[allow(clippy::too_many_arguments)]
    fn same_walks(gr: &GraphRead, g: &Graph, half: Option<i64>, ws: &Workspace, ws0: &Workspace, case: u64, seen: &mut [usize; 4]) {
        let (p0, s0) = (develop::kept_path(&ShortReads, gr, g, half, ws0), develop::kept_steps(&ShortReads, gr, g, ws0));
        for (on, w) in [("certificate on", ws), ("certificate off", ws0)] {
            let (p1, s1) = kept_path_steps(&ShortReads, gr, g, half, w);
            assert_eq!((p1.score, &p1.rows, p1.copy, p1.reach), (p0.score, &p0.rows, p0.copy, p0.reach), "path, {on}, case {case}");
            assert_eq!(p1.rows.capacity(), p0.rows.capacity(), "path rows' capacity, {on}, case {case}");
            assert_eq!(s1, s0, "steps, {on}, case {case}");
            if let (Some(a), Some(b)) = (&s1, &s0) {
                assert_eq!((a.steps.capacity(), a.skipped_after.capacity()), (b.steps.capacity(), b.skipped_after.capacity()), "steps' capacity, {on}, case {case}");
            }
            // the path alone is develop's too
            let p2 = kept_path(&ShortReads, gr, g, half, w);
            assert_eq!((p2.score, &p2.rows, p2.copy, p2.reach, p2.rows.capacity()), (p0.score, &p0.rows, p0.copy, p0.reach, p0.rows.capacity()), "path alone, {on}, case {case}");
        }
        if let Some(a) = &s0 {
            seen[0] += usize::from(a.steps.contains(&Step::Inserted));
            seen[1] += usize::from(a.skipped_after.iter().any(|&k| k > 0));
            seen[2] += usize::from(a.steps.contains(&Step::LeftOver));
        }
        seen[3] += usize::from(!p0.rows.is_empty());
    }

    #[test]
    fn one_walk_back_gives_the_path_and_the_steps_of_develops_two_walks() {
        // Random graphs and reads (substitutions, indels, masked bases, junk ends, reads placed
        // off their path), small and of a site's size, each graph alone and with states laid
        // out alike (their runs share first columns): the path and steps read off one walk are
        // develop's path and steps, read off two over the programme's arrays (the read run with
        // the certificate off), with the certificate on and off.
        let mut st = 0x0ddb_a11c_afe5_0001u64;
        let mut seen = [0usize; 4];
        let (mut ws, mut ws0) = (Workspace::default(), Workspace::default());
        for case in 0..6000u64 {
            let (g, take) = if case % 40 == 0 { (random_graph_of(&mut st, 700, 40), 160) } else { (random_graph(&mut st), 60) };
            let (read, rp) = random_read_of(&g, &mut st, take);
            let (lo, hi) = (rp[0], *rp.last().unwrap());
            let gr = GraphRead { seq: &read, rp: rp.clone(), span: (lo, hi + 1), free_shift: 0, full: roll(&mut st, 8) == 0, long: true, lies_in: None };
            let (_, half) = decided(&ShortReads, &gr, &g, &mut ws);
            let (_, half0) = cert_off(|| decided(&ShortReads, &gr, &g, &mut ws0));
            assert_eq!(half, half0, "band, case {case}");
            same_walks(&gr, &g, half, &ws, &ws0, case, &mut seen);
        }
        for case in 0..800u64 {
            let g0 = random_graph_of(&mut st, 200, 6);
            let mut graphs: Vec<Graph> = vec![g0.clone()];
            for _ in 0..1 + roll(&mut st, 3) {
                let mut g = g0.clone();
                let p = roll(&mut st, g.len() as u64) as usize;
                for v in p..(p + 1 + roll(&mut st, 3) as usize).min(g.len()) {
                    g.bases[v] = b"ACGT"[roll(&mut st, 4) as usize];
                }
                graphs.push(g);
            }
            let mut shares: Vec<Option<(usize, usize)>> = Vec::new();
            for k in 0..graphs.len() {
                let share = (0..k).filter(|&s| shares[s].is_none()).find_map(|s| graphs[s].layout_until(&graphs[k]).map(|p| (s, p)));
                shares.push(share);
            }
            let (read, rp) = random_read_of(&g0, &mut st, 100);
            let (lo, hi) = (rp[0], *rp.last().unwrap());
            let gr = GraphRead { seq: &read, rp: rp.clone(), span: (lo, hi + 1), free_shift: 0, full: false, long: true, lies_in: None };
            let refs: Vec<&Graph> = graphs.iter().collect();
            let mut wss: Vec<Workspace> = (0..graphs.len()).map(|_| Workspace::default()).collect();
            let mut wss0: Vec<Workspace> = (0..graphs.len()).map(|_| Workspace::default()).collect();
            let all = decided_states(&ShortReads, &gr, &refs, &laid_out(&shares), &mut wss);
            let all0 = cert_off(|| decided_states(&ShortReads, &gr, &refs, &laid_out(&shares), &mut wss0));
            assert_eq!(all, all0, "scores and bands, case {case}");
            for (k, g) in graphs.iter().enumerate() {
                same_walks(&gr, g, all[k].1, &wss[k], &wss0[k], 10_000 + case, &mut seen);
            }
        }
        // a graph not laid out in order keeps no run: the path from a programme run again, no steps
        let mut b = GraphBuilder::default();
        let x = b.segment(None, (0, 3), b"ACG".to_vec());
        let y = b.segment(None, (3, 6), b"TTA".to_vec());
        b.edge(x, y);
        let mut g = b.finish();
        g.pred_off = vec![0, 1, 2, 3, 4, 5, 6];
        g.preds = vec![4, 0, 1, 2, 3, 4];
        g.topological = false;
        let gr = GraphRead { seq: b"ACGTA", rp: (0..5).collect(), span: (0, 5), free_shift: 0, full: false, long: true, lies_in: None };
        let (_, half) = decided(&ShortReads, &gr, &g, &mut ws);
        assert!(ws.last.is_none());
        let (_, half0) = cert_off(|| decided(&ShortReads, &gr, &g, &mut ws0));
        assert_eq!(half, half0);
        same_walks(&gr, &g, half, &ws, &ws0, 99_999, &mut seen);
        let [inserted, skipped, left, rows] = seen;
        assert!(inserted > 500 && skipped > 500 && left > 1_000 && rows > 2_000, "inserted {inserted}, skipped {skipped}, left over {left}, rows {rows}");
    }

    #[test]
    fn the_states_stop_at_the_step_that_decides_the_last_of_them_as_if_run_to_the_end() {
        // Random states laid out alike (their runs share first columns), some read in full, run
        // with the step loop stopping once every state is decided and with it run to its last
        // step: every state's score, band, kept run, path and steps the same; and the loop
        // stopped early in most calls.
        let mut st = 0x335a_0a3e_57e9_0001u64;
        let mut rows = 0usize;
        let (mut calls, stopped0) = (0usize, EARLY_STOPPED.with(std::cell::Cell::get));
        for case in 0..1500u64 {
            let g0 = if case % 5 == 0 { random_graph_of(&mut st, 400, 20) } else { random_graph_of(&mut st, 200, 6) };
            let mut graphs: Vec<Graph> = vec![g0.clone()];
            for _ in 0..1 + roll(&mut st, 4) {
                let mut g = g0.clone();
                let p = roll(&mut st, g.len() as u64) as usize;
                for v in p..(p + 1 + roll(&mut st, 3) as usize).min(g.len()) {
                    g.bases[v] = b"ACGT"[roll(&mut st, 4) as usize];
                }
                graphs.push(g);
            }
            let mut shares: Vec<Option<(usize, usize)>> = Vec::new();
            for k in 0..graphs.len() {
                let share = (0..k).filter(|&s| shares[s].is_none()).find_map(|s| graphs[s].layout_until(&graphs[k]).map(|p| (s, p)));
                shares.push(share);
            }
            let (read, rp) = random_read_of(&g0, &mut st, 100);
            let (lo, hi) = (rp[0], *rp.last().unwrap());
            let gr = GraphRead { seq: &read, rp: rp.clone(), span: (lo, hi + 1), free_shift: 0, full: roll(&mut st, 10) == 0, long: true, lies_in: None };
            let refs: Vec<&Graph> = graphs.iter().collect();
            let mut wss: Vec<Workspace> = (0..graphs.len()).map(|_| Workspace::default()).collect();
            let mut wss0: Vec<Workspace> = (0..graphs.len()).map(|_| Workspace::default()).collect();
            let all = decided_states(&ShortReads, &gr, &refs, &laid_out(&shares), &mut wss);
            EARLY_STOP_OFF.with(|c| c.set(true));
            let all0 = decided_states(&ShortReads, &gr, &refs, &laid_out(&shares), &mut wss0);
            EARLY_STOP_OFF.with(|c| c.set(false));
            calls += 1;
            assert_eq!(all, all0, "scores and bands, case {case}");
            for (k, g) in graphs.iter().enumerate() {
                assert_eq!(wss[k].last_cert, wss0[k].last_cert, "the kept run's source, case {case} state {k}");
                assert_eq!(format!("{:?}", wss[k].last), format!("{:?}", wss0[k].last), "the kept band and run, case {case} state {k}");
                let (p, steps) = kept_path_steps(&ShortReads, &gr, g, all[k].1, &wss[k]);
                let (p0, steps0) = kept_path_steps(&ShortReads, &gr, g, all0[k].1, &wss0[k]);
                assert_eq!(format!("{p:?}"), format!("{p0:?}"), "the path (rows, copy, reach), case {case} state {k}");
                assert_eq!(steps, steps0, "the steps, case {case} state {k}");
                rows += usize::from(!p.rows.is_empty());
            }
        }
        let stopped = EARLY_STOPPED.with(std::cell::Cell::get) - stopped0;
        assert!(stopped * 2 > calls && stopped < calls, "{stopped} of {calls} calls stopped early");
        assert!(rows > 1_000, "paths taking rows: {rows}");
    }
}
