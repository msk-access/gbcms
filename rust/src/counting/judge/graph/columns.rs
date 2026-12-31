//! The columns a run keeps over a graph laid in copies of a zone
//! ([`super::GraphBuilder::copy`]): each different column once, shared by the bases it is equal at.
//!
//! - **Why.** Beside a long listed insertion the masks' zone is laid once per set of the length
//!   changes near it, up to 64 copies. Most columns of a copy repeat an earlier copy's, so with
//!   every column filled and kept a read's memory and time double with each change.
//! - **Places** ([`places`]). Bases share a place where they are the same base of the same allele
//!   (or of the reference), with the same letter, between the same neighbours.
//! - **A column is taken** ([`Columns::take`]) from the base of its place that filled it, where the
//!   two bases' predecessors have the same columns, one by one: it is not filled.
//! - **A column filled is compared** with those kept at its place ([`Columns::settle`]), and
//!   dropped where one is equal in every cell: copies that part at a change share again after it.
//! - **Why it is exact.** A column is a function of the read, the base's letter, the rows it
//!   holds, its predecessors' columns, and which of its rows lie on the band's edge
//!   ([`super::interior`]). The last depends on the rows its neighbours hold, before and after it.
//!   The rows a base holds are fixed by its coordinate, its reach and whether its copy is barred,
//!   and all three are the same at one place, for the base and for its neighbours: a base that
//!   holds rows is in a copy that is not barred, and so are its neighbours in that copy and outside
//!   the copies; a neighbour in another copy is in the same one for both bases.
//! - **Its best ends** (the rows whose aligned path scores best) are a function of the same, so a
//!   base that takes a column ends the best paths at the same rows. A base whose filled column is
//!   dropped may end them at others than the kept column's base does, as equal cells can come from
//!   other predecessors: it has listed its own, and the next base takes only by the predecessors
//!   of the base that filled the column.
//! - Nothing is shared between reads or states: each run starts its own list.

use super::{Graph, GraphBand};

/// No column (a base that holds no row, or outside the band), and the end of a place's list.
const NONE: u32 = u32::MAX;

/// Per base of `g`, its place, and the number of places. Two bases share one where they have the
/// same letter, coordinate and row (at the same base of its allele), and so do their predecessors
/// and their successors, one by one, each of these in the base's own copy of a zone or in none,
/// or else in the same other copy.
pub(super) fn places(g: &Graph) -> (Vec<u32>, usize) {
    let same_base = |u: usize, v: usize| {
        let (s, t) = (g.segment_of(u), g.segment_of(v));
        g.bases[u] == g.bases[v] && g.coord[u] == g.coord[v] && s.row == t.row && (s.row.is_none() || (s.span == t.span && u - s.first as usize == v - t.first as usize))
    };
    // the copy of `v`'s neighbour `w`, where it is another than `v`'s own (0: `v`'s own or none)
    let other_copy = |v: usize, w: u32| {
        let c = g.segment_of(w as usize).copy;
        if c == g.segment_of(v).copy {
            0
        } else {
            c
        }
    };
    let same_beside = |u: usize, v: usize, us: &[u32], vs: &[u32]| us.len() == vs.len() && us.iter().zip(vs).all(|(&p, &q)| other_copy(u, p) == other_copy(v, q) && same_base(p as usize, q as usize));
    let mix = |h: u64, x: u64| (h.rotate_left(5) ^ x).wrapping_mul(0x9e37_79b9_7f4a_7c15);
    let own: Vec<u64> = (0..g.len())
        .map(|v| {
            let s = g.segment_of(v);
            let row = s.row.map_or(0, |r| (r as u64 + 1) << 32 | (v as u64 - u64::from(s.first)));
            mix(mix(u64::from(g.bases[v]), g.coord[v] as u64), row)
        })
        .collect();
    // a table of the places found, by a hash of all that makes one; a place is told by its first base
    let bits = usize::BITS - g.len().leading_zeros();
    let mut table = vec![NONE; 1 << bits];
    let mut found: Vec<(u32, u32)> = Vec::new();
    let place = (0..g.len())
        .map(|v| {
            let (preds, succs) = (g.preds(v), g.succs(v));
            let beside = |h: u64, &w: &u32| mix(h, own[w as usize] ^ u64::from(other_copy(v, w)));
            let h = succs.iter().fold(preds.iter().fold(own[v], beside) ^ preds.len() as u64, beside);
            let slot = &mut table[(h >> (64 - bits)) as usize];
            let mut k = *slot;
            while let Some(&(u, next)) = found.get(k as usize) {
                let u = u as usize;
                if same_base(u, v) && same_beside(u, v, g.preds(u), preds) && same_beside(u, v, g.succs(u), succs) {
                    return k;
                }
                k = next;
            }
            found.push((v as u32, *slot));
            *slot = found.len() as u32 - 1;
            *slot
        })
        .collect();
    (place, found.len())
}

/// A column kept: its place and its base, the column kept at that place before it, and where it
/// starts in the arrays; the run's best total once it was filled and its own ends scoring that, a
/// stretch of the run's list of best ends (they stand there as long as that total is the best);
/// and, for the certificate, whether it holds a cell of its level.
#[derive(Debug, Clone, Copy)]
pub(super) struct Kept {
    place: u32,
    base: u32,
    before: u32,
    pub(super) at: u32,
    best: i32,
    ends: (u32, u32),
    pub(super) live: bool,
}

impl Kept {
    /// The ends of this column's cells among the run's best so far (`score`; `ends`), for base
    /// `v`, which takes it: where its total is still the best, its rows end the best paths at `v`
    /// too.
    pub(super) fn end_at(&self, v: usize, score: i32, ends: &mut Vec<(u32, u32)>) {
        if self.best == score {
            for k in self.ends.0..self.ends.1 {
                ends.push((ends[k as usize].0, v as u32));
            }
        }
    }
}

/// The columns of one run, base by base in the band's order.
#[derive(Debug, Default)]
pub(super) struct Columns {
    /// Per base of the band so far, its column (an index of `kept`), and where that starts in the
    /// arrays.
    of: Vec<u32>,
    starts: Vec<u32>,
    kept: Vec<Kept>,
    /// The cells (the certificate: the words) of the columns kept so far: where the next one goes.
    pub(super) cells: usize,
    /// Per place, the column kept there last. It holds where that column is of this run and of the
    /// place, so an earlier run's entries need no clearing.
    newest: Vec<u32>,
}

impl Columns {
    /// The bytes it holds on the heap (its capacities).
    pub(super) fn heap_bytes(&self) -> usize {
        (self.of.capacity() + self.starts.capacity() + self.newest.capacity()) * 4 + self.kept.capacity() * std::mem::size_of::<Kept>()
    }

    /// Tests only: every list filled with garbage from `g` (their lengths kept).
    #[cfg(test)]
    pub(super) fn poison(&mut self, g: impl Fn() -> u64) {
        for v in [&mut self.of, &mut self.starts, &mut self.newest] {
            v.iter_mut().for_each(|c| *c = g() as u32 % 64);
        }
    }

    /// Starts a run over `band` of `g`.
    pub(super) fn begin(&mut self, g: &Graph, band: &GraphBand) {
        self.kept.clear();
        self.cells = 0;
        for v in [&mut self.of, &mut self.starts] {
            v.clear();
            v.reserve_exact(band.v1 - band.v0);
        }
        if self.newest.len() < g.places {
            self.newest.resize(g.places, NONE);
        }
    }

    /// The band's next base holds no row.
    pub(super) fn skip(&mut self) {
        self.of.push(NONE);
        self.starts.push(0);
    }

    /// Where the column of the band's `c`-th base starts in the arrays.
    #[inline]
    pub(super) fn start(&self, c: usize) -> usize {
        self.starts[c] as usize
    }

    /// Every base's start, for the band the kept cells are read through ([`super::Workspace::kept_band`]);
    /// the next run makes a list of its own.
    pub(super) fn take_starts(&mut self) -> Vec<u32> {
        std::mem::take(&mut self.starts)
    }

    /// The columns kept at `place`, the last first.
    fn at_place(&self, place: u32) -> impl Iterator<Item = (u32, &Kept)> {
        let last = self.newest[place as usize];
        let mut k = if self.kept.get(last as usize).is_some_and(|c| c.place == place) { last } else { NONE };
        std::iter::from_fn(move || {
            let c = self.kept.get(k as usize)?;
            let this = k;
            k = c.before;
            Some((this, c))
        })
    }

    /// The column of `v`, the band's next base, where one kept at its place is it: each
    /// predecessor's column the same.
    pub(super) fn take(&mut self, g: &Graph, band: &GraphBand, v: usize) -> Option<Kept> {
        let of = |p: u32| (p as usize).checked_sub(band.v0).and_then(|c| self.of.get(c)).copied().unwrap_or(NONE);
        let (k, kept) = self.at_place(g.place[v]).find(|(_, c)| {
            let u = c.base as usize;
            debug_assert!(same_rows(band, u, v), "bases of one place that hold rows hold the same");
            g.preds(u).iter().zip(g.preds(v)).all(|(&p, &q)| p == q || of(p) == of(q))
        })?;
        let kept = *kept;
        self.of.push(k);
        self.starts.push(kept.at);
        Some(kept)
    }

    /// The column filled for `v`, the band's next base, `len` cells after those kept: one kept at its
    /// place with the same cells (`same`, given where that one starts) where there is one, else
    /// itself, kept with the run's best total, the stretch of its ends and whether it is `live`
    /// ([`Kept`]). Whether it is kept.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn settle(&mut self, g: &Graph, band: &GraphBand, v: usize, len: usize, best: i32, ends: (usize, usize), live: bool, same: impl Fn(usize) -> bool) -> bool {
        let place = g.place[v];
        debug_assert!(self.at_place(place).all(|(_, c)| same_rows(band, c.base as usize, v)), "bases of one place that hold rows hold the same");
        let equal = self.at_place(place).find(|(_, c)| same(c.at as usize)).map(|(k, c)| (k, c.at));
        if let Some((k, start)) = equal {
            self.of.push(k);
            self.starts.push(start);
            return false;
        }
        let before = self.at_place(place).next().map_or(NONE, |(k, _)| k);
        let (k, at) = (self.kept.len() as u32, self.cells as u32);
        self.kept.push(Kept { place, base: v as u32, before, at, best, ends: (ends.0 as u32, ends.1 as u32), live });
        self.newest[place as usize] = k;
        self.of.push(k);
        self.starts.push(at);
        self.cells += len;
        true
    }
}

/// Makes room in `cells` for `n` of them, a quarter of its length at least where it grows.
pub(super) fn grow(cells: &mut Vec<i32>, n: usize) {
    if cells.len() < n {
        let n = n.max(cells.len() + cells.len() / 4);
        cells.reserve_exact(n - cells.len());
        cells.resize(n, super::NEG2);
    }
}

/// Whether bases `u` and `v` hold the same rows of the band.
fn same_rows(band: &GraphBand, u: usize, v: usize) -> bool {
    let (x, y) = (u - band.v0, v - band.v0);
    band.lo[x] == band.lo[y] && band.hi[x] == band.hi[y]
}

#[cfg(test)]
mod tests {
    use super::super::super::haplotypes::tests::random_seq;
    use super::super::super::haplotypes::{Candidates, LongInsRule, ReadView, Row, Site};
    use super::super::super::score::WILD;
    use super::super::tests::OddCosts;
    use super::super::*;
    use crate::shared::bam_utils::oracle::Lcg;
    use rust_htslib::bam::record::Cigar;

    /// The graphs the judge lays for the insertion of `inserted` after base 299 of the contig `c`,
    /// the rows `listed` beside it and the bases `masked` masked. Where any of those rows changes
    /// the length before a masked base, the masks' zone is laid once per set of them.
    fn laid(c: Vec<u8>, inserted: &[u8], listed: Vec<Row>, masked: Vec<i64>) -> Option<Vec<Graph>> {
        let x = Row::new(299, &c[299..300], &[&c[299..300], inserted].concat());
        let read = ReadView::new(&[b'A'; 100], &[30; 100], 250, &[Cigar::Match(100)], (0, 100), 20)?;
        let candidates = Candidates { listed, masked, ..Candidates::default() };
        let site = Site::build_ins(x, &candidates, (0, c), std::slice::from_ref(&read), LongInsRule::ReadOn)?;
        Some(site.graphs.into_iter().map(|g| g.graph).collect())
    }

    #[test]
    fn a_read_beside_six_length_changes_keeps_few_of_the_copies_cells() {
        // The masks' zone is laid in 64 copies beside six listed deletions: a read's programme on
        // X's graph keeps the cells of the columns that differ, not those of every copy. Where the
        // read ends inside the insertion, at most twice the cells it keeps beside no deletion;
        // where it spans the insertion and the deletions, at most a third of the copies' cells.
        for seed in 1..=3 {
            let cells = |len: usize, changes: usize| {
                let c = random_seq(700, seed);
                // each deleted base unlike both its neighbours, so the deletion lies at one place
                let (mut listed, mut at) = (Vec::new(), 304);
                while listed.len() < changes {
                    if c[at] != c[at - 1] && c[at] != c[at + 1] {
                        listed.push(Row::new(at as i64 - 1, &c[at - 1..at + 1], &c[at - 1..at]));
                        at += 7;
                    }
                    at += 1;
                }
                let graphs = laid(c, &random_seq(len, seed + 1000), listed, vec![394]).unwrap();
                let g = &graphs[1];
                assert_eq!(g.copy_sets.len(), if changes == 0 { 1 } else { 1 + (1 << changes) }, "copy 0, and one copy per set of the deletions");
                let mut path = vec![g.coord.iter().position(|&c| c >= 230).unwrap()];
                while path.len() < 100 {
                    path.push(g.succs(path[path.len() - 1])[0] as usize);
                }
                let read: Vec<u8> = path.iter().map(|&v| if g.bases[v] == WILD { b'A' } else { g.bases[v] }).collect();
                let rp: Vec<i64> = path.iter().map(|&v| g.coord[v]).collect();
                let gr = GraphRead { seq: &read, rp: rp.clone(), span: (rp[0], rp[99] + 1), free_shift: 0, full: false, long: false, lies_in: None };
                let mut ws = Workspace::default();
                let (_, half) = cert_off(|| decided(&ShortReads, &gr, g, &mut ws));
                let laid = GraphBand::reading(g, &gr, half, bands(g, &gr).0).cells;
                let kept = &ws.last.as_ref().expect("the run the path is traced back from").0;
                assert!(changes == 0 || ws.columns.heap_bytes() > 4 * (kept.v1 - kept.v0), "the columns' lists are counted");
                (kept.cells, laid)
            };
            let ((none, _), (six, laid)) = (cells(100, 0), cells(100, 6));
            assert!(six <= 2 * none, "seed {seed}: a read ending inside the insertion keeps {six} cells beside six deletions, {none} beside none (the copies hold {laid})");
            let (six, laid) = cells(60, 6);
            assert!(3 * six <= laid, "seed {seed}: a read spanning the insertion keeps {six} cells of the copies' {laid}");
        }
    }

    /// A random site whose graphs hold copies of the masks' zone, as the judge lays them: an
    /// insertion of 2 to 90 bases, one to four listed changes in the 90 bases after it (deletions
    /// and insertions of 1 to 3 bases, substitutions) and one to four masked bases among them; now
    /// and then on a short repeat, where a column comes back alike more often and later.
    fn random_site(rng: &mut Lcg) -> Vec<Graph> {
        loop {
            let mut c = random_seq(600, rng.below(1 << 40));
            if rng.below(3) == 0 {
                let unit = 1 + rng.below(4) as usize;
                let to = 320 + rng.below(80) as usize;
                for i in 290 + unit..to {
                    c[i] = c[i - unit];
                }
            }
            let most = if rng.below(3) == 0 { 90 } else { 12 };
            let inserted = random_seq(2 + rng.below(most) as usize, rng.below(1 << 40));
            let listed = (0..1 + rng.below(4))
                .map(|_| {
                    let (at, by) = (301 + rng.below(90) as usize, 1 + rng.below(3) as usize);
                    match rng.below(5) {
                        0 => Row::new(at as i64, &c[at..at + 1], &[b"ACGT"[rng.below(4) as usize]]),
                        1 | 2 => Row::new(at as i64, &c[at..at + 1], &[&c[at..at + 1], &random_seq(by, rng.below(1 << 40))[..]].concat()),
                        _ => Row::new(at as i64, &c[at..at + 1 + by], &c[at..at + 1]),
                    }
                })
                .filter(|r| r.ref_al != r.alt_al)
                .collect();
            let masked = (0..1 + rng.below(4)).map(|_| 301 + rng.below(110) as i64).collect();
            if let Some(graphs) = laid(c, &inserted, listed, masked).filter(|g| g.iter().any(Graph::has_copies)) {
                return graphs;
            }
        }
    }

    /// The graphs of two states, REF's and one with another base before a zone laid in copies, one
    /// per set of the zone's one to four changes: 1 to 6 bases with one replaced, or all by as many
    /// or by 0 (an edge past them, which the judge's own layouts lay with a base of the row's) to 6,
    /// and one to three masks at the same column of every copy, so on another base where a change
    /// before it moves the bases. In half the graphs a copy's first three bases may stand beside a
    /// branch of its own letters, but for the last, so the base after them has one predecessor or
    /// two; and an edge may lead from them past a later copy's changes.
    fn random_zone(rng: &mut Lcg) -> Vec<Graph> {
        let longest = [4, 40][rng.below(2) as usize];
        let unit = 1 + rng.below(longest) as usize;
        let mut c = random_seq(160, rng.below(1 << 40));
        for i in unit..if rng.below(2) == 0 { 160 } else { 0 } {
            c[i] = c[i - unit];
        }
        let (mut changes, mut at) = (Vec::new(), 34);
        let most = [1, 4][rng.below(2) as usize];
        for _ in 0..1 + rng.below(most) {
            at += 1 + rng.below(12) as usize;
            let to = at + 1 + rng.below(6) as usize;
            let mut alt = c[at..to].to_vec();
            match rng.below(3) {
                0 => alt[rng.below((to - at) as u64) as usize] = b"ACGT"[rng.below(4) as usize],
                1 => alt = random_seq(to - at, rng.below(1 << 40)),
                _ => alt = random_seq(rng.below(7) as usize, rng.below(1 << 40)),
            }
            changes.push((at, to, alt));
            at = to;
        }
        let masked: Vec<usize> = (0..1 + rng.below(3)).map(|_| 30 + rng.below(at as u64 - 16) as usize).collect();
        let other = b"ACGT"[rng.below(4) as usize];
        let sets = 1usize << changes.len();
        let branches = 3 * rng.below(2);
        let beside: Vec<Option<Vec<u8>>> = (0..sets).map(|_| (rng.below(4) < branches).then(|| [random_seq(2, rng.below(1 << 40)), vec![c[32]]].concat())).collect();
        let across: Vec<usize> = (0..sets).map(|k| k + rng.below(1 + (sets - k) as u64) as usize).collect();
        let build = |state: bool| {
            let mut b = GraphBuilder::default();
            let first = b.segment(None, (0, 20), c[..20].to_vec());
            let at_state = if state { b.segment(Some(0), (20, 21), vec![other]) } else { b.segment(None, (20, 21), vec![c[20]]) };
            let head = b.segment(None, (21, 30), c[21..30].to_vec());
            b.edge(first, at_state);
            b.edge(at_state, head);
            // per copy: its first three bases and its last
            let mut laid: Vec<[usize; 2]> = Vec::new();
            for (set, branch) in beside.iter().enumerate() {
                let copy = b.copy((0..changes.len()).filter(|k| set >> k & 1 == 1).map(|k| k + 1).collect());
                let (mut last, mut from, mut column) = (head, 33, 30);
                let mut lay = |b: &mut GraphBuilder, row: Option<usize>, (s, e): (usize, usize), mut bases: Vec<u8>| -> usize {
                    for x in bases.iter_mut() {
                        *x = if masked.contains(&column) { WILD } else { *x };
                        column += 1;
                    }
                    if !bases.is_empty() {
                        let id = b.segment_in(row, (s as i64, e as i64), bases, copy);
                        b.edge(last, id);
                        last = id;
                    }
                    last
                };
                let mut ids = vec![lay(&mut b, None, (30, 33), c[30..33].to_vec())];
                let branch = branch.as_ref().map(|bases| b.segment_in(Some(9), (30, 33), bases.clone(), copy));
                for (k, (s, e, alt)) in changes.iter().enumerate().filter(|(k, _)| set >> k & 1 == 1) {
                    ids.push(lay(&mut b, None, (from, *s), c[from..*s].to_vec()));
                    lay(&mut b, Some(k + 1), (*s, *e), alt.clone());
                    from = *e;
                }
                ids.push(lay(&mut b, None, (from, at + 30), c[from..at + 30].to_vec()));
                if let Some(id) = branch {
                    b.edge(head, id);
                    b.edge(id, ids[1]);
                }
                laid.push([ids[0], ids[ids.len() - 1]]);
            }
            let tail = b.segment(None, (at as i64 + 30, 160), c[at + 30..].to_vec());
            for (k, &[first, end]) in laid.iter().enumerate() {
                b.edge(end, tail);
                if let Some(&[_, later]) = laid.get(across[k]).filter(|_| across[k] > k) {
                    b.edge(first, later);
                }
            }
            b.finish()
        };
        vec![build(false), build(true)]
    }

    /// A read of 8 to 90 bases along a path of `g` from a base 0 to 70 before `at`, with a few
    /// bases changed, left out or masked, and each base's position, now and then shifted.
    fn random_read(g: &Graph, at: i64, rng: &mut Lcg) -> (Vec<u8>, Vec<i64>) {
        let from = at - rng.below(70) as i64;
        let mut v = g.coord.iter().position(|&c| c >= from).unwrap();
        let shift = if rng.below(4) == 0 { rng.below(9) as i64 - 4 } else { 0 };
        let (mut seq, mut rp) = (Vec::new(), Vec::new());
        let take = 8 + rng.below(83) as usize;
        let errors = [0, 25, 60][rng.below(3) as usize];
        while seq.len() < take && !g.succs(v).is_empty() {
            let b = if g.bases[v] == WILD { b'C' } else { g.bases[v] };
            match if errors == 0 { 9 } else { rng.below(errors) } {
                0 => {}
                1 | 2 => seq.push(b"ACGTN"[rng.below(5) as usize]),
                _ => seq.push(b),
            }
            rp.resize(seq.len(), g.coord[v] + shift);
            v = g.succs(v)[rng.below(g.succs(v).len() as u64) as usize] as usize;
        }
        for k in 1..rp.len() {
            rp[k] = rp[k].max(rp[k - 1]);
        }
        (seq, rp)
    }

    /// What the cases reached: columns shared, runs with a copy barred, best paths on the band's
    /// edge, runs with more than one best end, certified runs, those on the band's edge, states
    /// decided on the certificate and on the programme.
    #[derive(Debug, Default)]
    struct Seen {
        shared: usize,
        barred: usize,
        edge: usize,
        ends: usize,
        certified: usize,
        certified_edge: usize,
        by_cert: usize,
        by_programme: usize,
    }

    fn steps_of(n: usize, score: i32) -> PathSteps {
        PathSteps { score, steps: vec![Step::LeftOver; n], skipped_after: vec![0u32; n] }
    }

    /// A path's fields, to compare.
    fn all_of(p: &GraphPath) -> (i32, &[usize], u32, (i64, i64)) {
        (p.score, &p.rows, p.copy, p.reach)
    }

    fn row_bit(r: usize) -> Option<u32> {
        Some(r as u32)
    }

    /// One band's runs over `g` against those over `plain`, the same graph with every column filled:
    /// the score, its end, the edge flag, every best end in order, every cell of A, E and F with its
    /// flag, the path and its steps, the rows on every best path; and, where `TRACK`, the cell
    /// programme's score, end, flag, cells and path.
    #[allow(clippy::too_many_arguments)]
    fn same_programme<M: ErrorModel, const TRACK: bool>(m: &M, read: &[u8], g: &Graph, plain: &Graph, band: &GraphBand, [ws, wp]: [&mut Workspace; 2], case: u64, seen: &mut Seen) {
        // the fill's two copies, where the CPU runs both
        #[cfg(target_arch = "x86_64")]
        if std::arch::is_x86_feature_detected!("avx2") {
            assert!(super::super::tests::fills_agree::<M, TRACK>(m, read, g, band, [&mut *ws, &mut *wp], [None, None], None), "the AVX2 copy, case {case}");
        }
        let (r, q) = (run::<_, TRACK>(m, read, g, band, ws), run::<_, TRACK>(m, read, plain, band, wp));
        assert_eq!((r.score, r.end, r.clipped), (q.score, q.end, q.clipped), "score, end and edge flag, case {case}");
        assert_eq!(ws.ends, wp.ends, "best ends, case {case}");
        let kept = ws.kept_band(g, std::rc::Rc::new(band.clone()));
        for v in (band.v0..band.v1).filter(|&v| band.lo[v - band.v0] <= band.hi[v - band.v0]) {
            let (lo, len) = (band.lo[v - band.v0], (band.hi[v - band.v0] - band.lo[v - band.v0] + 1) as usize);
            let (x, y) = (kept.cell(v, lo).unwrap(), band.cell(v, lo).unwrap());
            for (what, one, two) in [("A", &ws.a, &wp.a), ("E", &ws.e, &wp.e), ("F", &ws.f, &wp.f)] {
                assert_eq!(one[x..x + len], two[y..y + len], "{what} of base {v}, case {case}");
            }
        }
        let (mut s, mut t) = (steps_of(read.len(), r.score), steps_of(read.len(), q.score));
        let (p1, p2) = (traceback(m, read, g, &kept, ws, r, Some(&mut s)), traceback(m, read, plain, band, wp, q, Some(&mut t)));
        assert_eq!((all_of(&p1), &s), (all_of(&p2), &t), "path and steps, case {case}");
        if r.end.is_some() {
            let on = always_on(m, read, g, &kept, &ws.lead, &ws.arrays(), &ws.ends, row_bit);
            assert_eq!(on, always_on(m, read, plain, band, &wp.lead, &wp.arrays(), &wp.ends, row_bit), "rows on every best path, case {case}");
        }
        seen.shared += usize::from(kept.cells < band.cells);
        seen.edge += usize::from(r.clipped);
        seen.ends += usize::from(ws.ends.len() > 1);
        if !TRACK {
            let edge = edge_search(m, read, g, &kept, ws, false);
            assert_eq!(edge, edge_search(m, read, plain, band, wp, false), "the edge search, case {case}");
        } else {
            let mut w0 = Workspace::default();
            let r0 = run_reference::<_, true, true>(m, read, plain, band, &mut w0);
            assert_eq!((r.score, r.end, r.clipped), (r0.score, r0.end, r0.clipped), "against the cell programme, case {case}");
            assert!((0..band.cells).all(|x| (value(wp.a[x]), value(wp.e[x])) == (w0.a[x], w0.e[x])), "the cell programme's cells, case {case}");
            assert_eq!(all_of(&p1), all_of(&traceback_reference(plain, band, &w0, r0)), "the cell programme's path, case {case}");
        }
    }

    /// The certificate over `g` against the one over `plain`, as [`same_programme`]: its run, best
    /// ends, cells, edge search, path and steps, and the rows on every best path.
    fn same_certificate(read: &[u8], g: &Graph, plain: &Graph, band: &GraphBand, [ws, wp]: [&mut Workspace; 2], case: u64, seen: &mut Seen) {
        let m = &ShortReads;
        let (r, q) = (cert::certify(m, read, g, band, ws), cert::certify(m, read, plain, band, wp));
        assert_eq!(r.map(|r| (r.score, r.end)), q.map(|q| (q.score, q.end)), "the certificate's score and end, case {case}");
        let Some((r, q)) = r.zip(q) else { return };
        assert_eq!(ws.ends, wp.ends, "the certificate's best ends, case {case}");
        for v in band.v0..band.v1 {
            for i in band.lo[v - band.v0]..=band.hi[v - band.v0] {
                let cells = |c: &cert::Cert| (c.a(v, i, 0), c.e(v, i, 0), c.f(v, i, 0));
                assert_eq!(cells(&ws.cert), cells(&wp.cert), "the certificate's base {v} row {i}, case {case}");
            }
        }
        let (mut s, mut t) = (steps_of(read.len(), r.score), steps_of(read.len(), q.score));
        let p1 = traceback_in(m, read, g, band, &ws.lead, &ws.cert, r, Some(&mut s));
        let p2 = traceback_in(m, read, plain, band, &wp.lead, &wp.cert, q, Some(&mut t));
        assert_eq!((all_of(&p1), &s), (all_of(&p2), &t), "the certificate's path and steps, case {case}");
        if r.end.is_some() {
            let on = always_on(m, read, g, band, &ws.lead, &ws.cert, &ws.ends, row_bit);
            assert_eq!(on, always_on(m, read, plain, band, &wp.lead, &wp.cert, &wp.ends, row_bit), "the certificate's rows on every best path, case {case}");
        }
        let edge = edge_search(m, read, g, band, ws, true);
        assert_eq!(edge, edge_search(m, read, plain, band, wp, true), "the certificate's edge search, case {case}");
        seen.certified += 1;
        seen.certified_edge += usize::from(edge);
    }

    /// The judge's own steps for a read on all of a site's states at once, and on one alone, over
    /// graphs that share columns against the same graphs with every column filled.
    fn same_decisions(read: &GraphRead, graphs: &[Graph], plain: &[Graph], pools: &mut [Vec<Workspace>; 2], case: u64, seen: &mut Seen) {
        let m = &ShortReads;
        let (gs, ps): (Vec<&Graph>, Vec<&Graph>) = (graphs.iter().collect(), plain.iter().collect());
        let shares = links(&gs);
        let [one, two] = pools;
        for pool in [&mut *one, &mut *two] {
            pool.resize_with(pool.len().max(gs.len()), Workspace::default);
        }
        let (d, e) = (decided_states(m, read, &gs, &shares, &mut one[..gs.len()]), decided_states(m, read, &ps, &shares, &mut two[..gs.len()]));
        assert_eq!(d, e, "the states' scores and bands, case {case}");
        for (k, &(score, half)) in d.iter().enumerate() {
            let (p1, p2) = (kept_path_steps(m, read, gs[k], half, &one[k]), kept_path_steps(m, read, ps[k], half, &two[k]));
            assert_eq!((all_of(&p1.0), &p1.1), (all_of(&p2.0), &p2.1), "state {k}'s kept path, case {case}");
            *(if one[k].last_cert { &mut seen.by_cert } else { &mut seen.by_programme }) += 1;
            if k as u64 == case % gs.len() as u64 {
                let (ws, wp) = (&mut one[k], &mut two[k]);
                assert_eq!(decided(m, read, gs[k], ws), (score, half), "state {k} alone, case {case}");
                assert_eq!(all_of(&path(m, read, gs[k], half, ws)), all_of(&p1.0), "state {k}'s path run again, case {case}");
                assert_eq!(all_of(&kept_path_steps(m, read, gs[k], half, ws).0), all_of(&p1.0), "state {k}'s kept path after that run, case {case}");
                let (a, b) = (on_every_best_path(m, read, gs[k], score, row_bit, ws), on_every_best_path(m, read, ps[k], score, row_bit, wp));
                assert_eq!(a, b, "the rows on state {k}'s every best path, case {case}");
            }
        }
    }

    #[test]
    fn a_run_that_keeps_each_column_once_is_the_run_that_fills_them_all() {
        // Sites the judge lays with copies of the masks' zone, and zones of any layout; random reads,
        // bands and barred copies; one pair of workspaces throughout, garbage in the judge's own before
        // each read of every other case. Every output over a graph that shares its columns is
        // the same graph's with every column filled, by the programme, the certificate and the
        // judge's own steps over all the states.
        let mut rng = Lcg::new(0x5a3e_c010_0335_0001);
        let (mut ws, mut wp, mut pools) = (Workspace::default(), Workspace::default(), [Vec::new(), Vec::new()]);
        let mut seen = Seen::default();
        let (mut graphs, mut plain) = (Vec::new(), Vec::new());
        for case in 0..360u64 {
            if case % 6 == 0 {
                graphs = if case % 12 == 0 { random_site(&mut rng) } else { random_zone(&mut rng) };
                plain = graphs.iter().map(|g| Graph { place: Vec::new(), places: 0, ..g.clone() }).collect::<Vec<Graph>>();
            }
            let copied: Vec<usize> = (0..graphs.len()).filter(|&k| graphs[k].shares_columns()).collect();
            let k = copied[rng.below(copied.len() as u64) as usize];
            let (g, p) = (&graphs[k], &plain[k]);
            let listed: Vec<usize> = (0..g.len()).filter(|&v| g.segment_of(v).row.is_some()).chain([0]).collect();
            // the rows the copies are laid for, each carried, spanned or neither
            let (mut taken, mut free): (Vec<usize>, Vec<usize>) = (Vec::new(), Vec::new());
            for r in g.copy_sets.iter().flatten().copied().collect::<std::collections::BTreeSet<_>>() {
                match rng.below(3) {
                    0 => taken.push(r),
                    1 => free.push(r),
                    _ => {}
                }
            }
            POISON.with(|p| p.set((case % 2 * (case + 1), 0)));
            for n in 0..5 {
                let (read, rp) = random_read(g, if case % 12 < 6 { 300 } else { 60 }, &mut rng);
                let (lo, hi) = (rp[0], rp[rp.len() - 1]);
                let mut half = [Some(rng.below(8) as i64), Some(rng.below(40) as i64), None][(rng.below(9) / 4) as usize];
                // now and then the reach ends inside a listed change, where the band's first row does
                let mut trim = (lo - rng.below(40) as i64, hi + 1 + rng.below(40) as i64);
                let v = listed[rng.below(listed.len() as u64) as usize];
                if rng.below(3) == 0 && g.coord[v] > (lo + hi) / 2 {
                    (trim.1, half) = (g.coord[v], Some(g.coord[v] - 1 - lo));
                }
                let lies_in = (rng.below(2) == 0).then(|| (taken.clone(), free.clone()));
                let gr = GraphRead { seq: &read, rp: rp.clone(), span: (lo, hi + 1), free_shift: 0, full: rng.below(8) == 0, long: rng.below(2) == 0, lies_in };
                let band = GraphBand::reading(g, &gr, half, trim);
                let barred = band.barred.iter().any(|&b| b);
                seen.barred += usize::from(barred);
                same_certificate(&read, g, p, &band, [&mut ws, &mut wp], case, &mut seen);
                if n == 0 || barred {
                    same_programme::<_, true>(&ShortReads, &read, g, p, &band, [&mut ws, &mut wp], case, &mut seen);
                }
                if n == 0 {
                    same_programme::<_, false>(&ShortReads, &read, g, p, &band, [&mut ws, &mut wp], case, &mut seen);
                    same_programme::<_, true>(&OddCosts, &read, g, p, &band, [&mut ws, &mut wp], case, &mut seen);
                    same_decisions(&gr, &graphs, &plain, &mut pools, case, &mut seen);
                }
            }
        }
        POISON.with(|p| p.set((0, 0)));
        let Seen { shared, barred, edge, ends, certified, certified_edge, by_cert, by_programme } = seen;
        assert!(shared > 400 && barred > 400 && edge > 40 && ends > 200, "the cases share columns, bar copies, reach the edge and end at several rows: {seen:?}");
        assert!(certified > 500 && certified_edge > 40 && by_cert > 60 && by_programme > 400, "the cases are certified, on the edge too, and decided both ways: {seen:?}");
    }
}
