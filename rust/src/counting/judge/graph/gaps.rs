//! The gate before the narrow band's certificate ([`super::cert`]): the read's bases that lie where
//! the state's graph holds no base, and that no deletion of the graph explains.
//!
//! - **Why a gate.** On a state whose graph holds a deletion, a read that carries the reference
//!   inside it has bases at places the graph holds no base at (absent bases). Each one costs the
//!   read a mismatch or a gap on that state, so the read scores below the certificate's level and
//!   the certificate leaves the band open: the band then pays the certificate and the programme.
//!   Where the read has [`ABSENT_MAX`] or more such bases, the programme runs the band at once.
//! - **Explained bases.** A read that carries the deletion has the bases past it at places inside
//!   it where its aligner clipped them (their places are extrapolated): such a base is one
//!   deletion length before its true place. A base whose letter the graph holds one deletion
//!   length further on or back is explained, and is not counted.
//! - **Why it is exact.** The certificate and the programme give the same score, ends, tying
//!   cells, edge flag and path on every band; the gate only picks which of the two runs. No count
//!   reads the gate.

use super::super::score::WILD;
use super::Segment;

/// The unexplained absent bases from which the programme runs the narrow band in place of the
/// certificate. Measured on every local data type (counter builds, 2026-12-02 and 2026-12-03): 3
/// keeps the certificate's gains on the HG002 sets and takes its loss off the WES and ACCESS
/// long deletions.
pub(crate) const ABSENT_MAX: u32 = 3;

/// A graph's gaps: the places inside its span that hold no base.
#[derive(Debug, Clone, Default)]
pub(crate) struct Gaps {
    /// The places inside the graph's span that hold no base, as runs `[s, e)`, in order.
    runs: Vec<(i64, i64)>,
    /// The lengths of the deletions the graph holds, sorted, each once.
    dels: Vec<i64>,
    /// The bases the graph holds within the longest deletion's length of a run: (place, base),
    /// sorted, each once.
    held: Vec<(i64, u8)>,
}

impl Gaps {
    /// The gaps of a graph laid out as `segments` (in order of their spans' starts), its bases
    /// `bases` at their places `coord`, its rows' length changes `shifts` (`grows`: an insertion).
    pub(crate) fn of(segments: &[Segment], bases: &[u8], coord: &[i64], shifts: &[(i64, i64, i64)], grows: &[bool]) -> Gaps {
        // The places each segment's bases stand at (its bases spread over its span): a segment of
        // at least as many bases as its span is wide covers its span (the span's first place
        // where the span is empty); a shorter one covers its bases' places only; an empty one
        // covers none (the builder joins an empty segment's neighbours and lays out none).
        let mut cover: Vec<(i64, i64)> = Vec::with_capacity(segments.len());
        for seg in segments {
            let (s, e) = seg.span;
            if seg.after == seg.first {
                continue;
            }
            if i64::from(seg.after - seg.first) >= e - s {
                cover.push((s, e.max(s + 1)));
            } else {
                cover.extend(coord[seg.first as usize..seg.after as usize].iter().map(|&c| (c, c + 1)));
            }
        }
        cover.sort_unstable();
        let mut end = match cover.first() {
            Some(&(_, e)) => e,
            None => return Gaps::default(),
        };
        let mut runs = Vec::new();
        for &(s, e) in &cover[1..] {
            if s > end {
                runs.push((end, s));
            }
            end = end.max(e);
        }
        if runs.is_empty() {
            return Gaps::default();
        }
        let mut dels: Vec<i64> = shifts.iter().zip(grows).filter(|&(_, &grows)| !grows).map(|(&(_, _, d), _)| d).filter(|&d| d > 0).collect();
        dels.sort_unstable();
        dels.dedup();
        let mut held = Vec::new();
        if let Some(&far) = dels.last() {
            // a base looked up for an explanation lies within the longest deletion's length of a run
            let near = |c: i64| {
                let i = runs.partition_point(|&(_, e)| e + far <= c);
                i < runs.len() && runs[i].0 - far <= c
            };
            held.extend(coord.iter().zip(bases).filter(|&(&c, _)| near(c)).map(|(&c, &b)| (c, b)));
            held.sort_unstable();
            held.dedup();
        }
        Gaps { runs, dels, held }
    }

    /// Whether the read (its bases `seq` at their aligned places `rp`, which never go back) has
    /// fewer than `k` unexplained absent bases: bases whose place lies in a gap, with no base of
    /// their letter held one deletion length further on or back (a masked base on either side
    /// matches any base).
    #[inline]
    pub(crate) fn under(&self, seq: &[u8], rp: &[i64], k: u32) -> bool {
        debug_assert!(rp.windows(2).all(|w| w[0] <= w[1]), "a read's aligned places never go back");
        let (Some(&lo), Some(&hi)) = (rp.first(), rp.last()) else { return true };
        let mut i = self.runs.partition_point(|&(_, e)| e <= lo);
        let (mut j, mut n) = (0usize, 0u32);
        while i < self.runs.len() && self.runs[i].0 <= hi {
            let (s, e) = self.runs[i];
            j += rp[j..].partition_point(|&p| p < s);
            while j < rp.len() && rp[j] < e {
                if !self.explained(rp[j], seq[j]) {
                    n += 1;
                    if n >= k {
                        return false;
                    }
                }
                j += 1;
            }
            i += 1;
        }
        true
    }

    /// Whether the graph holds a base of the letter `b` one deletion length from `p`.
    fn explained(&self, p: i64, b: u8) -> bool {
        self.dels.iter().any(|&d| self.has(p + d, b) || self.has(p - d, b))
    }

    /// Whether the graph holds a base of the letter `b` at `c` (a masked base matches any).
    fn has(&self, c: i64, b: u8) -> bool {
        let i = self.held.partition_point(|&(x, _)| x < c);
        self.held[i..].iter().take_while(|&&(x, _)| x == c).any(|&(_, x)| x == b || x == WILD || b == WILD)
    }

    /// The bytes it holds on the heap (its capacities).
    pub(crate) fn heap_bytes(&self) -> usize {
        (self.runs.capacity() * 2 + self.dels.capacity()) * 8 + self.held.capacity() * std::mem::size_of::<(i64, u8)>()
    }
}

#[cfg(test)]
mod tests {
    use super::super::{Graph, GraphBuilder};
    use super::*;
    use crate::shared::bam_utils::oracle::Lcg;

    /// The definition, base by base over every base the graph holds: a read base is absent where
    /// no base stands at its place and its place lies strictly inside the graph's span; it is
    /// unexplained where no base of its letter stands one deletion length on or back. With
    /// `all`, every absent base (the deletions explain none).
    fn absent(g: &Graph, seq: &[u8], rp: &[i64], all: bool) -> u32 {
        let at: Vec<(i64, u8)> = g.coord.iter().copied().zip(g.bases.iter().copied()).collect();
        let dels: Vec<i64> = g.shifts.iter().zip(&g.grows).filter(|(_, &grows)| !grows).map(|(&(_, _, d), _)| d).filter(|&d| d > 0).collect();
        let has = |c: i64, b: u8| at.iter().any(|&(x, y)| x == c && (y == b || y == WILD || b == WILD));
        let (lo, hi) = (at.iter().map(|a| a.0).min().unwrap(), at.iter().map(|a| a.0).max().unwrap());
        seq.iter()
            .zip(rp)
            .filter(|&(_, &p)| lo < p && p < hi && !at.iter().any(|&(x, _)| x == p))
            .filter(|&(&b, &p)| all || !dels.iter().any(|&d| has(p + d, b) || has(p - d, b)))
            .count() as u32
    }

    fn letter(rng: &mut Lcg) -> u8 {
        match rng.below(20) {
            0 => WILD,
            n => b"ACGT"[n as usize % 4],
        }
    }

    /// A random graph: a reference of 40 to 160 places cut at its rows' ends, and rows (a
    /// deletion with its anchor base, a delins shorter than its span, an insertion, an SNV) each
    /// beside the reference over its span, or in its place (a state that carries the row: the
    /// graph holds no reference there); now and then an edge that jumps past places no segment
    /// holds (a splice).
    fn random_graph(rng: &mut Lcg) -> Graph {
        let len = 40 + rng.below(120) as i64;
        let reference: Vec<u8> = (0..len).map(|_| letter(rng)).collect();
        let mut rows: Vec<(i64, i64, Vec<u8>, bool)> = Vec::new();
        let mut at = 2 + rng.below(8) as i64;
        while at < len - 4 {
            let w = match rng.below(3) {
                0 => 2 + rng.below(30) as i64,
                1 => 3 + rng.below(12) as i64,
                _ => 1,
            };
            let e = (at + w).min(len - 2);
            let allele: Vec<u8> = match rng.below(4) {
                0 => reference[at as usize..at as usize + 1].to_vec(),
                1 => (0..rng.below((e - at) as u64).max(1)).map(|_| letter(rng)).collect(),
                2 => (0..(e - at) as u64 + 1 + rng.below(6)).map(|_| letter(rng)).collect(),
                _ => vec![letter(rng)],
            };
            rows.push((at, e, allele, rng.below(2) == 0));
            at = e + 1 + rng.below(10) as i64;
        }
        let mut b = GraphBuilder::default();
        let (mut prev, mut from, mut splice): (Vec<usize>, i64, Option<i64>) = (Vec::new(), 0, None);
        for (r, (s, e, allele, alone)) in rows.iter().enumerate() {
            // the reference up to the row's start (past a splice's jump, where one was taken)
            let start = splice.take().unwrap_or(from).min(*s);
            let head = b.segment(None, (start, *s), reference[start as usize..*s as usize].to_vec());
            for &p in &prev {
                b.edge(p, head);
            }
            let alt = b.segment(Some(r), (*s, *e), allele.clone());
            b.edge(head, alt);
            prev = vec![alt];
            if !alone {
                let refs = b.segment(None, (*s, *e), reference[*s as usize..*e as usize].to_vec());
                b.edge(head, refs);
                prev.push(refs);
            }
            from = *e;
            if rng.below(12) == 0 {
                splice = Some((*e + 1 + rng.below(5) as i64).min(len - 1));
            }
        }
        let start = splice.unwrap_or(from);
        let tail = b.segment(None, (start, len), reference[start as usize..len as usize].to_vec());
        for &p in &prev {
            b.edge(p, tail);
        }
        b.finish()
    }

    /// A random read over the graph's reach: its places a running maximum (an insertion repeats
    /// one, a deletion skips some; clipped bases' places extrapolated), some past the graph's ends.
    fn random_read(rng: &mut Lcg, g: &Graph) -> (Vec<u8>, Vec<i64>) {
        let hi = g.coord.iter().copied().max().unwrap();
        let n = 1 + rng.below(80) as usize;
        let mut p = rng.below(hi as u64 + 10) as i64 - 5;
        let (mut seq, mut rp) = (Vec::with_capacity(n), Vec::with_capacity(n));
        for _ in 0..n {
            seq.push(letter(rng));
            rp.push(p);
            p += match rng.below(10) {
                0 => 0,
                1 => 1 + rng.below(20) as i64,
                _ => 1,
            };
        }
        (seq, rp)
    }

    #[test]
    fn the_gate_counts_as_its_definition() {
        // Random graphs (deletions, delins, insertions and SNVs, beside the reference or in its
        // place, splices) and reads over them: for every threshold the gate answers as the
        // definition counted base by base; the graphs hold gaps, deletions that explain bases,
        // and reads with every count of unexplained bases from 0 to 5.
        let mut rng = Lcg::new(0x5eed_9a95);
        let (mut with_runs, mut explained, mut by_count) = (0, 0, [0usize; 6]);
        for _ in 0..3_000 {
            let g = random_graph(&mut rng);
            with_runs += usize::from(!g.gaps.runs.is_empty());
            for _ in 0..20 {
                let (seq, rp) = random_read(&mut rng, &g);
                let n = absent(&g, &seq, &rp, false);
                by_count[(n as usize).min(5)] += 1;
                for k in 1..=7 {
                    assert_eq!(g.gaps.under(&seq, &rp, k), n < k, "threshold {k}: {n} unexplained, runs {:?}, read {seq:?} at {rp:?}", g.gaps.runs);
                }
                explained += usize::from(n < absent(&g, &seq, &rp, true));
            }
        }
        assert!(with_runs > 1_000 && explained > 1_000 && by_count.iter().all(|&c| c > 200), "{with_runs} graphs with gaps, {explained} reads with an explained base, {by_count:?}");
    }

    #[test]
    fn a_graph_with_no_gap_keeps_nothing() {
        // A reference with an SNV and an insertion beside it: no gap, nothing kept, every read
        // under any threshold.
        let mut b = GraphBuilder::default();
        let l = b.segment(None, (0, 10), b"ACGTACGTAC".to_vec());
        let i = b.segment(Some(0), (10, 11), b"GTTT".to_vec());
        let r = b.segment(None, (10, 11), b"G".to_vec());
        let t = b.segment(None, (11, 20), b"TACGTACGT".to_vec());
        for s in [i, r] {
            b.edge(l, s);
            b.edge(s, t);
        }
        let g = b.finish();
        assert!(g.gaps.runs.is_empty() && g.gaps.held.is_empty() && g.gaps.heap_bytes() == 0, "{:?}", g.gaps);
        let rp: Vec<i64> = (0..20).collect();
        assert!(g.gaps.under(b"ACGTACGTACGTACGTACGT", &rp, 1));
    }

    #[test]
    fn an_empty_segment_covers_no_place() {
        // A jump from 5 to 9 through a segment with no base at 7 (an empty span): the builder
        // joins its neighbours and lays it out nowhere, so the graph holds no base at 5 to 8 and
        // a read of the reference there has four absent bases (no deletion explains them).
        let mut b = GraphBuilder::default();
        let head = b.segment(None, (0, 5), b"GATTA".to_vec());
        let empty = b.segment(None, (7, 7), Vec::new());
        let tail = b.segment(None, (9, 15), b"TGTATG".to_vec());
        b.edge(head, empty);
        b.edge(empty, tail);
        let g = b.finish();
        assert_eq!(g.gaps.runs, vec![(5, 9)]);
        let rp: Vec<i64> = (3..12).collect();
        assert!(!g.gaps.under(b"TACCCCTGT", &rp, 4));
        assert!(g.gaps.under(b"TACCCCTGT", &rp, 5));
    }

    #[test]
    fn a_clipped_base_past_a_deletion_is_explained_and_the_reference_inside_is_not() {
        // The state carries a 6-base deletion of CCCCCC after the anchor A at 9: its graph holds
        // no base at 10 to 15 (and no C near them). A read that carries the deletion, clipped
        // where it starts (its bases past the deletion placed inside it), is explained base by
        // base; a read of the reference has its six bases there unexplained.
        let mut b = GraphBuilder::default();
        let head = b.segment(None, (0, 9), b"GATTATAGA".to_vec());
        let del = b.segment(Some(0), (9, 16), b"A".to_vec());
        let tail = b.segment(None, (16, 26), b"TGTATGTATG".to_vec());
        b.edge(head, del);
        b.edge(del, tail);
        let g = b.finish();
        assert_eq!((&g.gaps.runs, &g.gaps.dels), (&vec![(10, 16)], &vec![6]));
        let rp: Vec<i64> = (4..20).collect();
        // the carrier: ATAGA, the anchor A, then the bases after the deletion placed inside it
        assert!(g.gaps.under(b"ATAGAATGTATGTATG", &rp, 1), "every base explained");
        // the reference: ATAGA A CCCCCC TGTA
        assert!(!g.gaps.under(b"ATAGAACCCCCCTGTA", &rp, 6));
        assert!(g.gaps.under(b"ATAGAACCCCCCTGTA", &rp, 7));
    }
}
