//! V: a read's verdict at a plain SNV site from exact scans, before any state's programme runs.
//!
//! - **The site.** Four state graphs: REF, ALT and the two other bases at the SNV. Each of states
//!   1 to 3 is linked to REF by the site's frame links ([`Kin`], root 0): one shape and one set of
//!   coordinates. The read's band over each must be its band over REF's graph
//!   ([`Kin::bands_alike`], as the step loop asks): one band plan and one reach.
//! - **The first walk** is Shift-And over REF's reach: bit j of a base's lane says the core's first
//!   j + 1 bases have an exact path ending at that base. The core is the read from its first to its
//!   last confident base (any byte but N: one that costs a mismatch where left over). One walk
//!   carries a lane for REF, a lane for ALT and one lane for the two other bases as one graph (a
//!   base matches either graph's base there). Before the first base where any graph's bases differ
//!   from REF's, the lanes are equal, so one lane serves there.
//! - **The second walk** runs where exactly one of REF and ALT has an exact path (the winner) and
//!   the other bases none. It counts the winner's exact paths and the loser's paths with at most
//!   one mismatch, each to 2; a loser's one such path other than the winner's counts as 2, as V
//!   writes the loser's values from the winner's path. It also finds whether the loser holds an
//!   exact path of the core less a lead or a tail holding one confident base (its first or its
//!   last, with the masked bases next to it): such a path scores -4 too, with those bases left over.
//! - **Why it is exact.** A score is 0 or at most -4. A path scores 0 only where it places the read
//!   with no gap and each confident base on an equal or masked graph base. So the core has an exact
//!   path in the reach exactly where the full programme scores 0. A read base and a graph base match
//!   where either is N or the two bytes are equal ([`super::super::score::substitution_cost`]),
//!   byte for byte: an IUPAC code or a lowercase base in the graph matches only a read's N. A read
//!   holding a byte other than A, C, G, T and N is not scanned, as no mask can say what it matches.
//! - **Where it settles** ([`VScan::settles`]): the winner has one exact path, in its narrow band;
//!   the loser one path with one mismatch, that same path, and no lead or tail tie; the read no
//!   masked base outside its core. Then the winner scores 0 and the loser -4, each on the winner's
//!   path, at whichever band step it stands, and [`v_derive`] writes what the programme's
//!   traceback writes.

use super::super::score::WILD;
#[cfg(test)]
use super::GraphBand;
use super::{bands, Graph, GraphPath, GraphRead, Kin, PathSteps, Step};

/// V's verdict on one read ([`v_scan`]).
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub(crate) struct VScan {
    /// 0 scanned; 1 no confident base, held to copies, or a byte other than A, C, G, T and N in
    /// the core; 2 a core of more than 256 bases; 3 the graphs' shapes differ; 4 their reaches
    /// differ.
    pub(crate) why: u8,
    /// The read has bases outside its core (masked bases at an end).
    pub(crate) flank: bool,
    /// Whether REF's and ALT's graphs hold an exact path of the core.
    pub(crate) hit: [bool; 2],
    /// Whether the other bases' lane holds one (either graph's base matching at each base).
    pub(crate) other: bool,
    /// The winner's exact paths, counted to 2.
    pub(crate) winner_paths: u32,
    /// The loser's paths with at most one mismatch, counted to 2; 2 also where its one such path
    /// is not the winner's one exact path.
    pub(crate) loser_paths: u32,
    /// The loser holds an exact path of the core less its first confident base (and the masked
    /// bases after it). A core of one confident base counts as one: the read left over whole scores
    /// -4 too.
    pub(crate) lead: bool,
    /// The loser holds an exact path of the core less its last confident base (and the masked bases
    /// before it).
    pub(crate) tail: bool,
    /// The second walk ran: exactly one of REF and ALT holds an exact path, the other bases none.
    pub(crate) deep: bool,
    /// The winner's one exact path lies in its narrow band (step 0's): there the band scores 0, so
    /// the winner scores 0 on that path at whichever step it stands (a path off it may let the
    /// narrow or the wider band stand lower).
    pub(crate) in_band: bool,
    /// The winner's one exact path, graph base by core base.
    pub(crate) path: Vec<u32>,
    /// The narrow band's half-width (step 0's, [`bands`]): each state's band where V settles the
    /// read, as no programme runs to decide one.
    pub(crate) half: i64,
}

impl VScan {
    /// Whether V settles the read: the winner scores 0 and the loser -4, each on the winner's one
    /// path (the module's header).
    pub(crate) fn settles(&self) -> bool {
        self.why == 0 && self.deep && self.winner_paths == 1 && self.loser_paths == 1 && !self.lead && !self.tail && !self.flank && self.in_band
    }

    /// The winner's state: 0 (REF) where REF's graph holds the exact path, else 1 (ALT).
    pub(crate) fn winner(&self) -> usize {
        if self.hit[0] {
            0
        } else {
            1
        }
    }
}

/// Each graph byte's read mask ([`v_lean`]'s `pick`): A, C, G and T their own (0 to 3); N any read
/// base (4); every other byte only the read's N (5), as [`super::super::score::substitution_cost`]
/// has it. A lowercase base is not its uppercase one.
const BASE_CODE: [u8; 256] = {
    let mut t = [5u8; 256];
    t[b'A' as usize] = 0;
    t[b'C' as usize] = 1;
    t[b'G' as usize] = 2;
    t[b'T' as usize] = 3;
    t[WILD as usize] = 4;
    t
};

thread_local! {
    /// V's lanes per thread ([`v_scan`]): per graph base in range, REF's, ALT's, the other bases' as
    /// one, then the loser's two (its paths with at most one mismatch, its paths with a lead left
    /// over). Each walk writes a base's lanes before any later base reads them, so a buffer that a
    /// longer read left gives a fresh scan.
    static V_BUF: std::cell::RefCell<Vec<u64>> = const { std::cell::RefCell::new(Vec::new()) };
}

/// The lanes [`V_BUF`] holds per graph base.
const V_LANES: usize = 5;

/// The bytes this thread's lanes hold (their capacity), for the row caches' budget.
pub(crate) fn scan_bytes() -> usize {
    V_BUF.with_borrow(|buf| buf.capacity() * std::mem::size_of::<u64>())
}

/// Frees this thread's lanes (they grow again as reads need them).
pub(crate) fn free_scan() {
    V_BUF.set(Vec::new());
}

/// V's scan of a plain SNV site's four graphs (`gs`: REF, ALT and the two other bases). `kins` are
/// states 1 to 3's frame links ([`super::links`]): each must link to state 0, and the read's band
/// over each must be its band over REF's graph ([`Kin::bands_alike`]). The lanes live in a buffer
/// kept per thread; a base out of reach keeps all-zero lanes, so no reader asks the reach again.
/// The narrow band's check reads the read's positions against the path's coordinates: the band's
/// rows of a base are the read bases whose positions lie within the half-width of its coordinate.
/// Its verdict is [`v_scan_ref`]'s, field by field (the tests hold it to that).
pub(crate) fn v_scan(gs: [&Graph; 4], kins: [Option<Kin>; 3], read: &GraphRead) -> VScan {
    let mut out = VScan::default();
    let seq = read.seq;
    // a confident base: one that costs a mismatch where left over (any but N)
    let Some(s0) = seq.iter().position(|&c| c != WILD) else {
        out.why = 1;
        return out;
    };
    if read.lies_in.is_some() {
        out.why = 1;
        return out;
    }
    let s1 = seq.iter().rposition(|&c| c != WILD).unwrap_or(s0);
    out.flank = s0 != 0 || s1 + 1 != seq.len();
    if !gs[0].topological || kins.iter().any(|k| k.map(|k| k.root) != Some(0)) {
        out.why = 3;
        return out;
    }
    let planned = bands(gs[0], read);
    out.half = planned.1[0];
    if (1..4).any(|k| kins[k - 1].is_none_or(|kin| !kin.bands_alike(gs[k], gs[0], &bands(gs[k], read), &planned))) {
        out.why = 4;
        return out;
    }
    let (trim, halves) = planned;
    let (v0, v1) = gs[0].range(trim);
    // the first base where any of the four graphs' bases differs from REF's: before it their lanes are equal
    let split = kins.iter().flatten().map(|kin| kin.first(gs[0].len())).min().unwrap_or(v1).clamp(v0, v1);
    let core = &seq[s0..=s1];
    V_BUF.with_borrow_mut(|buf| match core.len().div_ceil(64) {
        1 => v_lean::<1>(gs, core, v0, v1, split, trim, buf, &mut out),
        2 => v_lean::<2>(gs, core, v0, v1, split, trim, buf, &mut out),
        3 => v_lean::<3>(gs, core, v0, v1, split, trim, buf, &mut out),
        4 => v_lean::<4>(gs, core, v0, v1, split, trim, buf, &mut out),
        _ => out.why = 2,
    });
    if out.winner_paths == 1 && !out.flank {
        let (coord, half) = (&gs[0].coord, halves[0]);
        out.in_band = out.path.iter().enumerate().all(|(j, &v)| (read.rp[s0 + j] - coord[v as usize]).abs() <= half);
    }
    out
}

/// The first and one past the last base of `[v0, v1)` in the read's reach `trim` ([`Graph::in_reach`]),
/// found segment by segment: an allele's segment is in reach whole or not at all; a reference segment's
/// bases in reach are those whose coordinates lie in `trim`, one stretch (a segment's coordinates do not
/// fall). `(v1, v1)` where none is. A base before the first is out of reach (its lanes all zero), and no
/// base before the last reads a base after it, so the walks need no other.
fn reach_bounds(g: &Graph, v0: usize, v1: usize, trim: (i64, i64)) -> (usize, usize) {
    if v0 >= v1 {
        return (v1, v1);
    }
    let held = |k: usize, lo: usize, hi: usize| -> Option<(usize, usize)> {
        let seg = &g.segments[k];
        let (a, b) = ((seg.first as usize).max(lo), (seg.after as usize).min(hi));
        if a >= b {
            return None;
        }
        if seg.row.is_some() {
            (seg.span.0 < trim.1 && seg.span.1 > trim.0).then_some((a, b))
        } else {
            let c = &g.coord[a..b];
            let (p, q) = (a + c.partition_point(|&x| x < trim.0), a + c.partition_point(|&x| x < trim.1));
            (p < q).then_some((p, q))
        }
    };
    let (k0, k1) = (g.seg_of[v0] as usize, g.seg_of[v1 - 1] as usize);
    let Some(va) = (k0..=k1).find_map(|k| held(k, v0, v1).map(|(a, _)| a)) else {
        return (v1, v1);
    };
    let vb = (k0..=k1).rev().find_map(|k| held(k, va, v1).map(|(_, b)| b)).unwrap_or(va);
    (va, vb)
}

/// One Shift-And step: the lane `from` (the predecessors' lanes joined) moved on one core base,
/// `start` as bit 0's carry (1: a path may start here), kept where `mask` matches.
#[inline]
fn v_step<const W: usize>(from: [u64; W], mask: [u64; W], start: u64) -> [u64; W] {
    let mut carry = start;
    let mut out = [0u64; W];
    for k in 0..W {
        out[k] = ((from[k] << 1) | carry) & mask[k];
        carry = from[k] >> 63;
    }
    out
}

#[inline]
fn v_bit<const W: usize>(x: &[u64; W], j: usize) -> bool {
    (x[j / 64] >> (j % 64)) & 1 == 1
}

#[inline]
fn v_lane<const W: usize>(st: &[u64], at: usize) -> [u64; W] {
    let mut x = [0u64; W];
    x.copy_from_slice(&st[at..at + W]);
    x
}

#[allow(clippy::too_many_arguments)]
fn v_lean<const W: usize>(gs: [&Graph; 4], core: &[u8], v0: usize, v1: usize, split: usize, trim: (i64, i64), buf: &mut Vec<u64>, out: &mut VScan) {
    let m = core.len();
    // Per graph byte's code (BASE_CODE), the core bases it matches: A, C, G and T each their own and
    // every N; a graph N every base (4); any other graph byte only the N (5).
    let mut pick = [[0u64; W]; 6];
    for (j, &c) in core.iter().enumerate() {
        let (k, bit) = (j / 64, 1u64 << (j % 64));
        match c {
            b'A' => pick[0][k] |= bit,
            b'C' => pick[1][k] |= bit,
            b'G' => pick[2][k] |= bit,
            b'T' => pick[3][k] |= bit,
            WILD => {
                for p in [0, 1, 2, 3, 5] {
                    pick[p][k] |= bit;
                }
            }
            // it matches only itself and a graph N: no mask says so
            _ => {
                out.why = 1;
                return;
            }
        }
    }
    pick[4] = [u64::MAX; W];
    if !m.is_multiple_of(64) {
        pick[4][W - 1] = (1u64 << (m % 64)) - 1;
    }
    let any = pick[4];
    // the loser's lead and tail: starts from the second base to the second confident one, ends from the
    // second-to-last confident base to the second-to-last base
    let (mut starts, mut ends) = ([0u64; W], [0u64; W]);
    if m >= 2 {
        let second = 1 + core[1..].iter().position(|&c| c != WILD).unwrap_or(m - 2);
        let second_last = core[..m - 1].iter().rposition(|&c| c != WILD).unwrap_or(1);
        for j in 1..=second {
            starts[j / 64] |= 1u64 << (j % 64);
        }
        for j in second_last..=m - 2 {
            ends[j / 64] |= 1u64 << (j % 64);
        }
    }
    let code = |c: u8| BASE_CODE[c as usize] as usize;
    let (v0, v1) = reach_bounds(gs[0], v0, v1, trim);
    let split = split.clamp(v0, v1);
    let n = v1 - v0;
    let stride = V_LANES * W;
    if buf.len() < n * stride {
        buf.resize(n * stride, 0);
    }
    let st = &mut buf[..n * stride];
    let last = m - 1;
    let g = gs[0];
    let (b0, b1, b2, b3) = (&gs[0].bases, &gs[1].bases, &gs[2].bases, &gs[3].bases);
    let (mut lead, mut tail) = (false, false);
    // the first walk. Before `split` the four graphs' bases agree, so REF's, ALT's and the other bases'
    // lanes are one (kept in all three), and so are the loser's two whichever loses: they are found here
    for v in v0..split {
        let at = (v - v0) * stride;
        if !g.in_reach(v, trim) {
            st[at..at + stride].fill(0);
            continue;
        }
        let (mut fx, mut f1, mut fs) = ([0u64; W], [0u64; W], [0u64; W]);
        for &u in g.preds(v) {
            let u = u as usize;
            if u >= v0 {
                let x = &st[(u - v0) * stride..(u - v0 + 1) * stride];
                for k in 0..W {
                    fx[k] |= x[k];
                    f1[k] |= x[3 * W + k];
                    fs[k] |= x[4 * W + k];
                }
            }
        }
        let mk = pick[code(b0[v])];
        let x = v_step(fx, mk, 1);
        let mut y = v_step(f1, mk, 1);
        let z = v_step(fx, any, 1);
        let mut s = [0u64; W];
        for k in 0..W {
            y[k] |= z[k];
        }
        if m >= 2 {
            s = v_step(fs, mk, 0);
            for k in 0..W {
                s[k] |= starts[k] & mk[k];
                tail |= x[k] & ends[k] != 0;
            }
            lead |= v_bit(&s, last);
        }
        st[at..at + W].copy_from_slice(&x);
        st[at + W..at + 2 * W].copy_from_slice(&x);
        st[at + 2 * W..at + 3 * W].copy_from_slice(&x);
        st[at + 3 * W..at + 4 * W].copy_from_slice(&y);
        st[at + 4 * W..at + 5 * W].copy_from_slice(&s);
        if v_bit(&x, last) {
            out.hit = [true; 2];
            out.other = true;
        }
    }
    for v in split..v1 {
        let at = (v - v0) * stride;
        if !g.in_reach(v, trim) {
            st[at..at + 3 * W].fill(0);
            continue;
        }
        let (mut fr, mut fa, mut fu) = ([0u64; W], [0u64; W], [0u64; W]);
        for &u in g.preds(v) {
            let u = u as usize;
            if u >= v0 {
                let x = &st[(u - v0) * stride..(u - v0) * stride + 3 * W];
                for k in 0..W {
                    fr[k] |= x[k];
                    fa[k] |= x[W + k];
                    fu[k] |= x[2 * W + k];
                }
            }
        }
        // the other bases as one graph: a core base matches where it matches either graph's base
        let (c2, c3) = (code(b2[v]), code(b3[v]));
        let mu = if c2 == 4 || c3 == 4 {
            any
        } else {
            let mut x = pick[c2];
            for k in 0..W {
                x[k] |= pick[c3][k];
            }
            x
        };
        let r = v_step(fr, pick[code(b0[v])], 1);
        let a = v_step(fa, pick[code(b1[v])], 1);
        let o = v_step(fu, mu, 1);
        st[at..at + W].copy_from_slice(&r);
        st[at + W..at + 2 * W].copy_from_slice(&a);
        st[at + 2 * W..at + 3 * W].copy_from_slice(&o);
        out.hit[0] |= v_bit(&r, last);
        out.hit[1] |= v_bit(&a, last);
        out.other |= v_bit(&o, last);
    }
    if out.hit[0] == out.hit[1] || out.other {
        return;
    }
    out.deep = true;
    let (w, l) = if out.hit[0] { (0, 1) } else { (1, 0) };
    let (bw, bl) = (gs[w].bases.as_slice(), gs[l].bases.as_slice());
    // the winner's exact paths
    let (mut found, mut work) = (0u32, 0u32);
    let (mut path, mut first) = (Vec::with_capacity(m), Vec::new());
    for v in v0..v1 {
        if v_bit(&v_lane::<W>(st, (v - v0) * stride + w * W), last) {
            v_back(g, v0, st, stride, [w, w], bw, &pick, v, last, 0, &mut path, &mut first, &mut found, &mut work);
            if found >= 2 {
                break;
            }
        }
    }
    out.winner_paths = found;
    if found == 1 {
        first.reverse();
        out.path = first;
    }
    // the loser: its paths with at most one mismatch, and its exact paths of the core less a lead or a tail
    // holding one confident base, from `split` on (before it the first walk found them)
    for v in split..v1 {
        let at = (v - v0) * stride;
        if !g.in_reach(v, trim) {
            st[at + 3 * W..at + 5 * W].fill(0);
            continue;
        }
        let (mut f1, mut f0, mut fs) = ([0u64; W], [0u64; W], [0u64; W]);
        for &u in g.preds(v) {
            let u = u as usize;
            if u >= v0 {
                let x = &st[(u - v0) * stride..(u - v0 + 1) * stride];
                for k in 0..W {
                    f1[k] |= x[3 * W + k];
                    f0[k] |= x[l * W + k];
                    fs[k] |= x[4 * W + k];
                }
            }
        }
        let ml = pick[code(bl[v])];
        let mut x = v_step(f1, ml, 1);
        let y = v_step(f0, any, 1);
        for k in 0..W {
            x[k] |= y[k];
        }
        st[at + 3 * W..at + 4 * W].copy_from_slice(&x);
        let mut s = [0u64; W];
        if m >= 2 {
            let xl = v_lane::<W>(st, at + l * W);
            s = v_step(fs, ml, 0);
            for k in 0..W {
                s[k] |= starts[k] & ml[k];
                tail |= xl[k] & ends[k] != 0;
            }
            lead |= v_bit(&s, last);
        }
        st[at + 4 * W..at + 5 * W].copy_from_slice(&s);
    }
    // a core of one confident base: the read left over whole scores -4 too
    out.lead = m < 2 || lead;
    out.tail = tail;
    let (mut found, mut work, mut sink) = (0u32, 0u32, Vec::new());
    for v in v0..v1 {
        if v_bit(&v_lane::<W>(st, (v - v0) * stride + 3 * W), last) {
            v_back(g, v0, st, stride, [l, 3], bl, &pick, v, last, 1, &mut path, &mut sink, &mut found, &mut work);
            if found >= 2 {
                break;
            }
        }
    }
    // V writes the loser's values from the winner's path: where the loser's one path (kept from its
    // end) is another, its graph differing from the winner's off the SNV too, V does not settle
    if found == 1 && out.winner_paths == 1 && !sink.iter().rev().eq(&out.path) {
        found = 2;
    }
    out.loser_paths = found;
}

/// V's walk back over its lanes: the paths of the core's first `j + 1` bases ending at base `v` with at most
/// `e` mismatches (lane `lanes[e]` holds the paths with `e` of them; `bases` the graph's own), counted into
/// `found` (stopped at 2); the first one found kept in `first` (from its end). A walk past 200,000 steps
/// counts as 2 paths: V then does not settle, and the programme decides.
#[allow(clippy::too_many_arguments)]
fn v_back<const W: usize>(g: &Graph, v0: usize, st: &[u64], stride: usize, lanes: [usize; 2], bases: &[u8], pick: &[[u64; W]; 6], v: usize, j: usize, e: usize, path: &mut Vec<u32>, first: &mut Vec<u32>, found: &mut u32, work: &mut u32) {
    *work += 1;
    if *work > 200_000 {
        *found = 2;
        return;
    }
    let matched = v_bit(&pick[BASE_CODE[bases[v] as usize] as usize], j);
    let sub = if matched {
        e
    } else if e > 0 {
        e - 1
    } else {
        return;
    };
    path.push(v as u32);
    if j == 0 {
        *found += 1;
        if *found == 1 {
            first.clear();
            first.extend_from_slice(path);
        }
    } else {
        let lane = lanes[sub] * W + (j - 1) / 64;
        for &u in g.preds(v) {
            let u = u as usize;
            if u >= v0 && (st[(u - v0) * stride + lane] >> ((j - 1) % 64)) & 1 == 1 {
                v_back(g, v0, st, stride, lanes, bases, pick, u, j - 1, sub, path, first, found, work);
                if *found >= 2 {
                    break;
                }
            }
        }
    }
    path.pop();
}

/// What a state's programme keeps for a read with no base outside its core whose one best path is
/// `path` (graph bases, read base by read base) scoring `score`: what [`super::traceback`] writes
/// walking that path back. The rows of its segments (sorted, each once), the first copy other than
/// 0 on it, its reach, one step at a graph base for each read base, and no base skipped after any.
pub(crate) fn v_derive(g: &Graph, path: &[u32], score: i32) -> (GraphPath, PathSteps) {
    let visited: Vec<u32> = path.iter().rev().copied().collect();
    let mut rows: Vec<usize> = visited.iter().filter_map(|&v| g.segment_of(v as usize).row).collect();
    rows.sort_unstable();
    rows.dedup();
    let copy = visited.iter().map(|&v| g.segment_of(v as usize).copy).find(|&c| c != 0).unwrap_or(0);
    let reach = g.reach_of(&visited);
    let steps = PathSteps { score, steps: path.iter().map(|&v| Step::At(v)).collect(), skipped_after: vec![0u32; path.len()] };
    (GraphPath { score, rows, copy, reach }, steps)
}

/// Tests only: whether two graphs have one shape (both laid out in order, the same edges).
#[cfg(test)]
fn same_shape(a: &Graph, b: &Graph) -> bool {
    a.topological && b.topological && a.pred_off == b.pred_off && a.preds == b.preds
}

/// Tests only: V's scan as first written, the lean scan's reference. Its own checks of the four
/// graphs' shapes, band plans and reaches per read, its own arrays over every base in range, its
/// own base rule (a match written out, not [`BASE_CODE`]), and a band built for the narrow band's
/// check.
#[cfg(test)]
pub(crate) fn v_scan_ref(gs: [&Graph; 4], read: &GraphRead) -> VScan {
    let mut out = VScan::default();
    let seq = read.seq;
    let Some(s0) = seq.iter().position(|&c| c != WILD) else {
        out.why = 1;
        return out;
    };
    if read.lies_in.is_some() {
        out.why = 1;
        return out;
    }
    let s1 = seq.iter().rposition(|&c| c != WILD).unwrap_or(s0);
    out.flank = s0 != 0 || s1 + 1 != seq.len();
    if !(1..4).all(|k| same_shape(gs[0], gs[k])) {
        out.why = 3;
        return out;
    }
    // one band plan for the four (the reach and both bands)
    let planned = bands(gs[0], read);
    out.half = planned.1[0];
    if gs[1..].iter().any(|g| bands(g, read) != planned) {
        out.why = 4;
        return out;
    }
    let trim = planned.0;
    let (v0, v1) = gs[0].range(trim);
    if gs[1..].iter().any(|g| g.range(trim) != (v0, v1)) {
        out.why = 4;
        return out;
    }
    let on: Vec<bool> = (v0..v1).map(|v| gs[0].in_reach(v, trim)).collect();
    if gs[1..].iter().any(|g| (v0..v1).any(|v| g.in_reach(v, trim) != on[v - v0])) {
        out.why = 4;
        return out;
    }
    let core = &seq[s0..=s1];
    match core.len().div_ceil(64) {
        1 => v_w_ref::<1>(gs, core, v0, v1, &on, &mut out),
        2 => v_w_ref::<2>(gs, core, v0, v1, &on, &mut out),
        3 => v_w_ref::<3>(gs, core, v0, v1, &on, &mut out),
        4 => v_w_ref::<4>(gs, core, v0, v1, &on, &mut out),
        _ => out.why = 2,
    }
    if out.winner_paths == 1 && !out.flank {
        let w = if out.hit[0] { 0 } else { 1 };
        let band = GraphBand::reading(gs[w], read, Some(planned.1[0]), trim);
        out.in_band = out.path.iter().enumerate().all(|(j, &v)| band.cell(v as usize, (s0 + j + 1) as u32).is_some());
    }
    out
}

#[cfg(test)]
fn v_w_ref<const W: usize>(gs: [&Graph; 4], core: &[u8], v0: usize, v1: usize, on: &[bool], out: &mut VScan) {
    let m = core.len();
    // the read's masks: A, C, G and T each their own; N in all four and in the mask of the other
    // graph bytes (5); any other read byte is not scanned
    let mut pick = [[0u64; W]; 6];
    for (j, &c) in core.iter().enumerate() {
        let (k, bit) = (j / 64, 1u64 << (j % 64));
        match c {
            b'A' => pick[0][k] |= bit,
            b'C' => pick[1][k] |= bit,
            b'G' => pick[2][k] |= bit,
            b'T' => pick[3][k] |= bit,
            b'N' => {
                for p in [0, 1, 2, 3, 5] {
                    pick[p][k] |= bit;
                }
            }
            _ => {
                out.why = 1;
                return;
            }
        }
    }
    pick[4] = [u64::MAX; W];
    if !m.is_multiple_of(64) {
        pick[4][W - 1] = (1u64 << (m % 64)) - 1;
    }
    let code = |c: u8| match c {
        b'A' => 0,
        b'C' => 1,
        b'G' => 2,
        b'T' => 3,
        b'N' => 4,
        _ => 5,
    };
    let any = pick[4];
    let either = |a: usize, b: usize| -> [u64; W] {
        if a == 4 || b == 4 {
            return any;
        }
        let mut x = pick[a];
        for k in 0..W {
            x[k] |= pick[b][k];
        }
        x
    };
    let n = v1 - v0;
    let (mut r0, mut a0, mut u0) = (vec![[0u64; W]; n], vec![[0u64; W]; n], vec![[0u64; W]; n]);
    let last = m - 1;
    let g = gs[0];
    for v in v0..v1 {
        if !on[v - v0] {
            continue;
        }
        let (mut fr, mut fa, mut fu) = ([0u64; W], [0u64; W], [0u64; W]);
        for &u in g.preds(v) {
            let u = u as usize;
            if u >= v0 && on[u - v0] {
                let i = u - v0;
                for k in 0..W {
                    fr[k] |= r0[i][k];
                    fa[k] |= a0[i][k];
                    fu[k] |= u0[i][k];
                }
            }
        }
        let i = v - v0;
        r0[i] = v_step(fr, pick[code(gs[0].bases[v])], 1);
        a0[i] = v_step(fa, pick[code(gs[1].bases[v])], 1);
        u0[i] = v_step(fu, either(code(gs[2].bases[v]), code(gs[3].bases[v])), 1);
        out.hit[0] |= v_bit(&r0[i], last);
        out.hit[1] |= v_bit(&a0[i], last);
        out.other |= v_bit(&u0[i], last);
    }
    if out.hit[0] == out.hit[1] || out.other {
        return;
    }
    out.deep = true;
    let (w, l) = if out.hit[0] { (0, 1) } else { (1, 0) };
    let (xw, xl) = if w == 0 { (&r0, &a0) } else { (&a0, &r0) };
    let (gw, gl) = (gs[w], gs[l]);
    let mw = |v: usize| pick[code(gw.bases[v])];
    let ml = |v: usize| pick[code(gl.bases[v])];
    // the winner's exact paths
    let (mut found, mut work, mut buf, mut first) = (0u32, 0u32, Vec::new(), Vec::new());
    for v in v0..v1 {
        if on[v - v0] && v_bit(&xw[v - v0], last) {
            v_back_ref(g, v0, on, [xw, xw], &mw, v, last, 0, &mut buf, &mut first, &mut found, &mut work);
            if found >= 2 {
                break;
            }
        }
    }
    out.winner_paths = found;
    if found == 1 {
        first.reverse();
        out.path = first;
    }
    // the loser: its paths with at most one mismatch, and its exact paths of the core less a lead or a tail
    // holding one confident base: starts from the second base to the second confident one, ends from the
    // second-to-last confident base to the second-to-last base
    let confident: Vec<usize> = (0..m).filter(|&j| core[j] != b'N').collect();
    let (mut starts, mut ends) = ([0u64; W], [0u64; W]);
    if m >= 2 {
        for j in 1..=confident[1] {
            starts[j / 64] |= 1u64 << (j % 64);
        }
        for j in confident[confident.len() - 2]..=m - 2 {
            ends[j / 64] |= 1u64 << (j % 64);
        }
    }
    // a core of one confident base: the read left over whole scores -4 too
    out.lead = m < 2;
    let (mut l1, mut s0) = (vec![[0u64; W]; n], vec![[0u64; W]; n]);
    for v in v0..v1 {
        if !on[v - v0] {
            continue;
        }
        let (mut f1, mut f0, mut fs) = ([0u64; W], [0u64; W], [0u64; W]);
        for &u in g.preds(v) {
            let u = u as usize;
            if u >= v0 && on[u - v0] {
                let i = u - v0;
                for k in 0..W {
                    f1[k] |= l1[i][k];
                    f0[k] |= xl[i][k];
                    fs[k] |= s0[i][k];
                }
            }
        }
        let i = v - v0;
        let mut x = v_step(f1, ml(v), 1);
        let y = v_step(f0, any, 1);
        for k in 0..W {
            x[k] |= y[k];
        }
        l1[i] = x;
        if m >= 2 {
            let mv = ml(v);
            let mut x = v_step(fs, mv, 0);
            for k in 0..W {
                x[k] |= starts[k] & mv[k];
                out.tail |= xl[i][k] & ends[k] != 0;
            }
            s0[i] = x;
            out.lead |= v_bit(&s0[i], last);
        }
    }
    let (mut found, mut work, mut sink) = (0u32, 0u32, Vec::new());
    for v in v0..v1 {
        if on[v - v0] && v_bit(&l1[v - v0], last) {
            v_back_ref(g, v0, on, [xl, &l1], &ml, v, last, 1, &mut buf, &mut sink, &mut found, &mut work);
            if found >= 2 {
                break;
            }
        }
    }
    // the loser's one path (kept from its end) must be the winner's, whose values V writes for it
    if found == 1 && out.winner_paths == 1 && !sink.iter().rev().eq(&out.path) {
        found = 2;
    }
    out.loser_paths = found;
}

/// Tests only: [`v_back`] over the reference scan's arrays.
#[cfg(test)]
#[allow(clippy::too_many_arguments)]
fn v_back_ref<const W: usize>(g: &Graph, v0: usize, on: &[bool], st: [&Vec<[u64; W]>; 2], mask: &dyn Fn(usize) -> [u64; W], v: usize, j: usize, e: usize, buf: &mut Vec<u32>, first: &mut Vec<u32>, found: &mut u32, work: &mut u32) {
    *work += 1;
    if *work > 200_000 {
        *found = 2;
        return;
    }
    let matched = v_bit(&mask(v), j);
    let sub = if matched {
        e
    } else if e > 0 {
        e - 1
    } else {
        return;
    };
    buf.push(v as u32);
    if j == 0 {
        *found += 1;
        if *found == 1 {
            first.clear();
            first.extend_from_slice(buf);
        }
    } else {
        for &u in g.preds(v) {
            let u = u as usize;
            if u >= v0 && on[u - v0] && v_bit(&st[sub][u - v0], j - 1) {
                v_back_ref(g, v0, on, st, mask, u, j - 1, sub, buf, first, found, work);
                if *found >= 2 {
                    break;
                }
            }
        }
    }
    buf.pop();
}
