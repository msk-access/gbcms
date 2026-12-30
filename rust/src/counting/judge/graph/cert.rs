//! The certificate: the programme of a band ([`super::run_from`]) truncated at a level, its
//! cells as bit sets per column (bit `i % 64` of word `i / 64` is row i), for short reads'
//! costs ([`super::ErrorModel::certifies`]).
//!
//! - **Why it is exact.** Every cost is 0 or less, so a cell's value is a predecessor's value
//!   plus a cost: a value of the level or more comes only from values of the level or more,
//!   and a value below it from nothing at or above what it is. So the programme run on the
//!   cells of the level or more alone gives every such cell its own value, and no other cell
//!   one. The score is the best total of a cell or the read left over whole: where it is the
//!   level or more, every cell it ties is in the sets, so the score, its ends, its first end
//!   and every walk back from them (the edge search and the path, which only pass cells as
//!   good as the end) are the programme's own.
//! - **The values.** A mismatch and a read base left over cost 4 (nothing where masked), a
//!   gap of k bases 6 + k. Of the level -8 or more: D (an aligned base) 0, -4, -7 or -8; E (a
//!   deletion) and F (an insertion) -7 or -8 (a gap's first base costs 7); A, the best of them.
//! - **The sets per column:** D at 0 or more and at -4 or more (A's too: E and F are below
//!   -4), E, F and A at -7 or more and at -8 or more. D at -7 and -8 are kept only while the
//!   column's ends are read.

use super::super::score::{GAP_EXTEND, GAP_OPEN, MISMATCH, WILD};
use super::columns::Columns;
use super::{Cells, ErrorModel, Graph, GraphBand, GraphRun, Workspace, NEG};

/// The certificate's level: every cell value of -8 or more is the programme's.
pub(crate) const LEVEL: i32 = -8;

// The sets' values are the costs': a mismatch 4, a gap's first base 7, each further base 1.
const _: () = assert!(MISMATCH == -4 && GAP_OPEN == 6 && GAP_EXTEND == 1);

/// The sets, per column: D (and A) at 0 or more, at -4 or more; E, F and A at -7 or more,
/// at -8 or more.
const D0: usize = 0;
const D4: usize = 1;
const E7: usize = 2;
const E8: usize = 3;
const F7: usize = 4;
const F8: usize = 5;
const A7: usize = 6;
const A8: usize = 7;
const SETS: usize = 8;

/// A band's certificate, and the read's rows it is built from. Reused from read to read: its
/// lists only grow.
#[derive(Debug, Default)]
pub(crate) struct Cert {
    /// The band's first base.
    v0: usize,
    /// Per column (base `v0 + c`): its first word (the word of its first row), its number of
    /// words (0: it holds no row) and where its sets start in `bits` (set s, word w at
    /// `at + s * words + w`).
    first: Vec<u32>,
    words: Vec<u32>,
    at: Vec<u32>,
    bits: Vec<u64>,
    /// Per base A, C, G and T, the rows (1..=n) whose read base is that base or masked.
    matches: [Vec<u64>; 4],
    /// The rows whose read bases before them, left over, cost 0 or less, 4 or less, 8 or less.
    starts: [Vec<u64>; 3],
    /// One column's predecessors: their diagonal at 0, -4, -7 and -8 or more, and their
    /// deletion's sources at -7 and -8 or more.
    scratch: Vec<u64>,
}

/// A base's index among A, C, G and T.
#[inline]
fn base_index(b: u8) -> Option<usize> {
    match b {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        _ => None,
    }
}

impl Cert {
    /// The bytes it holds on the heap (its capacities).
    pub(super) fn heap_bytes(&self) -> usize {
        let words = self.bits.capacity() + self.scratch.capacity() + self.matches.iter().chain(&self.starts).map(Vec::capacity).sum::<usize>();
        (self.first.capacity() + self.words.capacity() + self.at.capacity()) * 4 + words * 8
    }

    /// Tests only: every list filled with garbage from `g` (their lengths kept).
    #[cfg(test)]
    pub(super) fn poison(&mut self, g: impl Fn() -> u64) {
        self.v0 = g() as usize % 1_000;
        for v in [&mut self.first, &mut self.words, &mut self.at] {
            v.iter_mut().for_each(|c| *c = g() as u32);
        }
        for v in [&mut self.bits, &mut self.scratch].into_iter().chain(self.matches.iter_mut()).chain(self.starts.iter_mut()) {
            v.iter_mut().for_each(|c| *c = g() << 31 ^ g());
        }
    }

    /// The read's rows: per base, those it matches; those the read bases before them start at.
    fn rows(&mut self, read: &[u8], lead: &[i32]) {
        let words = read.len() / 64 + 1;
        for v in self.matches.iter_mut().chain(self.starts.iter_mut()) {
            v.clear();
            v.resize(words, 0);
        }
        for i in 1..=read.len() {
            let (k, b) = (i / 64, 1u64 << (i % 64));
            let r = read[i - 1];
            if r == WILD {
                self.matches.iter_mut().for_each(|m| m[k] |= b);
            } else if let Some(j) = base_index(r) {
                self.matches[j][k] |= b;
            }
            for (s, at) in self.starts.iter_mut().zip([0, -4, -8]) {
                if lead[i - 1] >= at {
                    s[k] |= b;
                }
            }
        }
    }

    /// Where the cell of base `v`, row `i` (a cell of the band) has its bit: the index of its
    /// word in the first set, the column's words, and the bit.
    #[inline]
    fn slot(&self, v: usize, i: u32) -> (usize, usize, u64) {
        let c = v - self.v0;
        let nw = self.words[c] as usize;
        let w = (i / 64 - self.first[c]) as usize;
        debug_assert!(w < nw, "a cell of the band");
        (self.at[c] as usize + w, nw, 1u64 << (i % 64))
    }

    #[inline]
    fn has(&self, k: usize, nw: usize, s: usize, b: u64) -> bool {
        self.bits[k + s * nw] & b != 0
    }
}

impl Cells for Cert {
    #[inline]
    fn a(&self, v: usize, i: u32, _: usize) -> i32 {
        let (k, nw, b) = self.slot(v, i);
        if self.has(k, nw, D0, b) {
            0
        } else if self.has(k, nw, D4, b) {
            -4
        } else if self.has(k, nw, A7, b) {
            -7
        } else if self.has(k, nw, A8, b) {
            -8
        } else {
            NEG
        }
    }
    #[inline]
    fn e(&self, v: usize, i: u32, _: usize) -> i32 {
        let (k, nw, b) = self.slot(v, i);
        if self.has(k, nw, E7, b) {
            -7
        } else if self.has(k, nw, E8, b) {
            -8
        } else {
            NEG
        }
    }
    #[inline]
    fn f(&self, v: usize, i: u32, _: usize) -> i32 {
        let (k, nw, b) = self.slot(v, i);
        if self.has(k, nw, F7, b) {
            -7
        } else if self.has(k, nw, F8, b) {
            -8
        } else {
            NEG
        }
    }
}

/// The certificate of `read`'s programme over `band` of `g` (laid out in order; costs that
/// certify): the run's score, its end and (in `ws.ends`) every cell scoring it, in the
/// programme's order, where the score is [`LEVEL`] or more; None where it is below. Fills
/// `ws.lead` and `ws.cert`; the programme's arrays are not touched.
pub(super) fn certify<M: ErrorModel>(m: &M, read: &[u8], g: &Graph, band: &GraphBand, ws: &mut Workspace) -> Option<GraphRun> {
    debug_assert!(m.certifies() && g.topological);
    ws.lead.clear();
    ws.lead.push(0);
    for &b in read {
        // the early stop's start rows are a prefix: a base left over costs 0 or less
        debug_assert!(m.overhang(b) <= 0, "a base left over costs 0 or less");
        let last = *ws.lead.last().unwrap();
        ws.lead.push(last + m.overhang(b));
    }
    let Workspace { lead, ends, cert, columns, .. } = ws;
    if g.shares_columns() {
        cert.fill::<true>(read, g, band, lead, ends, columns)
    } else {
        cert.fill::<false>(read, g, band, lead, ends, columns)
    }
}

impl Cert {
    /// `SHARE`: each different column's sets are filled and kept once, as the programme's cells are
    /// ([`super::columns`]); `at` holds where each base's column has them.
    fn fill<const SHARE: bool>(&mut self, read: &[u8], g: &Graph, band: &GraphBand, lead: &[i32], ends: &mut Vec<(u32, u32)>, columns: &mut Columns) -> Option<GraphRun> {
        let n = read.len();
        self.rows(read, lead);
        let Cert { v0, first, words, at, bits, matches, starts, scratch } = self;
        *v0 = band.v0;
        for v in [&mut *first, &mut *words, &mut *at] {
            v.clear();
        }
        bits.clear();
        ends.clear();
        let total_lead = lead[n];
        let mut score = total_lead;
        // Only a cell of the rows from `i0` on can end with a total of the level or more (the
        // read left over after it costs `total_lead - lead[i]`, which only grows with i).
        let i0 = (0..=n).find(|&i| total_lead - lead[i] >= LEVEL).unwrap_or(n);
        // A cell of the level or more comes from a start of the level or more (on the rows up to
        // `s_max`) or from such a cell of a predecessor. So once no column after this one holds a
        // start row and no column so far with such a cell has a successor after this one, no later
        // cell is of the level or more; where the score is below the level, it stays below.
        let s_max = lead[..n].iter().take_while(|&&l| l >= LEVEL).count();
        let last_start = (0..band.v1 - band.v0).rev().find(|&c| band.lo[c] <= band.hi[c] && band.lo[c] as usize <= s_max);
        let mut live_until = 0usize;
        let last_succ = |v: usize| g.succs(v).iter().copied().max().unwrap_or(0) as usize;
        if SHARE {
            columns.begin(g, band);
        }
        for c in 0..band.v1 - band.v0 {
            let v = band.v0 + c;
            if score < LEVEL && v > live_until && last_start.is_none_or(|l| c > l) {
                return None;
            }
            let (lo, hi) = (band.lo[c], band.hi[c]);
            let here = bits.len();
            at.push(here as u32);
            if lo > hi {
                first.push(0);
                words.push(0);
                if SHARE {
                    columns.skip();
                }
                continue;
            }
            let (fw, lw) = ((lo / 64) as usize, (hi / 64) as usize);
            let nw = lw - fw + 1;
            first.push(fw as u32);
            words.push(nw as u32);
            if SHARE {
                if let Some(kept) = columns.take(g, band, v) {
                    at[c] = kept.at;
                    kept.end_at(v, score, ends);
                    if kept.live {
                        live_until = live_until.max(last_succ(v));
                    }
                    continue;
                }
            }
            let (score_before, ends_before) = (score, ends.len());
            // The predecessors' diagonal (row i from their row i - 1) at 0, -4, -7 and -8 or
            // more, and the sources of a deletion (their row i) at -7 and -8 or more.
            scratch.clear();
            scratch.resize(6 * nw, 0);
            for &u in g.preds(v) {
                let u = u as usize;
                if u < band.v0 || u >= band.v1 {
                    continue;
                }
                let cu = u - band.v0;
                let nu = words[cu] as usize;
                if nu == 0 {
                    continue;
                }
                let (fu, au) = (first[cu] as usize, at[cu] as usize);
                gather(scratch, &bits[au..au + SETS * nu], fu, nu, fw, nw);
            }
            bits.resize(here + SETS * nw, 0);
            let base = g.bases[v];
            let kind = if base == WILD { None } else { Some(base_index(base)) };
            let mut d0_up = 0u64;
            let mut live = 0u64;
            for w in 0..nw {
                let gw = fw + w;
                let first_bit = if gw == fw { lo % 64 } else { 0 };
                let last_bit = if gw == lw { hi % 64 } else { 63 };
                let rows = (!0u64 >> (63 - last_bit)) & (!0u64 << first_bit);
                // the rows whose read base costs nothing against the base
                let mt = match kind {
                    None => !0u64,
                    Some(Some(j)) => matches[j][gw],
                    Some(None) => {
                        let mut x = 0u64;
                        for b in first_bit..=last_bit {
                            let r = read[gw * 64 + b as usize - 1];
                            if r == base || r == WILD {
                                x |= 1 << b;
                            }
                        }
                        x
                    }
                };
                // the best of the diagonal and the start at 0, -4, -7, -8 or more
                let g0 = scratch[w] | starts[0][gw];
                let g4 = g0 | scratch[nw + w] | starts[1][gw];
                let g7 = g4 | scratch[2 * nw + w];
                let g8 = g7 | scratch[3 * nw + w] | starts[2][gw];
                let d0 = g0 & mt & rows;
                let d4 = (g4 & mt | g0 & !mt) & rows;
                let d7 = (g7 & mt | g0 & !mt) & rows;
                let d8 = (g8 & mt | g4 & !mt) & rows;
                let e7 = scratch[4 * nw + w] & rows;
                let e8 = (scratch[5 * nw + w] | e7) & rows;
                // an insertion opened after D at 0 one row up (-7), or two rows up (-8)
                let f7 = (d0 << 1 | d0_up >> 63) & rows;
                let f8 = (f7 | d0 << 2 | d0_up >> 62) & rows;
                d0_up = d0;
                let k = here + w;
                let a8 = d8 | e8 | f8;
                for (s, x) in [(D0, d0), (D4, d4), (E7, e7), (E8, e8), (F7, f7), (F8, f8), (A7, d7 | e7 | f7), (A8, a8)] {
                    bits[k + s * nw] = x;
                }
                live |= a8;
                // the best ends: every cell scoring the best total, in row order (of the rows
                // from `i0` on: the others' totals are below the level)
                if gw * 64 + 63 < i0 {
                    continue;
                }
                let mut x = if i0 > gw * 64 { d8 & !0u64 << (i0 - gw * 64) } else { d8 };
                while x != 0 {
                    let b = x.trailing_zeros();
                    x &= x - 1;
                    let bit = 1u64 << b;
                    let d = if d0 & bit != 0 {
                        0
                    } else if d4 & bit != 0 {
                        -4
                    } else if d7 & bit != 0 {
                        -7
                    } else {
                        -8
                    };
                    let i = gw * 64 + b as usize;
                    let total = d + (total_lead - lead[i]);
                    if total >= score {
                        if total > score {
                            score = total;
                            ends.clear();
                        }
                        ends.push((i as u32, v as u32));
                    }
                }
            }
            if live != 0 {
                live_until = live_until.max(last_succ(v));
            }
            if SHARE {
                // its ends stand last in the list (none where its best total is below the score)
                let ends_at = if score > score_before { 0 } else { ends_before };
                let len = SETS * nw;
                let same = |k: usize| bits[k..k + len] == bits[here..here + len];
                if !columns.settle(g, band, v, len, score, (ends_at, ends.len()), live != 0, same) {
                    at[c] = columns.start(c) as u32;
                    bits.truncate(here);
                }
            }
        }
        if score < LEVEL {
            return None;
        }
        // The first end by row, then base; none where the read left over whole scores as well.
        let end = if score > total_lead { ends.iter().copied().min() } else { None };
        Some(GraphRun { score, end, clipped: false })
    }
}

/// Adds the words of a predecessor (its first word `fu`, its `nu` words, its sets `pb`) to a
/// column's (its first word `fw`, its `nw` words; `scratch` as [`Cert::fill`] lays it out): its
/// diagonal (row i from its row i - 1) at 0, -4, -7 and -8 or more, and its rows at D 0 or more
/// and E -7 or more (a deletion's sources). Only the words both hold are read, with the carry
/// into them and into the word after its last.
#[inline]
fn gather(scratch: &mut [u64], pb: &[u64], fu: usize, nu: usize, fw: usize, nw: usize) {
    const DIAG: [usize; 4] = [D0, D4, A7, A8];
    let (lo, hi) = (fw.max(fu), (fw + nw).min(fu + nu));
    // the carry into the first word both hold: the predecessor's word before it
    let mut prev = [0u64; 4];
    if lo > fu && lo <= fu + nu {
        for (p, s) in prev.iter_mut().zip(DIAG) {
            *p = pb[s * nu + lo - 1 - fu];
        }
    }
    for gw in lo..hi {
        let (o, w) = (gw - fu, gw - fw);
        for (k, s) in DIAG.into_iter().enumerate() {
            let cur = pb[s * nu + o];
            scratch[k * nw + w] |= cur << 1 | prev[k] >> 63;
            prev[k] = cur;
        }
        scratch[4 * nw + w] |= pb[D0 * nu + o];
        scratch[5 * nw + w] |= pb[E7 * nu + o];
    }
    // the word after the predecessor's last, where the column holds it: the carry alone
    let after = fu + nu;
    if after >= fw && after < fw + nw {
        for (k, p) in prev.into_iter().enumerate() {
            scratch[k * nw + after - fw] |= p >> 63;
        }
    }
}
