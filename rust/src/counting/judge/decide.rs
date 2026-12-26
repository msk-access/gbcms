//! A read's call from its scores against the site's haplotypes, and the call mapped onto
//! the engine's `ClassifyResult`.
//!
//! With H_alt the haplotypes carrying X at its site, H_ref those with the reference's
//! bases there and H_other those with another allele: ALT where the best of H_alt beats
//! the best of the rest by [`DELTA`] (one confident base), REF and OTHER likewise, else
//! depth only. No priors; a tie is never credited.

use std::collections::{BTreeSet, VecDeque};

use log::{debug, trace};
use crate::shared::bam_utils::{int_tag, placement_tags, PlacementTags};
use rust_htslib::bam::record::{Cigar, Record};


use super::graph::{self, ShortReads, Workspace};
use super::haplotypes::{graphs_bytes, neither_trace, other_option, AlnTags, Class, Hap, NeitherRule, OwnGapRule, ReadView, RefBaseRule, Scorer, Site, StateGraph};
use super::score::{Alignment, Placed, DELTA, MISMATCH, WILD};
use crate::counting::carrier::{mnv_block_judged, readable_range, run_reaching, ReadRules};
use crate::counting::utils::{soft_clips, ClassifyPhase, ClassifyResult};
use crate::counting::window::{allele_kind, AlleleKind};
use crate::shared::bam_utils::{cigar_of, find_read_pos, fragment_query_span, ref_end};
use crate::types::Variant;

/// The phase a judged call reports: the one downstream treats as decided by the read's
/// bases (as the junction judge's calls are). `Structural` would exempt an ALT call from
/// the sibling contest, `Alignment` would demote a pure indel's there; the judge weighs
/// the site's alleles itself, so neither special case is wanted.
pub(crate) const PHASE: ClassifyPhase = ClassifyPhase::MaskedCompare;

/// A held-back read whose own alignment writes a deletion of this many bases or more names no
/// row it ties ALT with, unless that deletion is the named row or X itself (TIED_WITH;
/// [`classify`]).
const TIED_OWN_DELETION: u32 = 20;

/// The deletions of [`TIED_OWN_DELETION`] bases or more the read's own alignment writes, as
/// (the first deleted base, 0-based genome; the length).
fn long_deletions(record: &Record) -> Vec<(i64, i64)> {
    let mut at = record.pos();
    let mut out = Vec::new();
    for op in cigar_of(record).iter() {
        match *op {
            Cigar::Del(n) => {
                if n >= TIED_OWN_DELETION {
                    out.push((at, i64::from(n)));
                }
                at += i64::from(n);
            }
            Cigar::Match(n) | Cigar::Equal(n) | Cigar::Diff(n) | Cigar::RefSkip(n) => at += i64::from(n),
            _ => {}
        }
    }
    out
}

/// Whether a deletion a read's alignment writes (its first deleted base, 0-based; its length)
/// is listed row `row` (`Variant::reach_rows`: 0-based POS, REF, ALT): the row removes as
/// many bases as the deletion, and the deletion starts within that many bases of the row's
/// first removed base (an aligner may place it elsewhere in a repeat).
fn deletion_is_row((start, len): (i64, i64), row: &(i64, String, String)) -> bool {
    let (pos, r, a) = row;
    let net = r.len() as i64 - a.len() as i64;
    let shared = r.bytes().zip(a.bytes()).take_while(|(x, y)| x.eq_ignore_ascii_case(y)).count() as i64;
    net == len && (start - (pos + shared)).abs() <= net
}

/// A read's call at X.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Call {
    Alt,
    Ref,
    Other,
    Depth,
}

/// A read's call, with the quality of the bases that decided it (REF and ALT calls),
/// its best score per class (ALT, REF, OTHER), and, where asked, whether its alignment
/// to the haplotype it was called on holds X's anchor there.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Verdict {
    pub(crate) call: Call,
    pub(crate) qual: u8,
    pub(crate) best: [Option<i32>; 3],
    pub(crate) holds_anchor: bool,
    /// The read bases (`ReadView` indices, `[first, after)`) its alignment to the
    /// haplotype it was called on places, where asked for the anchor.
    pub(crate) placed: Option<(usize, usize)>,
    /// An ALT call on a substitution that read every base X changes confidently, as X's.
    pub(crate) confirmed: bool,
    /// For an ALT call, the states holding X's change the read spells whole
    /// ([`Site::spelled_holders`]).
    pub(crate) spells: u32,
    /// For an ALT call, the alleles that are X with listed neighbours the read spells
    /// whole ([`Site::spelled_x_spellings`]), a bit per [`Site::x_spellings`].
    pub(crate) spells_x: u64,
    /// Measurement only, the "fits nothing" decision package: the site states the full
    /// programme decided (the band could not), whether the rule sent the read to depth,
    /// and its fit to the local reference neighbourhood where that was computed.
    pub(crate) fits: FitsTrace,
    /// The read's best score over every candidate sequence is below [`FITS_NOTHING`]: it
    /// fits none of them, whether or not the fit rule made it depth only. Diagnostic (UNEXPLAINED_READS).
    pub(crate) fits_none: bool,
    /// Measurement only, TEMPORARY: where a substitution's telling bases lie in the read's
    /// soft clip (asked for the anchor), the clip's bases around them ([`ClipBases`]).
    pub(crate) clip: Option<ClipBases>,
    /// Measurement only: what the read shows at X's telling bases that is neither allele's
    /// ([`NeitherTrace`]), where traced or the switch is on.
    pub(crate) neither: NeitherTrace,
    /// Measurement only: the states the general own-gap rule dropped ([`OwnGapTrace`]).
    pub(crate) owngap: OwnGapTrace,
    /// For a held-back read, what it says of the listed rows ([`Named`]). Diagnostic only.
    pub(crate) named: Named,
}

/// What a read the judge holds back (depth only, or another allele) says of the input's other
/// rows within reach (RJ-34), as indices into `Variant::reach_rows` ([`Site::listed_row`]),
/// [`NO_ROW`] where none. Diagnostic only: no call depends on it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct Named {
    /// The listed rows the read ties ALT with (TIED_WITH), the first [`NAMED_MAX`] in input
    /// order: for every class within [`DELTA`] of ALT, its own listed allele, or a listed
    /// neighbour on its winning path that is what lets it tie: with that row left out, ALT
    /// still scores within [`DELTA`] of the read's best and the class falls [`DELTA`] or more
    /// behind ALT ([`named_rows`]).
    pub(crate) tied: [u16; NAMED_MAX],
    /// The listed allele at X's site the read fits better than ALT and REF, by [`DELTA`] or
    /// more (OBSERVED_ALLELE / COEXISTING_ALLELE).
    pub(crate) fits: u16,
}

/// No listed row ([`Named`]).
pub(crate) const NO_ROW: u16 = u16::MAX;
/// The listed rows a held-back read names as tied, at most ([`Named::tied`]): one class's tie
/// rests on one neighbour or its own allele, so more than one is rare.
pub(crate) const NAMED_MAX: usize = 4;

impl Default for Named {
    fn default() -> Self {
        Named { tied: [NO_ROW; NAMED_MAX], fits: NO_ROW }
    }
}

/// Measurement only (`GBCMS_JUDGE_OWNGAP=all`): the states (ALT 0, REF 1, OTHER 2) a read
/// reached only through an indel of its own at their change, dropped before the margin
/// decided; the call the margin gave before; and whether more than one state stood within
/// the margin of the best (a tie) or one beat the rest (a win).
#[derive(Debug, Clone, Copy, Default)]
pub(crate) struct OwnGapTrace {
    pub(crate) dropped: [bool; 3],
    pub(crate) before: Option<Call>,
    pub(crate) tie: bool,
}

/// Measurement only, TEMPORARY: a REF or ALT call's read at X's telling bases (on the called
/// haplotype): how many there are and are read confidently, the neither bases among them (up
/// to four: offset among the telling bases, base, quality, how many other reads of the row
/// read it the same at the same place, and that place relative to X by the read's own
/// alignment, `i32::MIN` where it leaves it unplaced), and the read's confident bases and
/// mismatches on that haplotype elsewhere.
#[derive(Debug, Clone, Copy, Default)]
pub(crate) struct NeitherTrace {
    pub(crate) on: bool,
    pub(crate) call: u8,
    pub(crate) size: u16,
    pub(crate) telling: u16,
    pub(crate) conf: u16,
    pub(crate) n: u8,
    pub(crate) bases: [(u16, u8, u8, u16, i32); 4],
    pub(crate) max_recur: u32,
    pub(crate) bg_conf: u32,
    pub(crate) bg_mm: u32,
    /// Of those mismatches, the ones no other read of the row reads the same at that place.
    pub(crate) bg_single: u32,
    pub(crate) moved: bool,
    /// The neither bases lying where both alleles' reads are read alike (`window`).
    pub(crate) window: u8,
}

/// Measurement only: what the "fits nothing" rule saw of one read (see [`Verdict::fits`]).
#[derive(Debug, Clone, Copy, Default)]
pub(crate) struct FitsTrace {
    pub(crate) full: u8,
    pub(crate) states: u8,
    pub(crate) fired: bool,
    pub(crate) neighbourhood: Option<i32>,
}

/// Measurement only, TEMPORARY (the clip-admission measurement): a substitution's
/// telling bases read in a soft clip, and the clip's other bases on the called
/// haplotype: `beyond` past them towards the read's end, `between` from the aligned
/// bases to them; each (confident and matching, confident and not, unconfident).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct ClipBases {
    pub(crate) tail: bool,
    pub(crate) beyond: (u16, u16, u16),
    pub(crate) between: (u16, u16, u16),
    /// Telling bases inside the clip, of all of them.
    pub(crate) in_clip: (u16, u16),
}

/// Measurement only, TEMPORARY: which reads off the anchor a substitution row admits
/// (`GBCMS_JUDGE_CLIPSUB`): `admit` (RJ-13, the default); `off` (none, by a clip or
/// not, as the rules and the sign-out counter admit none); `anchored:N` (a clip only
/// where it holds N confident bases past X's telling bases, matching the called
/// haplotype); `clean:N` (as anchored, with no confident mismatch among the clip's
/// other bases).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum ClipSub {
    Admit,
    Off,
    Anchored(u16),
    Clean(u16),
}

pub(crate) fn clip_sub() -> ClipSub {
    static OPT: std::sync::OnceLock<ClipSub> = std::sync::OnceLock::new();
    *OPT.get_or_init(|| {
        let v = std::env::var("GBCMS_JUDGE_CLIPSUB").unwrap_or_default();
        let n = |s: &str| s.parse::<u16>().unwrap_or(0);
        match v.split_once(':') {
            _ if v == "off" => ClipSub::Off,
            Some(("anchored", k)) => ClipSub::Anchored(n(k)),
            Some(("clean", k)) => ClipSub::Clean(n(k)),
            _ => ClipSub::Admit,
        }
    })
}

/// Measurement only: [`ClipBases`] for a read whose telling bases (`idx`, read
/// indices) lie in its soft clip, on the alignment `wa` to `hap` (its columns from `off`);
/// None where none does.
fn clip_bases(read: &ReadView, hap: &Hap, wa: &Alignment, off: usize, idx: &[usize]) -> Option<ClipBases> {
    let (lo, hi) = (*idx.iter().min()?, *idx.iter().max()?);
    let n = read.seq.len();
    let (lead, tail) = read.clipped_ends();
    let tally = |r: std::ops::Range<usize>| {
        let mut t = (0u16, 0u16, 0u16);
        for i in r.filter(|i| !idx.contains(i)) {
            let b = read.seq[i];
            match wa.placed[i] {
                _ if b == WILD => t.2 += 1,
                Placed::At(c) if hap.base(c + off) == WILD => t.2 += 1,
                Placed::At(c) if hap.base(c + off) == b => t.0 += 1,
                _ => t.1 += 1,
            }
        }
        t
    };
    let inside = |f: &dyn Fn(usize) -> bool| idx.iter().filter(|&&i| f(i)).count() as u16;
    if lo < lead {
        Some(ClipBases {
            tail: false,
            beyond: tally(0..lo),
            between: tally(hi + 1..lead.max(hi + 1)),
            in_clip: (inside(&|i| i < lead), idx.len() as u16),
        })
    } else if tail > 0 && hi >= n - tail {
        Some(ClipBases {
            tail: true,
            beyond: tally(hi + 1..n),
            between: tally((n - tail).min(lo)..lo),
            in_clip: (inside(&|i| i >= n - tail), idx.len() as u16),
        })
    } else {
        None
    }
}

/// The fit rule: which test, if any, makes a read that fits none of the site's candidate
/// sequences depth only on the graph scorer (decided 2026-10-25: `xs`). The other options
/// stay behind `GBCMS_JUDGE_FITS` for measurement, TEMPORARY. Whatever the rule, such a
/// read is named in the row's `UNEXPLAINED_READS` diagnostic.
/// - `xs` (the default): the aligner places the read elsewhere at least as well (XS at
///   least AS; MAPQ 0 where it wrote no XS) and its best score is below [`FITS_NOTHING`]:
///   a read the aligner doubts and no candidate sequence explains. A read that fits none
///   but that the aligner places here alone is judged by its margin, as any other.
/// - `exact`: the read's best score over every state below [`FITS_NOTHING`].
/// - `off`: no fit test; the margin alone decides.
/// - `scaled[:R]`: below R confident mismatches per 100 confident read bases ([`SCALED_RATE`]
///   where R is not given), so the budget follows the read's length.
/// - `relative[:M]`: below the read's fit to the local reference neighbourhood (anywhere
///   on the window's reference) by more than M (default one confident base): the read fits
///   somewhere nearby better than in any state here.
/// - `xspure`: the aligner places the read elsewhere at least as well, whatever its score;
///   decided from the tags before any programme runs.
/// - `xsscaled[:R]`: depth only where both `xs` and `scaled:R` would make it so: the aligner
///   doubts the read and its best score is below both [`FITS_NOTHING`] and R confident
///   mismatches per 100 confident read bases. Every read either rule judges is judged.
///
/// With `GBCMS_JUDGE_FITS_MEASURE=1`, every read whose best score is below a confident
/// base also gets its neighbourhood fit computed, for the trace.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) enum FitsRule {
    Exact,
    Off,
    Scaled(f64),
    Relative(i32),
    Xs,
    XsPure,
    XsScaled(f64),
}

/// The `scaled` option's rate where none is given: confident mismatches per 100 confident
/// read bases.
pub(crate) const SCALED_RATE: f64 = 10.0;

pub(crate) fn fits_rule() -> FitsRule {
    static RULE: std::sync::OnceLock<FitsRule> = std::sync::OnceLock::new();
    *RULE.get_or_init(|| parse_fits(&std::env::var("GBCMS_JUDGE_FITS").unwrap_or_default()))
}

/// The fit rule a `GBCMS_JUDGE_FITS` value names; `xs` where it names none.
fn parse_fits(v: &str) -> FitsRule {
    let (name, arg) = v.split_once(':').map_or((v, None), |(n, a)| (n, Some(a)));
    match name {
        "off" => FitsRule::Off,
        "scaled" => FitsRule::Scaled(arg.and_then(|a| a.parse().ok()).unwrap_or(SCALED_RATE)),
        "relative" => FitsRule::Relative(arg.and_then(|a| a.parse().ok()).unwrap_or(DELTA)),
        "exact" => FitsRule::Exact,
        "xspure" => FitsRule::XsPure,
        "xsscaled" => FitsRule::XsScaled(arg.and_then(|a| a.parse().ok()).unwrap_or(SCALED_RATE)),
        _ => FitsRule::Xs,
    }
}

fn fits_measure() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var("GBCMS_JUDGE_FITS_MEASURE").is_ok_and(|v| v == "1"))
}

/// A read whose best score on every candidate sequence is below this (ten confident
/// mismatches) fits none of them: depth only where the fit rule says so ([`FitsRule`]),
/// and named in the row's `UNEXPLAINED_READS` diagnostic.
pub(crate) const FITS_NOTHING: i32 = 10 * crate::counting::judge::score::MISMATCH;

/// Whether `rule` makes a read whose best score over the site's states is `top` depth
/// only; the neighbourhood fit, where the rule or the measurement computed it.
fn fits_nothing(rule: FitsRule, site: &Site, read: &ReadView, top: i32) -> (bool, Option<i32>) {
    let neighbourhood = || site.neighbourhood_fit(read);
    let measured = (fits_measure() && top <= -DELTA).then(neighbourhood);
    let fired = match rule {
        FitsRule::Exact => top < FITS_NOTHING,
        FitsRule::Off => false,
        FitsRule::Scaled(rate) => top < scaled_floor(rate, read),
        FitsRule::Relative(margin) => {
            // a neighbourhood fit is at most 0, so a read within the margin of 0 is kept
            if top >= -margin {
                false
            } else {
                let nb = measured.unwrap_or_else(neighbourhood);
                return (top < nb - margin, Some(nb));
            }
        }
        FitsRule::Xs => top < FITS_NOTHING && read.tags.fits_elsewhere(),
        FitsRule::XsPure => read.tags.fits_elsewhere(),
        FitsRule::XsScaled(rate) => top < FITS_NOTHING && top < scaled_floor(rate, read) && read.tags.fits_elsewhere(),
    };
    (fired, measured)
}

/// The `scaled` option's floor for `read`: `rate` confident mismatches per 100 of its
/// confident bases, rounded up.
fn scaled_floor(rate: f64, read: &ReadView) -> i32 {
    let budget = (rate * read.confident() as f64 / 100.0).ceil() as i32;
    budget * crate::counting::judge::score::MISMATCH
}

/// The class whose best beats every other class's best by [`DELTA`]; else, where
/// another allele and X (or REF) both beat the third class by as much, partial
/// evidence (the read is that allele or X, never credited: RJ-25); else depth only.
pub(crate) fn decide(best: [Option<i32>; 3]) -> Call {
    let v = best.map(|b| b.map_or(i64::MIN / 4, i64::from));
    let calls = [Call::Alt, Call::Ref, Call::Other];
    let delta = i64::from(DELTA);
    for k in 0..3 {
        let rest = (0..3).filter(|&o| o != k).map(|o| v[o]).max().unwrap_or(i64::MIN / 4);
        if best[k].is_some() && v[k] - rest >= delta {
            return calls[k];
        }
    }
    // ALT 0, REF 1, OTHER 2: another allele tied with one of REF and X, the other beaten
    if tied_with(best).is_some() {
        return Call::Other;
    }
    Call::Depth
}

/// Where no class beats both others by [`DELTA`]: the class (ALT 0, REF 1) another allele
/// ties with, the remaining one beaten by both.
fn tied_with(best: [Option<i32>; 3]) -> Option<usize> {
    let v = best.map(|b| b.map_or(i64::MIN / 4, i64::from));
    let delta = i64::from(DELTA);
    [(0, 1), (1, 0)]
        .into_iter()
        .find(|&(tied, beaten)| {
            best[2].is_some() && best[tied].is_some() && (v[2] - v[tied]).abs() < delta && v[2].min(v[tied]) - v[beaten] >= delta
        })
        .map(|(tied, _)| tied)
}

/// [`judge_kept`] with nothing kept from another read.
#[cfg(test)]
pub(crate) fn judge(site: &Site, read: &ReadView, min_baseq: u8, ask_anchor: bool) -> Verdict {
    judge_kept(site, read, min_baseq, ask_anchor, None).0
}

/// Judge one read against the site's haplotypes. A REF or ALT call stands only where
/// the read's alignment to the winning haplotype reads the bases that tell X from REF
/// at X's site: an ALT call (X a substitution or a delins) every one of X's own,
/// confidently and as X's; a REF call on a substitution every one of REF's, covered (as
/// the size-specific rules require of an MNP's block). A read that shows part of them is
/// depth only. With `ask_anchor` (a read the genome places
/// off X's anchor), the verdict says whether its alignment to the winning haplotype
/// holds the anchor there.
///
/// `kept`: what an earlier read alike in its bases (masked) and placement left (its
/// programmes' scores, bands and paths, and the alignments built since, all fixed by those
/// alone); under the graph scorer the read's [`Scored`] is given back for the next such
/// read. The call is the read's own: the aligner's tags, its qualities and whether its
/// anchor is asked for are weighed afresh.
pub(crate) fn judge_kept(site: &Site, read: &ReadView, min_baseq: u8, ask_anchor: bool, kept: Option<std::rc::Rc<Scored>>) -> (Verdict, Option<std::rc::Rc<Scored>>) {
    judge_graph(site, read, min_baseq, ask_anchor, kept)
}

/// A read's programmes over a site's state graphs, fixed by its bases (masked) and
/// placement: each state's best score (per class, the best and the first state reaching
/// it), the band that decided each, the rows each state's best path takes, and the
/// haplotypes those spell and the read's alignments to them, built as asked for and kept
/// for the reads alike.
pub(crate) struct Scored {
    best: [Option<(i32, usize)>; 3],
    halves: Vec<Option<i64>>,
    /// Per state a call can be examined on (each class's best, and state 0), the rows its best
    /// path takes; for the other states, which no reader asks, those of a read with no path:
    /// none, copy 0 and no reach ([`score_once`]).
    rows: Vec<Vec<usize>>,
    /// Per state, the copy of its graph's mirror zone its best path runs through
    /// ([`graph::GraphPath::copy`]).
    copies: Vec<u32>,
    /// Per state, the stretch of the window its best path spans ([`graph::GraphPath::reach`]).
    reach: Vec<(i64, i64)>,
    /// The graphs the read was scored on where not the site's first ones: those laid with
    /// copies of the masks' zone for the changes the read spans ([`Site::graphs_over`]).
    over: Option<std::rc::Rc<Vec<StateGraph>>>,
    /// Whether the site keeps `over` (charged to the budget once, there). A set the site did not
    /// keep is this read's own and counted with it ([`Scored::heap_bytes`]).
    over_kept: bool,
    /// The changes the read was held to there: those it carries and those it spans without
    /// carrying ([`graph::GraphRead::lies_in`]); None on the first graphs.
    lies_in: Option<(Vec<usize>, Vec<usize>)>,
    haps: std::cell::RefCell<Vec<(usize, std::rc::Rc<Hap>)>>,
    aligns: std::cell::RefCell<Vec<(usize, Aligned)>>,
    /// Per state a call can be examined on (each class's best, and state 0), its best path read
    /// base by read base ([`graph::kept_path_steps`]): the read's alignment to the state's
    /// haplotype, which its call is examined on. None for the other states: kept with the
    /// read's programmes for every read alike, their two read-length arrays would only hold
    /// memory.
    steps: Vec<Option<graph::PathSteps>>,
}

impl Scored {
    /// The graphs the read was scored on.
    fn graphs<'a>(&'a self, site: &'a Site) -> &'a [StateGraph] {
        self.over.as_deref().map_or_else(|| site.first_graphs(), |g| &g[..])
    }

    /// The bytes it holds (its capacities, the path steps, and the haplotypes and alignments
    /// built so far), for the row caches' budget.
    pub(crate) fn heap_bytes(&self) -> usize {
        let rows: usize = self.rows.iter().map(|r| r.capacity() * 8).sum::<usize>() + self.rows.capacity() * 24;
        let steps: usize = self.steps.iter().flatten().map(|p| p.steps.capacity() * std::mem::size_of::<graph::Step>() + p.skipped_after.capacity() * 4).sum::<usize>()
            + self.steps.capacity() * std::mem::size_of::<Option<graph::PathSteps>>();
        let haps: usize = self.haps.borrow().iter().map(|(_, h)| h.heap_bytes() + std::mem::size_of::<Hap>() + 16).sum();
        let aligns: usize = self.aligns.borrow().iter().map(|(_, a)| a.0.heap_bytes() + std::mem::size_of::<Laid>() + 16).sum();
        let over: usize = self.over.as_ref().filter(|_| !self.over_kept).map_or(0, |g| graphs_bytes(g));
        std::mem::size_of::<Scored>() + self.halves.capacity() * 16 + rows + steps + haps + aligns + over
    }
}

/// Per class, the best score and the first candidate (haplotype or state) reaching it.
fn raise(best: &mut [Option<(i32, usize)>; 3], class: usize, s: i32, h: usize) {
    let slot = &mut best[class];
    if slot.is_none_or(|(b, bh)| s > b || (s == b && h < bh)) {
        *slot = Some((s, h));
    }
}

/// [`judge`] on the site's graphs: per state, the read's best path over the window with
/// every context row in reach as a bubble. The haplotype a call is examined on (the fit
/// check, the bases that tell X from REF, the deciding quality, the anchor) is the one the
/// state's best path spells.
fn judge_graph(site: &Site, read: &ReadView, min_baseq: u8, ask_anchor: bool, kept: Option<std::rc::Rc<Scored>>) -> (Verdict, Option<std::rc::Rc<Scored>>) {
    let rule = fits_rule();
    // The aligner's own tags decide before any programme runs.
    if rule == FitsRule::XsPure && read.tags.fits_elsewhere() {
        let fits = FitsTrace { states: site.graphs.len() as u8, fired: true, ..FitsTrace::default() };
        let verdict = Verdict { call: Call::Depth, qual: 0, best: [None; 3], holds_anchor: false, placed: None, confirmed: false, spells: 0, spells_x: 0, clip: None, fits, fits_none: false, neither: NeitherTrace::default(), owngap: OwnGapTrace::default(), named: Named::default() };
        return (verdict, kept);
    }
    let gr = site.graph_read(read);
    let scored = kept.unwrap_or_else(|| std::rc::Rc::new(graph::with_workspaces(site.graphs.len(), |wss| score_states(site, &gr, wss))));
    let (best, halves) = (scored.best, &scored.halves);
    let top = best.iter().flatten().map(|b| b.0).max().unwrap_or(i32::MIN);
    let (fired, neighbourhood) = fits_nothing(rule, site, read, top);
    let fits = FitsTrace { full: halves.iter().filter(|h| h.is_none()).count() as u8, states: halves.len() as u8, fired, neighbourhood };
    let verdict = if fired {
        trace!("haplotype judge: the read fits no state's graph (best {top}, {rule:?}) → depth only");
        Verdict { call: Call::Depth, qual: 0, best: best.map(|b| b.map(|(s, _)| s)), holds_anchor: false, placed: None, confirmed: false, spells: 0, spells_x: 0, clip: None, fits, fits_none: false, neither: NeitherTrace::default(), owngap: OwnGapTrace::default(), named: Named::default() }
    } else {
        let scorer = Scorer::new(read);
        // the alignment a candidate's call is examined on: its traced path's
        let graphs = scored.graphs(site);
        let on_path = |k: usize, hap: &Hap| scored.steps[k].as_ref().map(|st| site.alignment_on_path_in(graphs, k, st, hap, &read.seq));
        let ex = Examined::kept_by_build(
            site,
            &scorer,
            |k| {
                if let Some((_, h)) = scored.haps.borrow().iter().find(|(j, _)| *j == k) {
                    return h.clone();
                }
                let h = std::rc::Rc::new(site.hap_on_path_in(graphs, k, &scored.rows[k], scored.copies[k]));
                scored.haps.borrow_mut().push((k, h.clone()));
                h
            },
            &scored.aligns,
            &on_path,
        );
        conclude(site, read, &ex, best, min_baseq, ask_anchor)
    };
    // what a held-back read says of the listed rows (RJ-34; a read that fits nothing says nothing)
    let named = if !fired && matches!(verdict.call, Call::Depth | Call::Other) { named_rows(site, &gr, &scored) } else { Named::default() };
    (Verdict { fits, fits_none: top < FITS_NOTHING, named, ..verdict }, Some(scored))
}

/// What a held-back read says of the listed rows ([`Named`]), from its best score per class.
/// A class ties ALT where its best is within [`DELTA`] of ALT's, and ALT's is less than
/// [`DELTA`] below the best of the others; the read ties ALT with a listed row where every
/// tying class holds it: as its own state, or as a neighbour on its winning path without which
/// ALT still scores within [`DELTA`] of the read's best and the class falls [`DELTA`] or more
/// behind ALT (a neighbour the class merely passes over is no partner). The scores without a
/// row are the first graphs' (the read held to no copy), compared with the read's scores
/// there; where the read was scored again on graphs laid by copy, the class must tie ALT on the
/// first graphs too.
fn named_rows(site: &Site, gr: &graph::GraphRead, scored: &Scored) -> Named {
    let best = scored.best;
    let graphs = scored.graphs(site);
    let score = |c: usize| best[c].map(|(s, _)| s);
    let mut named = Named::default();
    let Some(alt) = score(0) else {
        return named;
    };
    let ties = |s: [Option<i32>; 3], c: usize| -> bool {
        let rival = s[1].into_iter().chain(s[2]).max();
        s[0].zip(s[c]).zip(rival).is_some_and(|((a, v), r)| a >= r - (DELTA - 1) && (a - v).abs() < DELTA)
    };
    let scores = best.map(|x| x.map(|(s, _)| s));
    // the listed allele at X's site OTHER's winner is, beating ALT and REF by DELTA
    if let (Some(o), Some((_, k))) = (score(2), best[2]) {
        if o - alt.max(score(1).unwrap_or(i32::MIN)) >= DELTA {
            if let Some(j) = graphs[k].row.and_then(|r| site.listed_row(r)).and_then(|j| u16::try_from(j).ok()) {
                named.fits = j;
            }
        }
    }
    // the read's scores on the first graphs, and without each neighbour asked, laid once
    let mut base: Option<[Option<i32>; 3]> = None;
    let mut without: Vec<(usize, [Option<i32>; 3])> = Vec::new();
    let mut common: Option<Vec<usize>> = None;
    for c in [1, 2].into_iter().filter(|&c| ties(scores, c)) {
        let Some((_, k)) = best[c] else { continue };
        let mut holds: Vec<usize> = graphs[k].row.and_then(|r| site.listed_row(r)).into_iter().collect();
        for &t in &scored.rows[k] {
            let Some(j) = site.listed_row(t).filter(|_| site.is_context(t)) else { continue };
            let b = *base.get_or_insert_with(|| if scored.over.is_none() { scores } else { scores_on(site, gr, None) });
            if !ties(b, c) {
                continue;
            }
            let sc = match without.iter().find(|(r, _)| *r == t) {
                Some(&(_, sc)) => sc,
                None => {
                    let sc = scores_on(site, gr, Some(t));
                    without.push((t, sc));
                    sc
                }
            };
            let top = b.iter().flatten().copied().max().unwrap_or(i32::MIN);
            if sc[0].is_some_and(|a| a >= top - (DELTA - 1) && sc[c].is_none_or(|v| v <= a - DELTA)) {
                holds.push(j);
            }
        }
        common = Some(match common {
            None => holds,
            Some(before) => before.into_iter().filter(|j| holds.contains(j)).collect(),
        });
    }
    let mut tied: Vec<u16> = common.unwrap_or_default().into_iter().filter_map(|j| u16::try_from(j).ok()).filter(|&j| j != NO_ROW).collect();
    tied.sort_unstable();
    tied.dedup();
    for (slot, j) in named.tied.iter_mut().zip(tied) {
        *slot = j;
    }
    named
}

/// The read's best score per class on the first graphs ([`Site::first_graphs`]), or on them laid
/// again with context row `left_out` out of every state's graph ([`Site::graphs_without`]); the
/// read held to no copy.
fn scores_on(site: &Site, gr: &graph::GraphRead, left_out: Option<usize>) -> [Option<i32>; 3] {
    let laid = left_out.map(|t| site.graphs_without(t));
    let graphs: &[StateGraph] = laid.as_deref().map_or_else(|| site.first_graphs(), |g| &g[..]);
    let decided = graph::with_workspaces(graphs.len(), |wss| graph::decided_over(&ShortReads, gr, graphs, wss));
    let mut best: [Option<(i32, usize)>; 3] = [None; 3];
    for (k, (st, &(s, _))) in graphs.iter().zip(&decided).enumerate() {
        raise(&mut best, st.class as usize, s, k);
    }
    best.map(|b| b.map(|(s, _)| s))
}

/// Sets of neighbours a tied read is weighed beside, about at most, when asking whether another
/// allele beats REF beside one ([`ref_beside_neighbours`]); past them the read stays tied.
const NEIGHBOUR_SETS_MAX: usize = 400;

/// The read's programmes over the site's states ([`Scored`]), a workspace each (`wss`): beside
/// every neighbour in reach, or, where the read ties there and the neighbours are no argument
/// against REF, beside those REF needs ([`ref_beside_neighbours`]).
fn score_states(site: &Site, gr: &graph::GraphRead, wss: &mut [Workspace]) -> Scored {
    let all = score_beside(site, gr, None, wss);
    ref_beside_neighbours(site, gr, &all, wss).unwrap_or(all)
}

/// The scoring of a read that ties beside all its neighbours (`all`) and is REF nonetheless; None
/// where `all` stands. A neighbour does not hold back a read that REF fits (RJ-25): another allele
/// that ties REF only by taking a neighbour the read does not show is no rival.
///
/// Only a read REF fits as well as any allele does is asked. An allele wins by [`DELTA`], and a
/// neighbour is a change at every place it can sit, listed or found. Every set is
/// weighed over the read's reach beside every neighbour ([`Site::graphs_beside`]) and with no band
/// ([`graph::GraphRead::unbanded`]), so a path scores the same beside each set that holds the
/// neighbours it takes.
/// 1. Another allele that ties REF on a path taking no neighbour ties it whatever lies beside: the
///    tie stays.
/// 2. Beside no neighbour REF fits as well and wins: the read is REF.
/// 3. Else REF keeps the neighbours of its best path it cannot fit as well without. Where it does
///    not win beside them, the tie stays.
/// 4. The tie stays too where there is a set of neighbours beside which another allele, fitting
///    the read as well, beats REF.
///
/// Such a set lacks a neighbour REF needs: beside all of them REF fits as well as it does beside
/// every neighbour, and the other allele no better. So the search leaves out each neighbour REF
/// needs, then each it needs beside what is left, and so on, until no other allele fits as well (a
/// set none fits as well without is not asked with more left out) or one beats REF there. Where the
/// read was weighed beside [`NEIGHBOUR_SETS_MAX`] sets and more are asked for, the tie stays.
fn ref_beside_neighbours(site: &Site, gr: &graph::GraphRead, all: &Scored, wss: &mut [Workspace]) -> Option<Scored> {
    const REF: usize = Class::Ref as usize;
    const RIVALS: [usize; 2] = [Class::Alt as usize, Class::Other as usize];
    let score = |s: &Scored, c: usize| s.best[c].map_or(i32::MIN / 2, |(v, _)| v);
    let rival = |s: &Scored| RIVALS.map(|c| score(s, c)).into_iter().max().expect("two rivals");
    // how far REF is ahead of the best other allele
    let lead = |s: &Scored| score(s, REF) - rival(s);
    let top = score(all, REF);
    if site.contexts().is_empty() || !(0..DELTA).contains(&lead(all)) {
        return None;
    }
    // the neighbours the best path of state `k` takes, by one row of each
    let takes = |s: &Scored, k: usize| -> Vec<usize> {
        let mut on_path: Vec<usize> = s.rows[k].iter().copied().filter(|&c| site.is_context(c)).map(|c| site.neighbour(c)).collect();
        on_path.sort_unstable();
        on_path.dedup();
        on_path
    };
    if RIVALS.into_iter().filter_map(|c| all.best[c]).any(|(v, k)| v > top - DELTA && takes(all, k).is_empty()) {
        return None;
    }
    // no band: whether one stands depends on the rows in the graph, so beside fewer neighbours it
    // could hide a path that is seen beside more
    let unbanded = gr.unbanded();
    let by_copy = site.scores_by_copy();
    let keep = |neighbours: &[usize]| -> Vec<usize> { site.contexts().iter().copied().filter(|&c| neighbours.contains(&site.neighbour(c))).collect() };
    let beside = |neighbours: &[usize], wss: &mut [Workspace]| score_beside(site, &unbanded, Some(&keep(neighbours)), wss);
    // whether REF scores `least` or more beside `neighbours`, by its own states alone; where the
    // masks lie by copy the best-scoring state of all says which copy the read lies in, so there
    // every state is scored
    let ref_fits = |neighbours: &[usize], least: i32, wss: &mut [Workspace]| -> bool {
        if by_copy || !may_spare() {
            return score(&beside(neighbours, wss), REF) >= least;
        }
        let (graphs, _) = site.graphs_beside(&keep(neighbours), &[]);
        let mut of_ref = graphs.iter().zip(wss.iter_mut()).filter(|(st, _)| st.class as usize == REF);
        of_ref.any(|(st, ws)| graph::fits_in_full(&ShortReads, &unbanded, &st.graph, least, ws))
    };
    // the sets the read is weighed beside: beside no neighbour first
    let weighed = std::cell::Cell::new(0usize);
    let weigh = || {
        weighed.set(weighed.get() + 1);
        #[cfg(test)]
        SETS_WEIGHED.with(|c| c.set(c.get().max(weighed.get())));
    };
    weigh();
    // the best score of another allele whose best path takes neighbours of `held` alone: it scores
    // that at least beside them. Not where two rows of the path cannot lie together (past the cap
    // of sets at one place, where it may take a neighbour at both ends of its run): beside fewer
    // neighbours that path may be gone
    let tied_beside = |held: &[usize]| {
        let on_held = |&(v, k): &(i32, usize)| v > top - DELTA && takes(all, k).iter().all(|n| held.contains(n)) && site.lie_together(&all.rows[k]);
        RIVALS.into_iter().filter(|_| may_spare()).filter_map(|c| all.best[c]).filter(on_held).map(|(v, _)| v).max()
    };
    // the neighbours REF needs beside any others, read off all its best paths at once; an allele
    // that ties REF taking those alone ties it beside whatever REF keeps
    let on_ref = takes(all, all.best[REF]?.1);
    let (always, top_stands) = needed_beside_any(site, gr, all, &on_ref, wss);
    if tied_beside(&always).is_some() {
        return None;
    }
    // REF's score beside no neighbour: `.0` or more, less than `.1`; asked where these do not say
    let alone = std::cell::Cell::new((i32::MIN, i32::MAX));
    let ref_fits_alone = |least: i32, wss: &mut [Workspace]| -> bool {
        if !may_spare() {
            return ref_fits(&[], least, wss);
        }
        let (from, below) = alone.get();
        if least > from && least < below {
            alone.set(if ref_fits(&[], least, wss) { (least, below) } else { (from, least) });
        }
        least <= alone.get().0
    };
    // REF fits worse beside none where it needs one beside any; the other alleles are asked only
    // where REF fits as well there (where its best path takes no neighbour it does)
    if always.is_empty() && (on_ref.is_empty() || by_copy || !may_spare() || ref_fits_alone(top, wss)) {
        let none = beside(&[], wss);
        let fit = score(&none, REF);
        alone.set((fit, fit + 1));
        if fit >= top && lead(&none) >= DELTA {
            return Some(none);
        }
    }
    // the neighbours of REF's best path in `s` it cannot fit as well without; those `known` are
    // taken as needed (one too many asks for more sets, and changes no answer short of the stop)
    let needs = |s: &Scored, known: &[usize], wss: &mut [Workspace]| -> Vec<usize> {
        let mut needed = s.best[REF].map_or_else(Vec::new, |(_, k)| takes(s, k));
        for n in needed.clone().into_iter().filter(|n| !known.contains(n)) {
            let less: Vec<usize> = needed.iter().copied().filter(|&o| o != n).collect();
            let fits = if less.is_empty() {
                ref_fits_alone(score(s, REF), wss)
            } else {
                weigh();
                ref_fits(&less, score(s, REF), wss)
            };
            if fits {
                needed = less;
            }
        }
        needed
    };
    let needed = needs(all, &always, wss);
    // REF needs none, and beside none it does not win
    if needed.is_empty() {
        return None;
    }
    // another allele that ties REF taking neighbours REF needs ties it beside them: REF scores no
    // more there than 0, than `top` where that is its full score, than its own states say
    if let Some(v) = tied_beside(&needed).filter(|_| !by_copy) {
        if -v < DELTA || top_stands || !ref_fits(&needed, v + DELTA, wss) {
            return None;
        }
    }
    weigh();
    let own = beside(&needed, wss);
    if score(&own, REF) < top || lead(&own) < DELTA {
        return None;
    }
    let every: BTreeSet<usize> = site.contexts().iter().map(|&c| site.neighbour(c)).collect();
    // the sets left out, each with the neighbours REF needed where it was asked for; the smaller
    // first, so that one no other allele fits as well without spares the larger
    let mut asked: BTreeSet<Vec<usize>> = BTreeSet::new();
    let mut left_out: VecDeque<(Vec<usize>, Vec<usize>)> = VecDeque::new();
    let mut leave_out = |out: &[usize], needed: Vec<usize>, left_out: &mut VecDeque<(Vec<usize>, Vec<usize>)>| {
        for &n in &needed {
            let mut more = [out, &[n]].concat();
            more.sort_unstable();
            if asked.insert(more.clone()) {
                left_out.push_back((more, needed.clone()));
            }
        }
    };
    leave_out(&[], needed, &mut left_out);
    let mut settled: Vec<Vec<usize>> = Vec::new();
    while let Some((out, known)) = left_out.pop_front() {
        if settled.iter().any(|s| s.iter().all(|n| out.contains(n))) {
            continue;
        }
        if weighed.get() >= NEIGHBOUR_SETS_MAX {
            debug!("haplotype judge: a read REF fits is left tied, weighed beside {} sets of neighbours", weighed.get());
            return None;
        }
        let rest: Vec<usize> = every.iter().copied().filter(|n| !out.contains(n)).collect();
        weigh();
        let less = beside(&rest, wss);
        if rival(&less) <= top - DELTA {
            settled.push(out);
        } else if lead(&less) <= -DELTA {
            return None;
        } else {
            leave_out(&out, needs(&less, &known, wss), &mut left_out);
        }
    }
    Some(own)
}

/// Of the neighbours `on_ref` that REF's best path takes, those REF fits worse without, whatever
/// else lies beside it: they are on every best path of REF's among all the neighbours
/// ([`graph::on_every_best_path`]). One scoring in place of one for each neighbour a read shows.
/// And whether that scoring found REF's score among all the neighbours to be its full score (the
/// band that gave it hid no better path). None are named, and nothing is known, where the path
/// takes none and where the masks lie by copy (they move with the neighbours left out).
fn needed_beside_any(site: &Site, gr: &graph::GraphRead, all: &Scored, on_ref: &[usize], wss: &mut [Workspace]) -> (Vec<usize>, bool) {
    let Some((top, k)) = all.best[Class::Ref as usize] else { return (Vec::new(), false) };
    if on_ref.is_empty() || site.scores_by_copy() || !may_spare() {
        return (Vec::new(), false);
    }
    let bit = |r: usize| site.is_context(r).then(|| on_ref.iter().position(|&n| n == site.neighbour(r))).flatten().map(|b| b as u32);
    let Some(on_every) = graph::on_every_best_path(&ShortReads, gr, &all.graphs(site)[k].graph, top, bit, &mut wss[0]) else { return (Vec::new(), false) };
    (on_ref.iter().take(64).enumerate().filter(|&(b, _)| on_every >> b & 1 == 1).map(|(_, &n)| n).collect(), true)
}

#[cfg(test)]
thread_local! {
    /// Tests only: the most sets of neighbours a read was weighed beside
    /// ([`ref_beside_neighbours`]).
    pub(crate) static SETS_WEIGHED: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
    /// Tests only: [`ref_beside_neighbours`] spares no scoring ([`may_spare`]).
    pub(crate) static SPARED_OFF: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// Whether [`ref_beside_neighbours`] may leave out a scoring whose answer it knows; a test turns
/// this off to compare the two.
#[inline]
fn may_spare() -> bool {
    #[cfg(test)]
    let on = !SPARED_OFF.with(std::cell::Cell::get);
    #[cfg(not(test))]
    let on = true;
    on
}

/// The read's programmes over the site's states with the neighbours in reach as bubbles (`keep`:
/// these context rows alone; None: every one): each state's score and the band that decided it,
/// and the best path of each state a call can be examined on, traced back from the values its
/// scoring left there ([`Scored`]).
fn score_beside(site: &Site, gr: &graph::GraphRead, keep: Option<&[usize]>, wss: &mut [Workspace]) -> Scored {
    // Where the site lays the guard's masks by copy (a listed change moves a mask's offset on
    // every haplotype a read carrying it lies on), a read is scored first on the graphs with no
    // copy: the changes that move a mask's offset are plain alternatives, the masks at the
    // offsets without them, for every state. A change the read cannot place (its bases do not
    // span the change's place) is neither carried nor barred, so a read that spans none is
    // scored there and nowhere else. Where the best-scoring state's path spans some, every
    // state is scored again on graphs laid with copies for those changes only, held to the
    // copies of the changes the path carries and those it spans without carrying, which each
    // state's alignment may shift for as the change would; the others stay plain alternatives.
    let first = match keep {
        None => score_first(site, gr, wss),
        Some(keep) => {
            let (graphs, kept) = site.graphs_beside(keep, &[]);
            Scored { over: Some(graphs.clone()), over_kept: kept, ..score_once(&graphs, gr, wss) }
        }
    };
    match lying_copy(site, &first, keep) {
        Some((spanned, taken, free)) => {
            let (over, kept) = match keep {
                None => site.graphs_over(&spanned),
                Some(keep) => site.graphs_beside(keep, &spanned),
            };
            let mut second = score_once(&over, &gr.lying_in(taken.clone(), free.clone()), wss);
            second.over = Some(over);
            second.over_kept = kept;
            second.lies_in = Some((taken, free));
            second
        }
        None => first,
    }
}

/// The changes of the masks' zone the read spans, those of them it carries, and those it
/// spans without carrying, where the best-scoring state's path spans any ([`score_beside`]). `keep`: the context rows
/// the graphs hold, None for every one.
fn lying_copy(site: &Site, first: &Scored, keep: Option<&[usize]>) -> Option<(Vec<usize>, Vec<usize>, Vec<usize>)> {
    if !site.scores_by_copy() {
        return None;
    }
    // the best-scoring state, the one taking the fewest changes on a tie
    let top = first.best.iter().flatten().max_by_key(|&&(s, h)| (s, std::cmp::Reverse(site.taken_changes(&first.rows[h], first.reach[h]).len()), std::cmp::Reverse(h)))?;
    let mut spanned = site.spanned_changes(first.reach[top.1]);
    spanned.retain(|r| keep.is_none_or(|k| k.contains(r)));
    if spanned.is_empty() {
        return None;
    }
    let mut taken = site.taken_changes(&first.rows[top.1], first.reach[top.1]);
    taken.sort_unstable();
    let free: Vec<usize> = spanned.iter().copied().filter(|r| !taken.contains(r)).collect();
    Some((spanned, taken, free))
}

/// A read's first scoring, on the site's first graphs ([`score_beside`]). Where the site is a plain
/// SNV site ([`Site::v_strict`]) and trace logging and the fit measurement are off, V's exact scans
/// run first ([`graph::v_scan`]). Where they settle the read, the winner (REF or ALT) scores 0 and
/// the loser one mismatch, each on the winner's one path, and no state's programme runs: the two
/// keep that path as their programmes' tracebacks would ([`graph::v_derive`]); OTHER has no best,
/// so the other bases keep what a state no call is examined on keeps; every state is given the
/// narrow band. Two values that reach the verdict differ from the programmes', OTHER's best and the
/// bands, and only trace lines read them; no call reads the rest: the paths of unexamined states
/// and the budget's bytes. Elsewhere the programmes decide ([`score_once`]). V holds under
/// [`ShortReads`]' costs, the only model the first scoring uses; a scoring under another model
/// must not call V.
fn score_first(site: &Site, gr: &graph::GraphRead, wss: &mut [Workspace]) -> Scored {
    let graphs = site.first_graphs();
    // V's proof holds for a read held to no copy at a plain SNV site under the tie rule; trace
    // logging and the fit measurement read the two values V gives otherwise, and the cache trace
    // reads the work space's bytes, where V grows its own lanes and no state's tables
    let strict = gr.lies_in.is_none() && site.v_strict(graphs) && !fits_measure() && !log::log_enabled!(log::Level::Trace) && !super::cache_trace();
    #[cfg(test)]
    let strict = strict && !graph::V_OFF.with(std::cell::Cell::get);
    if strict {
        let gs = [&graphs[0].graph, &graphs[1].graph, &graphs[2].graph, &graphs[3].graph];
        let v = graph::v_scan(gs, [graphs[1].share.kin, graphs[2].share.kin, graphs[3].share.kin], gr);
        if v.settles() {
            #[cfg(test)]
            graph::V_SETTLED.with(|c| c.set(c.get() + 1));
            let (w, l) = (v.winner(), 1 - v.winner());
            let n = graphs.len();
            let mut best: [Option<(i32, usize)>; 3] = [None; 3];
            best[graphs[w].class as usize] = Some((0, w));
            best[graphs[l].class as usize] = Some((MISMATCH, l));
            let (mut rows, mut copies, mut reach, mut steps) = (vec![Vec::new(); n], vec![0u32; n], vec![(i64::MAX, i64::MIN); n], vec![None; n]);
            for (k, score) in [(w, 0), (l, MISMATCH)] {
                let (p, st) = graph::v_derive(gs[k], &v.path, score);
                (rows[k], copies[k], reach[k], steps[k]) = (p.rows, p.copy, p.reach, Some(st));
            }
            return Scored { best, halves: vec![Some(v.half); n], rows, copies, reach, over: None, over_kept: false, lies_in: None, haps: Default::default(), aligns: Default::default(), steps };
        }
    }
    score_once(graphs, gr, wss)
}

/// [`score_beside`]'s programmes over the graphs `graphs`, each state's best path on whichever
/// copy scores best, unless the read is held to some ([`graph::GraphRead::lies_in`]).
fn score_once(graphs: &[StateGraph], gr: &graph::GraphRead, wss: &mut [Workspace]) -> Scored {
    let mut best: [Option<(i32, usize)>; 3] = [None; 3];
    let decided = graph::decided_over(&ShortReads, gr, graphs, wss);
    let mut halves = Vec::with_capacity(graphs.len());
    for (k, (st, &(s, half))) in graphs.iter().zip(&decided).enumerate() {
        halves.push(half);
        raise(&mut best, st.class as usize, s, k);
    }
    // The states a call can be examined on: each class's best ([`conclude`] asks for no
    // other), and state 0, which it falls back to where the class it names has none.
    let examined = |k: usize| k == 0 || best.iter().flatten().any(|&(_, h)| h == k);
    let (mut rows, mut copies, mut reach, mut steps) = (Vec::with_capacity(graphs.len()), Vec::with_capacity(graphs.len()), Vec::with_capacity(graphs.len()), Vec::with_capacity(graphs.len()));
    for k in 0..graphs.len() {
        if !examined(k) {
            // no reader asks for the path of a state no call is examined on (its haplotype, the
            // copy a read lies in and the rows a read names are all asked of examined states):
            // it keeps the values of a read with no path ([`graph::GraphPath`])
            #[cfg(test)]
            if let Some(p) = untraced_for_tests(gr, &graphs[k].graph, halves[k], &wss[k]) {
                rows.push(p.rows);
                copies.push(p.copy);
                reach.push(p.reach);
                steps.push(None);
                continue;
            }
            rows.push(Vec::new());
            copies.push(0);
            reach.push((i64::MAX, i64::MIN));
            steps.push(None);
            continue;
        }
        // an examined state's path and steps from one walk back
        let (p, st) = graph::kept_path_steps(&ShortReads, gr, &graphs[k].graph, halves[k], &wss[k]);
        if best.iter().flatten().any(|&(s, h)| h == k && s != p.score) {
            trace!("haplotype judge: state {k}'s traced path scores {} against its score", p.score);
        }
        rows.push(p.rows);
        copies.push(p.copy);
        reach.push(p.reach);
        steps.push(st);
    }
    Scored { best, halves, rows, copies, reach, over: None, over_kept: false, lies_in: None, haps: Default::default(), aligns: Default::default(), steps }
}

#[cfg(test)]
thread_local! {
    /// Tests only: what a read's scoring keeps for a state no call is examined on
    /// ([`score_once`]): 0 no path (the build's), 1 its traced path (develop's), 2 a poisoned
    /// one (every row of its graph, copy `u32::MAX`, every coordinate); and the states
    /// poisoned.
    pub(crate) static UNTRACED: std::cell::Cell<(u8, usize)> = const { std::cell::Cell::new((0, 0)) };
}

/// Tests only: the path [`UNTRACED`] has a read's scoring keep for a state no call is examined
/// on; None for the build's (no path).
#[cfg(test)]
fn untraced_for_tests(gr: &graph::GraphRead, g: &graph::Graph, half: Option<i64>, ws: &Workspace) -> Option<graph::GraphPath> {
    match UNTRACED.with(std::cell::Cell::get).0 {
        1 => Some(graph::kept_path(&ShortReads, gr, g, half, ws)),
        2 => {
            UNTRACED.with(|u| u.set((2, u.get().1 + 1)));
            let mut rows: Vec<usize> = g.segments.iter().filter_map(|s| s.row).collect();
            rows.sort_unstable();
            rows.dedup();
            Some(graph::GraphPath { score: i32::MIN, rows, copy: u32::MAX, reach: (i64::MIN, i64::MAX) })
        }
        _ => None,
    }
}

/// Tests only: for a read scored a second time (it spans a listed change), whether the graphs
/// of that scoring are the site's kept ones, and the bytes its programmes hold
/// ([`Scored::heap_bytes`]); None where the first scoring decided.
#[cfg(test)]
pub(crate) fn second_scoring(site: &Site, read: &ReadView) -> Option<(bool, usize)> {
    let gr = site.graph_read(read);
    let scored = graph::with_workspaces(site.graphs.len(), |wss| score_states(site, &gr, wss));
    scored.over.as_ref().map(|_| (scored.over_kept, scored.heap_bytes()))
}

/// Tests only: per state of a graph site, the state's score, the read's alignment to the
/// haplotype its best path spells as the call examines it, and the linear aligner's alignment
/// to that haplotype (each with where its columns start); `free`: the linear aligner's band
/// with its repeat forced (Some(0): the floor before the repeat-aware one).
#[cfg(test)]
pub(crate) fn examined_alignments(site: &Site, read: &ReadView, free: Option<i64>) -> Vec<(i32, Laid, Laid)> {
    let gr = site.graph_read(read);
    let scored = graph::with_workspaces(site.graphs.len(), |wss| score_states(site, &gr, wss));
    // every state's score, path and steps (a call keeps the paths and steps of those it can
    // examine only)
    let graphs = scored.graphs(site);
    let (decided, paths): (Vec<i32>, Vec<(graph::GraphPath, Option<graph::PathSteps>)>) = {
        let refs: Vec<&graph::Graph> = graphs.iter().map(|st| &st.graph).collect();
        let shares: Vec<graph::Share> = graphs.iter().map(|st| st.share).collect();
        let gr = match &scored.lies_in {
            Some((taken, free)) => gr.lying_in(taken.clone(), free.clone()),
            None => site.graph_read(read),
        };
        graph::with_workspaces(graphs.len(), |wss| {
            let d = graph::decided_states(&ShortReads, &gr, &refs, &shares, wss);
            let st = (0..graphs.len()).map(|k| graph::kept_path_steps(&ShortReads, &gr, &graphs[k].graph, d[k].1, &wss[k])).collect();
            (d.into_iter().map(|x| x.0).collect(), st)
        })
    };
    let scorer = Scorer::new(read);
    let on_path = |k: usize, hap: &Hap| paths[k].1.as_ref().map(|st| site.alignment_on_path_in(graphs, k, st, hap, &read.seq));
    let aligns = Default::default();
    let ex = Examined::new(site, &scorer, |k| std::rc::Rc::new(site.hap_on_path_in(graphs, k, &paths[k].0.rows, paths[k].0.copy)), &aligns, &on_path);
    (0..site.graphs.len())
        .map(|k| {
            let hap = ex.hap(k);
            let lin = free.map_or_else(|| scorer.align(site, &hap), |f| scorer.align_with_free(site, &hap, f));
            (decided[k], (*ex.align(k)).clone(), lin)
        })
        .collect()
}

/// The candidates a read's call is examined on, each built where first asked for and kept
/// for the call: its haplotype (from `build`: under the graph scorer the haplotype the
/// state's best path spells, from a traced programme) and the read's alignment to it. The
/// margin's checks and the call ask for one candidate's more than once (the fit check and
/// the winning haplotype are mostly one); both are fixed by the candidate, so each is
/// computed once.
pub(crate) struct Examined<'h, 'a, F: Fn(usize) -> std::rc::Rc<Hap>> {
    site: &'h Site,
    scorer: &'a Scorer<'a>,
    build: F,
    /// The haplotypes built so far, where `build` keeps none itself.
    haps: Option<Built>,
    /// The read's alignments to the candidates: the call's own, or those kept for the reads
    /// alike in bases and placement ([`Scored`]), which the alignment is fixed by.
    aligns: &'a std::cell::RefCell<Vec<(usize, Aligned)>>,
    /// The alignment read off a candidate's traced path (the one its score came from); None
    /// only where the path keeps no steps ([`graph::kept_path_steps`]: a graph not laid out in
    /// order, which the builder never lays out, or an empty read), which the linear aligner
    /// (`scorer`) then answers.
    on_path: &'a OnPath<'a>,
}

/// The haplotypes [`Examined`] has built, by candidate.
type Built = std::cell::RefCell<Vec<(usize, std::rc::Rc<Hap>)>>;

/// A candidate's alignment read off its graph path ([`Examined`]).
type OnPath<'a> = dyn Fn(usize, &Hap) -> Option<Laid> + 'a;

/// A read's alignment to a candidate's haplotype, and where the haplotype's trim starts.
type Laid = (Alignment, usize);
/// A [`Laid`] alignment, kept for the reads alike ([`Scored`]).
type Aligned = std::rc::Rc<Laid>;

impl<'h, 'a, F: Fn(usize) -> std::rc::Rc<Hap>> Examined<'h, 'a, F> {
    #[cfg(test)]
    pub(crate) fn new(site: &'h Site, scorer: &'a Scorer<'a>, build: F, aligns: &'a std::cell::RefCell<Vec<(usize, Aligned)>>, on_path: &'a OnPath<'a>) -> Self {
        Examined { site, scorer, build, haps: Some(Default::default()), aligns, on_path }
    }

    /// [`Examined::new`] for a `build` that keeps each haplotype it builds and gives it again
    /// (the graph path keeps them on the read's [`Scored`]): no second list of them is kept.
    pub(crate) fn kept_by_build(site: &'h Site, scorer: &'a Scorer<'a>, build: F, aligns: &'a std::cell::RefCell<Vec<(usize, Aligned)>>, on_path: &'a OnPath<'a>) -> Self {
        Examined { site, scorer, build, haps: None, aligns, on_path }
    }

    /// Candidate `k`'s haplotype.
    fn hap(&self, k: usize) -> std::rc::Rc<Hap> {
        let Some(haps) = &self.haps else {
            return (self.build)(k);
        };
        if let Some((_, h)) = haps.borrow().iter().find(|(j, _)| *j == k) {
            return h.clone();
        }
        let h = (self.build)(k);
        haps.borrow_mut().push((k, h.clone()));
        h
    }

    /// The read's alignment to candidate `k`'s haplotype, and where its trim starts.
    fn align(&self, k: usize) -> Aligned {
        if let Some((_, a)) = self.aligns.borrow().iter().find(|(j, _)| *j == k) {
            return a.clone();
        }
        let hap = self.hap(k);
        let a = std::rc::Rc::new((self.on_path)(k, &hap).unwrap_or_else(|| self.scorer.align(self.site, &hap)));
        self.aligns.borrow_mut().push((k, a.clone()));
        a
    }
}

/// A read's call from its best score per class (`best`: score and candidate), its
/// candidates examined through `ex` (built where needed): the margin decides; the fit
/// check, X's telling bases, the anchor and the deciding quality are read off the
/// alignments to the winning and best losing haplotypes.
fn conclude<'h, F: Fn(usize) -> std::rc::Rc<Hap>>(
    site: &'h Site,
    read: &ReadView,
    ex: &Examined<'h, '_, F>,
    best: [Option<(i32, usize)>; 3],
    min_baseq: u8,
    ask_anchor: bool,
) -> Verdict {
    if site.own_gap == OwnGapRule::Tie {
        return conclude_margin(site, read, ex, best, min_baseq, ask_anchor);
    }
    // Measurement only (`GBCMS_JUDGE_OWNGAP=all` or `others`): a state the read reaches only
    // through an indel of its own at that state's change is not the read's, whatever it ties
    // with or beats: each state within the margin of the best (the best first, then any the
    // margin could weigh against it; under `others` another allele's only) is dropped where
    // its alignment writes such an indel, and the margin decides among the rest.
    // The fit check (RJ-7: the best haplotype's alignment leaving an indel of the read's own
    // at X's site is another allele) stands first, on every state: a read it sends to
    // another allele carries no state there, whichever the margin would weigh after.
    if other_option().fit {
        let overall = best.iter().flatten().copied().max_by(|a, b| a.0.cmp(&b.0).then(b.1.cmp(&a.1)));
        if let Some((_, h)) = overall.filter(|&(s, _)| s < 0) {
            let (candidate, al) = (ex.hap(h), ex.align(h));
            if site.gap_at_site(&candidate, &read.seq, &al.0, al.1) {
                return conclude_margin(site, read, ex, best, min_baseq, ask_anchor);
            }
        }
    }
    let score = |c: usize, dropped: &[bool; 3]| best[c].filter(|_| !dropped[c]).map(|(s, _)| s);
    let mut og = OwnGapTrace { before: Some(decide(best.map(|b| b.map(|(s, _)| s)))), ..OwnGapTrace::default() };
    let top0 = best.iter().flatten().map(|b| b.0).max();
    og.tie = top0.is_some_and(|t| best.iter().flatten().filter(|b| t - b.0 < DELTA).count() > 1);
    let mut checked = [false; 3];
    while let Some(top) = (0..3).filter_map(|c| score(c, &og.dropped)).max() {
        let mut changed = false;
        for c in 0..3 {
            let Some((s, h)) = best[c].filter(|_| !og.dropped[c] && !checked[c]) else { continue };
            // under `others`, REF and X stay for the margin to weigh against each other
            if top - s >= DELTA || (site.own_gap == OwnGapRule::Others && c != Class::Other as usize) {
                continue;
            }
            checked[c] = true;
            let (state, al) = (ex.hap(h), ex.align(h));
            if site.own_gap_at(&state, &read.seq, &al.0, al.1) {
                og.dropped[c] = true;
                changed = true;
            }
        }
        if !changed {
            break;
        }
    }
    if !og.dropped.iter().any(|&d| d) {
        return conclude_margin(site, read, ex, best, min_baseq, ask_anchor);
    }
    let mut kept = best;
    for (k, &d) in kept.iter_mut().zip(&og.dropped) {
        if d {
            *k = None;
        }
    }
    if kept.iter().all(Option::is_none) {
        trace!("haplotype judge: every state is reached only through an indel of the read's own → another allele");
        let scores = best.map(|b| b.map(|(s, _)| s));
        return Verdict { call: Call::Other, qual: 0, best: scores, holds_anchor: false, placed: None, confirmed: false, spells: 0, spells_x: 0, clip: None, fits: FitsTrace::default(), fits_none: false, neither: NeitherTrace::default(), owngap: og, named: Named::default() };
    }
    trace!("haplotype judge: states reached only through an indel of the read's own dropped ({:?})", og.dropped);
    Verdict { owngap: og, ..conclude_margin(site, read, ex, kept, min_baseq, ask_anchor) }
}

/// Where a long insertion's RJ-23 windows are missed on candidate `k`: the columns of its
/// haplotype the read's alignment covers, None where it holds the equal window from the anchor
/// (or the candidate has none).
#[inline(never)]
fn window_missed<'h, F: Fn(usize) -> std::rc::Rc<Hap>>(site: &'h Site, ex: &Examined<'h, '_, F>, k: usize) -> Option<Option<(usize, usize)>> {
    let (hap_k, k_al) = (ex.hap(k), ex.align(k));
    let (a, b) = site.equal_window(&hap_k)?;
    let (wa, off) = (&k_al.0, k_al.1);
    if wa.covers().is_some_and(|(s, e)| ((s + off) as i64) <= a && b <= (e + off) as i64) {
        return None;
    }
    Some(wa.covers().map(|(s, e)| (s + off, e + off)))
}

/// The masked bases (WILD) the read's alignment `wa` leaves over at each end of the read: before its
/// first placed base, and after its last. Below `--min-baseq` they are no evidence for a placement, so
/// the alignment does not place them, but the rules read the read on over them.
fn wild_overhang(read: &ReadView, wa: &Alignment) -> (usize, usize) {
    let n = wa.placed.len().min(read.seq.len());
    let first = wa.placed.iter().position(|p| matches!(p, Placed::At(_))).unwrap_or(n);
    let last = wa.placed.iter().rposition(|p| matches!(p, Placed::At(_))).unwrap_or(0);
    let before = (0..first).rev().take_while(|&i| read.seq[i] == WILD).count();
    let after = (last + 1..n).take_while(|&i| read.seq[i] == WILD).count();
    (before, after)
}

/// Where the rules' window is missed on candidate `k`: the columns of its haplotype the read's
/// alignment covers, None where it covers the whole window. As the rules hold a window over the read's
/// span, a masked base the alignment left over at an end of the read (below `--min-baseq`, so no
/// evidence for a placement) still holds its column.
#[inline(never)]
fn rule_window_missed<'h, F: Fn(usize) -> std::rc::Rc<Hap>>(site: &'h Site, read: &ReadView, ex: &Examined<'h, '_, F>, k: usize) -> Option<Option<(usize, usize)>> {
    let (hap_k, k_al) = (ex.hap(k), ex.align(k));
    let (a, b) = site.rule_columns(&hap_k, read.start())?;
    let (wa, off) = (&k_al.0, k_al.1);
    let covers = wa.covers().map(|(s, e)| {
        let (before, after) = wild_overhang(read, wa);
        (s.saturating_sub(before), e + after)
    });
    if covers.is_some_and(|(s, e)| ((s + off) as i64) <= a && b <= (e + off) as i64) {
        return None;
    }
    Some(covers.map(|(s, e)| (s + off, e + off)))
}

/// Whether a call on candidate `w` (the allele `side`: 0 REF, 1 the ALT) is left depth only by the
/// first base past a run the rules' window grew through, on `w`'s haplotype (RJ-36): the read reads
/// it masked (below `--min-baseq`), a masked base its alignment left over at the read's end
/// included; a base it does not reach is no base it read masked. Or, where the guard masks the first
/// base past the
/// event's run, the read shows the base that would run the run on there (a masked base takes any
/// base, so that base alone does not tell that read from the call): not so where the read reads,
/// confidently, the base past it at which the call with the run one unit longer first differs from
/// the call with the guard's change there (as the rules find it, on the alleles' own bases), and
/// shows the call's own base there: it is judged as before.
#[inline(never)]
fn rule_telling_masked<'h, F: Fn(usize) -> std::rc::Rc<Hap>>(site: &'h Site, read: &ReadView, ex: &Examined<'h, '_, F>, w: usize, side: usize) -> bool {
    let hap = ex.hap(w);
    let telling = site.rule_telling(&hap);
    let run_next = site.rule_run_next(&hap);
    if telling.is_empty() && run_next.is_empty() {
        return false;
    }
    let al = ex.align(w);
    let (wa, off) = (&al.0, al.1);
    let (before, after) = wild_overhang(read, wa);
    // As the rules read it: the read's base at a column; where the read has none there (a deletion
    // in it), the base it shows in its place, the next one it aligns; a masked base the alignment
    // left over at an end of the read holds its column (WILD); None at a column it does not reach.
    let base_at = |col: i64| -> Option<u8> {
        let (s, e) = wa.covers()?;
        let (s, e) = ((s + off) as i64, (e + off) as i64);
        if col < s {
            return (col >= s - before as i64).then_some(WILD);
        }
        if col > e {
            return (col <= e + after as i64).then_some(WILD);
        }
        wa.placed.iter().position(|p| matches!(*p, Placed::At(c) if (c + off) as i64 >= col)).map(|i| read.seq[i])
    };
    // a base the read shows confidently (not masked) at a column
    let confident_at = |col: i64| base_at(col).map(|b| b.to_ascii_uppercase()).filter(|b| b"ACGT".contains(b));
    // a base past a run the read does not reach: where the called haplotype's run ending (starting) at
    // it starts (ends) inside the columns the rules' window holds, the read ends inside the run (RJ-36)
    let reach_end = wa.covers().map(|(_, e)| (e + off) as i64 + after as i64);
    let held = site.rule_columns(&hap, read.start());
    // the haplotype's own bases, its masks undone: a mask weighs on the reads, not on the run
    let own = std::cell::OnceCell::new();
    let short_in_run = |col: i64| {
        let (Some(r1), Some((a, b))) = (reach_end, held) else {
            return false;
        };
        let right = col > r1;
        usize::try_from(col)
            .ok()
            .and_then(|c| run_reaching(own.get_or_init(|| site.own_bases(&hap)), c, right))
            .is_some_and(|f| if right { f as i64 <= b } else { f as i64 >= a })
    };
    telling.iter().any(|&col| match base_at(col) {
        Some(b) => b == WILD,
        None => short_in_run(col),
    })
        || run_next.iter().any(|n| {
            let Some(shown) = confident_at(n.col) else {
                return false;
            };
            n.next.iter().filter(|x| x.base == shown).any(|x| {
                // the base past it where the call with the run one unit longer and the call with the
                // guard's change there first differ: a read showing the call's own base there is the
                // second, and is judged as it was
                !x.tells[side].is_some_and(|(t, own)| confident_at(if n.right { n.col + t as i64 } else { n.col - t as i64 }) == Some(own))
            })
        })
}

/// The haplotypes a long insertion's call on `w` needs the equal window held on (RJ-23): `w`
/// itself, and the best haplotype of every other class that scores within [`DELTA`] of it, the
/// alleles the read ties. A call that beats every other class by the margin holds its own
/// window alone; a read that ties the ALT with another allele (REF beaten), REF with another
/// allele (the ALT beaten), or whatever the fit check or the mixed-changes check named, holds
/// the windows of the alleles it ties as well: it fits each as well as the one it counts for.
fn windows_to_hold(best: [Option<(i32, usize)>; 3], w: usize) -> Vec<usize> {
    let mut needs = vec![w];
    if let Some((s_w, _)) = best.iter().flatten().copied().find(|&(_, h)| h == w) {
        for (s, h) in best.iter().flatten().copied() {
            if !needs.contains(&h) && (i64::from(s) - i64::from(s_w)).abs() < i64::from(DELTA) {
                needs.push(h);
            }
        }
    }
    needs
}

/// [`conclude`] by the margin alone.
fn conclude_margin<'h, F: Fn(usize) -> std::rc::Rc<Hap>>(
    site: &'h Site,
    read: &ReadView,
    ex: &Examined<'h, '_, F>,
    best: [Option<(i32, usize)>; 3],
    min_baseq: u8,
    ask_anchor: bool,
) -> Verdict {
    let scores = best.map(|b| b.map(|(s, _)| s));
    let mut call = decide(scores);
    // A tie of REF with another allele, X beaten, is evidence of that allele only where
    // the read reaches the bases that tell it from REF: short of them (an allele inside a
    // long deletion's bases, past where a read over X's anchor ends) the read shows REF
    // where REF and X differ, and nothing of the other allele.
    let mut ref_by_reach = false;
    // Nor where the read writes an indel of its own across that allele's change (an
    // unlisted deletion beside a listed one, each fitting it badly): it does not carry it,
    // and reads REF where REF and X differ.
    if call == Call::Other && tied_with(scores) == Some(Class::Ref as usize) {
        if let Some((_, k)) = best[Class::Other as usize] {
            let other = ex.hap(k);
            if !site.reaches_state(read, &other) {
                trace!("haplotype judge: REF ties another allele the read never reaches → REF");
                call = Call::Ref;
                ref_by_reach = true;
            } else {
                let al = ex.align(k);
                if site.gap_at_state(&other, &read.seq, &al.0, al.1) {
                    trace!("haplotype judge: REF ties another allele the read writes its own indel across → REF");
                    call = Call::Ref;
                    ref_by_reach = true;
                }
            }
        }
    }
    // The haplotype the read fits best of all, where its alignment there leaves an indel
    // unexplained inside X's site: the read carries another allele there, never REF or X.
    let overall = best.iter().flatten().copied().max_by(|a, b| a.0.cmp(&b.0).then(b.1.cmp(&a.1)));
    let mut fit_other: Option<usize> = None;
    if other_option().fit {
        if let Some((s, h)) = overall.filter(|&(s, _)| s < 0) {
            let (candidate, al) = (ex.hap(h), ex.align(h));
            if site.gap_at_site(&candidate, &read.seq, &al.0, al.1) {
                trace!("haplotype judge: the best haplotype ({s}) leaves an indel at X's site unexplained → another allele");
                call = Call::Other;
                fit_other = Some(h);
            }
        }
    }
    // A substitution X's read whose confident bases at X's telling bases carry some of X's
    // changes and REF's bases at others carries another allele (RJ-28: at an MNV's row a
    // read carrying only some of its components), wherever the margin leaves it: REF by a
    // base (one change of three), X by a base (two of three) or a tie of the two (one of
    // two). A base below `--min-baseq` there weighs nothing either way.
    let mut mixed_on: Option<usize> = None;
    if call == Call::Depth && site.changed_bases() >= 2 {
        if let (Some((a, _)), Some((r, h))) = (best[Class::Alt as usize], best[Class::Ref as usize]) {
            if (a - r).abs() < DELTA {
                let (candidate, al) = (ex.hap(h), ex.align(h));
                if read_at_x(site, read, &candidate, &al.0, al.1).mixed() {
                    trace!("haplotype judge: REF and X tie on a read carrying some of X's changes → another allele");
                    call = Call::Other;
                    mixed_on = Some(h);
                }
            }
        }
    }
    let won = match call {
        Call::Alt => Some(Class::Alt),
        Call::Ref => Some(Class::Ref),
        Call::Other => Some(Class::Other),
        Call::Depth => None,
    };
    let Some(won) = won else {
        return Verdict { call, qual: 0, best: scores, holds_anchor: false, placed: None, confirmed: false, spells: 0, spells_x: 0, clip: None, fits: FitsTrace::default(), fits_none: false, neither: NeitherTrace::default(), owngap: OwnGapTrace::default(), named: Named::default() };
    };
    let w = fit_other.or(mixed_on).unwrap_or_else(|| best[won as usize].map_or(0, |(_, h)| h));
    // RJ-23's equal windows at a long insertion: a call holds, on the called haplotype, the
    // anchor and as many bases on as REF's window (the run and the base past it, read on where
    // masks hide that base). An ALT read holds the insert's first bases, not the whole insert;
    // a read inside the insert, or holding only its far junction, holds no window, as a REF
    // read starting inside the run holds none: depth only, whichever allele it fits, another
    // allele's too (one tying X inside the insert is no partial evidence), so no allele gains
    // read starts another cannot have.
    if site.long_insertion() {
        // The haplotypes whose windows the call needs held: the called one, and every other
        // class's best within the margin of it (the alleles the read ties): the read fits them
        // as well, so it counts for none of them where it holds no window of theirs (a read
        // inside the insert holds the other allele's window, which is REF's run, and tied X).
        // A REF call the reach rule made (the tied allele is one the read never reaches, or one it
        // writes its own indel across) holds REF's window alone, as before: the read shows REF
        // where REF and X differ and nothing of the other allele, whose window it need not hold.
        let needs = if ref_by_reach && call == Call::Ref { vec![w] } else { windows_to_hold(best, w) };
        for k in needs {
            if let Some(covers) = window_missed(site, ex, k) {
                trace!("haplotype judge: a {call:?} call at a long insertion holding no equal window from its anchor on state {k} (the read covers {covers:?}) → depth only");
                return Verdict { call: Call::Depth, qual: 0, best: scores, holds_anchor: false, placed: None, confirmed: false, spells: 0, spells_x: 0, clip: None, fits: FitsTrace::default(), fits_none: false, neither: NeitherTrace::default(), owngap: OwnGapTrace::default(), named: Named::default() };
            }
        }
    }
    // The rules' window at every other site with one (RJ-36): a REF or ALT call holds it on the
    // called haplotype and on every other class's best within the margin, as above, and reads the
    // base past each run the window grew through confidently, else depth only. At a complex site (a
    // delins), another allele's call holds it too: a read short of it is no partial evidence (as the
    // rules count it).
    let held_by = matches!(call, Call::Alt | Call::Ref) || (call == Call::Other && site.rule_window_complex());
    if !site.long_insertion() && site.has_rule_window() && held_by {
        let needs = if ref_by_reach && call == Call::Ref { vec![w] } else { windows_to_hold(best, w) };
        for k in needs {
            if let Some(covers) = rule_window_missed(site, read, ex, k) {
                trace!("haplotype judge: a {call:?} call holding no rules window on state {k} (the read covers {covers:?}) → depth only");
                return Verdict { call: Call::Depth, qual: 0, best: scores, holds_anchor: false, placed: None, confirmed: false, spells: 0, spells_x: 0, clip: None, fits: FitsTrace::default(), fits_none: false, neither: NeitherTrace::default(), owngap: OwnGapTrace::default(), named: Named::default() };
            }
        }
        if matches!(call, Call::Alt | Call::Ref) && rule_telling_masked(site, read, ex, w, usize::from(call == Call::Alt)) {
            trace!("haplotype judge: the base past a grown run is masked on a {call:?} call → depth only");
            return Verdict { call: Call::Depth, qual: 0, best: scores, holds_anchor: false, placed: None, confirmed: false, spells: 0, spells_x: 0, clip: None, fits: FitsTrace::default(), fits_none: false, neither: NeitherTrace::default(), owngap: OwnGapTrace::default(), named: Named::default() };
        }
    }
    if call == Call::Other && !ask_anchor {
        return Verdict { call, qual: 0, best: scores, holds_anchor: false, placed: None, confirmed: false, spells: 0, spells_x: 0, clip: None, fits: FitsTrace::default(), fits_none: false, neither: NeitherTrace::default(), owngap: OwnGapTrace::default(), named: Named::default() };
    }
    let (hap_w, w_al) = (ex.hap(w), ex.align(w));
    let hap_w: &Hap = &hap_w;
    let (wa, off) = (&w_al.0, w_al.1);
    // Measurement only (GBCMS_JUDGE_NEITHER): a covered telling base read confidently as
    // neither allele makes a REF or ALT call another allele, at every size (`other`), below a
    // size (`other:N`), or where other reads of the row read it too (`recur:K`).
    let mut nt = NeitherTrace::default();
    if matches!(call, Call::Alt | Call::Ref) && (site.neither != NeitherRule::Margin || neither_trace()) {
        if let Some(t) = neither_bases(site, read, hap_w, wa, off) {
            nt = NeitherTrace { on: neither_trace(), call: if call == Call::Alt { 1 } else { 0 }, ..t };
            nt.moved = nt.n > 0
                && match site.neither {
                    NeitherRule::Margin => false,
                    NeitherRule::Other => true,
                    NeitherRule::Below(n) => site.x_size() < n,
                    NeitherRule::Recur(k) => nt.max_recur >= k,
                    NeitherRule::Window => nt.window > 0,
                };
        }
    }
    if nt.moved {
        trace!("haplotype judge: a {call:?} call on a read with a telling base read as neither allele → another allele");
        call = Call::Other;
        if !ask_anchor {
            return Verdict { call, qual: 0, best: scores, holds_anchor: false, placed: None, confirmed: false, spells: 0, spells_x: 0, clip: None, fits: FitsTrace::default(), fits_none: false, neither: nt, owngap: OwnGapTrace::default(), named: Named::default() };
        }
    }
    if matches!(call, Call::Alt | Call::Ref) && site.changed_bases() >= 2 && read_at_x(site, read, hap_w, wa, off).mixed() {
        trace!("haplotype judge: a {call:?} call on a read carrying some of X's changes → another allele");
        call = Call::Other;
        if !ask_anchor {
            return Verdict { call, qual: 0, best: scores, holds_anchor: false, placed: None, confirmed: false, spells: 0, spells_x: 0, clip: None, fits: FitsTrace::default(), fits_none: false, neither: NeitherTrace::default(), owngap: OwnGapTrace::default(), named: Named::default() };
        }
    }
    // Measurement only (GBCMS_JUDGE_REFBASE=partial): at a delins, a REF or ALT call on a
    // read showing the other allele's base at one of the called allele's telling bases is
    // another allele (RJ-25: an allele lacking part of the event), as at an MNP (RJ-28).
    if site.ref_base == RefBaseRule::Partial
        && matches!(call, Call::Alt | Call::Ref)
        && !site.is_substitution()
        && other_allele_base(site, read, hap_w, wa, off)
    {
        trace!("haplotype judge: a {call:?} call on a read showing the other allele's base at a telling base → another allele");
        call = Call::Other;
        if !ask_anchor {
            return Verdict { call, qual: 0, best: scores, holds_anchor: false, placed: None, confirmed: false, spells: 0, spells_x: 0, clip: None, fits: FitsTrace::default(), fits_none: false, neither: nt, owngap: OwnGapTrace::default(), named: Named::default() };
        }
    }
    let column = |p: &Placed| if let Placed::At(c) = *p { Some((c + off) as i64) } else { None };
    let holds_anchor = wa.covers().is_some_and(|(a, b)| {
        let anchor = site.anchor_in(hap_w);
        ((a + off) as i64) <= anchor && anchor <= (b + off) as i64
    });
    let at = |p: &Placed| matches!(p, Placed::At(_));
    let placed = wa.placed.iter().position(at).zip(wa.placed.iter().rposition(at)).map(|(a, b)| (a, b + 1));
    if call == Call::Other {
        return Verdict { call, qual: 0, best: scores, holds_anchor, placed, confirmed: false, spells: 0, spells_x: 0, clip: None, fits: FitsTrace::default(), fits_none: false, neither: nt, owngap: OwnGapTrace::default(), named: Named::default() };
    }
    // The bases that tell X from REF at its site, covered by the winning alignment: X's
    // own for an ALT call, none of them read confidently as another base; REF's for a REF
    // call on a substitution (the rules read an MNP's whole block); never on a delins (the
    // rules read equal-length windows there). A base below `--min-baseq` there weighs
    // nothing either way, as an MNP read with a differing base below it counts ALT under
    // the rules (RJ-25); the margin already rests the call on its confident bases.
    let need = site.is_substitution();
    let telling = if need { site.telling_in(hap_w) } else { Vec::new() };
    // Measurement only (GBCMS_JUDGE_REFBASE=partial): REF's base at each of them, where a
    // third base (neither REF's nor X's) is an error the margin forgives (RJ-26).
    let ref_at: Vec<(i64, u8)> = if site.ref_base == RefBaseRule::Partial && site.is_substitution() {
        site.telling_pairs(hap_w).into_iter().map(|(c, rb, _)| (c, rb)).collect()
    } else {
        Vec::new()
    };
    let mut confirmed = call == Call::Alt;
    let mut reads_all = true;
    let mut telling_at = Vec::with_capacity(telling.len());
    for (col, base) in telling {
        match wa.placed.iter().position(|p| column(p) == Some(col)) {
            None => reads_all = false,
            Some(i) if call == Call::Alt => {
                telling_at.push(i);
                let b = read.seq[i];
                confirmed &= b == base;
                let third = b != base && ref_at.iter().any(|&(c, rb)| c == col && rb != b);
                reads_all &= b == WILD || b == base || third;
            }
            Some(i) => telling_at.push(i),
        }
    }
    let clip = if ask_anchor && site.is_substitution() && reads_all { clip_bases(read, hap_w, wa, off, &telling_at) } else { None };
    if !reads_all {
        call = Call::Depth;
        return Verdict { call, qual: 0, best: scores, holds_anchor: false, placed: None, confirmed: false, spells: 0, spells_x: 0, clip: None, fits: FitsTrace::default(), fits_none: false, neither: nt, owngap: OwnGapTrace::default(), named: Named::default() };
    }
    // The best losing haplotype: the best of the other classes, the first on a tie (X's,
    // for a REF call the other allele tied: the bases that beat X decided it).
    let floor = min_baseq.max(1);
    let lost = (0..3)
        .filter(|&k| k != won as usize && !(ref_by_reach && k == Class::Other as usize))
        .filter_map(|k| best[k])
        .max_by(|a, b| a.0.cmp(&b.0).then(b.1.cmp(&a.1)))
        .map(|(_, h)| h);
    let qual = lost.map_or(floor, |l| {
        let la = ex.align(l);
        deciding_quality(read, wa, &la.0).map_or(floor, |q| q.max(floor))
    });
    let spells = if call == Call::Alt { site.spelled_holders(read, hap_w, wa, off) } else { 0 };
    let spells_x = if call == Call::Alt { site.spelled_x_spellings(read, hap_w, wa, off) } else { 0 };
    Verdict { call, qual, best: scores, holds_anchor, placed, confirmed, spells, spells_x, clip, fits: FitsTrace::default(), fits_none: false, neither: nt, owngap: OwnGapTrace::default(), named: Named::default() }
}

/// What a read's confident bases show at a substitution X's telling bases, on its
/// alignment `al` (columns offset by `off`) to `hap` (carrying X or holding REF's bases):
/// at a base X changes, X's base, REF's or a third; where the two alleles agree (a base
/// inside an MNV that it keeps), a base other than theirs is a third.
#[derive(Debug, Clone, Copy, Default)]
struct AtX {
    x: bool,
    reference: bool,
    third: bool,
}

impl AtX {
    /// Some of X's changes read and REF's bases at others: another allele.
    fn mixed(self) -> bool {
        self.x && self.reference
    }
}

fn read_at_x(site: &Site, read: &ReadView, hap: &Hap, al: &Alignment, off: usize) -> AtX {
    let mut out = AtX::default();
    for (col, rb, ab) in site.telling_pairs(hap) {
        let Some(i) = al.placed.iter().position(|p| matches!(*p, Placed::At(c) if (c + off) as i64 == col)) else {
            continue;
        };
        let b = read.seq[i];
        if b == WILD {
            continue;
        }
        if rb != ab && b == ab {
            out.x = true;
        } else if b == rb {
            out.reference |= rb != ab;
        } else {
            out.third = true;
        }
    }
    out
}

/// Measurement only (`GBCMS_JUDGE_REFBASE=partial`): whether `read`, on its alignment `al`
/// to `hap` (carrying a delins X or holding REF's bases there; columns offset by `off`),
/// reads confidently, at one of that allele's telling bases, the other allele's base at the
/// same telling index from either end: that allele's evidence, not an error. A base the
/// haplotype holds there (a context it applies) or the guard's background explains is
/// neither.
fn other_allele_base(site: &Site, read: &ReadView, hap: &Hap, al: &Alignment, off: usize) -> bool {
    site.telling_with_other(hap).into_iter().any(|(col, _, other)| {
        let Some(i) = al.placed.iter().position(|p| matches!(*p, Placed::At(c) if (c + off) as i64 == col)) else {
            return false;
        };
        let (got, held) = (read.seq[i], hap.base(col as usize));
        got != WILD
            && held != WILD
            && got != held
            && !read.own_position(i).is_some_and(|p| site.background_explains(p, got))
            && other.contains(&Some(got))
    })
}

/// Measurement only: what `read`'s alignment `al` to `hap` (a haplotype carrying X or holding
/// REF's bases there, its columns offset by `off`) reads at X's telling bases that is neither
/// allele's: on a substitution of two bases or more, a confident base neither REF's nor X's
/// at a base X changes, or other than theirs where they agree; on a delins, a confident base
/// other than the called allele's; never the haplotype's own base there nor one the guard's
/// background explains (a masked base takes any). None at any other row.
fn neither_bases(site: &Site, read: &ReadView, hap: &Hap, al: &Alignment, off: usize) -> Option<NeitherTrace> {
    let telling: Vec<(i64, Option<u8>, u8)> = if site.changed_bases() >= 2 {
        site.telling_pairs(hap).into_iter().map(|(col, rb, ab)| (col, Some(rb), ab)).collect()
    } else if !site.is_substitution() {
        site.telling_in(hap).into_iter().map(|(col, b)| (col, None, b)).collect()
    } else {
        return None;
    };
    if telling.is_empty() {
        return None;
    }
    let at = |col: i64| al.placed.iter().position(|p| matches!(*p, Placed::At(c) if (c + off) as i64 == col));
    let x_pos = site.x_pos();
    let mut t = NeitherTrace { size: site.x_size() as u16, telling: telling.len() as u16, ..NeitherTrace::default() };
    for (k, &(col, rb, b)) in telling.iter().enumerate() {
        let Some(i) = at(col) else { continue };
        let (got, held) = (read.seq[i], hap.base(col as usize));
        if got == WILD || held == WILD {
            continue;
        }
        t.conf += 1;
        let pos = read.own_position(i);
        // A base the read's haplotype holds there (a context it applies), or the guard's
        // background explains, is no third allele's.
        let neither = got != held
            && !pos.is_some_and(|p| site.background_explains(p, got))
            && match rb {
                Some(rb) if rb != b => got != rb && got != b,
                Some(rb) => got != rb,
                None => got != b,
            };
        if neither {
            // a base the alleles both read: one a substitution changes, or a length change's
            // telling base within the junction window of either end
            let jw = super::haplotypes::JUNCTION_WINDOW as usize;
            let alike = match rb {
                Some(rb) => rb != b,
                None => k < jw || k + jw >= telling.len(),
            };
            t.window = t.window.saturating_add(u8::from(alike));
            let recur = pos.map_or(0, |p| site.recurrence(p, got));
            t.max_recur = t.max_recur.max(recur);
            if (t.n as usize) < t.bases.len() {
                let off_x = pos.map_or(i32::MIN, |p| (p - x_pos) as i32);
                t.bases[t.n as usize] = (k as u16, got, read.quals[i], recur.min(u32::from(u16::MAX)) as u16, off_x);
            }
            t.n = t.n.saturating_add(1);
        }
    }
    let cols: Vec<i64> = telling.iter().map(|t| t.0).collect();
    for (i, p) in al.placed.iter().enumerate() {
        if let Placed::At(c) = *p {
            let col = (c + off) as i64;
            let (got, want) = (read.seq[i], hap.base(c + off));
            if !cols.contains(&col) && got != WILD && want != WILD {
                t.bg_conf += 1;
                if got != want {
                    t.bg_mm += 1;
                    t.bg_single += u32::from(read.own_position(i).is_some_and(|p| site.recurrence(p, got) == 0));
                }
            }
        }
    }
    Some(t)
}

/// What read base `i` costs in an alignment, and the haplotype bases skipped on each side
/// of it.
fn base_cost(a: &Alignment, i: usize) -> (i32, u32, u32) {
    let before = if i > 0 { a.skipped_after[i - 1] } else { 0 };
    (a.costs[i], before, a.skipped_after[i])
}

/// The lowest quality among the read's confident bases where the winning and the best
/// losing haplotype's alignments differ: the bases that decided the call. None when no
/// confident base differs.
fn deciding_quality(read: &ReadView, won: &Alignment, lost: &Alignment) -> Option<u8> {
    (0..read.seq.len()).filter(|&i| base_cost(won, i) != base_cost(lost, i) && read.seq[i] != WILD).map(|i| read.quals[i]).min()
}

/// The read as the judge reads it, or None: a record whose CIGAR splices (judged depth
/// only for now), or one with no readable base.
pub(crate) fn read_view(record: &Record, quals: &[u8], min_baseq: u8, rules: &ReadRules) -> Option<ReadView> {
    let cigar = cigar_of(record);
    // TODO(step 6 of the judge's build): judge a spliced read on the reference spliced
    // along its junctions (`carrier::splice_segments`), as the exact-carrier rule does;
    // until then it is depth only.
    if cigar.iter().any(|op| matches!(op, Cigar::RefSkip(_))) {
        return None;
    }
    let readable = readable_range(record, rules)?;
    let PlacementTags { best, elsewhere, nm } = placement_tags(record);
    let tags = AlnTags { mapq: record.mapq(), best, elsewhere, nm };
    // the bases decoded as `Seq::as_bytes` decodes them, into the thread's scratch
    BASES.with_borrow_mut(|bases| {
        let seq = record.seq();
        bases.clear();
        bases.extend((0..seq.len()).map(|i| seq[i]));
        ReadView::new(bases, quals, record.pos(), &cigar, readable, min_baseq).map(|v| v.named(record.qname()).tagged(tags))
    })
}

thread_local! {
    /// A record's bases as [`read_view`] decodes them: scratch, its length set to the read's
    /// for each record and kept for the next; no byte count reads it.
    static BASES: std::cell::RefCell<Vec<u8>> = const { std::cell::RefCell::new(Vec::new()) };
}

/// The haplotype judge's call for one read at `variant` (after the splice-skip triage),
/// as the engine counts it:
/// - ALT / REF: `is_alt` / `is_ref`, with `qual` the lowest quality among the bases
///   that decided it (at least `--min-baseq`), so mates resolve by the bases a call
///   rests on;
/// - OTHER: neither, partial evidence (`partial_match_count = 1`);
/// - depth only: neither, `uninformative`.
///
/// `has_n_base` where the read shows an N over the row's REF span, and an MNP's ALT call
/// `mnp_confirmed` where it read every base the alleles differ at, as the rules set them.
///
/// Admission keeps DP's meaning: a read the genome places off the row's anchor counts
/// only where its alignment to the haplotype it was called on holds the anchor there
/// (an insertion's carrier whose clip holds inserted bases alone does not, nor a read
/// starting inside a deletion's bases): `clip_admissible` where its soft clip is read
/// (the engine admits it in DNA), else `read_from_right`. No call is kept per record: each
/// call reads the record's own view, and a read alike to one judged at this row gets that
/// read's verdict through the judged map, whose key holds every input the judge reads. So a
/// second call on a record (the per-transcript counts and ASJD, when the judge reads RNA)
/// judges it again.
pub(crate) fn classify(record: &Record, variant: &Variant, quals: &[u8], min_baseq: u8, rules: &ReadRules) -> ClassifyResult {
    let depth = || ClassifyResult { uninformative: true, ..ClassifyResult::neither(PHASE) };
    if record.seq_len() == 0 || quals.len() < record.seq_len() {
        // A record stored without its bases shows nothing here.
        return ClassifyResult::no_coverage(PHASE);
    }
    let Some(haplotypes) = rules.haplotypes else {
        return depth();
    };
    let Some(site) = haplotypes.get(variant, rules) else {
        return depth();
    };
    let (start, end) = (record.pos(), ref_end(record));
    let overlaps_anchor = start <= variant.pos && end > variant.pos;
    // the view the site was built from for this record, else read now: one view per record per row
    let out = match haplotypes.view_of(record, quals, min_baseq, rules).or_else(|| read_view(record, quals, min_baseq, rules)) {
        None => depth(),
        Some(mut read) => {
            // The judge never reads a read's name: a read alike in all else (bases, qualities,
            // placement, the aligner's tags) to one this row judged gets that read's verdict.
            read.name.clear();
            // the per-read trace lines' arguments are built only where they are written
            let tracing = log::log_enabled!(log::Level::Trace);
            if tracing {
                // the long insertions past the read's band that send it to the full programme,
                // every read (a verdict kept for a read alike included), named as the fits line
                // names it
                let mate = if record.is_first_in_template() { 1 } else { 2 };
                site.trace_far(&String::from_utf8_lossy(record.qname()), mate, &site.graph_read(&read));
            }
            let view = (read, !overlaps_anchor, min_baseq);
            // the judge's time, for the per-read trace line alone
            let clock = tracing.then(std::time::Instant::now);
            let judged = haplotypes.judged(&view);
            let verdict = judged.unwrap_or_else(|| {
                // what a read alike in bases (masked) and placement left: its programmes
                let placed = view.0.placed_alone();
                let kept = haplotypes.scored(&placed);
                // what a kept programme holds before this read (which may build more of it)
                let before = kept.as_ref().map(|s| s.heap_bytes());
                let (verdict, scored) = judge_kept(site, &view.0, min_baseq, !overlaps_anchor, kept);
                match (scored, before) {
                    (Some(s), None) => haplotypes.keep_scored(placed, s),
                    (Some(s), Some(b)) => haplotypes.grew(s.heap_bytes().saturating_sub(b)),
                    (None, _) => {}
                }
                verdict
            });
            let ns = clock.map_or(0, |c| c.elapsed().as_nanos());
            let read = &view.0;
            // X's placements touch a contig edge (its repeat runs to it, or X sits at the
            // contig's first or last base) and the read reaches it: an ALT call there
            // rests on REF holding no base past the edge, which a circular contig would
            // hold (RJ-3), so the read is depth only, counted and warned. A REF call rests
            // on REF's own bases inside the contig and stands. The judge's verdict is kept
            // as it is for the reads alike (`Haplotypes::judged`); the edge is weighed on
            // every read, alike reads alike (one placement).
            let edge_alt = verdict.call == Call::Alt && site.edge_reached(start, end);
            let call = if edge_alt { Call::Depth } else { verdict.call };
            let mut out = match call {
                Call::Alt => ClassifyResult::is_alt(verdict.qual, PHASE),
                Call::Ref => ClassifyResult::is_ref(verdict.qual, PHASE),
                Call::Other => ClassifyResult::neither_with_partial(PHASE, 1, false),
                Call::Depth => depth(),
            };
            // An MNP's ALT call that read every base where the alleles differ, confidently
            // and as the ALT's (MNP rescue keeps such a row's haplotype).
            out.mnp_confirmed = out.is_alt && verdict.confirmed;
            // A read no candidate sequence explains, counted or not (UNEXPLAINED_READS).
            out.fits_none = verdict.fits_none;
            out.alt_unjudged = edge_alt;
            if out.is_alt && verdict.spells != 0 {
                out.spells_listed = spelled_listed(site, variant, verdict.spells);
            }
            if out.is_alt {
                out.spells_listed_indel = verdict.spells_x;
            }
            // What a held-back read says of the listed rows (RJ-34): the listed allele at X's
            // site it fits better, and the rows it ties ALT with. A read whose own alignment
            // writes a deletion of TIED_OWN_DELETION bases or more names a row only where every
            // such deletion is that row or X itself (decided 2026-11-12: at a dense cluster of
            // listed indels, reads with deletions of their own fit REF as well as either allele
            // by edit distance, so their ties name no allele; a read that carries the named
            // deletion, or X's, is explained by the rows). Diagnostic only.
            if matches!(call, Call::Depth | Call::Other) {
                out.fits_listed = verdict.named.fits;
                let long = long_deletions(record);
                let x = (variant.pos, variant.ref_allele.clone(), variant.alt_allele.clone());
                let kept = verdict.named.tied.into_iter().filter(|&j| {
                    j != NO_ROW
                        && long.iter().all(|&d| deletion_is_row(d, &x) || variant.reach_rows.get(usize::from(j)).is_some_and(|row| deletion_is_row(d, row)))
                });
                for (slot, j) in out.tied_listed.iter_mut().zip(kept) {
                    *slot = j;
                }
            }
            // Admission off the anchor, by the alignment to the called haplotype. A clip
            // admits the read only where every base that alignment places lies inside the
            // read's fragment (RJ-13): past the fragment end a clip is adapter, and a read
            // with no fragment (unpaired, or its pair not facing inward) has none to bound
            // it.
            if !overlaps_anchor && call != Call::Depth && verdict.holds_anchor {
                // Measurement only, TEMPORARY: GBCMS_JUDGE_CLIPSUB at a substitution row.
                let sub = site.is_substitution();
                let option = clip_sub();
                let allowed = !sub
                    || match option {
                        ClipSub::Admit => true,
                        ClipSub::Off => false,
                        ClipSub::Anchored(k) => verdict.clip.is_none_or(|c| c.beyond.0 >= k),
                        ClipSub::Clean(k) => verdict.clip.is_none_or(|c| c.beyond.0 >= k && c.beyond.1 == 0 && c.between.1 == 0),
                    };
                let (lead, tail) = soft_clips(record);
                let mut inside = false;
                if lead + tail > 0 {
                    let first = readable_range(record, rules).map_or(0, |r| r.0);
                    inside = verdict.placed.zip(fragment_query_span(record)).is_some_and(|((a, b), (lo, hi))| {
                        first + a >= lo && first + b <= hi
                    });
                    out.clip_admissible = inside && allowed;
                } else {
                    out.read_from_right = allowed;
                }
                if sub && tracing {
                    let c = verdict.clip;
                    trace!(
                        "judge clipsub {}:{} {}>{} read={} mate={} call={:?} soft=({},{}) clip={} inside={} admitted={} \
                         beyond={:?} between={:?} in_clip={:?} option={:?}",
                        variant.chrom, variant.pos + 1, variant.ref_allele, variant.alt_allele,
                        String::from_utf8_lossy(record.qname()), if record.is_first_in_template() { 1 } else { 2 },
                        call, lead, tail,
                        c.map_or("none", |c| if c.tail { "tail" } else { "lead" }),
                        inside, out.clip_admissible || out.read_from_right,
                        c.map(|c| c.beyond), c.map(|c| c.between), c.map(|c| c.in_clip), option,
                    );
                }
            }
            if tracing {
                trace!(
                    "haplotype judge {}:{} {}>{} read={}: {:?} (best alt={:?} ref={:?} other={:?}) qual={} \
                     holds the anchor={} over {} state graphs",
                    variant.chrom, variant.pos + 1, variant.ref_allele, variant.alt_allele,
                    String::from_utf8_lossy(record.qname()), call, verdict.best[0], verdict.best[1],
                    verdict.best[2], out.qual, overlaps_anchor || verdict.holds_anchor, site.graphs.len(),
                );
            }
            // Measurement only, the "fits nothing" decision package: per judged read, its best
            // score per class (kept where the rule made it depth), its confident bases and the
            // errors its qualities lead one to expect, the states the full programme decided,
            // the time the judge took, the aligner's tags and the neighbourhood fit.
            let nt = verdict.neither;
            if nt.on {
                let bases: Vec<String> = nt.bases[..usize::from(nt.n).min(4)]
                    .iter()
                    .map(|&(k, b, q, r, o)| format!("{k}:{}:{q}:{r}:{}", b as char, if o == i32::MIN { "-".to_string() } else { o.to_string() }))
                    .collect();
                trace!(
                    "judge neither {}:{} {}>{} read={} mate={} side={} size={} telling={} conf={} n={} bases={} bg={}/{}/{} moved={} final={:?}",
                    variant.chrom, variant.pos + 1, variant.ref_allele, variant.alt_allele,
                    String::from_utf8_lossy(record.qname()), if record.is_first_in_template() { 1 } else { 2 },
                    if nt.call == 1 { "ALT" } else { "REF" }, nt.size, nt.telling, nt.conf, nt.n,
                    if bases.is_empty() { "-".to_string() } else { bases.join(";") }, nt.bg_single, nt.bg_mm, nt.bg_conf, nt.moved, call,
                );
            }
            let og = verdict.owngap;
            if let Some(before) = og.before.filter(|_| og.dropped.iter().any(|&d| d)) {
                let names = ["ALT", "REF", "OTHER"];
                let dropped: Vec<&str> = (0..3).filter(|&c| og.dropped[c]).map(|c| names[c]).collect();
                trace!(
                    "judge owngap {}:{} {}>{} read={} mate={} before={:?} after={:?} dropped={} tie={}",
                    variant.chrom, variant.pos + 1, variant.ref_allele, variant.alt_allele,
                    String::from_utf8_lossy(record.qname()), if record.is_first_in_template() { 1 } else { 2 },
                    before, call, dropped.join(","), og.tie,
                );
            }
            let f = verdict.fits;
            if tracing {
                trace!(
                    "judge fits {}:{} {}>{} read={} mate={} call={:?} alt={} ref={} other={} conf={} len={} experr={:.2} \
                     full={}/{} ns={} mapq={} as={} xs={} placeholder={} nm={} nb={} fired={} rule={:?}",
                    variant.chrom, variant.pos + 1, variant.ref_allele, variant.alt_allele,
                    String::from_utf8_lossy(record.qname()), if record.is_first_in_template() { 1 } else { 2 },
                    call, opt(verdict.best[0]), opt(verdict.best[1]), opt(verdict.best[2]), read.confident(), read.seq.len(),
                    read.expected_errors(), f.full, f.states, ns, read.tags.mapq,
                    // the tags as written, and whether they describe no placement (RJ-29)
                    opt(int_tag(record, b"AS")), opt(int_tag(record, b"XS")),
                    read.tags.best.is_none() && int_tag(record, b"AS").is_some(),
                    opt(read.tags.nm), opt(f.neighbourhood), f.fired, fits_rule(),
                );
            }
            if judged.is_none() {
                haplotypes.keep_judged(view, verdict);
            }
            out
        }
    };
    // An MNV's read whose own gaps change the length of a run beside the block is another allele, or
    // depth only where no base it reads tells it from REF and the ALT: the rules' call on its own bases,
    // so both paths count such a read alike, whatever the haplotypes score (RJ-36, RJ-9; decided).
    let out = match (allele_kind(&variant.ref_allele, &variant.alt_allele) == Some(AlleleKind::Mnp))
        .then(|| mnv_block_judged(record, variant, quals, min_baseq, rules))
        .flatten()
    {
        Some((r, true)) => {
            trace!(
                "haplotype judge {}:{} {}>{} read={}: an MNV read whose gaps change the length of a run beside the block → {}",
                variant.chrom, variant.pos + 1, variant.ref_allele, variant.alt_allele, String::from_utf8_lossy(record.qname()),
                if r.has_nearby_evidence { "another allele" } else { "depth only" },
            );
            let mut o = if r.has_nearby_evidence { ClassifyResult::neither_with_partial(PHASE, 1, false) } else { depth() };
            (o.clip_admissible, o.read_from_right) = (out.clip_admissible, out.read_from_right);
            // depth only: its block's own call, for its mate's (RJ-36's mate rule)
            o.run_untold = r.run_untold;
            o
        }
        _ => out,
    };
    mark(out, record, variant)
}

/// The co-listed rows holding `variant`'s change (`super::listed_holders`) among the site's
/// holders a read spells (`spells`, a bit per [`Site::holders`]), as bits in their order.
fn spelled_listed(site: &Site, variant: &Variant, spells: u32) -> u32 {
    let listed = super::listed_holders(variant);
    site.holders()
        .into_iter()
        .take(32)
        .enumerate()
        .filter(|&(k, _)| spells >> k & 1 == 1)
        .filter_map(|(_, h)| {
            listed.iter().position(|&(p, r, a)| *p == h.pos && r.as_bytes().eq_ignore_ascii_case(&h.ref_al) && a.as_bytes().eq_ignore_ascii_case(&h.alt_al))
        })
        .filter(|&j| j < 32)
        .fold(0u32, |m, j| m | 1 << j)
}

/// A value for the trace, `-` where absent.
fn opt<T: std::fmt::Display>(v: Option<T>) -> String {
    v.map_or_else(|| "-".to_string(), |x| x.to_string())
}

/// The flags a call carries beside its allele: an N the read shows over the row's REF
/// span (the duplex-masking diagnostic); an MNP ALT call that read every base where the
/// alleles differ, confidently and as the ALT's (MNP rescue keeps such a row's
/// haplotype); and, measurement only, the CIGAR's exact indel.
fn mark(mut out: ClassifyResult, record: &Record, variant: &Variant) -> ClassifyResult {
    let kind = allele_kind(&variant.ref_allele, &variant.alt_allele);
    let ref_len = variant.ref_allele.len() as i64;
    let long_deletion = kind == Some(AlleleKind::Deletion)
        && variant.ref_allele.len() - variant.alt_allele.len() >= crate::counting::junction::LONG_DELETION;
    let span = if long_deletion { (variant.pos, variant.pos + 1) } else { (variant.pos, variant.pos + ref_len) };
    let seq = record.seq();
    out.has_n_base = (span.0..span.1).any(|p| find_read_pos(record, p).is_some_and(|q| seq[q] == b'N'));
    // An MNP's ALT call that read every base where the alleles differ, confidently and as
    // the ALT's, on the alignment it was called on (however the CIGAR wrote them).
    out.mnp_confirmed &= out.is_alt && kind == Some(AlleleKind::Mnp);
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::counting::judge::haplotypes::tests::{random_seq, row, site};
    use crate::counting::judge::{Haplotypes, ReadJudge, Row};
    use rust_htslib::bam::record::CigarString;

    #[test]
    fn a_records_view_is_develops_after_records_of_every_length() {
        // Random records read one after another (the bases decoded into the thread's scratch,
        // records longer and shorter than the one before), with their aligner's tags or not (AS
        // and XS of every integer width, a character XS, AS and XS both 0, YO `N/A`, `N/A:<pos>`
        // or another string), at their own qualities or fewer: each view is develop's, which
        // decoded the bases anew, field by field and capacity by capacity.
        use crate::counting::judge::haplotypes::view_tests::{assert_same, new_develop};
        use crate::shared::bam_utils::oracle::{random_cigar, record as random_record, Lcg};
        use crate::shared::bam_utils::placement_scores_by_get;
        use rust_htslib::bam::record::Aux;
        fn read_view_develop(record: &Record, quals: &[u8], min_baseq: u8, rules: &ReadRules) -> Option<ReadView> {
            let cigar = cigar_of(record);
            if cigar.iter().any(|op| matches!(op, Cigar::RefSkip(_))) {
                return None;
            }
            let seq = record.seq().as_bytes();
            let readable = readable_range(record, rules)?;
            let (best, elsewhere) = placement_scores_by_get(record);
            let tags = AlnTags { mapq: record.mapq(), best, elsewhere, nm: int_tag(record, b"NM") };
            new_develop(&seq, quals, record.pos(), &cigar, readable, min_baseq).map(|v| v.named(record.qname()).tagged(tags))
        }
        let mut rng = Lcg::new(0x335a_5a5e);
        let mut seen = [0usize; 3];
        for case in 0..20_000 {
            let (cigar, pos) = (random_cigar(&mut rng), rng.below(5_000) as i64);
            let mut rec = random_record(&mut rng, format!("r{case}").as_bytes(), cigar, pos);
            rec.set_mapq(rng.below(61) as u8);
            let int = |rng: &mut Lcg, v: i64| match rng.below(4) {
                0 => Aux::U8(v as u8),
                1 => Aux::I16(v as i16),
                2 => Aux::U32(v as u32),
                _ => Aux::I32(v as i32),
            };
            if rng.chance(2, 3) {
                let (a, x) = if rng.chance(1, 8) { (0, 0) } else { (rng.below(150) as i64, rng.below(150) as i64) };
                let (aa, xx) = (int(&mut rng, a), int(&mut rng, x));
                rec.push_aux(b"AS", aa).unwrap();
                if rng.chance(1, 10) {
                    rec.push_aux(b"XS", Aux::Char(b'Z')).unwrap();
                } else if rng.chance(3, 4) {
                    rec.push_aux(b"XS", xx).unwrap();
                }
            }
            match rng.below(8) {
                0 => rec.push_aux(b"YO", Aux::String("N/A")).unwrap(),
                1 => rec.push_aux(b"YO", Aux::String("N/A:1234")).unwrap(),
                2 => rec.push_aux(b"YO", Aux::String("chr1:100")).unwrap(),
                _ => {}
            }
            if rng.chance(1, 2) {
                let v = rng.below(9) as i64;
                let nm = int(&mut rng, v);
                rec.push_aux(b"NM", nm).unwrap();
            }
            let own = rec.qual().to_vec();
            let quals = if rng.chance(1, 5) { own[..own.len().saturating_sub(1 + rng.below(10) as usize)].to_vec() } else { own };
            let min_bq = rng.below(35) as u8;
            let what = format!("case {case}");
            match (read_view(&rec, &quals, min_bq, &ReadRules::DNA), read_view_develop(&rec, &quals, min_bq, &ReadRules::DNA)) {
                (None, None) => seen[2] += 1,
                (Some(a), Some(b)) => {
                    assert_same(&a, &b, &what);
                    seen[usize::from(a.tags.best.is_none())] += 1;
                }
                (a, b) => panic!("{what}: a view {} against develop's {}", a.is_some(), b.is_some()),
            }
        }
        let [tagged, untagged, none] = seen;
        assert!(tagged > 5_000 && untagged > 3_000 && none > 1_000, "tagged {tagged}, untagged {untagged}, none {none}");
    }

    fn record(seq: &[u8], pos: i64, cigar: Vec<Cigar>) -> Record {
        let mut rec = Record::new();
        rec.set(b"r", Some(&CigarString(cigar)), seq, &vec![30; seq.len()]);
        rec.set_pos(pos);
        rec
    }

    /// `rec` as the forward read of a pair facing inward on contig 0, its mate 150 bp
    /// on: a defined fragment (TLEN 300) that holds its leading clip.
    fn in_pair(mut rec: Record) -> Record {
        rec.set_tid(0);
        rec.set_mtid(0);
        rec.set_mpos(rec.pos() + 150);
        rec.set_insert_size(300);
        rec.set_flags(0x1 | 0x2 | 0x20 | 0x40);
        rec
    }

    fn variant(r: &Row) -> Variant {
        let text = |b: &[u8]| String::from_utf8(b.to_vec()).unwrap();
        Variant::new("1".into(), r.pos, text(&r.ref_al), text(&r.alt_al), "X".into(), None, 0, 0, None, None, None, None)
    }

    fn applied(contig: &[u8], r: &Row) -> Vec<u8> {
        [&contig[..r.pos as usize], &r.alt_al[..], &contig[r.pos as usize + r.ref_al.len()..]].concat()
    }

    /// `f` with `x`'s haplotypes on `contig` in the rules.
    fn with_rules(contig: &[u8], x: &Row, f: impl FnOnce(&Variant, &ReadRules)) {
        let s = site(contig, x, &[], 100);
        let v = variant(x);
        let haps = Haplotypes::new(&v, move |_| Some(s.clone()));
        let rules = ReadRules { judge: ReadJudge::Haplotype, haplotypes: Some(&haps), ..ReadRules::DNA };
        f(&v, &rules);
    }

    #[test]
    fn a_row_whose_caches_the_budget_closes_calls_every_read_as_an_uncapped_one() {
        // The thread's budget closes a row's caches once work space and caches reach it, and
        // the row's later reads are judged afresh. A 5-base deletion's reads: carriers and
        // REF's, at seven starts, three quality patterns, each under its own name (so reads
        // alike in all but the name meet the judged cache, and alike in bases and placement
        // the scored one). With no limit, with nothing cached (0 bytes) and with budgets that
        // close the caches part way, every read's call is the same.
        use super::super::BUDGET_FOR_TESTS;
        let c = random_seq(600, 41);
        let x = row(301, std::str::from_utf8(&c[300..306]).unwrap(), &(c[300] as char).to_string());
        let h = applied(&c, &x);
        let quals = |i: usize| -> Vec<u8> { (0..100).map(|k| [30u8, 37, 25][(i + k * (i % 3 + 1)) % 3]).collect() };
        let records: Vec<Record> = (0..150)
            .map(|i| {
                let start = 240 + (i % 7) * 3;
                let (seq, cigar) = if i % 3 == 0 {
                    (c[start..start + 100].to_vec(), vec![Cigar::Match(100)])
                } else {
                    let k = 301 - start;
                    (h[start..start + 100].to_vec(), vec![Cigar::Match(k as u32), Cigar::Del(5), Cigar::Match((100 - k) as u32)])
                };
                let mut rec = Record::new();
                rec.set(format!("r{i}").as_bytes(), Some(&CigarString(cigar)), &seq, &quals(i / 7));
                rec.set_pos(start as i64);
                rec
            })
            .collect();
        let s = site(&c, &x, &[], 100);
        let v = variant(&x);
        let calls = |budget: Option<usize>| {
            BUDGET_FOR_TESTS.with(|b| b.set(Some(budget)));
            let haps = Haplotypes::new(&v, |_| Some(s.clone()));
            let rules = ReadRules { judge: ReadJudge::Haplotype, haplotypes: Some(&haps), ..ReadRules::DNA };
            let out: Vec<String> = records.iter().map(|r| format!("{:?}", classify(r, &v, r.qual(), 20, &rules))).collect();
            let state = haps.cache_state();
            BUDGET_FOR_TESTS.with(|b| b.set(None));
            (out, state)
        };
        let (uncapped, (bytes, closed)) = calls(None);
        assert!(bytes > 0 && !closed, "no limit: the caches fill ({bytes} bytes)");
        let mut part_way = 0;
        for budget in [0, 64 << 10, 256 << 10, 1 << 20, 4 << 20] {
            let (capped, (bytes, closed)) = calls(Some(super::super::work_bytes() + budget));
            assert_eq!(capped, uncapped, "budget {budget} bytes past the work space");
            part_way += usize::from(closed && bytes > 0);
        }
        assert!(part_way > 0, "some budget closes the caches part way");
        let (capped, (bytes, closed)) = calls(Some(0));
        assert_eq!((capped == uncapped, bytes, closed), (true, 0, true), "nothing cached");
    }

    #[test]
    fn vs_lanes_are_counted_in_the_work_space_and_freed_with_it_at_a_rows_end() {
        // V keeps its scan's lanes per thread, as the programmes keep their tables: work space, so
        // the row caches make room for them, and a row's end frees them with the rest once the work
        // space is past a quarter of the thread's budget. A REF read and a carrier at an SNV, each
        // settled by V, so no programme's table grows for them.
        use super::super::{score, work_bytes, BUDGET_FOR_TESTS};
        let c = random_seq(600, 61);
        let alt = if c[300] == b'A' { "C" } else { "A" };
        let x = row(301, &(c[300] as char).to_string(), alt);
        let h = applied(&c, &x);
        let s = site(&c, &x, &[], 100);
        let v = variant(&x);
        let end_a_row = |budget: Option<usize>| {
            BUDGET_FOR_TESTS.with(|b| b.set(Some(budget)));
            drop(Haplotypes::new(&v, |_| None));
            BUDGET_FOR_TESTS.with(|b| b.set(None));
        };
        for (what, hap) in [("a REF read", &c), ("a carrier", &h)] {
            let rec = record(&hap[250..350], 250, vec![Cigar::Match(100)]);
            let read = read_view(&rec, rec.qual(), 20, &ReadRules::DNA).unwrap();
            end_a_row(Some(0));
            assert_eq!(work_bytes(), 0, "{what}: with no room, a row's end frees all work space");
            let settled = graph::V_SETTLED.with(std::cell::Cell::get);
            judge(&s, &read, 20, false);
            assert_eq!(graph::V_SETTLED.with(std::cell::Cell::get), settled + 1, "{what}: settled by V");
            // the read's 100 bases and more are in reach, each with five lanes of two 8-byte words
            let (held, others) = (work_bytes(), graph::pool_bytes() + score::values_bytes());
            assert!(held >= others + 100 * 5 * 2 * 8, "{what}: {held} bytes of work space, {others} without V's lanes");
            end_a_row(None);
            assert_eq!(work_bytes(), held, "{what}: with no limit, the work space is kept");
            end_a_row(Some(4 * held));
            assert_eq!(work_bytes(), held, "{what}: at a quarter of the budget, the work space is kept");
            end_a_row(Some(4 * (held - 1)));
            assert_eq!(work_bytes(), 0, "{what}: past a quarter of the budget, the work space is freed");
        }
    }

    /// A record of `seq` at `pos` (all matches), named `name`, with the aligner's MAPQ and AS,
    /// XS and NM tags.
    fn tagged_record(seq: &[u8], pos: i64, name: &str, tags: (u8, i32, i32, i32)) -> Record {
        use rust_htslib::bam::record::Aux;
        let mut rec = Record::new();
        rec.set(name.as_bytes(), Some(&CigarString(vec![Cigar::Match(seq.len() as u32)])), seq, &vec![30; seq.len()]);
        rec.set_pos(pos);
        rec.set_mapq(tags.0);
        rec.push_aux(b"AS", Aux::I32(tags.1)).unwrap();
        rec.push_aux(b"XS", Aux::I32(tags.2)).unwrap();
        rec.push_aux(b"NM", Aux::I32(tags.3)).unwrap();
        rec
    }

    #[test]
    fn a_rows_caches_are_charged_their_tables_whole() {
        // A row's caches are hash tables: their buckets (entries and control bytes, empty or
        // not) are allocated whole as they grow. The bytes the budget counts for a row are
        // what its tables and entries hold: every bucket, not only those in use.
        let c = random_seq(600, 61);
        let other = |b: u8| if b == b'A' { b'C' } else { b'A' };
        let x = row(301, &(c[300] as char).to_string(), &(other(c[300]) as char).to_string());
        let h = applied(&c, &x);
        let s = site(&c, &x, &[], 100);
        let v = variant(&x);
        let haps = Haplotypes::new(&v, |_| Some(s.clone()));
        let rules = ReadRules { judge: ReadJudge::Haplotype, haplotypes: Some(&haps), ..ReadRules::DNA };
        for i in 0..21usize {
            let start = 230 + i * 2;
            let src = if i % 2 == 0 { &h } else { &c };
            let rec = tagged_record(&src[start..start + 100], start as i64, &format!("r{i}"), (60, 100, 20, 1));
            classify(&rec, &v, rec.qual(), 20, &rules);
        }
        assert_eq!(haps.cache_state(), (haps.held_bytes(), false), "the bytes counted, against those the tables and entries hold");
    }

    #[test]
    fn a_kept_programme_grown_by_a_later_read_alike_is_charged() {
        // Two reads alike in bases and placement share their programmes. The first, which its
        // aligner doubts and no candidate fits, is depth only and examines no candidate; the
        // second, placed here alone, is examined on the kept programmes, which build the
        // haplotypes and alignments it asks for. The row counts what that adds.
        let c = random_seq(600, 23);
        let other = |b: u8| if b == b'A' { b'C' } else { b'A' };
        let x = row(301, &(c[300] as char).to_string(), &(other(c[300]) as char).to_string());
        let h = applied(&c, &x);
        let mut noisy = h[250..350].to_vec();
        for i in (0..100).step_by(8).take(12) {
            noisy[i] = other(noisy[i]);
        }
        let s = site(&c, &x, &[], 100);
        let v = variant(&x);
        let haps = Haplotypes::new(&v, |_| Some(s.clone()));
        let rules = ReadRules { judge: ReadJudge::Haplotype, haplotypes: Some(&haps), ..ReadRules::DNA };
        let doubted = tagged_record(&noisy, 250, "first", (0, 52, 52, 13));
        let sure = tagged_record(&noisy, 250, "second", (60, 52, 20, 13));
        classify(&doubted, &v, doubted.qual(), 20, &rules);
        let after_first = haps.held_bytes();
        classify(&sure, &v, sure.qual(), 20, &rules);
        assert!(haps.held_bytes() > after_first, "the second read's examination grows the kept programmes");
        assert_eq!(haps.cache_state(), (haps.held_bytes(), false), "the bytes counted, against those the caches hold");
    }

    #[test]
    fn a_call_maps_onto_the_engines_result_and_admission() {
        let c = random_seq(600, 17);
        let x = row(301, &(c[300] as char).to_string(), if c[300] == b'A' { "C" } else { "A" });
        let h = applied(&c, &x);
        with_rules(&c, &x, |v, rules| {
            let call = |rec: &Record| classify(rec, v, rec.qual(), 20, rules);
            let alt = call(&record(&h[250..350], 250, vec![Cigar::Match(100)]));
            assert!(alt.is_alt && alt.qual == 30 && alt.phase == PHASE && !alt.uninformative);
            assert!(!alt.read_from_right && !alt.clip_admissible && !alt.is_structural);
            let reference = call(&record(&c[251..351], 251, vec![Cigar::Match(100)]));
            assert!(reference.is_ref && !reference.is_alt);
            // X in the leading clip of a read paired inward, aligned from the base after
            // it: its alignment to X's haplotype holds the anchor, by its clipped bases.
            let clipped = call(&in_pair(record(&h[281..381], 301, vec![Cigar::SoftClip(20), Cigar::Match(80)])));
            assert!(clipped.is_alt && clipped.clip_admissible && !clipped.read_from_right);
            // Unpaired, the same read has no fragment to bound its clip: not admitted.
            let unpaired = call(&record(&h[281..381], 301, vec![Cigar::SoftClip(20), Cigar::Match(80)]));
            assert!(!unpaired.clip_admissible, "{unpaired:?}");
            // A read starting right after X holds no anchor on any haplotype.
            let after = call(&record(&c[301..401], 301, vec![Cigar::Match(100)]));
            assert!(!after.clip_admissible && !after.read_from_right, "{after:?}");
            // A read ending before X: depth only.
            let short = call(&record(&c[190..290], 190, vec![Cigar::Match(100)]));
            assert!(!short.is_ref && !short.is_alt && short.uninformative);
            // A third base at the SNV: another allele.
            let mut third = h[250..350].to_vec();
            third[50] = *b"GT".iter().find(|&&b| b != x.ref_al[0] && b != x.alt_al[0]).unwrap();
            let other = call(&record(&third, 250, vec![Cigar::Match(100)]));
            assert!(!other.is_ref && !other.is_alt && other.partial_match_count == 1 && !other.uninformative);
        });
    }

    #[test]
    fn a_deletion_admits_reads_off_its_anchor_only_where_they_hold_it() {
        let c = random_seq(600, 19);
        for len in [10usize, 60] {
            let x = Row::new(250, &c[250..251 + len], &c[250..251]);
            let h = applied(&c, &x);
            with_rules(&c, &x, |v, rules| {
                // A REF read starting inside the deleted bases: REF's, but no anchor held.
                let inside = record(&c[255..355], 255, vec![Cigar::Match(100)]);
                let r = classify(&inside, v, inside.qual(), 20, rules);
                assert!(r.is_ref && !r.read_from_right && !r.clip_admissible, "{len}bp: inside the deleted bases");
                // A carrier aligned after the junction, the anchor and its flank clipped.
                let clipped = in_pair(record(&h[230..330], 251 + len as i64, vec![Cigar::SoftClip(21), Cigar::Match(79)]));
                let r = classify(&clipped, v, clipped.qual(), 20, rules);
                assert!(r.is_alt && r.clip_admissible, "{len}bp: the clip holds the anchor");
            });
        }
    }

    #[test]
    fn a_read_fitting_no_candidate_sequence_is_depth_only_only_where_its_aligner_doubts_it() {
        use crate::counting::judge::haplotypes::AlnTags;
        // The fit rule (xs, the default): an SNV's carrier with twelve confident mismatches
        // away from X fits none of the site's candidate sequences within ten. Placed
        // elsewhere as well by its aligner (XS at least AS) it is depth only; placed here
        // alone, its bases at X decide it. Either way it is a read no candidate sequence
        // explains (UNEXPLAINED_READS); a clean carrier is not.
        assert_eq!(parse_fits(""), FitsRule::Xs);
        assert_eq!(parse_fits("xs"), FitsRule::Xs);
        assert_eq!(parse_fits("exact"), FitsRule::Exact);
        let c = random_seq(600, 23);
        let other = |b: u8| if b == b'A' { b'C' } else { b'A' };
        let x = row(301, &(c[300] as char).to_string(), &(other(c[300]) as char).to_string());
        let h = applied(&c, &x);
        let s = site(&c, &x, &[], 100);
        let mut noisy = h[250..350].to_vec();
        for i in (0..100).step_by(8).take(12) {
            noisy[i] = other(noisy[i]);
        }
        let view = |seq: &[u8], tags: AlnTags| {
            ReadView::new(seq, &[30; 100], 250, &[Cigar::Match(100)], (0, 100), 20).unwrap().tagged(tags)
        };
        let doubted = AlnTags { mapq: 0, best: Some(52), elsewhere: Some(52), nm: Some(13) };
        let sure = AlnTags { mapq: 60, best: Some(52), elsewhere: Some(20), nm: Some(13) };
        let got = |seq: &[u8], tags| {
            let v = judge(&s, &view(seq, tags), 20, false);
            (v.call, v.fits_none)
        };
        assert_eq!(got(&noisy, doubted), (Call::Depth, true), "the aligner doubts it");
        assert_eq!(got(&noisy, sure), (Call::Alt, true), "placed here alone: its bases at X");
        assert_eq!(got(&h[250..350], sure), (Call::Alt, false), "a clean carrier");
        // No XS written: MAPQ 0 stands for the aligner's doubt.
        let no_xs = AlnTags { mapq: 0, best: Some(52), elsewhere: None, nm: Some(13) };
        assert_eq!(got(&noisy, no_xs), (Call::Depth, true));
    }

    #[test]
    fn a_read_keeps_the_path_steps_of_the_states_its_call_can_examine_only() {
        // An SNV site holds four states (REF, X and the two other bases); a read's
        // programmes, kept for every read alike, keep the steps of each class's best and of
        // state 0 only, and its call is the one examined on them.
        let c = random_seq(600, 41);
        let other = |b: u8| if b == b'A' { b'C' } else { b'A' };
        let x = row(301, &(c[300] as char).to_string(), &(other(c[300]) as char).to_string());
        let h = applied(&c, &x);
        let s = site(&c, &x, &[], 100);
        assert!(s.graphs.len() >= 4, "{} states", s.graphs.len());
        for (seq, want) in [(&h[250..350], Call::Alt), (&c[250..350], Call::Ref)] {
            let read = ReadView::new(seq, &[30; 100], 250, &[Cigar::Match(100)], (0, 100), 20).unwrap();
            let gr = s.graph_read(&read);
            let scored = graph::with_workspaces(s.graphs.len(), |wss| score_states(&s, &gr, wss));
            let kept: Vec<usize> = (0..s.graphs.len()).filter(|&k| scored.steps[k].is_some()).collect();
            let mut want_kept: Vec<usize> = scored.best.iter().flatten().map(|&(_, h)| h).chain([0]).collect();
            want_kept.sort_unstable();
            want_kept.dedup();
            assert_eq!(kept, want_kept, "steps kept for each class's best and state 0");
            assert!(kept.len() < s.graphs.len(), "some state's steps dropped");
            assert_eq!(judge(&s, &read, 20, true).call, want);
        }
    }

    #[test]
    fn the_xs_and_scaled_option_is_depth_only_where_both_rules_would_make_it_so() {
        use crate::counting::judge::haplotypes::AlnTags;
        // GBCMS_JUDGE_FITS=xsscaled:R (measurement only): a read is depth only where the
        // aligner doubts it (xs) and its misfit passes both ten confident mismatches and R
        // per 100 confident bases (scaled). Twelve mismatches on a 100-base read pass ten
        // but not 14 per 100: judged by its bases. Sixteen pass both: depth only where
        // doubted, judged where the aligner places it here alone.
        assert_eq!(parse_fits("xsscaled:14"), FitsRule::XsScaled(14.0));
        assert_eq!(parse_fits("xsscaled"), FitsRule::XsScaled(SCALED_RATE));
        let c = random_seq(600, 29);
        let other = |b: u8| if b == b'A' { b'C' } else { b'A' };
        let x = row(301, &(c[300] as char).to_string(), &(other(c[300]) as char).to_string());
        let h = applied(&c, &x);
        let s = site(&c, &x, &[], 100);
        let noisy = |n: usize| {
            let mut r = h[250..350].to_vec();
            for i in (0..100).step_by(6).filter(|&i| i != 50).take(n) {
                r[i] = other(r[i]);
            }
            r
        };
        let view = |seq: &[u8], tags: AlnTags| ReadView::new(seq, &[30; 100], 250, &[Cigar::Match(100)], (0, 100), 20).unwrap().tagged(tags);
        let doubted = AlnTags { mapq: 0, best: Some(40), elsewhere: Some(40), nm: Some(16) };
        let sure = AlnTags { mapq: 60, best: Some(40), elsewhere: Some(10), nm: Some(16) };
        let fired = |rule: FitsRule, seq: &[u8], tags: AlnTags| {
            let read = view(seq, tags);
            let top = judge(&s, &read, 20, false).best.iter().flatten().copied().max().unwrap();
            fits_nothing(rule, &s, &read, top).0
        };
        let both = FitsRule::XsScaled(14.0);
        assert!(fired(FitsRule::Xs, &noisy(12), doubted), "xs: past ten mismatches, doubted");
        assert!(!fired(both, &noisy(12), doubted), "within 14 per 100: judged");
        assert!(fired(both, &noisy(16), doubted), "past both, doubted: depth only");
        assert!(!fired(both, &noisy(16), sure), "placed here alone: judged");
    }

    #[test]
    fn a_long_insertions_call_holds_the_windows_of_the_alleles_it_ties() {
        // best per class: [ALT, REF, another allele], each a (score, haplotype)
        let best = |a: i32, r: i32, o: i32| [Some((a, 1)), Some((r, 0)), Some((o, 2))];
        // beating the rest by the margin: its own window alone
        assert_eq!(windows_to_hold(best(0, -20, -20), 1), vec![1], "ALT");
        assert_eq!(windows_to_hold(best(-20, 0, -20), 0), vec![0], "REF");
        // another allele tying the ALT, REF beaten: both (as before)
        assert_eq!(windows_to_hold(best(-2, -20, 0), 2), vec![2, 1], "another allele ties the ALT");
        // another allele tying REF, the ALT beaten: REF's too (it was the called allele's alone)
        assert_eq!(windows_to_hold(best(-20, -2, 0), 2), vec![2, 0], "another allele ties REF");
        // a call the fit check or the mixed check made on the haplotype that scores best of all,
        // with a class within the margin of it: that one's as well
        assert_eq!(windows_to_hold(best(-3, 0, -20), 0), vec![0, 1], "REF's haplotype, the ALT within the margin");
        assert_eq!(windows_to_hold(best(-20, -3, 0), 2), vec![2, 0], "another allele's haplotype, REF within the margin");
        // exactly the margin is beaten, not tied
        assert_eq!(windows_to_hold(best(-4, 0, -20), 0), vec![0]);
        // a class with no haplotype is not asked for
        assert_eq!(windows_to_hold([None, Some((0, 0)), Some((-1, 2))], 2), vec![2, 0]);
    }

    /// develop's scoring of a read over a site's states, each examined state's path and its
    /// steps read off two walks back over its kept run ([`graph::tests::develop`]): the
    /// reference the one walk is held to.
    fn score_once_develop(graphs: &[StateGraph], gr: &graph::GraphRead, wss: &mut [Workspace]) -> Scored {
        use graph::tests::develop::{kept_path, kept_steps};
        let mut best: [Option<(i32, usize)>; 3] = [None; 3];
        let refs: Vec<&graph::Graph> = graphs.iter().map(|st| &st.graph).collect();
        // develop's links: states laid out alike only, no frame link
        let shares: Vec<graph::Share> = graphs.iter().map(|st| graph::Share { layout: st.share.layout, kin: None }).collect();
        let decided = graph::decided_states(&ShortReads, gr, &refs, &shares, wss);
        let mut halves = Vec::with_capacity(graphs.len());
        for (k, (st, &(s, half))) in graphs.iter().zip(&decided).enumerate() {
            halves.push(half);
            raise(&mut best, st.class as usize, s, k);
        }
        let examined = |k: usize| k == 0 || best.iter().flatten().any(|&(_, h)| h == k);
        let (mut rows, mut copies, mut reach, mut steps) = (Vec::with_capacity(graphs.len()), Vec::with_capacity(graphs.len()), Vec::with_capacity(graphs.len()), Vec::with_capacity(graphs.len()));
        for k in 0..graphs.len() {
            let p = kept_path(&ShortReads, gr, &graphs[k].graph, halves[k], &wss[k]);
            rows.push(p.rows);
            copies.push(p.copy);
            reach.push(p.reach);
            steps.push(if examined(k) { kept_steps(&ShortReads, gr, &graphs[k].graph, &wss[k]) } else { None });
        }
        Scored { best, halves, rows, copies, reach, over: None, over_kept: false, lies_in: None, haps: Default::default(), aligns: Default::default(), steps }
    }

    #[test]
    fn a_reads_scoring_keeps_the_paths_and_steps_of_develops_two_walks() {
        // Random sites (X of every kind, items beside it as contexts, long deletions among them)
        // and their reads (as their aligners write them, aligned through, clipped, masked, alike
        // and nearly alike): a read's scoring over the site's states, on the first graphs and on
        // the site's own, keeps develop's scores and bands, and the paths and steps of the states
        // a call can be examined on (each class's best, and state 0), with the certificate on and
        // off (develop's walks read the programme's arrays: its run is the certificate's off).
        // The states no reader asks for keep no path, which develop traced: the scoring holds at
        // most the bytes develop's held (the thread's budget charges them), the same where every
        // state is examined.
        use crate::counting::judge::haplotypes::shared_work_tests::{built, need_case};
        use crate::shared::bam_utils::oracle::Lcg;
        let mut rng = Lcg::new(0x5eed_3a04);
        let (mut scorings, mut examined, mut untraced, mut skipped, mut inserted, mut lighter) = (0usize, 0usize, 0usize, 0usize, 0usize, 0usize);
        for case in 0..60 {
            let (c, x, items, reads) = need_case(&mut rng);
            let Some(site) = built(&c, &x, &items, &reads, &[]) else { continue };
            for (i, read) in reads.iter().enumerate().filter(|(i, _)| i % 2 == 0) {
                let gr = site.graph_read(read);
                for (graphs, on) in [site.first_graphs(), &site.graphs[..]].into_iter().flat_map(|g| [(g, true), (g, false)]) {
                    let ours = if on { graph::with_workspaces(graphs.len(), |wss| score_once(graphs, &gr, wss)) } else { graph::cert_off(|| graph::with_workspaces(graphs.len(), |wss| score_once(graphs, &gr, wss))) };
                    let theirs = graph::cert_off(|| graph::with_workspaces(graphs.len(), |wss| score_once_develop(graphs, &gr, wss)));
                    let what = format!("case {case} read {i}, certificate on {on}");
                    assert_eq!((ours.best, &ours.halves), (theirs.best, &theirs.halves), "{what}");
                    let looked = |k: usize| k == 0 || ours.best.iter().flatten().any(|&(_, h)| h == k);
                    // per examined state: its rows, their capacity, its copy and its reach
                    type Path = (usize, Vec<usize>, usize, u32, (i64, i64));
                    let paths = |s: &Scored| -> Vec<Path> { (0..s.rows.len()).filter(|&k| looked(k)).map(|k| (k, s.rows[k].clone(), s.rows[k].capacity(), s.copies[k], s.reach[k])).collect() };
                    assert_eq!(paths(&ours), paths(&theirs), "{what}: the examined states' paths and their capacities");
                    assert!((0..ours.rows.len()).filter(|&k| !looked(k)).all(|k| ours.rows[k].capacity() == 0 && ours.copies[k] == 0 && ours.reach[k] == (i64::MAX, i64::MIN)), "{what}: no path kept for the others");
                    assert_eq!(ours.steps, theirs.steps, "{what}: steps");
                    let caps = |s: &Scored| {
                        let steps: Vec<Option<(usize, usize)>> = s.steps.iter().map(|p| p.as_ref().map(|p| (p.steps.capacity(), p.skipped_after.capacity()))).collect();
                        (s.rows.len(), s.rows.capacity(), s.steps.capacity(), steps)
                    };
                    assert_eq!(caps(&ours), caps(&theirs), "{what}: capacities");
                    if (0..ours.rows.len()).all(looked) {
                        assert_eq!(ours.heap_bytes(), theirs.heap_bytes(), "{what}: bytes");
                    } else {
                        assert!(ours.heap_bytes() <= theirs.heap_bytes(), "{what}: bytes");
                    }
                    if !on {
                        continue;
                    }
                    lighter += usize::from(ours.heap_bytes() < theirs.heap_bytes());
                    scorings += 1;
                    examined += ours.steps.iter().flatten().count();
                    untraced += (0..ours.rows.len()).filter(|&k| !looked(k)).count();
                    skipped += ours.steps.iter().flatten().filter(|p| p.skipped_after.iter().any(|&k| k > 0)).count();
                    inserted += ours.steps.iter().flatten().filter(|p| p.steps.contains(&graph::Step::Inserted)).count();
                }
            }
        }
        assert!(
            scorings > 2_000 && examined > 4_000 && untraced > 500 && skipped > 200 && inserted > 300 && lighter > 300,
            "{scorings} scorings, {examined} examined, {untraced} states untraced, {skipped} skipping bases, {inserted} inserting, {lighter} lighter than develop's"
        );
        // V runs only in a read's first scoring through `score_states`; this test scores through
        // `score_once`, the programmes' own, so each of its runs is V off already
        assert_eq!(graph::V_SETTLED.with(std::cell::Cell::get), 0, "V settled no read here");
    }

    #[test]
    fn a_record_whose_cigar_cannot_be_read_stops_the_rows_calls_where_the_decoder_stops() {
        // A row's reads called in order, some with an op code past 8 in their CIGAR: the calls
        // stop at the first such read that holds bases (one with none is no coverage, read no
        // further), with the message rust-htslib's decoder stops with and at its line, as
        // develop's did (its key read the CIGAR's words undecoded too, and its first decode of
        // the read was the same).
        use crate::shared::bam_utils::oracle::{random_cigar, record, stopped, unknown_op, Lcg};
        let mut rng = Lcg::new(0x5eed_3a06);
        let c = random_seq(600, 0x3a06);
        let x = row(301, &String::from_utf8_lossy(&c[300..301]), if c[300] == b'A' { "C" } else { "A" });
        let (mut stops, mut called) = (0, 0);
        for trial in 0..200 {
            let records: Vec<Record> = (0..20)
                .map(|i| {
                    let (cigar, pos) = (random_cigar(&mut rng), 200 + rng.below(100) as i64);
                    let mut rec = record(&mut rng, format!("t{trial}r{i}").as_bytes(), cigar, pos);
                    if rng.chance(1, 12) {
                        unknown_op(&mut rng, &mut rec);
                    }
                    rec
                })
                .collect();
            let first = records.iter().position(|r| r.seq_len() > 0 && stopped(|| r.cigar()).is_err());
            with_rules(&c, &x, |v, rules| {
                for (i, rec) in records.iter().enumerate() {
                    let quals = rec.qual().to_vec();
                    match stopped(|| classify(rec, v, &quals, 20, rules)) {
                        Ok(_) => {
                            assert!(first.is_none_or(|f| i < f), "trial {trial}: read {i} called past the first unreadable one");
                            called += 1;
                        }
                        Err(got) => {
                            assert_eq!(Some(i), first, "trial {trial}: stopped at read {i}");
                            let want = stopped(|| rec.cigar()).expect_err("an unreadable CIGAR");
                            assert_eq!(got, want, "trial {trial}");
                            assert!(got.0 == "Unexpected cigar operation" && got.1.ends_with("bam/record.rs"), "{got:?}");
                            stops += 1;
                            break;
                        }
                    }
                }
            });
        }
        assert!(stops > 50 && called > 1_000, "{stops} stopped, {called} called");
    }

    #[test]
    fn a_second_copy_of_a_read_is_called_as_if_judged_alone_under_every_budget() {
        // Two copies of one read meet an SNV row's call in turn: the same name, flags, position,
        // CIGAR and bases, but another value in a field the call reads (the quality at the ALT
        // base, the XS tag, MAPQ). The second copy's call is its call judged alone, with no
        // limit, with nothing cached (0 bytes) and at 128 MB: no call is kept per record
        // (decided 2026-11-18).
        use super::super::BUDGET_FOR_TESTS;
        use rust_htslib::bam::record::Aux;
        let c = random_seq(600, 61);
        let other = |b: u8| if b == b'A' { b'C' } else { b'A' };
        let x = row(301, &(c[300] as char).to_string(), &(other(c[300]) as char).to_string());
        let h = applied(&c, &x);
        let s = site(&c, &x, &[], 100);
        let v = variant(&x);
        let start = 250usize;
        let make = |seq: &[u8], quals: &[u8], mapq: u8, as_: i32, xs: i32| {
            let mut rec = Record::new();
            rec.set(b"dup", Some(&CigarString(vec![Cigar::Match(100)])), seq, quals);
            rec.set_pos(start as i64);
            rec.set_flags(0);
            rec.set_mapq(mapq);
            rec.push_aux(b"AS", Aux::I32(as_)).unwrap();
            rec.push_aux(b"XS", Aux::I32(xs)).unwrap();
            rec.push_aux(b"NM", Aux::I32(1)).unwrap();
            rec
        };
        let at = 300 - start;
        let alt_seq = h[start..start + 100].to_vec();
        let (mut low, mut q25) = (vec![30u8; 100], vec![30u8; 100]);
        (low[at], q25[at]) = (5, 25);
        // a carrier with 12 errors away from X: it fits no candidate
        let mut bad = alt_seq.clone();
        for k in [3usize, 8, 13, 18, 23, 28, 70, 75, 80, 85, 90, 95] {
            bad[k] = other(bad[k]);
        }
        let cases: Vec<(&str, Record, Record)> = vec![
            ("the ALT base's quality 30, then 5", make(&alt_seq, &[30; 100], 60, 100, 20), make(&alt_seq, &low, 60, 100, 20)),
            ("the ALT base's quality 30, then 25", make(&alt_seq, &[30; 100], 60, 100, 20), make(&alt_seq, &q25, 60, 100, 20)),
            ("fits none; XS below AS, then at AS", make(&bad, &[30; 100], 60, 100, 20), make(&bad, &[30; 100], 60, 100, 100)),
            ("fits none; MAPQ 60, then 0", make(&bad, &[30; 100], 60, 100, 20), make(&bad, &[30; 100], 0, 100, 20)),
        ];
        let called = |budget: Option<usize>, records: &[&Record]| {
            BUDGET_FOR_TESTS.with(|b| b.set(Some(budget)));
            let haps = Haplotypes::new(&v, |_| Some(s.clone()));
            let rules = ReadRules { judge: ReadJudge::Haplotype, haplotypes: Some(&haps), ..ReadRules::DNA };
            // as text: every field of each call (`ClassifyResult` has no equality)
            let out: Vec<String> = records.iter().map(|r| format!("{:?}", classify(r, &v, r.qual(), 20, &rules))).collect();
            drop(haps);
            BUDGET_FOR_TESTS.with(|b| b.set(None));
            out
        };
        // with V on and with V off: V settles some copies before any programme runs, and their
        // scoring is kept for the next copy alike
        let settled = graph::v_on_and_off(|off| {
            let mut differ = 0;
            for (what, first, second) in &cases {
                let alone = called(None, &[second]).remove(0);
                differ += usize::from(called(None, &[first])[0] != alone);
                for budget in [None, Some(0), Some(128 << 20)] {
                    let both = called(budget, &[first, second]);
                    assert_eq!(both[1], alone, "{what}, budget {budget:?}, V off {off}");
                }
            }
            // the two copies' own calls differ in some case (quality 5 is below --min-baseq 20),
            // so a call kept from the first copy would show
            assert!(differ >= 1, "{differ} cases whose copies' calls differ, V off {off}");
        });
        // 10 first scorings settled by V here, all in the first two cases: the plain carrier's
        // copies whose ALT base is read (none of the 12-error carrier's)
        assert!(settled >= 5, "{settled} first scorings settled by V: too few to test its verdicts");
    }

    #[test]
    fn garbage_in_the_judges_reused_arrays_changes_no_call() {
        // Each programme starts on the thread's pooled workspaces and kept values as the reads
        // before it left them. With garbage written into every reused array at the start of each
        // programme (`graph::POISON`), every read's verdict on random sites (X of every kind,
        // items beside it, reads aligned through, clipped, masked, alike and nearly alike) and
        // every site built is what it is without: no state a read leaves changes a later call,
        // so which entries the thread's budget holds changes time and memory only.
        use crate::counting::judge::haplotypes::shared_work_tests::{built, need_case};
        use crate::shared::bam_utils::oracle::Lcg;
        let verdicts = |seed: u64| {
            graph::POISON.with(|p| p.set((seed, 0)));
            let mut rng = Lcg::new(0x5eed_3a06);
            let mut out = Vec::new();
            for case in 0..40 {
                let (c, x, items, reads) = need_case(&mut rng);
                let Some(site) = built(&c, &x, &items, &reads, &[]) else { continue };
                for (i, read) in reads.iter().enumerate() {
                    for ask_anchor in [false, true] {
                        out.push((case, i, ask_anchor, format!("{:?}", judge(&site, read, 20, ask_anchor))));
                    }
                }
            }
            (out, graph::POISON.with(|p| p.replace((0, 0)).1))
        };
        // with V on and with V off: V settles some reads before any programme runs, so with V on
        // their programmes neither read the garbage nor leave state for the next read
        let settled = graph::v_on_and_off(|off| {
            let (clean, none) = verdicts(0);
            let (garbled, written) = verdicts(0x5eed_3a07);
            assert_eq!(none, 0, "no garbage without a seed");
            assert_eq!(clean.len(), garbled.len(), "the same sites built");
            for (a, b) in clean.iter().zip(&garbled) {
                assert_eq!(a, b, "case {} read {} asking the anchor {}, V off {off}", a.0, a.1, a.2);
            }
            assert!(clean.len() > 2_000 && written > 1_000_000, "{} verdicts, {written} garbage values, V off {off}", clean.len());
        });
        // 2,092 first scorings settled by V at this seed (the clean and the garbled verdicts
        // with V on, together)
        assert!(settled > 1_000, "{settled} first scorings settled by V: too few to test its verdicts");
    }

    #[test]
    fn a_state_no_call_is_examined_on_needs_no_path() {
        // Random sites (X of every kind, items beside it, reads aligned through, clipped, masked,
        // alike and nearly alike), every read judged three ways: each state no call is examined
        // on (not a class's best, not state 0) keeping no path (the build's), its traced path
        // (develop's), or a poisoned one (every row of its graph, copy `u32::MAX`, every
        // coordinate). The verdicts, with the rows a held-back read names, are the same three
        // ways: no reader asks for those states' paths.
        use crate::counting::judge::haplotypes::shared_work_tests::{built, need_case};
        use crate::shared::bam_utils::oracle::Lcg;
        let verdicts = |mode: u8| {
            UNTRACED.with(|u| u.set((mode, 0)));
            let mut rng = Lcg::new(0x5eed_3a08);
            let mut out = Vec::new();
            for case in 0..40 {
                let (c, x, items, reads) = need_case(&mut rng);
                let Some(site) = built(&c, &x, &items, &reads, &[]) else { continue };
                for (i, read) in reads.iter().enumerate() {
                    for ask_anchor in [false, true] {
                        out.push((case, i, ask_anchor, format!("{:?}", judge(&site, read, 20, ask_anchor))));
                    }
                }
            }
            (out, UNTRACED.with(|u| u.replace((0, 0)).1))
        };
        // V off: this checks the programme's untraced states; V skips it on reads it settles (the on/off test covers them)
        graph::V_OFF.with(|c| c.set(true));
        let (none, _) = verdicts(0);
        let (traced, _) = verdicts(1);
        let (poisoned, states) = verdicts(2);
        graph::V_OFF.with(|c| c.set(false));
        assert_eq!((none.len(), traced.len()), (poisoned.len(), poisoned.len()), "the same sites built");
        for ((a, b), c) in none.iter().zip(&traced).zip(&poisoned) {
            assert_eq!(a, b, "no path against the traced one: case {} read {} asking the anchor {}", a.0, a.1, a.2);
            assert_eq!(a, c, "no path against a poisoned one: case {} read {} asking the anchor {}", a.0, a.1, a.2);
        }
        // 888 states poisoned at this seed; the rows a held-back read names are asked of each
        // class's best only, which these sites never tie (tests/test_tied_with_contract.py
        // holds them)
        assert!(none.len() > 2_000 && states > 500, "{} verdicts, {states} states poisoned", none.len());
    }

    /// A read's two verdicts (asking the anchor and not), each with V on and with V off. A mode
    /// test compares each with the same verdict in its other modes, so the test holds for the
    /// verdicts V settles and for the programmes' verdicts on those reads too. The counters the
    /// mode tests hold to their bars (the bands the certificate decides, and the bands the gate
    /// and the shift rule send on) count the scorings and the V-on verdicts. The V-off verdicts
    /// leave the counters unchanged.
    fn verdicts_v_on_and_off(site: &Site, read: &ReadView) -> Vec<(String, String)> {
        let verdicts = |off: bool| {
            graph::V_OFF.with(|c| c.set(off));
            [false, true].map(|ask_anchor| (format!("verdict {ask_anchor}, V off {off}"), format!("{:?}", judge(site, read, 20, ask_anchor))))
        };
        let mut out = verdicts(false).to_vec();
        let counted = (graph::CERT_DECIDED.with(std::cell::Cell::get), graph::GATE_SENT.with(std::cell::Cell::get), graph::WIDE_SENT.with(std::cell::Cell::get));
        out.extend(verdicts(true));
        graph::V_OFF.with(|c| c.set(false));
        graph::CERT_DECIDED.with(|c| c.set(counted.0));
        graph::GATE_SENT.with(|c| c.set(counted.1));
        graph::WIDE_SENT.with(|c| c.set(counted.2));
        out
    }

    #[test]
    fn the_certificate_changes_no_score_band_path_step_or_call() {
        // Random sites (X of every kind, items beside it as contexts, long deletions among them)
        // built, and their reads (aligned through, clipped, masked, alike and nearly alike) scored
        // over both sets of the site's states and called: with the certificate deciding every band
        // it certifies (`graph::cert`), each scoring's scores, bands, paths, steps and their bytes,
        // and each verdict, are the programme's alone; and the certificate decides bands. Each
        // verdict is taken with V on and with V off: V settles some reads before any programme runs.
        use crate::counting::judge::haplotypes::shared_work_tests::{built, need_case};
        use crate::shared::bam_utils::oracle::Lcg;
        let outputs = |off: bool| {
            graph::CERT_OFF.with(|c| c.set(off));
            graph::CERT_DECIDED.with(|c| c.set(0));
            let mut rng = Lcg::new(0x5eed_3b01);
            let mut out = Vec::new();
            for case in 0..60 {
                let (c, x, items, reads) = need_case(&mut rng);
                let Some(site) = built(&c, &x, &items, &reads, &[]) else { continue };
                for (i, read) in reads.iter().enumerate() {
                    let gr = site.graph_read(read);
                    for (k, graphs) in [site.first_graphs(), &site.graphs[..]].into_iter().enumerate() {
                        let s = graph::with_workspaces(graphs.len(), |wss| score_once(graphs, &gr, wss));
                        let scored = format!("{:?} {:?} {:?} {:?} {:?} {:?} {}", s.best, s.halves, s.rows, s.copies, s.reach, s.steps, s.heap_bytes());
                        out.push((case, i, format!("scored {k}"), scored));
                    }
                    for (what, verdict) in verdicts_v_on_and_off(&site, read) {
                        out.push((case, i, what, verdict));
                    }
                }
            }
            graph::CERT_OFF.with(|c| c.set(false));
            (out, graph::CERT_DECIDED.with(|c| c.replace(0)))
        };
        graph::V_SETTLED.with(|c| c.set(0));
        let (on, decided) = outputs(false);
        let v_settled = graph::V_SETTLED.with(|c| c.replace(0));
        assert!(v_settled > 500, "{v_settled} first scorings settled by V in the first mode: too few to test its verdicts");
        // six outputs a read (two scorings, four verdicts): more than 1,000 reads
        assert!(on.len() > 6_000, "{} outputs: too few reads to test", on.len());
        let (off, none) = outputs(true);
        assert_eq!(none, 0, "the certificate off decides no band");
        assert_eq!(on.len(), off.len(), "the same sites built");
        for (a, b) in on.iter().zip(&off) {
            assert_eq!(a, b, "case {} read {} {}", a.0, a.1, a.2);
        }
        assert!(on.len() > 4_000 && decided > 20_000, "{} outputs, {decided} bands decided by the certificate", on.len());
    }

    #[test]
    fn the_gate_changes_no_score_band_path_step_or_call() {
        // Random sites (X of every kind, items beside it as contexts, long deletions among them)
        // built, and their reads scored over both sets of the site's states and called, three
        // ways: the certificate behind its gate, the certificate on every band it certifies (the
        // gate off), and the programme alone (the certificate off). Each scoring's scores, bands,
        // paths, steps and their bytes, and each verdict, are the same three ways; the gate sends
        // bands to the programme, and the certificate decides bands behind it. The shift rule is
        // off (it has its own test), so the gate sees every narrow band: with the rule on, the
        // gate sees 8 bands at this seed, too few to test it. Each verdict is taken with V on and
        // with V off: V settles some reads before any programme runs.
        use crate::counting::judge::haplotypes::shared_work_tests::{built, need_case};
        use crate::shared::bam_utils::oracle::Lcg;
        let outputs = |cert_off: bool, gate_off: bool| {
            graph::WIDE_OFF.with(|c| c.set(true));
            graph::CERT_OFF.with(|c| c.set(cert_off));
            graph::GATE_OFF.with(|c| c.set(gate_off));
            graph::CERT_DECIDED.with(|c| c.set(0));
            graph::GATE_SENT.with(|c| c.set(0));
            let mut rng = Lcg::new(0x5eed_9a95);
            let mut out = Vec::new();
            for case in 0..60 {
                let (c, x, items, reads) = need_case(&mut rng);
                let Some(site) = built(&c, &x, &items, &reads, &[]) else { continue };
                for (i, read) in reads.iter().enumerate() {
                    let gr = site.graph_read(read);
                    for (k, graphs) in [site.first_graphs(), &site.graphs[..]].into_iter().enumerate() {
                        let s = graph::with_workspaces(graphs.len(), |wss| score_once(graphs, &gr, wss));
                        let scored = format!("{:?} {:?} {:?} {:?} {:?} {:?} {}", s.best, s.halves, s.rows, s.copies, s.reach, s.steps, s.heap_bytes());
                        out.push((case, i, format!("scored {k}"), scored));
                    }
                    for (what, verdict) in verdicts_v_on_and_off(&site, read) {
                        out.push((case, i, what, verdict));
                    }
                }
            }
            graph::WIDE_OFF.with(|c| c.set(false));
            graph::CERT_OFF.with(|c| c.set(false));
            graph::GATE_OFF.with(|c| c.set(false));
            (out, graph::CERT_DECIDED.with(|c| c.replace(0)), graph::GATE_SENT.with(|c| c.replace(0)))
        };
        graph::V_SETTLED.with(|c| c.set(0));
        let (gated, decided, sent) = outputs(false, false);
        let v_settled = graph::V_SETTLED.with(|c| c.replace(0));
        assert!(v_settled > 500, "{v_settled} first scorings settled by V in the first mode: too few to test its verdicts");
        // six outputs a read (two scorings, four verdicts): more than 1,000 reads
        assert!(gated.len() > 6_000, "{} outputs: too few reads to test", gated.len());
        let (all, _, none_sent) = outputs(false, true);
        let (programme, none_decided, _) = outputs(true, false);
        assert_eq!((none_sent, none_decided), (0, 0), "the gate off sends no band on; the certificate off decides none");
        assert_eq!((gated.len(), all.len()), (programme.len(), programme.len()), "the same sites built");
        for ((a, b), c) in gated.iter().zip(&all).zip(&programme) {
            assert_eq!(a, b, "gate on against off: case {} read {} {}", a.0, a.1, a.2);
            assert_eq!(a, c, "gate on against the programme: case {} read {} {}", a.0, a.1, a.2);
        }
        // the sites send few bands on (60 at this seed): enough to show the gate engages; the programme
        // alone (the certificate off) covers those bands' exactness on its own
        assert!(gated.len() > 4_000 && decided > 20_000 && sent > 40, "{} outputs, {decided} bands decided by the certificate, {sent} sent on by the gate", gated.len());
    }

    #[test]
    fn the_shift_rule_changes_no_score_band_path_step_or_call() {
        // Random sites (X of every kind, items beside it as contexts, long deletions among them)
        // built, and their reads scored over both sets of the site's states and called, three
        // ways: the certificate only on narrow bands the length changes near the read widen (the
        // build's way), the certificate on every narrow band (the rule off), and the programme
        // alone (the certificate off). Each scoring's scores, bands, paths, steps and their
        // bytes, and each verdict, are the same three ways; both kinds of band occur: the rule
        // sends bands no length change widens to the programme, and the certificate decides
        // widened bands. Each verdict is taken with V on and with V off: V settles some reads
        // before any programme runs.
        use crate::counting::judge::haplotypes::shared_work_tests::{built, need_case};
        use crate::shared::bam_utils::oracle::Lcg;
        let outputs = |cert_off: bool, wide_off: bool| {
            graph::CERT_OFF.with(|c| c.set(cert_off));
            graph::WIDE_OFF.with(|c| c.set(wide_off));
            graph::CERT_DECIDED.with(|c| c.set(0));
            graph::WIDE_SENT.with(|c| c.set(0));
            let mut rng = Lcg::new(0x5eed_a5f1);
            let mut out = Vec::new();
            for case in 0..60 {
                let (c, x, items, reads) = need_case(&mut rng);
                let Some(site) = built(&c, &x, &items, &reads, &[]) else { continue };
                for (i, read) in reads.iter().enumerate() {
                    let gr = site.graph_read(read);
                    for (k, graphs) in [site.first_graphs(), &site.graphs[..]].into_iter().enumerate() {
                        let s = graph::with_workspaces(graphs.len(), |wss| score_once(graphs, &gr, wss));
                        let scored = format!("{:?} {:?} {:?} {:?} {:?} {:?} {}", s.best, s.halves, s.rows, s.copies, s.reach, s.steps, s.heap_bytes());
                        out.push((case, i, format!("scored {k}"), scored));
                    }
                    for (what, verdict) in verdicts_v_on_and_off(&site, read) {
                        out.push((case, i, what, verdict));
                    }
                }
            }
            graph::CERT_OFF.with(|c| c.set(false));
            graph::WIDE_OFF.with(|c| c.set(false));
            (out, graph::CERT_DECIDED.with(|c| c.replace(0)), graph::WIDE_SENT.with(|c| c.replace(0)))
        };
        graph::V_SETTLED.with(|c| c.set(0));
        let (ruled, decided, sent) = outputs(false, false);
        let v_settled = graph::V_SETTLED.with(|c| c.replace(0));
        assert!(v_settled > 500, "{v_settled} first scorings settled by V in the first mode: too few to test its verdicts");
        // six outputs a read (two scorings, four verdicts): more than 1,000 reads
        assert!(ruled.len() > 6_000, "{} outputs: too few reads to test", ruled.len());
        let (every, every_decided, none_sent) = outputs(false, true);
        let (programme, none_decided, _) = outputs(true, false);
        assert_eq!((none_sent, none_decided), (0, 0), "the rule off sends no band on; the certificate off decides none");
        assert_eq!((ruled.len(), every.len()), (programme.len(), programme.len()), "the same sites built");
        for ((a, b), c) in ruled.iter().zip(&every).zip(&programme) {
            assert_eq!(a, b, "rule on against off: case {} read {} {}", a.0, a.1, a.2);
            assert_eq!(a, c, "rule on against the programme: case {} read {} {}", a.0, a.1, a.2);
        }
        assert!(
            ruled.len() > 4_000 && decided > 1_000 && sent > 1_000 && every_decided > decided,
            "{} outputs, {decided} bands decided by the certificate ({every_decided} with the rule off), {sent} sent on by the rule",
            ruled.len()
        );
    }

    #[test]
    fn v_changes_no_call_and_no_value_a_call_reads() {
        // Random sites (X of every kind, items beside it as contexts, long deletions among them)
        // built, and their reads (aligned through, clipped, masked, alike and nearly alike) scored
        // over the site's states and called, with V on and off. Each scoring keeps the programme's
        // best for REF and ALT and the paths and steps of states 0 and 1. Where V settles a read,
        // two values differ, and only trace lines read them: the verdict's best for OTHER (none
        // with V, -4 or less from the programme) and its fit trace (V gives every state the narrow
        // band). Everything else in the verdicts is the programme's. Where V does not settle, every
        // value is the programme's: OTHER's best, the other states' paths, the bands, the bytes.
        use crate::counting::judge::haplotypes::shared_work_tests::{built, need_case};
        use crate::shared::bam_utils::oracle::Lcg;
        struct Read {
            case: usize,
            i: usize,
            settled: bool,
            kept: String,
            rest: String,
            verdicts: [Verdict; 2],
        }
        let outputs = |off: bool| {
            graph::V_OFF.with(|c| c.set(off));
            graph::V_SETTLED.with(|c| c.set(0));
            let mut rng = Lcg::new(0x5eed_7a01);
            let (mut out, mut copied) = (Vec::new(), 0usize);
            for case in 0..200 {
                let (c, x, items, reads) = need_case(&mut rng);
                let Some(site) = built(&c, &x, &items, &reads, &[]) else { continue };
                for (i, read) in reads.iter().enumerate() {
                    let gr = site.graph_read(read);
                    let before = graph::V_SETTLED.with(std::cell::Cell::get);
                    let s = graph::with_workspaces(site.graphs.len(), |wss| score_states(&site, &gr, wss));
                    let settled = graph::V_SETTLED.with(std::cell::Cell::get) > before;
                    let (kept, rest) = v_compared(&s);
                    let two = s.rows.len().min(2);
                    // a settled read on the first graphs whose winner or loser runs through a copy
                    copied += usize::from(settled && s.over.is_none() && s.copies[..two].iter().any(|&c| c != 0));
                    let verdicts = [false, true].map(|ask_anchor| judge(&site, read, 20, ask_anchor));
                    out.push(Read { case, i, settled, kept, rest, verdicts });
                }
            }
            graph::V_OFF.with(|c| c.set(false));
            (out, graph::V_SETTLED.with(|c| c.replace(0)), copied)
        };
        let (on, settled, copied) = outputs(false);
        let (off, none, _) = outputs(true);
        assert_eq!(none, 0, "V off settles no read");
        assert_eq!(on.len(), off.len(), "the same sites built");
        let mut reads = 0;
        for (a, b) in on.iter().zip(&off) {
            let what = format!("case {} read {}", a.case, a.i);
            assert_eq!((a.case, a.i, b.settled), (b.case, b.i, false), "{what}: the same read, not settled with V off");
            assert_eq!(a.kept, b.kept, "{what}: REF's and ALT's best, and states 0 and 1's paths and steps");
            for (k, (va, vb)) in a.verdicts.iter().zip(&b.verdicts).enumerate() {
                assert_v_verdicts(a.settled, va, vb, &format!("{what}, verdict {k}"));
            }
            if a.settled {
                reads += 1;
            } else {
                assert_eq!(a.rest, b.rest, "{what}: OTHER's best, the other states' paths and steps, the bands and the bytes");
            }
        }
        eprintln!("{} reads, {reads} settled by V ({settled} scorings), {copied} of them through a copy", on.len());
        assert!(reads > 500 && settled > 500, "{} reads, {reads} settled by V ({settled} scorings): too few to test", on.len());
    }

    /// A read's scoring as V's compare reads it: REF's and ALT's best, and states 0 and 1's paths
    /// and steps (the values V writes, the programme's always); then the rest: OTHER's best, the
    /// other states' paths and steps, the bands and the bytes (the programme's where V did not
    /// settle the read).
    fn v_compared(s: &Scored) -> (String, String) {
        let two = s.rows.len().min(2);
        let kept = format!("{:?} {:?} {:?} {:?} {:?}", &s.best[..2], &s.rows[..two], &s.copies[..two], &s.reach[..two], &s.steps[..two]);
        let rest = format!("{:?} {:?} {:?} {:?} {:?} {:?} {}", s.best[2], &s.rows[two..], &s.copies[two..], &s.reach[two..], &s.steps[two..], s.halves, s.heap_bytes());
        (kept, rest)
    }

    /// A read's verdict with V on (`on`) against its verdict with V off (`off`). Where V settled
    /// the read, two values differ, and only trace lines read them: OTHER's best (none with V, -4
    /// or less from the programme) and the fit trace's count of states the full programme decided
    /// (V gives every state the narrow band). The rest is the programme's, the rest of the fit
    /// trace included. Where V did not settle the read, the whole verdict is.
    fn assert_v_verdicts(settled: bool, on: &Verdict, off: &Verdict, what: &str) {
        // a verdict without the two values V leaves out
        let read_by_calls = |v: &Verdict| format!("{:?}", Verdict { best: [v.best[0], v.best[1], None], fits: FitsTrace { full: 0, ..v.fits }, ..*v });
        if settled {
            assert_eq!(on.best[2], None, "{what}: OTHER's best with V");
            assert!(off.best[2].is_some_and(|s| s <= MISMATCH), "{what}: OTHER's best from the programme: {:?}", off.best[2]);
            assert_eq!(read_by_calls(on), read_by_calls(off), "{what}");
        } else {
            assert_eq!(format!("{on:?}"), format!("{off:?}"), "{what}");
        }
    }

    #[test]
    fn v_settles_only_where_its_conditions_hold() {
        // One built site and one read for each of V's conditions. V settles the read only where
        // they all hold, and the read's verdict is the programme's either way, less the two values
        // V leaves out where it settles ([`assert_v_verdicts`]). The values its scoring keeps for
        // REF and ALT are the programme's too, and so is the rest where V does not settle
        // ([`v_compared`]). Each case also names the conditions its read breaks, as V's own fields
        // show them: a read V does not settle is turned away for the reason it was built for, not
        // another.
        use crate::counting::judge::haplotypes::tests::contig;
        struct Case {
            name: &'static str,
            site: Site,
            read: ReadView,
            /// The conditions the read breaks; None where the case asserts only the verdicts.
            breaks: Option<&'static [&'static str]>,
        }
        let view = |seq: &[u8], quals: &[u8], at: i64| ReadView::new(seq, quals, at, &[Cigar::Match(seq.len() as u32)], (0, seq.len()), 20).unwrap();
        let q30 = |n: usize| vec![30u8; n];
        // an SNV A>G at 0-based 300 on a 600-base contig, and its ALT haplotype
        let c = contig(0x5eed_7a03, 300, b"A");
        let x = row(301, "A", "G");
        let h = applied(&c, &x);
        let snv = |c: &[u8]| site(c, &x, &[], 100);
        // REF's bases 250 to 350 with one base changed, and their qualities with one lowered
        let edited = |at: usize, base: u8| {
            let mut s = c[250..350].to_vec();
            s[at] = base;
            s
        };
        let lowered = |at: usize| {
            let mut q = q30(100);
            q[at] = 5;
            q
        };
        // the contig with one base changed
        let with = |at: usize, base: u8| {
            let mut r = c.clone();
            r[at] = base;
            r
        };
        // a C either side of the SNV: a read of its one base has one exact place
        let lone = contig(0x5eed_7a03, 299, b"CAC");
        // 140 bases of a 40-base period from 250: the bases 250 to 350 lie at 250 and at 290, each over the SNV
        let mut period = random_seq(40, 0x5eed_7a04);
        period[10] = b'A';
        let repeat = contig(0x5eed_7a03, 250, &(0..140).map(|i| period[i % 40]).collect::<Vec<u8>>());
        // the bases 250 to 350 again from 350, one of them changed: a second path of one mismatch, off the SNV
        let mut near = c.clone();
        near.copy_within(250..350, 350);
        near[420] = if near[420] == b'A' { b'C' } else { b'A' };
        // an MNV over the SNV's base and the next (Row::new takes a 0-based position, row(..) a
        // 1-based one)
        let mnv = Row::new(300, &c[300..302], &[b'G', if c[301] == b'A' { b'C' } else { b'A' }]);
        // a listed insertion of 30 bases after 0-based 390, 40 bases past the read's span: in its
        // reach but past the window its band widens for, so every state runs the full step alone
        let ins = Row::new(390, &c[390..391], &[&c[390..391], &random_seq(30, 0x5eed_7a05)[..]].concat());
        let far = site(&c, &x, std::slice::from_ref(&ins), 100);
        assert!(far.graph_read(&view(&c[250..350], &q30(100), 250)).full, "a listed insertion past the band: the read runs the full step alone");
        let cases = [
            Case { name: "the worked example: 100 bases spelling REF", site: snv(&c), read: view(&c[250..350], &q30(100), 250), breaks: Some(&[]) },
            Case { name: "the same read spelling ALT", site: snv(&c), read: view(&h[250..350], &q30(100), 250), breaks: Some(&[]) },
            Case { name: "a lead tie: the SNV at the read's first base", site: snv(&c), read: view(&c[300..400], &q30(100), 300), breaks: Some(&["a lead tie"]) },
            Case { name: "a tail tie: the SNV at the read's last base", site: snv(&c), read: view(&h[201..301], &q30(100), 201), breaks: Some(&["a tail tie"]) },
            Case { name: "a low-quality base at one end", site: snv(&c), read: view(&c[250..350], &lowered(0), 250), breaks: Some(&["masked bases outside the core"]) },
            Case { name: "a read of one base", site: snv(&lone), read: view(&lone[300..301], &q30(1), 300), breaks: Some(&["the loser's paths", "a lead tie"]) },
            Case { name: "the read twice in a repeat", site: snv(&repeat), read: view(&repeat[250..350], &q30(100), 250), breaks: Some(&["the winner's paths", "the loser's paths"]) },
            Case { name: "the loser with two paths of one mismatch", site: snv(&near), read: view(&near[250..350], &q30(100), 250), breaks: Some(&["the loser's paths"]) },
            Case { name: "placed 20 bases from its exact path", site: snv(&c), read: view(&c[250..350], &q30(100), 270), breaks: Some(&["off the narrow band"]) },
            Case { name: "an other base at the SNV", site: snv(&c), read: view(&edited(50, b'C'), &q30(100), 250), breaks: Some(&["neither exact", "the other bases exact"]) },
            Case { name: "a masked base at the SNV", site: snv(&c), read: view(&c[250..350], &lowered(50), 250), breaks: Some(&["REF and ALT exact", "the other bases exact"]) },
            Case { name: "an N in the reference under the read", site: snv(&with(280, b'N')), read: view(&c[250..350], &q30(100), 250), breaks: None },
            Case { name: "an R in the reference under the read, read as A", site: snv(&with(280, b'R')), read: view(&edited(30, b'A'), &q30(100), 250), breaks: Some(&["neither exact"]) },
            Case { name: "a read of 300 confident bases", site: site(&c, &x, &[], 300), read: view(&c[150..450], &q30(300), 150), breaks: Some(&["a core over 256 bases"]) },
            Case { name: "an MNV row", site: site(&c, &mnv, &[], 100), read: view(&c[250..350], &q30(100), 250), breaks: Some(&["not strict"]) },
            Case { name: "a listed insertion past the band: the full step alone", site: far, read: view(&c[250..350], &q30(100), 250), breaks: Some(&[]) },
        ];
        for case in &cases {
            let graphs = case.site.first_graphs();
            // the conditions the read breaks, as V's fields show them, and those fields
            let (broken, fields) = if case.site.v_strict(graphs) {
                let gs = [&graphs[0].graph, &graphs[1].graph, &graphs[2].graph, &graphs[3].graph];
                let mut v = graph::v_scan(gs, [graphs[1].share.kin, graphs[2].share.kin, graphs[3].share.kin], &case.site.graph_read(&case.read));
                let scanned = v.why == 0;
                let broken: Vec<&str> = [
                    ("not scanned", matches!(v.why, 1 | 3 | 4)),
                    ("a core over 256 bases", v.why == 2),
                    ("masked bases outside the core", v.flank),
                    ("REF and ALT exact", scanned && v.hit == [true, true]),
                    ("neither exact", scanned && v.hit == [false, false]),
                    ("the other bases exact", scanned && v.other),
                    ("the winner's paths", v.deep && v.winner_paths != 1),
                    ("the loser's paths", v.deep && v.loser_paths != 1),
                    ("a lead tie", v.deep && v.lead),
                    ("a tail tie", v.deep && v.tail),
                    ("off the narrow band", v.winner_paths == 1 && !v.flank && !v.in_band),
                ]
                .into_iter()
                .filter_map(|(what, broken)| broken.then_some(what))
                .collect();
                assert_eq!(broken.is_empty(), v.settles(), "{}: the conditions against V's own; {v:?}", case.name);
                // the fields, the winner's path by its length only
                let bases = std::mem::take(&mut v.path).len();
                (broken, format!("{v:?}, the winner's path {bases} bases"))
            } else {
                (vec!["not strict"], "V not asked".to_string())
            };
            if let Some(breaks) = case.breaks {
                assert_eq!(broken, breaks, "{}: the conditions the read breaks; {fields}", case.name);
            }
            // V on, then off; V_SETTLED read either side of the one call with V on
            let (mut settles, mut calls) = (Vec::new(), Vec::new());
            for ask_anchor in [false, true] {
                let what = format!("{}, asking the anchor {ask_anchor}", case.name);
                let before = graph::V_SETTLED.with(std::cell::Cell::get);
                let on = judge(&case.site, &case.read, 20, ask_anchor);
                let settled = graph::V_SETTLED.with(std::cell::Cell::get) > before;
                graph::V_OFF.with(|c| c.set(true));
                let off = judge(&case.site, &case.read, 20, ask_anchor);
                graph::V_OFF.with(|c| c.set(false));
                if let Some(breaks) = case.breaks {
                    assert_eq!(settled, breaks.is_empty(), "{what}: whether V settled; {fields}");
                }
                assert_v_verdicts(settled, &on, &off, &what);
                settles.push(settled);
                calls.push((on.call, off.call));
            }
            // The read's scoring with V on and off, outside the calls V_SETTLED is read around. Whether
            // V settled it is the first judge call's: each call scores the read afresh, alike.
            let gr = case.site.graph_read(&case.read);
            let scored = |off: bool| {
                graph::V_OFF.with(|c| c.set(off));
                let s = graph::with_workspaces(case.site.graphs.len(), |wss| score_states(&case.site, &gr, wss));
                graph::V_OFF.with(|c| c.set(false));
                v_compared(&s)
            };
            let ((kept_on, rest_on), (kept_off, rest_off)) = (scored(false), scored(true));
            assert_eq!(kept_on, kept_off, "{}: REF's and ALT's best, and states 0 and 1's paths and steps", case.name);
            if !settles[0] {
                assert_eq!(rest_on, rest_off, "{}: OTHER's best, the other states' paths and steps, the bands and the bytes", case.name);
            }
            eprintln!("{}: V settled {settles:?}; breaks {broken:?}; calls with V and without {calls:?}; REF's and ALT's values alike, the rest alike {}; {fields}", case.name, rest_on == rest_off);
        }
    }
}
