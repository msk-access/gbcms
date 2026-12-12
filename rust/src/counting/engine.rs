//! Counting engine: BAM/CRAM read classification → allele counts.
//!
//! Entry point: `count_bam_binned()` groups variants into genomic bins,
//! fetches each bin's reads once (the regions of the bin its rows read, or the
//! whole bin; see `count_bin_shared`), and classifies each read against all
//! variants in the bin via type-specific dispatchers (check_snp, check_mnp,
//! check_complex, check_insertion, check_deletion).
//!
//! ## Invariants maintained during counting
//!
//! - `any_alt = ad + partial_alt` (decomposed ALT counting)
//! - `any_alt >= ad` (partial_alt is non-negative)
//! - `DP >= RD + AD + partial_alt + n_count` (depth decomposition)
//! - N-base reads increment `n_count` but do NOT contribute to RD, AD,
//!   any_alt, or partial_alt (uninformative signal).
//!
//! ## Output: `BaseCounts`
//!
//! Each variant produces a `BaseCounts` struct with:
//! - Core: dp, rd, ad (read-level) + dpf, rdf, adf (fragment-level)
//! - Strand: dp_fwd/rev, rd_fwd/rev, ad_fwd/rev, rdf_fwd/rev, adf_fwd/rev
//! - Bias: sb_pval, sb_or, fsb_pval, fsb_or
//! - Diagnostic: any_alt, partial_alt, n_count (Phase 2/2b)
//! - RNA: sense_depth, antisense_depth, sense_strand_alt_count, splice_spanning_count
//! - Annotation: exon_boundary_dist (GTF-informed, RNA mode only)

use pyo3::prelude::*;
#[cfg(test)]
use rust_htslib::bam::record::Cigar;
use rust_htslib::bam::{self, Read, Record};
use std::collections::{HashMap, HashSet};

use crate::annotation::AnnotationIndex;
use crate::shared::stats::fisher_strand_bias;
use crate::types::{
    BaseCounts, Observation, Variant, OBS_ALLELE_ALT, OBS_ALLELE_N, OBS_ALLELE_OTHER,
    OBS_ALLELE_REF,
};

use rayon::prelude::*;

/// What one genomic bin produces: `(vi, counts)` pairs, the per-molecule rows for
/// those variants (empty unless observations were requested), and how many fetched
/// records the read filter dropped for having no bases (warned once per BAM).
/// Per bin: (variant index, counts) pairs, observations, and the identities of the
/// records dropped for having no bases / no base qualities. Overlapping bins fetch
/// a record more than once, so the identities are merged as sets: each record is
/// counted once in the per-BAM warning.
type BinOutput = (
    Vec<(usize, BaseCounts)>,
    Vec<Observation>,
    (HashSet<u64>, HashSet<u64>),
);

use anyhow::Result;
use log::{debug, info, trace, warn};
use bio::alignment::pairwise::Aligner;

use super::fragment::{FragmentEvidence, MoleculeClass, hash_qname, hash_molecule};
use super::alignment::{SW_GAP_EXTEND, SW_GAP_OPEN};
use super::variant_checks::{check_snp, check_mnp, check_complex, check_insertion, check_deletion, splice_skip_triage, reconstruct_span, MnpResult};
use bio::alignment::distance::levenshtein;
use super::utils::{find_read_pos, ref_end, soft_clips, ClassifyResult, ClassifyPhase, RunUntold};
use crate::shared::bam_utils::{lies_outside, outside, ReadCache, Reads};
use super::mfsd;
use super::rna;
use super::window::{self, AlleleKind};
use super::observed;
use super::carrier;
use super::judge;
use super::junction;
use super::order::{self, OutOfOrder};
use crate::shared::baq::apply_heuristic_baq;


// BAQ (Base Alignment Quality) heuristic now lives in shared::baq.
// See crate::shared::baq::apply_heuristic_baq for implementation details.


/// Compute the median of a u32 vector. Returns 0.0 for empty input.
///
/// Uses `sort_unstable()` for optimal performance (no allocation,
/// not a stable sort — fine for numeric values).
fn compute_median_u32(v: &mut [u32]) -> f64 {
    if v.is_empty() {
        return 0.0;
    }
    v.sort_unstable();
    let mid = v.len() / 2;
    if v.len().is_multiple_of(2) {
        (v[mid - 1] as f64 + v[mid] as f64) / 2.0
    } else {
        v[mid] as f64
    }
}


// ── Genomic Binning ──────────────────────────────────────────────────────
// Groups co-located variants into ~10kb bins so the binned engine can fetch
// each bin's reads once instead of once per variant. This reduces I/O
// overhead significantly when variants are clustered (e.g., MAF files with
// thousands of variants on the same gene).
//
// A bin spans at least BIN_WINDOW from its first variant; each variant added
// extends its end to that variant's REF span plus half a window, so close variants
// chain it further (a floor, never capped: every member's full read window must be
// fetched). It closes at a variant past its end or at BIN_MAX_VARIANTS. The C++
// GBCMS used --max_block_size=200 and --max_block_dist=10000.

/// Default bin window size in base pairs.
const BIN_WINDOW: i64 = 10_000;

/// Maximum number of variants per bin.
///
/// When exceeded, the bin is split to prevent O(V × R) blowup in the
/// shared-read classification loop. Matches the original C++ GBCMS default.
/// Not a CLI flag: an internal performance constant that does not affect output
/// (the binning-invariance tests vary it, with the window, through the
/// `bin_window` / `bin_max_variants` test arguments).
const BIN_MAX_VARIANTS: usize = 200;

/// Bases between two pieces of a bin's rows' reach below which they are fetched as one
/// region ([`fetch_regions`]). Each region costs an index query and a seek, and a
/// compressed block two regions share is inflated for each. Performance only: the rules read
/// the same records for any gap (a larger gap caches more records between the pieces, which
/// no rule reads; the per-bin DEBUG line and the per-BAM WARN counts can change with it).
const FETCH_GAP: i64 = 2_000;

/// The bin geometry for one call: the production constants unless a test passes
/// its own. Bin geometry is performance only, so tests vary it to check that
/// counts do not depend on it; a window or cap below 1 is rejected.
fn bin_geometry(bin_window: Option<i64>, bin_max_variants: Option<i64>) -> PyResult<(i64, usize)> {
    let window = bin_window.unwrap_or(BIN_WINDOW);
    let cap = bin_max_variants.unwrap_or(BIN_MAX_VARIANTS as i64);
    if window < 1 || cap < 1 {
        return Err(pyo3::exceptions::PyValueError::new_err(format!(
            "bin_window and bin_max_variants must be at least 1 (got {window}, {cap})"
        )));
    }
    Ok((window, cap as usize))
}

/// A genomic region containing one or more co-located variants.
///
/// The engine fetches reads once for the entire bin, then classifies
/// each read against all variants in the bin. Padding ensures that
/// reads overlapping bin boundaries are not missed.
#[derive(Debug)]
struct GenomicBin {
    /// BAM target ID (tid) for this chromosome.
    tid: u32,
    /// 0-based start coordinate of the bin (includes padding).
    start: i64,
    /// 0-based end coordinate of the bin (includes padding).
    end: i64,
    /// Indices into the original variant array.
    variant_indices: Vec<usize>,
}

/// Resolve a variant chromosome name to a BAM target id, tolerating contig-naming
/// differences between the variant source and the BAM (e.g. `chr1` vs `1`, `chrM` vs
/// `MT`) via `normalize_contig`. The exact name is tried first so the common (matching)
/// case stays O(1); the normalized scan of the header only runs on a miss. Returns
/// `None` only when no BAM contig matches even after normalization — i.e. the variant's
/// chromosome genuinely isn't in the BAM (a real mismatch worth surfacing, not silencing).
fn resolve_tid(bam_header: &bam::HeaderView, chrom: &str) -> Option<u32> {
    if let Some(t) = bam_header.tid(chrom.as_bytes()) {
        return Some(t);
    }
    let norm = crate::shared::contig::normalize_contig(chrom);
    (0..bam_header.target_count()).find(|&tid| {
        crate::shared::contig::normalize_contig(&String::from_utf8_lossy(bam_header.tid2name(tid)))
            == norm
    })
}

/// Build genomic bins from a list of variants.
///
/// Variants are grouped by chromosome and position into bins of at least
/// `BIN_WINDOW` (a floor that close variants chain past; see the module comment).
/// The algorithm is O(n) — a single pass over sorted variants. Bins are padded by
/// the widest member's read window, `max(5, repeat_span + 2)` (`window::pad_for_repeat_span`).
///
/// # Arguments
/// * `variants` — Variants (need not be sorted; sorting is internal)
/// * `bam_header` — BAM header for chromosome → tid lookup
/// * `window` — Bin window size in bp (production: `BIN_WINDOW`)
/// * `max_variants` — Variants per bin before a split (production: `BIN_MAX_VARIANTS`)
fn build_genomic_bins(
    variants: &[Variant],
    bam_header: &bam::HeaderView,
    window: i64,
    max_variants: usize,
) -> Vec<GenomicBin> {
    if variants.is_empty() {
        return Vec::new();
    }

    // Build index sorted by (chrom, pos) — we sort indices, not variants,
    // to preserve the original variant order for output.
    let mut sorted_indices: Vec<usize> = (0..variants.len()).collect();
    sorted_indices.sort_by(|&a, &b| {
        variants[a].chrom.cmp(&variants[b].chrom)
            .then(variants[a].pos.cmp(&variants[b].pos))
    });

    // A variant's reads can extend to `pos + ref_allele.len()` — the right
    // breakpoint of a deletion. The bin's fetch end must cover that for EVERY
    // variant in the bin, including the anchor; half a window of slack matches
    // the per-variant extension below. (Seeding the end at only
    // `bin_start + window` under-fetched a bin anchored by a deletion whose ref
    // span exceeds the window, dropping reads aligned past it.)
    let span_end = |idx: usize| -> i64 {
        (variants[idx].pos + variants[idx].ref_allele.len() as i64).saturating_add(window / 2)
    };

    let mut bins: Vec<GenomicBin> = Vec::new();
    let mut i = 0;

    while i < sorted_indices.len() {
        let first_idx = sorted_indices[i];
        let chrom = &variants[first_idx].chrom;
        let tid = match resolve_tid(bam_header, chrom) {
            Some(t) => t,
            None => {
                // Genuinely absent from the BAM (even after contig-name normalization):
                // warn ONCE per chromosome (variants are chrom-sorted) so a naming
                // mismatch surfaces instead of silently producing zero counts.
                warn!(
                    "Variant chromosome '{}' not found in the BAM header (checked with \
                     contig-name normalization); its variants will get zero counts. Likely a \
                     contig-naming mismatch between the variant file and the BAM.",
                    chrom
                );
                while i < sorted_indices.len() && &variants[sorted_indices[i]].chrom == chrom {
                    i += 1;
                }
                continue;
            }
        };

        let bin_start = variants[first_idx].pos;
        // Cover at least one window, but also the anchor variant's full ref span.
        let mut bin_end = bin_start.saturating_add(window).max(span_end(first_idx));
        let mut indices = vec![first_idx];
        let mut max_repeat_span: i64 = variants[first_idx].repeat_span as i64;

        // Extend bin while next variant is on same chrom and within window
        let mut j = i + 1;
        while j < sorted_indices.len() {
            let jdx = sorted_indices[j];
            if variants[jdx].chrom != *chrom {
                break;
            }
            if variants[jdx].pos >= bin_end {
                break;
            }
            // Enforce max variants per bin — split if exceeded
            if indices.len() >= max_variants {
                debug!(
                    "Bin split: {} variants reached the per-bin cap {} at {}:{}",
                    indices.len(), max_variants,
                    chrom, variants[jdx].pos + 1,
                );
                break;
            }
            indices.push(jdx);
            max_repeat_span = max_repeat_span.max(variants[jdx].repeat_span as i64);
            // Extend bin end to cover this variant's full ref span.
            bin_end = bin_end.max(span_end(jdx));
            j += 1;
        }

        // Pad by the widest member's read window (`window::read_window`), the
        // filter each variant applies to the cached reads, and hold every member's
        // guard window (`window::guard_window`), the reads its guard may read.
        let padding = window::pad_for_repeat_span(max_repeat_span);
        let guards = indices.iter().map(|&k| window::guard_window(&variants[k]));
        let (g_lo, g_hi) = guards.fold((i64::MAX, i64::MIN), |(lo, hi), (a, b)| (lo.min(a), hi.max(b)));
        bins.push(GenomicBin {
            tid,
            start: (bin_start - padding).max(0).min(g_lo),
            end: bin_end.saturating_add(padding).max(g_hi),
            variant_indices: indices,
        });

        i = j;
    }

    info!(
        "Built {} genomic bins from {} variants (window={}bp)",
        bins.len(),
        variants.len(),
        window,
    );

    bins
}

/// How a bin's reads are fetched ([`count_bin_shared`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum BinFetch {
    /// The regions of the bin its rows read ([`fetch_regions`]), one at a time.
    Regions,
    /// The whole bin at once.
    Whole,
}

impl BinFetch {
    /// The fetch for the alignment file at `path`: by regions where htslib finds the file
    /// BGZF-compressed (BAM), whose index gives each region its own blocks; whole for any
    /// other (CRAM, whose containers would be decoded again for each region they hold, until
    /// a CRAM run is timed), or where the file cannot be tested.
    fn for_file(path: &str) -> Self {
        if rust_htslib::bgzf::is_bgzip(path).unwrap_or(false) {
            Self::Regions
        } else {
            Self::Whole
        }
    }
}

/// Every genome interval the rules read of a bin's cache for the row `v` (a member, or a
/// member's decomposed twin), as one interval (their hull):
/// - its read window: the counts, the tolerance scan, the judge's site, the guard's placed
///   reads, the RNA clip edges, per-transcript counts and ASJD;
/// - its guard window: the reads the guard reads placed apart from the event;
/// - the observed-allele scan ([`observed::scan_reach`]);
/// - the exact-carrier guard's main and indel tallies ([`carrier::guard_tally_reach`]);
/// - the junction guard's two walks ([`junction::guard_reach`]).
///
/// Each comes from the function its rule takes its own interval from, a function of the row
/// and its prepared reference, never of a read, so a fetch holding the reach holds every read
/// a rule of the row reads, by construction.
fn row_reach(v: &Variant) -> (i64, i64) {
    let [main_tally, indel_tally] = carrier::guard_tally_reach(v);
    [window::read_window(v), window::guard_window(v), observed::scan_reach(v)]
        .into_iter()
        .chain(main_tally)
        .chain(indel_tally)
        .chain(junction::guard_reach(v).into_iter().flatten())
        .fold((i64::MAX, i64::MIN), |(lo, hi), (a, b)| (lo.min(a), hi.max(b)))
}

/// The regions of `bin` its fetch reads: for each member and its decomposed twin, its reach
/// ([`row_reach`]) cut to the bin (a reach outside the bin becomes the bin's base nearest it:
/// a read meeting both meets that base), sorted, and merged where they overlap or lie within
/// [`FETCH_GAP`] bases of each other. Sorted, disjoint, each inside the bin, at least one.
fn fetch_regions(bin: &GenomicBin, variants: &[Variant], decomposed: &[Option<Variant>]) -> Vec<(i64, i64)> {
    let mut pieces: Vec<(i64, i64)> = bin
        .variant_indices
        .iter()
        .flat_map(|&k| std::iter::once(&variants[k]).chain(decomposed[k].as_ref()))
        .map(|v| {
            let (lo, hi) = row_reach(v);
            let start = lo.clamp(bin.start, bin.end - 1);
            (start, hi.clamp(bin.start + 1, bin.end).max(start + 1))
        })
        .collect();
    pieces.sort_unstable();
    let mut regions: Vec<(i64, i64)> = Vec::with_capacity(pieces.len());
    for (lo, hi) in pieces {
        match regions.last_mut() {
            Some(last) if lo <= last.1.saturating_add(FETCH_GAP) => last.1 = last.1.max(hi),
            _ => regions.push((lo, hi)),
        }
    }
    regions
}

/// Reads the records of `regions` (sorted, disjoint) on contig `tid`, one region at a time,
/// each with the sort-order checks ([`order::read_fetch`]: htslib's region reader, the one a
/// whole bin's fetch uses), handing each record that meets them to `each` once, in file order.
/// A record a region returns that starts before the end of the region before it meets that
/// region too, which returned it already: it is dropped. Where a check sees records out of
/// coordinate order (in one region's records, or in what its wide read reads past it), the
/// result is the order error ([`OutOfOrder`]), and `each` has had only a part of the records.
fn read_regions(bam: &mut bam::IndexedReader, tid: u32, regions: &[(i64, i64)], each: &mut dyn FnMut(Record)) -> Result<()> {
    let mut region_before_end = i64::MIN;
    for &(lo, hi) in regions {
        order::read_fetch(bam, tid, (lo, hi), &mut |record: Record| {
            if record.pos() >= region_before_end {
                each(record);
            }
        })?;
        region_before_end = hi;
    }
    Ok(())
}

/// A bin's reads as its fetch keeps them: the records passing the universal filters and the
/// MAPQ rule, each clipped to its fragment, in fetch order; the counts of what the filters
/// dropped (the bin's DEBUG line); and the identities of the records stored without bases or
/// without base qualities (the per-BAM warnings).
#[derive(Default)]
struct BinReads {
    cache: Vec<Record>,
    mapq_filtered: u64,
    filter_counts: crate::shared::filters::FilterCounts,
    no_bases: HashSet<u64>,
    no_quals: HashSet<u64>,
}

impl BinReads {
    /// Keeps `record` when it passes, as the bin's cache keeps it (each record's own steps:
    /// they read nothing but the record).
    fn take(&mut self, record: Record, read_filter: &crate::shared::filters::ReadFilter, mode: &str, min_mapq: u8) {
        // Universal flag filters (delegated to shared::filters::ReadFilter).
        let (no_bases_before, no_quals_before) = (self.filter_counts.no_bases, self.filter_counts.no_quals);
        if !read_filter.passes(&record, &mut self.filter_counts) {
            if self.filter_counts.no_bases != no_bases_before {
                self.no_bases.insert(record_identity(&record));
            } else if self.filter_counts.no_quals != no_quals_before {
                self.no_quals.insert(record_identity(&record));
            }
            return;
        }

        // MAPQ filter: DNA mode uses simple threshold, RNA mode uses NH rescue.
        // NOTE: strandedness is NOT filtered here — gene_strand varies per variant.
        // NOTE: MAPQ=0 reads are KEPT in the cache for MQ0 tracking in Phase 1.
        //       They are counted per-variant (only for overlapping reads) then
        //       skipped for classification, matching GATK MappingQualityZero
        //       behavior where MQ0 is tracked BEFORE the MAPQ filter.
        if mode == "rna" {
            // In RNA mode, MAPQ=0 reads are rescued by NH:i:1 tag.
            // is_valid_rna_alignment handles this: returns true for MAPQ≥threshold
            // OR for MAPQ<threshold with NH:i:1. So MAPQ=0+NH:i:1 stays in cache.
            // Only filter reads that truly fail RNA validation (MAPQ<threshold AND NH>1).
            if record.mapq() > 0 && !rna::is_valid_rna_alignment(&record, min_mapq) {
                self.mapq_filtered += 1;
                return;
            }
            // MAPQ=0 reads: keep in cache for MQ0 tracking; will be handled in Phase 1
            if record.mapq() == 0 && !rna::is_valid_rna_alignment(&record, min_mapq) {
                // Still keep in cache — MQ0 tracking needs them
                // Phase 1 will count them and then skip classification
            }
        } else if record.mapq() < min_mapq && record.mapq() > 0 {
            // DNA mode: filter reads with 0 < MAPQ < min_mapq.
            // MAPQ=0 reads are KEPT for MQ0 tracking in Phase 1.
            self.mapq_filtered += 1;
            return;
        }

        // A read ends at its fragment end: read-through bases past it are adapter,
        // hard-clipped here, as if trimmed, so that no rule sees them as bases or reach.
        let Some(record) = crate::shared::bam_utils::clip_to_fragment(record) else {
            trace!("clip_to_fragment: no aligned base inside the fragment");
            return;
        };
        self.cache.push(record);
    }
}


/// Alignment backend selection for Phase 3 fallback classification.
///
/// Controls which algorithm is used when variant-type-specific checkers
/// (SNP, Ins, Del, MNP, Complex) need to fall back to haplotype-level
/// alignment for ambiguous reads.
///
/// Selectable via `--alignment-backend` CLI flag; `pairhmm` is the default at every layer.
///
/// There is deliberately **no `Default` impl**. The backend materially changes indel calls
/// (measured: 5 of 104 molecule calls differ on real ACCESS deletions), so every entry point
/// states its choice rather than inheriting one silently. A `#[default]` here previously
/// still named `SmithWaterman` long after `pairhmm` became the real default everywhere else.
#[derive(Clone, Debug, PartialEq)]
pub enum AlignmentBackend {
    /// Smith-Waterman with affine gap penalties. The default through v2.8.0; kept as an
    /// explicit opt-in for backend comparison and for callers wanting the cheaper classifier.
    /// Score-margin classification: (alt_score - ref_score) > 0 → ALT.
    SmithWaterman,
    /// PairHMM with BQ-aware emissions — **the default since v3.0.0**. WFA edit-distance
    /// triage (`wfa_router`) runs in front of it and resolves clear-cut reads directly;
    /// only ambiguous reads reach the full model. WFA is not a separate backend.
    /// LLR classification: log P(read|ALT) - log P(read|REF) > threshold → ALT.
    PairHMM {
        /// Log-likelihood ratio threshold for confident calls (default: 2.3 ≈ 10:1 odds).
        llr_threshold: f64,
        /// Gap-open probability (linear scale, default: 1e-4).
        gap_open: f64,
        /// Gap-extend probability (linear scale, default: 0.1).
        gap_extend: f64,
        /// Gap-open probability for repeat regions (linear scale, default: 1e-2).
        gap_open_repeat: f64,
        /// Gap-extend probability for repeat regions (linear scale, default: 0.5).
        gap_extend_repeat: f64,
    },
}

impl AlignmentBackend {
    /// PairHMM backend with the CLI's default parameters, for tests. In
    /// production the Python layer passes the parameters to `count_bam_binned()`.
    #[cfg(test)]
    pub fn pairhmm_default() -> Self {
        AlignmentBackend::PairHMM {
            llr_threshold: 2.3,
            gap_open: 1e-4,
            gap_extend: 0.1,
            gap_open_repeat: 1e-2,
            gap_extend_repeat: 0.5,
        }
    }
}

/// Parse the `alignment_backend` token, rejecting anything unrecognized.
///
/// Deliberately strict. This previously fell back to Smith-Waterman on any unmatched string,
/// so a typo or wrong casing (`"PairHMM"`, `"smith-waterman"`, `"pairhm"`) silently computed
/// with the other classifier and returned plausible-looking counts. The backends genuinely
/// disagree on ambiguous indels, so that failure was invisible and wrong rather than loud.
/// Mirrors the `strandedness` parse in the same call path, which has always erred loudly.
///
/// Accepts exactly the tokens the CLI enum can emit: `sw`, `hmm`, `pairhmm`.
fn parse_alignment_backend(
    token: &str,
    llr_threshold: f64,
    gap_open: f64,
    gap_extend: f64,
    gap_open_repeat: f64,
    gap_extend_repeat: f64,
) -> PyResult<AlignmentBackend> {
    match token {
        "hmm" | "pairhmm" => Ok(AlignmentBackend::PairHMM {
            llr_threshold,
            gap_open,
            gap_extend,
            gap_open_repeat,
            gap_extend_repeat,
        }),
        "sw" => Ok(AlignmentBackend::SmithWaterman),
        other => Err(PyErr::new::<pyo3::exceptions::PyValueError, _>(format!(
            "unknown alignment_backend {other:?}; expected \"pairhmm\" (alias \"hmm\") or \"sw\""
        ))),
    }
}


/// Bin-centric parallel BAM counting: groups variants into ~10kb genomic bins,
/// fetches reads once per bin, then classifies each read against every variant in
/// the bin. Bin geometry is performance only; counts never depend on it (the
/// binning-invariance tests vary it).
///
/// Shared implementation behind `count_bam_binned` (counts only) and
/// `count_bam_binned_observations` (counts + per-molecule rows). Both public entry
/// points delegate here, so the export cannot drift from the counts. `emit_obs=false`
/// allocates nothing and returns an empty observation Vec (invariant 3: output-aware,
/// no compute-then-discard).
#[allow(clippy::too_many_arguments)]
fn count_bam_binned_core(
    py: Python<'_>,
    emit_obs: bool,
    observations_path: Option<&str>,
    bam_path: String,
    mut variants: Vec<Variant>,
    mut decomposed: Vec<Option<Variant>>,
    min_mapq: u8,
    min_baseq: u8,
    filter_duplicates: bool,
    filter_secondary: bool,
    filter_supplementary: bool,
    filter_qc_failed: bool,
    filter_improper_pair: bool,
    filter_indel: bool,
    threads: usize,
    fragment_qual_threshold: u8,
    sibling_variants: Vec<Vec<Variant>>,
    alignment_backend: &str,
    hmm_llr_threshold: f64,
    hmm_gap_open: f64,
    hmm_gap_extend: f64,
    hmm_gap_open_repeat: f64,
    hmm_gap_extend_repeat: f64,
    apply_baq: bool,
    umi_tag: Option<&str>,
    mode: &str,
    enforce_strandedness: bool,
    strandedness: &str,
    mfsd: bool,
    rna_editing_db: Option<&str>,
    gtf_path: Option<&str>,
    reference_fasta: Option<&str>,
    library_type: &str,
    bin_window: Option<i64>,
    bin_max_variants: Option<i64>,
    warn_per_bam: bool,
    read_judge: &str,
) -> PyResult<(Vec<BaseCounts>, Vec<Observation>)> {
    // For this call, a trace!() or debug!() the Python loggers would drop builds nothing.
    let _log_cap = crate::CountingLogCap::new(py);
    let (window, max_variants) = bin_geometry(bin_window, bin_max_variants)?;
    // The decomposed and sibling lists run parallel to the variants: a shorter
    // one is padded (no twin, no siblings), a longer one is a caller error, never
    // silently cut.
    for (name, len) in [("decomposed", decomposed.len()), ("sibling_variants", sibling_variants.len())] {
        if len > variants.len() {
            return Err(pyo3::exceptions::PyValueError::new_err(format!(
                "{name} has {len} entries for {} variants: it must run parallel to them",
                variants.len(),
            )));
        }
    }
    decomposed.resize_with(variants.len(), || None);
    let mut sibling_variants = sibling_variants;
    sibling_variants.resize_with(variants.len(), Vec::new);
    let read_judge = judge::parse_read_judge(read_judge).map_err(pyo3::exceptions::PyValueError::new_err)?;
    if read_judge == judge::ReadJudge::Haplotype && mode == "rna" {
        // Until spliced reads are judged on the reference spliced along their junctions,
        // RNA would count every spliced read as depth only: refused, never silent.
        return Err(pyo3::exceptions::PyValueError::new_err(
            "read_judge \"sequence\" does not judge spliced reads yet: RNA mode needs read_judge \"rules\"",
        ));
    }
    if read_judge == judge::ReadJudge::Haplotype && reference_fasta.is_none() {
        return Err(pyo3::exceptions::PyValueError::new_err(
            "read_judge \"sequence\" needs reference_fasta: each row's candidate sequences are read from it",
        ));
    }
    if read_judge == judge::ReadJudge::Haplotype {
        // A row prepared for the rules lists none of the rows in its reach: the judge would
        // weigh its reads against too few candidate sequences, silently. Refused, whole-input
        // (before any bin), so no bin geometry can change it.
        let unrecorded: Vec<&Variant> =
            variants.iter().chain(decomposed.iter().flatten()).filter(|v| v.reach_unrecorded).collect();
        if let Some(first) = unrecorded.first() {
            return Err(pyo3::exceptions::PyValueError::new_err(format!(
                "read_judge \"sequence\" refuses {} row(s) prepared for the rules (first: {}:{} {}>{}): \
                 preparation records the rows within a read's reach the judge weighs each read against \
                 only when told the judge; prepare them with read_judge \"sequence\", or count them with \
                 read_judge \"rules\"",
                unrecorded.len(),
                first.chrom,
                first.pos + 1,
                first.ref_allele,
                first.alt_allele,
            )));
        }
    }
    // Rows prep routed to the sequence judge under the rules (an SNV row beside a listed
    // indel or delins: RJ-25, 2026-11-03). The judge reads each row's candidate sequences
    // from the reference and does not judge spliced reads; where it cannot, the rows are
    // counted by the rules, said once, never silently.
    let routed = variants.iter().chain(decomposed.iter().flatten()).filter(|v| v.judge_routed).count();
    let routing = routed > 0 && read_judge == judge::ReadJudge::Rules && mode != "rna" && reference_fasta.is_some();
    if routed > 0 && read_judge == judge::ReadJudge::Rules && !routing {
        warn!(
            "{routed} SNV row(s) beside a listed indel or delins would be counted by the sequence judge, but {}: \
             they are counted by the rules",
            if mode == "rna" { "RNA mode does not judge spliced reads yet" } else { "no reference_fasta is given" },
        );
    }
    if read_judge == judge::ReadJudge::Rules && !routing {
        variants.iter_mut().chain(decomposed.iter_mut().flatten()).for_each(|v| v.judge_routed = false);
    }
    let backend = parse_alignment_backend(
        alignment_backend,
        hmm_llr_threshold,
        hmm_gap_open,
        hmm_gap_extend,
        hmm_gap_open_repeat,
        hmm_gap_extend_repeat,
    )?;

    // ── Load RNA editing site database (if provided) ──
    // Loaded ONCE per run (a process cache keyed by the name and the file), then shared across all
    // bins/threads and across the run's later counting calls via Arc.
    // DB-only strategy: flag = True only when the variant matches a REDIportal edit.
    // No DB = no editing flags (no pattern-matching guessing). Each entry carries the
    // catalogued (chrom, 0-based pos, ref base, edited base) so the flag can require
    // the variant's substitution to match, not merely its position.
    let editing_sites: Option<std::sync::Arc<rna::EditingSites>> = match rna_editing_db {
        Some(path) => {
            let (sites, reused) = rna::build_rna_editing_set_shared(path)
                .map_err(|e| pyo3::exceptions::PyRuntimeError::new_err(
                    format!("Failed to load RNA editing DB: {}", e)
                ))?;
            if reused {
                info!("Reusing {} RNA editing sites loaded earlier in this run from {}", sites.len(), path);
            } else {
                info!("Loaded {} RNA editing sites from {}", sites.len(), path);
            }
            Some(sites)
        }
        None => None,
    };

    // ── Build GTF annotation index (if GTF provided, RNA mode only) ──
    // Parsed ONCE per run for each chromosome set (a process cache keyed by the name, the file and
    // the chromosomes), then shared across all bins/threads and the run's later calls via Arc.
    // Only builds for chromosomes that have variants (variant-guided streaming).
    let annotation: Option<std::sync::Arc<AnnotationIndex>> = match (mode, gtf_path) {
        ("rna", Some(path)) => {
            let variant_chroms: HashSet<String> = variants.iter()
                .map(|v| crate::shared::contig::normalize_contig(&v.chrom))
                .collect();
            let (annot, reused) = crate::annotation::parse_gtf_shared(path, &variant_chroms).map_err(|e| pyo3::exceptions::PyRuntimeError::new_err(
                format!("Failed to load GTF annotation: {}", e)
            ))?;
            if reused {
                info!(
                    "GTF annotation: reusing the index parsed earlier in this run from {} — {} exons, \
                     {} transcripts, {} chromosomes",
                    path, annot.n_exons(), annot.n_transcripts(), annot.n_chromosomes(),
                );
            } else {
                info!(
                    "GTF annotation: built index from {} — {} exons, {} transcripts, {} chromosomes",
                    path, annot.n_exons(), annot.n_transcripts(), annot.n_chromosomes(),
                );
            }
            Some(annot)
        }
        ("rna", None) => {
            debug!("GTF annotation: no GTF provided, annotation features disabled");
            None
        }
        _ => None,  // DNA mode: no annotation, no log noise
    };

    // Resolve each variant's gene strand from the annotation, so RNA strandedness
    // enforcement and sense/antisense partitioning have a strand to act on. The
    // engine reads `variant.gene_strand` per read; without this it stays None,
    // every read is treated as sense, and `enforce_strandedness` is a silent no-op.
    // Only fill when absent, so a strand supplied upstream is never overwritten.
    if let Some(ref annot) = annotation {
        let mut resolved = 0usize;
        for v in variants.iter_mut() {
            if v.gene_strand.is_none() {
                let key = crate::shared::contig::normalize_contig(&v.chrom);
                if let Some(strand) = annot.strand_at(&key, v.pos) {
                    v.gene_strand = Some(strand);
                    resolved += 1;
                }
            }
        }
        debug!(
            "Resolved gene strand from the annotation for {}/{} variants",
            resolved, variants.len(),
        );
    }
    // A decomposed twin shares its original's contig and position, so it takes
    // the same strand (resolved above or supplied upstream); without it the twin
    // counts antisense reads the original excludes wherever it wins the dual-count.
    for (v, twin) in variants.iter().zip(decomposed.iter_mut()) {
        if let Some(twin) = twin {
            if twin.gene_strand.is_none() {
                twin.gene_strand = v.gene_strand;
            }
        }
    }
    // Strandedness enforcement needs a gene strand per variant; variants left
    // without one (no GTF, an intergenic locus, genes of both strands over it, or
    // a GTF/variant contig mismatch) pass every read as sense. Say so once, naming
    // them, instead of enforcing nothing while the run banner claims
    // enforce_strandedness=true.
    if enforce_strandedness {
        let unresolved: Vec<&Variant> = variants.iter().filter(|v| v.gene_strand.is_none()).collect();
        if !unresolved.is_empty() {
            const NAMED: usize = 10;
            let named: Vec<String> = unresolved
                .iter()
                .take(NAMED)
                .map(|v| format!("{}:{} {}>{}", v.chrom, v.pos + 1, v.ref_allele, v.alt_allele))
                .collect();
            warn!(
                "--enforce-strandedness: {}/{} variants have no gene strand ({}) — \
                 strandedness is NOT enforced for them and antisense reads are counted: {}{}",
                unresolved.len(),
                variants.len(),
                if annotation.is_some() {
                    "no transcript spans the locus, transcripts of both strands do, or contig naming mismatch"
                } else {
                    "no --gtf provided"
                },
                named.join(", "),
                if unresolved.len() > NAMED { format!(" and {} more", unresolved.len() - NAMED) } else { String::new() },
            );
        }
    }

    // Store FASTA path for thread-local readers (used by ASJD motif classification)
    let fasta_path_owned: Option<String> = reference_fasta.map(|p| p.to_string());

    // Convert library_type string to boolean for amplicon mode.
    // In amplicon mode, R1/R2 hash to separate "fragments" (no consensus).
    let amplicon_mode = library_type == "amplicon";

    // Parse the RNA library strand protocol (loud error on an unknown token). Amplicon
    // libraries are not stranded, so force Unstranded there — reads must not be folded
    // under a protocol that doesn't apply (matches the CLI auto-disabling
    // --enforce-strandedness for amplicon).
    let strandedness = rna::Strandedness::from_protocol(strandedness)
        .map_err(PyErr::new::<pyo3::exceptions::PyValueError, _>)?;
    let strandedness = if amplicon_mode {
        rna::Strandedness::Unstranded
    } else {
        strandedness
    };

    if mode == "rna" {
        info!(
            "count_bam_binned: {} variants, apply_baq={}, umi_tag={:?}, backend={:?}, \
             rna_editing_db={}, gtf={}, library_type={}, strandedness={:?}, threads={}",
            variants.len(), apply_baq, umi_tag, alignment_backend,
            rna_editing_db.unwrap_or("none"),
            gtf_path.unwrap_or("none"),
            library_type,
            strandedness,
            threads,
        );
    } else {
        info!(
            "count_bam_binned: {} variants, apply_baq={}, umi_tag={:?}, backend={:?}, mfsd={}, threads={}",
            variants.len(), apply_baq, umi_tag, alignment_backend, mfsd, threads,
        );
    }
    warn_degraded_variants(&variants);

    // Build genomic bins using a temporary BAM/CRAM reader for header access
    let mut header_reader = bam::IndexedReader::from_path(&bam_path).map_err(|e| {
        pyo3::exceptions::PyRuntimeError::new_err(format!("Failed to open BAM/CRAM: {}", e))
    })?;
    // Set CRAM reference for header decoding (safe no-op for BAM)
    if let Some(ref fasta) = fasta_path_owned {
        header_reader.set_reference(fasta).map_err(|e| {
            pyo3::exceptions::PyRuntimeError::new_err(
                format!("Failed to set CRAM reference: {}", e)
            )
        })?;
    }
    // Sort-order check (c) (see `order`): the first records of the file, once per count call
    // and before any bin. It reads the whole input, so no bin geometry changes it. Check (d)
    // and the wide read run on each bin's fetch (`count_bin_shared`).
    order::check_order_prefix(&bam_path, fasta_path_owned.as_deref())
        .map_err(|o| pyo3::exceptions::PyRuntimeError::new_err(format!("{bam_path}: {o}")))?;
    let bins = build_genomic_bins(&variants, header_reader.header(), window, max_variants);
    // A BAM's bins are read by the regions their rows read; a CRAM's whole.
    let fetch = BinFetch::for_file(&bam_path);

    let n = variants.len();

    // Kept for the post-run UMI-tag check (bam_path moves into the workers).
    let bam_label = bam_path.clone();

    // Parse UMI tag for thread-local use
    let umi_tag_owned: Option<[u8; 2]> = umi_tag.and_then(|tag| {
        let bytes = tag.as_bytes();
        if bytes.len() == 2 {
            Some([bytes[0], bytes[1]])
        } else {
            log::warn!("UMI tag '{}' is not 2 characters, ignoring", tag);
            None
        }
    });

    // Configure thread pool. `--threads` is the TOTAL budget for this process; all
    // bin-level parallelism stays within it (see shared::resolve_thread_budget).
    let threads = crate::shared::resolve_thread_budget(threads);
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .map_err(|e| PyErr::new::<pyo3::exceptions::PyRuntimeError, _>(
            format!("Failed to build thread pool: {}", e)
        ))?;

    // Result array: one BaseCounts per variant, initialized to default
    let mut all_counts: Vec<BaseCounts> = (0..n).map(|_| BaseCounts::default()).collect();
    // With mFSD on, every row starts as a variant with no fragments: NaN means, LLR
    // and KS statistic. A row the bins never reach (its contig is absent from the
    // BAM) keeps that state, so it reads as "no test" and stays out of the BH family
    // below; the 0.0 defaults would pass for a test with p = 0 and deflate every
    // real variant's q-value. Counted rows overwrite it.
    if mfsd {
        for (c, v) in all_counts.iter_mut().zip(variants.iter()) {
            compute_mfsd_stats(c, Vec::new(), Vec::new(), Vec::new(), Vec::new(), v);
        }
    }

    // The Parquet rows echo (chrom, pos, ref, alt) so the file is self-describing — a bare
    // variant_index means nothing once the data outlives the call. `variants` is moved into
    // the rayon closure below, so keep the loci here. One small clone per call, not per row,
    // and only when a path was actually requested.
    let obs_loci: Option<Vec<Variant>> = if emit_obs && observations_path.is_some() {
        Some(variants.clone())
    } else {
        None
    };

    // Process bins in parallel, each bin fetching its reads once
    #[allow(clippy::type_complexity)]
    let bin_results: Result<BinOutput, anyhow::Error> = py.detach(move || {
        pool.install(|| {
            bins.par_iter()
                .map_init(
                    || {
                        let bam_reader = (|| -> Result<bam::IndexedReader, anyhow::Error> {
                            let mut reader = bam::IndexedReader::from_path(&bam_path).map_err(|e| {
                                anyhow::anyhow!("Failed to open BAM/CRAM: {}", e)
                            })?;
                            // CRAM files require a reference FASTA for decoding.
                            // set_reference() is a safe no-op for BAM files.
                            if let Some(ref fasta) = fasta_path_owned {
                                reader.set_reference(fasta).map_err(|e| {
                                    anyhow::anyhow!("Failed to set CRAM reference: {}", e)
                                })?;
                            }
                            // The file that the wide read opens again after a read error
                            // that only it met (see `order::read_fetch`).
                            order::reads_on_this_thread(&bam_path, fasta_path_owned.as_deref());
                            Ok(reader)
                        })();
                        // Thread-local FASTA reader for splice motif classification
                        // (opened whenever a FASTA path is provided)
                        let fasta_reader: Option<bio::io::fasta::IndexedReader<std::fs::File>> =
                            fasta_path_owned.as_ref().and_then(|path| {
                                bio::io::fasta::IndexedReader::from_file(path).ok()
                            });
                        // RNA: a cached reader for the far exon of a spliced read's
                        // junctions (the exact-carrier rule reads across them); under the
                        // haplotype judge, in either mode, the reader its windows come
                        // from. A worker that cannot open it fails the run: judging its
                        // bins differently from the others' would be silent.
                        let reads_reference = mode == "rna" || read_judge == judge::ReadJudge::Haplotype || routing;
                        let far_reference: Result<Option<crate::normalize::fasta::CachedFasta>, String> =
                            match (reads_reference, fasta_path_owned.as_deref()) {
                                (true, Some(path)) => crate::normalize::fasta::CachedFasta::open(path)
                                    .map(Some)
                                    .ok_or_else(|| format!("cannot open the reference FASTA {path}")),
                                _ => Ok(None),
                            };
                        (bam_reader, fasta_reader, far_reference)
                    },
                    |(bam_result, fasta_reader, far_reference), bin| {
                        let bam = match bam_result {
                            Ok(b) => b,
                            Err(e) => return Err(anyhow::anyhow!("BAM init failed: {}", e)),
                        };
                        let far_reference = match far_reference {
                            Ok(r) => r.as_ref(),
                            Err(e) => return Err(anyhow::anyhow!("reference init failed: {}", e)),
                        };

                        debug!(
                            "Processing bin tid={} {}-{} ({} variants)",
                            bin.tid, bin.start, bin.end,
                            bin.variant_indices.len(),
                        );

                        // ── Shared-read optimization ──
                        // One fetch per bin (its regions, or the whole bin); reads
                        // shared across all variants via count_bin_shared.
                        #[allow(clippy::needless_question_mark)]
                        Ok(count_bin_shared(
                            bam,
                            bin,
                            fetch,
                            &variants,
                            &decomposed,
                            &sibling_variants,
                            min_mapq,
                            min_baseq,
                            filter_duplicates,
                            filter_secondary,
                            filter_supplementary,
                            filter_qc_failed,
                            filter_improper_pair,
                            filter_indel,
                            fragment_qual_threshold,
                            &backend,
                            read_judge,
                            apply_baq,
                            umi_tag_owned,
                            mode,
                            enforce_strandedness,
                            strandedness,
                            mfsd,
                            &editing_sites,
                            &annotation,
                            fasta_reader,
                            far_reference,
                            amplicon_mode,
                            emit_obs,
                        )?)
                    },
                )
                // Each bin owns its Vecs; they are concatenated here. A shared `&mut`
                // sink cannot cross the rayon closure, and a Mutex would serialize the
                // hot deep-coverage bins — so per-bin ownership + merge is the shape.
                // (`bins.par_iter()` is indexed, so this reduce splits contiguously and
                // joins adjacent results: bin ORDER is preserved. The nondeterminism the
                // sort below fixes comes from `HashMap` iteration *within* a variant, not
                // from here.)
                .try_reduce(
                    || (Vec::new(), Vec::new(), (HashSet::new(), HashSet::new())),
                    |mut acc: BinOutput, batch| {
                        acc.0.extend(batch.0);
                        acc.1.extend(batch.1);
                        acc.2 .0.extend(batch.2 .0);
                        acc.2 .1.extend(batch.2 .1);
                        Ok(acc)
                    },
                )
        })
    });

    // Scatter results back to variant-order array
    match bin_results {
        Ok((pairs, mut observations, (no_bases, no_quals))) => {
            for (vi, counts) in pairs {
                all_counts[vi] = counts;
            }

            // Which rule decided the pass's depth reads, once per BAM (logs only).
            let mut t = crate::types::DecisionTally::default();
            for c in &all_counts {
                t.add(&c.decisions);
            }
            let sw: u64 = all_counts.iter().map(|c| c.sw_fallback_reads as u64).sum();
            info!(
                "{}: depth reads by deciding rule over {} variant(s): withdrawn as uninformative \
                 {} REF, {} ALT ({} unjudged); ALT kept by its bases {}; exact-carrier rule {} \
                 judged, {} fell back; junction judge {}; sibling guards {} REF excluded, {} ALT \
                 claimed; clip admissions {}; mate's call {}; SW fallback {}",
                bam_label, all_counts.len(), t.ref_withdrawn, t.alt_withdrawn, t.alt_unjudged,
                t.alt_by_bases, t.carrier_judged, t.carrier_fallback, t.junction_judged, t.sibling_ref_excluded,
                t.sibling_alt_claimed, t.clip_admitted, t.mate_told, sw,
            );

            // Records stored without bases (SEQ '*') show no allele, so the read
            // filter drops them. Say so once per BAM: a BAM stripped of its sequences
            // would otherwise count nothing with no word above DEBUG. Each record is
            // counted once, however many overlapping bins fetched it. A second pass
            // over the same BAM (the --rescue-mnp recount) runs with warn_per_bam off,
            // so the main pass's warnings stand for the BAM.
            if warn_per_bam && !no_bases.is_empty() {
                warn!(
                    "{}: skipped {} record(s) stored without bases (SEQ '*'); they show no \
                     allele and are not counted",
                    bam_label, no_bases.len(),
                );
            }
            if warn_per_bam && !no_quals.is_empty() {
                warn!(
                    "{}: skipped {} record(s) stored without base qualities (QUAL '*'); their \
                     bases have no stated quality and are not counted",
                    bam_label, no_quals.len(),
                );
            }

            // A requested UMI tag that no processed read carries means fragment
            // grouping silently fell back to QNAME for this BAM. Counts are
            // unaffected (QNAME grouping is the no-UMI behaviour), and mixed
            // tagged/untagged workflows are legitimate — so warn, don't fail.
            if let (Some(tag), Some(tag_bytes)) = (umi_tag, umi_tag_owned) {
                let tagged: u64 = all_counts.iter().map(|c| c.umi_tagged_reads as u64).sum();
                let depth: u64 = all_counts.iter().map(|c| c.dp as u64).sum();
                if warn_per_bam && tagged == 0 && depth > 0 {
                    warn!(
                        "--umi-tag {}: no processed read in {} carries the {} tag; fragment \
                         grouping fell back to read names (QNAME) for this BAM",
                        tag, bam_label, String::from_utf8_lossy(&tag_bytes),
                    );
                }
            }

            // Deterministic observation order. `HashMap<u64, FragmentEvidence>` iteration
            // inside each variant is nondeterministic (RandomState), and it does not affect
            // counts — those are order-invariant sums — so comparing counts never shows it.
            // Sorting by the join key makes the emitted rows reproducible run-to-run
            // (verified on real BAMs across 1/4/8 threads).
            if emit_obs {
                observations.sort_by_key(|o| (o.variant_index, o.molecule_hash));
            }

            // At-scale path: stream the rows to Parquet from here rather than returning
            // them. A panel- or genome-wide run yields 10^6–10^7 observations, where the
            // FFI materialization (10^7 PyObjects, roughly doubled peak RSS) — not the
            // counting — is the bottleneck. Same reasoning as `write_fsd_parquet`.
            // The returned Vec is then emptied, so the caller never pays that cost.
            if let (Some(path), Some(loci)) = (observations_path, obs_loci.as_ref()) {
                crate::counting::parquet_writer::write_observations_parquet(
                    path,
                    &observations,
                    loci,
                )?;
                observations.clear();
                observations.shrink_to_fit();
            }

            // ── BH-FDR correction for ASJD p-values ──
            // Requires all p-values simultaneously, so must run after all bins
            // are processed. Only runs in RNA mode with annotation present.
            // Correct ONLY over variants with a real ASJD test (junction
            // reads present). Non-junction variants keep the default asjd_pval and
            // would pad the family — inflating n and distorting the FDR — the same
            // bug fixed for the mFSD alt-vs-REF correction. Filtering on junction-read
            // presence also subsumes the old `p < 1.0` data guard.
            if mode == "rna" {
                let asjd_valid: Vec<usize> = all_counts
                    .iter()
                    .enumerate()
                    .filter(|(_, c)| c.asjd_n_alt_junc + c.asjd_n_ref_junc > 0)
                    .map(|(i, _)| i)
                    .collect();
                let corrected = crate::shared::stats::benjamini_hochberg_family(
                    |i| all_counts[i].asjd_pval,
                    &asjd_valid,
                );
                for (i, q) in &corrected {
                    all_counts[*i].asjd_qval = *q;
                }
                if !corrected.is_empty() {
                    debug!(
                        "ASJD BH-FDR: corrected {} ASJD p-values (over real tests)",
                        corrected.len(),
                    );
                }
            }

            // ── BH-FDR correction for the mFSD alt-vs-REF KS p-values ──
            // This p-value drives the report's LEANS-SOMATIC class, so correct
            // it for multiplicity across the sample. BH runs ONLY over variants whose
            // KS test actually RAN — a variant with too few fragments returns
            // (D = NaN, p = 1.0) from ks_test, so the *D-statistic* (not the p-value)
            // marks a real test. Filtering on the D-stat avoids padding the family
            // with no-test variants (which would inflate n and over-correct);
            // a genuine D=0 test legitimately keeps its p=1.0.
            //
            // When `--mfsd` is off, mFSD was never computed so the KS fields sit at
            // their BaseCounts default (0.0, not NaN). The `mfsd &&` guard keeps the family
            // empty in that case — otherwise every variant would be treated as a real test
            // and BH-corrected over default p-values.
            let mfsd_valid: Vec<usize> = all_counts
                .iter()
                .enumerate()
                .filter(|(_, c)| mfsd && !c.mfsd_ks_alt_ref.is_nan())
                .map(|(i, _)| i)
                .collect();
            let corrected = crate::shared::stats::benjamini_hochberg_family(
                |i| all_counts[i].mfsd_pval_alt_ref,
                &mfsd_valid,
            );
            for (i, q) in &corrected {
                all_counts[*i].mfsd_qval_alt_ref = *q;
            }
            if !corrected.is_empty() {
                debug!(
                    "mFSD BH-FDR: corrected {} mFSD alt-vs-REF p-values",
                    corrected.len(),
                );
            }

            Ok((all_counts, observations))
        }
        // The order error names the file, as check (c) does at open. Every other error is as
        // it was.
        Err(e) => Err(PyErr::new::<pyo3::exceptions::PyRuntimeError, _>(match e.downcast_ref::<OutOfOrder>() {
            Some(o) => format!("{bam_label}: {o}"),
            None => format!("{}", e),
        })),
    }
}

/// Bin-centric parallel BAM counting with BAQ and UMI support.
///
/// Returns `list[BaseCounts]`, one per variant in input order. Delegates to
/// `count_bam_binned_core` with observations off. For per-molecule rows use
/// `count_bam_binned_observations`. `bin_window` / `bin_max_variants` are test
/// arguments (production passes neither): counts must not depend on them.
#[allow(clippy::too_many_arguments)]
#[pyfunction]
#[pyo3(signature = (bam_path, variants, decomposed, min_mapq, min_baseq, filter_duplicates, filter_secondary, filter_supplementary, filter_qc_failed, filter_improper_pair, filter_indel, threads, fragment_qual_threshold=10, sibling_variants=Vec::new(), alignment_backend="pairhmm", hmm_llr_threshold=2.3, hmm_gap_open=1e-4, hmm_gap_extend=0.1, hmm_gap_open_repeat=1e-2, hmm_gap_extend_repeat=0.5, apply_baq=false, umi_tag=None, mode="dna", enforce_strandedness=false, strandedness="reverse", mfsd=false, rna_editing_db=None, gtf_path=None, reference_fasta=None, library_type="capture", bin_window=None, bin_max_variants=None, warn_per_bam=true, read_judge="rules"))]
pub fn count_bam_binned(
    py: Python<'_>,
    bam_path: String,
    variants: Vec<Variant>,
    decomposed: Vec<Option<Variant>>,
    min_mapq: u8,
    min_baseq: u8,
    filter_duplicates: bool,
    filter_secondary: bool,
    filter_supplementary: bool,
    filter_qc_failed: bool,
    filter_improper_pair: bool,
    filter_indel: bool,
    threads: usize,
    fragment_qual_threshold: u8,
    sibling_variants: Vec<Vec<Variant>>,
    alignment_backend: &str,
    hmm_llr_threshold: f64,
    hmm_gap_open: f64,
    hmm_gap_extend: f64,
    hmm_gap_open_repeat: f64,
    hmm_gap_extend_repeat: f64,
    apply_baq: bool,
    umi_tag: Option<&str>,
    mode: &str,
    enforce_strandedness: bool,
    strandedness: &str,
    mfsd: bool,
    rna_editing_db: Option<&str>,
    gtf_path: Option<&str>,
    reference_fasta: Option<&str>,
    library_type: &str,
    bin_window: Option<i64>,
    bin_max_variants: Option<i64>,
    warn_per_bam: bool,
    read_judge: &str,
) -> PyResult<Vec<BaseCounts>> {
    let (counts, _observations) = count_bam_binned_core(
        py, false, None, bam_path, variants, decomposed, min_mapq, min_baseq, filter_duplicates,
        filter_secondary, filter_supplementary, filter_qc_failed, filter_improper_pair,
        filter_indel, threads, fragment_qual_threshold, sibling_variants, alignment_backend,
        hmm_llr_threshold, hmm_gap_open, hmm_gap_extend, hmm_gap_open_repeat,
        hmm_gap_extend_repeat, apply_baq, umi_tag, mode, enforce_strandedness, strandedness,
        mfsd, rna_editing_db, gtf_path, reference_fasta, library_type,
        bin_window, bin_max_variants, warn_per_bam, read_judge,
    )?;
    Ok(counts)
}

/// Same counting as `count_bam_binned`, plus the per-molecule allele calls it normally
/// aggregates away — returned as `(list[BaseCounts], list[Observation])` from one pass.
///
/// One `Observation` per fragment per variant, carrying the molecule identity, the resolved
/// allele, and its best supporting base quality. The same molecule seen at two variants in
/// this call shares a `molecule_hash`, which is what lets a caller link alleles across loci;
/// gbcms does no such linking itself. Rows are sorted by `(variant_index, molecule_hash)`,
/// so output is deterministic despite parallel bin processing.
///
/// Counts are byte-identical to `count_bam_binned` — same core, same classifier.
#[allow(clippy::too_many_arguments)]
#[pyfunction]
#[pyo3(signature = (bam_path, variants, decomposed, min_mapq, min_baseq, filter_duplicates, filter_secondary, filter_supplementary, filter_qc_failed, filter_improper_pair, filter_indel, threads, fragment_qual_threshold=10, sibling_variants=Vec::new(), alignment_backend="pairhmm", hmm_llr_threshold=2.3, hmm_gap_open=1e-4, hmm_gap_extend=0.1, hmm_gap_open_repeat=1e-2, hmm_gap_extend_repeat=0.5, apply_baq=false, umi_tag=None, mode="dna", enforce_strandedness=false, strandedness="reverse", mfsd=false, rna_editing_db=None, gtf_path=None, reference_fasta=None, library_type="capture", observations_path=None, bin_window=None, bin_max_variants=None, read_judge="rules"))]
pub fn count_bam_binned_observations(
    py: Python<'_>,
    bam_path: String,
    variants: Vec<Variant>,
    decomposed: Vec<Option<Variant>>,
    min_mapq: u8,
    min_baseq: u8,
    filter_duplicates: bool,
    filter_secondary: bool,
    filter_supplementary: bool,
    filter_qc_failed: bool,
    filter_improper_pair: bool,
    filter_indel: bool,
    threads: usize,
    fragment_qual_threshold: u8,
    sibling_variants: Vec<Vec<Variant>>,
    alignment_backend: &str,
    hmm_llr_threshold: f64,
    hmm_gap_open: f64,
    hmm_gap_extend: f64,
    hmm_gap_open_repeat: f64,
    hmm_gap_extend_repeat: f64,
    apply_baq: bool,
    umi_tag: Option<&str>,
    mode: &str,
    enforce_strandedness: bool,
    strandedness: &str,
    mfsd: bool,
    rna_editing_db: Option<&str>,
    gtf_path: Option<&str>,
    reference_fasta: Option<&str>,
    library_type: &str,
    observations_path: Option<&str>,
    bin_window: Option<i64>,
    bin_max_variants: Option<i64>,
    read_judge: &str,
) -> PyResult<(Vec<BaseCounts>, Vec<Observation>)> {
    count_bam_binned_core(
        py, true, observations_path, bam_path, variants, decomposed, min_mapq, min_baseq, filter_duplicates,
        filter_secondary, filter_supplementary, filter_qc_failed, filter_improper_pair,
        filter_indel, threads, fragment_qual_threshold, sibling_variants, alignment_backend,
        hmm_llr_threshold, hmm_gap_open, hmm_gap_extend, hmm_gap_open_repeat,
        hmm_gap_extend_repeat, apply_baq, umi_tag, mode, enforce_strandedness, strandedness,
        mfsd, rna_editing_db, gtf_path, reference_fasta, library_type,
        bin_window, bin_max_variants, true, read_judge,
    )
}

// ── Shared-Read Bin Processing ─────────────────────────────────────────────
//
// A port of the original C++ GBCMS block-processing architecture.
// Instead of calling bam.fetch() per variant, we fetch once for the bin (the
// regions of it its rows read) and share the read buffer across all variants. This eliminates
// redundant I/O for co-located variants.
//
// Architecture:
//   Phase 0: One fetch per bin: the regions of the bin its rows read (BAM), or the
//            whole bin (CRAM) → apply universal filters → store passing reads in the
//            read cache (`ReadCache`: each read's CIGAR decoded once, and running
//            bounds on the reads' starts and ends)
//   Phase 1: For each variant, iterate the run of cached reads its window can
//            meet and classify (allele check, fragment tracking, QC metrics);
//            each rule walks the run for its own interval and keeps its own test
//
// The original C++ GBCMS used:
//   my_bam_reader.SetRegion(block_start, block_end);
//   vector<BamAlignment> bam_vec;       // ← our Vec<Record>
//   while(GetNextAlignment(al)) { bam_vec.push_back(al); }
//   for (variant in block) { baseCountSNP(variant, bam_vec, ...); }

/// Process all variants in a genomic bin using a shared read cache.
///
/// Fetches the bin's reads once, applies universal filters, then classifies each
/// read against each variant in the bin (the shared-read optimization).
///
/// # The fetch
///
/// With `fetch` [`BinFetch::Regions`] the bin's reads are read from its regions
/// ([`fetch_regions`]): each member's and twin's reach ([`row_reach`]) cut to the bin,
/// merged. With [`BinFetch::Whole`] (CRAM) the bin is one region. Each region is read with
/// the sort-order checks ([`read_regions`], [`order::read_fetch`]); a record starting before
/// the end of the region before is dropped. Where a check sees records out of coordinate
/// order, the bin stops with the order error ([`OutOfOrder`]) before any row is counted. On
/// a coordinate-sorted file no check fires, and `order::read_fetch` hands on the records of
/// the region's own fetch (htslib's region reader, the code a whole bin's fetch runs), in
/// the same order. For a coordinate-sorted file read through its own index, the cache is
/// then the whole bin's cache restricted to the records the rows can read, in the same
/// order, so every output field is the one the whole bin gives:
///
/// 1. *Every record a rule reads is fetched.* A rule of row `r` reads a cached record
///    only where the record's clipped span `[pos, ref_end)` meets the rule's interval `I`
///    (`pos < hi`, `ref_end > lo`: each rule's own test, `ReadCache`'s lemma). The clip
///    to the fragment moves a start right and an end left, and for a mapped record (the
///    read filter drops the others) htslib's end is the larger of `ref_end` and `pos + 1`,
///    so the record's span as htslib reads it meets `I`, which
///    lies inside the row's reach `H` (by construction, [`row_reach`]). The record is in
///    the whole bin's cache, so that span meets the bin `B` too. Where `H` meets `B`,
///    three intervals meeting pairwise share a point (Helly, in one dimension): the span
///    meets `H ∩ B`, a piece of one region, and that region's fetch returns it (htslib's
///    overlap rule, the same code as the whole bin's). Where `H` lies wholly beside `B`,
///    the span reaches from `H` into `B`, so it holds the base of `B` nearest `H`, the
///    piece taken for it.
/// 2. *Each record once, in the whole bin's order.* Regions are sorted and disjoint. A
///    record region `k` returns meets it; where it starts before the end of region
///    `k - 1`, it ends past the start of region `k`, which is at or past that end, so it
///    meets region `k - 1`, which returned it: the drop removes exactly the records
///    returned before, and keeps each record at the first region it meets. Records kept
///    at region `k` start at or past the end of region `k - 1`; those kept before start
///    before it. In a coordinate-sorted file that is file order, the order of the whole
///    bin's fetch. The checks see disorder in what they read; they do not prove that a file
///    is sorted (see `order`).
/// 3. *The same records, steps and order.* Each record's steps before the cache (the read
///    filter, the MAPQ rule, the clip to the fragment) read only that record, so the cache
///    holds the same clipped records, in order, less those that meet no region (no rule reads
///    them, by point 1). Each rule walks
///    its run of the cache and keeps its own test, so it reads the same records in the same
///    order: every count, observation, size and floating-point sum is the same. This rests
///    on no bin geometry (it does not need binning invariance): the bin is today's.
///
/// No interval depends on a read: each comes from the row and its prepared reference
/// (the read and guard windows, the observed-allele core, the guard's grown event and
/// windows, the junction windows). What can change is only what is read and never used:
/// the DEBUG line's counts, the per-BAM counts of records stored without bases or
/// qualities, `--trace` filter and clip lines, and a corrupt record outside every row's
/// reach, which is no longer handed on (the wide read can read such a record past a
/// region's end as a check only: its contig and start, never its CIGAR). With two corrupt records, one outside every reach and
/// one inside a region, the run still stops, but at the second in file order (where the
/// whole bin stopped at the first), possibly with another error from another place. In a debug
/// build each rule's interval is checked against the regions fetched
/// ([`ReadCache::fetched_from`]).
///
/// # Arguments
///
/// * `bam` — Indexed BAM reader (mutable for fetch)
/// * `bin` — Genomic bin with variant indices
/// * `fetch` — Whether the bin is read by its regions or whole
/// * `variants` — All variants (bin.variant_indices indexes into this)
/// * `decomposed` — Parallel array of decomposed variants for dual-counting
/// * `sibling_variants` — Per-variant sibling arrays for multi-allelic guard
/// * All filter/config params — as passed to `count_bam_binned`
///
/// # Returns
///
/// Vec of (variant_index, BaseCounts) pairs for scatter-back into results.
///
/// # Errors
///
/// Returns error if BAM fetch fails or record reading fails, or the order error
/// ([`OutOfOrder`]) where a sort-order check sees records out of coordinate order.
/// No silent failures — all I/O errors are propagated.
#[allow(clippy::too_many_arguments)]
fn count_bin_shared(
    bam: &mut bam::IndexedReader,
    bin: &GenomicBin,
    fetch: BinFetch,
    variants: &[Variant],
    decomposed: &[Option<Variant>],
    sibling_variants: &[Vec<Variant>],
    min_mapq: u8,
    min_baseq: u8,
    filter_duplicates: bool,
    filter_secondary: bool,
    filter_supplementary: bool,
    filter_qc_failed: bool,
    filter_improper_pair: bool,
    filter_indel: bool,
    fragment_qual_threshold: u8,
    backend: &AlignmentBackend,
    read_judge: judge::ReadJudge,
    apply_baq: bool,
    umi_tag: Option<[u8; 2]>,
    mode: &str,
    enforce_strandedness: bool,
    strandedness: rna::Strandedness,
    mfsd: bool,
    editing_sites: &Option<std::sync::Arc<rna::EditingSites>>,
    annotation: &Option<std::sync::Arc<AnnotationIndex>>,
    fasta_reader: &mut Option<bio::io::fasta::IndexedReader<std::fs::File>>,
    far_reference: Option<&crate::normalize::fasta::CachedFasta>,
    amplicon_mode: bool,
    emit_obs: bool,
) -> Result<BinOutput> {

    // ══════════════════════════════════════════════════════════════════════
    // PHASE 0: One fetch + universal filtering → read cache
    // ══════════════════════════════════════════════════════════════════════
    //
    // Universal filters are applied ONCE here. Per-variant filters
    // (strandedness, anchor overlap) are applied in Phase 1 because they
    // depend on variant-specific properties (gene_strand, variant.pos).

    // Construct ReadFilter from the boolean params passed in.
    let read_filter = crate::shared::filters::ReadFilter {
        filter_duplicates,
        filter_secondary,
        filter_supplementary,
        filter_qc_failed,
        filter_improper_pair,
        filter_indel,
    };
    let mut kept = BinReads::default();
    // The regions of the bin its rows read (a BAM), or the whole bin (a CRAM), one region at a
    // time, each with the sort-order checks (`order::read_fetch`). Check (d) reads every record
    // that a region's fetch returns, also the records that the filters drop. Where a region
    // does not reach the contig's end, its fetch is the wide read. Where a check sees records
    // out of coordinate order, the bin stops with the order error before any row is counted.
    let regions = match fetch {
        BinFetch::Regions => fetch_regions(bin, variants, decomposed),
        BinFetch::Whole => vec![(bin.start, bin.end)],
    };
    read_regions(bam, bin.tid, &regions, &mut |r| kept.take(r, &read_filter, mode, min_mapq))?;
    let BinReads { cache: read_cache, mapq_filtered, filter_counts, no_bases: no_bases_seen, no_quals: no_quals_seen } = kept;

    debug!(
        "Bin tid={} {}-{}: {} reads cached ({} filtered: dup={} sec={} supp={} qc={} pair={} indel={} no_bases={} unmapped={} no_quals={} mapq={})",
        bin.tid, bin.start, bin.end, read_cache.len(),
        filter_counts.total() + mapq_filtered,
        filter_counts.duplicates, filter_counts.secondary, filter_counts.supplementary,
        filter_counts.qc_failed, filter_counts.improper_pair, filter_counts.indel,
        filter_counts.no_bases, filter_counts.unmapped, filter_counts.no_quals, mapq_filtered,
    );
    // Each record's CIGAR decoded once, and the bounds that give each rule the run of
    // the cache its interval can meet: a rule walks that run, in cache order, and keeps
    // its own test on every record of it.
    let read_cache = ReadCache::new(read_cache).fetched_from((bin.start, bin.end), regions);

    // ══════════════════════════════════════════════════════════════════════
    // PHASE 1: Per-variant classification from cached reads
    // ══════════════════════════════════════════════════════════════════════
    //
    // For each variant (and its decomposed twin), iterate the read cache and
    // classify each read. Per-variant filters (strandedness, anchor overlap) are
    // applied here.

    let mut results = Vec::with_capacity(bin.variant_indices.len());
    let mut bin_observations: Vec<Observation> = Vec::new();

    for &vi in &bin.variant_indices {
        let variant = &variants[vi];
        let siblings = &sibling_variants[vi];
        // How the exact-carrier rule reads past a read's aligned blocks: in RNA a
        // soft clip reaching an exon edge or junction end is not evidence, and a
        // spliced read continues into its next exon.
        let edges = carrier::ClipEdges::new(|| clip_edges(variant, &read_cache, annotation));
        let spliced = carrier::SplicedCache::default();
        // A change recurring beside a complex event is masked in the exact-carrier
        // windows, and one the ALT reads alone carry names their larger allele; the
        // other alleles of the ALT's length at the locus (the co-annotated siblings and
        // those the reads spell) are what a read must tell the ALT from, and those of
        // REF's length what it must tell REF from. Found from the
        // reads the counts read, on first use, for the main and per-transcript counts
        // alike. The decomposed form is another allele: it finds its own, beside the
        // same siblings.
        let cache = &read_cache;
        let rna_edges = (mode == "rna").then_some(&edges);
        // The judge that counts a row: the call's, or the sequence judge for a row prep routed
        // to it under the rules (RJ-25, 2026-11-03), or the rules for a row whose run ends the
        // reference with no base past it (RJ-36: both paths count it alike, and say so).
        let judge_of = |v: &Variant| {
            if v.judge_routed {
                judge::ReadJudge::Haplotype
            } else if read_judge == judge::ReadJudge::Haplotype && carrier::judge_defers(v) {
                judge::ReadJudge::Rules
            } else {
                read_judge
            }
        };
        let guard_of = |v| {
            carrier::CarrierGuard::new(move || {
                let counted = |r: &Record| counted_read(r, v, mode, enforce_strandedness, strandedness, min_mapq);
                if junction::judges(v) {
                    // The presence test of another unit count reads the reads as the classifiers
                    // do: heuristic BAQ where it applies, and in RNA a clip reaching an exon edge
                    // left out (one quality contract).
                    let use_baq = baq_applies(apply_baq, boundary_distance(v, annotation));
                    let spare = if use_baq { baq_own_span(v, false) } else { None };
                    junction::guard_read_as(cache, v, &counted, min_baseq, siblings, &|r: &Record| {
                        Some((effective_quals(r, use_baq, spare), carrier::readable_with(r, rna_edges)?))
                    })
                } else if judge_of(v) == judge::ReadJudge::Haplotype {
                    // the sequence judge also takes the alleles written past the masks
                    carrier::guard_for_judge(cache, v, &counted, min_baseq, siblings)
                } else {
                    carrier::guard_for(cache, v, &counted, min_baseq, siblings)
                }
            })
        };
        // The substitutions a variant's reads share are no errors: found from the
        // reads the counts read, at the qualities they read them, on first use.
        let tolerance_of = |v| {
            carrier::Tolerance::new(v, move |each: &mut dyn FnMut(&Record, &[u8])| {
                let use_baq = baq_applies(apply_baq, boundary_distance(v, annotation));
                let spare = if use_baq { baq_own_span(v, true) } else { None };
                let counted = |r: &Record| counted_read(r, v, mode, enforce_strandedness, strandedness, min_mapq);
                tolerance_reads(cache, v, use_baq, spare, &counted, each);
            })
        };
        // Under the haplotype judge, the variant's haplotypes: from its window of the
        // reference, its rows within reach, its guard and the reads the counts read (as
        // the guard finds them), on first use, for the main and per-transcript counts and
        // ASJD alike. The decomposed form has its own.
        let haplotypes_of = |v| {
            row_haplotypes(cache, v, far_reference, apply_baq, annotation, min_baseq, move |r: &Record| {
                counted_read(r, v, mode, enforce_strandedness, strandedness, min_mapq)
            })
        };
        let judged = judge_of(variant) == judge::ReadJudge::Haplotype;
        let guard = guard_of(variant);
        let tolerance = tolerance_of(variant);
        let haplotypes = judged.then(|| haplotypes_of(variant));
        let rules = if mode == "rna" {
            carrier::ReadRules {
                clip_edges: Some(&edges),
                reference: far_reference,
                spliced: Some(&spliced),
                guard: Some(&guard),
                tolerance: Some(&tolerance),
                judge: judge_of(variant),
                haplotypes: haplotypes.as_ref(),
            }
        } else {
            carrier::ReadRules {
                guard: Some(&guard),
                tolerance: Some(&tolerance),
                judge: judge_of(variant),
                haplotypes: haplotypes.as_ref(),
                ..carrier::ReadRules::DNA
            }
        };

        let (counts_orig, obs_orig, told) = count_variant_with_mates(
            &read_cache, variant, siblings,
            min_mapq, min_baseq,
            filter_improper_pair, filter_indel,
            fragment_qual_threshold, backend,
            apply_baq, umi_tag, mode, enforce_strandedness, strandedness, mfsd,
            editing_sites, annotation, amplicon_mode,
            emit_obs, vi as u32, &rules,
        )?;

        // Dual-count for decomposed variants: run the same classification
        // against the decomposed variant form and take the higher ALT count.
        //
        // Observations follow the SAME arbitration as the counts. A decomposed variant
        // runs the classifier twice, so keeping both sets would emit two contradictory
        // allele calls per molecule (including the losing allele form) — and the counts
        // would stay right while the export was wrong. Only the winner's rows survive.
        let (mut final_counts, final_obs) = if let Some(ref decomp) = decomposed[vi] {
            let decomp_guard = guard_of(decomp);
            let decomp_tolerance = tolerance_of(decomp);
            let decomp_haplotypes = judged.then(|| haplotypes_of(decomp));
            let decomp_rules = carrier::ReadRules {
                guard: Some(&decomp_guard),
                tolerance: Some(&decomp_tolerance),
                haplotypes: decomp_haplotypes.as_ref(),
                ..rules
            };
            let (counts_decomp, obs_decomp) = count_variant_from_cache(
                &read_cache, decomp, siblings,
                min_mapq, min_baseq,
                filter_improper_pair, filter_indel,
                fragment_qual_threshold, backend,
                apply_baq, umi_tag, mode, enforce_strandedness, strandedness, mfsd,
                editing_sites, annotation, amplicon_mode,
                emit_obs, vi as u32, &decomp_rules,
            )?;

            if counts_decomp.ad > counts_orig.ad {
                (
                    BaseCounts {
                        used_decomposed: true,
                        ..counts_decomp
                    },
                    obs_decomp,
                )
            } else {
                (counts_orig, obs_orig)
            }
        } else {
            (counts_orig, obs_orig)
        };
        if emit_obs {
            bin_observations.extend(final_obs);
        }

        // ── Non-discriminating-locus detection (PairHMM backend) ──
        // When a sibling combination reconstructs the reference haplotype, REF and
        // ALT are sequence-indistinguishable and every read ties to NEITHER. Detect it
        // once per variant (the matrix is read-independent) and flag it, so the zeroed
        // RD/AD is explained by NON_DISCRIMINATING_LOCUS rather than left silent.
        if matches!(backend, AlignmentBackend::PairHMM { .. }) {
            if let Some(matrix) =
                crate::counting::pangenome::build_haplotype_matrix(variant, siblings)
            {
                if crate::counting::pangenome::has_ref_alt_collision(&matrix) {
                    final_counts.non_discriminating_locus = true;
                    warn!(
                        "non-discriminating locus at {}:{}: a sibling combination reconstructs \
                         the reference haplotype — REF and ALT are sequence-indistinguishable, \
                         reads tie to NEITHER",
                        variant.chrom, variant.pos + 1,
                    );
                }
            }
        }

        // ── Per-transcript counting (RNA + GTF only) ──
        // For each overlapping transcript, count reads whose splice junctions
        // are compatible with that transcript's intron structure. Reuses the
        // same read cache — no additional BAM I/O.
        if let Some(ref annot) = *annotation {
            // The main counts' BAQ rule on the main counts' own distance (a
            // decomposed form keeps the variant's contig, position and REF).
            let use_baq = baq_applies(apply_baq, final_counts.exon_boundary_dist);
            // (the original form's untold reads: these counts and ASJD read the row as given)
            let (read_cts, frag_cts) = count_per_transcript(
                &read_cache, variant, siblings, annot,
                min_mapq, min_baseq, fragment_qual_threshold,
                backend, use_baq, umi_tag, enforce_strandedness, strandedness,
                amplicon_mode, &rules, &told,
            );
            final_counts.transcript_read_counts = read_cts;
            final_counts.transcript_fragment_counts = frag_cts;

            // ── Allele-Specific Junction Divergence (ASJD) ──
            // Compare splice junction usage between REF and ALT reads.
            // asjd_qval initialized to asjd_pval; corrected post-counting
            // via benjamini_hochberg() in count_bam_binned().
            let asjd = detect_asjd(
                &read_cache, variant, siblings, annot,
                min_mapq, min_baseq, backend, use_baq, enforce_strandedness, strandedness,
                fasta_reader, &rules, umi_tag, amplicon_mode, &told,
            );
            final_counts.asjd_flag = asjd.flag;
            final_counts.asjd_pval = asjd.pval;
            final_counts.asjd_qval = asjd.pval; // Placeholder — BH-corrected post-counting
            final_counts.asjd_ref_junction = asjd.ref_junction;
            final_counts.asjd_alt_junction = asjd.alt_junction;
            final_counts.asjd_ref_motif = asjd.ref_motif;
            final_counts.asjd_alt_motif = asjd.alt_motif;
            final_counts.asjd_ref_known = asjd.ref_known;
            final_counts.asjd_alt_known = asjd.alt_known;
            final_counts.asjd_n_ref_junc = asjd.n_ref_junc;
            final_counts.asjd_n_alt_junc = asjd.n_alt_junc;
            final_counts.asjd_n_ref_total = asjd.n_ref_total;
            final_counts.asjd_n_alt_total = asjd.n_alt_total;
            final_counts.asjd_diagnostic = asjd.diagnostic;
        }

        results.push((vi, final_counts));
    }

    Ok((results, bin_observations, (no_bases_seen, no_quals_seen)))
}

/// The reads a row's tolerance is found from (`carrier::Tolerance`): of the run of `cache`
/// meeting the row's read window, those inside the window that `counted` admits, each handed
/// to `each` with the qualities the counts read it at (heuristic BAQ where `use_baq`, sparing
/// `spare`), in cache order.
fn tolerance_reads<R: Reads + ?Sized>(
    cache: &R,
    v: &Variant,
    use_baq: bool,
    spare: Option<(i64, i64)>,
    counted: &dyn Fn(&Record) -> bool,
    each: &mut dyn FnMut(&Record, &[u8]),
) {
    let (v_start, v_end) = window::read_window(v);
    for record in cache.meeting(v_start, v_end) {
        if lies_outside(record, (v_start, v_end)) || !counted(record) {
            continue;
        }
        each(record, &effective_quals(record, use_baq, spare));
    }
}

/// A row's haplotypes under the sequence judge (`judge::Haplotypes`), built on first use from
/// the run of `cache` meeting the row's read window: the reads inside the window that
/// `counted` admits, at the qualities the counts read them (heuristic BAQ where `apply_baq`
/// applies at the row), read as the judge reads them, with the row's window of
/// `far_reference` (no site without one). The calls on those reads take the views the site
/// was built from.
#[allow(clippy::too_many_arguments)]
fn row_haplotypes<'a, R: Reads + ?Sized>(
    cache: &'a R,
    v: &'a Variant,
    far_reference: Option<&'a crate::normalize::fasta::CachedFasta>,
    apply_baq: bool,
    annotation: &'a Option<std::sync::Arc<AnnotationIndex>>,
    min_baseq: u8,
    counted: impl Fn(&Record) -> bool + 'a,
) -> judge::Haplotypes<'a> {
    let (v_start, v_end) = window::read_window(v);
    let run = cache.meeting(v_start, v_end);
    judge::Haplotypes::with_views(v, run, move |rules: &carrier::ReadRules| {
        let Some(reference) = far_reference else {
            return (None, Vec::new());
        };
        let use_baq = baq_applies(apply_baq, boundary_distance(v, annotation));
        let spare = if use_baq { baq_own_span(v, false) } else { None };
        let reads = run
            .iter()
            .enumerate()
            .filter(|(_, r)| !lies_outside(r, (v_start, v_end)) && counted(r))
            .map(|(at, r)| (at, r, effective_quals(r, use_baq, spare)));
        let (reads, from) = judge::site_views(reads, min_baseq, rules);
        let site = judge::site_for(v, rules.guard.and_then(|g| g.get(v)), reference, &reads, rules);
        // the calls on these records take these views rather than read them again
        (site, judge::kept_views(reads, from, min_baseq, rules))
    })
}


/// Compute the mFSD fragment-size statistics for one variant and store them on
/// `counts`: the four class counts, means, alt/ref LLR, the six pairwise KS triads
/// (delta/D/p), the sub-/mono-nucleosomal fractions, and the raw size arrays for
/// `--mfsd-parquet`. Consumes the size vectors. Called only when mFSD output is
/// requested (the engine is output-aware — see the `mfsd` gate in
/// `count_variant_from_cache`).
fn compute_mfsd_stats(
    counts: &mut BaseCounts,
    mut ref_sizes: Vec<f64>,
    mut alt_sizes: Vec<f64>,
    mut nonref_sizes: Vec<f64>,
    mut n_sizes: Vec<f64>,
    variant: &Variant,
) {
    // The sizes arrive in the fragments' hash order; floating-point sums depend on
    // order, so sort once and every statistic (and the size arrays written to
    // --mfsd-parquet) is the same bit for bit run to run.
    for sizes in [&mut ref_sizes, &mut alt_sizes, &mut nonref_sizes, &mut n_sizes] {
        sizes.sort_by(f64::total_cmp);
    }
    counts.mfsd_ref_count    = ref_sizes.len()    as u32;
    counts.mfsd_alt_count    = alt_sizes.len()    as u32;
    counts.mfsd_nonref_count = nonref_sizes.len() as u32;
    counts.mfsd_n_count      = n_sizes.len()      as u32;

    // An empty class has no mean size (NaN, written NA), not a mean of 0 bp.
    let mean = |v: &[f64]| if v.is_empty() { f64::NAN } else { mfsd::calc_mean(v) };
    counts.mfsd_ref_mean    = mean(&ref_sizes);
    counts.mfsd_alt_mean    = mean(&alt_sizes);
    counts.mfsd_nonref_mean = mean(&nonref_sizes);
    counts.mfsd_n_mean      = mean(&n_sizes);

    // Mean per fragment, so the value does not grow with depth; n is mfsd_*_count.
    counts.mfsd_alt_llr = mfsd::calc_llr_mean(&alt_sizes);
    counts.mfsd_ref_llr = mfsd::calc_llr_mean(&ref_sizes);

    // KS helper: pairwise delta + D-statistic + p-value.
    // delta = mean(a) - mean(b); ks_test returns (NaN, 1.0) when either class < MIN_FOR_KS.
    let ks_pair = |a: &[f64], b: &[f64]| -> (f64, f64, f64) {
        let (d, p) = mfsd::ks_test(a, b);
        let delta = if a.is_empty() || b.is_empty() {
            f64::NAN
        } else {
            mfsd::calc_mean(a) - mfsd::calc_mean(b)
        };
        (delta, d, p)
    };

    (counts.mfsd_delta_alt_ref,    counts.mfsd_ks_alt_ref,    counts.mfsd_pval_alt_ref)    = ks_pair(&alt_sizes, &ref_sizes);
    counts.mfsd_qval_alt_ref = counts.mfsd_pval_alt_ref; // placeholder; BH-corrected post-counting
    (counts.mfsd_delta_alt_nonref, counts.mfsd_ks_alt_nonref, counts.mfsd_pval_alt_nonref) = ks_pair(&alt_sizes, &nonref_sizes);
    (counts.mfsd_delta_ref_nonref, counts.mfsd_ks_ref_nonref, counts.mfsd_pval_ref_nonref) = ks_pair(&ref_sizes, &nonref_sizes);
    (counts.mfsd_delta_alt_n,      counts.mfsd_ks_alt_n,      counts.mfsd_pval_alt_n)      = ks_pair(&alt_sizes, &n_sizes);
    (counts.mfsd_delta_ref_n,      counts.mfsd_ks_ref_n,      counts.mfsd_pval_ref_n)      = ks_pair(&ref_sizes, &n_sizes);
    (counts.mfsd_delta_nonref_n,   counts.mfsd_ks_nonref_n,   counts.mfsd_pval_nonref_n)   = ks_pair(&nonref_sizes, &n_sizes);

    // Sub-nucleosomal (<150bp): ctDNA enrichment indicator. Mono-nucleosomal
    // (150–200bp): dominant cfDNA peak. Computed before the size arrays are consumed.
    counts.mfsd_sub_nuc_ref_frac = mfsd::calc_fraction_in_range(&ref_sizes, 0.0, 150.0);
    counts.mfsd_sub_nuc_alt_frac = mfsd::calc_fraction_in_range(&alt_sizes, 0.0, 150.0);
    counts.mfsd_sub_nuc_enrichment = if counts.mfsd_sub_nuc_ref_frac > 0.0 {
        counts.mfsd_sub_nuc_alt_frac / counts.mfsd_sub_nuc_ref_frac
    } else {
        f64::NAN
    };
    counts.mfsd_mono_nuc_ref_frac = mfsd::calc_fraction_in_range(&ref_sizes, 150.0, 200.0);
    counts.mfsd_mono_nuc_alt_frac = mfsd::calc_fraction_in_range(&alt_sizes, 150.0, 200.0);

    // Raw size arrays for --mfsd-parquet export (held on BaseCounts across all variants).
    counts.ref_sizes = ref_sizes.into_iter().map(|v| v as u32).collect();
    counts.alt_sizes = alt_sizes.into_iter().map(|v| v as u32).collect();

    debug!(
        "mFSD {}:{} {}>{}: ref={} alt={} nonref={} n={} delta={:.1} ks_d={:.3} ks_p={:.3e} alt_llr={:.2} sizing=physical",
        variant.chrom, variant.pos + 1, variant.ref_allele, variant.alt_allele,
        counts.mfsd_ref_count, counts.mfsd_alt_count,
        counts.mfsd_nonref_count, counts.mfsd_n_count,
        counts.mfsd_delta_alt_ref,
        counts.mfsd_ks_alt_ref,
        counts.mfsd_pval_alt_ref,
        counts.mfsd_alt_llr,
    );
}

/// Classify and count reads from a pre-fetched cache for a single variant.
///
/// Operates on the bin's `&[Record]` cache rather than a per-variant
/// `bam.fetch()`. Universal filters (dup, secondary, supp, QC, MAPQ) have
/// already been applied in Phase 0; only per-variant filters remain:
/// - Strandedness (gene_strand varies per variant)
/// - Anchor overlap (variant.pos varies per variant)
/// - Read window overlap (variant.pos ± window_pad)
///
/// # Performance
///
/// Each call creates its own per-variant state (SW aligners, fragment map,
/// dist vectors). The read cache is borrowed immutably — no cloning.
#[allow(clippy::too_many_arguments)]
fn count_variant_from_cache<R: Reads + ?Sized>(
    read_cache: &R,
    variant: &Variant,
    sibling_variants: &[Variant],
    min_mapq: u8,        // Used in Phase 1 for MAPQ skip after MQ0 tracking
    min_baseq: u8,
    _filter_improper_pair: bool, // Already filtered in Phase 0
    _filter_indel: bool,         // Already filtered in Phase 0
    fragment_qual_threshold: u8,
    backend: &AlignmentBackend,
    apply_baq: bool,
    umi_tag: Option<[u8; 2]>,
    mode: &str,
    enforce_strandedness: bool,
    strandedness: rna::Strandedness,
    mfsd: bool,
    editing_sites: &Option<std::sync::Arc<rna::EditingSites>>,
    annotation: &Option<std::sync::Arc<AnnotationIndex>>,
    amplicon_mode: bool,
    // ── Observation export (additive; counting is untouched) ──
    // `emit_obs` is the output-aware gate (invariant 3): when false, no per-molecule
    // rows are built or allocated. `variant_index` is stamped onto each row so the
    // caller can join back to its input `variants` list.
    emit_obs: bool,
    variant_index: u32,
    rules: &carrier::ReadRules,
) -> Result<(BaseCounts, Vec<Observation>)> {
    let (counts, observations, _) = count_variant_with_mates(
        read_cache, variant, sibling_variants, min_mapq, min_baseq, _filter_improper_pair, _filter_indel,
        fragment_qual_threshold, backend, apply_baq, umi_tag, mode, enforce_strandedness, strandedness, mfsd,
        editing_sites, annotation, amplicon_mode, emit_obs, variant_index, rules,
    )?;
    Ok((counts, observations))
}

/// [`count_variant_from_cache`], with the final call of each MNV read the mate rule told (RJ-36),
/// which the per-transcript counts and ASJD read so that every count at the row counts it alike.
#[allow(clippy::too_many_arguments)]
fn count_variant_with_mates<R: Reads + ?Sized>(
    read_cache: &R,
    variant: &Variant,
    sibling_variants: &[Variant],
    min_mapq: u8,        // Used in Phase 1 for MAPQ skip after MQ0 tracking
    min_baseq: u8,
    _filter_improper_pair: bool, // Already filtered in Phase 0
    _filter_indel: bool,         // Already filtered in Phase 0
    fragment_qual_threshold: u8,
    backend: &AlignmentBackend,
    apply_baq: bool,
    umi_tag: Option<[u8; 2]>,
    mode: &str,
    enforce_strandedness: bool,
    strandedness: rna::Strandedness,
    mfsd: bool,
    editing_sites: &Option<std::sync::Arc<rna::EditingSites>>,
    annotation: &Option<std::sync::Arc<AnnotationIndex>>,
    amplicon_mode: bool,
    // ── Observation export (additive; counting is untouched) ──
    // `emit_obs` is the output-aware gate (invariant 3): when false, no per-molecule
    // rows are built or allocated. `variant_index` is stamped onto each row so the
    // caller can join back to its input `variants` list.
    emit_obs: bool,
    variant_index: u32,
    rules: &carrier::ReadRules,
) -> Result<(BaseCounts, Vec<Observation>, MateCalls)> {

    let mut counts = BaseCounts::default();

    // ── Compute exon boundary distance (GTF-informed) ──
    // Set once per variant, not per read: the least distance from any base of the
    // variant's REF span (or the span it was given, `boundary_span`), 0 when a
    // boundary lies inside it, so an MNP reaching into an exon's last bases is as
    // close as its nearest base. Used for BAQ suppression and as an output column.
    // None when no GTF is provided.
    let (span_first, span_last) = boundary_span(variant);
    let exon_boundary_dist = boundary_distance(variant, annotation);
    counts.exon_boundary_dist = exon_boundary_dist;

    // The allele the reads carry when it is not the given one: diagnostic only
    // (OBSERVED_ALLELE); no count below depends on it. It reads the reads the
    // counts read, so its n/m compare with alt_count and ref_count.
    let counted = |record: &Record| counted_read(record, variant, mode, enforce_strandedness, strandedness, min_mapq);
    if let Some(o) = observed::observed_allele(read_cache, variant, sibling_variants, &counted, min_baseq) {
        counts.observed_pos = o.pos + 1;
        counts.observed_ref = o.ref_allele;
        counts.observed_alt = o.alt_allele;
        counts.observed_reads = o.carriers;
        counts.observed_given_reads = o.given_carriers;
    } else if let Some(o) = rules.guard.and_then(|g| g.get(variant)).and_then(|g| {
        g.larger.as_ref().and_then(|l| observed::larger_allele(l, g.scanned, variant, sibling_variants))
    }) {
        // The ALT reads carry the given allele with a change beside it: the counts
        // stay the given allele's; name the larger allele they carry.
        counts.observed_pos = o.pos + 1;
        counts.observed_ref = o.ref_allele;
        counts.observed_alt = o.alt_allele;
        counts.observed_reads = o.carriers;
        counts.observed_given_reads = o.given_carriers;
    }
    // A change at the ALT's shifted base too few reads placed apart carry for a
    // haplotype's, left unmasked: diagnostic only (POSSIBLE_MINORITY_HAPLOTYPE).
    if let Some((pos, r, b, c, n)) = rules.guard.and_then(|g| g.get(variant)).and_then(|g| g.minority) {
        counts.possible_minority = format!("{}:{}>{}:{c}/{n}", pos + 1, r as char, b as char);
    }
    // Another allele at a long deletion's breakpoint reading like the ALT past what the
    // longest read here holds: nothing is held for it; diagnostic only (UNIT_COUNT_UNSPANNED).
    if let Some((change, need, longest)) = rules.guard.and_then(|g| g.get(variant)).and_then(|g| g.unit_unspanned) {
        counts.unit_count_unspanned = format!("{change:+}:{need}/{longest}");
    }
    // Another unit count present at a long deletion's breakpoint holds its ALT calls: named,
    // with the fragments spelling it and those telling the given count from it; diagnostic
    // only (OBSERVED_ALLELE / COEXISTING_ALLELE).
    if let Some(g) = rules.guard.and_then(|g| g.get(variant)) {
        let text = |b: &[u8]| String::from_utf8_lossy(b).into_owned();
        counts.unit_count_allele = g
            .unit_others
            .iter()
            .filter(|h| h.held > 0)
            .map(|h| format!("{}:{}>{}:{}/{}", h.row.0 + 1, text(&h.row.1), text(&h.row.2), h.held, h.told))
            .collect::<Vec<_>>()
            .join("+");
    }
    let use_baq = baq_applies(apply_baq, exon_boundary_dist);
    // The variant's own indel span that BAQ leaves alone, once per variant.
    let baq_spare = if use_baq { baq_own_span(variant, rules.judge == judge::ReadJudge::Rules) } else { None };
    if apply_baq && !use_baq {
        debug!(
            "BAQ skipped at {}:{} {}>{}: bases {}-{} are {}bp from an annotated exon boundary",
            variant.chrom, variant.pos + 1, variant.ref_allele, variant.alt_allele,
            span_first + 1, span_last + 1, exon_boundary_dist.unwrap_or_default(),
        );
    }

    // Fragment tracking: QNAME hash -> FragmentEvidence
    let mut fragments: HashMap<u64, FragmentEvidence> = HashMap::new();
    let qual_diff_threshold: u8 = fragment_qual_threshold;

    // Distance-to-read-end tracking for QC metrics
    let mut alt_dists: Vec<u32> = Vec::with_capacity(500);
    let mut ref_dists: Vec<u32> = Vec::with_capacity(500);
    // Per co-listed row holding a substitution's change (the haplotype judge counts its
    // carriers as this row's ALT), the ALT reads that spell it whole (MNV_SHARED).
    let mut spelled: [u32; 32] = [0; 32];
    // Per allele at the row's site that is this row's ALT with listed neighbours (RJ-28's
    // indel twin), the ALT reads that spell it whole (INDEL_SHARED), in the site's order.
    let mut spelled_indel: [u32; 64] = [0; 64];
    // Per row of `reach_rows`, the reads the haplotype judge holds back that tie ALT with it
    // (TIED_WITH), and those that fit it better as an allele at the row's site
    // (OBSERVED_ALLELE / COEXISTING_ALLELE), counted with DP.
    let mut tied_with: Vec<u32> = vec![0; variant.reach_rows.len()];
    let mut fits_listed: Vec<u32> = vec![0; variant.reach_rows.len()];
    // RJ-36's mate rule, at an MNV's row: each counted read's call by its pair and read number,
    // and the reads whose bases tell neither length of a run beside the block, depth only until
    // their mates' calls are known (after the loop).
    let mate_rule = window::allele_kind(&variant.ref_allele, &variant.alt_allele) == Some(AlleleKind::Mnp);
    let mut mate_calls: Vec<(u64, bool, MateCall)> = Vec::new();
    // (the antisense reads strandedness excludes, whose calls tell only each other's)
    let mut excluded_calls: Vec<(u64, bool, MateCall)> = Vec::new();
    let mut untold: Vec<UntoldRead> = Vec::new();
    // each untold read's final call, for the per-transcript counts and ASJD
    let mut told = MateCalls::default();

    // Create SW aligners ONCE per variant (indelpost pattern), scored by `sw_score`.
    let mut alt_aligner = Aligner::new(SW_GAP_OPEN, SW_GAP_EXTEND, &sw_score);
    let mut ref_aligner = Aligner::new(SW_GAP_OPEN, SW_GAP_EXTEND, &sw_score);
    // Siblings whose change lies where this row's REF is read: the only ones whose
    // carriers the REF guard excludes.
    let ref_guard_siblings = ref_guard_siblings(variant, sibling_variants);

    // Per-phase classification counters
    let mut phase_counts = [0u32; 5];

    // The variant's read window: which cached reads overlap this variant (the bin's
    // fetch holds it for every member; see `build_genomic_bins`)
    let (v_start, v_end) = window::read_window(variant);

    // ── ref_context is ALWAYS genomic: consensus introns are never spliced out.
    // Splicing it without a coordinate map would shrink the context while
    // ref_context_start stays genomic, so every `pos - ref_context_start`
    // indexer right of a snipped intron — the deleted-bases checks, haplotype
    // offsets — would read the
    // wrong bases, and pre-mRNA / intron-retention reads, whose bases genuinely
    // include intron sequence, would be scored against a haplotype missing
    // those bases. Junction-spanning reads never reach Phase 3 scoring anyway:
    // the splice-aware evidence rule refuses to extract or string-compare
    // across an N. Splice-aware Phase-3 scoring, if real-data measurement shows
    // it is needed, requires an explicit genomic→spliced coordinate map with
    // junction-compatible extraction and translated variant/sibling offsets.
    let mut reads_considered = 0u32;

    for record in read_cache.meeting(v_start, v_end) {
        // ── Read window filter: the bin's cache holds the reads of every member's
        // read window; each variant sees only the cached reads that overlap its own.
        let r_start = record.pos();
        let r_end = ref_end(record);
        if outside(r_start, r_end, (v_start, v_end)) {
            continue; // Read doesn't overlap the variant's read window
        }

        // Supplementary/secondary alignments share a QNAME with their primary, so they are
        // never *first-class* read-level observations: counting one toward DP/RD/AD would
        // report two reads where one physical read exists. That holds regardless of the
        // filter flags, and is what the CLI documents ("secondary/supplementary never count
        // toward read-level depth regardless").
        //
        // They ARE admitted to fragment evidence when the caller opts out via
        // `filter_supplementary` / `filter_secondary` (the flags gate cache admission
        // above). That cannot double-count: `hash_molecule` keys on QNAME, so a primary and
        // its supplementary collapse into ONE `FragmentEvidence`. What it does fix is a
        // locus covered *only* by a supplementary segment, which previously reported
        // `dpf=0` — not a filtered read but a wrong answer, and the reason a molecule
        // spanning a large deletion was invisible to cross-locus phasing.
        //
        // Previously an unconditional skip sat here, discarding these records before
        // fragment evidence too, which made both flags unable to change any output at all.
        let first_class = !(record.is_supplementary() || record.is_secondary());
        if first_class {
            reads_considered += 1;
        }

        // ── MQ0 TRACKING: Count MAPQ=0 reads BEFORE any MAPQ-based skip
        // AND before the strandedness filter — an antisense MAPQ-0 read is
        // still a physical read at the locus.
        // Mirrors GATK's MappingQualityZero annotation — a high MQ0 count
        // is a locus-level red flag for regions with high homology or
        // pseudogenes, even when those reads are filtered for classification.
        // Read-level, so first-class records only (see `first_class` above).
        if first_class && record.mapq() == 0 {
            counts.mq0_count += 1;
        }

        // ── RNA STRANDEDNESS FILTER: per-variant because gene_strand differs.
        // An antisense read under enforcement counts nowhere, but it is classified
        // below as a sense read would be and tallied in rna_antisense_depth when it
        // is a first-class REF or ALT read over the anchor, then dropped (as
        // mq0_count counts reads the MAPQ skip drops). The column then means the
        // same with and without enforcement.
        let antisense_excluded = mode == "rna"
            && enforce_strandedness
            && !rna::is_sense_strand(record, variant.gene_strand, strandedness);
        // Only a first-class read over the anchor can be tallied (RNA admits no read
        // by its soft clip), so any other excluded read stops here, unclassified.
        if antisense_excluded && !(first_class && r_start <= variant.pos && r_end > variant.pos) {
            continue;
        }

        // ── MAPQ SKIP (Phase 1): MAPQ=0 reads were kept in the cache
        // specifically for MQ0 tracking above. Now skip them for
        // classification — they should not contribute to DP/RD/AD/DPF.
        if !mapping_admits(record, mode, min_mapq) {
            continue;
        }

        // ── HEURISTIC BAQ: resolve adjusted qualities for classification.
        // When BAQ is enabled, bases near a read's insertions and deletions
        // are downgraded (a splice junction, CIGAR N, lowers nothing).
        // Default: off for DNA (upstream BQSR), on for RNA (no upstream BQ
        // recalibration). Skipped at exon edges: `use_baq` is `baq_applies`,
        // resolved once per variant above.
        let quals = effective_quals(record, use_baq, baq_spare);
        let effective_quals: &[u8] = &quals;

        // ── Allele classification, under the row's read judgment.
        let result = classify_read(
            record, variant, sibling_variants, effective_quals, min_baseq,
            &mut alt_aligner, &mut ref_aligner, backend, rules,
        );
        // ── SPLICE-SKIP EXCLUSION: covers_locus=false means the read's
        // CIGAR N spans every discriminating position — it observes nothing
        // here, so it contributes to neither DP nor fragment depth, and it
        // is not a classification (kept out of phase_counts). At skipped
        // positions this matches samtools pileup's zero coverage; at an
        // anchor-preserved deletion it is deliberately stricter than pileup
        // at POS (the anchor base may be aligned) — an unobservant read in
        // DP would only deflate VAF. Must run before the anchor-overlap
        // gate below, which is span-based (ref_end includes N) and
        // would otherwise admit these reads.
        if !result.covers_locus {
            if !antisense_excluded {
                counts.splice_skip_excluded += 1;
            }
            continue;
        }

        let base_qual = result.qual;

        // ── MULTI-ALLELIC AD-CLAIMING GUARD: an ALT match contested and won
        // by a co-annotated sibling is the sibling's molecule. Downgrade
        // it here — before distance tracking, fragment evidence, and
        // read-level counting — so AD and ADF exclude it consistently. The
        // read still counts toward DP/DPF and is recorded as
        // partial_alt/any_alt below.
        // The haplotype judge weighs the site's alleles itself: no sibling contest.
        // ── MULTI-ALLELIC REF GUARD: a REF read that is ALT for a sibling
        // whose change lies where this row's REF is read (`ref_guard_siblings`)
        // is the sibling's molecule. Excluded here, beside the AD guard, so RD and
        // RDF drop the same molecules; recorded as partial_alt/any_alt below.
        // (`row_call`, the call every count at the row reads, an MNV's untold read
        // weighed by both guards as its block's call.)
        let call = row_call(
            record, variant, &result, sibling_variants, &ref_guard_siblings, effective_quals, min_baseq,
            &mut alt_aligner, &mut ref_aligner, backend, rules, mate_rule,
        );
        let (is_ref, is_alt) = (call.is_ref, call.is_alt);
        let (claimed_by_sibling, ref_claimed_by_sibling) = (call.alt_claimed, call.ref_claimed);
        // One line per classified read, named, so a count can be traced back to
        // the reads behind it (read-level validation against the BAM).
        trace!(
            "read call {}:{} {}>{} read={} mate={} ref={} alt={} phase={:?} partial={} nearby={} \
             sibling_claimed={} ref_sibling_claimed={} uninformative={} antisense_excluded={} \
             rule={}",
            variant.chrom, variant.pos + 1, variant.ref_allele, variant.alt_allele,
            read_name(record),
            if record.is_first_in_template() { 1 } else { 2 },
            is_ref, is_alt, result.phase, result.partial_match_count,
            result.has_nearby_evidence, claimed_by_sibling, ref_claimed_by_sibling,
            result.uninformative, antisense_excluded, deciding_rule(&result),
        );

        // An antisense read excluded by strandedness (first-class, over the anchor:
        // checked above): tallied as the sense reads are at the end of this loop,
        // when REF or ALT, then dropped before any count.
        if antisense_excluded {
            if is_ref || is_alt {
                counts.antisense_depth += 1;
                if is_alt {
                    counts.antisense_strand_alt_count += 1;
                }
            }
            // RJ-36's mate rule holds for this tally too: an excluded read's call tells its
            // excluded mate's, and an untold one takes its excluded mate's call after the loop.
            if mate_rule {
                let (pair, _) = molecule_key(record, umi_tag, amplicon_mode);
                let read1 = record.is_first_in_template();
                excluded_calls.push((pair, read1, call.mate_call()));
                if let Some(block) = call.untold {
                    untold.push(UntoldRead::new(record, variant, &result, pair, block, mode, strandedness, true));
                }
            }
            continue;
        }
        phase_counts[result.phase as usize] += 1;
        tally_clip_candidate(&mut counts, record, variant, first_class);

        // ── DISTANCE TO READ END: Track how close the variant-supporting
        // base is to the nearest end of the read. Bases near read ends
        // have higher error rates and misalignment probability.
        // Stored per-allele for median computation after the loop.
        if first_class && (is_ref || is_alt) {
            if let Some(read_idx) = find_read_pos(record, variant.pos) {
                let read_len = record.seq_len();
                let dist = std::cmp::min(read_idx, read_len.saturating_sub(1 + read_idx)) as u32;
                if is_alt { alt_dists.push(dist); }
                if is_ref { ref_dists.push(dist); }
            }
        }

        // ── ANCHOR OVERLAP CHECK (strict): DP, RD, and AD are all defined
        // exclusively as depth at the variant anchor position (VCF POS).
        // This matches samtools pileup, GATK FORMAT/DP, and VarDict conventions.
        //
        // Reads that are in the classification window (±window_pad) but do NOT
        // overlap the anchor are used solely for haplotype evidence during
        // allele classification above. They must NOT contribute to DP/RD/AD,
        // because:
        //   1. Their bases are not at the locus being reported.
        //   2. Including them inflates DP above the true pileup depth.
        //   3. It makes VAF (AD/DP) inconsistent with standard tools.
        //
        // REF+ALT ≤ DP is guaranteed because RD and AD are strict subsets
        // of the anchor-overlap read set counted in DP here.
        let overlaps_anchor = r_start <= variant.pos && r_end > variant.pos;
        // A read whose allele lies in its soft-clipped bases (an aligner clips an
        // ALT read near its end where the REF reads beside it align in full): the
        // exact-carrier rule decided it from its own bases inside its fragment,
        // so it counts like a read aligned over the anchor. DNA only: an RNA
        // read's clip may hold the next exon's bases.
        let clip_admitted = !overlaps_anchor && mode != "rna" && result.clip_admissible;
        // Decided from windows read from the right flank: a REF and an ALT molecule
        // hold them from the same starts, so one starting past the variant position
        // counts as the other allele's would.
        let right_admitted = !overlaps_anchor && result.read_from_right;
        if !overlaps_anchor && !clip_admitted && !right_admitted {
            continue;
        }
        if clip_admitted || right_admitted {
            trace!(
                "read {} admitted at {}:{} {}>{} by {} (ref={} alt={})",
                String::from_utf8_lossy(record.qname()), variant.chrom, variant.pos + 1,
                variant.ref_allele, variant.alt_allele,
                if right_admitted { "windows read from the right flank" } else { "its soft-clipped bases" },
                is_ref, is_alt,
            );
        }

        // ── TOTAL DEPTH: all anchor-overlapping reads count toward DP,
        // regardless of allele classification (REF, ALT, or other/ambiguous).
        // This ensures DP reflects true physical coverage at the locus.
        // First-class records only: a supplementary segment sharing a QNAME with its
        // primary is the same physical read, and counting both would report depth 2 where
        // one read exists. It still reaches fragment evidence below.
        let is_reverse = record.is_reverse();
        if first_class {
            counts.dp += 1;
            if is_reverse {
                counts.dp_rev += 1;
            } else {
                counts.dp_fwd += 1;
            }
            // Counted with DP, not at classification: SW_FALLBACK claims the
            // row's counts came partly from a different scorer, which is only
            // true for reads that contribute to those counts.
            if result.sw_fallback {
                counts.sw_fallback_reads += 1;
            }
            // A read the haplotype judge found no candidate sequence explains, counted
            // with DP: the n of UNEXPLAINED_READS(n/m), whatever its call.
            if result.fits_none {
                counts.unexplained_reads += 1;
            }
            // A held-back read's listed rows (RJ-34), counted with DP.
            for &j in result.tied_listed.iter().filter(|&&j| j != u16::MAX) {
                if let Some(n) = tied_with.get_mut(usize::from(j)) {
                    *n += 1;
                }
            }
            if let Some(n) = fits_listed.get_mut(usize::from(result.fits_listed)) {
                *n += 1;
            }
            // Which rule decided the read (logs only).
            let d = &mut counts.decisions;
            d.ref_withdrawn += u64::from(result.ref_withdrawn);
            d.alt_withdrawn += u64::from(result.alt_withdrawn);
            d.alt_unjudged += u64::from(result.alt_unjudged);
            d.alt_by_bases += u64::from(result.alt_by_bases);
            d.carrier_judged += u64::from(result.carrier_judged);
            d.junction_judged += u64::from(result.junction_judged);
            d.carrier_fallback += u64::from(result.carrier_fallback);
            d.sibling_ref_excluded += u64::from(call.ref_excluded);
            d.sibling_alt_claimed += u64::from(claimed_by_sibling);
            d.clip_admitted += u64::from(clip_admitted);
        }

        // ── FRAGMENT TRACKING: track ALL fragments for DPF.
        // FragmentEvidence::observe() correctly handles (false, false) —
        // it skips updating best_ref_qual/best_alt_qual but still tracks
        // the fragment for DPF in the downstream resolution loop.
        // UMI-aware fragment grouping: when umi_tag is set, reads with
        // different UMIs are treated as distinct molecules. The UMI is
        // extracted from the BAM aux tag (e.g., RX:Z:ACGT).
        let (mol_hash, umi_tagged) = molecule_key(record, umi_tag, amplicon_mode);
        if umi_tagged {
            counts.umi_tagged_reads += 1;
        }
        let is_read1 = record.is_first_in_template();
        let is_forward = !is_reverse;

        let evidence = fragments.entry(mol_hash).or_insert_with(FragmentEvidence::new);

        // mFSD: compute physical fragment size from CIGAR, correcting TLEN for indels.
        // Formula: physical = |TLEN| - D + I (validated on real MSK-ACCESS BAMs).
        // observe() stores min(R1, R2) to handle cases where only one read
        // spans the indel (defensive for WGS/WES; no-op for cfDNA overlap).
        // is_n_base: uses the explicit has_n_base flag from variant classification
        // (set by check_snp/check_mnp/check_complex when N detected at a
        // discriminating position) rather than the previous heuristic
        // (base_qual==0 && !is_ref && !is_alt) which could mis-classify
        // true third-allele reads with qual=0 as N-class fragments.
        // The size is read only by the mFSD size classes below (`evidence.insert_size`, gated
        // by `mfsd`), so with mFSD off it is not computed: a 0 is ignored by `observe`.
        let tlen = mfsd::fragment_size_for_evidence(mfsd, record, variant, is_alt);
        let informative = !result.uninformative || ref_claimed_by_sibling || claimed_by_sibling;
        evidence.observe(is_ref, is_alt, base_qual, is_read1, is_forward, tlen, result.has_n_base, result.is_structural, record.mapq(), informative);

        // Secondary/supplementary records end here: they are fragment evidence
        // only. Every counter below (n_count, any_alt/partial_alt, RD/AD,
        // sense/antisense depth, splice-spanning) is read-level and defined over
        // the same first-class read set as DP — counting these records there
        // broke DP >= RD+AD whenever the secondary or supplementary filter was
        // disabled.
        if !first_class {
            continue;
        }
        // A read whose ALT or REF call a sibling claimed is partial evidence for this row (below).
        let sibling_claimed = claimed_by_sibling || ref_claimed_by_sibling;
        let partial = call.partial;
        if mate_rule {
            mate_calls.push((mol_hash, is_read1, call.mate_call()));
        }

        // ── ALLELE-SPECIFIC COUNTS: only REF/ALT reads contribute to RD/AD.
        // DP and DPF are already recorded above.
        //
        // N-base counting (diagnostic):
        // Reads with N at ≥1 discriminating position are counted separately
        // for duplex masking QC. This is independent of allele classification —
        // a read classified as ALT via masked MNP evaluation can still have
        // had N at one masked position.
        if result.has_n_base {
            counts.n_count += 1;
            trace!("n_count++: read has N at discriminating position (total={})", counts.n_count);
        }
        //
        // Decomposed counting (any_alt / partial_alt):
        // - Full ALT match: ad++, any_alt++ (invariant: any_alt = ad + partial_alt)
        // - Partial ALT match (some discriminating positions match ALT): any_alt++, partial_alt++
        // - Nearby evidence (right-length INDEL, close alignment score): any_alt++, partial_alt++
        // - Neither/REF with no evidence: no any_alt/partial_alt change
        //
        // Note: has_nearby_evidence propagates structural evidence from variant checkers
        // and alignment backends. This captures reads with right-length INDELs but wrong
        // sequences (e.g., PAX5 A>CCC) that were previously lost as silent REF calls.
        if !is_ref && !is_alt {
            // Check for partial ALT evidence before skipping. A read whose
            // ALT or REF call was claimed by a sibling is partial evidence
            // for this row: the molecule carries a variant in this tract but
            // belongs to the sibling's representation.
            if partial {
                counts.any_alt += 1;
                counts.partial_alt += 1;
                trace!("partial_alt++: partial_match={} nearby_evidence={} sibling_claimed={} (any_alt={}, partial_alt={})",
                    result.partial_match_count, result.has_nearby_evidence, sibling_claimed,
                    counts.any_alt, counts.partial_alt);
            } else if let Some(block) = call.untold {
                // An MNV's read whose bases tell neither run length: depth only until its mate's
                // call is known (RJ-36's mate rule, after the loop).
                untold.push(UntoldRead::new(record, variant, &result, mol_hash, block, mode, strandedness, false));
            }
            continue;
        }

        // is_ref with nearby evidence: the read is classified as REF, but
        // the checker found structural evidence of the variant (e.g., right-length
        // INDEL with wrong sequence). Count as partial_alt to enable the
        // PARTIAL_DOMINANT diagnostic flag. The read still counts as rd++.
        if is_ref && result.has_nearby_evidence {
            counts.any_alt += 1;
            counts.partial_alt += 1;
            trace!("partial_alt++ (nearby evidence on REF read): any_alt={}, partial_alt={}",
                counts.any_alt, counts.partial_alt);
        }

        if is_ref {
            counts.rd += 1;
            if is_reverse { counts.rd_rev += 1; } else { counts.rd_fwd += 1; }
        } else if is_alt {
            counts.ad += 1;
            counts.any_alt += 1; // Full ALT → counts toward any_alt
            if result.mnp_confirmed { counts.mnp_confirmed_alt += 1; }
            for (k, n) in spelled.iter_mut().enumerate() {
                *n += result.spells_listed >> k & 1;
            }
            for (k, n) in spelled_indel.iter_mut().enumerate() {
                *n += u32::from(result.spells_listed_indel >> k & 1 == 1);
            }
            if is_reverse { counts.ad_rev += 1; } else { counts.ad_fwd += 1; }

            // ── RNA-SPECIFIC ALT TRACKING ──
            // Splice-spanning count: ALT reads that cross a splice junction
            if mode == "rna" && rna::has_splice_junction(record) {
                counts.splice_spanning_count += 1;
            }
        }

        // ── RNA SENSE/ANTISENSE DEPTH: track strand-specific depth.
        // Uses the same dUTP logic as is_sense_strand to classify reads.
        if mode == "rna" {
            if rna::is_sense_strand(record, variant.gene_strand, strandedness) {
                counts.sense_depth += 1;
                if is_alt { counts.sense_strand_alt_count += 1; }
            } else {
                counts.antisense_depth += 1;
                if is_alt { counts.antisense_strand_alt_count += 1; }
            }
        }
    }

    // ── RJ-36's MATE RULE: an MNV's read whose bases tell neither length of a run beside the
    // block takes its mate's call: another allele where the mate is, REF or the ALT where the
    // mate's call is its block's own; else it stays depth only. DP and its fragment hold it
    // already (the fragment takes its mate's call). An antisense read strandedness excludes
    // takes its excluded mate's call for the antisense tally alone.
    if !untold.is_empty() {
        let (calls, excluded) = (MateCalls::calls(mate_calls), MateCalls::calls(excluded_calls));
        for u in &untold {
            let (mate, call) = MateCalls::told_by(if u.excluded { &excluded } else { &calls }, u.pair, u.read1, u.block);
            // The read's call line again, now with its final call (the last line for a read is its
            // count's), and the mate's call and its block's own beside it.
            trace!(
                "read call {}:{} {}>{} read={} mate={} ref={} alt={} phase={:?} partial={} nearby=false \
                 sibling_claimed=false ref_sibling_claimed=false uninformative={} antisense_excluded={} \
                 rule=mate_call mate_call={:?} block={:?}",
                variant.chrom, variant.pos + 1, variant.ref_allele, variant.alt_allele,
                String::from_utf8_lossy(&u.name), if u.read1 { 1 } else { 2 },
                call == MateCall::Ref, call == MateCall::Alt, u.phase, u8::from(call == MateCall::Partial),
                call == MateCall::Untold, u.excluded, mate, u.block,
            );
            if !u.excluded {
                told.0.insert((u.pair, u.read1, u.block), call);
            }
            match call {
                MateCall::Untold => continue,
                _ if u.excluded => {}
                MateCall::Partial => {
                    counts.any_alt += 1;
                    counts.partial_alt += 1;
                }
                MateCall::Ref => {
                    counts.rd += 1;
                    if u.reverse { counts.rd_rev += 1; } else { counts.rd_fwd += 1; }
                    ref_dists.extend(u.dist);
                }
                MateCall::Alt => {
                    counts.ad += 1;
                    counts.any_alt += 1;
                    if u.block == RunUntold::Alt(true) { counts.mnp_confirmed_alt += 1; }
                    for (k, n) in spelled.iter_mut().enumerate() {
                        *n += u.spells.0 >> k & 1;
                    }
                    for (k, n) in spelled_indel.iter_mut().enumerate() {
                        *n += u32::from(u.spells.1 >> k & 1 == 1);
                    }
                    if u.reverse { counts.ad_rev += 1; } else { counts.ad_fwd += 1; }
                    alt_dists.extend(u.dist);
                    if u.junction { counts.splice_spanning_count += 1; }
                }
            }
            // REF and ALT reads count in the RNA strand depths, as in the loop
            match (u.sense, call) {
                (Some(true), MateCall::Ref | MateCall::Alt) => {
                    counts.sense_depth += 1;
                    counts.sense_strand_alt_count += u32::from(call == MateCall::Alt);
                }
                (Some(false), MateCall::Ref | MateCall::Alt) => {
                    counts.antisense_depth += 1;
                    counts.antisense_strand_alt_count += u32::from(call == MateCall::Alt);
                }
                _ => {}
            }
            // (a tally of the reads counted with DP)
            counts.decisions.mate_told += u64::from(!u.excluded);
        }
    }

    // ── QC MEDIAN COMPUTATION: compute median distance-to-end for REF/ALT.
    counts.alt_dist_end_median = compute_median_u32(&mut alt_dists);
    if spelled.iter().any(|&n| n > 0) {
        counts.mnv_shared = judge::listed_holders(variant)
            .into_iter()
            .zip(spelled)
            .filter(|&(_, n)| n > 0)
            .map(|((p, r, a), n)| format!("{}:{r}>{a}:{n}/{}", p + 1, counts.ad))
            .collect::<Vec<_>>()
            .join("+");
    }
    if spelled_indel.iter().any(|&n| n > 0) {
        // the site's alleles the reads spell, named where the input lists them, in
        // `reach_rows` order (the site's states are distinct: one allele per listed row)
        let shared = rules.haplotypes.and_then(|h| h.get(variant, rules)).map(|site| site.x_spelling_rows()).unwrap_or_default();
        let mut named: Vec<(usize, u32)> = shared
            .into_iter()
            .zip(spelled_indel)
            .filter(|&(_, n)| n > 0)
            .filter_map(|(h, n)| {
                let j = variant.reach_rows.iter().position(|(p, r, a)| {
                    *p == h.pos && r.as_bytes().eq_ignore_ascii_case(&h.ref_al) && a.as_bytes().eq_ignore_ascii_case(&h.alt_al)
                })?;
                Some((j, n))
            })
            .collect();
        named.sort_unstable();
        counts.indel_shared = named
            .into_iter()
            .map(|(j, n)| {
                let (p, r, a) = &variant.reach_rows[j];
                format!("{}:{r}>{a}:{n}/{}", p + 1, counts.ad)
            })
            .collect::<Vec<_>>()
            .join("+");
    }
    // The listed rows the reads the judge holds back tie ALT with (TIED_WITH), n reads of the
    // row's AD, and the listed allele at the row's site they fit better where 3 or more do and
    // they outnumber the row's ALT reads (OBSERVED_ALLELE where AD is 0, else COEXISTING_ALLELE).
    // Diagnostic only: the counts stand.
    let listed = |n: &[u32], keep: &dyn Fn(u32) -> bool| -> String {
        variant
            .reach_rows
            .iter()
            .zip(n)
            .filter(|&(_, &k)| k > 0 && keep(k))
            .map(|((p, r, a), k)| format!("{}:{r}>{a}:{k}/{}", p + 1, counts.ad))
            .collect::<Vec<_>>()
            .join("+")
    };
    counts.tied_with = listed(&tied_with, &|_| true);
    counts.fits_listed = listed(&fits_listed, &|k| k >= 3 && (counts.ad == 0 || k > counts.ad));
    counts.ref_dist_end_median = compute_median_u32(&mut ref_dists);
    // a long insertion whose equal windows no base tells apart (every read depth only)
    counts.untold_windows = rules.haplotypes.and_then(|h| h.get(variant, rules)).is_some_and(|site| site.windows_untold());

    // ── RNA editing site flag (DB-only) ────────────────────────────
    // Flag is True ONLY when a REDIportal database is provided AND this
    // variant's position is found in the database. No DB = no flagging.
    // This avoids false positives from pattern-matching-only heuristics
    // (e.g. every A→G SNP being flagged as a potential editing site).
    if mode == "rna" {
        counts.rna_editing_site_overlap = editing_sites.as_ref().is_some_and(|sites| {
            // Flag only when the variant's substitution matches the catalogued edit
            // (genomic-forward Ref>Ed, e.g. A>G on '+' or T>C on '-'). Position alone
            // would over-flag unrelated substitutions sitting on an editing coordinate.
            let found = variant.ref_allele.len() == 1
                && variant.alt_allele.len() == 1
                && {
                    let chrom = crate::shared::contig::normalize_contig(&variant.chrom);
                    sites.contains(&(
                        chrom,
                        variant.pos,
                        variant.ref_allele.as_bytes()[0].to_ascii_uppercase(),
                        variant.alt_allele.as_bytes()[0].to_ascii_uppercase(),
                    ))
                };
            if found {
                trace!(
                    "editing site match at {}:{} {}>{}",
                    variant.chrom, variant.pos + 1, variant.ref_allele, variant.alt_allele,
                );
            }
            found
        });
    }

    // ── FRAGMENT RESOLUTION: Resolve fragment-level counts using quality-weighted
    // consensus. Each fragment contributes exactly ONE allele call (REF xor ALT),
    // preventing the double-counting bug where R1=REF + R2=ALT inflated both
    // rdf and adf.
    //
    // Strand bias uses allele-specific orientation: the strand of the read
    // that provided the best evidence for the winning allele, not just R1.
    // Example: R1=Fwd/REF(Q10) + R2=Rev/ALT(Q30) → ALT wins, counted as
    // adf_rev (not adf_fwd).
    //
    // mFSD size vectors: one per Krewlyzer fragment class.
    // Populated below during resolution. Only sizes in the cfDNA-valid range
    // (50–1000 bp) with a known TLEN are added. GC correction is not applied —
    // GC bias affects count depth, not fragment length, so these raw sizes are
    // already unbiased samples of the true size distribution.
    //
    // mFSD is output-aware. When `--mfsd` is off the size vectors are never
    // reserved or filled and the stats block below is skipped — sparing the per-variant
    // `counts.ref_sizes`/`alt_sizes` arrays that are otherwise held on every BaseCounts
    // for the whole run (the dominant mFSD memory cost under Nextflow fan-out).
    let mfsd_cap = if mfsd { fragments.len() } else { 0 };
    let mut ref_sizes:    Vec<f64> = Vec::with_capacity(mfsd_cap);
    let mut alt_sizes:    Vec<f64> = Vec::with_capacity(mfsd_cap);
    let mut nonref_sizes: Vec<f64> = Vec::with_capacity(mfsd_cap);
    let mut n_sizes:      Vec<f64> = Vec::with_capacity(mfsd_cap);

    // Observation export: one row per fragment, mirroring the mFSD gate above —
    // capacity 0 (no allocation) when the caller did not ask for observations.
    let mut observations: Vec<Observation> =
        Vec::with_capacity(if emit_obs { fragments.len() } else { 0 });

    for (molecule_hash, evidence) in fragments.iter() {
        let (frag_ref, frag_alt) = evidence.resolve(qual_diff_threshold);
        // One class per molecule, from the same resolved call that feeds rdf/adf/dpf
        // below, read by both the export and mFSD, so neither can diverge from the counts.
        let class = evidence.class(frag_ref, frag_alt);

        // Per-molecule export: every molecule is a row (the rows reconcile with DPF), so a
        // molecule with no readable allele is OTHER here.
        if emit_obs {
            let (allele, best_qual) = match class {
                MoleculeClass::Ref => (OBS_ALLELE_REF, evidence.best_ref_qual),
                MoleculeClass::Alt => (OBS_ALLELE_ALT, evidence.best_alt_qual),
                MoleculeClass::N => (OBS_ALLELE_N, 0),
                MoleculeClass::Other | MoleculeClass::Unread => (OBS_ALLELE_OTHER, 0),
            };
            observations.push(Observation {
                variant_index,
                molecule_hash: *molecule_hash,
                allele,
                best_qual,
                min_mapq: evidence.min_mapq,
            });
        }

        // Count every fragment in dpf regardless of consensus outcome.
        // Discarded fragments (ambiguous R1-vs-R2 within quality threshold)
        // are still real molecules — tracking them in dpf makes the gap
        // dpf - (rdf + adf) a useful quality metric for the locus.
        counts.dpf += 1;

        if frag_ref {
            counts.rdf += 1;
            // Use REF-specific orientation (strand of best REF evidence)
            if let Some(ori) = evidence.ref_orientation() {
                if ori { counts.rdf_fwd += 1; } else { counts.rdf_rev += 1; }
            }
        } else if frag_alt {
            counts.adf += 1;
            // Use ALT-specific orientation (strand of best ALT evidence)
            if let Some(ori) = evidence.alt_orientation() {
                if ori { counts.adf_fwd += 1; } else { counts.adf_rev += 1; }
            }
        }

        // mFSD: classify fragment into size class vectors (only when --mfsd is on;
        // an output-aware gate — leaves the size vectors empty otherwise)
        if let Some(sz) = evidence.insert_size {
            if mfsd && (50..=1000).contains(&sz) {
                let sz_f = sz as f64;
                match class {
                    MoleculeClass::Ref => ref_sizes.push(sz_f),
                    MoleculeClass::Alt => alt_sizes.push(sz_f),
                    MoleculeClass::N => n_sizes.push(sz_f),
                    MoleculeClass::Other => nonref_sizes.push(sz_f),
                    // No readable allele, so no size class.
                    MoleculeClass::Unread => {}
                }
            }
        }
    }

    // ── STRAND BIAS
    let (sb_pval, sb_or) =
        fisher_strand_bias(counts.rd_fwd, counts.rd_rev, counts.ad_fwd, counts.ad_rev);
    counts.sb_pval = sb_pval;
    counts.sb_or = sb_or;

    let (fsb_pval, fsb_or) = fisher_strand_bias(
        counts.rdf_fwd, counts.rdf_rev, counts.adf_fwd, counts.adf_rev,
    );
    counts.fsb_pval = fsb_pval;
    counts.fsb_or = fsb_or;

    // ── mFSD Statistics — only when requested (output-aware gate). When off,
    // the size vectors are empty and all mFSD fields stay at their BaseCounts default;
    // the writers omit the mFSD columns and the post-counting BH-FDR pass skips them.
    if mfsd {
        compute_mfsd_stats(&mut counts, ref_sizes, alt_sizes, nonref_sizes, n_sizes, variant);
    }

    warn_sw_fallback(variant, counts.sw_fallback_reads);
    let d = counts.decisions;
    warn_unjudged(variant, d.alt_unjudged, d.carrier_fallback);

    // Per-phase classification breakdown, and which rule decided the depth reads
    debug!(
        "Phase stats {}:{} {}>{}: P0={} P1={} P2={} P2.5={} P3={} splice_skip_excluded={} \
         sw_fallback={} clip_candidates={} | withdrawn ref={} alt={} (unjudged {}) \
         alt_by_bases={} carrier judged={} fallback={} junction judged={} sibling ref_excluded={} \
         alt_claimed={} clip_admitted={} mate_told={} ({} backend, {} reads overlapping the window)",
        variant.chrom, variant.pos + 1, variant.ref_allele, variant.alt_allele,
        phase_counts[0], phase_counts[1], phase_counts[2], phase_counts[3], phase_counts[4],
        counts.splice_skip_excluded, counts.sw_fallback_reads, counts.clip_candidates,
        d.ref_withdrawn, d.alt_withdrawn, d.alt_unjudged, d.alt_by_bases, d.carrier_judged,
        d.carrier_fallback, d.junction_judged, d.sibling_ref_excluded, d.sibling_alt_claimed, d.clip_admitted, d.mate_told,
        match backend {
            AlignmentBackend::SmithWaterman => "SW",
            AlignmentBackend::PairHMM { .. } => "HMM",
        },
        reads_considered,
    );

    Ok((counts, observations, told))
}


/// Build the REF and ALT haplotypes of `v` restricted to the genomic
/// window `[w_lo, w_hi)`. Requires the variant's (genomic) ref_context to
/// cover the window and the window to contain the full event span —
/// otherwise the comparison would be lopsided and the caller keeps the
/// read's classification.
fn window_haplotypes(v: &Variant, w_lo: i64, w_hi: i64) -> Option<(Vec<u8>, Vec<u8>)> {
    let ctx = v.ref_context.as_ref()?.as_bytes();
    let cs = v.ref_context_start;
    let ce = cs + ctx.len() as i64;
    let span_end = v.pos + v.ref_allele.len() as i64;
    if w_lo < cs || w_hi > ce || w_lo > v.pos || w_hi < span_end {
        return None;
    }
    let left = &ctx[(w_lo - cs) as usize..(v.pos - cs) as usize];
    let right = &ctx[(span_end - cs) as usize..(w_hi - cs) as usize];
    let mut ref_hap = Vec::with_capacity(left.len() + v.ref_allele.len() + right.len());
    ref_hap.extend_from_slice(left);
    ref_hap.extend_from_slice(v.ref_allele.as_bytes());
    ref_hap.extend_from_slice(right);
    let mut alt_hap = Vec::with_capacity(left.len() + v.alt_allele.len() + right.len());
    alt_hap.extend_from_slice(left);
    alt_hap.extend_from_slice(v.alt_allele.as_bytes());
    alt_hap.extend_from_slice(right);
    Some((ref_hap, alt_hap))
}

/// Mask sub-threshold and N bases to a sentinel byte that matches no
/// haplotype base: the contest then charges them equally against every
/// candidate instead of letting sequencing noise coincidentally vote for
/// one — the same bases the BQ-aware classification masked (cross-backend
/// quality contract).
fn mask_low_qual(seq: &mut [u8], quals: &[u8], min_baseq: u8) {
    for (b, &q) in seq.iter_mut().zip(quals.iter()) {
        if q < min_baseq || *b == b'N' || *b == b'n' {
            *b = 0;
        }
    }
}

/// The co-annotated siblings whose change lies where `variant`'s REF is read: its
/// discrimination window, and for a long deletion only the part REF's junction window
/// reads. Past that window nothing is read, for either allele, and no ALT molecule
/// holds the deleted bases, so a sibling further in would take REF reads alone; the
/// flank bases before the anchor both windows read, so a sibling there would too.
fn ref_guard_siblings<'a>(variant: &Variant, siblings: &'a [Variant]) -> Vec<&'a Variant> {
    let (lo, hi) = window::discrimination_window(variant);
    let span = junction::ref_window_span(variant).map_or((lo, hi), |(a, b)| (a.max(lo), b.min(hi)));
    // A long delins's core is as a long deletion's deleted bases (RJ-24, extended): a
    // substitution there changes bases only REF's molecules hold and is a context of them,
    // so its carriers keep their REF call.
    let core = window::delins_core(variant.pos, &variant.ref_allele, &variant.alt_allele);
    window::siblings_in_span(span, siblings).into_iter().filter(|s| !window::in_core(core, s)).collect()
}

/// Whether a read classified REF for `variant` (or whose REF call was
/// withdrawn as uninformative, or for another allele of REF's length, or that the
/// exact-carrier rule calls neither) is ALT for a co-annotated sibling whose change
/// lies where `variant`'s REF is read
/// (`window_siblings`, from
/// `ref_guard_siblings`). Such a read
/// carries a different allele where this row's REF is read, so it is not REF
/// testimony here. A carrier of a sibling elsewhere in the group shows the
/// reference across every base that could tell this row's alleles apart, and
/// stays REF (as IGV shows it, and as GATK counts REF at a site unless an
/// event overlaps it). Callers apply this before fragment evidence, so REF
/// reads and REF fragments exclude the same molecules.
#[allow(clippy::too_many_arguments)]
fn sibling_claims_ref<F: Fn(u8, u8) -> i32>(
    record: &Record,
    variant: &Variant,
    result: &ClassifyResult,
    window_siblings: &[&Variant],
    quals: &[u8],
    min_baseq: u8,
    alt_aligner: &mut Aligner<F>,
    ref_aligner: &mut Aligner<F>,
    backend: &AlignmentBackend,
    rules: &carrier::ReadRules,
) -> bool {
    // the exact-carrier rule's neither reads too: a read whose bases show a sibling's
    // event where this row's REF is read is that event's, partial evidence here (RJ-5,
    // operator 2026-10-15)
    if !result.is_ref && !result.uninformative && !result.ref_untold && (!result.carrier_judged || result.is_alt) {
        return false;
    }
    for sib in window_siblings {
        let sib_result = check_allele_with_qual(
            record, sib, &[], quals, min_baseq, alt_aligner, ref_aligner, backend, rules,
        );
        // (a sibling's ALT call a grown run's masked base left depth only is its ALT as far as the read's
        // confident bases go: no REF here either; nor is an MNV sibling's read whose block is its ALT, the
        // run beside the block of another length or untold: its own bases carry the MNV's change, wherever
        // the alignment put them, RJ-36)
        let block_alt = |b: Option<RunUntold>| matches!(b, Some(RunUntold::Alt(_)));
        if sib_result.is_alt || sib_result.grown_masked || block_alt(sib_result.run_untold) || block_alt(sib_result.other_run_block) {
            trace!(
                "Multi-allelic guard: read={} is ALT for sibling {}>{} at {}:{} inside the \
                 window of {}>{} — excluded from its REF",
                read_name(record), sib.ref_allele, sib.alt_allele, sib.chrom, sib.pos + 1,
                variant.ref_allele, variant.alt_allele,
            );
            return true;
        }
    }
    false
}

/// Multi-allelic AD-claiming guard: decide whether a representation-tolerant
/// ALT classification really belongs to this row at a co-annotated locus.
///
/// Representation-tolerant matching (windowed matches at shifted
/// placements, BQ-masked comparison, PairHMM alignment) lets one physical
/// event satisfy several co-annotated rows in the same tract — and lets
/// unannotated same-tract ladder events be absorbed as ALT — so without
/// this guard the per-locus AD sum exceeds the number of distinct ALT
/// molecules (measured 2-5x at a real hypermutation cluster; sign-out uses
/// exclusive assignment).
///
/// Anchor-exact evidence (Phase 0: a structural CIGAR op at the annotated
/// left-aligned position, or a direct SNP base observation) is never
/// contested — a molecule genuinely carrying two anchor-exact ops counts
/// full AD on both rows. Everything else faces three demotion tests, each
/// decisive for a distinct failure mode measured on signed-out data:
///
/// 1. **REF test** (foreign events): over the read-covered slice of this
///    variant's genomic context, the read's reconstruction must explain
///    strictly better with the row's ALT haplotype than its REF haplotype
///    (Levenshtein). A read carrying only an event in the flanks ties or
///    favors REF → demote. Not for an exact-carrier call: its bases already
///    weighed REF against ALT wherever the read could lie, and the aligned
///    slice of a carrier written a unit off reads as REF. Its contest with
///    the siblings is judged by its bases placed whole
///    ([`carrier::sibling_by_bases`]); Tests 2 and 3 only where no allele
///    places it.
/// 2. **Probabilistic pure indel** (unannotated ladders): an
///    Alignment-phase (Phase 3) ALT on a *pure* indel row carries no
///    matching structural op at any position — in a contested tract that
///    is ambiguity (PairHMM absorbs D11 into a D14 row because 3 edits
///    beat 11), so demote. Complex/MNP rows are exempt: the exact-carrier
///    rule judges their carriers by their own bases.
/// 3. **Strictly-better sibling** (same-tract competitors): over a window
///    covering both spans, a sibling whose ALT haplotype explains the
///    read at strictly lower cost claims it. Equal cost means equivalent
///    representations of the same event (e.g. a delins double-annotated
///    as an insertion) — both rows keep the read rather than zeroing one.
///
/// Demoted reads surface as partial evidence (any_alt/partial_alt) and are
/// excluded from AD and ADF (the caller downgrades before fragment
/// evidence). Reads that do not fully span the event, or splice-poisoned
/// windows, keep their classification. Isolated variants are untouched.
fn sibling_claims_alt(
    record: &Record,
    variant: &Variant,
    result: &ClassifyResult,
    sibling_variants: &[Variant],
    quals: &[u8],
    min_baseq: u8,
    rules: &carrier::ReadRules,
) -> bool {
    if !result.is_alt || sibling_variants.is_empty() {
        return false;
    }
    if result.phase == ClassifyPhase::Structural {
        return false;
    }
    // The exact-carrier rule weighed REF against ALT by the read's bases wherever it could
    // lie: the sibling contest is judged by its bases too, and the aligned REF test (Test
    // 1) is not run for it. A read no allele places whole is left to Tests 2 and 3.
    let by_bases = result.carrier_judged;
    if by_bases {
        if let Some(claimed) = carrier::sibling_by_bases(record, variant, sibling_variants, quals, min_baseq, rules) {
            return claimed;
        }
    }

    let read_lo = record.pos();
    let read_hi = ref_end(record);
    let own_ctx_end = variant.ref_context_start
        + variant.ref_context.as_ref().map_or(0, |c| c.len() as i64);
    let w_lo = read_lo.max(variant.ref_context_start);
    let w_hi = read_hi.min(own_ctx_end);

    // Test 1: the read's window must favor ALT strictly over REF.
    let (ref_hap, alt_hap) = match window_haplotypes(variant, w_lo, w_hi) {
        Some(h) => h,
        None => return false,
    };
    let mut recon = reconstruct_span(record, quals, w_lo, w_hi);
    if recon.splice_skip || recon.seq.is_empty() {
        return false;
    }
    let recon_quals = std::mem::take(&mut recon.quals);
    mask_low_qual(&mut recon.seq, &recon_quals, min_baseq);
    let cost_alt = levenshtein(&recon.seq, &alt_hap);
    let cost_ref = levenshtein(&recon.seq, &ref_hap);
    if !by_bases && cost_alt >= cost_ref {
        trace!(
            "AD-claiming guard: read={} ALT for {}>{} at {}:{} not favored over REF \
             (ALT cost {} vs REF cost {}) — partial_alt, not ad",
            read_name(record), variant.ref_allele, variant.alt_allele,
            variant.chrom, variant.pos + 1, cost_alt, cost_ref,
        );
        return true;
    }

    // Test 2: probabilistic call on a pure indel row. Known tradeoff: a true
    // carrier whose only evidence is soft-clipped (no I/D op anywhere) is
    // also demoted here — measured to be a rare sensitivity tail (clip
    // survey: 12/12 ITD loci I-op-dominant), it stays visible as
    // partial_alt, and clip rescue is tracked separately (CLIP_CANDIDATES).
    // Pure = anchor-preserved
    // deletion/insertion; a delins that merely has a 1-base side (e.g.
    // CAG>T) is complex and exempt (the exact-carrier rule judges its carriers by
    // their own bases).
    if result.phase == ClassifyPhase::Alignment && window::is_pure_indel(&variant.ref_allele, &variant.alt_allele) {
        trace!(
            "AD-claiming guard: read={} alignment-phase ALT on pure indel {}>{} at {}:{} \
             in a co-annotated cluster (no structural op) — partial_alt, not ad",
            read_name(record), variant.ref_allele, variant.alt_allele,
            variant.chrom, variant.pos + 1,
        );
        return true;
    }

    // Test 3: a sibling that explains the read strictly better claims it. One
    // that explains it exactly, as this row's ALT does (the two alleles differ
    // only at bases the read has masked), leaves it ambiguous: it is either
    // allele, so it is neither row's AD.
    for sib in sibling_variants {
        let sib_ctx_end = sib.ref_context_start
            + sib.ref_context.as_ref().map_or(0, |c| c.len() as i64);
        let s_lo = w_lo.max(sib.ref_context_start);
        let s_hi = w_hi.min(sib_ctx_end);
        let own_hap_s = match window_haplotypes(variant, s_lo, s_hi) {
            Some((_, a)) => a,
            None => continue,
        };
        let sib_hap_s = match window_haplotypes(sib, s_lo, s_hi) {
            Some((_, a)) => a,
            None => continue,
        };
        let recon_s = if (s_lo, s_hi) == (w_lo, w_hi) {
            recon.seq.clone()
        } else {
            let mut r = reconstruct_span(record, quals, s_lo, s_hi);
            if r.splice_skip || r.seq.is_empty() {
                continue;
            }
            let rq = std::mem::take(&mut r.quals);
            mask_low_qual(&mut r.seq, &rq, min_baseq);
            r.seq
        };
        let own_c = levenshtein(&recon_s, &own_hap_s);
        let sib_c = levenshtein(&recon_s, &sib_hap_s);
        if sib_c < own_c || (equal_but_masked(&recon_s, &own_hap_s) && equal_but_masked(&recon_s, &sib_hap_s)) {
            trace!(
                "AD-claiming guard: read={} ALT for {}>{} at {}:{} (cost {}) claimed by \
                 sibling {}>{} at {}:{} (cost {}) — partial_alt, not ad",
                read_name(record), variant.ref_allele, variant.alt_allele,
                variant.chrom, variant.pos + 1, own_c,
                sib.ref_allele, sib.alt_allele,
                sib.chrom, sib.pos + 1, sib_c,
            );
            return true;
        }
    }
    false
}

/// Whether a reconstructed read equals a haplotype base for base, its masked
/// bases (0, from `mask_low_qual`) matching anything.
fn equal_but_masked(read: &[u8], hap: &[u8]) -> bool {
    read.len() == hap.len() && read.iter().zip(hap).all(|(&r, &h)| r == 0 || r.eq_ignore_ascii_case(&h))
}

/// Minimum soft-clip length for an insertion clip candidate: shorter clips
/// are routine adapter/quality trimming, not unaligned inserted sequence.
const CLIP_CANDIDATE_MIN_LEN: u32 = 8;

/// Slack (bp) added to the insert length when bounding where a
/// clip-represented tandem-duplication carrier's clip boundary can land
/// relative to the anchor.
const CLIP_REACH_SLACK: i64 = 10;

/// Insertion loci only: count a first-class read carrying a clip candidate.
/// Shared by the read loops and called right after
/// classification — deliberately before the anchor-overlap gate, because a
/// clip-represented tandem-duplication carrier can align entirely past the
/// anchor (its clip covers the inserted copy) and still be the evidence the
/// CLIP_CANDIDATES flag points at.
fn tally_clip_candidate(
    counts: &mut BaseCounts,
    record: &Record,
    variant: &Variant,
    first_class: bool,
) {
    let ins_len = variant.alt_allele.len() as i64 - variant.ref_allele.len() as i64;
    if first_class && ins_len > 0 {
        let reach = ins_len + CLIP_REACH_SLACK;
        if has_clip_boundary_in(record, variant.pos - reach, variant.pos + reach) {
            counts.clip_candidates += 1;
        }
    }
}

/// Whether the read has a soft clip of at least `CLIP_CANDIDATE_MIN_LEN`
/// whose boundary (the reference position where the clipped bases would
/// continue the alignment) lies in `[lo, hi]`. Hard clips at the read ends
/// are skipped when locating the soft clip.
fn has_clip_boundary_in(record: &Record, lo: i64, hi: i64) -> bool {
    let (lead, tail) = soft_clips(record);
    (lead >= CLIP_CANDIDATE_MIN_LEN && (lo..=hi).contains(&record.pos()))
        || (tail >= CLIP_CANDIDATE_MIN_LEN && (lo..=hi).contains(&ref_end(record)))
}

/// Once per counting pass: rows the rules can only judge degraded. Prep rejects
/// or prepares every such row, so these come from callers passing unprepared
/// variants to the engine directly.
fn warn_degraded_variants(variants: &[Variant]) {
    let empty = |v: &&Variant| v.ref_allele.is_empty() || v.alt_allele.is_empty();
    let unprepared = variants
        .iter()
        .filter(|v| !empty(v) && v.ref_allele.len() != v.alt_allele.len() && v.ref_context.is_none())
        .count();
    if unprepared > 0 {
        warn!(
            "{} insertion, deletion or complex variant(s) carry no prepared reference context \
             (not prepared against a FASTA, or prep failed): the rules that read the reference \
             around the event run degraded for them",
            unprepared,
        );
    }
    let degenerate = variants
        .iter()
        .filter(|v| v.ref_allele.len() > 1 && v.ref_allele.eq_ignore_ascii_case(&v.alt_allele))
        .count();
    if degenerate > 0 {
        warn!(
            "{} MNP row(s) have REF equal to ALT: no read can show either allele, so they count \
             depth only",
            degenerate,
        );
    }
    let empties = variants.iter().filter(empty).count();
    if empties > 0 {
        warn!(
            "{} row(s) have an empty allele: no read can show it, so they count depth only",
            empties,
        );
    }
}

/// Once per variant: reads a rule could not judge for want of reference around
/// the event, so their loss is never silent.
fn warn_unjudged(variant: &Variant, alt_unjudged: u64, carrier_fallback: u64) {
    if alt_unjudged > 0 {
        warn!(
            "{}:{} {}>{}: {} ALT read(s) span neither informative window and could not be judged \
             by their bases: no prepared reference holds the event (the variant was not \
             prepared against a FASTA, or failed prep), or the base that would decide lies \
             past the prepared reference's end (a contig edge, or a short fetch) — counted \
             as depth only",
            variant.chrom, variant.pos + 1, variant.ref_allele, variant.alt_allele, alt_unjudged,
        );
    }
    if carrier_fallback > 0 {
        let by = match window::allele_kind(&variant.ref_allele, &variant.alt_allele) {
            Some(AlleleKind::Insertion | AlleleKind::Deletion) => "the CIGAR checks",
            _ => "the previous complex classifier",
        };
        warn!(
            "{}:{} {}>{}: {} read(s) could not be judged by the exact-carrier rule: {} — \
             classified by {}",
            variant.chrom, variant.pos + 1, variant.ref_allele, variant.alt_allele, carrier_fallback,
            carrier::unjudged_reason(variant), by,
        );
    }
}

/// One WARN per variant when depth reads could not be evaluated by the
/// PairHMM backend's pangenomic haplotype matrix. The Smith-Waterman fallback
/// is kept (operator decision) but must not be silent: it only fires when the
/// variant's reference context is missing or does not contain it, i.e.
/// upstream input was malformed. Without any context no scorer can run, so
/// those reads end NEITHER — the message says which outcome applied.
fn warn_sw_fallback(variant: &Variant, n: u32) {
    if n > 0 {
        let outcome = if variant.ref_context.is_none() {
            "no scorer can run without a reference context, so they were left NEITHER"
        } else {
            "they were scored by the Smith-Waterman fallback instead (NEITHER where SW \
             could not run either)"
        };
        warn!(
            "{}:{} {}>{}: {} read(s) could not be evaluated by the pangenomic haplotype \
             matrix ({}); {} — flagged SW_FALLBACK({})",
            variant.chrom, variant.pos + 1, variant.ref_allele, variant.alt_allele,
            n, super::pangenome::matrix_failure_reason(variant), outcome, n,
        );
    }
}

/// The exon edges near a variant: the annotated intron boundaries and the junctions
/// the reads over its window splice at (an unannotated junction the data show is an
/// edge too), as exon starts (intron ends) and exon ends (intron first bases).
fn clip_edges<R: Reads + ?Sized>(variant: &Variant, read_cache: &R, annotation: &Option<std::sync::Arc<AnnotationIndex>>) -> (Vec<i64>, Vec<i64>) {
    // Annotated boundaries this far from the read window cannot meet a clip.
    const REACH: i64 = 1000;
    let (v_start, v_end) = window::read_window(variant);
    let chrom = crate::shared::contig::normalize_contig(&variant.chrom);
    let (mut starts, mut ends) = annotation.as_ref().map_or_else(Default::default, |a| {
        (a.exon_starts_in(&chrom, v_start - REACH, v_end + REACH), a.exon_ends_in(&chrom, v_start - REACH, v_end + REACH))
    });
    for record in read_cache.meeting(v_start, v_end) {
        if lies_outside(record, (v_start, v_end)) {
            continue;
        }
        for (n0, n1) in rna::extract_splice_junctions(record) {
            ends.push(n0);
            starts.push(n1);
        }
    }
    (starts, ends)
}

/// Whether the mapping rule admits a read to the counts: MAPQ at least
/// `min_mapq`, or in RNA a unique mapper (`NH:i:1`) below it
/// (`rna::is_valid_rna_alignment`).
fn mapping_admits(record: &Record, mode: &str, min_mapq: u8) -> bool {
    if mode == "rna" {
        rna::is_valid_rna_alignment(record, min_mapq)
    } else {
        record.mapq() >= min_mapq
    }
}

/// Whether a read is one the read-level counts read: a first-class record (not
/// secondary or supplementary) the mapping rule admits and, under RNA
/// strandedness enforcement, a sense read.
fn counted_read(
    record: &Record,
    variant: &Variant,
    mode: &str,
    enforce_strandedness: bool,
    strandedness: rna::Strandedness,
    min_mapq: u8,
) -> bool {
    let first_class = !(record.is_secondary() || record.is_supplementary());
    let antisense_excluded =
        mode == "rna" && enforce_strandedness && !rna::is_sense_strand(record, variant.gene_strand, strandedness);
    first_class && !antisense_excluded && mapping_admits(record, mode, min_mapq)
}

/// A REF call on an insertion or deletion stands only when the read is
/// informative (`window::read_is_informative`). A read that starts or ends
/// inside the repeat tract matches both alleles (the aligner places no gap
/// either way), so it counts toward depth and fragment depth but is neither
/// REF nor ALT. The anchor quality and any nearby-indel evidence are kept.
fn ref_needs_the_window(record: &Record, variant: &Variant, mut result: ClassifyResult) -> ClassifyResult {
    if result.is_ref && !window::read_is_informative(record, variant) {
        trace!(
            "{}:{} {}>{} read={}: no aligned block of {:?} spans an informative window {:?} (0-based) \
             — uninformative, not REF",
            variant.chrom, variant.pos + 1, variant.ref_allele, variant.alt_allele, read_name(record),
            crate::shared::bam_utils::aligned_blocks(record), window::informative_windows(variant),
        );
        result.is_ref = false;
        result.is_structural = false;
        result.uninformative = true;
        result.ref_withdrawn = true;
    }
    result
}

/// An ALT call on an insertion or deletion from a read that spans neither of the
/// informative windows read on the ALT haplotype (`window::alt_read_is_informative`)
/// stands only when the read's own bases tell the alleles apart
/// (`window::alt_bases_discriminate`). The CIGAR's gap alone is placement: a
/// carrier ending inside the repeat holds only bases both alleles share, so it
/// counts toward depth and fragment depth but is neither REF nor ALT (the REF
/// side's rule, on the ALT side). A read whose bases discriminate (a truncated
/// long insertion's carrier, whose insert consumes the read's span) keeps its ALT.
fn alt_needs_the_window(
    record: &Record,
    variant: &Variant,
    quals: &[u8],
    min_baseq: u8,
    mut result: ClassifyResult,
) -> ClassifyResult {
    if !result.is_alt {
        return result;
    }
    let kept = |why: &str| {
        trace!(
            "{}:{} {}>{} read={}: ALT kept — {}",
            variant.chrom, variant.pos + 1, variant.ref_allele, variant.alt_allele, read_name(record), why,
        );
    };
    if window::alt_read_is_informative(record, variant, quals, min_baseq) {
        kept("it spans an ALT-side window");
        return result;
    }
    let judged = window::alt_bases_discriminate(record, variant, quals, min_baseq);
    if judged == Some(true) {
        kept("its own bases tell the alleles apart");
        result.alt_by_bases = true;
        return result;
    }
    let why = match judged {
        Some(_) => "its bases fit both alleles",
        None if variant.event_ref.is_none() && variant.ref_context.is_none() => {
            "no prepared reference to read its bases against"
        }
        None => "the prepared reference ends before the base that would decide",
    };
    trace!(
        "{}:{} {}>{} read={}: no aligned block of {:?} spans an ALT-side window around {:?} (0-based) \
         and {} — uninformative, not ALT",
        variant.chrom, variant.pos + 1, variant.ref_allele, variant.alt_allele, read_name(record),
        crate::shared::bam_utils::aligned_blocks(record), window::change_interval(variant), why,
    );
    result.is_alt = false;
    result.is_structural = false;
    result.has_nearby_evidence = false;
    result.partial_match_count = 0;
    result.uninformative = true;
    result.alt_withdrawn = true;
    result.alt_unjudged = judged.is_none();
    result
}


/// A read's call at a variant under the row's read judgment (`rules.judge`): the
/// haplotype judge after the splice-skip triage, or the size-specific rules
/// ([`check_allele_with_qual`]).
#[allow(clippy::too_many_arguments)]
fn classify_read<F: Fn(u8, u8) -> i32>(
    record: &Record,
    variant: &Variant,
    siblings: &[Variant],
    quals: &[u8],
    min_baseq: u8,
    alt_aligner: &mut Aligner<F>,
    ref_aligner: &mut Aligner<F>,
    backend: &AlignmentBackend,
    rules: &carrier::ReadRules,
) -> ClassifyResult {
    match rules.judge {
        judge::ReadJudge::Haplotype => {
            splice_skip_triage(record, variant).unwrap_or_else(|| judge::classify(record, variant, quals, min_baseq, rules))
        }
        judge::ReadJudge::Rules => {
            check_allele_with_qual(record, variant, siblings, quals, min_baseq, alt_aligner, ref_aligner, backend, rules)
        }
    }
}

/// Check if a read supports the reference or alternate allele.
/// Returns `ClassifyResult` containing (is_ref, is_alt, base_quality, phase)
/// where base_quality is the quality score at the variant position
/// (used for fragment consensus) and phase indicates which classification
/// stage resolved the read.
///
/// Each variant-type handler returns quality directly from its own CIGAR
/// walk, ensuring correct quality extraction even for reads carrying
/// indels at the variant position.
///
/// The `alt_aligner` and `ref_aligner` are reusable SW aligners created
/// once per variant in the read loop and threaded through to avoid per-read
/// allocation (indelpost pattern).
#[allow(clippy::too_many_arguments)]
fn check_allele_with_qual<F: Fn(u8, u8) -> i32>(
    record: &Record,
    variant: &Variant,
    siblings: &[Variant],
    quals: &[u8],
    min_baseq: u8,
    alt_aligner: &mut Aligner<F>,
    ref_aligner: &mut Aligner<F>,
    backend: &AlignmentBackend,
    rules: &carrier::ReadRules,
) -> ClassifyResult {
    // Splice-skip triage first: a read whose CIGAR N spans every
    // discriminating position observes nothing at this locus and must not
    // testify for either allele (or count depth — the engine skips
    // covers_locus=false reads entirely). Checked before dispatch so no
    // checker's anchor-based fast path can read an asserted splice as REF.
    // Reads without N ops return None immediately, so DNA classification
    // pays one CIGAR-flag scan and nothing else.
    if let Some(result) = splice_skip_triage(record, variant) {
        return result;
    }

    // Dispatch on the alleles (`window::allele_kind`), never on the variant_type
    // label, which callers write inconsistently (e.g. "COMPLEX" for what is a pure
    // deletion after normalization).
    trace!(
        "check_allele {}:{} {}>{} read={}",
        variant.chrom, variant.pos + 1, variant.ref_allele, variant.alt_allele, read_name(record),
    );
    let Some(kind) = window::allele_kind(&variant.ref_allele, &variant.alt_allele) else {
        // A row with an empty allele shows no allele (prep rejects such rows; the
        // counting pass warns once about any passed to it directly).
        return ClassifyResult::neither(ClassifyPhase::Structural);
    };

    if kind == AlleleKind::Snv {
        // SNP: single base substitution — no Phase 3 needed
        check_snp(record, variant, quals, min_baseq)
    } else if kind == AlleleKind::Mnp && carrier::indel_at_block(record, variant) {
        // An MNP read with an indel in or right beside the block (an aligner may
        // write a shifted block as an insertion before it and a deletion after):
        // it counts only if its own bases carry the whole allele (exact-carrier rule).
        let route = "an MNP read with an indel at the block";
        classify_complex(record, variant, route, siblings, quals, min_baseq, alt_aligner, ref_aligner, backend, rules)
    } else if kind == AlleleKind::Mnp {
        // MNP: selective discriminating-position quality gate with no Phase 3 fallback.
        let mnp = check_mnp(record, variant, quals, min_baseq);
        // A read an aligner wrote with its gap off the block is judged by its own bases, as one
        // written with the gap at the block (RJ-4, judged by bases): where its gaps change the length
        // of a run beside the block, it is another allele (or depth only, where no base it reads tells
        // it from REF and the ALT), whatever its block where the alignment places it (RJ-36; decided).
        // Where they leave its length as it is, its bases decide only over a block the alignment reads
        // REF, another allele or none confidently: an ALT read keeps its call, and REF changes only to
        // ALT.
        if let Some((result, run)) = by_mnv_block(record, variant, quals, min_baseq, rules) {
            let aligned_ref = matches!(mnp, MnpResult::Ref(..));
            let off_alt = matches!(mnp, MnpResult::Ref(..) | MnpResult::ThirdAllele(..) | MnpResult::LowQuality(..));
            if run || (off_alt && (result.is_alt || (result.is_ref && !aligned_ref))) {
                return result;
            }
        }
        match mnp {
            MnpResult::Ref(_, had_n)
                if rules.guard.and_then(|g| g.get(variant)).is_some_and(|g| {
                    !carrier::tells_others_aligned(record, quals, min_baseq, variant, g, carrier::Side::Ref)
                }) =>
            {
                // A REF read counts only if it tells REF from every other allele of its
                // length at the locus (RJ-25): that allele or REF, no evidence for ALT.
                trace!("MNP: no base read tells REF from another allele of its length → neither");
                let mut r = ClassifyResult::neither(ClassifyPhase::MaskedCompare);
                r.has_n_base = had_n;
                r.ref_untold = true;
                r
            }
            MnpResult::Ref(q, had_n) => {
                let mut r = ClassifyResult::is_ref(q, ClassifyPhase::MaskedCompare);
                r.has_n_base = had_n;
                r
            }
            MnpResult::Alt(q, had_n, _)
                if rules
                    .guard
                    .and_then(|g| g.get(variant))
                    .is_some_and(|g| !carrier::tells_others_aligned(record, quals, min_baseq, variant, g, carrier::Side::Alt)) =>
            {
                // An ALT read counts only if it tells the ALT from every other allele
                // of its length at the locus (RJ-25): one leaving a differing base
                // unread, or one spelling another allele where the ALT keeps the
                // reference's base, which this check does not compare.
                trace!("MNP: no base read tells the ALT from another allele of its length → neither, partial");
                let mut r = ClassifyResult::neither_with_nearby(q, ClassifyPhase::MaskedCompare);
                r.has_n_base = had_n;
                r
            }
            MnpResult::Alt(q, had_n, confirmed) => {
                let mut r = ClassifyResult::is_alt(q, ClassifyPhase::MaskedCompare);
                r.has_n_base = had_n;
                r.mnp_confirmed = confirmed;
                r
            }
            MnpResult::LowQuality(partial, had_n) => {
                // After masked per-position evaluation, LowQuality means ALL
                // discriminating positions were masked (BQ < min_baseq or N).
                // Do NOT route to check_complex: PairHMM/SW is designed for
                // indel realignment, not MNP classification, and is biased
                // toward REF for multi-base substitutions.
                // C++ GBCMS (baseCountDNP) has no fallback — reads are simply
                // not counted. Match that behavior.
                // Fragment impact: observe(false, false) → DPF++ but not
                // RDF/ADF. If mate read provides evidence, mate's call wins.
                // `partial` carries positions_matching_alt for partial_alt counting.
                trace!(
                    "MNP LowQuality: all discriminating positions masked, partial_alt_positions={}, had_n={}",
                    partial, had_n
                );
                ClassifyResult::neither_with_partial(ClassifyPhase::MaskedCompare, partial, had_n)
            }
            MnpResult::ThirdAllele(partial, had_n) => {
                // Unmasked positions show mixed REF/ALT or third-allele bases.
                // `partial` carries positions_matching_alt for partial_alt counting.
                if partial > 0 {
                    trace!(
                        "MNP ThirdAllele with {} positions matching ALT (partial evidence), had_n={}",
                        partial, had_n
                    );
                }
                ClassifyResult::neither_with_partial(ClassifyPhase::MaskedCompare, partial, had_n)
            }
            MnpResult::Structural => {
                // The read carries an indel or clip at the MNP: it counts only if
                // its own bases carry the whole allele (exact-carrier rule).
                let route = "an MNP read with an indel or clip at the block";
                classify_complex(record, variant, route, siblings, quals, min_baseq, alt_aligner, ref_aligner, backend, rules)
            }
        }
    } else if kind == AlleleKind::Insertion {
        // A pure insertion is judged by its bases (the exact-carrier rule, RJ-27); where
        // the rule cannot judge it (no prepared reference, or one without the event's
        // flank), the CIGAR-based fast paths, then backend-aware Phase 3
        if let Some(result) = by_bases(record, variant, "a pure insertion", quals, min_baseq, rules) {
            return result;
        }
        let result = check_insertion(record, variant, siblings, quals, min_baseq, alt_aligner, ref_aligner, backend);
        fell_back(record, variant, ref_needs_the_window(record, variant, alt_needs_the_window(record, variant, quals, min_baseq, result)))
    } else if kind == AlleleKind::Deletion && junction::judges(variant) {
        // A deletion of 50+ bp: judged by its bases at the POS breakpoint, however
        // the aligner wrote it (RJ-24); the CIGAR checks only when the prepared
        // reference cannot hold its windows.
        if let Some(mut result) = junction::classify(record, variant, quals, min_baseq, rules) {
            result.junction_judged = true;
            trace!(
                "{}:{} {}>{} read={}: junction judge: ref={} alt={} nearby={} uninformative={} \
                 clip_admissible={}",
                variant.chrom, variant.pos + 1, variant.ref_allele, variant.alt_allele, read_name(record),
                result.is_ref, result.is_alt, result.has_nearby_evidence, result.uninformative,
                result.clip_admissible,
            );
            return result;
        }
        trace!(
            "{}:{} {}>{} read={}: the prepared reference cannot hold the junction windows → CIGAR checks",
            variant.chrom, variant.pos + 1, variant.ref_allele, variant.alt_allele, read_name(record),
        );
        let result = check_deletion(record, variant, siblings, quals, min_baseq, alt_aligner, ref_aligner, backend);
        ref_needs_the_window(record, variant, alt_needs_the_window(record, variant, quals, min_baseq, result))
    } else if kind == AlleleKind::Deletion {
        // A pure deletion under 50 bp is judged by its bases (RJ-27); where the rule
        // cannot judge it, the CIGAR-based fast paths, then backend-aware Phase 3
        if let Some(result) = by_bases(record, variant, "a pure deletion", quals, min_baseq, rules) {
            return result;
        }
        let result = check_deletion(record, variant, siblings, quals, min_baseq, alt_aligner, ref_aligner, backend);
        fell_back(record, variant, ref_needs_the_window(record, variant, alt_needs_the_window(record, variant, quals, min_baseq, result)))
    } else {
        // Complex, judged by its whole allele with the exact-carrier rule
        // (`classify_complex`), reaching check_complex only when the rule cannot
        // judge the variant:
        // - a one-base REF whose ALT changes it (C>TA, A>CCC) is a delins, not an
        //   insertion of its tail: the insertion check compares only the inserted
        //   bases, so reads that keep the anchor would count ALT;
        // - a deletion whose anchor also changes (GC>T): check_deletion judges the
        //   gap and the deleted bases (ref_allele[1..]) and never reads the anchor,
        //   so it cannot tell such a carrier from a pure-deletion carrier;
        // - a delins with both alleles longer than one base.
        let route = match (variant.ref_allele.len(), variant.alt_allele.len()) {
            (1, _) => "an insertion whose anchor changes",
            (_, 1) => "a deletion whose anchor changes",
            _ => "a delins",
        };
        classify_complex(record, variant, route, siblings, quals, min_baseq, alt_aligner, ref_aligner, backend, rules)
    }
}

/// A complex variant (delins, a deletion whose anchor also changes, an insertion
/// whose ALT changes the anchor such as C>TA, or an MNP read carrying an indel or
/// clip at the block) counts a read only when the read's own bases carry the
/// whole allele: the exact-carrier rule (`carrier`). A variant the rule cannot
/// judge (no prepared reference, or one that does not hold the REF allele or the
/// event with its flank) goes to the previous classifier (`check_complex`); such
/// reads are counted and warned once per variant. `route` names why the read
/// came here, for the trace.
#[allow(clippy::too_many_arguments)]
fn classify_complex<F: Fn(u8, u8) -> i32>(
    record: &Record,
    variant: &Variant,
    route: &str,
    siblings: &[Variant],
    quals: &[u8],
    min_baseq: u8,
    alt_aligner: &mut Aligner<F>,
    ref_aligner: &mut Aligner<F>,
    backend: &AlignmentBackend,
    rules: &carrier::ReadRules,
) -> ClassifyResult {
    if let Some(result) = by_bases(record, variant, route, quals, min_baseq, rules) {
        return result;
    }
    trace!(
        "{}:{} {}>{} read={}: the exact-carrier rule cannot judge ({}) → previous complex classifier",
        variant.chrom, variant.pos + 1, variant.ref_allele, variant.alt_allele, read_name(record), route,
    );
    let mut result = check_complex(record, variant, siblings, quals, min_baseq, alt_aligner, ref_aligner, backend);
    result.carrier_fallback = true;
    result
}

/// A pure indel's read the exact-carrier rule could not judge, classified by the
/// CIGAR checks: counted and warned once per variant as the complex fallback is, so
/// the route is never silent.
fn fell_back(record: &Record, variant: &Variant, mut result: ClassifyResult) -> ClassifyResult {
    trace!(
        "{}:{} {}>{} read={}: the exact-carrier rule cannot judge it → CIGAR checks",
        variant.chrom, variant.pos + 1, variant.ref_allele, variant.alt_allele, read_name(record),
    );
    result.carrier_fallback = true;
    result
}

/// A read judged by the exact-carrier rule (`carrier`), or None when the rule cannot
/// judge the variant. `route` names why the read came here, for the trace.
fn by_bases(
    record: &Record,
    variant: &Variant,
    route: &str,
    quals: &[u8],
    min_baseq: u8,
    rules: &carrier::ReadRules,
) -> Option<ClassifyResult> {
    let mut result = carrier::classify(record, variant, quals, min_baseq, rules)?;
    result.carrier_judged = true;
    trace!(
        "{}:{} {}>{} read={}: exact-carrier rule ({}): ref={} alt={} nearby={} uninformative={} \
         clip_admissible={} read_from_right={} mnp_confirmed={}",
        variant.chrom, variant.pos + 1, variant.ref_allele, variant.alt_allele, read_name(record),
        route, result.is_ref, result.is_alt, result.has_nearby_evidence, result.uninformative,
        result.clip_admissible, result.read_from_right, result.mnp_confirmed,
    );
    Some(result)
}

/// An MNV's read written with its gap off the block, judged by its own bases
/// (`carrier::mnv_block_judged`), with whether its gaps change the length of a run beside the block;
/// or None.
fn by_mnv_block(record: &Record, variant: &Variant, quals: &[u8], min_baseq: u8, rules: &carrier::ReadRules) -> Option<(ClassifyResult, bool)> {
    let (mut result, run) = carrier::mnv_block_judged(record, variant, quals, min_baseq, rules)?;
    result.carrier_judged = true;
    trace!(
        "{}:{} {}>{} read={}: an MNV read with its gap off the block, judged by its own bases: ref={} alt={} another run length={}",
        variant.chrom, variant.pos + 1, variant.ref_allele, variant.alt_allele, read_name(record), result.is_ref, result.is_alt, run,
    );
    Some((result, run))
}

/// Smith-Waterman scoring for the read classifiers: an N in the read or the
/// haplotype is neutral (0), evidence for neither a match nor a mismatch (as in
/// GATK), so duplex-masked bases decide nothing.
pub(crate) fn sw_score(a: u8, b: u8) -> i32 {
    if a == b'N' || b == b'N' { 0 } else if a == b { 1 } else { -1 }
}

/// The read's base qualities as the classifiers read them: heuristic BAQ when
/// `use_baq` (sparing the variant's own evidence, `baq_spare`), else as stored.
fn effective_quals(record: &Record, use_baq: bool, baq_spare: Option<(i64, i64)>) -> std::borrow::Cow<'_, [u8]> {
    match use_baq.then(|| apply_heuristic_baq(record, baq_spare)).flatten() {
        Some(adjusted) => std::borrow::Cow::Owned(adjusted),
        None => std::borrow::Cow::Borrowed(record.qual()),
    }
}

/// One record's identity across the bins that fetch it: name, flags, contig and
/// position (a read and its mate, or its supplementary pieces, differ in flags or
/// position).
fn record_identity(record: &Record) -> u64 {
    let mut h = std::collections::hash_map::DefaultHasher::new();
    std::hash::Hash::hash(&(record.qname(), record.flags(), record.tid(), record.pos()), &mut h);
    std::hash::Hasher::finish(&h)
}

/// The read's molecule key, and whether it carried the UMI: a hash of its QNAME,
/// with its UMI when `umi_tag` is set (reads with different UMIs are different
/// molecules). In amplicon mode R1 and R2 key apart, so each read is its own
/// observation (no fragment consensus).
fn molecule_key(record: &Record, umi_tag: Option<[u8; 2]>, amplicon_mode: bool) -> (u64, bool) {
    let umi = umi_tag.and_then(|tag| match record.aux(&tag) {
        Ok(rust_htslib::bam::record::Aux::String(s)) => Some(s.as_bytes()),
        _ => None,
    });
    let mut key = if umi_tag.is_some() {
        hash_molecule(record.qname(), umi)
    } else {
        hash_qname(record.qname())
    };
    if amplicon_mode {
        key ^= if record.is_first_in_template() { 0x1 } else { 0x2 };
    }
    (key, umi.is_some())
}

/// A counted read's call at an MNV's row, for RJ-36's mate rule.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum MateCall {
    Ref,
    Alt,
    /// Another allele (partial_alt).
    Partial,
    /// Depth only.
    Untold,
}

/// Each untold MNV read's final call (RJ-36's mate rule), by its pair, read number and block's own
/// call, from the main counts. The per-transcript counts and ASJD read it, so every count at the row
/// counts the read alike; a read it does not hold stays depth only.
#[derive(Debug, Default)]
struct MateCalls(HashMap<(u64, bool, RunUntold), MateCall>);

impl MateCalls {
    /// Each read's call by its pair and read number; two records of one pair and read number that
    /// disagree tell nothing.
    fn calls(calls: Vec<(u64, bool, MateCall)>) -> HashMap<(u64, bool), MateCall> {
        let mut map: HashMap<(u64, bool), MateCall> = HashMap::with_capacity(calls.len());
        for (pair, read1, call) in calls {
            map.entry((pair, read1)).and_modify(|c| if *c != call { *c = MateCall::Untold }).or_insert(call);
        }
        map
    }

    /// An untold read's mate's call in `calls`, and the read's own from it: another allele where the
    /// mate is, REF or the ALT where the mate's call is the block's own, else depth only.
    fn told_by(calls: &HashMap<(u64, bool), MateCall>, pair: u64, read1: bool, block: RunUntold) -> (MateCall, MateCall) {
        let mate = calls.get(&(pair, !read1)).copied().unwrap_or(MateCall::Untold);
        let call = match (mate, block) {
            (MateCall::Partial, _) => MateCall::Partial,
            (MateCall::Alt, RunUntold::Alt(_)) => MateCall::Alt,
            (MateCall::Ref, RunUntold::Ref) => MateCall::Ref,
            _ => MateCall::Untold,
        };
        (mate, call)
    }

    /// The final call the main counts gave an untold read (depth only where they held none).
    fn of(&self, pair: u64, read1: bool, block: RunUntold) -> MateCall {
        self.0.get(&(pair, read1, block)).copied().unwrap_or(MateCall::Untold)
    }
}

/// A read's call at a row as every count at the row reads it (the main counts, the per-transcript
/// counts, ASJD): its classification after the multi-allelic guards (the rules path; the sequence
/// judge weighs the site's alleles itself).
#[derive(Debug, Clone, Copy)]
struct RowCall {
    is_ref: bool,
    is_alt: bool,
    /// A sibling claimed it as ALT (the AD-claiming guard).
    alt_claimed: bool,
    /// A sibling claimed it from this row's REF (the REF guard).
    ref_claimed: bool,
    /// The REF guard's claim on a read the row's REF would hold otherwise (logs only).
    ref_excluded: bool,
    /// Another allele: partial bases, nearby evidence, or a sibling's claim (partial_alt).
    partial: bool,
    /// An MNV's read no base tells the run's length of, with its block's own call: depth only until
    /// its mate's call is known (RJ-36's mate rule).
    untold: Option<RunUntold>,
}

impl RowCall {
    fn mate_call(&self) -> MateCall {
        if self.is_alt {
            MateCall::Alt
        } else if self.is_ref {
            MateCall::Ref
        } else if self.partial {
            MateCall::Partial
        } else {
            MateCall::Untold
        }
    }

    /// REF and ALT as a count reads them, an untold read with the final call the main counts gave it.
    fn counted(&self, told: &MateCalls, pair: u64, read1: bool) -> (bool, bool) {
        match self.untold {
            Some(block) => {
                let call = told.of(pair, read1, block);
                (call == MateCall::Ref, call == MateCall::Alt)
            }
            None => (self.is_ref, self.is_alt),
        }
    }
}

/// [`RowCall`] of a classified read. Under the rules the two multi-allelic guards weigh an MNV's read
/// no base tells the run's length of as its block's REF or ALT call: whose molecule it is, its
/// block's bases answer, as a plain MNP read's do; whether it counts, its mate's call decides (RJ-36).
#[allow(clippy::too_many_arguments)]
fn row_call<F: Fn(u8, u8) -> i32>(
    record: &Record,
    variant: &Variant,
    result: &ClassifyResult,
    sibling_variants: &[Variant],
    ref_guard_siblings: &[&Variant],
    quals: &[u8],
    min_baseq: u8,
    alt_aligner: &mut Aligner<F>,
    ref_aligner: &mut Aligner<F>,
    backend: &AlignmentBackend,
    rules: &carrier::ReadRules,
    mate_rule: bool,
) -> RowCall {
    let contested = rules.judge == judge::ReadJudge::Rules;
    let weighed = match result.run_untold.filter(|_| mate_rule) {
        Some(block @ (RunUntold::Ref | RunUntold::Alt(_))) => ClassifyResult {
            is_ref: block == RunUntold::Ref,
            is_alt: block != RunUntold::Ref,
            mnp_confirmed: block == RunUntold::Alt(true),
            uninformative: false,
            ..*result
        },
        _ => *result,
    };
    let alt_claimed = contested && sibling_claims_alt(record, variant, &weighed, sibling_variants, quals, min_baseq, rules);
    let ref_claimed = contested
        && sibling_claims_ref(record, variant, &weighed, ref_guard_siblings, quals, min_baseq, alt_aligner, ref_aligner, backend, rules);
    let is_alt = result.is_alt && !alt_claimed;
    let is_ref = result.is_ref && !ref_claimed;
    let partial = !is_ref && !is_alt && (result.partial_match_count > 0 || result.has_nearby_evidence || alt_claimed || ref_claimed);
    RowCall {
        is_ref,
        is_alt,
        alt_claimed,
        ref_claimed,
        ref_excluded: (weighed.is_ref || weighed.ref_untold) && ref_claimed,
        partial,
        untold: result.run_untold.filter(|_| mate_rule && !is_ref && !is_alt && !partial),
    }
}

/// An MNV's read whose bases tell neither length of a run beside the block, held until its mate's
/// call is known (RJ-36's mate rule), with what its REF or ALT call would count.
struct UntoldRead {
    /// Its pair's key (`molecule_key`) and whether it is read 1.
    pair: u64,
    read1: bool,
    /// Its block's own call.
    block: RunUntold,
    reverse: bool,
    /// Its variant base's distance to the read's nearer end.
    dist: Option<u32>,
    /// `spells_listed`, `spells_listed_indel`.
    spells: (u32, u64),
    /// An RNA read crossing a splice junction.
    junction: bool,
    /// An RNA read's sense (None for DNA).
    sense: Option<bool>,
    /// An antisense read strandedness excludes: it counts in the antisense tally alone.
    excluded: bool,
    /// Its phase and name, for its trace line.
    phase: ClassifyPhase,
    name: Vec<u8>,
}

impl UntoldRead {
    #[allow(clippy::too_many_arguments)]
    fn new(
        record: &Record,
        variant: &Variant,
        result: &ClassifyResult,
        pair: u64,
        block: RunUntold,
        mode: &str,
        strandedness: rna::Strandedness,
        excluded: bool,
    ) -> Self {
        UntoldRead {
            pair,
            read1: record.is_first_in_template(),
            block,
            reverse: record.is_reverse(),
            dist: find_read_pos(record, variant.pos).map(|i| i.min(record.seq_len().saturating_sub(1 + i)) as u32),
            spells: (result.spells_listed, result.spells_listed_indel),
            junction: mode == "rna" && rna::has_splice_junction(record),
            sense: (mode == "rna").then(|| rna::is_sense_strand(record, variant.gene_strand, strandedness)),
            excluded,
            phase: result.phase,
            name: record.qname().to_vec(),
        }
    }
}

/// The rule that decided a read's call, for its `read call` trace line.
fn deciding_rule(r: &ClassifyResult) -> &'static str {
    if r.alt_unjudged {
        "alt_unjudged"
    } else if r.alt_withdrawn {
        "alt_withdrawn"
    } else if r.ref_withdrawn {
        "ref_withdrawn"
    } else if r.alt_by_bases {
        "alt_by_bases"
    } else if r.carrier_fallback {
        "carrier_fallback"
    } else if r.carrier_judged {
        "exact_carrier"
    } else if r.junction_judged {
        "junction"
    } else if r.sw_fallback {
        "sw_fallback"
    } else {
        "checks"
    }
}

/// A read's name for trace lines (lines from bins counted in parallel interleave,
/// so each per-read line names its read).
fn read_name(record: &Record) -> std::borrow::Cow<'_, str> {
    String::from_utf8_lossy(record.qname())
}


// ══════════════════════════════════════════════════════════════════════════════
// PER-TRANSCRIPT COUNTING
// ══════════════════════════════════════════════════════════════════════════════

/// Per-transcript read and fragment counts for a single variant.
///
/// For each transcript whose exons overlap the variant, this function:
/// 1. Filters the read cache by splice-junction compatibility
/// 2. Re-invokes allele classification on compatible reads
/// 3. Applies fragment consensus per-transcript
/// 4. Formats results as `|`-separated strings
///
/// Returns `(transcript_read_counts, transcript_fragment_counts)`.
///
/// Both are empty strings when:
/// - No transcripts overlap the variant position
/// - The variant is intronic
/// - The chromosome has no annotation
///
/// # Format
///
/// Read:     `"ENST...:AD,RD,DP|ENST...:AD,RD,DP"`
/// Fragment: `"ENST...:ADF,RDF,DPF|ENST...:ADF,RDF,DPF"`
/// Transcripts are separated by `|` (VCF-INFO-safe); fields within an entry by `:`/`,`.
///
/// # Performance
///
/// Re-invokes allele classification per transcript × per read, but this is
/// acceptable given:
/// - Typical gene loci have 1–3 overlapping transcripts
/// - RNA-seq depth is modest (50–200×)
/// - No additional BAM I/O — reuses the existing read cache
///
/// `use_baq`: whether heuristic BAQ applies at this variant, as resolved by
/// `baq_applies` (the main counts' rule).
#[allow(clippy::too_many_arguments)]
fn count_per_transcript<R: Reads + ?Sized>(
    read_cache: &R,
    variant: &Variant,
    sibling_variants: &[Variant],
    annotation: &AnnotationIndex,
    min_mapq: u8,
    min_baseq: u8,
    fragment_qual_threshold: u8,
    backend: &AlignmentBackend,
    use_baq: bool,
    umi_tag: Option<[u8; 2]>,
    enforce_strandedness: bool,
    strandedness: rna::Strandedness,
    amplicon_mode: bool,
    rules: &carrier::ReadRules,
    told: &MateCalls,
) -> (String, String) {
    let baq_spare = if use_baq { baq_own_span(variant, rules.judge == judge::ReadJudge::Rules) } else { None };
    let ref_guard_siblings = ref_guard_siblings(variant, sibling_variants);
    let mate_rule = window::allele_kind(&variant.ref_allele, &variant.alt_allele) == Some(AlleleKind::Mnp);
    // Step 1: Find overlapping transcripts
    let chrom = crate::shared::contig::normalize_contig(&variant.chrom);
    let transcript_ids = annotation.overlapping_transcripts(&chrom, variant.pos);

    if transcript_ids.is_empty() {
        return (String::new(), String::new());
    }

    trace!(
        "per-transcript: {} overlapping transcripts at {}:{} ({})",
        transcript_ids.len(), variant.chrom, variant.pos + 1,
        transcript_ids.join(", "),
    );

    // Only a transcript with introns is counted (a single-exon transcript has no splice
    // structure to check reads against). A transcript here is an ID at this place, so an
    // ID the GTF reuses on another chromosome or strand reads its own introns.
    let transcripts = annotation.spliced_transcripts_at(&chrom, variant.pos);

    // Step 2: The variant's read window (as in the main counts)
    let (v_start, v_end) = window::read_window(variant);

    // Step 3: Create aligners (same pattern as count_variant_from_cache)

    // Step 4: Per-transcript counting
    let mut read_entries: Vec<String> = Vec::with_capacity(transcripts.len());
    let mut frag_entries: Vec<String> = Vec::with_capacity(transcripts.len());

    for tx_introns in transcripts {
        let tx_id = &tx_introns.transcript_id;

        // Per-transcript counters
        let mut tx_ad: u32 = 0;
        let mut tx_rd: u32 = 0;
        let mut tx_dp: u32 = 0;
        let mut tx_fragments: HashMap<u64, FragmentEvidence> = HashMap::new();

        // Fresh aligners per transcript to avoid cross-contamination
        let mut alt_aligner = Aligner::new(SW_GAP_OPEN, SW_GAP_EXTEND, &sw_score);
        let mut ref_aligner = Aligner::new(SW_GAP_OPEN, SW_GAP_EXTEND, &sw_score);

        for record in read_cache.meeting(v_start, v_end) {
            // ── Overlap check: does this read overlap the variant window?
            let r_start = record.pos();
            let r_end = ref_end(record);
            if outside(r_start, r_end, (v_start, v_end)) {
                continue;
            }

            // ── Standard filters (same as count_variant_from_cache)
            if record.mapq() < min_mapq && !super::rna::is_valid_rna_alignment(record, min_mapq) {
                continue;
            }

            // ── Strandedness filter
            if enforce_strandedness && !super::rna::is_sense_strand(record, variant.gene_strand, strandedness) {
                continue;
            }

            // ── Splice-junction compatibility check
            let observed_junctions = super::rna::extract_splice_junctions(record);
            if !annotation.is_read_compatible(&observed_junctions, tx_introns, 5) {
                continue; // Incompatible junctions → skip for this transcript
            }

            // ── BAQ under the main counts' rule (`use_baq`), so the reads at an
            // exon edge count here as they do in the main counts.
            let quals = effective_quals(record, use_baq, baq_spare);
            let effective_quals: &[u8] = &quals;

            // ── Allele classification, under the row's read judgment
            let result = classify_read(
                record, variant, sibling_variants, effective_quals, min_baseq,
                &mut alt_aligner, &mut ref_aligner, backend, rules,
            );

            // ── Splice-skip exclusion (same as main counting): a read whose
            // N spans every discriminating position observes nothing here —
            // no tx_dp, no fragment evidence.
            if !result.covers_locus {
                continue;
            }

            // ── Anchor overlap check, as in the main counts: a read decided from
            // windows read from the right flank counts without overlapping the
            // variant position (clip admission is DNA only, and per-transcript
            // counts run only in RNA mode)
            let overlaps_anchor = r_start <= variant.pos && r_end > variant.pos;
            if !(overlaps_anchor || result.read_from_right) {
                continue;
            }

            // ── Count reads (first-class only, same rule as the main engine:
            // secondary/supplementary records feed fragment evidence but never
            // read-level tx_dp/tx_rd/tx_ad)
            let first_class = !(record.is_supplementary() || record.is_secondary());
            if first_class {
                tx_dp += 1;
            }

            // ── Fragment tracking
            let (mol_hash, _) = molecule_key(record, umi_tag, amplicon_mode);
            let is_read1 = record.is_first_in_template();
            let is_forward = !record.is_reverse();

            // ── Multi-allelic guards (the main engine's read-level rules): an
            // ALT match won by a sibling is excluded from tx_ad and from
            // ALT fragment evidence; a REF-classified read that is ALT for a
            // sibling whose change lies where this variant's REF is read
            // (`ref_guard_siblings`) is excluded from tx_rd and from REF
            // fragment evidence.
            // Both still count tx_dp.
            // (The haplotype judge weighs the site's alleles itself: no sibling contest.)
            let call = row_call(
                record, variant, &result, sibling_variants, &ref_guard_siblings, effective_quals, min_baseq,
                &mut alt_aligner, &mut ref_aligner, backend, rules, mate_rule,
            );
            let (is_ref, is_alt) = (call.is_ref, call.is_alt);

            // Only the resolved call reads this evidence (`resolve`), so whether the
            // read was informative is not needed here.
            // Nothing here reads the fragment size (only `resolve` reads this evidence), so
            // none is computed: a 0 is ignored by `observe`.
            let tlen = 0;
            let evidence = tx_fragments.entry(mol_hash).or_insert_with(FragmentEvidence::new);
            evidence.observe(is_ref, is_alt, result.qual, is_read1, is_forward, tlen, result.has_n_base, result.is_structural, record.mapq(), !result.uninformative);

            if first_class {
                // an MNV's untold read counts as the main counts' mate rule told it (RJ-36)
                let (is_ref, is_alt) = call.counted(told, mol_hash, is_read1);
                if is_ref {
                    tx_rd += 1;
                } else if is_alt {
                    tx_ad += 1;
                }
            }
        }

        // ── Fragment resolution for this transcript
        let mut tx_adf: u32 = 0;
        let mut tx_rdf: u32 = 0;
        let mut tx_dpf: u32 = 0;
        let qual_diff = fragment_qual_threshold;

        for evidence in tx_fragments.values() {
            let (frag_ref, frag_alt) = evidence.resolve(qual_diff);
            tx_dpf += 1;
            if frag_ref { tx_rdf += 1; }
            else if frag_alt { tx_adf += 1; }
        }

        // Format: "ENST...:AD,RD,DP"
        read_entries.push(format!("{}:{},{},{}", tx_id, tx_ad, tx_rd, tx_dp));
        frag_entries.push(format!("{}:{},{},{}", tx_id, tx_adf, tx_rdf, tx_dpf));

        trace!(
            "per-transcript: {} → read AD={} RD={} DP={}, frag ADF={} RDF={} DPF={}",
            tx_id, tx_ad, tx_rd, tx_dp, tx_adf, tx_rdf, tx_dpf,
        );
    }

    if read_entries.is_empty() {
        return (String::new(), String::new());
    }

    // Separate transcripts with '|' (not ';'): ';' is the VCF INFO field separator, so a
    // ';'-joined value would corrupt VCF INFO parsing. Joining with '|' here makes MAF,
    // VCF, and the documented `ENST:AD,RD,DP|…` header all agree. (Within an entry,
    // ':'/',' are the field separators.)
    (read_entries.join("|"), frag_entries.join("|"))
}


// ══════════════════════════════════════════════════════════════════════════════
// ALLELE-SPECIFIC JUNCTION DIVERGENCE (ASJD)
// ══════════════════════════════════════════════════════════════════════════════

/// Result of ASJD detection for a single variant.
#[derive(Debug)]
struct AsjdResult {
    flag: bool,
    pval: f64,
    ref_junction: String,
    alt_junction: String,
    ref_motif: String,
    alt_motif: String,
    ref_known: bool,
    alt_known: bool,
    n_ref_junc: u32,
    n_alt_junc: u32,
    n_ref_total: u32,
    n_alt_total: u32,
    diagnostic: String,
}

impl AsjdResult {
    /// Empty result when ASJD detection is not applicable (no annotation,
    /// no junction reads, etc.).
    fn empty() -> Self {
        Self {
            flag: false,
            pval: 1.0,
            ref_junction: String::new(),
            alt_junction: String::new(),
            ref_motif: String::new(),
            alt_motif: String::new(),
            ref_known: false,
            alt_known: false,
            n_ref_junc: 0,
            n_alt_junc: 0,
            n_ref_total: 0,
            n_alt_total: 0,
            diagnostic: String::new(),
        }
    }
}

/// Per-junction forward/reverse read counts for strand discordance detection.
///
/// In stranded (dUTP) RNA-seq libraries, reads spanning a real splice junction
/// should originate from a single transcript strand. If the dominant ALT junction
/// has substantial support from **both transcript strands** (minority fraction
/// ≥ 30%), it indicates the junction may be an alignment artifact (e.g., DNA
/// contamination or mismapping) rather than a genuine RNA splice event.
///
/// Reads are binned by their dUTP-folded *transcript* strand
/// ([`super::rna::read_transcript_strand`]), not raw genomic orientation —
/// otherwise the two mates of a normal FR pair land on opposite genomic strands
/// and a genuine junction looks fully mixed, firing the flag spuriously.
///
/// The `STRAND_DISCORDANT` diagnostic flag fires when:
/// `min(plus, minus) / (plus + minus) >= 0.30`
#[derive(Default, Debug)]
struct JunctionStrandCounts {
    /// Reads whose transcript strand resolves to '+'.
    plus: u32,
    /// Reads whose transcript strand resolves to '-'.
    minus: u32,
}

impl JunctionStrandCounts {
    /// Total read count across both transcript strands.
    fn total(&self) -> u32 {
        self.plus + self.minus
    }

    /// Minority strand fraction: 0.0 = perfectly stranded, 0.5 = fully mixed.
    fn minority_strand_fraction(&self) -> f64 {
        let total = self.total();
        if total == 0 {
            return 0.0;
        }
        let minority = std::cmp::min(self.plus, self.minus);
        minority as f64 / total as f64
    }
}

/// Per-fragment junction-strand tally for ASJD.
///
/// A fragment (identified by its QNAME hash) votes once toward `n_total` and once per
/// junction it spans, regardless of how many of its mates cross. Counting both mates
/// of an overlapping pair would inflate junction totals (~1.38x on real RNA) and fire
/// spurious `STRAND_DISCORDANT` at low depth. Mates always fold to the same transcript
/// strand (verified 0/319k disagreements on real RNA), so the first vote per
/// (fragment, junction) wins unambiguously.
#[derive(Default)]
struct JunctionTally {
    /// Per-junction transcript-strand counts, deduped to one vote per fragment.
    counts: HashMap<(i64, i64), JunctionStrandCounts>,
    /// Distinct fragments contributing at least one junction-spanning read.
    n_total: u32,
    frag_seen: std::collections::HashSet<u64>,
    junc_seen: std::collections::HashSet<(i64, i64, u64)>,
    /// Mates skipped because their fragment already voted at that junction (monitoring).
    collapsed: u32,
}

impl JunctionTally {
    /// Record one junction-spanning read of a fragment.
    ///
    /// - `qhash`: fragment identity (QNAME hash).
    /// - `junctions`: the junctions this read spans.
    /// - `tx_minus`: folded transcript strand (`true` = '-'; unstranded reads pass
    ///   `false` so they count toward totals without skewing the strand split).
    fn add(&mut self, qhash: u64, junctions: &[(i64, i64)], tx_minus: bool) {
        if self.frag_seen.insert(qhash) {
            self.n_total += 1;
        }
        for &j in junctions {
            if self.junc_seen.insert((j.0, j.1, qhash)) {
                let entry = self.counts.entry(j).or_default();
                if tx_minus {
                    entry.minus += 1;
                } else {
                    entry.plus += 1;
                }
            } else {
                self.collapsed += 1;
            }
        }
    }
}

/// Coordinate tolerance (bp) for matching an observed junction endpoint to an
/// annotated one — shared by ASJD's known-junction test and the ASJD-2
/// anchoring test so the two cannot disagree about what "annotated" means.
const JUNCTION_TOLERANCE: i32 = 5;

/// Heuristic BAQ is skipped at variants whose REF span comes within this
/// distance (bp) of an annotated exon boundary: the penalty of a read's own
/// insertions and deletions is lifted there, so the reads at an exon edge are
/// counted at their stored qualities. (A splice junction lowers no quality, with
/// or without this exception.)
const BAQ_BOUNDARY_SUPPRESS_BP: i32 = 5;

/// The span whose read indels BAQ spares for `v`: the variant's own event (grown
/// through repeats, or its discrimination window without a reference) plus two
/// flank bases. None for an SNV, whose reads' indels are never its evidence.
fn baq_own_span(v: &Variant, rules_windows: bool) -> Option<(i64, i64)> {
    if v.ref_allele.len() == 1 && v.alt_allele.len() == 1 {
        return None;
    }
    // under the rules the windows grow through runs (RJ-36): a read's own gap there is spared too
    let grown = if rules_windows { carrier::grown_event_for_windows(v) } else { carrier::grown_event(v) };
    let (lo, hi) = grown.unwrap_or_else(|| window::discrimination_window(v));
    Some((lo - 2, hi + 2))
}

/// `variant`'s REF span, or the span it was given (`boundary_span`), first and last.
fn boundary_span(variant: &Variant) -> (i64, i64) {
    variant.boundary_span.unwrap_or_else(|| (variant.pos, variant.pos + variant.ref_allele.len().max(1) as i64 - 1))
}

/// The least distance from any base of `variant`'s [`boundary_span`] to an annotated
/// exon boundary, 0 when one lies inside it; None without a GTF.
fn boundary_distance(variant: &Variant, annotation: &Option<std::sync::Arc<AnnotationIndex>>) -> Option<i32> {
    let (first, last) = boundary_span(variant);
    annotation.as_ref().and_then(|annot| annot.nearest_splice_distance(&variant.chrom, first, last))
}

/// Whether heuristic BAQ applies at a variant. The one rule every view that
/// classifies alleles uses (main counts, per-transcript counts, ASJD), so a
/// transcript's counts decompose the main counts: BAQ was requested, and no base
/// of the variant's REF span is within `BAQ_BOUNDARY_SUPPRESS_BP` of an annotated
/// exon boundary (`exon_boundary_dist`; None without a GTF).
fn baq_applies(apply_baq: bool, exon_boundary_dist: Option<i32>) -> bool {
    apply_baq && !matches!(exon_boundary_dist, Some(d) if d <= BAQ_BOUNDARY_SUPPRESS_BP)
}

/// Minimum fragments of REF-side junction evidence ASJD speaks on (below it:
/// `LOW_REF_JUNC`). Also the floor for `RETENTION_DOMINANT`, whose count is
/// the spliced (overwhelmingly wild-type) population — REF-side evidence.
const ASJD_MIN_REF_JUNC: u32 = 10;

/// Minimum fragments of ALT-side junction evidence ASJD speaks on (below it:
/// `LOW_ALT_JUNC`). Also the floor for `NOVEL_JUNC_AT_SPLICE_LOSS`, whose
/// count is the mutant allele's splicing outcome — ALT-side evidence.
const ASJD_MIN_ALT_JUNC: u32 = 5;

/// ASJD-2 splice-disruption markers for `asjd_diagnostic`.
///
/// ASJD's tallies only see allele-classified reads, but at a splice-site
/// variant the informative reads are often the ones the splice-aware
/// evidence rule excludes: reads whose CIGAR N spans the variant observe
/// nothing there. Both markers read that excluded population, and both are
/// population comparisons — no tuned rates:
///
/// - `RETENTION_DOMINANT(n)`: spliced-over fragments (`n`) outnumber the
///   allele-classified ones, and the classified fragments are mostly
///   junction-free. The reads that genotype this locus are then the
///   intron-retaining minority, so `vaf` is the VAF *within that
///   population*, not allelic balance (an allele-specific retention reads as
///   a very high `vaf`).
/// - `NOVEL_JUNC_AT_SPLICE_LOSS(n@start-end)`: the excluded population's
///   top unannotated junction — anchored to an annotated splice site (an
///   exon-skip or alternative-site event in the gene's splice graph, not
///   aligner noise) and not the deletion itself written as a splice — is
///   carried by more fragments than confirm ALT: the mutant allele's
///   splicing outcome is visible here while `ad` is not. Coordinates follow
///   the `asjd_*_junction` convention (0-based, half-open intron).
///
/// Both require the variant's REF span to reach within two bases of an
/// annotated intron boundary of a transcript on the variant's gene strand
/// (the canonical splice dinucleotide and the adjacent exonic bases;
/// transcript termini and antisense genes' sites do not count), and both
/// speak only above ASJD's own junction-evidence floors
/// (`ASJD_MIN_REF_JUNC` for the spliced population, `ASJD_MIN_ALT_JUNC` for
/// the novel junction). Returns the markers to append, possibly empty.
#[allow(clippy::too_many_arguments)]
fn splice_disruption_markers(
    annotation: &AnnotationIndex,
    chrom: &str,
    variant: &Variant,
    window_pad: i64,
    excluded: &JunctionTally,
    classified_frags: &std::collections::HashSet<u64>,
    classified_with_junc: usize,
    n_alt_frags: usize,
) -> Vec<String> {
    let span_start = variant.pos;
    let span_end = variant.pos + variant.ref_allele.len() as i64;
    // Span [s, e) intersects a boundary B's window [B-2, B+2) iff B lies in [s-1, e+1].
    if !annotation.intron_boundary_in_range(chrom, span_start - 1, span_end + 1, variant.gene_strand) {
        return Vec::new();
    }

    let mut markers = Vec::new();
    // A fragment with one classified mate is classified, not excluded.
    let n_excluded = excluded
        .frag_seen
        .iter()
        .filter(|qh| !classified_frags.contains(qh))
        .count();
    let n_classified = classified_frags.len();
    let junction_free = n_classified.saturating_sub(classified_with_junc);

    if n_excluded >= ASJD_MIN_REF_JUNC as usize
        && n_excluded > n_classified
        && junction_free > classified_with_junc
    {
        debug!(
            "ASJD-2 RETENTION_DOMINANT at {}:{}: {} spliced-over fragments vs {} classified \
             ({} junction-free)",
            variant.chrom, variant.pos + 1, n_excluded, n_classified, junction_free,
        );
        markers.push(format!("RETENTION_DOMINANT({})", n_excluded));
    }

    let del_len = variant.ref_allele.len().saturating_sub(variant.alt_allele.len()) as i64;
    let tol = JUNCTION_TOLERANCE as i64;
    let anchored = |x: i64| {
        annotation.intron_boundary_in_range(chrom, x - tol, x + tol, variant.gene_strand)
    };
    let top_novel = excluded
        .counts
        .iter()
        .filter(|(&(a, b), _)| {
            // The deletion itself, written by the aligner as a splice of the
            // same length at the locus, is the ALT carriers — not a splicing
            // consequence (SPLICE_SKIP_DOMINANT covers that representation).
            let is_deletion_as_splice = del_len > 0
                && b - a == del_len
                && (a - (span_start + 1)).abs() <= window_pad;
            !is_deletion_as_splice
                && !annotation.is_junction_known(chrom, a, b, JUNCTION_TOLERANCE)
                && (anchored(a) || anchored(b))
        })
        .map(|(&j, sc)| (sc.total(), j))
        // Highest depth first; ties broken by leftmost coordinates (deterministic).
        .max_by(|x, y| x.0.cmp(&y.0).then_with(|| y.1.cmp(&x.1)));
    if let Some((n, (a, b))) = top_novel {
        if n >= ASJD_MIN_ALT_JUNC && n as usize > n_alt_frags {
            debug!(
                "ASJD-2 NOVEL_JUNC_AT_SPLICE_LOSS at {}:{}: junction {}-{} on {} excluded \
                 fragments vs {} ALT fragments",
                variant.chrom, variant.pos + 1, a, b, n, n_alt_frags,
            );
            markers.push(format!("NOVEL_JUNC_AT_SPLICE_LOSS({}@{}-{})", n, a, b));
        } else {
            trace!(
                "ASJD-2: top anchored novel junction {}-{} ({} fragments) at {}:{} is below \
                 the ALT-evidence floor ({}) or does not exceed {} ALT fragments — no marker",
                a, b, n, variant.chrom, variant.pos + 1, ASJD_MIN_ALT_JUNC, n_alt_frags,
            );
        }
    }
    markers
}

/// Classify the splice motif at a junction by reading donor/acceptor dinucleotides
/// from the reference FASTA.
///
/// Splice junctions are defined by intron boundaries:
/// - **Donor** (5' end): 2bp at `junction_start` (first 2 bases of intron)
/// - **Acceptor** (3' end): 2bp at `junction_end - 2` (last 2 bases of intron)
///
/// | Donor | Acceptor | Motif  | Spliceosome |
/// |-------|----------|--------|-------------|
/// | GT    | AG       | GT-AG  | U2 major    |
/// | GC    | AG       | GC-AG  | U2 minor    |
/// | AT    | AC       | AT-AC  | U12         |
/// | other | other    | OTHER  | Non-canonical |
///
/// On the minus strand the donor/acceptor roles swap and each dinucleotide is
/// reverse-complemented, so a canonical minus-strand intron (genomic `CT..AC`) is
/// recognized rather than misread as `OTHER`. With strand unknown a canonical motif
/// in either orientation is accepted rather than guessing non-canonical.
/// Returns `"UNKNOWN"` if the FASTA reader is unavailable or a fetch fails.
fn classify_splice_motif(
    fasta_reader: &mut Option<bio::io::fasta::IndexedReader<std::fs::File>>,
    chrom: &str,
    junction_start: i64,
    junction_end: i64,
    gene_strand: Option<char>,
) -> String {
    let reader = match fasta_reader.as_mut() {
        Some(r) => r,
        None => return "UNKNOWN".to_string(),
    };

    // Fetch the two genomic dinucleotides bracketing the intron (forward strand):
    // `left` at the intron start, `right` at the intron end.
    let left = match crate::normalize::fasta::fetch_region(
        reader, chrom, junction_start as u64, (junction_start + 2) as u64,
    ) {
        Ok(bases) if bases.len() == 2 => {
            [bases[0].to_ascii_uppercase(), bases[1].to_ascii_uppercase()]
        }
        _ => return "UNKNOWN".to_string(),
    };
    let right = match crate::normalize::fasta::fetch_region(
        reader, chrom, (junction_end - 2) as u64, junction_end as u64,
    ) {
        Ok(bases) if bases.len() == 2 => {
            [bases[0].to_ascii_uppercase(), bases[1].to_ascii_uppercase()]
        }
        _ => return "UNKNOWN".to_string(),
    };

    // Orient donor/acceptor by gene strand. On '+', donor = left, acceptor = right.
    // On '-', the intron reads in reverse: donor = revcomp(right), acceptor =
    // revcomp(left). With strand unknown, accept a canonical motif in either reading.
    match gene_strand {
        Some('-') => motif_label(revcomp2(right), revcomp2(left)),
        Some('+') => motif_label(left, right),
        _ => canonical_motif(left, right)
            .or_else(|| canonical_motif(revcomp2(right), revcomp2(left)))
            .unwrap_or("OTHER")
            .to_string(),
    }
}

/// Reverse-complement a 2-base motif (donor/acceptor dinucleotide).
fn revcomp2(d: [u8; 2]) -> [u8; 2] {
    let complement = |b: u8| match b {
        b'A' => b'T',
        b'T' => b'A',
        b'C' => b'G',
        b'G' => b'C',
        other => other,
    };
    [complement(d[1]), complement(d[0])]
}

/// Canonical spliceosomal motif name for a donor/acceptor pair, or `None` if
/// non-canonical (GT-AG = U2 major, GC-AG = U2 minor, AT-AC = U12).
fn canonical_motif(donor: [u8; 2], acceptor: [u8; 2]) -> Option<&'static str> {
    match (donor, acceptor) {
        ([b'G', b'T'], [b'A', b'G']) => Some("GT-AG"),
        ([b'G', b'C'], [b'A', b'G']) => Some("GC-AG"),
        ([b'A', b'T'], [b'A', b'C']) => Some("AT-AC"),
        _ => None,
    }
}

/// Two junctions are the same splice event when both ends agree within
/// `JUNCTION_TOLERANCE`: aligners place a junction a few bases apart when the
/// sequence at the boundary is ambiguous.
fn same_junction(a: (i64, i64), b: (i64, i64)) -> bool {
    let tol = JUNCTION_TOLERANCE as i64;
    (a.0 - b.0).abs() <= tol && (a.1 - b.1).abs() <= tol
}

/// The junctions tied for the most fragments in one ASJD partition, leftmost
/// first. Empty for an empty partition.
fn top_junctions(counts: &HashMap<(i64, i64), JunctionStrandCounts>) -> Vec<(i64, i64)> {
    let max = counts.values().map(|sc| sc.total()).max().unwrap_or(0);
    let mut top: Vec<(i64, i64)> =
        counts.iter().filter(|(_, sc)| sc.total() == max).map(|(j, _)| *j).collect();
    top.sort_unstable();
    top
}

/// Of one partition's tied junctions (`top`, leftmost first, non-empty), the
/// one the other partition's fragments use most; the leftmost on a further tie.
fn most_supported(
    top: &[(i64, i64)],
    other: &HashMap<(i64, i64), JunctionStrandCounts>,
) -> (i64, i64) {
    let support = |j: &(i64, i64)| other.get(j).map_or(0, |sc| sc.total());
    // `top` is sorted, so the first maximum is the leftmost.
    let best = top.iter().map(support).max().unwrap_or(0);
    *top.iter().find(|j| support(j) == best).expect("top junctions are non-empty")
}

/// Canonical motif name, or `"OTHER"` when non-canonical.
fn motif_label(donor: [u8; 2], acceptor: [u8; 2]) -> String {
    canonical_motif(donor, acceptor).unwrap_or("OTHER").to_string()
}

/// Detect allele-specific junction divergence at a variant site.
///
/// Partitions reads from the cache into REF- and ALT-classified sets,
/// collects splice junctions from each partition, and tests whether
/// the junction distributions differ significantly (Fisher's exact test).
///
/// # Algorithm
///
/// 1. Re-classify reads (same as count_variant_from_cache) to partition into REF/ALT
/// 2. Extract CIGAR N ops from each partition → per-allele junction multiset with strand info
/// 3. Find the dominant junction in each partition
/// 4. If dominant junctions differ, run Fisher's exact 2x2 test
/// 5. Classify splice motifs (FASTA lookup), check GTF annotation, build diagnostic flags
/// 6. Check strand discordance on the ALT dominant junction (dUTP artifact detection)
///
/// # Parameters
///
/// - `read_cache`: All reads in the genomic bin (shared across variants)
/// - `variant`: The variant being analyzed
/// - `sibling_variants`: Multi-allelic sibling variants at the same locus
/// - `annotation`: The GTF annotation index
/// - `min_mapq`, `min_baseq`, etc.: Standard counting parameters
/// - `use_baq`: whether heuristic BAQ applies at this variant, as resolved by
///   `baq_applies` (the main counts' rule)
#[allow(clippy::too_many_arguments)]
fn detect_asjd<R: Reads + ?Sized>(
    read_cache: &R,
    variant: &Variant,
    sibling_variants: &[Variant],
    annotation: &AnnotationIndex,
    min_mapq: u8,
    min_baseq: u8,
    backend: &AlignmentBackend,
    use_baq: bool,
    enforce_strandedness: bool,
    strandedness: rna::Strandedness,
    fasta_reader: &mut Option<bio::io::fasta::IndexedReader<std::fs::File>>,
    rules: &carrier::ReadRules,
    umi_tag: Option<[u8; 2]>,
    amplicon_mode: bool,
    told: &MateCalls,
) -> AsjdResult {
    let baq_spare = if use_baq { baq_own_span(variant, rules.judge == judge::ReadJudge::Rules) } else { None };
    let ref_guard_siblings = ref_guard_siblings(variant, sibling_variants);
    let mate_rule = window::allele_kind(&variant.ref_allele, &variant.alt_allele) == Some(AlleleKind::Mnp);
    // Bind the normalized key, then borrow it as &str so the junction/motif lookups
    // below are unchanged.
    let chrom_key = crate::shared::contig::normalize_contig(&variant.chrom);
    let chrom = chrom_key.as_str();
    let window_pad = window::scan_pad(variant);
    let (v_start, v_end) = window::read_window(variant);

    // Create aligners
    let mut alt_aligner = Aligner::new(SW_GAP_OPEN, SW_GAP_EXTEND, &sw_score);
    let mut ref_aligner = Aligner::new(SW_GAP_OPEN, SW_GAP_EXTEND, &sw_score);

    // Step 1: Partition reads into REF/ALT and collect junctions with strand info.
    // Tracks per-junction transcript-strand counts for STRAND_DISCORDANT detection:
    // a genuine splice junction is supported from a single transcript strand, so
    // mixed-strand evidence suggests an alignment artifact.
    // ASJD junction evidence is counted per FRAGMENT, not per mate. On real RNA, 35.6%
    // of fragment×junction incidences have both mates spanning the same junction;
    // counting both inflates junction totals ~1.38x on average and fires spurious
    // STRAND_DISCORDANT at low depth. `JunctionTally` dedups each fragment to one vote
    // per allele-total and per junction (mates always fold to the same transcript
    // strand — verified 0/319k disagreements on real RNA — so first-seen wins).
    let mut ref_tally = JunctionTally::default();
    let mut alt_tally = JunctionTally::default();
    // Splice-disruption populations (ASJD-2): fragments whose CIGAR N spans
    // the variant (excluded from counting as no-observation) with the
    // junctions they carry over the locus, and the allele-classified
    // fragments split by whether they carry any junction.
    let mut excluded_tally = JunctionTally::default();
    let mut classified_frags: std::collections::HashSet<u64> = std::collections::HashSet::new();
    let mut alt_frags: std::collections::HashSet<u64> = std::collections::HashSet::new();
    let var_span = (variant.pos, variant.pos + variant.ref_allele.len() as i64);

    for record in read_cache.meeting(v_start, v_end) {
        let r_start = record.pos();
        let r_end = ref_end(record);
        if outside(r_start, r_end, (v_start, v_end)) {
            continue;
        }

        // Standard filters
        if record.mapq() < min_mapq && !super::rna::is_valid_rna_alignment(record, min_mapq) {
            continue;
        }
        if enforce_strandedness && !super::rna::is_sense_strand(record, variant.gene_strand, strandedness) {
            continue;
        }

        // BAQ under the main counts' rule (`use_baq`): at an exon edge the
        // spliced reads are exactly ASJD's evidence.
        let quals = effective_quals(record, use_baq, baq_spare);
        let effective_quals: &[u8] = &quals;

        // Classify allele, under the row's read judgment
        let result = classify_read(
            record, variant, sibling_variants, effective_quals, min_baseq,
            &mut alt_aligner, &mut ref_aligner, backend, rules,
        );

        // One verdict per read in every tally: the two sibling guards the main counts and
        // the per-transcript counts apply. A read a co-annotated sibling claims is the
        // sibling's molecule, so it votes for neither of this row's junction partitions.
        // (The haplotype judge weighs the site's alleles itself: no sibling contest.)
        // An MNV's untold read votes as the main counts' mate rule told it (RJ-36): a
        // first-class read, as only those are told.
        let call = row_call(
            record, variant, &result, sibling_variants, &ref_guard_siblings, effective_quals, min_baseq,
            &mut alt_aligner, &mut ref_aligner, backend, rules, mate_rule,
        );
        let (is_ref, is_alt) = match call.untold {
            Some(_) if !(record.is_supplementary() || record.is_secondary()) => {
                call.counted(told, molecule_key(record, umi_tag, amplicon_mode).0, record.is_first_in_template())
            }
            _ => (call.is_ref, call.is_alt),
        };

        let qh = crate::shared::fragment::hash_qname(record.qname());
        if is_ref || is_alt {
            classified_frags.insert(qh);
            if is_alt {
                alt_frags.insert(qh);
            }
        }

        // Only interested in reads with splice junctions
        let junctions = super::rna::extract_splice_junctions(record);
        if junctions.is_empty() {
            continue;
        }

        // Transcript-strand-folded under the library protocol, so both mates of a
        // normal FR pair agree rather than splitting a genuine junction across both
        // genomic strands. For an unstranded library there is no transcript strand
        // (None) — such reads fall to `plus` so they still count toward the junction
        // total, while the strand split (used only for discordance below) is left
        // inert and the STRAND_DISCORDANT emission is gated off.
        let tx_minus = super::rna::read_transcript_strand(record, strandedness) == Some('-');

        // Dedup by fragment (QNAME hash): vote once per allele-total and per junction.
        if is_ref {
            ref_tally.add(qh, &junctions, tx_minus);
        } else if is_alt {
            alt_tally.add(qh, &junctions, tx_minus);
        } else if !result.covers_locus {
            // Spliced over the locus: keep only the junction(s) spanning the
            // variant — the ones that explain why the read saw nothing here.
            let over_locus: Vec<(i64, i64)> = junctions
                .iter()
                .copied()
                .filter(|&(a, b)| a < var_span.1 && var_span.0 < b)
                .collect();
            if !over_locus.is_empty() {
                excluded_tally.add(qh, &over_locus, tx_minus);
            }
        }
    }

    // Unpack the deduped tallies into the names the rest of the routine reads.
    let n_ref_total = ref_tally.n_total;
    let n_alt_total = alt_tally.n_total;
    let collapsed_mates = ref_tally.collapsed + alt_tally.collapsed;
    let ref_junction_counts = ref_tally.counts;
    let alt_junction_counts = alt_tally.counts;

    if collapsed_mates > 0 {
        debug!(
            "ASJD QNAME-dedup at {}:{}: collapsed {} duplicate junction-spanning mates",
            variant.chrom, variant.pos + 1, collapsed_mates,
        );
    }

    // Step 2: Check minimum evidence thresholds
    let mut diag_flags: Vec<String> = Vec::new();

    if n_ref_total < ASJD_MIN_REF_JUNC {
        diag_flags.push("LOW_REF_JUNC".to_string());
    }
    if n_alt_total < ASJD_MIN_ALT_JUNC {
        diag_flags.push("LOW_ALT_JUNC".to_string());
    }

    // Step 2b: splice-disruption markers (ASJD-2). Computed before the
    // no-junction early return below: they explain exactly the loci where
    // the classified reads carry no junctions (LOW_*_JUNC).
    let classified_with_junc = ref_tally
        .frag_seen
        .union(&alt_tally.frag_seen)
        .filter(|qh| classified_frags.contains(qh))
        .count();
    diag_flags.extend(splice_disruption_markers(
        annotation,
        chrom,
        variant,
        window_pad,
        &excluded_tally,
        &classified_frags,
        classified_with_junc,
        alt_frags.len(),
    ));

    // If either partition has no junction reads, no divergence can be detected
    if ref_junction_counts.is_empty() || alt_junction_counts.is_empty() {
        return AsjdResult {
            diagnostic: diag_flags.join(";"),
            n_ref_total,
            n_alt_total,
            ..AsjdResult::empty()
        };
    }

    // Step 3: Find dominant junction in each partition (by total fragments across
    // both strands). A tie is read the least divergent way, from the reads, never
    // from hash order (which varies run to run):
    // - when a REF top junction and an ALT top junction are the same splice
    //   event (`same_junction`, an exact match preferred), each partition
    //   reports its own of that pair — a tie is not a divergence;
    // - otherwise each partition reports the tied junction the other partition
    //   supports most, then the leftmost.
    let ref_top = top_junctions(&ref_junction_counts);
    let alt_top = top_junctions(&alt_junction_counts);
    let pairs = || ref_top.iter().flat_map(|r| alt_top.iter().map(move |a| (*r, *a)));
    let (ref_dom_junc, alt_dom_junc) = pairs()
        .find(|(r, a)| r == a)
        .or_else(|| pairs().find(|&(r, a)| same_junction(r, a)))
        .unwrap_or_else(|| {
            (
                most_supported(&ref_top, &alt_junction_counts),
                most_supported(&alt_top, &ref_junction_counts),
            )
        });
    let ref_dom_strand_info = &ref_junction_counts[&ref_dom_junc];
    let n_ref_junc = ref_dom_strand_info.total();
    let alt_dom_strand_info = &alt_junction_counts[&alt_dom_junc];
    let n_alt_junc = alt_dom_strand_info.total();

    // Check for multi-junction in ALT reads
    let alt_distinct_junctions = alt_junction_counts.len();
    if alt_distinct_junctions > 2 {
        diag_flags.push("MULTI_JUNCTION".to_string());
    }

    // Step 4: Compare dominant junctions
    let is_same = same_junction(ref_dom_junc, alt_dom_junc);
    let (pval, flag) = if is_same {
        // Same dominant junction → no divergence
        (1.0, false)
    } else {
        // Different dominant junctions → Fisher's exact test
        // 2x2 table: [REF on ref_junc, REF on alt_junc] vs [ALT on ref_junc, ALT on alt_junc]
        let ref_on_ref_junc = ref_junction_counts.get(&ref_dom_junc).map_or(0, |sc| sc.total());
        let ref_on_alt_junc = ref_junction_counts.get(&alt_dom_junc).map_or(0, |sc| sc.total());
        let alt_on_ref_junc = alt_junction_counts.get(&ref_dom_junc).map_or(0, |sc| sc.total());
        let alt_on_alt_junc = alt_junction_counts.get(&alt_dom_junc).map_or(0, |sc| sc.total());

        let (p, _or) = crate::shared::stats::fisher_exact_2x2(
            ref_on_ref_junc, ref_on_alt_junc,
            alt_on_ref_junc, alt_on_alt_junc,
        );

        (p, p < 0.05 && n_alt_junc >= ASJD_MIN_ALT_JUNC && n_ref_junc >= ASJD_MIN_REF_JUNC)
    };

    // Step 5: Classify splice motifs and GTF annotation
    let ref_known = annotation.is_junction_known(chrom, ref_dom_junc.0, ref_dom_junc.1, JUNCTION_TOLERANCE);
    let alt_known = annotation.is_junction_known(chrom, alt_dom_junc.0, alt_dom_junc.1, JUNCTION_TOLERANCE);

    if !alt_known && !is_same {
        diag_flags.push("NOVEL_ALT_JUNC".to_string());
    }

    let ref_junction_str = format!("{}-{}", ref_dom_junc.0, ref_dom_junc.1);
    let alt_junction_str = format!("{}-{}", alt_dom_junc.0, alt_dom_junc.1);

    // Step 5b: Classify splice motifs from reference sequence
    // Splice junctions have a donor (5') and acceptor (3') dinucleotide:
    //   Donor:   2bp at junction_start (intron start)
    //   Acceptor: 2bp at junction_end - 2 (intron end)
    // Canonical motifs: GT-AG (U2), GC-AG (U2 minor), AT-AC (U12)
    let ref_motif = classify_splice_motif(
        fasta_reader, chrom, ref_dom_junc.0, ref_dom_junc.1, variant.gene_strand,
    );
    let alt_motif = classify_splice_motif(
        fasta_reader, chrom, alt_dom_junc.0, alt_dom_junc.1, variant.gene_strand,
    );

    // NON_CANONICAL_MOTIF diagnostic flag
    if !is_same && alt_motif == "OTHER" {
        diag_flags.push("NON_CANONICAL_MOTIF".to_string());
    }

    // Step 5c: Strand discordance detection on the dominant ALT junction.
    // In a stranded library, reads from a genuine splice event should be predominantly
    // on one transcript strand. A minority strand fraction ≥ 30% (with ≥5 total reads
    // to avoid noise at low depth) indicates the junction may be an alignment artifact.
    // Undefined for an unstranded library (no transcript strand), so gate it off there.
    let alt_minority_frac = alt_dom_strand_info.minority_strand_fraction();
    if strandedness != rna::Strandedness::Unstranded
        && !is_same
        && n_alt_junc >= ASJD_MIN_ALT_JUNC
        && alt_minority_frac >= 0.30
    {
        diag_flags.push("STRAND_DISCORDANT".to_string());
        debug!(
            "STRAND_DISCORDANT: {}:{} alt_junc={}-{} tx+={} tx-={} minority_frac={:.2}",
            variant.chrom, variant.pos + 1,
            alt_dom_junc.0, alt_dom_junc.1,
            alt_dom_strand_info.plus, alt_dom_strand_info.minus,
            alt_minority_frac,
        );
    }

    trace!(
        "ASJD: {}:{} flag={} pval={:.4e} ref={}({}) alt={}({}) ref_n={}/{} alt_n={}/{} alt_strand={}tx+/{}tx-",
        variant.chrom, variant.pos + 1, flag, pval,
        ref_junction_str, ref_motif, alt_junction_str, alt_motif,
        n_ref_junc, n_ref_total, n_alt_junc, n_alt_total,
        alt_dom_strand_info.plus, alt_dom_strand_info.minus,
    );

    AsjdResult {
        flag,
        pval,
        ref_junction: ref_junction_str,
        alt_junction: alt_junction_str,
        ref_motif,
        alt_motif,
        ref_known,
        alt_known,
        n_ref_junc,
        n_alt_junc,
        n_ref_total,
        n_alt_total,
        diagnostic: diag_flags.join(";"),
    }
}


#[cfg(test)]
mod tests {
    use super::*;
    use rust_htslib::bam::record::CigarString;
    use std::ffi::CString;

    #[test]
    fn the_rules_baq_span_spares_the_grown_window_and_the_judges_does_not() {
        // C>TG after 6 A: the rules' windows grow left through the run, the judge's event does not
        let ctx = format!("GCATCAGTC{}CGTCATGCAGT", "A".repeat(6));
        let v = Variant::new("1".into(), 15, "C".into(), "TG".into(), "COMPLEX".into(), None, 0, 0, None, None, Some((0, ctx)), None);
        assert_eq!(baq_own_span(&v, false), Some((13, 19)));
        assert_eq!(baq_own_span(&v, true), Some((7, 19)));
    }

    #[test]
    fn test_baq_applies_threshold() {
        // Skipped within BAQ_BOUNDARY_SUPPRESS_BP of an annotated exon edge,
        // applied beyond it and without annotation, never when not requested.
        assert!(!baq_applies(true, Some(0)));
        assert!(!baq_applies(true, Some(BAQ_BOUNDARY_SUPPRESS_BP)));
        assert!(baq_applies(true, Some(BAQ_BOUNDARY_SUPPRESS_BP + 1)));
        assert!(baq_applies(true, None));
        assert!(!baq_applies(false, Some(50)));
        assert!(!baq_applies(false, None));
    }

    #[test]
    fn test_same_junction_tolerance() {
        let j = (300, 500);
        assert!(same_junction(j, j));
        assert!(same_junction(j, (300 + JUNCTION_TOLERANCE as i64, 500 - JUNCTION_TOLERANCE as i64)));
        assert!(!same_junction(j, (300, 500 + JUNCTION_TOLERANCE as i64 + 1)));
    }

    #[test]
    fn test_splice_motif_orientation_by_strand() {
        // A canonical GT-AG intron on the MINUS strand appears on the forward genome
        // as left=CT (revcomp of acceptor AG) and right=AC (revcomp of donor GT).
        let left_minus = *b"CT";
        let right_minus = *b"AC";
        // Read forward (plus orientation) it is non-canonical...
        assert_eq!(motif_label(left_minus, right_minus), "OTHER");
        // ...but minus orientation (revcomp + donor/acceptor swap) recovers GT-AG.
        assert_eq!(motif_label(revcomp2(right_minus), revcomp2(left_minus)), "GT-AG");

        // Plus-strand canonical intron: left=GT donor, right=AG acceptor.
        assert_eq!(motif_label(*b"GT", *b"AG"), "GT-AG");

        // Building-block sanity.
        assert_eq!(revcomp2(*b"AC"), *b"GT");
        assert_eq!(revcomp2(*b"CT"), *b"AG");
        assert_eq!(canonical_motif(*b"AT", *b"AC"), Some("AT-AC"));
        assert_eq!(canonical_motif(*b"CC", *b"GG"), None);
    }

    /// Build a synthetic BAM record for testing.
    ///
    /// Creates a minimal Record with the given sequence, qualities, CIGAR,
    /// and mapping position. All other fields are set to sensible defaults
    /// (unmapped=false, mapq=60, proper_pair=true, forward strand).
    fn build_record(seq: &[u8], qual: &[u8], cigar: &CigarString, pos: i64) -> Record {
        let mut record = Record::new();
        let qname = CString::new("test_read").unwrap();
        record.set(
            qname.as_bytes(), // qname
            Some(cigar),       // cigar
            seq,               // seq
            qual,              // qual
        );
        record.set_pos(pos);
        record.set_tid(0);
        record.set_mapq(60);
        // Set as mapped, proper pair, first in template
        record.set_flags(0x01 | 0x02 | 0x40); // paired + proper + read1
        record
    }

    /// Helper: build a Variant with the given position, ref, and alt alleles.
    fn build_variant(pos: i64, ref_allele: &str, alt_allele: &str) -> Variant {
        Variant {
            chrom: "1".to_string(),
            pos,
            ref_allele: ref_allele.to_string(),
            alt_allele: alt_allele.to_string(),
            variant_type: String::new(),
            ref_context: None,
            ref_context_start: 0,
            repeat_span: 0,
            gene_strand: None,
            shift_region: None,
            event_ref: None,
            boundary_span: None,
            listed_neighbours: Vec::new(),
            reach_rows: Vec::new(),
            reach_unrecorded: false,
            judge_routed: false,
            whole_ref: None,
            listed_indels: Vec::new(),
        }
    }

    /// Build a minimal single-contig HeaderView for binning tests.
    fn build_header_with_contig(name: &str, len: i64) -> bam::HeaderView {
        let mut header = bam::Header::new();
        let mut sq = bam::header::HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", name);
        sq.push_tag(b"LN", len);
        header.push_record(&sq);
        bam::HeaderView::from_header(&header)
    }

    // ── contig-naming reconciliation (chr1 vs 1) ──

    #[test]
    fn test_resolve_tid_reconciles_contig_naming() {
        // BAM uses UCSC "chr1"; a variant may arrive as "1" (or vice-versa). resolve_tid
        // must reconcile both so reads are found — the fix for the silent zero-count when
        // naming differs — and return None only for a genuine miss (which then warns).
        let ucsc = build_header_with_contig("chr1", 1_000);
        assert_eq!(resolve_tid(&ucsc, "chr1"), Some(0)); // exact
        assert_eq!(resolve_tid(&ucsc, "1"), Some(0)); // "1" reconciled to "chr1"
        assert_eq!(resolve_tid(&ucsc, "chr2"), None); // genuine miss

        let b37 = build_header_with_contig("1", 1_000);
        assert_eq!(resolve_tid(&b37, "1"), Some(0)); // exact
        assert_eq!(resolve_tid(&b37, "chr1"), Some(0)); // "chr1" reconciled to "1"
        assert_eq!(resolve_tid(&b37, "chrX"), None); // genuine miss
    }

    // ── bin fetch-end must cover the anchor variant's full ref span ──

    #[test]
    fn test_bin_covers_anchor_deletion_ref_span() {
        // A bin anchored by a deletion whose ref span exceeds the window must
        // still fetch the deletion's right breakpoint. Before the anchor-aware
        // seed, bin.end stopped at bin_start + window and dropped reads aligned
        // past it (clip-admitted carriers of a long event).
        let header = build_header_with_contig("1", 1_000_000);
        let window = 10_000_i64;

        // Anchor is a 12kb deletion (ref span > window); a SNP sits within it.
        let big_ref = "A".repeat(12_000);
        let variants = vec![
            build_variant(1_000, &big_ref, "A"),
            build_variant(2_000, "C", "T"),
        ];

        let bins = build_genomic_bins(&variants, &header, window, BIN_MAX_VARIANTS);
        assert_eq!(bins.len(), 1, "both variants belong in one bin");
        let bin = &bins[0];

        // End-coverage invariant for EVERY variant, anchor included.
        for (k, v) in variants.iter().enumerate() {
            let ref_end = v.pos + v.ref_allele.len() as i64; // exclusive ref end
            assert!(
                bin.end >= ref_end,
                "bin.end ({}) must cover variant {} ref end ({})",
                bin.end,
                k,
                ref_end,
            );
            assert!(bin.start <= v.pos, "bin.start must cover variant {} pos", k);
        }
        // The anchor deletion's right breakpoint is at 1000 + 12000 = 13000.
        assert!(
            bin.end >= 13_000,
            "anchor deletion right breakpoint (13000) must be fetched, got bin.end={}",
            bin.end,
        );
    }

    #[test]
    fn every_variant_lands_in_one_bin_whose_fetch_holds_its_window() {
        // Bin geometry is performance only: under any window and cap, each variant
        // belongs to exactly one bin, and that bin's fetch holds the variant's whole
        // read window (`window::read_window`, the filter each
        // variant applies to the bin's cached reads). Random clusters of SNVs and
        // indels up to 300bp, with repeat spans, over a deterministic LCG.
        let header = build_header_with_contig("1", 1_000_000);
        let mut state: u64 = 0x5eed;
        let mut next = |n: u64| -> u64 {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (state >> 33) % n
        };
        for _trial in 0..200 {
            let count = 1 + next(40) as usize;
            let mut variants = Vec::with_capacity(count);
            for _ in 0..count {
                let pos = 1 + next(30_000) as i64;
                let ref_len = if next(3) == 0 { 1 + next(300) as usize } else { 1 };
                let mut v = build_variant(pos, &"A".repeat(ref_len), "A");
                v.repeat_span = next(40) as usize;
                variants.push(v);
            }
            for &window in &[1_i64, 7, 100, 10_000] {
                for &cap in &[1_usize, 2, 3, 200] {
                    let bins = build_genomic_bins(&variants, &header, window, cap);
                    let mut seen = vec![0_usize; variants.len()];
                    for bin in &bins {
                        assert!(bin.variant_indices.len() <= cap);
                        for &k in &bin.variant_indices {
                            seen[k] += 1;
                            let v = &variants[k];
                            let (lo, hi) = window::read_window(v);
                            assert!(
                                bin.start <= lo && bin.end >= hi,
                                "window {window} cap {cap}: bin [{}, {}) misses variant at {} \
                                 (read window [{lo}, {hi}))",
                                bin.start, bin.end, v.pos,
                            );
                            let (g_lo, g_hi) = window::guard_window(v);
                            assert!(
                                bin.start <= g_lo && bin.end >= g_hi,
                                "window {window} cap {cap}: bin [{}, {}) misses the guard window of the variant at {} \
                                 ([{g_lo}, {g_hi}))",
                                bin.start, bin.end, v.pos,
                            );
                        }
                        assert_regions_hold(bin, &variants, &vec![None; variants.len()]);
                    }
                    assert!(seen.iter().all(|&n| n == 1), "window {window} cap {cap}: {seen:?}");
                }
            }
        }
        // Rows of every kind prepared against a reference (the observed-allele scan, the
        // exact-carrier guard's tallies and the junction guard's walks read past the read
        // window), some with a decomposed twin: every bin's regions hold every interval each
        // member's and twin's rules read.
        let mut rng = Lcg::new(0x5eed_0500);
        let mut far = 0;
        for _ in 0..60 {
            let mut ctx = reference(&mut rng, 32_000);
            let count = 1 + rng.below(40) as usize;
            let mut variants = Vec::with_capacity(count);
            let mut decomposed = Vec::with_capacity(count);
            for _ in 0..count {
                let at = 700 + rng.below(30_000) as usize;
                let v = prepared_row_at(&mut rng, &mut ctx, at);
                decomposed.push(rng.chance(1, 3).then(|| prepared_row_at(&mut rng, &mut ctx, at)));
                variants.push(v);
            }
            for v in variants.iter().chain(decomposed.iter().flatten()) {
                let (r_lo, r_hi) = window::read_window(v);
                let (lo, hi) = row_reach(v);
                far += usize::from(lo < r_lo || hi > r_hi);
            }
            for &window in &[1_i64, 7, 100, 10_000] {
                for &cap in &[1_usize, 2, 3, 200] {
                    for bin in &build_genomic_bins(&variants, &header, window, cap) {
                        assert_regions_hold(bin, &variants, &decomposed);
                    }
                }
            }
        }
        assert!(far > 200, "{far} rows whose rules read past the read window");
    }

    #[test]
    fn a_twins_reach_beside_its_bin_is_fetched_at_the_bins_nearest_base() {
        // A twin away from its row (prep places a twin at its row's position; the fetch does not
        // rest on that): its reach outside the bin becomes the bin's base nearest it, the base a
        // read reaching from the bin to the twin's reach holds; inside the bin it is the reach.
        let header = build_header_with_contig("1", 1_000_000);
        let variants = vec![build_variant(1_000, "C", "T")];
        let bin = &build_genomic_bins(&variants, &header, BIN_WINDOW, BIN_MAX_VARIANTS)[0];
        assert_eq!(window::read_window(&variants[0]), (995, 1_006));
        assert_eq!(bin.start, 995);
        // (an SNV's reach: its read window, and the observed-allele scan a base wider each side)
        assert_eq!(row_reach(&variants[0]), (994, 1_007));
        for (twin_at, want) in [
            (100, vec![(995, 1_007)]),
            (500_000, vec![(995, 1_007), (bin.end - 1, bin.end)]),
            (bin.end - 3, vec![(995, 1_007), (bin.end - 9, bin.end)]),
            (5_000, vec![(995, 1_007), (4_994, 5_007)]),
        ] {
            let twin = Some(build_variant(twin_at, "G", "A"));
            assert_eq!(fetch_regions(bin, &variants, &[twin]), want, "a twin at {twin_at}");
        }
    }

    /// The checks on a bin's regions ([`fetch_regions`]): at least one, sorted, each inside
    /// the bin, apart by more than [`FETCH_GAP`]; each member's read window and guard window
    /// inside one region; and every interval each member's and each twin's rules read (the
    /// functions each rule takes its own interval from), cut to the bin, inside one region.
    fn assert_regions_hold(bin: &GenomicBin, variants: &[Variant], decomposed: &[Option<Variant>]) {
        let regions = fetch_regions(bin, variants, decomposed);
        assert!(!regions.is_empty(), "no region for bin [{}, {})", bin.start, bin.end);
        for &(lo, hi) in &regions {
            assert!(bin.start <= lo && lo < hi && hi <= bin.end, "region [{lo}, {hi}) outside bin [{}, {})", bin.start, bin.end);
        }
        for pair in regions.windows(2) {
            assert!(pair[0].1 + FETCH_GAP < pair[1].0, "regions {pair:?} unsorted, overlapping or too close");
        }
        let in_one = |(lo, hi): (i64, i64)| regions.iter().any(|&(r0, r1)| r0 <= lo && hi <= r1);
        let cut_in_one = |(lo, hi): (i64, i64)| {
            let (a, b) = (lo.max(bin.start), hi.min(bin.end));
            a >= b || in_one((a, b))
        };
        for &k in &bin.variant_indices {
            let v = &variants[k];
            for w in [window::read_window(v), window::guard_window(v)] {
                assert!(in_one(w), "{w:?} of the row at {} in no region of {regions:?}", v.pos);
            }
            for v in std::iter::once(v).chain(decomposed[k].as_ref()) {
                let [main_tally, indel_tally] = carrier::guard_tally_reach(v);
                let rules = [Some(window::read_window(v)), Some(window::guard_window(v)), Some(observed::scan_reach(v)), main_tally, indel_tally]
                    .into_iter()
                    .flatten()
                    .chain(junction::guard_reach(v).into_iter().flatten());
                for w in rules {
                    assert!(cut_in_one(w), "{w:?} of {}>{} at {}, cut to bin [{}, {}), in no region of {regions:?}", v.ref_allele, v.alt_allele, v.pos, bin.start, bin.end);
                }
            }
        }
    }

    /// A row of every kind at `at` on `ctx`, prepared as prep prepares one (its event reference
    /// 600 bases each side of its REF span, and past it as many more as it deletes,
    /// `junction::reference_past`; 1,200 for a row in a long repeat):
    /// - one in five, a deletion of 50 to 119 bases the junction judge reads, the bases after it
    ///   written to repeat its first 0 to 7 (a microhomology it slides through, so the junction's
    ///   site reaches past the read window);
    /// - one in six of the rest, a one-unit insertion or deletion in a tandem repeat of about
    ///   900 bases written around `at` (the event grows through it, so the guard's tallies reach
    ///   past the guard window);
    /// - else `random_row_at`'s.
    fn prepared_row_at(rng: &mut Lcg, ctx: &mut [u8], at: usize) -> Variant {
        let mut margin = 600;
        let mut v = if rng.chance(1, 5) {
            let len = 50 + rng.below(70) as usize;
            for i in 0..rng.below(8) as usize {
                ctx[at + 1 + len + i] = ctx[at + 1 + i];
            }
            let r = &ctx[at..at + 1 + len];
            build_variant(at as i64, std::str::from_utf8(r).unwrap(), std::str::from_utf8(&r[..1]).unwrap())
        } else if rng.chance(1, 6) {
            let unit: Vec<u8> = (0..2 + rng.below(2)).map(|_| b"ACGT"[rng.below(4) as usize]).collect();
            for (i, base) in ctx[at - 450..at + 450].iter_mut().enumerate() {
                *base = unit[i % unit.len()];
            }
            margin = 1_200;
            let (r, a) = if rng.chance(1, 2) {
                (ctx[at..at + 1].to_vec(), ctx[at..at + 1 + unit.len()].to_vec())
            } else {
                (ctx[at..at + 1 + unit.len()].to_vec(), ctx[at..at + 1].to_vec())
            };
            build_variant(at as i64, std::str::from_utf8(&r).unwrap(), std::str::from_utf8(&a).unwrap())
        } else {
            random_row_at(rng, ctx, at).0
        };
        v.repeat_span = rng.below(10) as usize;
        let lo = at.saturating_sub(margin);
        let hi = (at + v.ref_allele.len() + margin + junction::reference_past(&v) as usize).min(ctx.len());
        v.event_ref = Some((lo as i64, String::from_utf8(ctx[lo..hi].to_vec()).unwrap()));
        v
    }

    // ── ASJD per-fragment junction dedup ──

    #[test]
    fn test_junction_tally_dedup_removes_spurious_discordance() {
        // A junction supported by 3 single-mate '+' fragments and 1 fragment whose
        // BOTH mates span it on '-' (the overlapping-mate case, common on real RNA).
        let mut t = JunctionTally::default();
        let j = (100i64, 200i64);
        t.add(1, &[j], false); // frag 1, '+'
        t.add(2, &[j], false); // frag 2, '+'
        t.add(3, &[j], false); // frag 3, '+'
        t.add(4, &[j], true); // frag 4, '-' (mate A)
        t.add(4, &[j], true); // frag 4, '-' (mate B) → must collapse

        let c = &t.counts[&j];
        assert_eq!((c.plus, c.minus), (3, 1), "fragment 4 votes once, not twice");
        assert_eq!(t.n_total, 4, "four distinct fragments");
        assert_eq!(t.collapsed, 1, "frag 4's second mate collapsed");
        // Deduped minority fraction 1/4 = 0.25 is below the 0.30 STRAND_DISCORDANT
        // threshold; the raw per-mate count (+3/-2 = 0.40) would have fired it.
        assert!(
            c.minority_strand_fraction() < 0.30,
            "deduped fraction must clear the discordance threshold"
        );
    }

    #[test]
    fn test_junction_tally_fragment_spans_two_junctions() {
        // One fragment spanning two distinct junctions votes once per junction and
        // counts once toward the allele total (no collapse — different junctions).
        let mut t = JunctionTally::default();
        let (j1, j2) = ((100i64, 200i64), (300i64, 400i64));
        t.add(1, &[j1, j2], false);
        assert_eq!(t.n_total, 1, "one fragment");
        assert_eq!(t.counts[&j1].plus, 1);
        assert_eq!(t.counts[&j2].plus, 1);
        assert_eq!(t.collapsed, 0, "distinct junctions are not collapses");
    }

    // ── Phase 0 N-base defense tests ──

    #[test]
    fn test_check_snp_n_base_high_bq() {
        // N base with BQ=30 should be classified as neither, not third allele.
        // Defense-in-depth: fgbio assigns BQ ≈ 2 to N, but raw BAMs may not.
        // Without the explicit N guard in check_snp, N would pass the BQ gate
        // (30 >= 20) and fall through to the REF/ALT comparison as "neither"
        // with qual=0 — correct result but wrong reason (no explicit N handling).
        let seq = b"AANTTCC";
        let qual = &[30, 30, 30, 30, 30, 30, 30]; // N at pos 2 has BQ=30
        let cigar = CigarString(vec![Cigar::Match(7)]);
        let record = build_record(seq, qual, &cigar, 100);

        let variant = build_variant(102, "A", "T");
        let result = check_snp(&record, &variant, record.qual(), 20);

        assert!(!result.is_ref, "N should not be classified as REF");
        assert!(!result.is_alt, "N should not be classified as ALT");
        assert_eq!(result.qual, 0, "N should have qual=0 (uninformative)");
        assert!(result.has_n_base, "SNP N base should set has_n_base=true");
    }

    #[test]
    fn test_check_snp_n_base_low_bq_also_filtered() {
        // N base with BQ=2 (typical duplex) — caught by BQ gate first.
        // Verifies the BQ gate is the first line of defense.
        let seq = b"AANTTCC";
        let qual = &[30, 30, 2, 30, 30, 30, 30]; // N at pos 2 has BQ=2
        let cigar = CigarString(vec![Cigar::Match(7)]);
        let record = build_record(seq, qual, &cigar, 100);

        let variant = build_variant(102, "A", "T");
        let result = check_snp(&record, &variant, record.qual(), 20);

        assert!(!result.is_ref, "N with low BQ should not be REF");
        assert!(!result.is_alt, "N with low BQ should not be ALT");
        // Low BQ N is caught by the BQ gate first (before the N check),
        // so has_n_base is NOT set — it never reaches the N guard.
        // This is correct: the read is filtered for quality reasons,
        // not N-masking reasons. The has_n_base flag is for reads that
        // *pass* BQ but carry N (defense-in-depth).
    }

    // ── MNP check_mnp tests ──

    #[test]
    fn test_mnp_high_quality_matches_ref() {
        // 2bp MNP: REF=AT, ALT=CG. Read has AT (matches REF).
        // All qualities >= 20.
        let seq = b"AAATGCC";
        let qual = &[30, 30, 30, 35, 30, 30, 30]; // all high quality
        let cigar = CigarString(vec![Cigar::Match(7)]);
        let record = build_record(seq, qual, &cigar, 100);

        // Variant at pos 102-103 (0-based), REF=AT, ALT=CG
        let variant = build_variant(102, "AT", "CG");
        let result = check_mnp(&record, &variant, record.qual(), 20);

        match result {
            MnpResult::Ref(q, _) => assert!(q >= 20, "Quality should be >= 20, got {}", q),
            other => panic!("Expected MnpResult::Ref, got {:?}", format_mnp_result(&other)),
        }
    }

    #[test]
    fn test_mnp_high_quality_matches_alt() {
        // 2bp MNP: REF=AT, ALT=CG. Read has CG (matches ALT).
        let seq = b"AACGGCC";
        let qual = &[30, 30, 35, 38, 30, 30, 30];
        let cigar = CigarString(vec![Cigar::Match(7)]);
        let record = build_record(seq, qual, &cigar, 100);

        let variant = build_variant(102, "AT", "CG");
        let result = check_mnp(&record, &variant, record.qual(), 20);

        match result {
            MnpResult::Alt(q, _, confirmed) => {
                assert!(q >= 20, "Quality should be >= 20, got {}", q);
                assert!(confirmed, "both discriminating bases read as ALT → confirmed");
            }
            other => panic!("Expected MnpResult::Alt, got {:?}", format_mnp_result(&other)),
        }
    }

    #[test]
    fn test_mnp_one_low_quality_base_classified_by_unmasked() {
        // 2bp MNP: REF=AT, ALT=CG. Read has CG (matches ALT).
        // Pos 0 (C): Q=35 ≥ 20 → unmasked, matches ALT.
        // Pos 1 (G): Q=8 < 20 → masked, cannot vote.
        // OLD behavior: min(35, 8) = 8 < 20 → LowQuality (entire read dropped).
        // NEW behavior: 1 unmasked position matches ALT → Alt (read recovered).
        // This is the key improvement: masked per-position evaluation
        // recovers reads where only some discriminating positions are low-quality.
        let seq = b"AACGGCC";
        let qual = &[30, 30, 35, 8, 30, 30, 30]; // pos 3: Q=8 < 20 → masked
        let cigar = CigarString(vec![Cigar::Match(7)]);
        let record = build_record(seq, qual, &cigar, 100);

        let variant = build_variant(102, "AT", "CG");
        let result = check_mnp(&record, &variant, record.qual(), 20);

        match result {
            MnpResult::Alt(q, _, _) => assert!(q > 0, "Expected Alt with quality > 0, got {}", q),
            other => panic!(
                "Expected Alt for DNP with one masked position (recovered by masked eval), got {:?}",
                format_mnp_result(&other)
            ),
        }
    }

    #[test]
    fn test_mnp_all_low_quality() {
        // Both bases below threshold.
        let seq = b"AACGGCC";
        let qual = &[30, 30, 5, 8, 30, 30, 30]; // pos 2: Q=5, pos 3: Q=8
        let cigar = CigarString(vec![Cigar::Match(7)]);
        let record = build_record(seq, qual, &cigar, 100);

        let variant = build_variant(102, "AT", "CG");
        let result = check_mnp(&record, &variant, record.qual(), 20);

        assert!(
            matches!(result, MnpResult::LowQuality(..)),
            "Expected LowQuality when all bases below threshold"
        );
    }

    #[test]
    fn test_mnp_third_allele() {
        // 2bp MNP: REF=AT, ALT=CG. Read has TT (matches neither).
        // All qualities pass threshold.
        let seq = b"AATTGCC";
        let qual = &[30, 30, 35, 38, 30, 30, 30];
        let cigar = CigarString(vec![Cigar::Match(7)]);
        let record = build_record(seq, qual, &cigar, 100);

        let variant = build_variant(102, "AT", "CG");
        let result = check_mnp(&record, &variant, record.qual(), 20);

        assert!(
            matches!(result, MnpResult::ThirdAllele(..)),
            "Expected ThirdAllele when bases match neither REF nor ALT"
        );
    }

    #[test]
    fn test_mnp_indel_in_block_structural() {
        // 3bp MNP: REF=ATG, ALT=CGC. Read has CIGAR 1M 1I 1D 2M,
        // creating a non-contiguous mapping across the MNP block.
        // The contiguity check should detect this and return Structural.
        let seq = b"AACXGCC"; // 7 bases, but CIGAR rearranges alignment
        let qual = &[30, 30, 35, 38, 35, 30, 30];
        // CIGAR: 2M 1I 1D 3M = consumes 2+0+1+3=6 ref, 2+1+0+3=6 read
        let cigar = CigarString(vec![
            Cigar::Match(2),
            Cigar::Ins(1),
            Cigar::Del(1),
            Cigar::Match(3),
        ]);
        let record = build_record(seq, qual, &cigar, 100);

        // Variant spans pos 102-104 (3bp MNP)
        // With the indel, positions won't be contiguous in read space
        let variant = build_variant(102, "ATG", "CGC");
        let result = check_mnp(&record, &variant, record.qual(), 20);

        assert!(
            matches!(result, MnpResult::Structural),
            "Expected Structural when indel exists in MNP block"
        );
    }

    #[test]
    fn test_mnp_partial_coverage_structural() {
        // 3bp MNP but read only covers first 2 positions.
        // Read: 3 bases starting at pos 101, so covers 101-103.
        // Variant: pos 102-104 → pos 104 not covered.
        let seq = b"ACG";
        let qual = &[30, 35, 38];
        let cigar = CigarString(vec![Cigar::Match(3)]);
        let record = build_record(seq, qual, &cigar, 101);

        let variant = build_variant(102, "ATG", "CGC");
        let result = check_mnp(&record, &variant, record.qual(), 20);

        assert!(
            matches!(result, MnpResult::Structural),
            "Expected Structural when read doesn't fully cover MNP"
        );
    }

    #[test]
    fn test_mnp_position_not_found_structural() {
        // Read starts after the variant position.
        let seq = b"ATCGATCG";
        let qual = &[30; 8];
        let cigar = CigarString(vec![Cigar::Match(8)]);
        let record = build_record(seq, qual, &cigar, 200); // far beyond variant

        let variant = build_variant(102, "AT", "CG");
        let result = check_mnp(&record, &variant, record.qual(), 20);

        assert!(
            matches!(result, MnpResult::Structural),
            "Expected Structural when variant position not in read"
        );
    }

    #[test]
    fn test_mnp_5bp_tert_pattern() {
        // 5bp MNP mimicking TERT: GAGGG→AAGGA
        // Read carries the ALT allele AAGGA at high quality.
        let seq = b"CCAAGGATTT";
        let qual = &[30, 30, 35, 38, 32, 36, 34, 30, 30, 30];
        let cigar = CigarString(vec![Cigar::Match(10)]);
        let record = build_record(seq, qual, &cigar, 100);

        // Variant at pos 102-106
        let variant = build_variant(102, "GAGGG", "AAGGA");
        let result = check_mnp(&record, &variant, record.qual(), 20);

        match result {
            MnpResult::Alt(q, _, _) => assert!(q >= 20, "Quality should be >= 20, got {}", q),
            other => panic!("Expected MnpResult::Alt for TERT-like 5bp MNP, got {:?}",
                           format_mnp_result(&other)),
        }
    }

    #[test]
    fn test_mnp_min_bq_boundary() {
        // Test the exact boundary: min(BQ) == min_baseq should PASS.
        let seq = b"AACGGCC";
        let qual = &[30, 30, 20, 30, 30, 30, 30]; // min BQ = 20 == threshold
        let cigar = CigarString(vec![Cigar::Match(7)]);
        let record = build_record(seq, qual, &cigar, 100);

        let variant = build_variant(102, "AT", "CG");
        let result = check_mnp(&record, &variant, record.qual(), 20);

        match result {
            MnpResult::Alt(q, _, _) => assert!(q >= 20, "Should pass at exact threshold boundary"),
            other => panic!("Expected Alt at exact BQ threshold, got {:?}",
                           format_mnp_result(&other)),
        }
    }

    /// Helper to format MnpResult for panic messages
    fn format_mnp_result(result: &MnpResult) -> String {
        match result {
            MnpResult::Ref(q, n) => format!("Ref(q={}, had_n={})", q, n),
            MnpResult::Alt(q, n, c) => format!("Alt(q={}, had_n={}, confirmed={})", q, n, c),
            MnpResult::LowQuality(p, n) => format!("LowQuality(partial={}, had_n={})", p, n),
            MnpResult::ThirdAllele(p, n) => format!("ThirdAllele(partial={}, had_n={})", p, n),
            MnpResult::Structural => "Structural".to_string(),
        }
    }

    // ── Selective discriminating-position quality gate regression tests ──

    #[test]
    fn test_mnp_low_qual_non_discriminating_passes() {
        // TERT-like ONP: GAGGG→AAGGA (5bp, positions 0 and 4 discriminating).
        // Positions 1-3 are non-discriminating (REF==ALT: A=A, G=G, G=G).
        // Read carries AAGGA (ALT). Low quality at non-discriminating pos 2.
        // Old behavior: min(BQ) across ALL = 5 < 20 → LowQuality (WRONG).
        // New behavior: min(BQ) across discriminating (pos 0, 4) = 32 ≥ 20 → ALT (CORRECT).
        let seq = b"CCAAGGACC";
        let qual = &[30, 30, 35, 38, 5, 36, 32, 30, 30]; // pos 4 (offset +2): Q=5 (non-discriminating)
        let cigar = CigarString(vec![Cigar::Match(9)]);
        let record = build_record(seq, qual, &cigar, 100);

        let variant = build_variant(102, "GAGGG", "AAGGA");
        let result = check_mnp(&record, &variant, record.qual(), 20);

        match result {
            MnpResult::Alt(q, _, _) => assert!(q >= 20,
                "Should classify as ALT when non-discriminating bases are low quality, got q={}", q),
            other => panic!(
                "Expected Alt for TERT ONP with low-qual non-discriminating pos, got {:?}",
                format_mnp_result(&other)),
        }
    }

    #[test]
    fn test_mnp_low_qual_one_discriminating_classified_by_unmasked() {
        // All-discriminating DNP: GG→AA (both positions differ).
        // Read carries AA (ALT). Pos 0: Q=8 < 20 → masked. Pos 1: Q=38 ≥ 20 → unmasked.
        // OLD behavior: min(discriminating BQ) = 8 < 20 → LowQuality.
        // NEW behavior: 1 unmasked position matches ALT → Alt (read recovered).
        let seq = b"CCAAGCC";
        let qual = &[30, 30, 8, 38, 30, 30, 30]; // pos 2 (discriminating): Q=8
        let cigar = CigarString(vec![Cigar::Match(7)]);
        let record = build_record(seq, qual, &cigar, 100);

        let variant = build_variant(102, "GG", "AA");
        let result = check_mnp(&record, &variant, record.qual(), 20);

        match result {
            MnpResult::Alt(q, _, _) => assert!(q > 0, "Expected Alt with quality > 0, got {}", q),
            other => panic!(
                "Expected Alt for DNP with one masked discriminating position, got {:?}",
                format_mnp_result(&other)
            ),
        }
    }

    #[test]
    fn test_mnp_third_allele_partial_alt_match() {
        // TERT-like ONP: GAGGG→AAGGA. Read carries AAGGG (only pos 0 mutated).
        // This is the typical misannotated compound SNP pattern.
        // All discriminating positions (0 and 4) have high quality.
        let seq = b"CCAAGGGTTT";
        let qual = &[30, 30, 35, 38, 32, 36, 34, 30, 30, 30];
        let cigar = CigarString(vec![Cigar::Match(10)]);
        let record = build_record(seq, qual, &cigar, 100);

        let variant = build_variant(102, "GAGGG", "AAGGA");
        let result = check_mnp(&record, &variant, record.qual(), 20);

        assert!(
            matches!(result, MnpResult::ThirdAllele(..)),
            "Expected ThirdAllele for partial ALT match (only pos 0 mutated)"
        );
    }

    // ── Phase 1: Masked per-position evaluation tests ──

    #[test]
    fn test_mnp_partial_match_count_in_third_allele() {
        // TERT-like ONP: GAGGG→AAGGA (discriminating positions: 0 and 4).
        // Read carries AAGGG: pos 0 matches ALT (G→A), pos 4 matches REF (G, not A).
        // Expected: ThirdAllele with positions_matching_alt=1
        let seq = b"CCAAGGGTTT";
        let qual = &[30, 30, 35, 38, 32, 36, 34, 30, 30, 30];
        let cigar = CigarString(vec![Cigar::Match(10)]);
        let record = build_record(seq, qual, &cigar, 100);

        let variant = build_variant(102, "GAGGG", "AAGGA");
        let result = check_mnp(&record, &variant, record.qual(), 20);

        match result {
            MnpResult::ThirdAllele(partial, _) => assert_eq!(partial, 1,
                "Expected 1 position matching ALT (pos 0), got {}", partial),
            other => panic!("Expected ThirdAllele(1), got {:?}", format_mnp_result(&other)),
        }
    }

    #[test]
    fn test_mnp_all_masked_returns_low_quality_with_zero_partial() {
        // DNP: GG→AA. Read has AA (would match ALT) but both positions have Q < 20.
        // All discriminating positions masked → LowQuality.
        // positions_matching_alt only counts UNMASKED positions,
        // so when ALL positions are masked, partial=0 (no reliable evidence).
        let seq = b"CCAAGCC";
        let qual = &[30, 30, 5, 8, 30, 30, 30]; // both discriminating positions low-Q
        let cigar = CigarString(vec![Cigar::Match(7)]);
        let record = build_record(seq, qual, &cigar, 100);

        let variant = build_variant(102, "GG", "AA");
        let result = check_mnp(&record, &variant, record.qual(), 20);

        match result {
            MnpResult::LowQuality(partial, _) => assert_eq!(partial, 0,
                "All positions masked → no reliable ALT evidence, expected 0, got {}", partial),
            other => panic!("Expected LowQuality(0), got {:?}", format_mnp_result(&other)),
        }
    }

    #[test]
    fn test_mnp_n_base_at_one_discriminating_position_recovers_alt() {
        // TERT-like ONP: GAGGG→AAGGA (discriminating positions: 0 and 4).
        // Read carries NAGGA: pos 0 is N (masked), pos 4 matches ALT (A).
        // 1 unmasked position matches ALT → Alt (read recovered).
        let seq = b"CCNAGGATTTT";
        let qual = &[30, 30, 30, 38, 32, 36, 34, 30, 30, 30, 30];
        let cigar = CigarString(vec![Cigar::Match(11)]);
        let record = build_record(seq, qual, &cigar, 100);

        let variant = build_variant(102, "GAGGG", "AAGGA");
        let result = check_mnp(&record, &variant, record.qual(), 20);

        match result {
            MnpResult::Alt(q, had_n, confirmed) => {
                assert!(q > 0,
                    "Expected Alt when N masks one position but other unmasked matches ALT, got q={}", q);
                assert!(had_n,
                    "Expected had_n=true when N base present at discriminating position");
                assert!(!confirmed, "an N-masked discriminating base → not confirmed");
            }
            other => panic!(
                "Expected Alt for ONP with N at one discriminating position, got {:?}",
                format_mnp_result(&other)),
        }
    }

    #[test]
    fn test_mnp_n_base_at_all_discriminating_returns_low_quality() {
        // DNP: GG→AA. Read has NA (N at pos 0 masks it, pos 1 has low Q).
        // Both discriminating positions masked → LowQuality.
        let seq = b"CCNAGCC";
        let qual = &[30, 30, 30, 5, 30, 30, 30]; // pos 3: Q=5 < 20
        let cigar = CigarString(vec![Cigar::Match(7)]);
        let record = build_record(seq, qual, &cigar, 100);

        let variant = build_variant(102, "GG", "AA");
        let result = check_mnp(&record, &variant, record.qual(), 20);

        assert!(
            matches!(result, MnpResult::LowQuality(..)),
            "Expected LowQuality when all discriminating positions masked (N + low-Q)"
        );
    }

    #[test]
    fn test_mnp_all_n_high_bq_both_masked() {
        // Phase 0.6 plan: "DNP CC→TT: read carries NN with BQ=[30, 30].
        // Both positions masked → LowQuality (contributes to DP only)."
        //
        // This is distinct from test_mnp_n_base_at_all_discriminating_returns_low_quality
        // (which uses N + low-Q). Here BOTH positions are N with HIGH BQ, verifying
        // that the N guard masks independently of the BQ gate. If the N guard were
        // removed, this test would fail (high-BQ N would pass the BQ gate and
        // fall through as ThirdAllele), while the N+low-Q test would still pass.
        let seq = b"CCNNGCC";
        let qual = &[30, 30, 30, 30, 30, 30, 30]; // ALL high BQ — N masking is sole defense
        let cigar = CigarString(vec![Cigar::Match(7)]);
        let record = build_record(seq, qual, &cigar, 100);

        let variant = build_variant(102, "CC", "TT");
        let result = check_mnp(&record, &variant, record.qual(), 20);

        match result {
            MnpResult::LowQuality(partial, had_n) => {
                assert_eq!(partial, 0,
                    "All-N should have 0 partial ALT matches (no reliable evidence)");
                assert!(had_n,
                    "All-N with high BQ should report had_n=true for n_count tracking");
            }
            other => panic!(
                "Expected LowQuality for NN read with high BQ, got {:?}. \
                 If this returned ThirdAllele, the N guard may be missing.",
                format_mnp_result(&other)),
        }
    }

    #[test]
    fn test_classify_result_partial_match_count() {
        // Verify ClassifyResult::neither_with_partial carries partial count and has_n
        let r = ClassifyResult::neither_with_partial(ClassifyPhase::MaskedCompare, 3, false);
        assert!(!r.is_ref, "neither_with_partial should not be REF");
        assert!(!r.is_alt, "neither_with_partial should not be ALT");
        assert_eq!(r.partial_match_count, 3, "partial_match_count should be 3");
        assert!(!r.has_n_base, "has_n_base should be false when has_n=false");

        // Verify has_n=true is propagated
        let r_n = ClassifyResult::neither_with_partial(ClassifyPhase::MaskedCompare, 2, true);
        assert!(r_n.has_n_base, "has_n_base should be true when has_n=true");
        assert_eq!(r_n.partial_match_count, 2, "partial_match_count should be 2");

        // Verify standard constructors have partial_match_count == 0
        let r2 = ClassifyResult::is_alt(30, ClassifyPhase::Structural);
        assert_eq!(r2.partial_match_count, 0, "is_alt should have partial=0");
        let r3 = ClassifyResult::neither(ClassifyPhase::Structural);
        assert_eq!(r3.partial_match_count, 0, "neither should have partial=0");
    }

    #[test]
    fn test_base_counts_any_alt_invariant() {
        // Verify structural invariants of BaseCounts:
        //   1. any_alt = ad + partial_alt
        //   2. any_alt >= ad (partial_alt is non-negative)
        //   3. DP >= RD + AD + partial_alt + n_count (decomposition)
        //
        // These must hold regardless of variant type or classification path.
        use crate::types::BaseCounts;

        // ── Case 1: MNP-like scenario (mixed full + partial ALT) ──
        let mut counts = BaseCounts { dp: 20, ..Default::default() };

        // Simulate: 3 full ALT reads + 2 partial reads + 5 REF + 2 N + 8 other
        for _ in 0..3 {
            counts.ad += 1;
            counts.any_alt += 1; // Full ALT → any_alt++
        }
        for _ in 0..2 {
            counts.any_alt += 1;
            counts.partial_alt += 1; // Partial → any_alt++, partial_alt++
        }
        counts.rd = 5;
        counts.n_count = 2;

        // Invariant 1: any_alt = ad + partial_alt
        assert_eq!(
            counts.any_alt,
            counts.ad + counts.partial_alt,
            "Invariant 1 violated: any_alt({}) != ad({}) + partial_alt({})",
            counts.any_alt, counts.ad, counts.partial_alt
        );
        // Invariant 2: any_alt >= ad
        assert!(
            counts.any_alt >= counts.ad,
            "Invariant 2 violated: any_alt({}) < ad({})",
            counts.any_alt, counts.ad
        );
        // Invariant 3: DP >= RD + AD + partial_alt + n_count
        let decomposed = counts.rd + counts.ad + counts.partial_alt + counts.n_count;
        assert!(
            counts.dp >= decomposed,
            "Invariant 3 violated: DP({}) < RD({}) + AD({}) + partial_alt({}) + n_count({}) = {}",
            counts.dp, counts.rd, counts.ad, counts.partial_alt, counts.n_count, decomposed
        );
        assert_eq!(counts.any_alt, 5);
        assert_eq!(counts.ad, 3);
        assert_eq!(counts.partial_alt, 2);

        // ── Case 2: SNP/Indel (no partial concept) ──
        let snp_counts = BaseCounts {
            dp: 100, rd: 80, ad: 20, any_alt: 20,
            partial_alt: 0, n_count: 0, ..Default::default()
        };
        assert_eq!(snp_counts.any_alt, snp_counts.ad + snp_counts.partial_alt);
        assert!(snp_counts.any_alt >= snp_counts.ad);
        assert!(snp_counts.dp >= snp_counts.rd + snp_counts.ad + snp_counts.partial_alt + snp_counts.n_count);

        // ── Case 3: High N-count (duplex masking hotspot) ──
        let n_heavy = BaseCounts {
            dp: 50, rd: 10, ad: 2, any_alt: 2,
            partial_alt: 0, n_count: 30, ..Default::default()
        };
        assert_eq!(n_heavy.any_alt, n_heavy.ad + n_heavy.partial_alt);
        assert!(n_heavy.dp >= n_heavy.rd + n_heavy.ad + n_heavy.partial_alt + n_heavy.n_count);
        // n_count/DP ratio for QC
        let n_ratio = n_heavy.n_count as f64 / n_heavy.dp as f64;
        assert!(n_ratio > 0.5, "N-heavy site should have high n_count/DP ratio: {}", n_ratio);
    }

    // ── SW vs PairHMM concordance tests ──
    //
    // These tests send identical synthetic reads through both backends
    // and assert that unambiguous cases produce the same REF/ALT decision.
    // Uses check_allele_with_qual (the real dispatch entry point).

    fn build_variant_with_context(
        pos: i64, ref_allele: &str, alt_allele: &str,
        ref_context: &str, ctx_start: i64,
    ) -> Variant {
        Variant {
            chrom: "1".to_string(),
            pos,
            ref_allele: ref_allele.to_string(),
            alt_allele: alt_allele.to_string(),
            variant_type: String::new(),
            ref_context: Some(ref_context.to_string()),
            ref_context_start: ctx_start,
            repeat_span: 0,
            gene_strand: None,
            shift_region: None,
            event_ref: None,
            boundary_span: None,
            listed_neighbours: Vec::new(),
            reach_rows: Vec::new(),
            reach_unrecorded: false,
            judge_routed: false,
            whole_ref: None,
            listed_indels: Vec::new(),
        }
    }

    /// Run check_allele_with_qual through both SW and HMM backends for concordance testing.
    fn run_both_backends(
        record: &Record, variant: &Variant, min_baseq: u8,
    ) -> (ClassifyResult, ClassifyResult) {
        // We need separate aligner instances because check_allele_with_qual takes &mut
        let scoring_fn = |a: u8, b: u8| if a == b { 1i32 } else { -1i32 };

        let mut alt_a1 = Aligner::with_capacity_and_scoring(
            200, 200, bio::alignment::pairwise::Scoring::new(SW_GAP_OPEN, SW_GAP_EXTEND, &scoring_fn)
                .xclip(bio::alignment::pairwise::MIN_SCORE)
                .yclip(0),
        );
        let mut ref_a1 = Aligner::with_capacity_and_scoring(
            200, 200, bio::alignment::pairwise::Scoring::new(SW_GAP_OPEN, SW_GAP_EXTEND, &scoring_fn)
                .xclip(bio::alignment::pairwise::MIN_SCORE)
                .yclip(0),
        );

        let quals = record.qual();
        let sw_result = check_allele_with_qual(
            record, variant, &[], quals, min_baseq,
            &mut alt_a1, &mut ref_a1,
            &AlignmentBackend::SmithWaterman, &carrier::ReadRules::DNA,
        );
        let hmm_result = check_allele_with_qual(
            record, variant, &[], quals, min_baseq,
            &mut alt_a1, &mut ref_a1,
            &AlignmentBackend::pairhmm_default(), &carrier::ReadRules::DNA,
        );

        (sw_result, hmm_result)
    }

    #[test]
    fn test_concordance_snp_ref() {
        // Read matches REF haplotype at high quality — both backends should say REF
        let variant = build_variant_with_context(5, "C", "T", "GGGGGCGGGGG", 0);
        let cigar = CigarString(vec![rust_htslib::bam::record::Cigar::Match(11)]);
        let record = build_record(b"GGGGGCGGGGG", &[35_u8; 11], &cigar, 0);

        let (sw, hmm) = run_both_backends(&record, &variant, 20);
        assert_eq!((sw.is_ref, sw.is_alt), (true, false), "SW should classify as REF");
        assert_eq!((hmm.is_ref, hmm.is_alt), (true, false), "PairHMM should classify as REF");
    }

    #[test]
    fn test_concordance_snp_alt() {
        // Read matches ALT haplotype at high quality — both backends should say ALT
        let variant = build_variant_with_context(5, "C", "T", "GGGGGCGGGGG", 0);
        let cigar = CigarString(vec![rust_htslib::bam::record::Cigar::Match(11)]);
        let record = build_record(b"GGGGGTGGGGG", &[35_u8; 11], &cigar, 0);

        let (sw, hmm) = run_both_backends(&record, &variant, 20);
        assert_eq!((sw.is_ref, sw.is_alt), (false, true), "SW should classify as ALT");
        assert_eq!((hmm.is_ref, hmm.is_alt), (false, true), "PairHMM should classify as ALT");
    }

    #[test]
    fn test_concordance_insertion_alt() {
        // Read carries a 3bp insertion (A→ACCC) — both backends should agree ALT
        let variant = build_variant_with_context(4, "A", "ACCC", "GGGGAGGGGG", 0);
        let cigar = CigarString(vec![
            rust_htslib::bam::record::Cigar::Match(5),
            rust_htslib::bam::record::Cigar::Ins(3),
            rust_htslib::bam::record::Cigar::Match(5),
        ]);
        let record = build_record(b"GGGGACCCGGGGG", &[35_u8; 13], &cigar, 0);

        let (sw, hmm) = run_both_backends(&record, &variant, 20);
        assert!(sw.is_alt, "SW should classify insertion as ALT");
        assert!(hmm.is_alt, "PairHMM should classify insertion as ALT");
    }

    #[test]
    fn test_concordance_deletion_alt() {
        // Read carries a 3bp deletion (ACCC→A) — both backends should agree ALT
        let variant = build_variant_with_context(4, "ACCC", "A", "GGGGACCCGGGGG", 0);
        let cigar = CigarString(vec![
            rust_htslib::bam::record::Cigar::Match(5),
            rust_htslib::bam::record::Cigar::Del(3),
            rust_htslib::bam::record::Cigar::Match(5),
        ]);
        let record = build_record(b"GGGGAGGGGG", &[35_u8; 10], &cigar, 0);

        let (sw, hmm) = run_both_backends(&record, &variant, 20);
        assert!(sw.is_alt, "SW should classify deletion as ALT");
        assert!(hmm.is_alt, "PairHMM should classify deletion as ALT");
    }

    #[test]
    fn test_concordance_complex_delins() {
        // Complex variant: TC→GA (2bp substitution, same length) at pos 5
        // This is simpler than a DelIns — both haplotypes are the same length,
        // so both backends can classify reliably.
        // REF context: GGGGG TC GGGGG (13bp, variant at offset 5)
        // ALT read:    GGGGG GA GGGGG (matches ALT)
        let variant = build_variant_with_context(5, "TC", "GA", "GGGGGTCGGGGG", 0);
        let cigar = CigarString(vec![rust_htslib::bam::record::Cigar::Match(12)]);
        let record = build_record(b"GGGGGGAGGGGG", &[35_u8; 12], &cigar, 0);

        let (sw, hmm) = run_both_backends(&record, &variant, 20);
        // Both backends should agree on ALT for this unambiguous 2bp substitution
        assert!(sw.is_alt, "SW should classify 2bp sub as ALT, got is_ref={} is_alt={}", sw.is_ref, sw.is_alt);
        assert!(hmm.is_alt, "PairHMM should classify 2bp sub as ALT, got is_ref={} is_alt={}", hmm.is_ref, hmm.is_alt);
    }

    // ── n_count accumulation integration tests ──
    //
    // Verify that has_n_base flows through the classification dispatch
    // and would correctly drive counts.n_count += 1 in the engine.
    // These are component-level integration tests (dispatch → ClassifyResult)
    // since full engine tests require BAM file I/O infrastructure.

    #[test]
    fn test_n_count_snp_dispatch_sets_has_n_base() {
        // SNP A→T: read carries N at variant position with BQ=30.
        // check_allele_with_qual dispatches to check_snp → neither_n() → has_n_base=true.
        // The engine would then do: counts.n_count += 1.
        let seq = b"GGGGNGGGGG";
        let qual = &[35, 35, 35, 35, 30, 35, 35, 35, 35, 35]; // N at pos 4, BQ=30
        let cigar = CigarString(vec![Cigar::Match(10)]);
        let record = build_record(seq, qual, &cigar, 0);

        let variant = build_variant_with_context(4, "A", "T", "GGGGAGGGGG", 0);
        let scoring_fn = |a: u8, b: u8| if a == b { 1i32 } else { -1i32 };
        let mut alt_a = Aligner::with_capacity_and_scoring(
            200, 200, bio::alignment::pairwise::Scoring::new(SW_GAP_OPEN, SW_GAP_EXTEND, &scoring_fn)
                .xclip(bio::alignment::pairwise::MIN_SCORE).yclip(0),
        );
        let mut ref_a = Aligner::with_capacity_and_scoring(
            200, 200, bio::alignment::pairwise::Scoring::new(SW_GAP_OPEN, SW_GAP_EXTEND, &scoring_fn)
                .xclip(bio::alignment::pairwise::MIN_SCORE).yclip(0),
        );

        let result = check_allele_with_qual(
            &record, &variant, &[], record.qual(), 20,
            &mut alt_a, &mut ref_a, &AlignmentBackend::SmithWaterman, &carrier::ReadRules::DNA,
        );

        assert!(!result.is_ref, "N at SNP should not be REF");
        assert!(!result.is_alt, "N at SNP should not be ALT");
        assert!(result.has_n_base, "N at SNP should set has_n_base=true for n_count accumulation");
    }

    #[test]
    fn test_n_count_mnp_dispatch_with_partial_n() {
        // MNP AT→CG: read has N at first discriminating pos, G at second.
        // check_allele_with_qual dispatches to check_mnp → Alt(qual, had_n=true).
        // The engine would then do: ad++, any_alt++, AND counts.n_count += 1.
        let seq = b"GGNGGGGGGG";
        //          pos: 0 1 2 3 4 5 6 7 8 9
        // Variant at pos 2-3: REF=AT, ALT=CG
        // Read has N at pos 2 (masked), G at pos 3 (matches ALT)
        let qual = &[35, 35, 30, 35, 35, 35, 35, 35, 35, 35]; // N at pos 2, BQ=30
        let cigar = CigarString(vec![Cigar::Match(10)]);
        let record = build_record(seq, qual, &cigar, 0);

        let variant = build_variant(2, "AT", "CG");
        let result = check_mnp(&record, &variant, record.qual(), 20);

        // N at first position is masked, G at second matches ALT → classified as ALT
        match result {
            MnpResult::Alt(_, had_n, confirmed) => {
                assert!(had_n, "MNP Alt with N at one position should report had_n=true");
                assert!(!confirmed, "an N-masked discriminating base → not confirmed");
            }
            other => panic!("Expected MnpResult::Alt, got {:?}", other),
        }
    }

    #[test]
    fn test_n_count_mnp_dispatch_propagates_through_check_allele() {
        // Same scenario as above but through check_allele_with_qual dispatch.
        // Verifies the MnpResult → ClassifyResult → has_n_base chain.
        let seq = b"GGNGGGGGGG";
        let qual = &[35, 35, 30, 35, 35, 35, 35, 35, 35, 35];
        let cigar = CigarString(vec![Cigar::Match(10)]);
        let record = build_record(seq, qual, &cigar, 0);

        let variant = build_variant_with_context(2, "AT", "CG", "GGATGGGGGG", 0);
        let scoring_fn = |a: u8, b: u8| if a == b { 1i32 } else { -1i32 };
        let mut alt_a = Aligner::with_capacity_and_scoring(
            200, 200, bio::alignment::pairwise::Scoring::new(SW_GAP_OPEN, SW_GAP_EXTEND, &scoring_fn)
                .xclip(bio::alignment::pairwise::MIN_SCORE).yclip(0),
        );
        let mut ref_a = Aligner::with_capacity_and_scoring(
            200, 200, bio::alignment::pairwise::Scoring::new(SW_GAP_OPEN, SW_GAP_EXTEND, &scoring_fn)
                .xclip(bio::alignment::pairwise::MIN_SCORE).yclip(0),
        );

        let result = check_allele_with_qual(
            &record, &variant, &[], record.qual(), 20,
            &mut alt_a, &mut ref_a, &AlignmentBackend::SmithWaterman, &carrier::ReadRules::DNA,
        );

        assert!(result.is_alt, "MNP with N-masked + ALT-matching should be ALT");
        assert!(result.has_n_base, "MNP ALT with N at one position should propagate has_n_base=true");
        assert!(!result.mnp_confirmed, "an N-masked discriminating base → not confirmed");

        // Same read with the N replaced by the ALT base: every discriminating
        // base read → confirmed through the dispatch.
        let full = build_record(b"GGCGGGGGGG", qual, &cigar, 0);
        let result = check_allele_with_qual(
            &full, &variant, &[], full.qual(), 20,
            &mut alt_a, &mut ref_a, &AlignmentBackend::SmithWaterman, &carrier::ReadRules::DNA,
        );
        assert!(result.is_alt && result.mnp_confirmed, "fully read MNP ALT → confirmed");

        // An SNV ALT call through the same dispatch is never MNP-confirmed.
        let snv = build_variant_with_context(2, "A", "C", "GGATGGGGGG", 0);
        let result = check_allele_with_qual(
            &full, &snv, &[], full.qual(), 20,
            &mut alt_a, &mut ref_a, &AlignmentBackend::SmithWaterman, &carrier::ReadRules::DNA,
        );
        assert!(result.is_alt && !result.mnp_confirmed, "SNV ALT → never MNP-confirmed");
    }

    // ── check_complex N base propagation tests ──
    //
    // Verify that check_complex detects N in the reconstructed haplotype
    // and propagates has_n_base through all Phase 2 return paths.

    #[test]
    fn test_complex_n_in_reconstructed_haplotype_alt_match() {
        // Complex variant (equal-length, routes to Case A masked_dual_compare):
        // REF=TC, ALT=GA at pos 5. ref_len=2, alt_len=2 → same length.
        // HOWEVER: equal-length REF/ALT with len>1 routes to check_mnp, not check_complex.
        // To force check_complex, we need ref_len != alt_len.
        //
        // Strategy: REF=TCC (3bp) ALT=GAG (3bp) at pos 5.
        // WAIT: that's same-length → MNP. We need different lengths.
        //
        // Strategy: use check_complex directly (it's pub) with a same-length
        // complex variant. The engine dispatches MNPs to check_mnp, but
        // check_complex itself handles equal-length via Case A.
        // REF=TC, ALT=GA at pos 5, read has "GN" at pos 5-6.
        // Reconstruction: seq[5..7] = "GN" (2bp = ref_len = alt_len → Case A).
        // masked_dual_compare: N masked, G matches ALT[0] but not REF[0].
        // → mismatches_alt=0 (G matches ALT[0]), mismatches_ref=1 (G ≠ REF[0]='T')
        // → ALT match on 1 reliable base.
        let seq = b"GGGGGGNGGGG";
        //          pos: 0 1 2 3 4 5 6 7 8 9 10
        // Variant at pos 5: REF=TC (2bp), ALT=GA (2bp)
        // Reconstruction from pos 5-6: "GN" → Case A (both same length)
        let qual = &[35, 35, 35, 35, 35, 35, 30, 35, 35, 35, 35];
        let cigar = CigarString(vec![Cigar::Match(11)]);
        let record = build_record(seq, qual, &cigar, 0);

        // Call check_complex directly (bypassing MNP dispatch).
        // This tests the N detection and propagation in check_complex itself.
        let variant = build_variant_with_context(5, "TC", "GA", "GGGGGTCGGGGG", 0);
        let scoring_fn = |a: u8, b: u8| if a == b { 1i32 } else { -1i32 };
        let mut alt_a = Aligner::with_capacity_and_scoring(
            200, 200, bio::alignment::pairwise::Scoring::new(SW_GAP_OPEN, SW_GAP_EXTEND, &scoring_fn)
                .xclip(bio::alignment::pairwise::MIN_SCORE).yclip(0),
        );
        let mut ref_a = Aligner::with_capacity_and_scoring(
            200, 200, bio::alignment::pairwise::Scoring::new(SW_GAP_OPEN, SW_GAP_EXTEND, &scoring_fn)
                .xclip(bio::alignment::pairwise::MIN_SCORE).yclip(0),
        );

        let result = check_complex(
            &record, &variant, &[], record.qual(), 20,
            &mut alt_a, &mut ref_a, &AlignmentBackend::SmithWaterman,
        );

        // The reconstruction "GN" has N at position 1. N is masked by
        // masked_dual_compare. Only position 0 (G) is reliable:
        // G matches ALT[0]='G' → mismatches_alt=0 → ALT.
        // has_n_base should be true because N was detected in the reconstruction.
        assert!(result.is_alt,
            "Complex with N-masked + ALT-matching reliable base should be ALT, \
             got is_ref={}, is_alt={}", result.is_ref, result.is_alt);
        assert!(result.has_n_base,
            "check_complex with N in reconstructed haplotype should set has_n_base=true");
    }

    #[test]
    fn test_complex_anchor_quality_skips_a_leading_hard_clip() {
        // A REF read over a long deletion-direction complex allele (100 REF bases
        // replaced by one), ending 8 bases past the anchor: too little of the REF
        // span for the masked comparison, so the clean-coverage path calls it REF
        // from the anchor's quality. The read is hard-clipped by 5 bases at its
        // start; hard-clipped bases are not in SEQ, so that quality is the one at
        // the anchor's own query position (Q30), not 5 bases on (Q5).
        let ref_allele = format!("G{}", "ACGT".repeat(24) + "ACG");
        let context = format!("{}{}{}", "A".repeat(10), ref_allele, "T".repeat(20));
        let seq = &context.as_bytes()[..18];
        let mut qual = [30u8; 18];
        qual[15] = 5;
        let cigar = CigarString(vec![Cigar::HardClip(5), Cigar::Match(18)]);
        let record = build_record(seq, &qual, &cigar, 0);
        let variant = build_variant_with_context(10, &ref_allele, "A", &context, 0);
        let scoring_fn = |a: u8, b: u8| if a == b { 1i32 } else { -1i32 };
        let mut alt_a = Aligner::with_capacity_and_scoring(
            200, 200, bio::alignment::pairwise::Scoring::new(SW_GAP_OPEN, SW_GAP_EXTEND, &scoring_fn)
                .xclip(bio::alignment::pairwise::MIN_SCORE).yclip(0),
        );
        let mut ref_a = Aligner::with_capacity_and_scoring(
            200, 200, bio::alignment::pairwise::Scoring::new(SW_GAP_OPEN, SW_GAP_EXTEND, &scoring_fn)
                .xclip(bio::alignment::pairwise::MIN_SCORE).yclip(0),
        );
        let result = check_complex(
            &record, &variant, &[], record.qual(), 20,
            &mut alt_a, &mut ref_a, &AlignmentBackend::SmithWaterman,
        );
        assert!(
            result.is_ref && result.qual == 30,
            "expected REF at the anchor's Q30, got is_ref={} qual={}", result.is_ref, result.qual
        );
    }

    #[test]
    fn test_complex_no_n_in_reconstructed_haplotype() {
        // Complex variant with no N bases — has_n_base should be false.
        // REF=TCC, ALT=GA at pos 5.
        // Read has "GA" at the variant position (matches ALT), no N bases.
        let seq = b"GGGGGGAGGGGG";
        let qual = &[35_u8; 12];
        let cigar = CigarString(vec![Cigar::Match(12)]);
        let record = build_record(seq, qual, &cigar, 0);

        let variant = build_variant_with_context(5, "TCC", "GA", "GGGGGTCCGGGGG", 0);
        let scoring_fn = |a: u8, b: u8| if a == b { 1i32 } else { -1i32 };
        let mut alt_a = Aligner::with_capacity_and_scoring(
            200, 200, bio::alignment::pairwise::Scoring::new(SW_GAP_OPEN, SW_GAP_EXTEND, &scoring_fn)
                .xclip(bio::alignment::pairwise::MIN_SCORE).yclip(0),
        );
        let mut ref_a = Aligner::with_capacity_and_scoring(
            200, 200, bio::alignment::pairwise::Scoring::new(SW_GAP_OPEN, SW_GAP_EXTEND, &scoring_fn)
                .xclip(bio::alignment::pairwise::MIN_SCORE).yclip(0),
        );

        let result = check_complex(
            &record, &variant, &[], record.qual(), 20,
            &mut alt_a, &mut ref_a, &AlignmentBackend::SmithWaterman,
        );

        assert!(!result.has_n_base,
            "check_complex with no N in reconstructed haplotype should have has_n_base=false");
    }

    // ── INDEL wrong-length / nearby-evidence tests ──
    //
    // These tests verify the wrong-length INDEL handling added to fix
    // PAX5-class discordances (originally Phase-3 fallbacks; now the
    // wrong-length rule resolves lone ops directly as neither + partial
    // evidence, with Phase 3 kept for shifted same-length candidates). Each test
    // documents which code path in check_insertion/check_deletion it exercises.

    // Aligner construction is inlined in each test below because:
    // 1. Rust's impl Trait creates distinct opaque types per call site
    // 2. The scoring closure must outlive the Aligner that borrows it
    // Pattern: let scoring_fn = ...; let mut alt_a = Aligner::with_capacity_and_scoring(...);
    // This matches the existing check_complex tests in this file.

    #[test]
    fn test_insertion_correct_length_seq_match() {
        // Regression test: read has I(2) matching ALT="ACC" at anchor.
        // Expected path: strict fast path → exact match → ALT.
        //
        // Geometry:
        //   Ref:  ...GGGGA----GGGGG...   (A at pos 10, no insertion in ref)
        //   Read: ...GGGGACCGGGGG        (I(2) = "CC" after anchor A)
        //   CIGAR: 5M 2I 5M
        //
        // Variant: pos=14, REF=A, ALT=ACC (2bp insertion after anchor)
        // ref_context covers positions 10-19: "GGGGAGGGGG"
        let seq = b"GGGGACCGGGGG";
        let qual = &[35_u8; 12];
        let cigar = CigarString(vec![Cigar::Match(5), Cigar::Ins(2), Cigar::Match(5)]);
        let record = build_record(seq, qual, &cigar, 10);

        // Insertion after pos 14 (anchor = last base of 5M block = 10+5-1 = 14)
        let variant = build_variant_with_context(14, "A", "ACC", "GGGGAGGGGG", 10);
        let scoring_fn = |a: u8, b: u8| if a == b { 1i32 } else { -1i32 };
        let mut alt_a = Aligner::with_capacity_and_scoring(
            200, 200, bio::alignment::pairwise::Scoring::new(SW_GAP_OPEN, SW_GAP_EXTEND, &scoring_fn)
                .xclip(bio::alignment::pairwise::MIN_SCORE).yclip(0),
        );
        let mut ref_a = Aligner::with_capacity_and_scoring(
            200, 200, bio::alignment::pairwise::Scoring::new(SW_GAP_OPEN, SW_GAP_EXTEND, &scoring_fn)
                .xclip(bio::alignment::pairwise::MIN_SCORE).yclip(0),
        );

        let result = check_insertion(
            &record, &variant, &[], record.qual(), 20,
            &mut alt_a, &mut ref_a, &AlignmentBackend::SmithWaterman,
        );

        assert!(result.is_alt, "Correct-length insertion with matching sequence should be ALT");
        assert!(!result.is_ref, "Should not be REF");
        assert!(!result.has_nearby_evidence, "Exact match should not set has_nearby_evidence");
    }

    #[test]
    fn test_insertion_no_insertion_at_anchor() {
        // Regression test: read has only M blocks covering the anchor → REF.
        // Expected path: strict fast path → anchor in middle of M block →
        //   found_ref_coverage = true → REF.
        //
        // Geometry:
        //   Ref:  ...GGGGAGGGGG...
        //   Read: ...GGGGAGGGGG     (no insertion, matches ref)
        //   CIGAR: 10M
        //
        // Variant: pos=14, REF=A, ALT=ACC
        let seq = b"GGGGAGGGGG";
        let qual = &[35_u8; 10];
        let cigar = CigarString(vec![Cigar::Match(10)]);
        let record = build_record(seq, qual, &cigar, 10);

        let variant = build_variant_with_context(14, "A", "ACC", "GGGGAGGGGG", 10);
        let scoring_fn = |a: u8, b: u8| if a == b { 1i32 } else { -1i32 };
        let mut alt_a = Aligner::with_capacity_and_scoring(
            200, 200, bio::alignment::pairwise::Scoring::new(SW_GAP_OPEN, SW_GAP_EXTEND, &scoring_fn)
                .xclip(bio::alignment::pairwise::MIN_SCORE).yclip(0),
        );
        let mut ref_a = Aligner::with_capacity_and_scoring(
            200, 200, bio::alignment::pairwise::Scoring::new(SW_GAP_OPEN, SW_GAP_EXTEND, &scoring_fn)
                .xclip(bio::alignment::pairwise::MIN_SCORE).yclip(0),
        );

        let result = check_insertion(
            &record, &variant, &[], record.qual(), 20,
            &mut alt_a, &mut ref_a, &AlignmentBackend::SmithWaterman,
        );

        assert!(result.is_ref, "Read with no insertion at anchor should be REF");
        assert!(!result.is_alt, "Should not be ALT");
        assert!(!result.has_nearby_evidence, "Clean REF should not set has_nearby_evidence");
    }

    #[test]
    fn test_insertion_wrong_length_at_anchor() {
        // PAX5-class test: read has I(1) at strict anchor but expected I(2).
        // Expected path: strict wrong-length rule — no truncation (observed
        // 1bp is below the containment floor), no split ops → lone wrong-
        // length I → neither + has_nearby_evidence, because I(1) at the
        // anchor is structural evidence of a third allele.
        //
        // Geometry:
        //   Ref:  ...GGGGA---GGGGG...   (anchor A at pos 14)
        //   Read: ...GGGGACGGGGG         (I(1) = "C" instead of expected "CC")
        //   CIGAR: 5M 1I 5M
        //
        // Variant: pos=14, REF=A, ALT=ACC (expected 2bp insertion)
        let seq = b"GGGGACGGGGG";
        let qual = &[35_u8; 11];
        let cigar = CigarString(vec![Cigar::Match(5), Cigar::Ins(1), Cigar::Match(5)]);
        let record = build_record(seq, qual, &cigar, 10);

        let variant = build_variant_with_context(14, "A", "ACC", "GGGGAGGGGG", 10);
        let scoring_fn = |a: u8, b: u8| if a == b { 1i32 } else { -1i32 };
        let mut alt_a = Aligner::with_capacity_and_scoring(
            200, 200, bio::alignment::pairwise::Scoring::new(SW_GAP_OPEN, SW_GAP_EXTEND, &scoring_fn)
                .xclip(bio::alignment::pairwise::MIN_SCORE).yclip(0),
        );
        let mut ref_a = Aligner::with_capacity_and_scoring(
            200, 200, bio::alignment::pairwise::Scoring::new(SW_GAP_OPEN, SW_GAP_EXTEND, &scoring_fn)
                .xclip(bio::alignment::pairwise::MIN_SCORE).yclip(0),
        );

        let result = check_insertion(
            &record, &variant, &[], record.qual(), 20,
            &mut alt_a, &mut ref_a, &AlignmentBackend::SmithWaterman,
        );

        // Phase 3 may classify as REF (wrong allele) or ALT (if SW finds
        // partial support). Either way, has_nearby_evidence must be true
        // because there IS an insertion at the anchor position.
        assert!(
            result.has_nearby_evidence || result.is_alt,
            "Wrong-length I(1) at anchor for expected I(2) must either be ALT \
             or have has_nearby_evidence=true (for partial_alt counting). \
             Got is_ref={}, is_alt={}, has_nearby_evidence={}",
            result.is_ref, result.is_alt, result.has_nearby_evidence
        );
    }

    #[test]
    fn test_insertion_same_length_wrong_sequence() {
        // Read has I(2) at anchor but with wrong bases ("TT" vs expected "CC")
        // on confident (≥min_baseq) bases: a same-length THIRD allele.
        //
        // Geometry:
        //   Ref:  ...GGGGA---GGGGG...
        //   Read: ...GGGGATTGGGGG       (I(2) = "TT" instead of "CC")
        //   CIGAR: 5M 2I 5M
        //
        // Expected path: strict fast path → length matches → confident seq
        // mismatch → neither + has_nearby_evidence. Not REF (rd must not
        // absorb a read that provably carries an insertion), not ALT (the
        // bases are provably not the queried insert), and not Phase 3 —
        // alignment scoring would promote the wrong-sequence insert to ALT
        // because it still beats the gapped REF alignment.
        let seq = b"GGGGATTGGGGG";
        let qual = &[35_u8; 12];
        let cigar = CigarString(vec![Cigar::Match(5), Cigar::Ins(2), Cigar::Match(5)]);
        let record = build_record(seq, qual, &cigar, 10);

        let variant = build_variant_with_context(14, "A", "ACC", "GGGGAGGGGG", 10);
        let scoring_fn = |a: u8, b: u8| if a == b { 1i32 } else { -1i32 };
        let mut alt_a = Aligner::with_capacity_and_scoring(
            200, 200, bio::alignment::pairwise::Scoring::new(SW_GAP_OPEN, SW_GAP_EXTEND, &scoring_fn)
                .xclip(bio::alignment::pairwise::MIN_SCORE).yclip(0),
        );
        let mut ref_a = Aligner::with_capacity_and_scoring(
            200, 200, bio::alignment::pairwise::Scoring::new(SW_GAP_OPEN, SW_GAP_EXTEND, &scoring_fn)
                .xclip(bio::alignment::pairwise::MIN_SCORE).yclip(0),
        );

        let result = check_insertion(
            &record, &variant, &[], record.qual(), 20,
            &mut alt_a, &mut ref_a, &AlignmentBackend::SmithWaterman,
        );

        // A confident wrong-sequence insertion is a distinct allele:
        // neither REF nor ALT, with partial evidence for any_alt/partial_alt.
        assert!(!result.is_alt,
            "Same-length insertion with wrong sequence must not be ALT");
        assert!(!result.is_ref,
            "Same-length insertion with wrong sequence must not be absorbed into REF");
        assert!(result.has_nearby_evidence,
            "Same-length wrong-sequence insertion must carry partial evidence");
    }

    #[test]
    fn test_insertion_wrong_length_in_window() {
        // Read has I(1) at a windowed position (2bp from anchor) for expected I(2),
        // outside the discrimination window in unique context: a separate event,
        // so the read's bases across the window are REF (operator, 2026-10-01).
        //
        // Geometry:
        //   Ref:    ...GGGGGAGGGGG...   (anchor A at pos 15)
        //   Read:   ...GGGCGGAGGGGG     (I(1)="C" at ref pos 13, 2bp before anchor)
        //   CIGAR: 3M 1I 2M ...
        //   Anchor at pos 15 is in the second M block (pos 13..15), so
        //   found_ref_coverage = true. Insertion at pos 13 is in window
        //   [15-5, 15+5] = [10, 20]. Step 1.3's else clause sets
        //   has_nearby_length_match = true.
        //
        let seq = b"GGGCGGAGGGGG";
        let qual = &[35_u8; 12];
        // 3M at pos 10 → covers 10,11,12
        // 1I (1bp insertion at ref pos 13)
        // 8M at pos 13 → covers 13..21 (includes anchor at 15)
        let cigar = CigarString(vec![Cigar::Match(3), Cigar::Ins(1), Cigar::Match(8)]);
        let record = build_record(seq, qual, &cigar, 10);

        // Variant: 2bp insertion expected after pos 15
        let variant = build_variant_with_context(15, "A", "ACC", "GGGGGAGGGGG", 10);
        let scoring_fn = |a: u8, b: u8| if a == b { 1i32 } else { -1i32 };
        let mut alt_a = Aligner::with_capacity_and_scoring(
            200, 200, bio::alignment::pairwise::Scoring::new(SW_GAP_OPEN, SW_GAP_EXTEND, &scoring_fn)
                .xclip(bio::alignment::pairwise::MIN_SCORE).yclip(0),
        );
        let mut ref_a = Aligner::with_capacity_and_scoring(
            200, 200, bio::alignment::pairwise::Scoring::new(SW_GAP_OPEN, SW_GAP_EXTEND, &scoring_fn)
                .xclip(bio::alignment::pairwise::MIN_SCORE).yclip(0),
        );

        let result = check_insertion(
            &record, &variant, &[], record.qual(), 20,
            &mut alt_a, &mut ref_a, &AlignmentBackend::SmithWaterman,
        );

        assert!(
            result.is_ref && !result.has_nearby_evidence,
            "An I(1) outside the window is a separate event: REF, no partial evidence. \
             Got is_ref={}, is_alt={}, has_nearby_evidence={}",
            result.is_ref, result.is_alt, result.has_nearby_evidence
        );
    }

    #[test]
    fn test_insertion_no_ref_coverage_spans_anchor() {
        // Read has no insertion and is soft-clipped at the anchor position,
        // so found_ref_coverage is never set. The !found_ref_coverage path
        // (Step 1.4) should invoke Phase 3 because the read spans the anchor.
        //
        // Geometry:
        //   Read starts at pos 10, CIGAR: 4M 3S
        //   Covers ref positions 10-13 (4M), then 3bp soft-clipped
        //   Anchor at pos 14 — read's ref end is 14, so ref_end (14) > anchor_pos (14)?
        //   No: 14 > 14 is false. Let's adjust.
        //   Use: 5M 3S at pos 10 → covers 10-14, ref_end=15
        //   Anchor at 14 → anchor is the last M base → BUT that means anchor_pos == block_end - 1
        //   which IS the strict path. Since no I follows (next op is S), it sets
        //   found_ref_coverage = true. Not what we want.
        //
        //   Better: Use a CIGAR that doesn't cover the anchor in M blocks.
        //   3M 2I 3S at pos 12 → M covers 12,13,14 → actually this covers anchor.
        //
        //   Simplest: read starts at pos 10, CIGAR: 3M 1D 1M 3S
        //   M covers 10-12 (3bp), D skips 13, M covers 14, then S.
        //   At the M(1) block starting at ref_pos=14: anchor_pos=14 is within [14,15).
        //   anchor_pos == block_end - 1 (14 == 14). Check next op → S(3).
        //   S is not I, so falls to line 1175: found_ref_coverage = true. Still triggers.
        //
        //   The !found_ref_coverage path fires when the read has NO M block covering
        //   the anchor. This happens with unusual CIGAR geometry like:
        //   M blocks end before the anchor, but ref_pos reaches past anchor via D ops.
        //
        //   Use: 3M 1I 2D at pos 10 → M covers 10-12, I (point), D skips 13-14.
        //   The M block ends at ref_pos=13 (block_end=13), anchor at 14 → not covered.
        //   After I: ref_pos still 13. After D(2): ref_pos=15.
        //   found_ref_coverage stays false. ref_end = 10 + 3(M) + 2(D) = 15.
        //   15 > 14 → spans anchor → Phase 3.
        //   BUT: this read doesn't have another M after the D, so it's truncated.
        //   We need more sequence. Add more M at the end:
        //   3M 1I 2D 3M at pos 10 → M covers 10-12, D skips 13-14, M covers 15-17.
        //   Anchor at 14: not in any M block → found_ref_coverage stays false.
        //   ref_end = 10 + 3 + 2 + 3 = 18. Spans anchor. Phase 3 invoked.
        let seq = b"GGGCGGG"; // 3M + 1I + 3M = 7 read bases
        let qual = &[35_u8; 7];
        let cigar = CigarString(vec![
            Cigar::Match(3), Cigar::Ins(1), Cigar::Del(2), Cigar::Match(3)
        ]);
        let record = build_record(seq, qual, &cigar, 10);

        // Anchor at 14: not covered by any M block
        let variant = build_variant_with_context(14, "A", "ACC", "GGGGGAGGGGG", 10);
        let scoring_fn = |a: u8, b: u8| if a == b { 1i32 } else { -1i32 };
        let mut alt_a = Aligner::with_capacity_and_scoring(
            200, 200, bio::alignment::pairwise::Scoring::new(SW_GAP_OPEN, SW_GAP_EXTEND, &scoring_fn)
                .xclip(bio::alignment::pairwise::MIN_SCORE).yclip(0),
        );
        let mut ref_a = Aligner::with_capacity_and_scoring(
            200, 200, bio::alignment::pairwise::Scoring::new(SW_GAP_OPEN, SW_GAP_EXTEND, &scoring_fn)
                .xclip(bio::alignment::pairwise::MIN_SCORE).yclip(0),
        );

        let result = check_insertion(
            &record, &variant, &[], record.qual(), 20,
            &mut alt_a, &mut ref_a, &AlignmentBackend::SmithWaterman,
        );

        // Phase 3 is invoked (no CIGAR evidence, read spans anchor).
        // Should NOT be silently classified as neither without Phase 3.
        // Result depends on Phase 3, but should not be a silent drop.
        assert!(
            result.is_ref || result.is_alt || result.has_nearby_evidence,
            "Read spanning anchor without M coverage should invoke Phase 3, \
             not silently return neither. Got is_ref={}, is_alt={}, has_nearby_evidence={}",
            result.is_ref, result.is_alt, result.has_nearby_evidence
        );
    }

    #[test]
    fn test_deletion_wrong_length_windowed_small() {
        // Read has D(6) at a windowed position (NOT the strict anchor+1 position)
        // when expected D(10). Both are ≥5bp so Step 2.1 should flag
        // has_nearby_length_match.
        //
        // Geometry:
        //   Anchor at pos 15 (A), expected D(10) starts at pos 16 (strict).
        //   Read CIGAR: 7M 6D 7M at pos 10.
        //   7M covers pos 10-16 (includes anchor at 15). block_end=17.
        //   D(6) at ref pos 17 (del_ref_pos = block_end = 17).
        //   Strict position: anchor_pos + 1 = 16 ≠ 17 → NOT skipped.
        //   Window: [15-5, 15+5] = [10, 20]. 17 is in [10, 20] → windowed.
        //   del_len=6 ≠ expected_del_len=10, expected < 50 → Step 2.1.
        //   6 ≥ 5 → has_nearby_length_match = true.
        //
        // Post-walk: has_nearby_length_match && found_ref_coverage → Phase 3.
        let seq = b"GGGGGAGXXXXXXX"; // 7M + 7M = 14 read bases
        let qual = &[35_u8; 14];
        let cigar = CigarString(vec![Cigar::Match(7), Cigar::Del(6), Cigar::Match(7)]);
        let record = build_record(seq, qual, &cigar, 10);

        // Variant: 10bp deletion after anchor at pos 15
        // REF = "AXXXXXXXXXX" (anchor + 10 deleted), ALT = "A"
        // expected_del_len = 10. Strict position = anchor_pos + 1 = 16.
        let variant = build_variant_with_context(
            15, "AXXXXXXXXXX", "A",
            "GGGGGAXXXXXXXXXXGGGGG", 10,
        );
        let scoring_fn = |a: u8, b: u8| if a == b { 1i32 } else { -1i32 };
        let mut alt_a = Aligner::with_capacity_and_scoring(
            200, 200, bio::alignment::pairwise::Scoring::new(SW_GAP_OPEN, SW_GAP_EXTEND, &scoring_fn)
                .xclip(bio::alignment::pairwise::MIN_SCORE).yclip(0),
        );
        let mut ref_a = Aligner::with_capacity_and_scoring(
            200, 200, bio::alignment::pairwise::Scoring::new(SW_GAP_OPEN, SW_GAP_EXTEND, &scoring_fn)
                .xclip(bio::alignment::pairwise::MIN_SCORE).yclip(0),
        );

        let result = check_deletion(
            &record, &variant, &[], record.qual(), 20,
            &mut alt_a, &mut ref_a, &AlignmentBackend::SmithWaterman,
        );

        // D(6) at pos 17 is in window, 6 ≥ 5bp → has_nearby_length_match → Phase 3.
        // Phase 3 may return REF or ALT. If REF, has_nearby_evidence must be set.
        assert!(
            result.has_nearby_evidence || result.is_alt,
            "Wrong-length D(6) in window for expected D(10) (both ≥5bp) must \
             either be ALT or have has_nearby_evidence=true. \
             Got is_ref={}, is_alt={}, has_nearby_evidence={}",
            result.is_ref, result.is_alt, result.has_nearby_evidence
        );
    }

    use crate::shared::bam_utils::oracle::{admitted, allele_reads, cluster, reference, Lcg};

    #[test]
    fn each_read_window_walk_admits_in_its_run_what_it_admits_in_the_whole_cache() {
        // The row loop, the tolerance scan, the judge's site, the RNA clip edges, the
        // per-transcript counts and ASJD each admit a read whose span meets the row's read
        // window: the row loop, the per-transcript counts and ASJD by `outside` on the read's
        // start and end, the others by `lies_outside` (the predicates they call). On random
        // clusters of clipped reads in both orders and random rows of every length and repeat
        // span: what they admit from the run is what they admit from the whole cache, index
        // for index, and nothing outside it.
        let mut rng = Lcg::new(0x5eed_0401);
        let mut admitted_total = 0;
        for trial in 0..300 {
            let n = rng.below(150) as usize;
            let cache = ReadCache::new(cluster(&mut rng, n, 4_000, trial % 2 == 1));
            for _ in 0..10 {
                let ref_len = if rng.chance(1, 3) { 1 + rng.below(300) as usize } else { 1 };
                let mut v = build_variant(rng.below(4_200) as i64, &"A".repeat(ref_len), "A");
                v.repeat_span = rng.below(40) as usize;
                let w = window::read_window(&v);
                let by_ends = |record: &Record| !outside(record.pos(), ref_end(record), w);
                let by_record = |record: &Record| !lies_outside(record, w);
                for overlaps in [&by_ends as &dyn Fn(&Record) -> bool, &by_record] {
                    let (in_run, whole, out) = admitted(&cache, w, overlaps);
                    assert_eq!((in_run, out.len()), (whole.clone(), 0), "window {w:?}");
                    admitted_total += whole.len();
                }
            }
        }
        assert!(admitted_total > 1_000, "{admitted_total}");
    }

    #[test]
    fn a_rows_counts_from_its_run_are_its_counts_from_the_whole_cache() {
        // SNVs, MNPs, insertions, deletions and delins with reads of both alleles written as
        // an aligner writes them, mates, errors, MAPQ 0 and reads of random shape, in file
        // order and shuffled; with and without BAQ and mFSD: every count and observation from
        // the row's run is the one from the whole cache.
        let mut rng = Lcg::new(0x5eed_0402);
        let mut alt_rows = 0;
        for trial in 0..300 {
            let ctx = reference(&mut rng, 600);
            let r_len = 1 + rng.below(6) as usize;
            let r = ctx[300..300 + r_len].to_vec();
            let a: Vec<u8> = match rng.below(4) {
                0 => r.iter().map(|&b| if b == b'A' { b'C' } else { b'A' }).collect(),
                1 => [&r[..1], &(0..1 + rng.below(8)).map(|_| b"ACGT"[rng.below(4) as usize]).collect::<Vec<u8>>()[..]].concat(),
                2 if r_len > 1 => r[..1].to_vec(),
                _ => (0..1 + rng.below(5)).map(|_| b"ACGT"[rng.below(4) as usize]).collect(),
            };
            let a = if a == r { [&r[..], b"T"].concat() } else { a };
            let mut v = build_variant(300, std::str::from_utf8(&r).unwrap(), std::str::from_utf8(&a).unwrap());
            v.event_ref = Some((0, String::from_utf8(ctx.clone()).unwrap()));
            v.repeat_span = rng.below(10) as usize;
            let n = 30 + rng.below(170) as usize;
            let mut reads = allele_reads(&mut rng, &ctx, 300, &r, &a, n);
            if trial % 2 == 1 {
                for i in (1..reads.len()).rev() {
                    reads.swap(i, rng.below(i as u64 + 1) as usize);
                }
            }
            let cache = ReadCache::new(reads.clone());
            let (apply_baq, mfsd) = (rng.chance(1, 2), rng.chance(1, 2));
            // (observations come out in the order of a per-call hash map: compared sorted)
            let count = |cache: &dyn Fn() -> Result<(BaseCounts, Vec<Observation>)>| {
                let (counts, mut obs) = cache().expect("counts");
                assert_counts_hold(&counts);
                obs.sort_by_key(|o| (o.molecule_hash, o.allele, o.best_qual, o.min_mapq));
                (format!("{counts:?}"), format!("{obs:?}"), counts.ad)
            };
            let whole = count(&|| {
                count_variant_from_cache(
                    &reads, &v, &[], 1, 20, false, false, 10, &AlignmentBackend::SmithWaterman, apply_baq, None,
                    "dna", false, rna::Strandedness::Unstranded, mfsd, &None, &None, false, true, 0, &carrier::ReadRules::DNA,
                )
            });
            let from_run = count(&|| {
                count_variant_from_cache(
                    &cache, &v, &[], 1, 20, false, false, 10, &AlignmentBackend::SmithWaterman, apply_baq, None,
                    "dna", false, rna::Strandedness::Unstranded, mfsd, &None, &None, false, true, 0, &carrier::ReadRules::DNA,
                )
            });
            assert_eq!(from_run, whole, "{v:?}");
            alt_rows += usize::from(whole.2 > 0);
        }
        assert!(alt_rows > 100, "{alt_rows} rows with ALT reads");
    }

    #[test]
    fn a_record_the_cache_cannot_decode_stops_a_rows_counts_where_the_whole_walk_stops() {
        // The rows above with some CIGARs holding an op code past 8: over the cache a row's
        // counts and observations are the same where the whole walk gives them, and stop with
        // the same message where it stops.
        use crate::shared::bam_utils::oracle::{agree, both_walks, unknown_op};
        let mut rng = Lcg::new(0x5eed_0403);
        let (mut stopped, mut finished) = (0, 0);
        for trial in 0..300 {
            let ctx = reference(&mut rng, 600);
            let r = ctx[300..301 + rng.below(5) as usize].to_vec();
            let mut a: Vec<u8> = vec![r[0]];
            a.extend((0..rng.below(6)).map(|_| b"ACGT"[rng.below(4) as usize]));
            if a == r {
                a.push(b'T');
            }
            let mut v = build_variant(300, std::str::from_utf8(&r).unwrap(), std::str::from_utf8(&a).unwrap());
            v.event_ref = Some((0, String::from_utf8(ctx.clone()).unwrap()));
            let n = 30 + rng.below(170) as usize;
            let mut reads = allele_reads(&mut rng, &ctx, 300, &r, &a, n);
            for rec in reads.iter_mut() {
                if rng.chance(1, 80) {
                    unknown_op(&mut rng, rec);
                }
            }
            if trial % 2 == 1 {
                for i in (1..reads.len()).rev() {
                    reads.swap(i, rng.below(i as u64 + 1) as usize);
                }
            }
            let cache = ReadCache::new(reads.clone());
            let walks = both_walks(&reads, &cache, |reads, _| {
                let (counts, mut obs) = count_variant_from_cache(
                    reads, &v, &[], 1, 20, false, false, 10, &AlignmentBackend::SmithWaterman, false, None,
                    "dna", false, rna::Strandedness::Unstranded, true, &None, &None, false, true, 0, &carrier::ReadRules::DNA,
                )
                .expect("counts");
                assert_counts_hold(&counts);
                obs.sort_by_key(|o| (o.molecule_hash, o.allele, o.best_qual, o.min_mapq));
                (format!("{counts:?}"), format!("{obs:?}"))
            });
            if agree(walks) {
                stopped += 1;
            } else {
                finished += 1;
            }
        }
        assert!(stopped > 50 && finished > 50, "{stopped} stopped, {finished} finished");
    }

    use crate::shared::bam_utils::oracle::tiled_reads;

    /// A row of every kind at `at` on `ctx` (an SNV, an MNP, an insertion, a deletion or a
    /// delins), with `event_ref` the whole of `ctx`.
    fn random_row_at(rng: &mut Lcg, ctx: &[u8], at: usize) -> (Variant, Vec<u8>, Vec<u8>) {
        let r_len = 1 + rng.below(6) as usize;
        let r = ctx[at..at + r_len].to_vec();
        let a: Vec<u8> = match rng.below(4) {
            0 => r.iter().map(|&b| if b == b'A' { b'C' } else { b'A' }).collect(),
            1 => [&r[..1], &(0..1 + rng.below(8)).map(|_| b"ACGT"[rng.below(4) as usize]).collect::<Vec<u8>>()[..]].concat(),
            2 if r_len > 1 => r[..1].to_vec(),
            _ => (0..1 + rng.below(5)).map(|_| b"ACGT"[rng.below(4) as usize]).collect(),
        };
        let a = if a == r { [&r[..], b"T"].concat() } else { a };
        let mut v = build_variant(at as i64, std::str::from_utf8(&r).unwrap(), std::str::from_utf8(&a).unwrap());
        v.event_ref = Some((0, String::from_utf8(ctx.to_vec()).unwrap()));
        v.repeat_span = rng.below(10) as usize;
        (v, r, a)
    }

    /// Reads of one length tiled across `ctx` in order (see `tiled_reads`), for the change of
    /// `r` to `a` at `at`: a run of such a cache holds about only the reads meeting its
    /// interval, so an interval one base too narrow loses reads a rule reads.
    fn tight(rng: &mut Lcg, ctx: &[u8], at: usize, r: &[u8], a: &[u8]) -> Vec<Record> {
        let (len, step) = (30 + rng.below(90) as usize, 1 + rng.below(3) as usize);
        tiled_reads(rng, ctx, at, r, a, len, step)
    }

    /// The four relations every counting test checks (AGENTS.md): depth holds REF and ALT, for
    /// reads and for fragments, and REF and ALT are each the sum of their two strands.
    fn assert_counts_hold(c: &BaseCounts) {
        assert!(c.dp >= c.rd + c.ad, "DP {} below RD {} + AD {}", c.dp, c.rd, c.ad);
        assert!(c.dpf >= c.rdf + c.adf, "DPF {} below RDF {} + ADF {}", c.dpf, c.rdf, c.adf);
        assert_eq!(c.rd, c.rd_fwd + c.rd_rev, "RD against its two strands");
        assert_eq!(c.ad, c.ad_fwd + c.ad_rev, "AD against its two strands");
    }

    /// The depth relations for per-transcript counts (`"tx:AD,RD,DP|..."` for reads and
    /// `"tx:ADF,RDF,DPF|..."` for fragments; they carry no strands).
    fn assert_transcript_counts_hold((reads, fragments): &(String, String)) {
        for entries in [reads, fragments] {
            for entry in entries.split('|').filter(|e| !e.is_empty()) {
                let n: Vec<u32> =
                    entry.rsplit_once(':').expect("transcript:counts").1.split(',').map(|x| x.parse().expect("a count")).collect();
                assert!(n.len() == 3 && n[2] >= n[0] + n[1], "{entry}: depth below REF + ALT");
            }
        }
    }

    /// A row's counts and observations (sorted: they come out in a per-call hash map's order).
    fn counted_row<R: Reads + ?Sized>(reads: &R, v: &Variant, apply_baq: bool, mfsd: bool, rules: &carrier::ReadRules) -> (String, String) {
        let (counts, mut obs) = count_variant_from_cache(
            reads, v, &[], 1, 20, false, false, 10, &AlignmentBackend::SmithWaterman, apply_baq, None,
            "dna", false, rna::Strandedness::Unstranded, mfsd, &None, &None, false, true, 0, rules,
        )
        .expect("counts");
        assert_counts_hold(&counts);
        obs.sort_by_key(|o| (o.molecule_hash, o.allele, o.best_qual, o.min_mapq));
        (format!("{counts:?}"), format!("{obs:?}"))
    }

    #[test]
    fn a_rows_counts_from_a_tight_run_are_its_counts_from_the_whole_cache() {
        // Rows of every kind over reads of one length tiled in order across the reference
        // (reads ending one base into the read window and starting one base before its end, a
        // MAPQ 0 read among them now and then): every count and observation from the row's run,
        // which is shorter than the cache, is the one from the whole cache.
        let mut rng = Lcg::new(0x5eed_0404);
        for _ in 0..150 {
            let ctx = reference(&mut rng, 800);
            let (v, r, a) = random_row_at(&mut rng, &ctx, 400);
            let reads = tight(&mut rng, &ctx, 400, &r, &a);
            let cache = ReadCache::new(reads.clone());
            let w = window::read_window(&v);
            assert!(cache.meeting(w.0, w.1).len() < reads.len(), "a run shorter than the cache");
            let (apply_baq, mfsd) = (rng.chance(1, 2), rng.chance(1, 2));
            let rules = carrier::ReadRules::DNA;
            assert_eq!(counted_row(&cache, &v, apply_baq, mfsd, &rules), counted_row(&reads, &v, apply_baq, mfsd, &rules), "{v:?}");
        }
    }

    #[test]
    fn the_tolerance_scan_reads_from_its_run_what_it_reads_from_the_whole_cache() {
        // Random clusters of both alleles' reads (file order and shuffled) and tight tiled
        // ones, BAQ on and off: the reads handed on, in order, with their qualities, are the
        // same from the row's run as from the whole cache.
        let mut rng = Lcg::new(0x5eed_0405);
        let mut handed = 0;
        for trial in 0..300 {
            let ctx = reference(&mut rng, 800);
            let (v, r, a) = random_row_at(&mut rng, &ctx, 400);
            let mut reads = if trial % 2 == 0 {
                tight(&mut rng, &ctx, 400, &r, &a)
            } else {
                let n = 30 + rng.below(170) as usize;
                allele_reads(&mut rng, &ctx, 400, &r, &a, n)
            };
            if trial % 4 == 3 {
                for i in (1..reads.len()).rev() {
                    reads.swap(i, rng.below(i as u64 + 1) as usize);
                }
            }
            let cache = ReadCache::new(reads.clone());
            let use_baq = rng.chance(1, 2);
            let spare = if use_baq { baq_own_span(&v, false) } else { None };
            let counted = |r: &Record| r.mapq() > 0;
            let walk = |reads: &dyn Reads| {
                let mut seen = Vec::new();
                tolerance_reads(reads, &v, use_baq, spare, &counted, &mut |r: &Record, q: &[u8]| {
                    seen.push((r.pos(), r.qname().to_vec(), r.cigar().to_string(), q.to_vec()));
                });
                seen
            };
            let whole = walk(&reads);
            assert_eq!(walk(&cache), whole, "{v:?}");
            handed += whole.len();
        }
        assert!(handed > 5_000, "{handed}");
    }

    /// `text` (a value's debug form) with the entries of each flat map in it sorted: a hash map
    /// prints its entries in an order of its own (the site's `tally`), so two equal maps print
    /// alike only with their entries sorted.
    fn maps_sorted(text: &str) -> String {
        let mut out = String::new();
        let mut rest = text;
        while let Some(i) = rest.find(": {") {
            out.push_str(&rest[..i + 3]);
            rest = &rest[i + 3..];
            let Some(end) = rest.find('}') else { break };
            let body = &rest[..end];
            if body.contains('{') {
                continue;
            }
            let (mut entries, mut depth, mut from) = (Vec::new(), 0i32, 0usize);
            for (k, c) in body.char_indices() {
                match c {
                    '(' | '[' => depth += 1,
                    ')' | ']' => depth -= 1,
                    ',' if depth == 0 => {
                        entries.push(body[from..k].trim());
                        from = k + 1;
                    }
                    _ => {}
                }
            }
            entries.push(body[from..].trim());
            entries.sort_unstable();
            out.push_str(&entries.join(", "));
            rest = &rest[end..];
        }
        out.push_str(rest);
        out
    }

    /// A FASTA of `seq` as contig `1`, with its index, in the temporary folder.
    fn temp_fasta(tag: &str, seq: &[u8]) -> std::path::PathBuf {
        let path = std::env::temp_dir().join(format!("gbcms-oracle-{tag}-{}.fa", std::process::id()));
        std::fs::write(&path, [&b">1\n"[..], seq, b"\n"].concat()).unwrap();
        std::fs::write(path.with_extension("fa.fai"), format!("1\t{}\t3\t{}\t{}\n", seq.len(), seq.len(), seq.len() + 1)).unwrap();
        path
    }

    #[test]
    fn a_judged_rows_site_views_and_counts_from_its_run_are_those_from_the_whole_cache() {
        // Under the sequence judge, rows of every kind over random and tight tiled reads: the
        // site built from the run (its haplotypes, kept views and the calls that take them)
        // is the site built from the whole cache, and so are every count and observation.
        let mut rng = Lcg::new(0x5eed_0406);
        let mut sites = 0;
        for trial in 0..40 {
            let ctx = reference(&mut rng, 900);
            let (v, r, a) = random_row_at(&mut rng, &ctx, 450);
            let path = temp_fasta(&format!("judge{trial}"), &ctx);
            let fasta = crate::normalize::fasta::CachedFasta::open(path.to_str().unwrap()).expect("the FASTA");
            let reads = if trial % 2 == 0 {
                let (len, step) = (40 + rng.below(80) as usize, 2 + rng.below(3) as usize);
                tiled_reads(&mut rng, &ctx, 450, &r, &a, len, step)
            } else {
                let n = 30 + rng.below(90) as usize;
                allele_reads(&mut rng, &ctx, 450, &r, &a, n)
            };
            let cache = ReadCache::new(reads.clone());
            let apply_baq = rng.chance(1, 2);
            let judged = |reads: &dyn Reads| {
                let counted = |r: &Record| !(r.is_secondary() || r.is_supplementary()) && r.mapq() >= 1;
                let haps = row_haplotypes(reads, &v, Some(&fasta), apply_baq, &None, 20, counted);
                let rules = carrier::ReadRules { judge: judge::ReadJudge::Haplotype, haplotypes: Some(&haps), ..carrier::ReadRules::DNA };
                let site = haps.get(&v, &rules).map(|s| maps_sorted(&format!("{s:?}")));
                (site, counted_row(reads, &v, apply_baq, false, &rules))
            };
            let whole = judged(&reads);
            assert_eq!(judged(&cache), whole, "{v:?}");
            sites += usize::from(whole.0.is_some());
            std::fs::remove_file(&path).ok();
            std::fs::remove_file(path.with_extension("fa.fai")).ok();
        }
        assert!(sites > 30, "{sites} sites");
    }

    #[test]
    fn an_exon_start_cutting_the_left_flank_leaves_the_judges_window_to_reads_starting_at_it() {
        // RNA: the delins AGT>TA lies one base inside an exon that starts at 300, so the rules'
        // window (the change and two flank bases each side) reads from the right: its first flank
        // base is cut by the exon start, as a spliced read's is. Unspliced reads starting at the
        // exon start and holding the rest of the window count under the sequence judge; the base
        // before the start is the intron's. Without the exon edge the same reads are depth only.
        let mut rng = Lcg::new(0x5eed_0301);
        let mut ctx = reference(&mut rng, 600);
        ctx[298..310].copy_from_slice(b"AGCAGTCGATCA");
        let mut v = build_variant(301, "AGT", "TA");
        v.event_ref = Some((0, String::from_utf8(ctx.clone()).unwrap()));
        let alt: Vec<u8> = [&ctx[..301], b"TA", &ctx[304..]].concat();
        let mk = |name: String, seq: &[u8], cigar: Vec<Cigar>| {
            let mut rec = Record::new();
            rec.set(name.as_bytes(), Some(&CigarString(cigar)), seq, &vec![37; seq.len()]);
            rec.set_pos(300);
            rec.set_tid(0);
            rec.set_mapq(60);
            rec
        };
        let mut reads = Vec::new();
        for k in 0..3 {
            reads.push(mk(format!("ref{k}"), &ctx[300..360], vec![Cigar::Match(60)]));
        }
        for k in 0..4 {
            reads.push(mk(format!("alt{k}"), &alt[300..359], vec![Cigar::Match(3), Cigar::Del(1), Cigar::Match(56)]));
        }
        let path = temp_fasta("exonstart", &ctx);
        let fasta = crate::normalize::fasta::CachedFasta::open(path.to_str().unwrap()).expect("the FASTA");
        let count = |edges: Option<&carrier::ClipEdges>| {
            let cache = ReadCache::new(reads.clone());
            let haps = row_haplotypes(&cache, &v, Some(&fasta), false, &None, 20, |r: &Record| r.mapq() >= 1);
            let rules = carrier::ReadRules { judge: judge::ReadJudge::Haplotype, haplotypes: Some(&haps), clip_edges: edges, ..carrier::ReadRules::DNA };
            let (counts, _) = count_variant_from_cache(
                &cache, &v, &[], 1, 20, false, false, 10, &AlignmentBackend::SmithWaterman, false, None,
                "rna", false, rna::Strandedness::Unstranded, false, &None, &None, false, false, 0, &rules,
            )
            .expect("counts");
            assert_counts_hold(&counts);
            counts
        };
        let cut = carrier::ClipEdges::new(|| (vec![300], vec![]));
        let with_edge = count(Some(&cut));
        assert_eq!((with_edge.ad, with_edge.rd), (4, 3), "the reads starting at the exon start hold the window");
        let uncut = count(None);
        assert_eq!((uncut.ad, uncut.rd), (0, 0), "with no exon edge the window's first flank base lies before them");
        std::fs::remove_file(&path).ok();
        std::fs::remove_file(path.with_extension("fa.fai")).ok();
    }

    /// Reads of a transcript's spliced bases (`exons`, 0-based `[start, end)` on `ctx`, in
    /// order), each written back on the genome with an N at each junction it crosses: `alt` at
    /// genome position `at` on about half, and on some of those the first exon ending 5 bases
    /// early (another junction); one every `step` bases of the transcript, of `len` bases, in
    /// order of their start, or `n` at random starts where `step` is 0; a few intron reads.
    fn spliced_reads(rng: &mut Lcg, ctx: &[u8], exons: &[(usize, usize)], (at, alt): (usize, u8), len: usize, step: usize, n: usize) -> Vec<Record> {
        let mut out = Vec::new();
        let starts: Vec<usize> = if step > 0 { (0..2_000).step_by(step).collect() } else { (0..n).map(|_| rng.below(2_000) as usize).collect() };
        for (i, m0) in starts.into_iter().enumerate() {
            let carries = rng.chance(1, 2);
            let mut ex = exons.to_vec();
            if carries && rng.chance(1, 3) {
                ex[0].1 -= 5;
            }
            // the transcript's bases, each with its genome position
            let bases: Vec<(usize, u8)> =
                ex.iter().flat_map(|&(s, e)| (s..e).map(|g| (g, if carries && g == at { alt } else { ctx[g] }))).collect();
            if m0 + len > bases.len() {
                continue;
            }
            let piece = &bases[m0..m0 + len];
            let mut ops: Vec<Cigar> = Vec::new();
            for w in piece.windows(2) {
                match ops.last_mut() {
                    Some(Cigar::Match(k)) => *k += 1,
                    _ => ops.push(Cigar::Match(1)),
                }
                if w[1].0 != w[0].0 + 1 {
                    ops.push(Cigar::RefSkip((w[1].0 - w[0].0 - 1) as u32));
                }
            }
            match ops.last_mut() {
                Some(Cigar::Match(k)) => *k += 1,
                _ => ops.push(Cigar::Match(1)),
            }
            let seq: Vec<u8> = piece.iter().map(|&(_, b)| if rng.chance(1, 100) { b"ACGT"[rng.below(4) as usize] } else { b }).collect();
            let mut rec = Record::new();
            let quals: Vec<u8> = (0..len).map(|_| 25 + rng.below(15) as u8).collect();
            rec.set(format!("s{i}").as_bytes(), Some(&CigarString(ops)), &seq, &quals);
            rec.set_pos(piece[0].0 as i64);
            rec.set_tid(0);
            rec.set_mapq(if rng.chance(1, 20) { 0 } else { 60 });
            rec.set_flags(if rng.chance(1, 2) { 0x10 } else { 0 });
            out.push(rec);
        }
        // a few reads of the intron after the first exon, and reads of random shape
        for i in 0..3 + rng.below(6) as usize {
            let s = exons[0].1 - 10 + rng.below(30) as usize;
            let mut rec = Record::new();
            rec.set(format!("i{i}").as_bytes(), Some(&CigarString(vec![Cigar::Match(len as u32)])), &ctx[s..s + len], &vec![30; len]);
            rec.set_pos(s as i64);
            rec.set_mapq(60);
            out.push(rec);
        }
        out.sort_by_key(Record::pos);
        out
    }

    #[test]
    fn rna_clip_edges_per_transcript_counts_and_asjd_from_the_run_are_those_from_the_whole_cache() {
        // A three-exon transcript, an SNV in its middle exon, spliced reads of both alleles
        // (the ALT also on another junction), tiled in order or at random starts: the clip
        // edges (with and without the annotation), the per-transcript counts and ASJD from the
        // row's run are those from the whole cache, and the tiled runs are shorter than it.
        let mut rng = Lcg::new(0x5eed_0407);
        let exons = [(100usize, 250usize), (400, 550), (700, 850)];
        let path = std::env::temp_dir().join(format!("gbcms-oracle-rna-{}.gtf", std::process::id()));
        let text: String = exons
            .iter()
            .map(|(s, e)| format!("1\tTEST\texon\t{}\t{}\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n", s + 1, e))
            .collect();
        std::fs::write(&path, text).unwrap();
        let chroms: HashSet<String> = ["1".to_string()].into_iter().collect();
        let (annot, _) = crate::annotation::parse_gtf_shared(path.to_str().unwrap(), &chroms).expect("the GTF");
        std::fs::remove_file(&path).ok();
        let annotation = Some(annot.clone());
        let (mut counted_tx, mut edges_seen) = (0, 0);
        for trial in 0..120 {
            let ctx = reference(&mut rng, 1_000);
            let at = 405 + rng.below(140) as usize;
            let alt = if ctx[at] == b'A' { b'G' } else { b'A' };
            let mut v = build_variant(at as i64, std::str::from_utf8(&ctx[at..at + 1]).unwrap(), std::str::from_utf8(&[alt]).unwrap());
            v.event_ref = Some((0, String::from_utf8(ctx.clone()).unwrap()));
            let len = 40 + rng.below(80) as usize;
            let tiled = trial % 2 == 0;
            let reads = if tiled {
                let step = 1 + rng.below(3) as usize;
                spliced_reads(&mut rng, &ctx, &exons, (at, alt), len, step, 0)
            } else {
                let n = 50 + rng.below(200) as usize;
                spliced_reads(&mut rng, &ctx, &exons, (at, alt), len, 0, n)
            };
            let cache = ReadCache::new(reads.clone());
            if tiled {
                let w = window::read_window(&v);
                assert!(cache.meeting(w.0, w.1).len() < reads.len(), "a run shorter than the cache");
            }
            for annotation in [&None, &annotation] {
                let whole = clip_edges(&v, &reads, annotation);
                assert_eq!(clip_edges(&v, &cache, annotation), whole);
                edges_seen += usize::from(!whole.0.is_empty());
            }
            let rules = carrier::ReadRules::DNA;
            let use_baq = rng.chance(1, 2);
            let per_transcript = |reads: &dyn Reads| {
                count_per_transcript(
                    reads, &v, &[], &annot, 1, 20, 10, &AlignmentBackend::SmithWaterman, use_baq, None, false,
                    rna::Strandedness::Unstranded, false, &rules, &MateCalls::default(),
                )
            };
            let whole = per_transcript(&reads);
            assert_transcript_counts_hold(&whole);
            assert_eq!(per_transcript(&cache), whole, "{v:?}");
            counted_tx += usize::from(!whole.0.is_empty());
            let asjd = |reads: &dyn Reads| {
                format!(
                    "{:?}",
                    detect_asjd(
                        reads, &v, &[], &annot, 1, 20, &AlignmentBackend::SmithWaterman, use_baq, false,
                        rna::Strandedness::Unstranded, &mut None, &rules, None, false, &MateCalls::default(),
                    )
                )
            };
            assert_eq!(asjd(&cache), asjd(&reads), "{v:?}");
        }
        assert!(counted_tx > 100 && edges_seen > 100, "{counted_tx} rows counted per transcript, {edges_seen} with edges");
    }

    /// An SNV row under the sequence judge: 12 REF reads, 12 carriers and two copies of one
    /// more carrier (name, flags, position, CIGAR and bases alike; the second copy's quality at
    /// the ALT base is 5). Its AD, counts and observations under the thread's `budget` (`None`:
    /// no limit) at `min_baseq`.
    fn copies_counted(budget: Option<usize>, min_baseq: u8) -> (u32, String, String) {
        use crate::counting::judge::BUDGET_FOR_TESTS;
        let ctx = reference(&mut Lcg::new(77), 900);
        let at = 450usize;
        let alt = if ctx[at] == b'A' { b'C' } else { b'A' };
        let mut hap = ctx.clone();
        hap[at] = alt;
        let mut v = build_variant(at as i64, std::str::from_utf8(&ctx[at..=at]).unwrap(), std::str::from_utf8(&[alt]).unwrap());
        v.event_ref = Some((0, String::from_utf8(ctx.clone()).unwrap()));
        let read = |name: &str, src: &[u8], start: usize, quals: &[u8]| {
            let mut rec = Record::new();
            rec.set(name.as_bytes(), Some(&CigarString(vec![Cigar::Match(100)])), &src[start..start + 100], quals);
            rec.set_pos(start as i64);
            rec.set_tid(0);
            rec.set_mapq(60);
            rec.set_flags(0);
            rec
        };
        let mut reads = Vec::new();
        for k in 0..12usize {
            reads.push(read(&format!("ref{k}"), &ctx, 380 + k * 5, &[30; 100]));
            reads.push(read(&format!("alt{k}"), &hap, 382 + k * 5, &[30; 100]));
        }
        let start = 420usize;
        let mut low = vec![30u8; 100];
        low[at - start] = 5;
        reads.push(read("copy", &hap, start, &[30; 100]));
        reads.push(read("copy", &hap, start, &low));
        reads.sort_by_key(Record::pos);
        let tag = format!("copies-{}-{min_baseq}", budget.map_or_else(|| "none".to_string(), |b| b.to_string()));
        let path = temp_fasta(&tag, &ctx);
        let fasta = crate::normalize::fasta::CachedFasta::open(path.to_str().unwrap()).expect("the FASTA");
        BUDGET_FOR_TESTS.with(|b| b.set(Some(budget)));
        let cache = ReadCache::new(reads);
        let counted = |r: &Record| !(r.is_secondary() || r.is_supplementary()) && r.mapq() >= 1;
        let haps = row_haplotypes(&cache, &v, Some(&fasta), false, &None, min_baseq, counted);
        let rules = carrier::ReadRules { judge: judge::ReadJudge::Haplotype, haplotypes: Some(&haps), ..carrier::ReadRules::DNA };
        let (counts, mut obs) = count_variant_from_cache(
            &cache, &v, &[], 1, min_baseq, false, false, 10, &AlignmentBackend::SmithWaterman, false, None, "dna", false,
            rna::Strandedness::Unstranded, false, &None, &None, false, true, 0, &rules,
        )
        .expect("counts");
        drop(haps);
        BUDGET_FOR_TESTS.with(|b| b.set(None));
        std::fs::remove_file(&path).ok();
        std::fs::remove_file(path.with_extension("fa.fai")).ok();
        assert_counts_hold(&counts);
        obs.sort_by_key(|o| (o.molecule_hash, o.allele, o.best_qual, o.min_mapq));
        (counts.ad, format!("{counts:?}"), format!("{obs:?}"))
    }

    #[test]
    fn a_reads_copy_with_another_quality_gets_its_own_call_under_every_budget() {
        // The judge keeps no call per record (decided 2026-11-18): a copy of a read that differs
        // from it only in a quality is judged on its own bases and qualities. The counts and
        // observations are the same with no limit, with nothing cached (0 bytes) and at the
        // default 128 MB, at every --min-baseq; the copy is ALT only where its quality 5 reaches
        // --min-baseq. (Before, a copy took the first copy's call while the thread's budget had
        // room: AD 14 at --min-baseq 20 with room, AD 13 at 0 bytes.)
        for min_baseq in [0u8, 10, 20, 30] {
            let runs: Vec<_> = [None, Some(0), Some(128 << 20)].into_iter().map(|b| copies_counted(b, min_baseq)).collect();
            for run in &runs[1..] {
                assert_eq!(run, &runs[0], "--min-baseq {min_baseq}");
            }
            assert_eq!(runs[0].0, if min_baseq <= 5 { 14 } else { 13 }, "--min-baseq {min_baseq}");
        }
    }

    // ── The sort-order checks (`order`): check (c) at open; check (d) and the wide read on each fetch ──
    //
    // Every file out of order below is made up here, on the constructions that the design's
    // research and review used: BAMs with two starts swapped, read through the index of their
    // sorted twin; CRAMs with one read moved early, each with its own index; a shuffled CRAM read
    // through the index that a failed indexing left.
    // `unchecked` runs a fetch or a count as before the checks, to compare. The detection tests
    // print their tables (`DETECTION ...` lines) and assert what they measure.

    use crate::shared::bam_utils::oracle::{pair, random_cigar, record, set_op, stopped};

    /// The part of a test file's name that tells this process and the wide read's steps apart.
    fn file_tag() -> String {
        format!("{}{}", std::process::id(), order::steps_tag_for_tests())
    }

    /// Runs `f` with the checks off on this thread, as before the checks.
    fn unchecked<T>(f: impl FnOnce() -> T) -> T {
        order::CHECKS_OFF_FOR_TESTS.with(|c| c.set(true));
        let out = f();
        order::CHECKS_OFF_FOR_TESTS.with(|c| c.set(false));
        out
    }

    /// Writes `records` in the order given (sorted or not) to `path`, with `contigs` (name,
    /// length) and `@HD SO:<so>` where given: a BAM at `level`, or a CRAM against the FASTA `cram`.
    fn write_as_given(path: &std::path::Path, contigs: &[(&str, i64)], so: Option<&str>, records: &[Record], cram: Option<&std::path::Path>, level: bam::CompressionLevel) {
        let mut header = bam::Header::new();
        if let Some(so) = so {
            let mut hd = bam::header::HeaderRecord::new(b"HD");
            hd.push_tag(b"VN", "1.6");
            hd.push_tag(b"SO", so);
            header.push_record(&hd);
        }
        for &(name, n) in contigs {
            let mut sq = bam::header::HeaderRecord::new(b"SQ");
            sq.push_tag(b"SN", name);
            sq.push_tag(b"LN", n);
            header.push_record(&sq);
        }
        let format = if cram.is_some() { bam::Format::Cram } else { bam::Format::Bam };
        let mut writer = bam::Writer::from_path(path, &header, format).expect("a writer");
        match cram {
            Some(r) => writer.set_reference(r).expect("the reference"),
            None => writer.set_compression_level(level).expect("a compression level"),
        }
        for r in records {
            writer.write(r).expect("a record written");
        }
    }

    /// Builds the index of the file at `path` (a `.bai`, or a `.crai` for a CRAM): whether htslib
    /// built it.
    fn indexed(path: &std::path::Path) -> bool {
        bam::index::build(path, None, bam::index::Type::Bai, 1).is_ok()
    }

    /// A FASTA of `contigs` (name, bases), with its index, in the temporary folder.
    fn temp_fasta_of(tag: &str, contigs: &[(&str, &[u8])]) -> std::path::PathBuf {
        let path = std::env::temp_dir().join(format!("gbcms-order-{tag}-{}.fa", file_tag()));
        let (mut fa, mut fai, mut at) = (Vec::new(), String::new(), 0usize);
        for (name, seq) in contigs {
            let head = format!(">{name}\n");
            at += head.len();
            fai.push_str(&format!("{name}\t{}\t{at}\t{}\t{}\n", seq.len(), seq.len(), seq.len() + 1));
            fa.extend_from_slice(head.as_bytes());
            fa.extend_from_slice(seq);
            fa.push(b'\n');
            at += seq.len() + 1;
        }
        std::fs::write(&path, fa).unwrap();
        std::fs::write(path.with_extension("fa.fai"), fai).unwrap();
        path
    }

    /// Removes each file of `paths` with its index (`.bai`, `.crai`, `.fai`).
    fn remove_with_index(paths: &[&std::path::Path]) {
        for p in paths {
            for ext in ["", ".bai", ".crai", ".fai"] {
                std::fs::remove_file(format!("{}{ext}", p.display())).ok();
            }
        }
    }

    /// Writes `records` (sorted by start here, equal starts in their order) to an indexed BAM in
    /// the temporary folder, with contigs `1` of `len` bases and `2` of 1,000 bases, at `level`.
    fn temp_bam(tag: &str, len: i64, records: &mut [Record], level: bam::CompressionLevel) -> std::path::PathBuf {
        records.sort_by_key(Record::pos);
        let path = std::env::temp_dir().join(format!("gbcms-order-{tag}-{}.bam", file_tag()));
        write_as_given(&path, &[("1", len), ("2", 1_000)], None, records, None, level);
        assert!(indexed(&path), "an index");
        path
    }

    /// Removes a BAM that `temp_bam` wrote, and its index.
    fn remove_bam(path: &std::path::Path) {
        remove_with_index(&[path]);
    }

    /// A record's span as htslib's region reader reads it: its start, and its end from its CIGAR's
    /// reference ops, one base past the start where it has none or is flagged unmapped
    /// (`bam_endpos`).
    fn htslib_span(r: &Record) -> (i64, i64) {
        let rlen = if r.is_unmapped() { 0 } else { ref_end(r) - r.pos() };
        (r.pos(), r.pos() + rlen.max(1))
    }

    /// How many of `records` lie on contig `tid` with a span (as htslib reads it) that meets
    /// `[lo, hi)`: what the fetch of a sorted file gives.
    fn meeting(records: &[Record], tid: i32, (lo, hi): (i64, i64)) -> usize {
        records
            .iter()
            .filter(|r| {
                let (s, e) = htslib_span(r);
                r.tid() == tid && e > lo && hi > s
            })
            .count()
    }

    /// Random regions on a contig of `len` bases: none; or one to eight, of one base, a few or
    /// thousands, touching or 1 to 20,000 bases apart, sometimes from position 0, sometimes one at
    /// the contig's end.
    fn random_regions(rng: &mut Lcg, len: i64) -> Vec<(i64, i64)> {
        if rng.chance(1, 10) {
            return Vec::new();
        }
        let mut at = if rng.chance(1, 4) { 0 } else { rng.below(len as u64 * 3 / 4) as i64 };
        let mut out = Vec::new();
        for _ in 0..1 + rng.below(8) {
            let width = match rng.below(4) {
                0 => 1,
                1 => 1 + rng.below(60) as i64,
                _ => 1 + rng.below(6_000) as i64,
            };
            let end = (at + width).min(len);
            if at >= end {
                break;
            }
            out.push((at, end));
            at = end
                + match rng.below(4) {
                    0 => 0,
                    1 => 1 + rng.below(20) as i64,
                    _ => rng.below(20_000) as i64,
                };
        }
        if rng.chance(1, 4) {
            let from = len - 1 - rng.below(3_000) as i64;
            if out.last().is_none_or(|last| last.1 < from) {
                out.push((from, len));
            }
        }
        out
    }

    /// What [`bin_count`] gives: each row's counts and the observations, in the debug form, and
    /// the identities of the records stored without bases and without qualities.
    type BinCounted = (Vec<String>, Vec<String>, (HashSet<u64>, HashSet<u64>));

    /// One bin's counts (each row's `BaseCounts` and the observations, in the debug form, every
    /// field) from the file at `path` (a CRAM read against `reference`), read by `fetch`, and the
    /// per-BAM identities of the records stored without bases or qualities; or the bin's error.
    /// Each row's counts hold the four count relations.
    #[allow(clippy::too_many_arguments)]
    fn bin_count(
        path: &std::path::Path,
        reference: Option<&std::path::Path>,
        bin: &GenomicBin,
        fetch: BinFetch,
        variants: &[Variant],
        decomposed: &[Option<Variant>],
        (judge, mode, backend): (judge::ReadJudge, &str, &AlignmentBackend),
        (apply_baq, mfsd): (bool, bool),
        far_reference: Option<&crate::normalize::fasta::CachedFasta>,
    ) -> Result<BinCounted> {
        let mut bam = bam::IndexedReader::from_path(path).expect("the file");
        if let Some(r) = reference {
            bam.set_reference(r).expect("the reference");
        }
        order::reads_on_this_thread(path.to_str().unwrap(), reference.map(|r| r.to_str().unwrap()));
        let siblings = vec![Vec::new(); variants.len()];
        let (rows, mut obs, sets) = count_bin_shared(
            &mut bam, bin, fetch, variants, decomposed, &siblings, 1, 20, true, true, true, false, false, false, 10, backend,
            judge, apply_baq, None, mode, false, rna::Strandedness::Unstranded, mfsd, &None, &None, &mut None,
            far_reference, false, true,
        )?;
        for (_, c) in &rows {
            assert_counts_hold(c);
        }
        obs.sort_by_key(|o| (o.variant_index, o.molecule_hash, o.allele, o.best_qual, o.min_mapq));
        Ok((rows.iter().map(|(i, c)| format!("{i} {c:?}")).collect(), obs.iter().map(|o| format!("{o:?}")).collect(), sets))
    }

    /// Rows of every kind on `ctx` (`random_row_at`), some with a decomposed twin, and reads: each
    /// row's reads of both alleles around it (mates, clips, errors, MAPQ 0, a few of random shape),
    /// and reads of random shape anywhere (splices up to 50 kb), with no two fragments named alike.
    fn rows_and_reads(rng: &mut Lcg, ctx: &[u8], rows: usize) -> (Vec<Variant>, Vec<Option<Variant>>, Vec<Record>) {
        let (mut variants, mut decomposed, mut reads) = (Vec::new(), Vec::new(), Vec::new());
        for k in 0..rows {
            let at = 1_000 + rng.below(ctx.len() as u64 - 2_200) as usize;
            let (v, r, a) = random_row_at(rng, ctx, at);
            let lo = at - 350;
            let local = &ctx[lo..at + r.len() + 350];
            let n = 40 + rng.below(80) as usize;
            for mut rec in allele_reads(rng, local, at - lo, &r, &a, n) {
                rec.set_pos(rec.pos() + lo as i64);
                let name = [format!("r{k}.").as_bytes(), rec.qname()].concat();
                rec.set_qname(&name);
                if rng.chance(1, 3) {
                    pair(rng, &mut rec);
                }
                reads.push(rec);
            }
            decomposed.push(rng.chance(1, 4).then(|| random_row_at(rng, ctx, at).0));
            variants.push(v);
        }
        for i in 0..300 {
            let pos = rng.below(ctx.len() as u64) as i64;
            let cigar = random_cigar(rng);
            let mut rec = record(rng, format!("b{i}").as_bytes(), cigar, pos);
            rec.set_flags(if rng.chance(1, 2) { 0x10 } else { 0 });
            if rng.chance(1, 2) {
                pair(rng, &mut rec);
            }
            reads.push(rec);
        }
        (variants, decomposed, reads)
    }

    /// A read named `name` of `ctx`'s bases at `[pos, pos + len)` (with `edits` written over
    /// them), `len`M, MAPQ `mapq`, forward, qualities 30.
    fn plain_read(name: &str, ctx: &[u8], pos: usize, len: usize, edits: &[(usize, u8)], mapq: u8) -> Record {
        let mut seq = ctx[pos..pos + len].to_vec();
        for &(at, b) in edits {
            seq[at - pos] = b;
        }
        let mut rec = Record::new();
        rec.set(name.as_bytes(), Some(&CigarString(vec![Cigar::Match(len as u32)])), &seq, &vec![30; len]);
        rec.set_pos(pos as i64);
        rec.set_tid(0);
        rec.set_mapq(mapq);
        rec.set_flags(0);
        rec
    }

    /// Two indexed BAMs of one layout (uncompressed blocks, records of the same sizes): `reads`
    /// sorted, and the same records with the starts of the records named `x` and `y` swapped (out
    /// of coordinate order), read through the index of the sorted file. Gives the path of the
    /// unsorted file.
    fn unsorted_through_a_usable_index(tag: &str, reads: &mut [Record], x: &[u8], y: &[u8]) -> std::path::PathBuf {
        let sorted = temp_bam(&format!("{tag}-sorted"), 100_000, reads, bam::CompressionLevel::Uncompressed);
        let i = reads.iter().position(|r| r.qname() == x).expect("x");
        let j = reads.iter().position(|r| r.qname() == y).expect("y");
        let (pi, pj) = (reads[i].pos(), reads[j].pos());
        reads[i].set_pos(pj);
        reads[j].set_pos(pi);
        let path = std::env::temp_dir().join(format!("gbcms-order-{tag}-unsorted-{}.bam", file_tag()));
        write_as_given(&path, &[("1", 100_000), ("2", 1_000)], None, reads, None, bam::CompressionLevel::Uncompressed);
        std::fs::copy(sorted.with_extension("bam.bai"), path.with_extension("bam.bai")).expect("the index");
        let size = |p: &std::path::Path| std::fs::metadata(p).expect("a file").len();
        assert_eq!(size(&path), size(&sorted), "one layout");
        remove_bam(&sorted);
        path
    }

    /// The bin of row `row` built from `variants` on the BAM at `path` (production geometry), and
    /// what counting it by `fetch` gives (its counts, or its error), with the checks or without
    /// them.
    fn row_bin_count(path: &std::path::Path, variants: &[Variant], row: usize, fetch: BinFetch, checked: bool) -> Result<BinCounted> {
        let header = bam::IndexedReader::from_path(path).expect("the BAM").header().clone();
        let bins = build_genomic_bins(variants, &header, BIN_WINDOW, BIN_MAX_VARIANTS);
        let bin = bins.iter().find(|b| b.variant_indices.contains(&row)).expect("the row's bin");
        let decomposed = vec![None; variants.len()];
        let call = (judge::ReadJudge::Rules, "dna", &AlignmentBackend::SmithWaterman);
        let count = || bin_count(path, None, bin, fetch, variants, &decomposed, call, (false, false), None);
        if checked {
            count()
        } else {
            unchecked(count)
        }
    }

    /// Whether counting gave the order error (any other error fails the test).
    fn order_error<T>(counted: &Result<T>) -> bool {
        match counted {
            Ok(_) => false,
            Err(e) => e.downcast_ref::<OutOfOrder>().map(|_| true).unwrap_or_else(|| panic!("not the order error: {e:#}")),
        }
    }

    /// The order error that counting gave.
    fn the_order_error<T>(counted: Result<T>) -> OutOfOrder {
        let Err(e) = counted else { panic!("no order error") };
        e.downcast_ref::<OutOfOrder>().cloned().unwrap_or_else(|| panic!("not the order error: {e:#}"))
    }

    /// Row `row`'s counts in what counting gave.
    fn row_counts(counted: &BinCounted, row: usize) -> String {
        counted.0.iter().find(|r| r.starts_with(&format!("{row} "))).expect("the row").clone()
    }

    #[test]
    fn an_unsorted_bam_with_two_rows_apart_stops_where_it_was_counted_with_no_word() {
        // Two SNV rows 5 kb apart in one bin. The first read of the first row swaps its start with
        // the first read of the second row, and the file is read through its sorted twin's index.
        // Without the checks, the bin is counted with no word: read whole, the first row reads its
        // reads; by the bin's regions, the first row's region stops at the moved record (it starts
        // past the region), and the row reads none (DP 0). With the checks, the fetch (the whole
        // bin's, or the first row's region's wide read) reads the moved record (now at 5,950) and
        // then the first row's reads after it: the order error, on contig 1, before any row is
        // counted. Check (c) stops the file at open.
        let mut rng = Lcg::new(0x5eed_0513);
        let ctx = reference(&mut rng, 10_000);
        let rows = [1_000usize, 6_000];
        let mut variants = Vec::new();
        let mut reads = Vec::new();
        for (k, &at) in rows.iter().enumerate() {
            let alt = if ctx[at] == b'A' { b'C' } else { b'A' };
            variants.push(build_variant(at as i64, std::str::from_utf8(&ctx[at..at + 1]).unwrap(), std::str::from_utf8(&[alt]).unwrap()));
            for i in 0..8 {
                let start = at - 50 + 5 * i;
                let edits: &[(usize, u8)] = if i % 2 == 0 { &[(at, alt)] } else { &[] };
                reads.push(plain_read(&format!("{}{i}", ["a", "b"][k]), &ctx, start, 100, edits, 60));
            }
        }
        let path = unsorted_through_a_usable_index("two-rows", &mut reads, b"a0", b"b0");
        let silent = |fetch| row_counts(&row_bin_count(&path, &variants, 0, fetch, false).expect("counted with no word, without the checks"), 0);
        assert!(!silent(BinFetch::Whole).contains("dp: 0,"), "{}", silent(BinFetch::Whole));
        assert!(silent(BinFetch::Regions).contains("dp: 0,"), "{}", silent(BinFetch::Regions));
        for fetch in [BinFetch::Whole, BinFetch::Regions] {
            match the_order_error(row_bin_count(&path, &variants, 0, fetch, true)) {
                OutOfOrder::Falls { contig, before, after, region: Some(_) } => {
                    assert_eq!((contig.as_str(), before, after), ("1", 5_950, 955), "{fetch:?}");
                }
                other => panic!("{fetch:?}: {other}"),
            }
        }
        assert!(order::check_order_prefix(path.to_str().unwrap(), None).is_err(), "check (c)");
        remove_bam(&path);
    }

    #[test]
    fn an_unsorted_bam_with_two_reads_of_one_row_swapped_stops_before_the_row_is_counted() {
        // One SNV row at 1,000; reads starting at 990 and at 1,019 swap their starts. The fetch (the
        // whole bin's, or the row's region's wide read) reads the record now at 1,019 and then the
        // read at 1,000 after it: the order error. Without the checks the row is counted with no
        // word: read whole, DP 4 (all six reads are read); by the bin's regions, DP 2 (the row's
        // region stops at the record now at 1,019, past its end, and loses the reads after it in
        // the file). Check (c) stops the file at open.
        let mut rng = Lcg::new(0x5eed_0514);
        let ctx = reference(&mut rng, 10_000);
        let at = 1_000usize;
        let alt = if ctx[at] == b'A' { b'C' } else { b'A' };
        let variants = vec![build_variant(at as i64, std::str::from_utf8(&ctx[at..at + 1]).unwrap(), std::str::from_utf8(&[alt]).unwrap())];
        let carries = [(at, alt)];
        let mut reads: Vec<Record> = [960usize, 975, 990, 1_000, 1_019, 1_030]
            .iter()
            .enumerate()
            .map(|(i, &start)| plain_read(&format!("r{i}"), &ctx, start, 60, if i % 2 == 0 && start <= at { &carries[..] } else { &[] }, 60))
            .collect();
        let path = unsorted_through_a_usable_index("one-row", &mut reads, b"r2", b"r4");
        for (fetch, dp) in [(BinFetch::Whole, "dp: 4,"), (BinFetch::Regions, "dp: 2,")] {
            let silent = row_bin_count(&path, &variants, 0, fetch, false).expect("counted with no word, without the checks");
            assert!(row_counts(&silent, 0).contains(dp), "{fetch:?}: {}", row_counts(&silent, 0));
            match the_order_error(row_bin_count(&path, &variants, 0, fetch, true)) {
                OutOfOrder::Falls { contig, before, after, region: Some(_) } => {
                    assert_eq!((contig.as_str(), before, after), ("1", 1_019, 1_000), "{fetch:?}");
                }
                other => panic!("{fetch:?}: {other}"),
            }
        }
        assert!(order::check_order_prefix(path.to_str().unwrap(), None).is_err(), "check (c)");
        remove_bam(&path);
    }

    #[test]
    fn the_order_check_reads_the_records_that_the_read_filter_drops() {
        // Twelve reads of 300 bases starting at 900, 910, ..., 1,010; the reads at 920 and 940
        // swap their starts, and the three reads out of place (now at 940, 930 and 920) are
        // flagged duplicate. The read filter drops them, so the records the bin keeps are in order
        // (without the checks, DP 8: the 11 reads over the row less the three). Check (d) reads
        // the records before the filter: the order error, the record at 930 after the one at 940.
        let mut rng = Lcg::new(0x5eed_0a7a);
        let ctx = reference(&mut rng, 10_000);
        let at = 1_000usize;
        let alt = if ctx[at] == b'A' { "C" } else { "A" };
        let variants = vec![build_variant(at as i64, std::str::from_utf8(&ctx[at..at + 1]).unwrap(), alt)];
        let mut reads: Vec<Record> = (0..12).map(|i| plain_read(&format!("r{i:02}"), &ctx, 900 + 10 * i, 300, &[], 60)).collect();
        for r in &mut reads[2..5] {
            r.set_flags(0x400);
        }
        let path = unsorted_through_a_usable_index("dropped", &mut reads, b"r02", b"r04");
        let silent = row_bin_count(&path, &variants, 0, BinFetch::Whole, false).expect("counted with no word, without the checks");
        assert!(row_counts(&silent, 0).contains("dp: 8,"), "{}", row_counts(&silent, 0));
        match the_order_error(row_bin_count(&path, &variants, 0, BinFetch::Whole, true)) {
            OutOfOrder::Falls { contig, before, after, region: Some(_) } => {
                assert_eq!((contig.as_str(), before, after), ("1", 940, 930));
            }
            other => panic!("{other}"),
        }
        remove_bam(&path);
    }

    /// What one fetch of a file out of order shows: whether the region's own fetch (no checks)
    /// missed records; whether the checks fired; and, where they did not, whether the records they
    /// handed on miss records.
    #[derive(Clone, Copy, Debug, Default)]
    struct Seen {
        missed: bool,
        fired: bool,
        short: bool,
    }

    /// [`Seen`] for the fetch of `region` on contig `tid`, `truth` records meeting it.
    fn seen_in(bam: &mut bam::IndexedReader, tid: u32, region: (i64, i64), truth: usize) -> Seen {
        let mut own = 0usize;
        let out = unchecked(|| order::read_fetch(bam, tid, region, &mut |_| own += 1));
        assert!(!order_error(&out), "no check runs unchecked");
        let mut got = 0usize;
        let fired = order_error(&order::read_fetch(bam, tid, region, &mut |_| got += 1));
        Seen { missed: own < truth, fired, short: !fired && got < truth }
    }

    /// The detection over a set of files out of order, from the check at open (c) and the fetches.
    #[derive(Debug, Default)]
    struct Detection {
        files: usize,
        prefix_fired: usize,
        fetches: usize,
        /// fetches where the region's own fetch missed records
        missed: usize,
        /// of them, fetches where the checks fired
        fired_on_missed: usize,
        /// fetches where the checks fired
        fired: usize,
        /// fetches where the checks did not fire and the records handed on miss records
        short: usize,
        /// files where the region's own fetch missed records on some fetch
        missed_files: usize,
        /// files that the fetches alone stop (as where the disorder lies past the first 10,000
        /// records)
        stops: usize,
        /// files that the fetches do not stop, with records missed
        short_files: usize,
    }

    impl Detection {
        fn file(&mut self, prefix_fired: bool, seen: &[Seen]) {
            self.files += 1;
            self.prefix_fired += usize::from(prefix_fired);
            for s in seen {
                self.fetches += 1;
                self.missed += usize::from(s.missed);
                self.fired_on_missed += usize::from(s.missed && s.fired);
                self.fired += usize::from(s.fired);
                self.short += usize::from(s.short);
            }
            let stops = seen.iter().any(|s| s.fired);
            self.missed_files += usize::from(seen.iter().any(|s| s.missed));
            self.stops += usize::from(stops);
            self.short_files += usize::from(!stops && seen.iter().any(|s| s.short));
        }

        fn print(&self, what: &str) {
            eprintln!(
                "DETECTION {what}: files {} | check (c) fired {} | by the fetches alone: files stopped {}, not stopped with \
                 records missed {} | fetches {}: own fetch missed records in {} (in {} files), the checks fired on {} of them \
                 ({} in all), silent and short {}",
                self.files,
                self.prefix_fired,
                self.stops,
                self.short_files,
                self.fetches,
                self.missed,
                self.missed_files,
                self.fired_on_missed,
                self.fired,
                self.short,
            );
        }
    }

    #[test]
    fn sixty_bams_with_two_starts_swapped_stop_by_whole_bins_save_where_the_stale_index_hides_the_moved_record() {
        // The research's 60 files (its seeds and draws): 300 reads of 100 bases in uncompressed
        // blocks; two starts at most 40 records apart swapped; read through the sorted twin's index;
        // 8 fetches of a bin around the swapped reads each (one whole-bin fetch, as the engine
        // reads a bin). The region's own fetch misses records in 50 files (the research's 9 silent
        // and 41 stopped by check (d) alone). With the checks, 182 of the 223 fetches that miss
        // records stop, and 59 of the 60 files. Every fetch the checks leave short misses the
        // high-start record moved early, where its new start lies in a later 16 kb window than its
        // old one: the stale index starts those fetches past it, so no read reaches it (a record
        // in chunks that a stale index does not name). Check (c) stops all 60 at open (300
        // records, all in the prefix); the fetch counts stand for a file whose disorder lies past
        // its first 10,000 records.
        let mut rng = Lcg::new(0x5c2a_7c02);
        let dir = std::env::temp_dir();
        let tag = file_tag();
        let len = 60_000i64;
        let mut d = Detection::default();
        let (mut short_files, mut short_in_two_windows) = (0, 0);
        for trial in 0..60 {
            let n = 300usize;
            let mut starts: Vec<i64> = (0..n).map(|_| rng.below(40_000) as i64).collect();
            starts.sort_unstable();
            let mut recs: Vec<Record> = starts
                .iter()
                .enumerate()
                .map(|(i, &pos)| {
                    let mut rec = Record::new();
                    rec.set(format!("q{i:05}").as_bytes(), Some(&CigarString(vec![Cigar::Match(100)])), &[b'A'; 100], &[30; 100]);
                    rec.set_pos(pos);
                    rec.set_tid(0);
                    rec.set_mapq(60);
                    rec.set_flags(0);
                    rec
                })
                .collect();
            let sorted = dir.join(format!("gbcms-order-sw-a-{trial}-{tag}.bam"));
            write_as_given(&sorted, &[("1", len)], Some("coordinate"), &recs, None, bam::CompressionLevel::Uncompressed);
            assert!(indexed(&sorted));
            let i = rng.below(n as u64 - 1) as usize;
            let j = i + 1 + rng.below((n - i - 1) as u64).min(40) as usize;
            let (pi, pj) = (recs[i].pos(), recs[j].pos());
            recs[i].set_pos(pj);
            recs[j].set_pos(pi);
            let path = dir.join(format!("gbcms-order-sw-b-{trial}-{tag}.bam"));
            write_as_given(&path, &[("1", len)], Some("coordinate"), &recs, None, bam::CompressionLevel::Uncompressed);
            assert_eq!(std::fs::metadata(&path).unwrap().len(), std::fs::metadata(&sorted).unwrap().len(), "one layout");
            std::fs::copy(format!("{}.bai", sorted.display()), format!("{}.bai", path.display())).expect("the index");
            let prefix = order::check_order_prefix(path.to_str().unwrap(), None).is_err();
            let mut bam = bam::IndexedReader::from_path(&path).expect("the file");
            let mut bins = Vec::new();
            for _ in 0..8 {
                let centre = if rng.chance(1, 2) { pi } else { pj };
                let lo = (centre - rng.below(3_000) as i64).max(0);
                let hi = (centre + 1 + rng.below(3_000) as i64).min(len);
                bins.push(seen_in(&mut bam, 0, (lo, hi), meeting(&recs, 0, (lo, hi))));
            }
            d.file(prefix, &bins);
            if bins.iter().any(|s| s.short) {
                short_files += 1;
                short_in_two_windows += usize::from(pi >> 14 != pj >> 14);
            }
            drop(bam);
            remove_with_index(&[&sorted, &path]);
        }
        d.print("60 BAMs, two starts swapped, sorted twin's index; 8 whole-bin fetches each");
        eprintln!("DETECTION 60 BAMs: {short_files} files with a fetch the checks leave short, {short_in_two_windows} of them with the swapped starts in two 16 kb windows");
        assert_eq!((d.prefix_fired, d.missed_files), (60, 50), "check (c), and the research's files that miss records");
        assert_eq!((d.missed, d.fired_on_missed, d.short, d.stops), (223, 182, 41, 59), "{d:?}");
        assert_eq!(short_in_two_windows, short_files, "the checks leave a fetch short only where the stale index hides the record");
    }

    #[test]
    fn twenty_crams_with_a_read_moved_early_and_their_own_index_stop() {
        // The research's 20 CRAMs (its seeds and draws): 400 reads, one moved ahead of up to 40
        // earlier ones, indexed by htslib itself (it checks container starts, not the records in a
        // slice); 8 fetches each (4 around the moved read, 4 over the reads it now precedes, ending
        // before it). The wide read reads on past the moved read and fires on every fetch that
        // missed reads. Check (c) stops every file at open (all in the prefix).
        let mut rng = Lcg::new(0x5c2a_7c03);
        let dir = std::env::temp_dir();
        let tag = file_tag();
        let len = 20_000usize;
        let ctx = reference(&mut rng, len);
        let fasta = temp_fasta("order-cram", &ctx);
        let (mut d, mut built) = (Detection::default(), 0);
        for trial in 0..20 {
            let n = 400;
            let mut starts: Vec<i64> = (0..n).map(|_| rng.below(15_000) as i64).collect();
            starts.sort_unstable();
            let mut recs: Vec<Record> = starts
                .iter()
                .enumerate()
                .map(|(i, &pos)| {
                    let p = pos as usize;
                    let mut rec = Record::new();
                    rec.set(format!("c{i:05}").as_bytes(), Some(&CigarString(vec![Cigar::Match(100)])), &ctx[p..p + 100], &[30; 100]);
                    rec.set_pos(pos);
                    rec.set_tid(0);
                    rec.set_mapq(60);
                    rec.set_flags(0);
                    rec
                })
                .collect();
            let i = rng.below(n as u64 - 50) as usize;
            let j = i + 1 + rng.below(40) as usize;
            let moved = recs.remove(j);
            recs.insert(i, moved);
            let path = dir.join(format!("gbcms-order-cram-{trial}-{tag}.cram"));
            write_as_given(&path, &[("1", len as i64)], Some("coordinate"), &recs, Some(&fasta), bam::CompressionLevel::Fastest);
            if !indexed(&path) {
                remove_with_index(&[&path]);
                continue;
            }
            built += 1;
            let prefix = order::check_order_prefix(path.to_str().unwrap(), Some(fasta.to_str().unwrap())).is_err();
            let mut bam = bam::IndexedReader::from_path(&path).expect("the file");
            bam.set_reference(&fasta).expect("the reference");
            let mut seen = Vec::new();
            for k in 0..8 {
                let (lo, hi) = if k % 2 == 0 {
                    let centre = recs[i].pos();
                    ((centre - rng.below(2_000) as i64).max(0), (centre + 1 + rng.below(2_000) as i64).min(len as i64))
                } else {
                    let (a, b) = (recs[i + 1].pos(), recs[i].pos());
                    let lo = (a - rng.below(500) as i64).max(0);
                    (lo, (a + 1 + rng.below((b - a).max(1) as u64) as i64).min(b).max(lo + 1))
                };
                seen.push(seen_in(&mut bam, 0, (lo, hi), meeting(&recs, 0, (lo, hi))));
            }
            d.file(prefix, &seen);
            drop(bam);
            remove_with_index(&[&path]);
        }
        remove_with_index(&[&fasta]);
        d.print("20 CRAMs, one read moved up to 40 records early, own .crai; 8 fetches each");
        assert_eq!(built, 20, "htslib indexes every one");
        assert_eq!(d.prefix_fired, 20, "check (c)");
        assert!(d.missed > 0, "{d:?}");
        assert_eq!(d.fired_on_missed, d.missed, "the checks fire on every fetch that missed reads");
        assert_eq!((d.stops, d.short), (20, 0), "{d:?}");
    }

    /// The design review's probe layout: contigs c1 and c2 of 20,000 bases and 3,000 reads of 100 bases on
    /// each, one every 5 bases from 100, named `a<i>` and `b<i>`.
    fn probe_reads(c1: &[u8], c2: &[u8]) -> Vec<Record> {
        let mut out = Vec::new();
        for (tid, (name, seq)) in [("a", c1), ("b", c2)].into_iter().enumerate() {
            for i in 0..3_000usize {
                let pos = 100 + 5 * i;
                let mut rec = Record::new();
                rec.set(format!("{name}{i}").as_bytes(), Some(&CigarString(vec![Cigar::Match(100)])), &seq[pos..pos + 100], &[40; 100]);
                rec.set_pos(pos as i64);
                rec.set_tid(tid as i32);
                rec.set_mapq(60);
                rec.set_flags(0);
                out.push(rec);
            }
        }
        out
    }

    /// The design review's fetches: on c1, from 9,000 to 12,550 every 50 bases, 10, 200 and 1,000 bases
    /// wide (216); and its five fixed regions.
    fn probe_fetches() -> Vec<(u32, (i64, i64))> {
        let mut out: Vec<(u32, (i64, i64))> =
            (9_000..12_600).step_by(50).flat_map(|lo| [10, 200, 1_000].map(|w| (0u32, (lo, lo + w)))).collect();
        out.extend([(0, (9_949, 10_050)), (0, (10_100, 10_110)), (0, (10_999, 11_010)), (0, (9_000, 20_000)), (1, (4_999, 5_010))]);
        out
    }

    /// Check (c) and [`Seen`] over [`probe_fetches`] for the file at `path` (its records `recs`
    /// as it holds them).
    fn probe_seen(path: &std::path::Path, reference: Option<&std::path::Path>, recs: &[Record]) -> (bool, Vec<Seen>) {
        let mut bam = bam::IndexedReader::from_path(path).expect("the file with its index");
        if let Some(r) = reference {
            bam.set_reference(r).expect("the reference");
        }
        let prefix = order::check_order_prefix(path.to_str().unwrap(), reference.map(|r| r.to_str().unwrap())).is_err();
        let seen = probe_fetches().into_iter().map(|(tid, region)| seen_in(&mut bam, tid, region, meeting(recs, tid as i32, region))).collect();
        (prefix, seen)
    }

    #[test]
    fn the_reviews_probe_layouts_stop_and_their_sorted_twins_never_fire() {
        // The design review's probe, rebuilt here (rust-htslib's writer and htslib 1.19.1's indexer): a BAM
        // with the starts and bases of reads 1,960 and 2,380 swapped, read through its sorted twin's
        // index; CRAMs with read 2,000 (start 10,100) or read 2,380 (start 12,000) written at
        // 1,960, each with its own index; a shuffled CRAM, whose failed index still leaves a
        // `.crai`. Each file: check (c) and 221 fetches. On the sorted twins no check fires. On the
        // swapped BAM and the two CRAMs the checks fire on every fetch that missed records. The
        // shuffled CRAM read through the `.crai` that its failed index left: nearly every fetch
        // misses records, and only check (c) sees it.
        let mut rng = Lcg::new(0x5eed_0a73);
        let (c1, c2) = (reference(&mut rng, 20_000), reference(&mut rng, 20_000));
        let fasta = temp_fasta_of("probe", &[("c1", &c1), ("c2", &c2)]);
        let contigs = [("c1", 20_000i64), ("c2", 20_000)];
        let dir = std::env::temp_dir();
        let tag = file_tag();
        let sorted = probe_reads(&c1, &c2);
        let file = |name: &str| dir.join(format!("gbcms-order-probe-{name}-{tag}"));
        // the BAM: uncompressed blocks, one layout
        let (sorted_bam, swapped_bam) = (file("sorted.bam"), file("swapped.bam"));
        write_as_given(&sorted_bam, &contigs, Some("coordinate"), &sorted, None, bam::CompressionLevel::Uncompressed);
        assert!(indexed(&sorted_bam));
        let mut swapped = sorted.clone();
        let (pi, pj) = (swapped[1_960].pos(), swapped[2_380].pos());
        let (si, sj) = (swapped[1_960].seq().as_bytes(), swapped[2_380].seq().as_bytes());
        for (k, pos, seq) in [(1_960, pj, sj), (2_380, pi, si)] {
            let name = swapped[k].qname().to_vec();
            swapped[k].set(&name, Some(&CigarString(vec![Cigar::Match(100)])), &seq, &[40; 100]);
            swapped[k].set_pos(pos);
        }
        write_as_given(&swapped_bam, &contigs, Some("coordinate"), &swapped, None, bam::CompressionLevel::Uncompressed);
        assert_eq!(std::fs::metadata(&swapped_bam).unwrap().len(), std::fs::metadata(&sorted_bam).unwrap().len(), "one layout");
        std::fs::copy(format!("{}.bai", sorted_bam.display()), format!("{}.bai", swapped_bam.display())).expect("the index");
        let own = file("swapped-own.bam");
        std::fs::copy(&swapped_bam, &own).expect("a copy");
        assert!(!indexed(&own), "htslib refuses to index the swapped BAM itself");
        remove_with_index(&[&own]);
        // the CRAMs, each with its own index
        let mut moved = sorted.clone();
        let r = moved.remove(2_000);
        moved.insert(1_960, r);
        let mut high_early = sorted.clone();
        let r = high_early.remove(2_380);
        high_early.insert(1_960, r);
        let mut shuffled = sorted.clone();
        for i in (1..shuffled.len()).rev() {
            shuffled.swap(i, rng.below(i as u64 + 1) as usize);
        }
        let mut crams = Vec::new();
        for (name, recs, so) in [("sorted", &sorted, "coordinate"), ("moved", &moved, "coordinate"), ("high_early", &high_early, "coordinate"), ("shuffled", &shuffled, "unsorted")] {
            let path = file(&format!("{name}.cram"));
            write_as_given(&path, &contigs, Some(so), recs, Some(&fasta), bam::CompressionLevel::Fastest);
            let built = indexed(&path);
            let crai_left = std::path::Path::new(&format!("{}.crai", path.display())).exists();
            eprintln!("DETECTION probe {name}.cram: htslib index built {built}, a .crai left {crai_left}");
            assert!(crai_left, "{name}.cram: a .crai");
            assert_eq!(built, name != "shuffled", "{name}.cram: htslib indexes every CRAM but the shuffled one");
            crams.push((name, path, recs.clone()));
        }
        // the BAMs out of order with their own index: htslib builds none, so the engine cannot open them
        for (name, recs) in [("moved", &moved), ("high_early", &high_early)] {
            let path = file(&format!("{name}.bam"));
            write_as_given(&path, &contigs, Some("coordinate"), recs, None, bam::CompressionLevel::Fastest);
            assert!(!indexed(&path), "htslib refuses to index {name}.bam");
            assert!(bam::IndexedReader::from_path(&path).is_err());
            remove_with_index(&[&path]);
        }
        let mut twins = Detection::default();
        let (prefix, seen) = probe_seen(&sorted_bam, None, &sorted);
        twins.file(prefix, &seen);
        let mut each = vec![("swapped.bam".to_string(), probe_seen(&swapped_bam, None, &swapped))];
        for (name, path, recs) in &crams {
            let seen = probe_seen(path, Some(&fasta), recs);
            if *name == "sorted" {
                twins.file(seen.0, &seen.1);
            } else {
                each.push((format!("{name}.cram"), seen));
            }
        }
        twins.print("probe sorted twins (sorted.bam, sorted.cram), 221 fetches each");
        assert_eq!((twins.prefix_fired, twins.fired, twins.missed), (0, 0, 0), "the sorted twins");
        for (name, (prefix, seen)) in &each {
            let mut d = Detection::default();
            d.file(*prefix, seen);
            d.print(&format!("probe {name}, 221 fetches"));
            assert!(d.prefix_fired == 1 && d.missed > 0, "{name}: {d:?}");
            if name == "shuffled.cram" {
                assert!(d.short > 200, "{name}: {d:?}");
            } else {
                assert_eq!((d.fired_on_missed, d.short), (d.missed, 0), "{name}: {d:?}");
            }
        }
        remove_with_index(&[&sorted_bam, &swapped_bam, &fasta]);
        for (_, path, _) in &crams {
            remove_with_index(&[path]);
        }
    }

    /// Random records sorted by contig and start (equal starts), on contigs 0 and 1 of the given
    /// spans, mapped on either strand or placed but flagged unmapped, then a few unplaced records.
    fn sorted_records(rng: &mut Lcg, spans: [u64; 2]) -> Vec<Record> {
        let mut out = Vec::new();
        for (tid, span) in spans.into_iter().enumerate() {
            let n = 300 + rng.below(1_200) as usize;
            let mut starts: Vec<i64> = (0..n).map(|_| rng.below(span) as i64).collect();
            starts.sort_unstable();
            for i in 1..n {
                if rng.chance(1, 6) {
                    starts[i] = starts[i - 1];
                }
            }
            for (i, &pos) in starts.iter().enumerate() {
                let cigar = random_cigar(rng);
                let mut rec = record(rng, format!("t{tid}q{i}").as_bytes(), cigar, pos);
                rec.set_tid(tid as i32);
                rec.set_flags(if rng.chance(1, 40) { 0x4 } else if rng.chance(1, 2) { 0x10 } else { 0 });
                out.push(rec);
            }
        }
        for i in 0..rng.below(4) {
            let mut rec = record(rng, format!("u{i}").as_bytes(), vec![Cigar::Match(50)], -1);
            rec.set_tid(-1);
            rec.set_mtid(-1);
            rec.set_mpos(-1);
            rec.set_flags(0x4);
            out.push(rec);
        }
        out
    }

    #[test]
    fn a_sorted_bam_or_cram_hands_on_the_same_records_with_the_checks_and_none_fires() {
        // Random sorted BAMs (two compression levels) and CRAMs on two contigs (equal starts, clips,
        // splices up to 50 kb, records with no reference op, placed records flagged unmapped,
        // unplaced records last): check (c) passes; for each region of random sets, the fetch with
        // the checks hands on exactly the records that the fetch without them gives, in order, and
        // no check fires; a BAM's are the records meeting the region. Most fetches are wide reads
        // (they stop at the contig's end).
        let mut rng = Lcg::new(0x5eed_0a71);
        let spans = [150_000u64, 25_000];
        let lens = [220_000i64, 30_000];
        let (c1, c2) = (reference(&mut rng, lens[0] as usize), reference(&mut rng, lens[1] as usize));
        let fasta = temp_fasta_of("sorted", &[("1", &c1), ("2", &c2)]);
        let (mut fetches, mut records, mut crams) = (0usize, 0usize, 0usize);
        for trial in 0..12 {
            let recs = sorted_records(&mut rng, spans);
            let cram = trial % 3 == 2;
            let path = std::env::temp_dir().join(format!("gbcms-order-sorted-{trial}-{}.{}", file_tag(), if cram { "cram" } else { "bam" }));
            let level = if trial % 2 == 0 { bam::CompressionLevel::Fastest } else { bam::CompressionLevel::Uncompressed };
            write_as_given(&path, &[("1", lens[0]), ("2", lens[1])], Some("coordinate"), &recs, cram.then_some(fasta.as_path()), level);
            assert!(indexed(&path));
            assert_eq!(order::check_order_prefix(path.to_str().unwrap(), cram.then(|| fasta.to_str().unwrap())), Ok(()), "check (c)");
            let mut bam = bam::IndexedReader::from_path(&path).expect("the file");
            bam.set_reference(&fasta).expect("the reference");
            crams += usize::from(cram);
            for _ in 0..40 {
                let tid = u32::from(rng.chance(1, 4));
                for region in random_regions(&mut rng, lens[tid as usize]) {
                    let mut got = Vec::new();
                    order::read_fetch(&mut bam, tid, region, &mut |r| got.push(r)).expect("no check fires on a sorted file");
                    let mut own = Vec::new();
                    unchecked(|| order::read_fetch(&mut bam, tid, region, &mut |r| own.push(r))).expect("records");
                    assert_eq!(got, own, "region {region:?}");
                    if !cram {
                        assert_eq!(own.len(), meeting(&recs, tid as i32, region), "a sorted BAM's region gives every record meeting it");
                    }
                    records += own.len();
                    fetches += 1;
                }
            }
            drop(bam);
            remove_with_index(&[&path]);
        }
        remove_with_index(&[&fasta]);
        eprintln!("DETECTION sorted files: 12 ({crams} CRAMs), {fetches} fetches with and without the checks, {records} records: no fire");
        assert!(crams == 4 && fetches > 500 && records > 20_000, "{crams} CRAMs, {fetches} fetches, {records} records");
    }

    #[test]
    fn a_sorted_cram_of_several_slices_hands_on_the_same_records_across_slice_ends_and_gaps() {
        // A sorted CRAM with three blocks of 10,000 records on contig 1, 40,000 bases apart (a CRAM
        // slice holds 10,000 records, so the slices end at the blocks' ends and the gaps lie
        // between slices), then records on contig 2. The wide read of a region in a gap decodes the
        // next slice, where the region's own fetch stops without it. For regions in the gaps, at
        // the blocks' ends and at random: the fetch with the checks hands on exactly the records
        // that the fetch without them gives, in order, and no check fires.
        let mut rng = Lcg::new(0x5eed_0a7c);
        let lens = [200_000i64, 30_000];
        let (c1, c2) = (reference(&mut rng, lens[0] as usize), reference(&mut rng, lens[1] as usize));
        let fasta = temp_fasta_of("slices", &[("1", &c1), ("2", &c2)]);
        let block = |k: i64| 20_000 + k * 60_000;
        let mut recs = Vec::new();
        for k in 0..3 {
            let mut starts: Vec<i64> = (0..10_000).map(|_| block(k) + rng.below(20_000) as i64).collect();
            starts.sort_unstable();
            for (i, pos) in starts.into_iter().enumerate() {
                let mut rec = record(&mut rng, format!("b{k}q{i}").as_bytes(), vec![Cigar::Match(50)], pos);
                rec.set_tid(0);
                rec.set_flags(if rng.chance(1, 2) { 0x10 } else { 0 });
                recs.push(rec);
            }
        }
        let mut starts: Vec<i64> = (0..300).map(|_| rng.below(25_000) as i64).collect();
        starts.sort_unstable();
        for (i, pos) in starts.into_iter().enumerate() {
            let mut rec = record(&mut rng, format!("c2q{i}").as_bytes(), vec![Cigar::Match(50)], pos);
            rec.set_tid(1);
            recs.push(rec);
        }
        let path = std::env::temp_dir().join(format!("gbcms-order-slices-{}.cram", file_tag()));
        write_as_given(&path, &[("1", lens[0]), ("2", lens[1])], Some("coordinate"), &recs, Some(fasta.as_path()), bam::CompressionLevel::Fastest);
        assert!(indexed(&path));
        assert_eq!(order::check_order_prefix(path.to_str().unwrap(), fasta.to_str()), Ok(()), "check (c)");
        let mut bam = bam::IndexedReader::from_path(&path).expect("the CRAM");
        bam.set_reference(&fasta).expect("the reference");
        let mut regions: Vec<(u32, (i64, i64))> = Vec::new();
        for k in 0..3 {
            let end = block(k) + 20_000;
            // in the gap after a block, the block's last records, and across the block's end
            regions.extend([(0, (end + 100, end + 2_000)), (0, (end + 30_000, end + 30_001)), (0, (end - 60, end)), (0, (end - 30, end + 500))]);
            // the gap before a block, and across its start
            regions.extend([(0, (block(k) - 5_000, block(k) - 1)), (0, (block(k) - 100, block(k) + 40))]);
        }
        regions.push((0, (0, 1_000)));
        for _ in 0..60 {
            let tid = u32::from(rng.chance(1, 5));
            regions.extend(random_regions(&mut rng, lens[tid as usize]).into_iter().map(|r| (tid, r)));
        }
        let (mut fetches, mut records, mut empty) = (0usize, 0usize, 0usize);
        for (tid, region) in regions {
            let mut got = Vec::new();
            order::read_fetch(&mut bam, tid, region, &mut |r| got.push(r)).expect("no check fires on a sorted CRAM");
            let mut own = Vec::new();
            unchecked(|| order::read_fetch(&mut bam, tid, region, &mut |r| own.push(r))).expect("records");
            assert_eq!(got, own, "contig {tid}, region {region:?}");
            records += own.len();
            empty += usize::from(own.is_empty());
            fetches += 1;
        }
        drop(bam);
        remove_with_index(&[&path, &fasta]);
        eprintln!("DETECTION a CRAM of several slices: {fetches} fetches ({empty} empty), {records} records: the same with and without the checks, no fire");
        assert!(fetches > 100 && empty >= 6 && records > 10_000, "{fetches} fetches, {empty} empty, {records} records");
    }

    #[test]
    fn a_bins_counts_with_the_checks_are_its_counts_without_them_on_a_sorted_bam_or_cram() {
        // Rows of every kind with reads around each and reads of random shape anywhere, as a BAM
        // and as a CRAM (each with fewer than 10,000 records, so check (c) reads it to its end and
        // passes); bins of four geometries; the rules and the sequence judge, DNA and RNA, BAQ and
        // mFSD on and off: every field of every row, and the observations, are the same with the
        // checks as without them.
        let mut rng = Lcg::new(0x5eed_0a74);
        let (mut rows_seen, mut cram_rows) = (0usize, 0usize);
        for trial in 0..8 {
            let ctx = reference(&mut rng, 30_000);
            let rows = 2 + rng.below(7) as usize;
            let (variants, decomposed, mut reads) = rows_and_reads(&mut rng, &ctx, rows);
            let bam_path = temp_bam(&format!("counts{trial}"), 100_000, &mut reads, bam::CompressionLevel::Fastest);
            let mut padded = ctx.clone();
            padded.extend(reference(&mut rng, 70_000));
            let two = reference(&mut rng, 1_000);
            let fasta_path = temp_fasta_of(&format!("counts{trial}"), &[("1", &padded), ("2", &two)]);
            let fasta = crate::normalize::fasta::CachedFasta::open(fasta_path.to_str().unwrap()).expect("the FASTA");
            let cram_path = std::env::temp_dir().join(format!("gbcms-order-counts{trial}-{}.cram", file_tag()));
            write_as_given(&cram_path, &[("1", 100_000), ("2", 1_000)], Some("coordinate"), &reads, Some(&fasta_path), bam::CompressionLevel::Fastest);
            assert!(indexed(&cram_path));
            assert_eq!(order::check_order_prefix(bam_path.to_str().unwrap(), None), Ok(()), "check (c), BAM");
            assert_eq!(order::check_order_prefix(cram_path.to_str().unwrap(), fasta_path.to_str()), Ok(()), "check (c), CRAM");
            let header = bam::IndexedReader::from_path(&bam_path).expect("the BAM").header().clone();
            let (sw, hmm) = (AlignmentBackend::SmithWaterman, AlignmentBackend::pairhmm_default());
            let calls: [(judge::ReadJudge, &str, &AlignmentBackend); 3] =
                [(judge::ReadJudge::Rules, "dna", &sw), (judge::ReadJudge::Haplotype, "dna", &hmm), (judge::ReadJudge::Rules, "rna", &hmm)];
            for (window, cap) in [(1_i64, 1_usize), (100, 3), (10_000, 200), (10_000, 2)] {
                for bin in &build_genomic_bins(&variants, &header, window, cap) {
                    let call = calls[rng.below(3) as usize];
                    let flags = (rng.chance(1, 2), rng.chance(1, 2));
                    for (path, reference) in [(&bam_path, None), (&cram_path, Some(fasta_path.as_path()))] {
                        let count = || bin_count(path, reference, bin, BinFetch::Whole, &variants, &decomposed, call, flags, Some(&fasta)).expect("the bin's counts");
                        let before = unchecked(count);
                        assert_eq!(count(), before, "bin [{}, {}) {:?} {}", bin.start, bin.end, call.0, path.display());
                        rows_seen += before.0.len();
                        cram_rows += if reference.is_some() { before.0.len() } else { 0 };
                    }
                }
            }
            remove_bam(&bam_path);
            remove_with_index(&[&cram_path, &fasta_path]);
        }
        assert!(rows_seen > 150 && cram_rows > 75, "{rows_seen} rows, {cram_rows} from CRAMs");
    }

    #[test]
    fn the_check_at_open_reads_a_short_file_to_its_end_and_the_first_records_of_a_long_one() {
        let mut rng = Lcg::new(0x5eed_0a75);
        let dir = std::env::temp_dir();
        let tag = file_tag();
        let read_at = |name: String, tid: i32, pos: i64| {
            let mut rec = Record::new();
            rec.set(name.as_bytes(), Some(&CigarString(vec![Cigar::Match(50)])), &[b'C'; 50], &[30; 50]);
            rec.set_tid(tid);
            rec.set_pos(pos);
            rec.set_mtid(-1);
            rec.set_mpos(-1);
            rec.set_flags(if tid < 0 { 0x4 } else { 0 });
            rec
        };
        let sorted = |n: usize, rng: &mut Lcg| -> Vec<Record> {
            let mut starts: Vec<i64> = (0..n).map(|_| rng.below(900_000) as i64).collect();
            starts.sort_unstable();
            starts.iter().enumerate().map(|(i, &p)| read_at(format!("r{i}"), 0, p)).collect()
        };
        let check = |recs: &[Record], what: &str| {
            let path = dir.join(format!("gbcms-order-short-{what}-{tag}.bam"));
            write_as_given(&path, &[("1", 1_000_000), ("2", 1_000)], None, recs, None, bam::CompressionLevel::Fastest);
            let out = order::check_order_prefix(path.to_str().unwrap(), None);
            remove_with_index(&[&path]);
            out
        };
        // fewer than 10,000 records: read to the end
        let mut short = sorted(500, &mut rng);
        assert_eq!(check(&short, "sorted"), Ok(()));
        let last = short[499].pos();
        let before = short[498].pos();
        short[499].set_pos(before - 1);
        let fell = short[499].pos();
        assert_eq!(
            check(&short, "last-falls"),
            Err(OutOfOrder::Falls { contig: "1".into(), before: short[498].pos(), after: fell, region: None }),
            "the last of 500 records"
        );
        short[499].set_pos(last);
        // unplaced records only; and after the placed ones
        let unplaced: Vec<Record> = (0..100).map(|i| read_at(format!("u{i}"), -1, -1)).collect();
        assert_eq!(check(&unplaced, "unplaced"), Ok(()));
        let mut then_placed = short.clone();
        then_placed.extend(unplaced.iter().cloned());
        assert_eq!(check(&then_placed, "unplaced-last"), Ok(()));
        then_placed.push(read_at("late".into(), 1, 5));
        assert_eq!(check(&then_placed, "placed-after"), Err(OutOfOrder::AfterUnplaced { contig: "2".into(), at: 5, record: 600 }));
        // a contig in two blocks
        let mut split = short.clone();
        split.insert(250, read_at("other".into(), 1, 7));
        assert_eq!(
            check(&split, "split"),
            Err(OutOfOrder::Split { contig: "1".into(), at: short[250].pos(), other: "2".into(), other_at: 7 })
        );
        // 12,000 records: disorder past the first 10,000 is not read; within them it is
        let mut long = sorted(12_000, &mut rng);
        let (a, b) = (long[11_000].pos(), long[11_200].pos());
        assert!(a < b);
        long[11_000].set_pos(b);
        long[11_200].set_pos(a);
        assert_eq!(check(&long, "late-swap"), Ok(()), "past the prefix");
        let (a, b) = (long[5_000].pos(), long[5_200].pos());
        long[5_000].set_pos(b);
        long[5_200].set_pos(a);
        assert!(matches!(check(&long, "early-swap"), Err(OutOfOrder::Falls { region: None, .. })));
    }

    #[test]
    fn the_check_at_open_reads_a_crams_first_records_with_no_reference_given() {
        // Only the contig, the position and the flags are decoded, so check (c) gives the same
        // result with the reference and without it. (These test CRAMs hold their reference:
        // rust-htslib writes the header before it takes the reference, so htslib embeds it. So
        // this test does not show that (c) loads no outside reference; the engine always gives
        // (c) the run's reference.)
        let mut rng = Lcg::new(0x5eed_0a76);
        let ctx = reference(&mut rng, 20_000);
        let fasta = temp_fasta_of("cram-noref", &[("1", &ctx)]);
        let mut recs: Vec<Record> = (0..800)
            .map(|i| {
                let p = 10 * i as usize;
                let mut rec = Record::new();
                rec.set(format!("c{i}").as_bytes(), Some(&CigarString(vec![Cigar::Match(100)])), &ctx[p..p + 100], &[30; 100]);
                rec.set_pos(p as i64);
                rec.set_tid(0);
                rec.set_flags(0);
                rec
            })
            .collect();
        let path = std::env::temp_dir().join(format!("gbcms-order-cram-noref-{}.cram", file_tag()));
        let fa = fasta.to_str().unwrap().to_string();
        write_as_given(&path, &[("1", 20_000)], Some("coordinate"), &recs, Some(&fasta), bam::CompressionLevel::Fastest);
        let p = path.to_str().unwrap().to_string();
        assert_eq!(order::check_order_prefix(&p, Some(&fa)), Ok(()));
        assert_eq!(order::check_order_prefix(&p, None), Ok(()));
        let r = recs.remove(600);
        recs.insert(300, r);
        write_as_given(&path, &[("1", 20_000)], Some("coordinate"), &recs, Some(&fasta), bam::CompressionLevel::Fastest);
        let want = Err(OutOfOrder::Falls { contig: "1".into(), before: 6_000, after: 3_000, region: None });
        assert_eq!(order::check_order_prefix(&p, Some(&fa)), want);
        assert_eq!(order::check_order_prefix(&p, None), want);
        remove_with_index(&[&path, &fasta]);
    }

    #[test]
    fn a_truncated_bam_gives_todays_error_and_todays_records_with_the_checks() {
        // A sorted BAM of 3,000 reads cut in the middle of a block, read through the whole file's
        // index, with SNV rows every 5 kb. Check (c) stops at the first record that it cannot read,
        // and passes. Every fetch, and every bin's counts (read whole and by its regions), give with
        // the checks what they give without them: the same records, or the same error. The wide read gives no error past a
        // region's end, where the region's own fetch never reads: it opens the file again.
        let mut rng = Lcg::new(0x5eed_0a77);
        let ctx = reference(&mut rng, 62_000);
        let mut starts: Vec<usize> = (0..3_000).map(|_| rng.below(60_000) as usize).collect();
        starts.sort_unstable();
        let mut reads: Vec<Record> = starts.iter().enumerate().map(|(i, &p)| plain_read(&format!("r{i}"), &ctx, p, 100, &[], 60)).collect();
        let variants: Vec<Variant> = (0..12usize)
            .map(|k| {
                let at = 2_000 + 5_000 * k;
                let alt = if ctx[at] == b'A' { "C" } else { "A" };
                build_variant(at as i64, std::str::from_utf8(&ctx[at..at + 1]).unwrap(), alt)
            })
            .collect();
        let decomposed = vec![None; variants.len()];
        let path = temp_bam("cut", 100_000, &mut reads, bam::CompressionLevel::Fastest);
        let bytes = std::fs::read(&path).unwrap();
        std::fs::write(&path, &bytes[..bytes.len() * 3 / 5]).unwrap();
        assert_eq!(order::check_order_prefix(path.to_str().unwrap(), None), Ok(()), "check (c) stops at the cut and passes");
        // htslib keeps a read error on the reader, so each fetch gets a reader of its own. After the
        // fetch, the same reader reads a sound region at the file's start: what the next bin on that
        // thread would meet. Where that read gives records, they are a fresh reader's records.
        order::reads_on_this_thread(path.to_str().unwrap(), None);
        let outcome = |r: Result<Vec<Record>>| r.map_err(|e| format!("{e:#}"));
        let sound_region = |bam: &mut bam::IndexedReader| {
            let mut got = Vec::new();
            outcome(unchecked(|| order::read_fetch(bam, 0, (0, 2_000), &mut |r| got.push(r))).map(|()| got))
        };
        let fresh = sound_region(&mut bam::IndexedReader::from_path(&path).expect("the BAM")).expect("a sound region");
        assert!(!fresh.is_empty());
        let (mut errors, mut fine, mut reader_failing) = (0usize, 0usize, 0usize);
        for _ in 0..400 {
            let lo = rng.below(61_000) as i64;
            let widest = if rng.chance(1, 2) { 100 } else { 3_000 };
            let hi = lo + 1 + rng.below(widest) as i64;
            let by = |checked: bool| {
                let mut bam = bam::IndexedReader::from_path(&path).expect("the BAM");
                let mut got = Vec::new();
                let mut fetch = || order::read_fetch(&mut bam, 0, (lo, hi), &mut |r| got.push(r));
                let first = if checked { fetch() } else { unchecked(fetch) };
                let first = outcome(first.map(|()| got));
                (first, sound_region(&mut bam))
            };
            let before = by(false);
            assert_eq!(by(true), before, "[{lo}, {hi})");
            if let Ok(then) = &before.1 {
                assert_eq!(then, &fresh, "the next fetch after [{lo}, {hi})");
            }
            errors += usize::from(before.0.is_err());
            fine += usize::from(before.0.is_ok());
            reader_failing += usize::from(before.0.is_ok() && before.1.is_err());
        }
        let bam = bam::IndexedReader::from_path(&path).expect("the BAM");
        let header = bam.header().clone();
        let call = (judge::ReadJudge::Rules, "dna", &AlignmentBackend::SmithWaterman);
        // Each bin read whole and by its regions: with the checks as without them. Where the whole
        // bin reads, its regions give its counts; where it meets the cut, its regions meet it too,
        // or, where the cut lies past every region of the bin, they count the bin (`spared`).
        let (mut bin_errors, mut bins_counted, mut spared) = (0, 0, 0);
        for (window, cap) in [(1_i64, 1_usize), (10_000, 200)] {
            for bin in &build_genomic_bins(&variants, &header, window, cap) {
                let count = |fetch| bin_count(&path, None, bin, fetch, &variants, &decomposed, call, (false, true), None).map_err(|e| format!("{e:#}"));
                let before = unchecked(|| count(BinFetch::Whole));
                assert_eq!(count(BinFetch::Whole), before, "bin [{}, {})", bin.start, bin.end);
                let by_regions = unchecked(|| count(BinFetch::Regions));
                assert_eq!(count(BinFetch::Regions), by_regions, "bin [{}, {}) by regions", bin.start, bin.end);
                if before.is_ok() {
                    assert_eq!(by_regions, before, "bin [{}, {}): by regions against read whole", bin.start, bin.end);
                }
                bin_errors += usize::from(before.is_err());
                bins_counted += usize::from(before.is_ok());
                spared += usize::from(before.is_err() && by_regions.is_ok());
            }
        }
        eprintln!("DETECTION truncated BAM: {fine} fetches read ({reader_failing} of them left the reader failing), {errors} gave the read error; {bins_counted} bins counted, {bin_errors} gave the error ({spared} of them counted by regions): the same with the checks");
        assert!(errors > 10 && fine > 10 && bin_errors > 0 && bins_counted > 0, "{errors} errors, {fine} read, {bin_errors} bins failed, {bins_counted} counted");
        remove_bam(&path);
    }

    #[test]
    fn a_queryname_header_over_records_in_position_order_counts_as_before() {
        // `SO:queryname` with its records in position order, indexed by htslib (it reads the
        // records, not the header): check (c) passes, and every bin counts the same with the checks
        // as without them.
        let mut rng = Lcg::new(0x5eed_0a78);
        let ctx = reference(&mut rng, 30_000);
        let (variants, decomposed, mut reads) = rows_and_reads(&mut rng, &ctx, 4);
        reads.sort_by_key(Record::pos);
        let path = std::env::temp_dir().join(format!("gbcms-order-qname-{}.bam", file_tag()));
        write_as_given(&path, &[("1", 100_000), ("2", 1_000)], Some("queryname"), &reads, None, bam::CompressionLevel::Fastest);
        assert!(indexed(&path));
        assert_eq!(order::check_order_prefix(path.to_str().unwrap(), None), Ok(()));
        let header = bam::IndexedReader::from_path(&path).expect("the BAM").header().clone();
        let call = (judge::ReadJudge::Rules, "dna", &AlignmentBackend::SmithWaterman);
        let mut rows = 0;
        for bin in &build_genomic_bins(&variants, &header, BIN_WINDOW, BIN_MAX_VARIANTS) {
            let count = || bin_count(&path, None, bin, BinFetch::Whole, &variants, &decomposed, call, (false, true), None).expect("counts");
            let before = unchecked(count);
            assert_eq!(count(), before);
            rows += before.0.len();
        }
        assert_eq!(rows, 4);
        remove_with_index(&[&path]);
    }

    /// The wide read's steps for the tests at small steps: its first read reaches 4 kb past the
    /// region's end, its second 16 kb, its third the contig's end.
    const SMALL_STEPS: &[i64] = &[4_000, 16_000];

    /// No steps: the wide read reads to the contig's end at once.
    const TO_THE_END: &[i64] = &[];

    /// What a fetch of `region` on contig 0 gives at `steps`: the names of the records that it
    /// hands on, or (`Err`) the order error; and how many reads the wide read made.
    fn fetched_at(bam: &mut bam::IndexedReader, region: (i64, i64), steps: &'static [i64]) -> (Result<Vec<Vec<u8>>, ()>, usize) {
        order::WIDE_READS_FOR_TESTS.with(|n| n.set(0));
        let mut got = Vec::new();
        let out = order::with_steps_for_tests(steps, || order::read_fetch(bam, 0, region, &mut |r| got.push(r.qname().to_vec())));
        let reads = order::WIDE_READS_FOR_TESTS.with(std::cell::Cell::get);
        (if order_error(&out) { Err(()) } else { Ok(got) }, reads)
    }

    /// What the region's own fetch of `region` on contig 0 hands on, by name, with no check.
    fn own_fetch(bam: &mut bam::IndexedReader, region: (i64, i64)) -> Vec<Vec<u8>> {
        let mut got = Vec::new();
        unchecked(|| order::read_fetch(bam, 0, region, &mut |r| got.push(r.qname().to_vec()))).expect("the fetch");
        got
    }

    /// Whether `part` lies in `whole` in the same order (a subsequence).
    fn among(part: &[Vec<u8>], whole: &[Vec<u8>]) -> bool {
        let mut rest = whole.iter();
        part.iter().all(|p| rest.any(|w| w == p))
    }

    /// A read of 100 bases named `q<i>` (names of one width) at `pos` on contig 0.
    fn read_at(i: usize, pos: i64) -> Record {
        let mut rec = Record::new();
        rec.set(format!("q{i:06}").as_bytes(), Some(&CigarString(vec![Cigar::Match(100)])), &[b'A'; 100], &[30; 100]);
        rec.set_pos(pos);
        rec.set_tid(0);
        rec.set_mapq(60);
        rec.set_flags(0);
        rec
    }

    #[test]
    fn the_wide_read_reads_further_only_where_its_first_read_holds_64_records_or_fewer_past_the_region() {
        // A sorted BAM on a 1 Mb contig: 30 reads that start in the region [10,000, 10,100); `n`
        // reads that start in the 4 kb past its end; where `far`, 100 reads 10-14 kb past its end;
        // then a read every 50 kb to the contig's end. At small steps the first read holds the `n`
        // records past the region. With 65 it is enough. With 64 the second read runs; it holds
        // more than 64 where `far`, and where not, the third read runs, to the contig's end. Each
        // time the fetch hands on the region's own records, and a read to the contig's end reads
        // once.
        let region = (10_000i64, 10_100i64);
        for (n, far, reads) in [(65usize, false, 1usize), (65, true, 1), (64, true, 2), (64, false, 3), (0, false, 3)] {
            let mut recs: Vec<Record> = (0..30).map(|k| read_at(k, region.0 + 3 * k as i64)).collect();
            recs.extend((0..n).map(|k| read_at(100 + k, region.1 + 50 * k as i64)));
            if far {
                recs.extend((0..100).map(|k| read_at(200 + k, region.1 + 10_000 + 40 * k as i64)));
            }
            recs.extend((0..18).map(|k| read_at(300 + k, 100_000 + 50_000 * k as i64)));
            let path = temp_bam(&format!("steps-{n}-{far}"), 1_000_000, &mut recs, bam::CompressionLevel::Fastest);
            let mut bam = bam::IndexedReader::from_path(&path).expect("the BAM");
            let own = own_fetch(&mut bam, region);
            assert_eq!(own.len(), 30);
            assert_eq!(fetched_at(&mut bam, region, SMALL_STEPS), (Ok(own.clone()), reads), "{n} past, far {far}");
            assert_eq!(fetched_at(&mut bam, region, TO_THE_END), (Ok(own), 1), "{n} past, far {far}");
            drop(bam);
            remove_bam(&path);
        }
    }

    #[test]
    fn a_damaged_block_that_only_the_wide_reads_second_step_reaches_leaves_the_bin_and_the_reader_as_before() {
        // A sorted BAM on a 1 Mb contig: 30 reads in the region [10,000, 10,100), 10 reads in the
        // 4 kb past its end, then 120 reads of 1,000 bases from 15 kb on, about 40 to a BGZF block.
        // The file is cut inside the first block that holds none of the first 40 reads. At small
        // steps the first read sees 10 records past the region, so the second read runs; it cannot
        // read a record in the cut block, 64 records past the region or fewer. The fetch hands on
        // the region's own records, with no error. The reader that met the damage then reads as a
        // fresh reader, where a reader that keeps the damage fails every later fetch.
        let region = (10_000i64, 10_100i64);
        let long_at = |i: usize, pos: i64| {
            let mut rec = Record::new();
            rec.set(format!("q{i:06}").as_bytes(), Some(&CigarString(vec![Cigar::Match(1_000)])), &[b'A'; 1_000], &[30; 1_000]);
            rec.set_pos(pos);
            rec.set_tid(0);
            rec.set_mapq(60);
            rec.set_flags(0);
            rec
        };
        let mut recs: Vec<Record> = (0..30).map(|k| read_at(k, region.0 + 3 * k as i64)).collect();
        recs.extend((0..10).map(|k| read_at(100 + k, region.1 + 50 * k as i64)));
        recs.extend((0..120).map(|k| long_at(200 + k, 15_000 + 50 * k as i64)));
        let path = temp_bam("damage-further", 1_000_000, &mut recs, bam::CompressionLevel::Fastest);
        // The virtual offset at which each record starts, in file order; the first long read is
        // record 40.
        let starts: Vec<i64> = {
            let mut reader = bam::Reader::from_path(&path).expect("the BAM");
            let (mut rec, mut at) = (Record::new(), Vec::new());
            loop {
                let offset = reader.tell();
                match reader.read(&mut rec) {
                    Some(Ok(())) => at.push(offset),
                    None => break,
                    Some(Err(e)) => panic!("{e}"),
                }
            }
            at
        };
        assert_eq!(starts.len(), 160);
        let block_of = |i: usize| starts[i] >> 16;
        let first_cut = (41..starts.len()).find(|&i| block_of(i) > block_of(40)).expect("a later block");
        assert!(first_cut >= 42 && first_cut - 40 <= 54, "record {first_cut} starts the cut block: the first long read whole, the cut 64 records past the region or fewer");
        // The cut keeps the block's 18-byte header and 2 bytes of its data.
        let bytes = std::fs::read(&path).unwrap();
        let cut = block_of(first_cut) as usize + 20;
        assert!(cut < bytes.len());
        std::fs::write(&path, &bytes[..cut]).unwrap();
        order::reads_on_this_thread(path.to_str().unwrap(), None);
        let fresh = |region| own_fetch(&mut bam::IndexedReader::from_path(&path).expect("the BAM"), region);
        let own = fresh(region);
        assert_eq!(own.len(), 30);
        let mut bam = bam::IndexedReader::from_path(&path).expect("the BAM");
        order::WIDE_READS_FOR_TESTS.with(|n| n.set(0));
        let mut got = Vec::new();
        let out = order::with_steps_for_tests(SMALL_STEPS, || order::read_fetch(&mut bam, 0, region, &mut |r| got.push(r.qname().to_vec())));
        let reads = order::WIDE_READS_FOR_TESTS.with(std::cell::Cell::get);
        assert_eq!((out.map_err(|e| format!("{e:#}")), got, reads), (Ok(()), own, 2), "the bin's own records, no error, and two reads");
        for next in [region, (region.1, region.1 + 1_000)] {
            let mut got = Vec::new();
            let then = unchecked(|| order::read_fetch(&mut bam, 0, next, &mut |r| got.push(r.qname().to_vec())));
            assert_eq!(then.map(|()| got).map_err(|e| format!("{e:#}")), Ok(fresh(next)), "the next fetch, [{}, {})", next.0, next.1);
        }
        let mut kept = bam::IndexedReader::from_path(&path).expect("the BAM");
        let mut seen = 0usize;
        assert!(unchecked(|| order::read_fetch(&mut kept, 0, (region.0, region.1 + 16_000), &mut |_| seen += 1)).is_err(), "the damage gives a read error");
        assert!(unchecked(|| order::read_fetch(&mut kept, 0, region, &mut |_| seen += 1)).is_err(), "htslib keeps the error on the reader");
        drop((bam, kept));
        remove_bam(&path);
    }

    #[test]
    fn the_wide_read_goes_to_the_contig_end_at_once_where_its_first_step_reaches_it() {
        // A sorted BAM with reads every 500 bases on the last 20 kb of a 100 kb contig, so a few
        // records lie past each region. Where the region's end plus the first step (4 kb) is the
        // contig's end or past it, the wide read reads once, to the contig's end. One base short of
        // it, it reads again, once, to the contig's end. A region that ends at the contig's end has
        // no wide read. Each fetch hands on the region's own records.
        let len = 100_000i64;
        let mut recs: Vec<Record> = (0..40).map(|k| read_at(k, 80_000 + 500 * k as i64)).collect();
        let path = temp_bam("contig-end", len, &mut recs, bam::CompressionLevel::Fastest);
        let mut bam = bam::IndexedReader::from_path(&path).expect("the BAM");
        for (hi, reads) in [(len - 4_001, 2usize), (len - 4_000, 1), (len - 3_999, 1), (len, 0)] {
            let region = (hi - 2_000, hi);
            let own = own_fetch(&mut bam, region);
            assert!(!own.is_empty());
            assert_eq!(fetched_at(&mut bam, region, SMALL_STEPS), (Ok(own), reads), "region end {hi}");
        }
        drop(bam);
        remove_bam(&path);
    }

    #[test]
    fn at_small_steps_every_fetch_hands_on_and_stops_as_the_read_to_the_contig_end() {
        // Files out of order in four ways (two starts swapped, near or far apart; one record moved
        // late or early, by up to 40 or 2,000 records), with a read every 100 or 2,000 bases on
        // average, each read through its sorted twin's index (uncompressed blocks, records of one
        // size). Eight fetches per file, around the moved records and anywhere. At steps of 1 kb
        // and 4 kb, of 4 kb and 16 kb, and of 16 kb alone, each fetch stops where the read to the contig's end
        // stops. Where neither stops, the records it hands on hold the region's own records and
        // lie among those that the read to the contig's end hands on (it can hand on fewer: a
        // record that the stale index puts past a step's end). On the sorted twin, each gives the
        // region's own records.
        let mut rng = Lcg::new(0x5eed_0a79);
        let dir = std::env::temp_dir();
        let tag = file_tag();
        let n = 1_500usize;
        let (mut fetches, mut stopped, mut further, mut fewer) = (0usize, 0usize, 0usize, 0usize);
        for (kind, spacing, far) in [(0u8, 100u64, false), (0, 2_000, true), (1, 100, true), (1, 2_000, false), (2, 100, false), (2, 2_000, true), (3, 100, true), (3, 2_000, false)] {
            let span = spacing * n as u64;
            let len = span as i64 + 50_000;
            for trial in 0..20 {
                let mut starts: Vec<i64> = (0..n).map(|_| rng.below(span) as i64).collect();
                starts.sort_unstable();
                let mut recs: Vec<Record> = starts.iter().enumerate().map(|(i, &p)| read_at(i, p)).collect();
                let sorted = dir.join(format!("gbcms-order-w2-a-{kind}-{spacing}-{trial}-{tag}.bam"));
                write_as_given(&sorted, &[("1", len)], Some("coordinate"), &recs, None, bam::CompressionLevel::Uncompressed);
                assert!(indexed(&sorted));
                let reach = if far { 2_000 } else { 40 };
                let i = rng.below((n - 1) as u64) as usize;
                let j = (i + 1 + rng.below(reach) as usize).min(n - 1);
                let (pi, pj) = (recs[i].pos(), recs[j].pos());
                match kind {
                    0 => {
                        recs[i].set_pos(pj);
                        recs[j].set_pos(pi);
                    }
                    1 => recs[i..=j].rotate_left(1),
                    2 => recs[i..=j].rotate_right(1),
                    _ => {
                        recs[i].set_pos(pj);
                        recs[j].set_pos(pi);
                        let k = rng.below((n - 1) as u64) as usize;
                        recs[k..=(k + 1 + rng.below(reach) as usize).min(n - 1)].rotate_right(1);
                    }
                }
                let path = dir.join(format!("gbcms-order-w2-b-{kind}-{spacing}-{trial}-{tag}.bam"));
                write_as_given(&path, &[("1", len)], Some("coordinate"), &recs, None, bam::CompressionLevel::Uncompressed);
                assert_eq!(std::fs::metadata(&path).unwrap().len(), std::fs::metadata(&sorted).unwrap().len(), "one layout");
                std::fs::copy(format!("{}.bai", sorted.display()), format!("{}.bai", path.display())).expect("the index");
                let mut bam = bam::IndexedReader::from_path(&path).expect("the file");
                let mut twin = bam::IndexedReader::from_path(&sorted).expect("the sorted twin");
                for f in 0..8 {
                    let centre = match f % 4 {
                        0 => pi,
                        1 => pj,
                        2 => rng.below(span) as i64,
                        _ => starts[rng.below(n as u64) as usize],
                    };
                    let lo = (centre - rng.below(3_000) as i64).max(0);
                    let hi = (centre + 1 + rng.below(3_000) as i64).min(len);
                    let (whole, _) = fetched_at(&mut bam, (lo, hi), TO_THE_END);
                    let own = own_fetch(&mut bam, (lo, hi));
                    for steps in [&[1_000, 4_000][..], SMALL_STEPS, &[16_000]] {
                        let (got, reads) = fetched_at(&mut bam, (lo, hi), steps);
                        let at = format!("{kind} {spacing} trial {trial} [{lo}, {hi}) at {steps:?}");
                        assert_eq!(got.is_err(), whole.is_err(), "{at}");
                        if let (Ok(got), Ok(whole)) = (&got, &whole) {
                            assert!(among(&own, got) && among(got, whole), "{at}: {} own, {} handed on, {} to the end", own.len(), got.len(), whole.len());
                            fewer += usize::from(got != whole);
                        }
                        further += usize::from(reads > 1);
                    }
                    let own = own_fetch(&mut twin, (lo, hi));
                    for steps in [&[1_000, 4_000][..], SMALL_STEPS, &[16_000], TO_THE_END] {
                        assert_eq!(fetched_at(&mut twin, (lo, hi), steps).0, Ok(own.clone()), "the twin, [{lo}, {hi}) at {steps:?}");
                    }
                    fetches += 1;
                    stopped += usize::from(whole.is_err());
                }
                drop((bam, twin));
                remove_with_index(&[&sorted, &path]);
            }
        }
        eprintln!(
            "DETECTION small steps: {fetches} fetches, {stopped} stopped by the read to the contig's end, the same at small steps; \
             {further} reads at small steps read further; {fewer} handed on fewer records than the read to the contig's end"
        );
        assert!(stopped > 100 && further > 100, "{stopped} stopped, {further} read further");
    }

    #[test]
    fn at_small_steps_an_unsorted_bam_with_two_rows_apart_stops_where_it_was_counted_with_no_word() {
        order::with_steps_for_tests(SMALL_STEPS, an_unsorted_bam_with_two_rows_apart_stops_where_it_was_counted_with_no_word);
    }

    #[test]
    fn at_small_steps_an_unsorted_bam_with_two_reads_of_one_row_swapped_stops_before_the_row_is_counted() {
        order::with_steps_for_tests(SMALL_STEPS, an_unsorted_bam_with_two_reads_of_one_row_swapped_stops_before_the_row_is_counted);
    }

    #[test]
    fn at_small_steps_the_order_check_reads_the_records_that_the_read_filter_drops() {
        order::with_steps_for_tests(SMALL_STEPS, the_order_check_reads_the_records_that_the_read_filter_drops);
    }

    #[test]
    fn at_small_steps_sixty_bams_with_two_starts_swapped_stop_as_with_the_read_to_the_contig_end() {
        order::with_steps_for_tests(SMALL_STEPS, sixty_bams_with_two_starts_swapped_stop_by_whole_bins_save_where_the_stale_index_hides_the_moved_record);
    }

    #[test]
    fn at_small_steps_twenty_crams_with_a_read_moved_early_and_their_own_index_stop() {
        order::with_steps_for_tests(SMALL_STEPS, twenty_crams_with_a_read_moved_early_and_their_own_index_stop);
    }

    #[test]
    fn at_small_steps_the_reviews_probe_layouts_stop_and_their_sorted_twins_never_fire() {
        order::with_steps_for_tests(SMALL_STEPS, the_reviews_probe_layouts_stop_and_their_sorted_twins_never_fire);
    }

    #[test]
    fn at_small_steps_a_sorted_bam_or_cram_hands_on_the_same_records_with_the_checks_and_none_fires() {
        order::with_steps_for_tests(SMALL_STEPS, a_sorted_bam_or_cram_hands_on_the_same_records_with_the_checks_and_none_fires);
    }

    #[test]
    fn at_small_steps_a_sorted_cram_of_several_slices_hands_on_the_same_records_across_slice_ends_and_gaps() {
        order::with_steps_for_tests(SMALL_STEPS, a_sorted_cram_of_several_slices_hands_on_the_same_records_across_slice_ends_and_gaps);
    }

    #[test]
    fn at_small_steps_a_bins_counts_with_the_checks_are_its_counts_without_them_on_a_sorted_bam_or_cram() {
        order::with_steps_for_tests(SMALL_STEPS, a_bins_counts_with_the_checks_are_its_counts_without_them_on_a_sorted_bam_or_cram);
    }

    #[test]
    fn at_small_steps_a_truncated_bam_gives_todays_error_and_todays_records_with_the_checks() {
        order::with_steps_for_tests(SMALL_STEPS, a_truncated_bam_gives_todays_error_and_todays_records_with_the_checks);
    }

    #[test]
    fn at_small_steps_a_queryname_header_over_records_in_position_order_counts_as_before() {
        order::with_steps_for_tests(SMALL_STEPS, a_queryname_header_over_records_in_position_order_counts_as_before);
    }

    // ── A bin's fetch by regions ──
    //
    // A BAM's bin is read by the regions its rows read (`fetch_regions`), each region with the
    // sort-order checks (`read_regions`, `order::read_fetch`); a CRAM's bin whole. The files are
    // written with the helpers of the sort-order checks above (`temp_bam`, `bin_count`).

    #[test]
    fn a_bins_regions_give_the_records_of_the_whole_bin_meeting_them_once_and_in_order() {
        // Indexed BAMs of random records (no reference op, splices up to 50 kb over several
        // regions, deletions, clips, starts with ties, placed records flagged unmapped, some at
        // the contig's end) and random regions (none, one base, touching, 0 to 20 kb apart, at
        // position 0 and at the contig's end): the records the regions give, in order, are the
        // records the whole bin over them gives whose span (as htslib reads it) meets a region,
        // in the whole bin's order, each once; and no sort-order check fires.
        let mut rng = Lcg::new(0x5eed_0501);
        let len: i64 = 300_000;
        let (mut given, mut left_out, mut many) = (0usize, 0usize, 0usize);
        for trial in 0..10 {
            let n = 300 + rng.below(1_500) as usize;
            let mut starts: Vec<i64> = (0..n)
                .map(|_| if rng.chance(1, 30) { len - 1 - rng.below(2_000) as i64 } else { rng.below(len as u64 * 3 / 4) as i64 })
                .collect();
            starts.sort_unstable();
            for i in 1..n {
                if rng.chance(1, 6) {
                    starts[i] = starts[i - 1];
                }
            }
            let mut records: Vec<Record> = starts
                .iter()
                .enumerate()
                .map(|(i, &pos)| {
                    let cigar = random_cigar(&mut rng);
                    let mut rec = record(&mut rng, format!("q{i}").as_bytes(), cigar, pos);
                    // mapped on either strand, or placed but flagged unmapped
                    rec.set_flags(if rng.chance(1, 40) { 0x4 } else if rng.chance(1, 2) { 0x10 } else { 0 });
                    rec
                })
                .collect();
            let path = temp_bam(&format!("regions{trial}"), len, &mut records, bam::CompressionLevel::Fastest);
            let mut bam = bam::IndexedReader::from_path(&path).expect("the BAM");
            for _ in 0..40 {
                let regions = random_regions(&mut rng, len);
                let mut got = Vec::new();
                read_regions(&mut bam, 0, &regions, &mut |r| got.push(r)).expect("records, and no check fires on a sorted file");
                let Some((&(first, _), &(_, last))) = regions.first().zip(regions.last()) else {
                    assert!(got.is_empty());
                    continue;
                };
                // the bin over them: at or before the first, at or past the last
                let bin = GenomicBin {
                    tid: 0,
                    start: first - rng.below(first as u64 + 1).min(3_000) as i64,
                    end: (last + rng.below(3_000) as i64).min(len),
                    variant_indices: Vec::new(),
                };
                let mut whole = Vec::new();
                read_regions(&mut bam, bin.tid, &[(bin.start, bin.end)], &mut |r| whole.push(r)).expect("records");
                let meets = |r: &Record| {
                    let (s, e) = htslib_span(r);
                    regions.iter().any(|&(a, b)| e > a && b > s)
                };
                let wanted: Vec<Record> = whole.iter().filter(|r| meets(r)).cloned().collect();
                assert_eq!(got, wanted, "regions {regions:?}");
                given += got.len();
                left_out += whole.len() - wanted.len();
                many += usize::from(regions.len() > 2 && got.len() > 10);
            }
            drop(bam);
            remove_bam(&path);
        }
        assert!(given > 5_000 && left_out > 5_000 && many > 50, "{given} given, {left_out} left out, {many} with many regions");
    }


    /// [`rows_and_reads`] with rows of every kind on `ctx` (`prepared_row_at`, which writes repeats
    /// into `ctx`), some with a decomposed twin, and reads: each row's reads of both alleles around
    /// it (mates, clips, errors, MAPQ 0, a few of random shape), and reads of random shape anywhere
    /// (splices up to 50 kb), with no two fragments named alike.
    fn rows_of_every_kind_and_reads(rng: &mut Lcg, ctx: &mut [u8], rows: usize) -> (Vec<Variant>, Vec<Option<Variant>>, Vec<Record>) {
        let (mut variants, mut decomposed, mut reads) = (Vec::new(), Vec::new(), Vec::new());
        for k in 0..rows {
            let at = 1_000 + rng.below(ctx.len() as u64 - 2_200) as usize;
            let v = prepared_row_at(rng, ctx, at);
            let (r, a) = (v.ref_allele.as_bytes().to_vec(), v.alt_allele.as_bytes().to_vec());
            let lo = at - 350;
            let local = &ctx[lo..at + r.len() + 350];
            let n = 40 + rng.below(80) as usize;
            for mut rec in allele_reads(rng, local, at - lo, &r, &a, n) {
                rec.set_pos(rec.pos() + lo as i64);
                let name = [format!("r{k}.").as_bytes(), rec.qname()].concat();
                rec.set_qname(&name);
                if rng.chance(1, 3) {
                    pair(rng, &mut rec);
                }
                reads.push(rec);
            }
            decomposed.push(rng.chance(1, 4).then(|| prepared_row_at(rng, ctx, at)));
            variants.push(v);
        }
        for i in 0..300 {
            let pos = rng.below(ctx.len() as u64) as i64;
            let cigar = random_cigar(rng);
            let mut rec = record(rng, format!("b{i}").as_bytes(), cigar, pos);
            rec.set_flags(if rng.chance(1, 2) { 0x10 } else { 0 });
            if rng.chance(1, 2) {
                pair(rng, &mut rec);
            }
            reads.push(rec);
        }
        (variants, decomposed, reads)
    }


    #[test]
    fn a_bins_counts_from_its_regions_are_its_counts_from_the_whole_bin() {
        // Rows of every kind (SNVs, MNPs, indels, delins, deletions the junction judge reads), some
        // with a decomposed twin, with reads around each and reads of random shape anywhere; bins
        // of four geometries; the rules and the sequence judge, DNA and RNA, BAQ and mFSD on and
        // off: every field of every row, and the observations, are the same from the bin's regions
        // as from the whole bin. (A debug build also checks each rule's interval against the
        // regions.) The regions read fewer records than the whole bins.
        let mut rng = Lcg::new(0x5eed_0502);
        let (mut rows_seen, mut fewer, mut split) = (0usize, 0usize, 0usize);
        let (mut carrier_rows, mut junction_rows) = (0usize, 0usize);
        for trial in 0..8 {
            let mut ctx = reference(&mut rng, 30_000);
            let rows = 2 + rng.below(7) as usize;
            let (variants, decomposed, mut reads) = rows_of_every_kind_and_reads(&mut rng, &mut ctx, rows);
            let path = temp_bam(&format!("regions-counts{trial}"), 100_000, &mut reads, bam::CompressionLevel::Fastest);
            let fasta_path = temp_fasta(&format!("fetch{trial}"), &ctx);
            let fasta = crate::normalize::fasta::CachedFasta::open(fasta_path.to_str().unwrap()).expect("the FASTA");
            let header = bam::IndexedReader::from_path(&path).expect("the BAM").header().clone();
            let (sw, hmm) = (AlignmentBackend::SmithWaterman, AlignmentBackend::pairhmm_default());
            let calls: [(judge::ReadJudge, &str, &AlignmentBackend); 3] =
                [(judge::ReadJudge::Rules, "dna", &sw), (judge::ReadJudge::Haplotype, "dna", &hmm), (judge::ReadJudge::Rules, "rna", &hmm)];
            for (window, cap) in [(1_i64, 1_usize), (100, 3), (10_000, 200), (10_000, 2)] {
                for bin in &build_genomic_bins(&variants, &header, window, cap) {
                    let call = calls[rng.below(3) as usize];
                    let flags = (rng.chance(1, 2), rng.chance(1, 2));
                    let count = |fetch| bin_count(&path, None, bin, fetch, &variants, &decomposed, call, flags, Some(&fasta)).expect("the bin's counts");
                    let (narrow, whole) = (count(BinFetch::Regions), count(BinFetch::Whole));
                    assert_eq!((&narrow.0, &narrow.1), (&whole.0, &whole.1), "bin [{}, {}) {:?}", bin.start, bin.end, call.0);
                    assert!(narrow.2 .0.is_subset(&whole.2 .0) && narrow.2 .1.is_subset(&whole.2 .1));
                    rows_seen += narrow.0.len();
                    for row in &narrow.0 {
                        carrier_rows += usize::from(!row.contains("carrier_judged: 0,"));
                        junction_rows += usize::from(!row.contains("junction_judged: 0,"));
                    }
                    // records read by the regions against the whole bin's
                    let regions = fetch_regions(bin, &variants, &decomposed);
                    let mut bam = bam::IndexedReader::from_path(&path).expect("the BAM");
                    let (mut by_regions, mut by_bin) = (0usize, 0usize);
                    read_regions(&mut bam, bin.tid, &regions, &mut |_| by_regions += 1).expect("records");
                    read_regions(&mut bam, bin.tid, &[(bin.start, bin.end)], &mut |_| by_bin += 1).expect("records");
                    fewer += usize::from(by_regions < by_bin);
                    split += usize::from(regions.len() > 1);
                }
            }
            remove_bam(&path);
            std::fs::remove_file(&fasta_path).ok();
            std::fs::remove_file(fasta_path.with_extension("fa.fai")).ok();
        }
        assert!(rows_seen > 100 && fewer > 30 && split > 5, "{rows_seen} rows, {fewer} bins read fewer records, {split} in several regions");
        assert!(carrier_rows > 20 && junction_rows > 10, "{carrier_rows} rows the exact-carrier rule judged, {junction_rows} the junction judge");
    }


    #[test]
    fn a_bin_whose_regions_give_records_out_of_order_stops_with_the_order_error() {
        // Rows of every kind and their reads, in a BAM in which two reads of the first row's own,
        // 20 or more bases apart, swap their starts (out of the file's order); the file is read
        // through its sorted twin's index. Among the records that a region of the bin returns, a
        // start falls (check (d) sees it in the region's own records, or the wide read of a region
        // before it sees it): by the bin's regions and by the whole bin, the bin stops with the
        // order error before any row is counted.
        let mut rng = Lcg::new(0x5eed_0503);
        let mut ctx = reference(&mut rng, 12_000);
        let (variants, decomposed, mut reads) = rows_of_every_kind_and_reads(&mut rng, &mut ctx, 3);
        // two reads of the first row's own, 20 or more bases apart, in the sorted file's order
        reads.sort_by_key(Record::pos);
        let (x, y) = {
            let near: Vec<&Record> = reads.iter().filter(|r| r.qname().starts_with(b"r0.") && r.tid() == 0).collect();
            let later = near.iter().find(|r| r.pos() >= near[0].pos() + 20).expect("a later read");
            (near[0].qname().to_vec(), later.qname().to_vec())
        };
        let path = unsorted_through_a_usable_index("regions-order", &mut reads, &x, &y);
        let header = bam::IndexedReader::from_path(&path).expect("the BAM").header().clone();
        let bins = build_genomic_bins(&variants, &header, BIN_WINDOW, BIN_MAX_VARIANTS);
        let bin = bins.iter().find(|b| b.variant_indices.contains(&0)).expect("the first row's bin");
        let regions = fetch_regions(bin, &variants, &decomposed);
        let call = (judge::ReadJudge::Rules, "dna", &AlignmentBackend::SmithWaterman);
        for (fetch, read) in [(BinFetch::Regions, regions.clone()), (BinFetch::Whole, vec![(bin.start, bin.end)])] {
            match the_order_error(bin_count(&path, None, bin, fetch, &variants, &decomposed, call, (false, true), None)) {
                OutOfOrder::Falls { contig, before, after, region: Some(region) } => {
                    assert!(contig == "1" && after < before, "{fetch:?}: {contig} {before} {after}");
                    assert!(read.contains(&region), "{fetch:?}: {region:?} is not one of {read:?}");
                }
                other => panic!("{fetch:?}: {other}"),
            }
        }
        remove_bam(&path);
    }

    /// One SNV row at 1,000 on `ctx` with reads of both alleles around it, and `bad`: a read of
    /// `40M 5D 40M` at `bad_at` whose D is written as op code 9, which htslib reads (it takes no
    /// query or reference base) but rust-htslib cannot decode; unpaired, so the clip to the
    /// fragment does not decode it.
    fn row_with_a_corrupt_read(rng: &mut Lcg, ctx: &[u8], bad_at: Option<i64>) -> (Vec<Variant>, Vec<Record>) {
        let at = 1_000usize;
        let alt = if ctx[at] == b'A' { b"C" } else { b"A" };
        let mut v = build_variant(at as i64, std::str::from_utf8(&ctx[at..at + 1]).unwrap(), std::str::from_utf8(alt).unwrap());
        v.event_ref = Some((400, String::from_utf8(ctx[400..1_600].to_vec()).unwrap()));
        let mut reads: Vec<Record> = allele_reads(rng, &ctx[600..1_400], 400, &ctx[at..at + 1], alt, 80)
            .into_iter()
            .map(|mut r| {
                r.set_pos(r.pos() + 600);
                r
            })
            .collect();
        if let Some(pos) = bad_at {
            let mut bad = record(rng, b"bad", vec![Cigar::Match(40), Cigar::Del(5), Cigar::Match(40)], pos);
            bad.set_flags(0);
            set_op(&mut bad, 1, 9);
            reads.push(bad);
        }
        (vec![v], reads)
    }

    #[test]
    fn a_corrupt_read_outside_every_rows_reach_no_longer_stops_the_run() {
        // A read whose CIGAR holds op code 9 lies in the bin, 5 kb past the row's reach: read whole,
        // the bin stops at it (rust-htslib's panic, where develop stops); by regions it is never
        // handed on (the region's wide read can read past the region as a check, its start alone,
        // never its CIGAR), and the row's counts are those of the same BAM without it.
        let mut rng = Lcg::new(0x5eed_0504);
        let ctx = reference(&mut rng, 20_000);
        let (variants, mut reads) = row_with_a_corrupt_read(&mut rng, &ctx, Some(6_000));
        let path = temp_bam("corrupt-out", 100_000, &mut reads, bam::CompressionLevel::Fastest);
        let mut clean_reads: Vec<Record> = reads.iter().filter(|r| r.qname() != b"bad").cloned().collect();
        let clean = temp_bam("corrupt-none", 100_000, &mut clean_reads, bam::CompressionLevel::Fastest);
        let header = bam::IndexedReader::from_path(&path).expect("the BAM").header().clone();
        let bins = build_genomic_bins(&variants, &header, BIN_WINDOW, BIN_MAX_VARIANTS);
        assert_eq!(bins.len(), 1);
        let bin = &bins[0];
        assert!(bin.start < 6_000 && 6_085 < bin.end, "the read lies in the bin [{}, {})", bin.start, bin.end);
        let decomposed = vec![None];
        let call = (judge::ReadJudge::Rules, "dna", &AlignmentBackend::SmithWaterman);
        let count = |path: &std::path::Path, fetch| bin_count(path, None, bin, fetch, &variants, &decomposed, call, (false, true), None).expect("the bin's counts");
        let (_, file, _) = stopped(|| count(&path, BinFetch::Whole)).expect_err("read whole, the bin stops at the read");
        assert!(file.ends_with("bam/record.rs"), "stopped in {file}");
        let by_regions = stopped(|| count(&path, BinFetch::Regions)).expect("by regions, the read is never handed on");
        let without = count(&clean, BinFetch::Whole);
        assert_eq!((&by_regions.0, &by_regions.1), (&without.0, &without.1));
        assert!(by_regions.0[0].contains("ad: ") && !by_regions.0[0].contains("dp: 0,"), "{:?}", by_regions.0);
        remove_bam(&path);
        remove_bam(&clean);
    }

    #[test]
    fn a_corrupt_read_inside_a_rows_reach_still_stops_the_run_as_before() {
        // The same read over the row's base: by regions the bin stops at it with the error, the file
        // and the line it stops with read whole.
        let mut rng = Lcg::new(0x5eed_0505);
        let ctx = reference(&mut rng, 20_000);
        let (variants, mut reads) = row_with_a_corrupt_read(&mut rng, &ctx, Some(960));
        let path = temp_bam("corrupt-in", 100_000, &mut reads, bam::CompressionLevel::Fastest);
        let header = bam::IndexedReader::from_path(&path).expect("the BAM").header().clone();
        let bin = &build_genomic_bins(&variants, &header, BIN_WINDOW, BIN_MAX_VARIANTS)[0];
        let decomposed = vec![None];
        let call = (judge::ReadJudge::Rules, "dna", &AlignmentBackend::SmithWaterman);
        let count = |fetch| bin_count(&path, None, bin, fetch, &variants, &decomposed, call, (false, true), None).expect("the bin's counts");
        let whole = stopped(|| count(BinFetch::Whole)).expect_err("read whole, the bin stops");
        let by_regions = stopped(|| count(BinFetch::Regions)).expect_err("by regions, the bin stops too");
        assert_eq!(by_regions, whole);
        assert!(whole.1.ends_with("bam/record.rs"), "stopped in {}", whole.1);
        remove_bam(&path);
    }

    #[test]
    fn a_bam_is_read_by_regions_and_a_cram_whole() {
        // The choice is htslib's test of the file's first block (BGZF or not), not its name: a BAM
        // and a CRAM of the same reads, each also under the other's name, and a missing file.
        let mut rng = Lcg::new(0x5eed_0506);
        let ctx = reference(&mut rng, 5_000);
        let fasta = temp_fasta("format", &ctx);
        let (_, mut reads) = row_with_a_corrupt_read(&mut rng, &ctx, None);
        reads.sort_by_key(Record::pos);
        let dir = std::env::temp_dir();
        let tag = std::process::id();
        let (bam_path, cram_path) = (dir.join(format!("gbcms-format-{tag}.bam")), dir.join(format!("gbcms-format-{tag}.cram")));
        let mut header = bam::Header::new();
        let mut sq = bam::header::HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", "1");
        sq.push_tag(b"LN", ctx.len());
        header.push_record(&sq);
        for (path, format) in [(&bam_path, bam::Format::Bam), (&cram_path, bam::Format::Cram)] {
            let mut writer = bam::Writer::from_path(path, &header, format).expect("a writer");
            writer.set_reference(&fasta).expect("the reference");
            for r in &reads {
                writer.write(r).expect("a record written");
            }
        }
        let fetch_of = |p: &std::path::Path| BinFetch::for_file(p.to_str().unwrap());
        assert_eq!(fetch_of(&bam_path), BinFetch::Regions);
        assert_eq!(fetch_of(&cram_path), BinFetch::Whole);
        // named as the other
        let (bam_as_cram, cram_as_bam) = (dir.join(format!("gbcms-format-bam-{tag}.cram")), dir.join(format!("gbcms-format-cram-{tag}.bam")));
        std::fs::copy(&bam_path, &bam_as_cram).expect("a copy");
        std::fs::copy(&cram_path, &cram_as_bam).expect("a copy");
        assert_eq!(fetch_of(&bam_as_cram), BinFetch::Regions);
        assert_eq!(fetch_of(&cram_as_bam), BinFetch::Whole);
        assert_eq!(fetch_of(&dir.join(format!("gbcms-format-missing-{tag}.bam"))), BinFetch::Whole);
        for p in [&bam_path, &cram_path, &bam_as_cram, &cram_as_bam, &fasta] {
            std::fs::remove_file(p).ok();
        }
        std::fs::remove_file(fasta.with_extension("fa.fai")).ok();
    }

    // ── Each piece of a row's reach, at the level of the counts ──
    //
    // Each test below builds one row and its reads, among them zone reads (named `z...`) that
    // meet, of the intervals the row's rules read (`rule_intervals`), only the ones it targets,
    // and asserts: the bin's counts by regions are its counts read whole, and without the zone
    // reads a counted field changes. A reach without the targeted interval does not fetch the
    // zone reads, so it fails the first assertion in any build (the debug assertion in
    // `ReadCache::meeting` aside).
    //
    // Two pieces of the reach cannot be the only cover of a read that changes a field, so no
    // such test exists for them; they stay in the reach by construction (and for the debug
    // assertion):
    // - The guard's main tally admits only a read aligned at the base before the grown event
    //   and at the base after it (`aligned_at_both`), so the read covers the grown event. The
    //   grown event holds the bases where the alleles differ at every placement, the given one
    //   included (`event`: for an MNP or delins it holds the given REF span; for a pure
    //   insertion or deletion the union of the two trims, which runs from the leftmost to the
    //   rightmost placement and so holds the given anchor's next base). So the read covers the
    //   row's position or the base after it, inside the read window, and the read window's piece
    //   fetches it.
    // - The observed-allele scan admits only a read covering its core and FLANK bases each side
    //   (`covers_core`); the core holds the row's position, inside the read window, so the read
    //   window's piece fetches it.
    // The read window always lies inside the guard window (`window::guard_window`), so it is never
    // the only cover either. The geometric tests (the binning property test, and
    // `a_bins_regions_hold_the_guards_main_tally_where_it_alone_reaches`) check that the regions
    // hold each of these intervals, in any build.
    //
    // The guard's indel tally is the only cover of its windows' edge bases past the main tally's
    // interval, outside the grown event, and past the guard window only for an event grown more
    // than a whole read's reach. Reads there writing an indel do make it recurring (the guard's
    // `indels`), but in every arrangement tried (an insertion or a deletion, an MNP or a delins in
    // a 900-base run, the rules and the sequence judge) no counted field changed: a read's own
    // indel outside the event is placed by its bases outside it either way. No count-level test
    // is built for it; the binning property test checks it geometrically.

    #[test]
    fn a_bins_regions_hold_the_guards_main_tally_where_it_alone_reaches() {
        // An MNP in the middle of a 900-base CA run whose prepared reference starts one base before
        // the run: the event grows through the run to the reference's second base, so the guard
        // reads its main tally (the event holds a base each side) but builds no windows (they need
        // two flank bases), and no indel tally. Its main tally reaches 450 bases left of the row,
        // past the guard window; with an SNV 2,500 bases left in the same bin, the bin reaches
        // there too, and only the main tally covers that stretch. The regions hold it.
        let mut rng = Lcg::new(0x5eed_0515);
        let mut ctx = reference(&mut rng, 12_000);
        let run = 5_000usize;
        for i in 0..900 {
            ctx[run + i] = b"CA"[i % 2];
        }
        ctx[run - 1] = b'G';
        ctx[run + 900] = b'G';
        let at = run + 450;
        let mut mnp = build_variant(at as i64, "CA", "TG");
        mnp.event_ref = Some((run as i64 - 1, String::from_utf8(ctx[run - 1..at + 1_200].to_vec()).unwrap()));
        let snv_at = at - 2_500;
        let snv = build_variant(snv_at as i64, std::str::from_utf8(&ctx[snv_at..snv_at + 1]).unwrap(), if ctx[snv_at] == b'A' { "C" } else { "A" });
        let [main_tally, indel_tally] = carrier::guard_tally_reach(&mnp);
        let main_tally = main_tally.expect("the main tally");
        assert!(indel_tally.is_none(), "no windows, so no indel tally");
        let others: Vec<(i64, i64)> =
            rule_intervals(&mnp).into_iter().filter(|(n, _)| *n != "main tally").map(|(_, w)| w).collect();
        let first_other = others.iter().map(|w| w.0).min().expect("the row's intervals");
        assert!(main_tally.0 + 100 < first_other, "the main tally {main_tally:?} reaches past {others:?}");
        let variants = vec![snv, mnp];
        let header = build_header_with_contig("1", 100_000);
        let bins = build_genomic_bins(&variants, &header, BIN_WINDOW, BIN_MAX_VARIANTS);
        assert_eq!(bins.len(), 1);
        assert!(bins[0].start < main_tally.0, "the bin reaches the main tally's start");
        assert_regions_hold(&bins[0], &variants, &[None, None]);
    }

    /// The genome intervals the rules of the row `v` read of a bin's cache, by name: the parts of
    /// `row_reach`, each from the function its rule takes it from.
    fn rule_intervals(v: &Variant) -> Vec<(&'static str, (i64, i64))> {
        let [main_tally, indel_tally] = carrier::guard_tally_reach(v);
        let mut out = vec![
            ("read window", window::read_window(v)),
            ("guard window", window::guard_window(v)),
            ("observed scan", observed::scan_reach(v)),
        ];
        out.extend(main_tally.map(|w| ("main tally", w)));
        out.extend(indel_tally.map(|w| ("indel tally", w)));
        if let Some([aligned, site]) = junction::guard_reach(v) {
            out.extend([("junction aligned", aligned), ("junction site", site)]);
        }
        out
    }

    /// For the one-row bin of `v` over `reads`: asserts that each zone read (named `z...`) meets
    /// `only` of the row's intervals and no other, that the bin's counts by regions are its counts
    /// read whole, and that without the zone reads a counted field changes; gives the fields that
    /// change (`name: value` as the whole bin has them).
    fn zone_reads_count(tag: &str, v: &Variant, mut reads: Vec<Record>, only: &[&str], call: (judge::ReadJudge, &str, &AlignmentBackend)) -> Vec<String> {
        let intervals = rule_intervals(v);
        let mut zone = 0;
        for r in reads.iter().filter(|r| r.qname().starts_with(b"z")) {
            let (s, e) = htslib_span(r);
            let met: Vec<&str> = intervals.iter().filter(|(_, (lo, hi))| e > *lo && *hi > s).map(|(name, _)| *name).collect();
            assert!(!met.is_empty() && met.iter().all(|n| only.contains(n)), "zone read [{s}, {e}) meets {met:?}; intervals {intervals:?}");
            zone += 1;
        }
        assert!(zone > 0);
        let mut without: Vec<Record> = reads.iter().filter(|r| !r.qname().starts_with(b"z")).cloned().collect();
        let path = temp_bam(&format!("zone-{tag}"), 100_000, &mut reads, bam::CompressionLevel::Fastest);
        let path_without = temp_bam(&format!("zone-{tag}-without"), 100_000, &mut without, bam::CompressionLevel::Fastest);
        let variants = vec![v.clone()];
        let decomposed = vec![None];
        let header = bam::IndexedReader::from_path(&path).expect("the BAM").header().clone();
        let bins = build_genomic_bins(&variants, &header, BIN_WINDOW, BIN_MAX_VARIANTS);
        assert_eq!(bins.len(), 1);
        let count = |path: &std::path::Path, fetch| bin_count(path, None, &bins[0], fetch, &variants, &decomposed, call, (false, false), None).expect("the bin's counts");
        let (narrow, whole, less) = (count(&path, BinFetch::Regions), count(&path, BinFetch::Whole), count(&path_without, BinFetch::Whole));
        assert_eq!((&narrow.0, &narrow.1), (&whole.0, &whole.1), "by regions against read whole");
        remove_bam(&path);
        remove_bam(&path_without);
        let fields = |row: &str| -> Vec<String> {
            row.trim_start_matches(|c: char| c != '{').trim_matches(|c| c == '{' || c == '}').split(", ").map(|t| t.trim().to_string()).collect()
        };
        let (with_zone, without_zone) = (fields(&whole.0[0]), fields(&less.0[0]));
        let changed: Vec<String> = with_zone.into_iter().filter(|t| !without_zone.contains(t)).collect();
        assert!(!changed.is_empty() || whole.1 != less.1, "the zone reads change no field");
        changed
    }

    /// `n` reads of both alleles of the change of `r` to `a` at `at` on `ctx`, from the 300
    /// bases each side of it (`allele_reads`), placed on the genome.
    fn reads_around(rng: &mut Lcg, ctx: &[u8], at: usize, r: &[u8], a: &[u8], n: usize) -> Vec<Record> {
        let lo = at - 300;
        allele_reads(rng, &ctx[lo..at + r.len() + 300], 300, r, a, n)
            .into_iter()
            .map(|mut rec| {
                rec.set_pos(rec.pos() + lo as i64);
                rec
            })
            .collect()
    }


    #[test]
    fn a_read_on_the_read_windows_edge_base_is_fetched_and_counted() {
        // An SNV row whose read window (repeat span 8, so 10 bases each side) reaches past the
        // observed-allele scan: a MAPQ 0 read ending on the window's first base, and one starting
        // on its last, meet only the read window (the guard window of an SNV is the same). They
        // count in mq0_count, so a reach one base narrower at either end changes it.
        let mut rng = Lcg::new(0x5eed_0510);
        let ctx = reference(&mut rng, 10_000);
        let at = 5_000usize;
        let alt = if ctx[at] == b'A' { b'C' } else { b'A' };
        let mut v = build_variant(at as i64, std::str::from_utf8(&ctx[at..at + 1]).unwrap(), std::str::from_utf8(&[alt]).unwrap());
        v.repeat_span = 8;
        let (lo, hi) = window::read_window(&v);
        let mut reads = reads_around(&mut rng, &ctx, at, &ctx[at..at + 1], &[alt], 60);
        reads.push(plain_read("z0", &ctx, lo as usize - 59, 60, &[], 0));
        reads.push(plain_read("z1", &ctx, hi as usize - 1, 60, &[], 0));
        let call = (judge::ReadJudge::Rules, "dna", &AlignmentBackend::SmithWaterman);
        let changed = zone_reads_count("edge", &v, reads, &["read window", "guard window"], call);
        assert!(changed.iter().any(|t| t.starts_with("mq0_count")), "{changed:?}");
    }

    #[test]
    fn a_read_only_the_junction_site_meets_is_fetched_and_counted() {
        // A 60-base deletion the junction judge reads, its first 5 bases repeated after it (the
        // microhomology the junction slides through) and a 200-base run of a 10-base unit after
        // it: deleting one more unit reads like the ALT for 194 bases past the windows' first
        // base. A read starting on the site's last base, past the read window and the observed
        // scan, meets only the site the other-allele scan reads; it is the longest read there, so
        // it decides whether that other allele lies past every read's reach (unit_count_unspanned).
        let mut rng = Lcg::new(0x5eed_0511);
        let mut ctx = reference(&mut rng, 8_000);
        let at = 3_000usize;
        let unit: Vec<u8> = (0..10).map(|_| b"ACGT"[rng.below(4) as usize]).collect();
        let mut deleted: Vec<u8> = unit[..5].to_vec();
        deleted.extend((0..55).map(|_| b"ACGT"[rng.below(4) as usize]));
        deleted[5] = if unit[5] == b'A' { b'C' } else { b'A' };
        deleted[59] = if ctx[at] == b'G' { b'T' } else { b'G' };
        ctx[at + 1..at + 61].copy_from_slice(&deleted);
        for i in 0..200 {
            ctx[at + 61 + i] = unit[i % 10];
        }
        ctx[at + 261] = if unit[0] == b'C' { b'G' } else { b'C' };
        let r = ctx[at..at + 61].to_vec();
        let mut v = build_variant(at as i64, std::str::from_utf8(&r).unwrap(), std::str::from_utf8(&r[..1]).unwrap());
        v.event_ref = Some((at as i64 - 600, String::from_utf8(ctx[at - 600..at + 61 + 660].to_vec()).unwrap()));
        let site = rule_intervals(&v).into_iter().find(|(n, _)| *n == "junction site").expect("the junction site").1;
        let mut reads = reads_around(&mut rng, &ctx, at, &r, &r[..1], 120);
        reads.push(plain_read("z0", &ctx, site.1 as usize - 1, 260, &[], 60));
        let call = (judge::ReadJudge::Rules, "dna", &AlignmentBackend::SmithWaterman);
        let changed = zone_reads_count("junction", &v, reads, &["junction site"], call);
        assert!(changed.iter().any(|t| t.starts_with("unit_count_unspanned")), "{changed:?}");
    }

    #[test]
    fn a_read_only_the_guard_window_meets_is_fetched_and_counted() {
        // An insertion the exact-carrier rule judges, 30 REF reads through it, one of which shows,
        // 15 bases before the event, the base the ALT shows there when written without its gap. The
        // guard asks the reads placed apart from the event whether that base rides on a haplotype of
        // its own; five such reads end before the read window, inside the guard window only, one of
        // them showing the base. With them two reads carry it, enough to name a possible minority
        // haplotype (possible_minority, with the reads placed apart); without them one does not.
        let mut rng = Lcg::new(0x5eed_0512);
        let mut ctx = reference(&mut rng, 8_000);
        let at = 3_000usize;
        let ins: Vec<u8> = vec![b'G', b'T', b'C'];
        let row = |ctx: &[u8]| {
            let a = [&ctx[at..at + 1], &ins[..]].concat();
            let mut v = build_variant(at as i64, std::str::from_utf8(&ctx[at..at + 1]).unwrap(), std::str::from_utf8(&a).unwrap());
            v.event_ref = Some((at as i64 - 600, String::from_utf8(ctx[at - 600..at + 600].to_vec()).unwrap()));
            v
        };
        let ev_lo = carrier::grown_event(&row(&ctx)).expect("the grown event").0 as usize;
        let off = ev_lo - 1 - 15;
        if ctx[off + 3] == ctx[off] {
            ctx[off] = if ctx[off] == b'A' { b'C' } else { b'A' };
        }
        let v = row(&ctx);
        assert_eq!(carrier::grown_event(&v).expect("the grown event").0 as usize, ev_lo);
        let shifted = [(off, ctx[off + 3])];
        let mut reads: Vec<Record> = (0..30)
            .map(|k| plain_read(&format!("r{k}"), &ctx, off - 40 + k % 10, 120, if k == 0 { &shifted[..] } else { &[] }, 60))
            .collect();
        for k in 0..5 {
            reads.push(plain_read(&format!("z{k}"), &ctx, off - 100 + k, 104 - k, if k == 0 { &shifted[..] } else { &[] }, 60));
        }
        let call = (judge::ReadJudge::Rules, "dna", &AlignmentBackend::SmithWaterman);
        let changed = zone_reads_count("guard", &v, reads, &["guard window"], call);
        assert!(changed.iter().any(|t| t.starts_with("possible_minority")), "{changed:?}");
    }

    #[test]
    fn at_small_steps_a_bins_regions_give_the_records_of_the_whole_bin_meeting_them_once_and_in_order() {
        order::with_steps_for_tests(SMALL_STEPS, a_bins_regions_give_the_records_of_the_whole_bin_meeting_them_once_and_in_order);
    }

    #[test]
    fn at_small_steps_a_bin_whose_regions_give_records_out_of_order_stops_with_the_order_error() {
        order::with_steps_for_tests(SMALL_STEPS, a_bin_whose_regions_give_records_out_of_order_stops_with_the_order_error);
    }
}
